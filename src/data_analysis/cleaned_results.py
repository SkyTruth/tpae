"""
Per-site results of the site-level global run (GLOBAL_RESULTS_PREFIX), with the
columns listed in data_analysis_plan.md (Per-site outputs): absolute scores, match
checks, relative scores with CIs (CI_LEVEL), and effectiveness tiers, one row per
evaluated site. Relative loss score, SE, CI and δ are percentage points of site land
area per year (×100); absolute loss is 1 − the share of site land area lost per year.

Sites with an adjusted relative score outside −1 to 1 get no relative estimates or CIs.
Nothing is written if any site's CIs fail.

Usage: python src/data_analysis/cleaned_results.py [--out PATH]
"""

from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import argparse
import os
import sys
import time

# Show only gRPC errors (gcsfs loads gRPC, which logs each worker start)
os.environ.setdefault("GRPC_VERBOSITY", "ERROR")

_SRC = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(_SRC))

import numpy as np
import pandas as pd

from data_analysis.relative_uncertainty import (
    CI_LEVEL,
    SCORE_TOLERANCE,
    load_site,
    loss_pair_counts,
    relative_cis,
    sampling_fraction_bounds,
)
from data_analysis.tiers import TIER_NAMES, site_tiers
from utils.variables import (
    BALANCED_SMD_THRESHOLD,
    COVARIATES,
    GLOBAL_RESULTS_PREFIX,
    TREATMENT_CELLS_TEMPLATE,
)

OUT = f"{GLOBAL_RESULTS_PREFIX}cleaned_results.csv"
# Tier rules of the plan
RULES = {
    "condition_cutoff": 0.9,
    "loss_cutoff_pct": 0.1,
    "condition_delta": 0.1,
    "loss_delta_factor": 1,
    "min_matched_treat": 15,
    "min_effective_loss_pairs": 5,
}
# Block size (m) of relative SEs
BLOCK_M = 10_000
# Site group name of a chunk is this plus the chunk number
CHUNK_GROUP_PREFIX = "chunk_"
N_THREADS = 32
# Sites between progress messages
PROGRESS_EVERY = 1000
# abs_only_reason of each failed match check, and of no usable relative score
CHECK_REASONS = {
    "balanced": "not balanced",
    "enough_matched": "too few matched cells",
    "representative": "not representative",
    "scores_in_range": "impossible scores",
}
NO_USABLE_REASON = "no usable relative score"
# rel_loss_result of N/A relative loss
LOSS_NA_RESULT = "too little loss"
CI_FIELDS = ["score", "se", "df", "lo", "hi"]
ABS_SMD_AFTER_COLS = [f"abs_smd_after_{c}" for c in COVARIATES]
ATTRIBUTE_COLS = {"NAME": "name", "ISO3": "iso3", "IUCN_CAT": "iucn_cat"}


def load_tables():
    """The run's absolute results, relative results and match diagnostics, and the
    sites' name, country and IUCN category, for the evaluated sites (dropped sites
    have no results), indexed by site_id."""
    absolute, relative, diagnostics = (
        pd.read_csv(f"{GLOBAL_RESULTS_PREFIX}{name}.csv").set_index("site_id")
        for name in ["absolute_results", "relative_results", "diagnostics"]
    )
    relative = relative.sort_index()
    assert relative.index.is_unique
    absolute, diagnostics = (t.reindex(relative.index) for t in (absolute, diagnostics))
    for table in (absolute, diagnostics):
        assert (table["chunk"] == relative["chunk"]).all()
    assert (absolute["error"].isna() & relative["error"].isna()).all()
    years = ["start_year", "end_year"]
    assert (absolute[years] == relative[years]).all().all()

    geoms = pd.read_parquet(
        f"{GLOBAL_RESULTS_PREFIX}site_geoms.parquet",
        columns=["site_id", *ATTRIBUTE_COLS],
    ).set_index("site_id")
    assert geoms.index.is_unique and relative.index.isin(geoms.index).all()
    attributes = geoms.loc[relative.index].rename(columns=ATTRIBUTE_COLS)
    return absolute, relative, diagnostics, attributes


def sampling_fractions(chunks):
    """Each site's lowest possible share of its land cells in its treatment sample
    (f_low of sampling_fraction_bounds); chunks: each site's chunk."""
    n_sampled = (
        pd.concat(
            pd.read_parquet(
                TREATMENT_CELLS_TEMPLATE.format(group=f"{CHUNK_GROUP_PREFIX}{chunk}"),
                columns=["site_id"],
            )["site_id"].astype(int)
            for chunk in sorted(chunks.unique())
        )
        .value_counts()
        .reindex(chunks.index)
    )
    assert n_sampled.notna().all()
    bounds = sampling_fraction_bounds(n_sampled)
    return n_sampled.map({n: low for n, (low, _) in bounds.items()})


def site_inputs(site_id, chunk, f, with_cis):
    """A site's relative CIs ({score: (estimate, se, df, lo, hi)}, or None without
    with_cis), number of loss pairs and effective number of loss pairs."""
    pairs, cells = load_site(site_id, f"{CHUNK_GROUP_PREFIX}{chunk}")
    cis = relative_cis(pairs, cells, f, BLOCK_M) if with_cis else None
    return cis, *loss_pair_counts(pairs)


def all_site_inputs(chunks, f_low, with_cis):
    """site_inputs of every site, and the error of each site that failed."""

    def run(site_id):
        try:
            return site_inputs(
                site_id, chunks[site_id], f_low[site_id], with_cis[site_id]
            ), None
        except Exception as e:
            return None, f"{type(e).__name__}: {e}"

    inputs, errors = {}, {}
    start = time.time()
    with ThreadPoolExecutor(N_THREADS) as executor:
        for i, (site_id, (result, error)) in enumerate(
            zip(chunks.index, executor.map(run, chunks.index)), 1
        ):
            if error:
                errors[site_id] = error
            else:
                inputs[site_id] = result
            if i % PROGRESS_EVERY == 0 or i == len(chunks):
                print(
                    f"{i:,} / {len(chunks):,} sites, {len(errors)} failed, "
                    f"{(time.time() - start) / 60:.1f} min",
                    flush=True,
                )
    return inputs, errors


def ci_table(inputs, index, score):
    """One score's estimate, SE, df and CI bounds per site; NaN without CIs."""
    rows = {
        site_id: cis[score] if cis is not None else (np.nan,) * len(CI_FIELDS)
        for site_id, (cis, _, _) in inputs.items()
    }
    return pd.DataFrame.from_dict(rows, orient="index", columns=CI_FIELDS).reindex(
        index
    )


def tier_codes(results):
    """1 for Better, 0 for No better, blank otherwise."""
    return results.map({"Better": 1, "No better": 0}).astype("Int64")


def cleaned_results():
    """The per-site table, or None if any site failed."""
    absolute, relative, diagnostics, attributes = load_tables()
    index = relative.index
    years = relative["end_year"] - relative["start_year"]
    assert (years > 0).all()

    checks = pd.DataFrame(
        {
            "balanced": diagnostics["n_covariates_balanced"] == len(COVARIATES),
            "enough_matched": diagnostics["n_matched_treat"]
            >= RULES["min_matched_treat"],
            "representative": diagnostics["matched_vs_all_treat_smd"]
            <= BALANCED_SMD_THRESHOLD,
            "scores_in_range": ~(relative[["condition_adj", "loss_adj"]].abs() > 1).any(
                axis=1
            ),
        }
    )
    matched_well = checks.all(axis=1)

    print(f"Computing relative CIs and loss pairs of {len(index):,} sites")
    f_low = sampling_fractions(relative["chunk"])
    inputs, errors = all_site_inputs(
        relative["chunk"], f_low, checks["scores_in_range"]
    )
    if errors:
        print(f"{len(errors)} sites failed; nothing written:")
        for site_id, error in errors.items():
            print(f"  {site_id}: {error}")
        return None

    cis = {score: ci_table(inputs, index, score) for score in ["condition", "loss"]}
    counts = (
        pd.DataFrame.from_dict(
            {site_id: (n, eff) for site_id, (_, n, eff) in inputs.items()},
            orient="index",
            columns=["loss_pairs", "effective_loss_pairs"],
        )
        .reindex(index)
        .astype({"loss_pairs": "Int64"})
    )
    # Estimates match the run's adjusted scores
    for score in cis:
        computed = checks["scores_in_range"]
        assert np.allclose(
            cis[score].loc[computed, "score"],
            relative.loc[computed, f"{score}_adj"],
            rtol=0,
            atol=SCORE_TOLERANCE,
            equal_nan=True,
        )

    loss_pct_per_year = absolute["loss_pct_site"] / years
    tiers = site_tiers(
        pd.DataFrame(
            {
                "condition": absolute["condition"],
                "loss_pct_site_per_year": loss_pct_per_year,
                "balanced": checks["balanced"],
                "representative": checks["representative"],
                "scores_in_range": checks["scores_in_range"],
                "n_matched_treat": diagnostics["n_matched_treat"],
                "mean_pair_habitat_weight": relative["mean_pair_habitat_weight"],
                "effective_loss_pairs": counts["effective_loss_pairs"],
                "condition_lo": cis["condition"]["lo"],
                "condition_hi": cis["condition"]["hi"],
                "loss_lo": cis["loss"]["lo"] / years,
                "loss_hi": cis["loss"]["hi"] / years,
            }
        ),
        RULES,
    )
    assert ((tiers["relative_condition"] != "not assessed") == matched_well).all()

    # Relative loss per year, in percentage points
    loss_pp = cis["loss"][["score", "se", "lo", "hi"]].div(years, axis=0) * 100
    failed_checks = checks.apply(
        lambda row: "; ".join(CHECK_REASONS[c] for c in checks if not row[c]), axis=1
    )
    abs_only_reason = failed_checks.where(~matched_well, NO_USABLE_REASON).where(
        tiers["hatched"]
    )

    out = pd.DataFrame(
        {
            "chunk": relative["chunk"],
            **attributes,
            "start_year": relative["start_year"],
            "end_year": relative["end_year"],
            "site_land_area_km2": absolute["site_land_area_km2"],
            "abs_extent_score": absolute["extent"],
            "abs_intact_score": absolute["intactness"],
            "abs_cond_score": absolute["condition"],
            "abs_loss_score": 1 - loss_pct_per_year / 100,
            "abs_cond_tier": tiers["absolute_condition_good"].astype(int),
            "abs_loss_tier": tiers["absolute_loss_good"].astype(int),
            "abs_eff": tiers["absolute_level"],
            "n_matched_treat": diagnostics["n_matched_treat"].astype("Int64"),
            "match_coverage_pct": diagnostics["match_coverage"] * 100,
            # Blank if any covariate's SMD is undefined
            "max_abs_smd_after": diagnostics[ABS_SMD_AFTER_COLS].max(
                axis=1, skipna=False
            ),
            "matched_vs_all_treat_smd": diagnostics["matched_vs_all_treat_smd"],
            **checks,
            "matched_well": matched_well,
            "cross_border_pct": diagnostics["cross_border_share"] * 100,
            **{f"rel_cond_{field}": cis["condition"][field] for field in CI_FIELDS},
            "rel_cond_result": tiers["relative_condition"],
            "rel_cond_tier": tier_codes(tiers["relative_condition"]),
            "rel_loss_score": loss_pp["score"],
            "rel_loss_se": loss_pp["se"],
            "rel_loss_df": cis["loss"]["df"],
            "rel_loss_lo": loss_pp["lo"],
            "rel_loss_hi": loss_pp["hi"],
            "rel_loss_delta": RULES["loss_cutoff_pct"]
            * relative["mean_pair_habitat_weight"]
            * RULES["loss_delta_factor"],
            "rel_loss_result": tiers["relative_loss"].replace({"N/A": LOSS_NA_RESULT}),
            "rel_loss_tier": tier_codes(tiers["relative_loss"]),
            **counts,
            "mean_pair_habitat_weight": relative["mean_pair_habitat_weight"],
            "rel_eff": tiers["relative_level"].astype("Int64"),
            "overall_eff": tiers["tier"],
            "overall_eff_name": tiers["tier"].map(TIER_NAMES),
            "abs_only": tiers["hatched"],
            "abs_only_reason": abs_only_reason,
        },
        index=index,
    ).reset_index()

    # abs_loss_tier is abs_loss_score ≥ 1 − cutoff share
    threshold = 1 - RULES["loss_cutoff_pct"] / 100
    assert ((out["abs_loss_score"] >= threshold - 1e-12) == out["abs_loss_tier"]).all()
    assert (out["abs_only"] == out["rel_eff"].isna()).all()
    return out


def summarize(out):
    """Print counts to check against the plan and notebooks."""
    well = out["matched_well"]
    print(f"\n{len(out):,} sites, CIs at {CI_LEVEL:.0%}")
    print(f"Matched well: {well.sum():,} ({well.mean():.1%})")
    print(
        f"Relative loss N/A among matched well: "
        f"{(out.loc[well, 'rel_loss_result'] == LOSS_NA_RESULT).mean():.1%}"
    )
    print(f"abs_only: {out['abs_only'].mean():.1%}")
    for col in ["rel_cond_result", "rel_loss_result", "abs_only_reason"]:
        print(f"\n{col} (% of sites)")
        print(
            out[col]
            .value_counts(normalize=True, dropna=False)
            .mul(100)
            .round(1)
            .to_string()
        )
    print("\noverall_eff (% of sites)")
    print(
        pd.crosstab(out["overall_eff"], out["abs_only"], normalize="all")
        .mul(100)
        .round(1)
        .to_string()
    )
    chunk_0 = out[out["chunk"] == 0]
    print(
        f"\nChunk 0: {chunk_0['matched_well'].sum()} of {len(chunk_0)} matched well, "
        f"{chunk_0['abs_only'].mean():.1%} abs_only"
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--out", default=OUT, help=f"CSV path (default {OUT})")
    out_path = parser.parse_args().out
    out = cleaned_results()
    if out is None:
        sys.exit(1)
    summarize(out)
    out.to_csv(out_path, index=False)
    print(f"\nWrote {len(out):,} rows, {len(out.columns)} columns to {out_path}")
