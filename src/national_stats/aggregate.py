"""
World, regional and group results from national results (README.md, Aggregation),
without Earth Engine. Combine the scores, then apply the tier rules; never
combine tiers.

- Absolute condition and loss are pooled from countries' area and intactness sums
  (country_absolute.SUM_COLUMNS), as if all their protected land were one site.
- Relative condition is the mean of the included rows' estimates weighted by protected
  land area; relative loss is weighted by area × mean pair habitat weight.
- Rows are independent samples: SE = √(Σ w² SE²) with weights summing to 1, df from
  Welch–Satterthwaite, and a t CI (CI_LEVEL), as at site level.
- The tier comes from tiers.site_tiers with cleaned_results.RULES.

Rows are country_summary rows: one per country, or one per country × group for group
results. Which rows count toward relative results is passed in, so the match gate can be
chosen in post-processing.
"""

import numpy as np
import pandas as pd

from data_analysis.cleaned_results import RULES
from data_analysis.relative_uncertainty import CI_LEVEL, t_ci
from data_analysis.tiers import site_tiers
from national_stats.country_absolute import SUM_COLUMNS
from national_stats.country_summary import CI_FIELDS, GATE_COLUMNS
from utils.variables import ANALYSIS_END_YR, ANALYSIS_START_YR, COVARIATES

# Years in the window, for loss per year
YEARS = ANALYSIS_END_YR - ANALYSIS_START_YR


def passes_gate(rows, checks=GATE_COLUMNS):
    """Whether each row passes every listed check of the match gate; a missing check
    fails."""
    return rows[list(checks)].eq(True).all(axis=1)


def pool_absolute(rows):
    """Absolute scores of the rows' protected land pooled as one site, from their
    SUM_COLUMNS: land_km2, extent, intactness, condition, loss_pct_site (over the
    window) and loss_pct_per_year (as the tier rules judge it), as
    absolute_effectiveness.py computes them for a site."""
    s = rows[SUM_COLUMNS].sum()
    extent = min(s["habitat_end_km2"] / s["land_km2"], 1)
    intactness = (
        s["intactness_sum"] / s["intactness_weight"] if s["intactness_weight"] else 0
    )
    loss_share = min(s["loss_km2"] / s["land_km2"], 1) if s["habitat_start_km2"] else 0
    return {
        "land_km2": s["land_km2"],
        "extent": extent,
        "intactness": intactness,
        "condition": extent * intactness,
        "loss_pct_site": loss_share * 100,
        "loss_pct_per_year": loss_share * 100 / YEARS,
    }


def combine(estimates, ses, dfs, weights, level=CI_LEVEL):
    """Weighted mean of independent estimates, weights normalized to sum 1: (estimate,
    SE, Welch–Satterthwaite df, CI low, CI high)."""
    w = np.asarray(weights, dtype=float) / np.sum(weights)
    ses, dfs = np.asarray(ses, dtype=float), np.asarray(dfs, dtype=float)
    estimate = float(np.sum(w * np.asarray(estimates, dtype=float)))
    parts = (w * ses) ** 2
    se = float(np.sqrt(parts.sum()))
    # Rows with an SE of 0 add nothing to the variance or its df
    nonzero = parts > 0
    df = parts.sum() ** 2 / np.sum(parts[nonzero] ** 2 / dfs[nonzero]) if se else np.nan
    return (estimate, se, df, *t_ci(estimate, se, df, level))


def combine_relative(rows, included, level=CI_LEVEL):
    """Relative results of the included rows combined: condition (weighted by
    area_km2), loss (weighted by area_km2 × mean_pair_habitat_weight), and avoided
    habitat loss in km² over the window (avoided share × area_km2, summed), each with
    CI_FIELDS. Also the coverage (share of the rows' area included), and the combined
    mean pair habitat weight, matched treatment cells and effective loss pairs, for
    the tier rules."""
    used = rows[included]
    area = used["area_km2"]
    out = {"coverage": area.sum() / rows["area_km2"].sum()}
    weights = {
        "condition": area,
        "loss": area * used["mean_pair_habitat_weight"],
        "avoided_loss": area,
    }
    for name, w in weights.items():
        has = used[f"{name}_estimate"].notna()
        fields = (
            combine(
                used.loc[has, f"{name}_estimate"],
                used.loc[has, f"{name}_se"],
                used.loc[has, f"{name}_df"],
                w[has],
                level,
            )
            if has.any()
            else (np.nan,) * len(CI_FIELDS)
        )
        out.update({f"{name}_{field}": v for field, v in zip(CI_FIELDS, fields)})

    # Avoided loss as a sum of km²: the area-weighted mean times the area
    avoided_area = area[used["avoided_loss_estimate"].notna()].sum()
    for field in CI_FIELDS:
        value = out.pop(f"avoided_loss_{field}")
        out[f"avoided_loss_km2_{field}"] = (
            value if field == "df" else value * avoided_area
        )

    has_loss = used["loss_estimate"].notna()
    out["mean_pair_habitat_weight"] = (
        np.average(
            used.loc[has_loss, "mean_pair_habitat_weight"], weights=area[has_loss]
        )
        if has_loss.any()
        else np.nan
    )
    out["n_matched_treat"] = used["n_matched_treat"].sum()
    out["effective_loss_pairs"] = used["effective_loss_pairs"].sum()
    return out


def combined_tier(absolute, relative, rules=RULES):
    """tiers.site_tiers of one combined result, from pool_absolute and
    combine_relative. The included rows passed the match gate, so the combined result
    does if any row was included."""
    assessed = relative["n_matched_treat"] > 0
    site = pd.DataFrame(
        [
            {
                "condition": absolute["condition"],
                "loss_pct_site_per_year": absolute["loss_pct_per_year"],
                "balanced": assessed,
                "representative": assessed,
                "scores_in_range": assessed,
                "n_matched_treat": relative["n_matched_treat"],
                "mean_pair_habitat_weight": relative["mean_pair_habitat_weight"],
                "effective_loss_pairs": relative["effective_loss_pairs"],
                "condition_lo": relative["condition_lo"],
                "condition_hi": relative["condition_hi"],
                "loss_lo": relative["loss_lo"] / YEARS,
                "loss_hi": relative["loss_hi"] / YEARS,
            }
        ]
    )
    return site_tiers(site, rules).iloc[0]


def combined_result(rows, included, rules=RULES, level=CI_LEVEL):
    """pool_absolute of every row, combine_relative of the included rows, and their
    combined_tier, in one dict."""
    absolute = pool_absolute(rows)
    relative = combine_relative(rows, included, level)
    tier = combined_tier(absolute, relative, rules)
    return {
        **{f"abs_{k}": v for k, v in absolute.items()},
        **{f"rel_{k}": v for k, v in relative.items()},
        **tier.to_dict(),
    }


def country_result(
    absolute_row, summary=None, checks=GATE_COLUMNS, rules=RULES, level=CI_LEVEL
):
    """One country's combined_result (scores, CIs and tier), as for the world.
    absolute_row: country_absolute.analyze_country's row (for SUM_COLUMNS); summary:
    country_summary.country_summary's, or None for a country without relative
    results. Its relative results count if it passes the listed gate checks."""
    row = {
        "area_km2": absolute_row["site_land_area_km2"],
        **(summary or {}),
        **{col: absolute_row[col] for col in SUM_COLUMNS},
    }
    # Columns combine_relative and the gate read, missing without relative results
    needed = [
        "mean_pair_habitat_weight",
        "n_matched_treat",
        "effective_loss_pairs",
        *GATE_COLUMNS,
        *[
            f"{name}_{field}"
            for name in ("condition", "loss", "avoided_loss")
            for field in CI_FIELDS
        ],
    ]
    rows = pd.DataFrame([row]).reindex(
        columns=[*row, *(c for c in needed if c not in row)]
    )
    return combined_result(rows, passes_gate(rows, checks), rules, level)


def group_results(group_rows, included, level=CI_LEVEL):
    """combine_relative of each tag and group over its country × group rows
    (group_summaries); included: which rows count, e.g. passes_gate(group_rows).
    Indexed by (tag, group)."""
    return pd.DataFrame(
        {
            key: combine_relative(rows, included[rows.index], level)
            for key, rows in group_rows.groupby(["tag", "group"])
        }
    ).T.rename_axis(["tag", "group"])


def group_absolute(tag_rows, groups):
    """pool_absolute of each group of tag sum rows (the tag tables of the countries'
    country_absolute.analyze_country); groups: each row's group, e.g. its IUCN category
    or size class."""
    return pd.DataFrame(
        {group: pool_absolute(rows) for group, rows in tag_rows.groupby(groups)}
    ).T


def group_tiers(relative, absolute, rules=RULES):
    """combined_tier of each group in both relative (group_results rows of one tag)
    and absolute (group_absolute), indexed by group."""
    groups = relative.index.intersection(absolute.index)
    return pd.DataFrame(
        {g: combined_tier(absolute.loc[g], relative.loc[g], rules) for g in groups}
    ).T


def tier_shares(tiers, area):
    """Share of the total area in each tier; tiers and area indexed alike."""
    return area.groupby(tiers).sum() / area.sum()


def weighted_smd(rows, included):
    """Area-weighted mean of the included rows' signed SMD after matching, by
    covariate."""
    used = rows[included]
    return pd.Series(
        {
            cov: np.average(used[f"smd_after_{cov}"], weights=used["area_km2"])
            for cov in COVARIATES
        }
    )


def covered_vs_uncovered(rows, included):
    """Pooled absolute scores and area-weighted mean treatment cell covariates of the
    rows with relative results (covered) and without (uncovered). Covariate means use
    the rows that have them (area_km2_with_covariates): rows without treatment cells
    have none."""
    out = {}
    for name, mask in [("covered", included), ("uncovered", ~included)]:
        part = rows[mask]
        if part.empty:
            continue
        has = part[f"treat_mean_{COVARIATES[0]}"].notna()
        means = {
            cov: np.average(
                part.loc[has, f"treat_mean_{cov}"], weights=part.loc[has, "area_km2"]
            )
            if has.any()
            else np.nan
            for cov in COVARIATES
        }
        out[name] = {
            **pool_absolute(part),
            "area_km2": part["area_km2"].sum(),
            "area_km2_with_covariates": part.loc[has, "area_km2"].sum(),
            **means,
        }
    return pd.DataFrame(out)
