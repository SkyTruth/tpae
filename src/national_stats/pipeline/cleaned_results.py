"""
Per-country results of the national run, from the tables unchunker.py merged into
NATIONAL_GLOBAL_RESULTS_PREFIX and each country's saved match tables and scored pairs,
written to the same prefix:
- national_results.csv: one row per country with absolute results: its name and parent
  country, its absolute scores (with absolute loss per year, loss_pct_per_year) and
  area and intactness sums, for a country with
  relative results its country_summary (match diagnostics and gate checks, signed
  covariate balance, and relative condition, relative loss and avoided loss with SEs
  and CIs), its tier (aggregate.country_result), and, for a country without relative
  results in its tier, why (abs_only_reason);
- country_group_results.csv: one row per country × group (IUCN category, biome, biome
  group, size class and designation-year class):
  the group's protected land from the tag sums and, for a country with relative
  results, the group's own summary (group_summaries). A country without relative
  results gets land-only rows, so its groups count against coverage.

CIs use the country's sampling fraction (treatment cells used ÷ interior land cells).
Relative and avoided loss are shares over the window (ANALYSIS_START_YR to
ANALYSIS_END_YR), as aggregate.py takes them. The tier's match gate is GATE_COLUMNS less
any checks given with --without (e.g. --without representative); every check is saved,
so aggregate_results.py can apply its own. Nothing is written if any country fails.

    python src/national_stats/pipeline/cleaned_results.py [--without representative]
"""

from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import argparse
import sys

_SRC = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(_SRC))

import geopandas as gpd
import numpy as np
import pandas as pd

from data_analysis.cleaned_results import CHECK_REASONS, NO_USABLE_REASON
from data_analysis.relative_uncertainty import SCORE_TOLERANCE
from data_analysis.tiers import TIER_NAMES
from national_stats.aggregate import country_result
from national_stats.country_absolute import cell_groups, group_land
from national_stats.country_summary import (
    GATE_COLUMNS,
    country_summary,
    group_summaries,
)
from national_stats.pipeline.dropped_countries import DEPENDS_ON
from national_stats.pipeline.extract_cell_covariates import load_country_cells
from utils.variables import (
    NATIONAL_CELLS_USED_TEMPLATE,
    NATIONAL_CHUNKS,
    NATIONAL_GLOBAL_RESULTS_PREFIX,
    NATIONAL_MATCH_TABLE_TEMPLATE,
    NATIONAL_MATCHED_CELLS_TEMPLATE,
    NATIONAL_SCORED_PAIRS_TEMPLATE,
    NATIONAL_TREAT_TABLE_TEMPLATE,
)

NATIONAL_RESULTS = f"{NATIONAL_GLOBAL_RESULTS_PREFIX}national_results.csv"
COUNTRY_GROUP_RESULTS = f"{NATIONAL_GLOBAL_RESULTS_PREFIX}country_group_results.csv"
# Steps of the relative track; a country dropped at one has no relative results
RELATIVE_STEPS = [*DEPENDS_ON["relative_effectiveness"][1:], "relative_effectiveness"]
# Diagnostics computed from the match table's in-memory attrs, which the saved table
# lacks, so they come from the saved match diagnostics
ATTRS_DIAGNOSTICS = ["control_supply_ratio", "common_support"]
# Tier fields of aggregate.country_result saved per country
TIER_FIELDS = [
    "absolute_condition_good",
    "absolute_loss_good",
    "absolute_level",
    "relative_condition",
    "relative_loss",
    "relative_level",
    "hatched",
    "tier",
]
N_THREADS = 16


def load_tables(prefix=NATIONAL_GLOBAL_RESULTS_PREFIX, chunks_path=NATIONAL_CHUNKS):
    """The merged tables cleaned_results reads: absolute and relative results, treatment
    counts and match diagnostics indexed by country, each country's name and parent
    country, the tag sums, and the reason each country left the relative track."""
    tables = {
        name: pd.read_csv(f"{prefix}{name}.csv", dtype={"country": str}).set_index(
            "country"
        )
        for name in (
            "absolute_results",
            "relative_results",
            "treatment_counts",
            "diagnostics",
        )
    }
    tables["parent_iso3"] = pd.read_parquet(
        f"{prefix}country_geoms.parquet", columns=["country", "parent_iso3"]
    ).set_index("country")["parent_iso3"]
    tables["name"] = pd.read_parquet(
        chunks_path, columns=["country", "name"]
    ).set_index("country")["name"]
    tables["tag_sums"] = pd.read_parquet(f"{prefix}tag_sums.parquet")
    dropped = pd.read_csv(f"{prefix}dropped_countries.csv", dtype={"country": str})
    tables["relative_drop"] = (
        dropped[dropped["step"].isin(RELATIVE_STEPS)]
        .groupby("country")["reason"]
        .first()
    )
    return tables


def land_only_rows(land):
    """Country × group rows of a country without relative results: each group's land
    (group_land), so it counts against the group's coverage."""
    tags = land.index.get_level_values(0)
    return pd.DataFrame(
        {
            "tag": tags,
            "group": land.index.get_level_values(1),
            "area_km2": land.to_numpy(),
            "land_share": (land / land.groupby(tags).transform("sum")).to_numpy(),
            "n_matched_treat": 0,
        }
    )


def relative_rows(country, absolute, land, tables):
    """country_summary and group_summaries of a country with relative results, from its
    saved match tables and scored pairs."""

    def path(template):
        return template.format(country=country)

    match_df = pd.read_parquet(path(NATIONAL_MATCH_TABLE_TEMPLATE))
    treat_df = pd.read_parquet(path(NATIONAL_TREAT_TABLE_TEMPLATE))
    cells_used = pd.read_parquet(path(NATIONAL_CELLS_USED_TEMPLATE))
    matched = gpd.read_parquet(path(NATIONAL_MATCHED_CELLS_TEMPLATE))
    pairs = pd.read_parquet(path(NATIONAL_SCORED_PAIRS_TEMPLATE))
    n_used = int((cells_used["protected"] == 1).sum())
    f = n_used / tables["treatment_counts"].loc[country, "n_interior"]

    area = absolute["site_land_area_km2"]
    summary = country_summary(match_df, treat_df, cells_used, pairs, matched, f, area)
    summary.update(tables["diagnostics"].loc[country, ATTRS_DIAGNOSTICS].to_dict())
    # The estimates are the relative results' adjusted scores
    relative = tables["relative_results"].loc[country]
    for score in ("condition", "loss"):
        estimate, saved = summary[f"{score}_estimate"], relative[f"{score}_adj"]
        if not np.isclose(
            estimate, saved, rtol=0, atol=SCORE_TOLERANCE, equal_nan=True
        ):
            raise ValueError(
                f"{score} estimate {estimate} differs from the relative results' "
                f"{saved}"
            )
    groups = group_summaries(
        cell_groups(load_country_cells(country), cells_used),
        land,
        match_df,
        treat_df,
        cells_used,
        pairs,
        matched,
        f,
    )
    return summary, groups


def abs_only_reason(country, summary, tier, checks, relative_drop):
    """Why the country's tier has no relative level, or None."""
    if summary is None:
        return relative_drop.get(country, "no relative results")
    failed = [CHECK_REASONS[c] for c in checks if not summary[c]]
    if failed:
        return "; ".join(failed)
    return NO_USABLE_REASON if tier["hatched"] else None


def country_rows(country, tables, checks):
    """A country's national results row and its country × group rows."""
    absolute = tables["absolute_results"].loc[country]
    land = group_land(tables["tag_sums"][tables["tag_sums"]["country"] == country])
    summary, groups = None, land_only_rows(land)
    if country in tables["relative_results"].index:
        summary, groups = relative_rows(country, absolute, land, tables)
    tier = country_result(absolute, summary, checks)
    row = {
        "country": country,
        "name": tables["name"].get(country),
        "parent_iso3": tables["parent_iso3"].get(country),
        **absolute.drop("error", errors="ignore").to_dict(),
        "area_km2": absolute["site_land_area_km2"],
        # Absolute loss as the tier judged it
        "loss_pct_per_year": tier["abs_loss_pct_per_year"],
        **(summary or {}),
        **{field: tier[field] for field in TIER_FIELDS},
        "tier_name": TIER_NAMES[tier["tier"]],
        "abs_only_reason": abs_only_reason(
            country, summary, tier, checks, tables["relative_drop"]
        ),
        "gate": ", ".join(checks),
    }
    groups.insert(0, "country", country)
    return row, groups


def cleaned_results(checks=GATE_COLUMNS):
    """The national results and country × group rows of every country with absolute
    results, or None if any country failed."""
    tables = load_tables()
    countries = list(tables["absolute_results"].index)

    def run(country):
        try:
            return country_rows(country, tables, checks), None
        except Exception as exc:
            return None, f"{type(exc).__name__}: {exc}"

    rows, groups, errors = [], [], {}
    with ThreadPoolExecutor(N_THREADS) as executor:
        for country, (result, error) in zip(countries, executor.map(run, countries)):
            if error:
                errors[country] = error
            else:
                rows.append(result[0])
                groups.append(result[1])
    if errors:
        print(f"{len(errors)} countries failed; nothing written:")
        for country, error in errors.items():
            print(f"  {country}: {error}")
        return None
    national = pd.DataFrame(rows).sort_values("area_km2", ascending=False)
    return national, pd.concat(groups, ignore_index=True)


def summarize(national):
    """Print the countries by tier, with their share of protected land."""
    area = national["area_km2"]
    print(
        f"{len(national)} countries with absolute results, "
        f"{national['hatched'].eq(False).sum()} with relative results in their tier"
    )
    by_tier = national.groupby("tier_name")["area_km2"].agg(["size", "sum"])
    by_tier["share_of_land"] = (by_tier["sum"] / area.sum()).round(3)
    print(by_tier.rename(columns={"size": "countries", "sum": "area_km2"}).to_string())
    reasons = national["abs_only_reason"].value_counts()
    if len(reasons):
        print("\nReasons without relative results:")
        print(reasons.to_string())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument(
        "--without",
        nargs="+",
        choices=GATE_COLUMNS,
        default=[],
        help="match gate checks to leave out of the tiers",
    )
    without = parser.parse_args().without
    results = cleaned_results([c for c in GATE_COLUMNS if c not in without])
    if results is None:
        sys.exit(1)
    national, group_rows = results
    summarize(national)
    national.to_csv(NATIONAL_RESULTS, index=False)
    group_rows.to_csv(COUNTRY_GROUP_RESULTS, index=False)
    print(
        f"\nWrote {len(national)} countries to {NATIONAL_RESULTS} and "
        f"{len(group_rows)} country × group rows to {COUNTRY_GROUP_RESULTS}"
    )
