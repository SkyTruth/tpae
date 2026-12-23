"""
World and group results of the national run (README.md, Aggregation), from
cleaned_results.py's per-country rows and the merged tag sums in
NATIONAL_GLOBAL_RESULTS_PREFIX, written to the same prefix:
- world_results.csv: the world's protected land as one site (aggregate.combined_result):
  absolute scores pooled from every country's area and intactness sums; relative
  condition, relative loss and avoided loss (km²) combined, with CIs, from the countries
  whose relative results pass the match gate; their coverage of protected land; and the
  tier;
- national_tier_shares.csv: the share of the world's protected land in each national
  tier;
- world_balance.csv: covered vs uncovered protected land (pooled absolute scores and
  area-weighted mean treatment-cell covariates), and the area-weighted signed SMD after
  matching of each covariate over the included countries;
- group_results.csv: the world's result again (tag "world"); the same for each continent
  (CONTINENTS), combining its countries whole as the world does; and for each IUCN
  category, biome, biome group, size class and designation-year class: absolute scores
  pooled from the tag sums, relative results combined from the country × group rows
  that pass the gate, and the tier.

The gate is GATE_COLUMNS less any checks given with --without (e.g. --without
representative), applied to every country and country × group row; national tiers are
recomputed with it, so it can differ from cleaned_results.py's. Scores are combined,
then the tier rules applied; tiers are never combined.

    python src/national_stats/pipeline/aggregate_results.py [--without representative]
"""

from pathlib import Path
import argparse
import sys

_SRC = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(_SRC))

import pandas as pd

from data_analysis.tiers import TIER_NAMES
from national_stats.aggregate import (
    combined_result,
    covered_vs_uncovered,
    group_absolute,
    group_results,
    group_tiers,
    passes_gate,
    tier_shares,
    weighted_smd,
)
from national_stats.country_absolute import tag_groups
from national_stats.country_summary import CI_FIELDS, GATE_COLUMNS
from utils.variables import COVARIATES, NATIONAL_GLOBAL_RESULTS_PREFIX

PREFIX = NATIONAL_GLOBAL_RESULTS_PREFIX
WORLD_RESULTS = f"{PREFIX}world_results.csv"
NATIONAL_TIER_SHARES = f"{PREFIX}national_tier_shares.csv"
WORLD_BALANCE = f"{PREFIX}world_balance.csv"
GROUP_RESULTS = f"{PREFIX}group_results.csv"
# Continent of each country (UN M49, Americas split; areas M49 lacks by location)
CONTINENTS = _SRC / "national_stats" / "continents.csv"
# Columns the combining reads, missing when no row has relative results
RELATIVE_COLUMNS = [
    "mean_pair_habitat_weight",
    "n_matched_treat",
    "effective_loss_pairs",
    *GATE_COLUMNS,
    *[
        f"{name}_{field}"
        for name in ("condition", "loss", "avoided_loss")
        for field in CI_FIELDS
    ],
    *[f"smd_after_{cov}" for cov in COVARIATES],
    *[f"treat_mean_{cov}" for cov in COVARIATES],
]


def with_relative_columns(rows):
    """rows with every RELATIVE_COLUMNS column, blank where missing."""
    return rows.reindex(
        columns=[*rows.columns, *(c for c in RELATIVE_COLUMNS if c not in rows)]
    )


def national_tiers(rows, included):
    """Each country's tier with the gate (included rows count), as for the world."""
    return pd.Series(
        {
            c: combined_result(rows.loc[[c]], included.loc[[c]])["tier"]
            for c in rows.index
        }
    )


def world_tables(rows, checks):
    """The world result, the share of protected land in each national tier, and the
    balance diagnostics, from the national rows."""
    included = passes_gate(rows, checks)
    world = combined_result(rows, included)
    world_row = pd.DataFrame(
        [
            {
                "n_countries": len(rows),
                "n_included": int(included.sum()),
                "gate": ", ".join(checks),
                **world,
                "tier_name": TIER_NAMES[world["tier"]],
            }
        ]
    )
    tiers = national_tiers(rows, included)
    area = rows["area_km2"].astype(float)
    shares = pd.DataFrame(
        {
            "area_km2": area.groupby(tiers).sum(),
            "share": tier_shares(tiers, area),
            "n_countries": tiers.value_counts(),
        }
    ).rename_axis("tier")
    shares.insert(0, "tier_name", shares.index.map(TIER_NAMES))
    balance = covered_vs_uncovered(rows, included)
    if included.any():
        balance["weighted_smd_after"] = weighted_smd(rows, included)
    return world_row, shares.reset_index(), balance.rename_axis("measure")


def group_table(group_rows, tag_rows, checks):
    """Absolute and relative results and the tier of each group of each tag (IUCN
    category, biome, biome group, size class and designation-year class)."""
    relative = group_results(group_rows, passes_gate(group_rows, checks))
    tag_keys = tag_groups(tag_rows)
    frames = []
    for tag in tag_keys.columns:
        absolute = group_absolute(tag_rows, tag_keys[tag])
        tiers = group_tiers(relative.loc[tag], absolute)
        table = (
            absolute.add_prefix("abs_")
            .join(relative.loc[tag].add_prefix("rel_"), how="outer")
            .join(tiers)
            .rename_axis("group")
            .reset_index()
        )
        table.insert(0, "tag", tag)
        table["tier_name"] = table["tier"].map(TIER_NAMES)
        frames.append(table.sort_values("abs_land_km2", ascending=False))
    return pd.concat(frames, ignore_index=True)


def continents(countries):
    """Each country's continent (CONTINENTS), indexed like countries."""
    table = pd.read_csv(CONTINENTS, dtype={"country": str}).set_index("country")
    missing = countries.difference(table.index)
    if len(missing):
        raise ValueError(f"No continent in {CONTINENTS} for {', '.join(missing)}")
    return table.loc[countries, "continent"]


def region_table(rows, checks, regions, tag):
    """combined_result of the national rows in each region (regions: each row's
    region), as group_table rows of tag."""
    included = passes_gate(rows, checks)
    table = (
        pd.DataFrame(
            {
                region: combined_result(
                    rows[regions == region], included[regions == region]
                )
                for region in regions.unique()
            }
        )
        .T.infer_objects()
        .rename_axis("group")
        .reset_index()
    )
    table.insert(0, "tag", tag)
    table["tier_name"] = table["tier"].map(TIER_NAMES)
    return table.sort_values("abs_land_km2", ascending=False)


def aggregate_results(checks=GATE_COLUMNS, prefix=PREFIX):
    """World, national tier share, balance and group tables."""
    # Codes like 113 stay text
    rows = with_relative_columns(
        pd.read_csv(f"{prefix}national_results.csv", dtype={"country": str}).set_index(
            "country"
        )
    )
    group_rows = with_relative_columns(
        pd.read_csv(f"{prefix}country_group_results.csv", dtype={"country": str})
    )
    tag_rows = pd.read_parquet(f"{prefix}tag_sums.parquet")
    world, shares, balance = world_tables(rows, checks)
    groups = pd.concat(
        [
            region_table(rows, checks, pd.Series("world", index=rows.index), "world"),
            region_table(rows, checks, continents(rows.index), "continent"),
            group_table(group_rows, tag_rows, checks),
        ],
        ignore_index=True,
    )
    return world, shares, balance, groups


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument(
        "--without",
        nargs="+",
        choices=GATE_COLUMNS,
        default=[],
        help="match gate checks to leave out",
    )
    without = parser.parse_args().without
    world, shares, balance, groups = aggregate_results(
        [c for c in GATE_COLUMNS if c not in without]
    )
    world.to_csv(WORLD_RESULTS, index=False)
    shares.to_csv(NATIONAL_TIER_SHARES, index=False)
    balance.to_csv(WORLD_BALANCE)
    groups.to_csv(GROUP_RESULTS, index=False)

    w = world.iloc[0]
    print(
        f"World: tier {w['tier']} ({w['tier_name']}), relative results from "
        f"{w['n_included']} of {w['n_countries']} countries covering "
        f"{w['rel_coverage']:.1%} of protected land"
    )
    print("Share of protected land by national tier:")
    print(shares.to_string(index=False))
    print(
        f"\nWrote {WORLD_RESULTS}, {NATIONAL_TIER_SHARES}, {WORLD_BALANCE} and "
        f"{GROUP_RESULTS} ({len(groups)} groups)"
    )
