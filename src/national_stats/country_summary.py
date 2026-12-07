"""
What one country contributes to aggregation (aggregate.py), from its matching results,
scored pairs and matched cells: match diagnostics and gate, signed covariate balance,
relative estimates with SEs and CIs, and avoided habitat loss. The same is computed for
each group of treatment cells by tag (country × group), with the group's own diagnostics
and gate (national_stats_plan.md, Balance at aggregate levels).

Estimates and CIs are those of data_analysis.relative_uncertainty (BLOCK_M blocks), with
the country's sampling fraction for the finite population correction. A group keeps the
country's regression slopes, fit on all its matched controls.
"""

import numpy as np
import pandas as pd

from data_analysis.cleaned_results import BLOCK_M, RULES
from data_analysis.relative_uncertainty import loss_pair_counts, relative_cis
from matching.diagnostics import (
    DIAGNOSTIC_COLUMNS,
    evaluate_covariate_balance,
    site_diagnostics_row,
)
from utils.variables import BALANCED_SMD_THRESHOLD, COVARIATES, GPD_CRS_METERS

# Fields of each estimate (relative_cis)
CI_FIELDS = ["estimate", "se", "df", "lo", "hi"]
# Score differences of the scored pairs; NaN leaves a pair out of every estimate
DIFF_COLUMNS = [
    "condition_score_diff",
    "condition_score_diff_adj",
    "loss_score_diff",
    "loss_score_diff_adj",
]
# Match gate checks, as in cleaned_results.py
GATE_COLUMNS = ["balanced", "representative", "enough_matched", "scores_in_range"]


def ci_cells(matched_cells):
    """Matched cells' covariates and centroids (x, y in metres), indexed by cell_ID, as
    relative_uncertainty reads them. matched_cells: GeoDataFrame with cell_ID,
    COVARIATES and geometry."""
    centroids = matched_cells.geometry.to_crs(GPD_CRS_METERS).centroid
    return (
        pd.DataFrame(matched_cells.drop(columns="geometry"))
        .assign(x=centroids.x.to_numpy(), y=centroids.y.to_numpy())
        .set_index("cell_ID")
    )


def avoided_loss_pairs(pairs):
    """pairs with the loss columns under the condition columns' names. relative_cis
    weights condition pairs by 1/k only, so its condition result is then the mean
    adjusted loss difference with match weights only: the share of land whose habitat
    loss was avoided over the window."""
    return pairs.assign(
        treat_condition_score=pairs["treat_loss_score"],
        control_condition_score=pairs["control_loss_score"],
        condition_score_diff=pairs["loss_score_diff"],
        condition_score_diff_adj=pairs["loss_score_diff_adj"],
    )


def relative_summary(pairs, cells, f):
    """Estimate, SE, df and CI (CI_FIELDS) of relative condition, relative loss and
    avoided loss, with sampling fraction f, and the loss pair counts and mean pair
    habitat weight. pairs: scored pairs (pairs left out have NaN DIFF_COLUMNS);
    cells: ci_cells."""
    cis = relative_cis(pairs, cells, f, BLOCK_M)
    cis["avoided_loss"] = relative_cis(avoided_loss_pairs(pairs), cells, f, BLOCK_M)[
        "condition"
    ]
    n_loss_pairs, effective_loss_pairs = loss_pair_counts(pairs)
    used = pairs["condition_score_diff_adj"].notna()
    return {
        **{
            f"{name}_{field}": value
            for name, values in cis.items()
            for field, value in zip(CI_FIELDS, values)
        },
        "loss_pairs": n_loss_pairs,
        "effective_loss_pairs": effective_loss_pairs,
        # As aggregate_site_relative_scores reports it: the plain mean over pairs
        "mean_pair_habitat_weight": pairs.loc[used, "pair_habitat_weight"].mean(),
    }


def gate_checks(diagnostics, scores):
    """The match gate of cleaned_results.py (GATE_COLUMNS)."""
    estimates = [scores["condition_estimate"], scores["loss_estimate"]]
    return {
        "balanced": diagnostics["n_covariates_balanced"] == len(COVARIATES),
        "representative": diagnostics["matched_vs_all_treat_smd"]
        <= BALANCED_SMD_THRESHOLD,
        "enough_matched": diagnostics["n_matched_treat"] >= RULES["min_matched_treat"],
        # A missing estimate isn't out of range
        "scores_in_range": not any(abs(e) > 1 for e in estimates),
    }


def summary_row(match_df, treat_df, cells_df, pairs, cells, f):
    """Diagnostics (site_diagnostics_row), mean covariates of the treatment cells,
    signed SMD after matching of each covariate, relative_summary and gate_checks of
    one set of matches; relative estimates are NaN and the gate fails without
    matches."""
    diagnostics = site_diagnostics_row(match_df, treat_df, cells_df, None)
    row = {col: diagnostics[col] for col in DIAGNOSTIC_COLUMNS if col != "site_id"}
    # Mean covariates of the treatment cells, for comparing covered and uncovered land
    treat = cells_df[cells_df["protected"] == 1]
    row.update({f"treat_mean_{cov}": treat[cov].mean() for cov in COVARIATES})
    if not len(match_df):
        return {**row, **dict.fromkeys(GATE_COLUMNS, False)}
    balance = evaluate_covariate_balance(match_df, cells_df).set_index("covariate")
    row.update(
        {f"smd_after_{cov}": balance.loc[cov, "smd_after"] for cov in COVARIATES}
    )
    scores = relative_summary(pairs, cells, f)
    return {**row, **scores, **gate_checks(diagnostics, scores)}


def country_summary(match_df, treat_df, cells_df, pairs, matched_cells, f, area_km2):
    """The country's summary_row, with its protected land area_km2 and sampling
    fraction f. match_df, treat_df, cells_df: from match_country_cells (cells used);
    pairs: scored pairs with adjusted differences; matched_cells: as for ci_cells."""
    row = summary_row(match_df, treat_df, cells_df, pairs, ci_cells(matched_cells), f)
    return {"area_km2": area_km2, "sampling_fraction": f, **row}


def group_summaries(tags, land, match_df, treat_df, cells_df, pairs, matched_cells, f):
    """summary_row of each country × group, for each tag, weighted by the group's
    protected land.

    tags: DataFrame of tag columns (e.g. iucn_cat, biome) indexed by treatment cell_ID;
    land: the country's protected land (km²) indexed by (tag, group), with every tag
    in tags (country_absolute.group_land). A group's diagnostics use its treatment
    cells and all the country's controls. A group with land but no treatment cells
    gets a row without relative results, so it counts against coverage. One row per
    tag and group (tag, group, area_km2, cell_share, land_share, ...); cell_share over
    land_share shows how well the treatment cells cover the group.
    """
    cells = ci_cells(matched_cells)
    treat_ids = cells_df.loc[cells_df["protected"] == 1, "cell_ID"].to_numpy()
    rows = []
    for tag in tags.columns:
        group_of = tags[tag].reindex(treat_ids)
        cell_ids = group_of.groupby(group_of).groups
        tag_land = land[tag]
        for group in tag_land.index.union(list(cell_ids)):
            ids = cell_ids.get(group, [])
            area = tag_land.get(group, 0.0)
            row = {
                "tag": tag,
                "group": group,
                "area_km2": area,
                "cell_share": len(ids) / len(treat_ids),
                "land_share": area / tag_land.sum(),
            }
            if not len(ids):
                rows.append({**row, "n_matched_treat": 0})
                continue
            in_group = pairs["treat_cell_id"].isin(ids)
            group_pairs = pairs.copy()
            group_pairs.loc[~in_group, DIFF_COLUMNS] = np.nan
            row.update(
                summary_row(
                    match_df[match_df["treat_cell_id"].isin(ids)],
                    treat_df[treat_df["cell_ID"].isin(ids)],
                    cells_df[
                        (cells_df["protected"] == 0) | cells_df["cell_ID"].isin(ids)
                    ],
                    group_pairs,
                    cells,
                    f,
                )
            )
            rows.append(row)
    return pd.DataFrame(rows)
