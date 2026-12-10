"""
Relative effectiveness of a country's protected land from its matched cells, as
relative_effectiveness.py computes it for a site: per-cell scores of the matched cells on
the country's rasters (country_absolute.country_rasters), scored pairs with
regression-adjusted differences, and the country's results row.
"""

from concurrent.futures import ThreadPoolExecutor

import ee
import pandas as pd

from national_stats.country_cells import too_heavy
from relative_effectiveness.metrics_per_cell import (
    RelativeHabitatConditionAnalyzer,
    RelativeHabitatLossAnalyzer,
)
from relative_effectiveness.relative_effectiveness import (
    COLUMNS as SITE_COLUMNS,
    SCORE_NAMES,
)
from relative_effectiveness.relative_scores import (
    SCORE_COLS,
    START_HABITAT_COL,
    aggregate_site_relative_scores,
    build_match_df_with_score_diffs,
    regression_adjust_score_diffs,
)
from sites.site_selector import gdf_to_ee
from utils.retries import with_retries
from utils.variables import ANALYSIS_END_YR

# Results columns: relative_effectiveness.py's, with country in place of site_id
COLUMNS = ["country", *SITE_COLUMNS[1:]]
# Matched cells scored per request, to keep uploads under Earth Engine's 10 MB limit
SCORE_BATCH_SIZE = 2000
# Smallest batch a too-heavy batch is split into
MIN_SCORE_BATCH_SIZE = 250
# Score requests in flight at once
N_SCORE_WORKERS = 4

loss_analyzer = RelativeHabitatLossAnalyzer()
condition_analyzer = RelativeHabitatConditionAnalyzer()


def score_matched_cells(rasters, matched_cells, batch_size=SCORE_BATCH_SIZE):
    """Each matched cell's relative scores (SCORE_COLS) and start-habitat proportion,
    from the country's rasters (country_rasters), with geometry and cell_ID.
    matched_cells: match_cells.matched_cells_table. Scored in batches of batch_size
    cells, N_SCORE_WORKERS at a time, with retries; a batch too heavy to finish
    (too_heavy) is split in half, down to MIN_SCORE_BATCH_SIZE cells."""

    def score(batch):
        fc = gdf_to_ee(batch[["cell_ID", "geometry"]])
        scored = loss_analyzer.calc_area_scores_per_cell(
            rasters["habitat_end"], rasters["loss"], rasters["habitat_start"], fc
        )
        scored = condition_analyzer.calc_intactness_score_per_cell(
            rasters["intactness"], scored
        )
        scored = condition_analyzer.calc_condition_score_per_cell(scored)
        return ee.data.computeFeatures(
            {"expression": scored, "fileFormat": "GEOPANDAS_GEODATAFRAME"}
        )

    def run(batch, name):
        try:
            return [with_retries(score, batch, label=name)]
        except Exception as exc:
            if not too_heavy(exc) or len(batch) < 2 * MIN_SCORE_BATCH_SIZE:
                raise
            half = len(batch) // 2
            print(f"{name}: too heavy ({exc}); split in half", flush=True)
            return [
                *run(batch.iloc[:half], f"{name}.0"),
                *run(batch.iloc[half:], f"{name}.1"),
            ]

    batches = [
        matched_cells.iloc[i : i + batch_size]
        for i in range(0, len(matched_cells), batch_size)
    ]
    with ThreadPoolExecutor(N_SCORE_WORKERS) as executor:
        parts = [
            part
            for batch_parts in executor.map(
                lambda i: run(batches[i], f"Score batch {i}"), range(len(batches))
            )
            for part in batch_parts
        ]
    scored = pd.concat(parts, ignore_index=True).set_crs(epsg=4326)
    return scored[["geometry", "cell_ID", *SCORE_COLS, START_HABITAT_COL]]


def scored_pairs(scored_cells, match_df, matched_cells):
    """The matched pairs with both cells' scores and their differences, unadjusted and
    regression adjusted on the matched cells' covariates."""
    match_table = match_df.astype({"treat_cell_id": int, "control_cell_id": int})
    pairs = build_match_df_with_score_diffs(scored_cells, match_table)
    return regression_adjust_score_diffs(pairs, matched_cells)


def relative_row(country, pairs, start_yr):
    """The country's relative results row (COLUMNS, without error) from its scored
    pairs, as relative_effectiveness.py makes a site's."""
    _, scores = aggregate_site_relative_scores(pairs)
    return {
        "country": country,
        "start_year": start_yr,
        "end_year": ANALYSIS_END_YR,
        **{f"{name}_unadj": scores[name] for name in SCORE_NAMES},
        **{f"{name}_adj": scores[f"{name}_adj"] for name in SCORE_NAMES},
        "mean_pair_habitat_weight": scores["mean_pair_habitat_weight"],
        "regression_adjusted": pairs.attrs["regression_adjusted"],
    }
