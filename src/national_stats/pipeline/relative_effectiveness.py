"""
Relative effectiveness of one country's protected land for the national run, from its
matched cells (MDM_match_cells.py), as relative_effectiveness.py computes it for a site
(country_relative):
- each matched cell is scored on the country's rasters (country_absolute.country_rasters)
  in batches of SCORE_BATCH_SIZE, a fixed size since a few cells' scores differ slightly
  with the batch they're in;
- treatment-minus-control score differences of the matched pairs, regression adjusted on
  the matched cells' covariates;
- the country's relative results row (country in place of site_id).

Saves the scored pairs to NATIONAL_SCORED_PAIRS_TEMPLATE (parquet in GCS) and the row to
NATIONAL_RELATIVE_RESULTS_TEMPLATE (CSV). A country that fails with an error is recorded
as dropped (dropped_countries). Countries dropped at an earlier relative step are skipped.

    python src/national_stats/pipeline/relative_effectiveness.py --country CRI
"""

from pathlib import Path
import argparse
import sys

_SRC = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(_SRC))

import geopandas as gpd
import pandas as pd

from cells.get_control_cells import init_ee
from national_stats.country_absolute import country_rasters
from national_stats.country_relative import (
    COLUMNS,
    relative_row,
    score_matched_cells,
    scored_pairs,
)
from national_stats.pipeline.clean_country import load_cleaned_country
from national_stats.pipeline.dropped_countries import (
    load_dropped_before,
    record_dropped,
)
from sites.site_selector import bounds_region
from sites.dropped_sites import failed_reason
from utils.variables import (
    ANALYSIS_START_YR,
    KERNEL_RADIUS_M,
    NATIONAL_MATCH_TABLE_TEMPLATE,
    NATIONAL_MATCHED_CELLS_TEMPLATE,
    NATIONAL_RELATIVE_RESULTS_TEMPLATE,
    NATIONAL_SCORED_PAIRS_TEMPLATE,
    PROJECT,
)

STEP = "relative_effectiveness"


def relative_effectiveness(country):
    """Score the country's matched cells and pairs, and save the scored pairs and the
    relative results row."""
    _, country_shape, _ = load_cleaned_country(country)
    matched = gpd.read_parquet(NATIONAL_MATCHED_CELLS_TEMPLATE.format(country=country))
    match_df = pd.read_parquet(NATIONAL_MATCH_TABLE_TEMPLATE.format(country=country))
    # Rasters read within the country and the intactness kernel's reach
    rasters = country_rasters(
        bounds_region(country_shape, KERNEL_RADIUS_M), ANALYSIS_START_YR
    )
    pairs = scored_pairs(score_matched_cells(rasters, matched), match_df, matched)
    row = relative_row(country, pairs, ANALYSIS_START_YR)

    pairs_path = NATIONAL_SCORED_PAIRS_TEMPLATE.format(country=country)
    results_path = NATIONAL_RELATIVE_RESULTS_TEMPLATE.format(country=country)
    pairs.to_parquet(pairs_path, index=False)
    pd.DataFrame([row]).reindex(columns=COLUMNS).to_csv(results_path, index=False)
    print(
        f"{country}: {len(pairs)} scored pairs, relative condition "
        f"{row['condition_adj']:.4f} and loss {row['loss_adj']:.4f} (adjusted). "
        f"Saved to {pairs_path} and {results_path}"
    )


def main(country):
    dropped_before = load_dropped_before(STEP, country)
    if dropped_before:
        print(f"Skipping {country}: dropped at {dropped_before}")
        return
    init_ee(PROJECT)
    try:
        relative_effectiveness(country)
    except Exception as exc:
        record_dropped(STEP, country, failed_reason(exc))
        raise
    record_dropped(STEP, country)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument(
        "--country", required=True, help="ISO3 code (shapeGroup in geoBoundaries ADM0)"
    )
    main(parser.parse_args().country.upper())
