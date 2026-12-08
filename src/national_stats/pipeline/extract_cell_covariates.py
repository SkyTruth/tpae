"""
Extract the covariates of one country's treatment and control cells for the national
run and save them to NATIONAL_CELL_COVARIATES_TEMPLATE (parquet in GCS).

The cells are the saved treatment then control cells, with sequential cell_IDs
(load_country_cells, as cells.load_all_cells.build_site_cells numbers a site's), so
every step that rebuilds them gets the same IDs. Each cell's covariates, country,
ecoregion and biome are read from the covariate stack in tiles, as the site run's
extract_cell_covariates.py does, and water cells and cells missing a value are dropped
(country_cells.extract_country_covariates).

A country with fewer than MIN_TREATMENT_CELLS treatment cells left gets no relative
results (relative_drop_reason): it is recorded as dropped here (dropped_countries),
which clears the records of the later relative steps, and its covariates from an
earlier run are deleted. A country that fails with an error is recorded too. Countries
dropped at an earlier relative step are skipped.

    python src/national_stats/pipeline/extract_cell_covariates.py --country CRI
"""

from pathlib import Path
import argparse
import sys

_SRC = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(_SRC))

import geopandas as gpd

from cells.get_control_cells import init_ee
from cells.load_all_cells import build_site_cells
from national_stats.country_cells import (
    extract_country_covariates,
    relative_drop_reason,
)
from national_stats.pipeline.dropped_countries import (
    load_dropped_before,
    record_dropped,
    remove_outputs,
)
from sites.dropped_sites import failed_reason
from utils.variables import (
    NATIONAL_CELL_COVARIATES_TEMPLATE,
    NATIONAL_CONTROL_CELLS_TEMPLATE,
    NATIONAL_TREATMENT_CELLS_TEMPLATE,
    PROJECT,
)

STEP = "covariates"


def load_country_cells(country):
    """The country's saved treatment then control cells, with sequential cell_IDs
    (build_site_cells, EPSG:4326)."""
    return build_site_cells(
        country,
        gpd.read_parquet(NATIONAL_TREATMENT_CELLS_TEMPLATE.format(country=country)),
        gpd.read_parquet(NATIONAL_CONTROL_CELLS_TEMPLATE.format(country=country)),
    )


def extract_cell_covariates(country):
    """Extract and save the covariates of the country's cells; return why the country
    is dropped from the relative steps, or None."""
    cells_df = extract_country_covariates(load_country_cells(country))
    n_treatment = int((cells_df["protected"] == 1).sum())
    n_control = int((cells_df["protected"] == 0).sum())
    print(f"{country}: {n_treatment} treatment and {n_control} control cells kept")
    covariates_path = NATIONAL_CELL_COVARIATES_TEMPLATE.format(country=country)
    reason = relative_drop_reason(STEP, n_treatment)
    if reason:
        remove_outputs([covariates_path])
        return reason
    cells_df.to_parquet(covariates_path, index=False)
    print(f"Saved covariates to {covariates_path}")
    return None


def main(country):
    dropped_before = load_dropped_before(STEP, country)
    if dropped_before:
        print(f"Skipping {country}: dropped at {dropped_before}")
        return
    init_ee(PROJECT)
    try:
        reason = extract_cell_covariates(country)
    except Exception as exc:
        record_dropped(STEP, country, failed_reason(exc))
        raise
    record_dropped(STEP, country, reason)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument(
        "--country", required=True, help="ISO3 code (shapeGroup in geoBoundaries ADM0)"
    )
    main(parser.parse_args().country.upper())
