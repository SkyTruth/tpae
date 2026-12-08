"""
Sample one country's control cells for the national run and save them to
NATIONAL_CONTROL_CELLS_TEMPLATE (GeoParquet in GCS).

Control cells are 1 km cells from the control mask (country_cells.control_land_image):
no protected land, at least 10 km from PA and OECM polygon parts with at least 100 km²
of land, mostly land, and with every covariate (country_cells.sample_control_cells).
- In the country: anywhere, 10 per target treatment cell (get_treatment_cells), at least
  4,000, with no cap.
- Across the border: in neighbouring countries within 200 km, as many but at most
  10,000; matching uses them only for treatment cells with no match in the country.
Each sample is on the 3 km grid, or on the 1 km grid where the 3 km grid can't supply
the controls requested.

A country with no control cells gets no relative results (relative_drop_reason): it is
recorded as dropped here (dropped_countries), which clears the records of the later
relative steps, and its control cells from an earlier run are deleted. A country that
fails with an error is recorded too. Countries dropped at clean_country or
get_treatment_cells are skipped.

    python src/national_stats/pipeline/get_control_cells.py --country CRI
"""

from pathlib import Path
import argparse
import sys

_SRC = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(_SRC))

from cells.get_control_cells import init_ee
from national_stats.country_cells import relative_drop_reason, sample_control_cells
from national_stats.pipeline.clean_country import load_cleaned_country
from national_stats.pipeline.dropped_countries import (
    load_dropped_before,
    record_dropped,
    remove_outputs,
)
from national_stats.pipeline.get_treatment_cells import load_treatment_counts
from sites.dropped_sites import failed_reason
from utils.variables import GPD_CRS_PARQUET, NATIONAL_CONTROL_CELLS_TEMPLATE, PROJECT

STEP = "control_cells"


def get_control_cells(country):
    """Sample and save the country's control cells; return why the country is dropped
    from the relative steps, or None."""
    country_geom, country_shape, _ = load_cleaned_country(country)
    # Sized by the target, not the cells drawn
    n_target = load_treatment_counts(country)["n_target"]
    cells = sample_control_cells(country, country_geom, country_shape, n_target)
    cells_path = NATIONAL_CONTROL_CELLS_TEMPLATE.format(country=country)
    reason = relative_drop_reason(STEP, len(cells))
    if reason:
        remove_outputs([cells_path])
        return reason
    cells.to_crs(GPD_CRS_PARQUET).to_parquet(cells_path)
    print(f"{country}: saved {len(cells)} control cells to {cells_path}")
    return None


def main(country):
    dropped_before = load_dropped_before(STEP, country)
    if dropped_before:
        print(f"Skipping {country}: dropped at {dropped_before}")
        return
    init_ee(PROJECT)
    try:
        reason = get_control_cells(country)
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
