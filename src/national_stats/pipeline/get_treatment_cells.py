"""
Sample one country's treatment cells for the national run and save them, with their PA
tags, to NATIONAL_TREATMENT_CELLS_TEMPLATE (GeoParquet in GCS), and the counts that
sized the sample to NATIONAL_TREATMENT_COUNTS_TEMPLATE (JSON).

Treatment cells are 1 km land cells on the covariate stack's grid, fully inside the
country's protected land (checked at 50 m) and centered in the country, counted and
sampled in 100 km pieces (country_cells.sample_treatment_cells). The target is one
matched cell per 500 km² of protected land, at least 800, at most every interior cell.
Twice the target is drawn, in random order, for matching to top up from. Each cell is
tagged with the strictest IUCN category, the earliest designation year and the largest
PA polygon part of the PAs covering it (tag_treatment_cells).

The counts are saved for every country that reaches this step. A country with fewer
than MIN_TREATMENT_CELLS interior cells gets no relative results (relative_drop_reason):
it is recorded as dropped here (dropped_countries), which clears the records of the
later relative steps, and its treatment cells from an earlier run are deleted. Its
absolute results don't depend on this step. A country that fails with an error is
recorded too. Countries dropped by clean_country are skipped.

    python src/national_stats/pipeline/get_treatment_cells.py --country CRI
"""

from pathlib import Path
import argparse
import json
import sys

_SRC = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(_SRC))

import fsspec

from cells.get_control_cells import init_ee
from national_stats.country_cells import (
    interior_land_image,
    national_pas,
    protected_land,
    relative_drop_reason,
    sample_treatment_cells,
    tag_treatment_cells,
)
from national_stats.pipeline.clean_country import load_cleaned_country
from national_stats.pipeline.dropped_countries import (
    load_dropped_before,
    record_dropped,
    remove_outputs,
)
from sites.dropped_sites import failed_reason
from utils.variables import (
    GPD_CRS_PARQUET,
    NATIONAL_TREATMENT_CELLS_TEMPLATE,
    NATIONAL_TREATMENT_COUNTS_TEMPLATE,
    PROJECT,
)

STEP = "treatment_cells"


def load_treatment_counts(country):
    """The counts that sized the country's treatment sample (get_treatment_cells):
    n_protected and n_interior land cells, n_target and n_drawn."""
    with fsspec.open(NATIONAL_TREATMENT_COUNTS_TEMPLATE.format(country=country)) as f:
        return json.load(f)


def get_treatment_cells(country):
    """Sample, tag and save the country's treatment cells, and save their counts; return
    why the country is dropped from the relative steps, or None."""
    country_geom, country_shape, _ = load_cleaned_country(country)
    pas = national_pas(country_geom)
    protected = protected_land(pas)
    cells, counts = sample_treatment_cells(
        country, country_shape, protected, interior_land_image(protected)
    )
    counts_path = NATIONAL_TREATMENT_COUNTS_TEMPLATE.format(country=country)
    with fsspec.open(counts_path, "w") as f:
        json.dump({"country": country, **counts, "n_drawn": len(cells)}, f, indent=2)
    print(
        f"{country}: {counts['n_protected']:,} protected and {counts['n_interior']:,} "
        f"interior land cells, target {counts['n_target']}. Saved counts to "
        f"{counts_path}"
    )

    cells_path = NATIONAL_TREATMENT_CELLS_TEMPLATE.format(country=country)
    reason = relative_drop_reason(STEP, counts["n_interior"])
    if reason:
        remove_outputs([cells_path])
        return reason
    cells = tag_treatment_cells(cells, pas)
    cells.to_crs(GPD_CRS_PARQUET).to_parquet(cells_path)
    print(f"Saved {len(cells)} tagged treatment cells to {cells_path}")
    return None


def main(country):
    dropped_before = load_dropped_before(STEP, country)
    if dropped_before:
        print(f"Skipping {country}: dropped at {dropped_before}")
        return
    init_ee(PROJECT)
    try:
        reason = get_treatment_cells(country)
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
