"""
Absolute effectiveness of one country's protected land for the national run, as
absolute_effectiveness.py computes it for a site, over every protected pixel in the
country in 100 km pieces (country_absolute.analyze_country). Only land with land cover in
the start and end years counts; the rest is summed as no_land_cover_km2.

Saves to GCS:
- the absolute results row, with country in place of site_id, and the area and
  intactness sums for pooling countries (NATIONAL_ABSOLUTE_RESULTS_TEMPLATE, CSV);
- the same sums per tag code, packing each protected pixel's IUCN category, biome,
  designation year and size bin, for group results (country_absolute.tag_sums,
  NATIONAL_TAG_SUMS_TEMPLATE, parquet).

Needs only the cleaned country, so a country dropped from the relative steps still gets
absolute results. A country with no protected land under land cover gets no results: it
is recorded as dropped here (dropped_countries), and its results from an earlier run are
deleted. A country that fails with an error is recorded too. Countries dropped by
clean_country are skipped.

    python src/national_stats/pipeline/absolute_effectiveness.py --country CRI
"""

from pathlib import Path
import argparse
import sys

_SRC = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(_SRC))

import pandas as pd

from cells.get_control_cells import init_ee
from national_stats.country_absolute import (
    COLUMNS,
    SUM_COLUMNS,
    NoLandCoverError,
    analyze_country,
    tag_code_image,
    tag_sums,
)
from national_stats.country_cells import national_pas, protected_land
from national_stats.pipeline.clean_country import load_cleaned_country
from national_stats.pipeline.dropped_countries import (
    load_dropped_before,
    record_dropped,
    remove_outputs,
)
from sites.dropped_sites import failed_reason
from utils.variables import (
    ANALYSIS_START_YR,
    NATIONAL_ABSOLUTE_RESULTS_TEMPLATE,
    NATIONAL_TAG_SUMS_TEMPLATE,
    PROJECT,
)

STEP = "absolute_effectiveness"
# Largest relative gap between the tag codes' land and the country's
MAX_TAG_LAND_GAP = 1e-6


def absolute_effectiveness(country):
    """Compute and save the country's absolute results row and tag sums; return why the
    country is dropped, or None."""
    country_geom, country_shape, _ = load_cleaned_country(country)
    pas = national_pas(country_geom)
    protected = protected_land(pas)
    results_path = NATIONAL_ABSOLUTE_RESULTS_TEMPLATE.format(country=country)
    tag_sums_path = NATIONAL_TAG_SUMS_TEMPLATE.format(country=country)
    try:
        row = analyze_country(country, ANALYSIS_START_YR, country_shape, protected)
    except NoLandCoverError as exc:
        remove_outputs([results_path, tag_sums_path])
        return str(exc)
    tag_table = tag_sums(
        ANALYSIS_START_YR, country_shape, protected, tag_code_image(pas)
    )
    # The codes' sums add up to the country's
    gap = abs(tag_table["land_km2"].sum() / row["land_km2"] - 1)
    if gap > MAX_TAG_LAND_GAP:
        raise ValueError(f"Tag sums' land differs from the country's by {gap:.2e}")

    pd.DataFrame([row]).reindex(columns=[*COLUMNS, *SUM_COLUMNS]).to_csv(
        results_path, index=False
    )
    tag_table.to_parquet(tag_sums_path, index=False)
    print(
        f"{country}: {row['land_km2']:,.0f} km² of protected land "
        f"({row['no_land_cover_km2']:,.1f} km² without land cover left out), "
        f"condition {row['condition']:.4f}, loss {row['loss']:.4f}, "
        f"{len(tag_table)} tag codes. Saved to {results_path} and {tag_sums_path}"
    )
    return None


def main(country):
    dropped_before = load_dropped_before(STEP, country)
    if dropped_before:
        print(f"Skipping {country}: dropped at {dropped_before}")
        return
    init_ee(PROJECT)
    try:
        reason = absolute_effectiveness(country)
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
