"""
Clean one country for the national run and save it to NATIONAL_COUNTRY_GEOMS_TEMPLATE
(GeoParquet in GCS), with a summary of the run (NATIONAL_COUNTRY_GEOMS_META_TEMPLATE,
JSON) and the attributes of its PAs (NATIONAL_PA_TABLE_TEMPLATE).

The boundary is the country's geoBoundaries ADM0 feature(s), with parts past ±180° of
longitude moved to the other side, then cleaned as sites are
(country_cells.load_country): repaired, and only its polygon parts kept. Its PAs are
country_cells.national_pas: every PA that intersects the boundary, dated (designated
1–2017) or re-dated (undated, or dated 2018 or later). The parent country is the most
common PRNT_ISO3 of the country's own PAs (parent_iso3).

A country with no PAs is recorded as dropped (dropped_countries), which clears every
later step's records, and its outputs from an earlier run are deleted. So is a country
that fails with an error, whose outputs are kept.

    python src/national_stats/pipeline/clean_country.py --country CRI
"""

from datetime import datetime, timezone
from pathlib import Path
import argparse
import json
import sys

_SRC = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(_SRC))

import ee
import fsspec
import geopandas as gpd

from cells.export_control_mask import CONTROL_MASK_ASSET_ID
from cells.get_control_cells import init_ee
from national_stats.country_cells import (
    COUNTRY_BOUNDARIES_ASSET_ID,
    country_features,
    load_country,
    national_pas,
    pa_table,
    parent_iso3,
)
from national_stats.pipeline.dropped_countries import record_dropped, remove_outputs
from sites.dropped_sites import failed_reason
from utils.retries import with_retries
from utils.variables import (
    GPD_CRS_PARQUET,
    NATIONAL_COUNTRY_GEOMS_META_TEMPLATE,
    NATIONAL_COUNTRY_GEOMS_TEMPLATE,
    NATIONAL_PA_TABLE_TEMPLATE,
    PAS_ASSET_ID,
    PROJECT,
)

STEP = "clean_country"


def output_paths(country):
    """GCS paths of the country's cleaned boundary, run summary and PA table."""
    return [
        template.format(country=country)
        for template in (
            NATIONAL_COUNTRY_GEOMS_TEMPLATE,
            NATIONAL_COUNTRY_GEOMS_META_TEMPLATE,
            NATIONAL_PA_TABLE_TEMPLATE,
        )
    ]


def load_cleaned_country(country):
    """The country saved by clean_country: its Earth Engine geometry (country_features,
    server side), its cleaned shapely boundary (EPSG:4326), and its row (country,
    parent_iso3)."""
    row = gpd.read_parquet(NATIONAL_COUNTRY_GEOMS_TEMPLATE.format(country=country))
    return country_features(country).geometry(), row.geometry.iloc[0], row.iloc[0]


def clean_country(country):
    """Clean and save the country, its PAs' attributes and a summary of the run; return
    why it is dropped, or None."""
    wdpa = with_retries(ee.data.getAsset, PAS_ASSET_ID, label="WDPA asset")
    wdpa_update_time = wdpa["updateTime"]
    mask = with_retries(ee.data.getAsset, CONTROL_MASK_ASSET_ID, label="Control mask")
    mask_wdpa_update_time = mask["properties"].get("wdpa_update_time")
    if mask_wdpa_update_time != wdpa_update_time:
        print(
            f"Warning: WDPA was updated at {wdpa_update_time}, but {CONTROL_MASK_ASSET_ID} "
            f"was built from the release updated at {mask_wdpa_update_time}"
        )

    country_geom, boundary = load_country(country)
    pa_attrs = pa_table(national_pas(country_geom))
    if pa_attrs.empty:
        remove_outputs(output_paths(country))
        return "no PAs"

    geoms_path, meta_path, pa_table_path = output_paths(country)
    prnt_iso3 = parent_iso3(pa_attrs, country)
    gpd.GeoDataFrame(
        {"country": [country], "parent_iso3": [prnt_iso3]},
        geometry=[boundary],
        crs="EPSG:4326",
    ).to_crs(GPD_CRS_PARQUET).to_parquet(geoms_path)
    pa_attrs.to_parquet(pa_table_path, index=False)
    n_features = pa_attrs["layer"].value_counts()
    meta = {
        "country": country,
        "created_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "boundaries_asset_id": COUNTRY_BOUNDARIES_ASSET_ID,
        "wdpa_asset_id": PAS_ASSET_ID,
        "wdpa_update_time": wdpa_update_time,
        "n_pa_features": {layer: int(n) for layer, n in n_features.items()},
    }
    with fsspec.open(meta_path, "w") as f:
        json.dump(meta, f, indent=2)
    print(
        f"{country}: {len(pa_attrs)} PA feature(s) "
        f"({', '.join(f'{n} {layer}' for layer, n in n_features.items())}), "
        f"parent country {prnt_iso3}. Saved to {geoms_path}, {meta_path} and "
        f"{pa_table_path}"
    )
    return None


def main(country):
    init_ee(PROJECT)
    try:
        reason = clean_country(country)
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
