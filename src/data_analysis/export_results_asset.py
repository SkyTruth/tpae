"""
Earth Engine asset for mapping the site-level global run: every eligible site's
outline from site_geoms.parquet, simplified by up to SIMPLIFY_M, with its row of
cleaned_results.csv, or for a dropped site the step and reason (dropped_sites.csv),
and a few WDPA attributes (WDPA_COLS). True/False columns become 1/0.

Writes the table as a CSV to STAGING_CSV, then ingests it into ASSET_ID, replacing
any earlier version.

Usage: python src/data_analysis/export_results_asset.py
"""

from pathlib import Path
import os
import sys

# Show only gRPC errors (gcsfs loads gRPC, which logs each worker start)
os.environ.setdefault("GRPC_VERBOSITY", "ERROR")

_SRC = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(_SRC))

import ee
import geopandas as gpd
import numpy as np
import pandas as pd
import shapely

from covariates.export_covariate_stack import wait_for_task
from utils.variables import GLOBAL_RESULTS_PREFIX, PROJECT

ASSET_ID = f"projects/{PROJECT}/assets/site_results"
STAGING_CSV = f"{GLOBAL_RESULTS_PREFIX}ee_upload/site_results.csv"
# Largest boundary shift (m) from simplifying outlines
SIMPLIFY_M = 100
METERS_PER_DEGREE = 111_320
# Decimal places of coordinates in the CSV (about 0.1 m)
COORD_DECIMALS = 6
# WDPA attributes kept for the app
WDPA_COLS = [
    "NAME_ENG",
    "DESIG_ENG",
    "DESIG_TYPE",
    "STATUS_YR",
    "GOV_TYPE",
    "REALM",
    "GIS_AREA",
    "SITE_PID",
]
# site_geoms columns that cleaned_results.csv also has, by their cleaned_results names
SHARED_COLS = {
    "chunk": "chunk",
    "NAME": "name",
    "ISO3": "iso3",
    "IUCN_CAT": "iucn_cat",
    "start_yr": "start_year",
}


def simplified_wkt(geoms):
    """WKT of geoms (EPSG:4326 GeoSeries), simplified by up to SIMPLIFY_M and valid."""
    simple = shapely.simplify(
        np.asarray(geoms), SIMPLIFY_M / METERS_PER_DEGREE, preserve_topology=True
    )
    # Simplifying can make outlines self-intersect; repair, keeping polygons only
    valid = shapely.make_valid(simple, method="structure", keep_collapsed=False)
    polygon_types = [shapely.GeometryType.POLYGON, shapely.GeometryType.MULTIPOLYGON]
    assert np.isin(shapely.get_type_id(valid), polygon_types).all()
    assert not shapely.is_empty(valid).any()
    return pd.Series(
        shapely.to_wkt(valid, rounding_precision=COORD_DECIMALS), index=geoms.index
    )


def site_table():
    """One row per eligible site, indexed by site_id: the cleaned_results.csv columns
    (blank for dropped sites), drop_step and drop_reason (blank for kept sites),
    WDPA_COLS, and geometry as WKT."""
    geoms = gpd.read_parquet(
        f"{GLOBAL_RESULTS_PREFIX}site_geoms.parquet",
        columns=["site_id", *SHARED_COLS, *WDPA_COLS, "geometry"],
    ).set_index("site_id")
    results = pd.read_csv(f"{GLOBAL_RESULTS_PREFIX}cleaned_results.csv").set_index(
        "site_id"
    )
    # A site that failed both effectiveness steps has two rows
    dropped = (
        pd.read_csv(f"{GLOBAL_RESULTS_PREFIX}dropped_sites.csv")
        .groupby("site_id")
        .agg(
            drop_step=("step", ", ".join),
            drop_reason=("reason", lambda reasons: "; ".join(reasons.unique())),
        )
    )
    # Every eligible site is either kept or dropped
    assert geoms.index.is_unique and results.index.is_unique
    assert results.index.intersection(dropped.index).empty
    kept_or_dropped = results.index.append(dropped.index).sort_values()
    assert geoms.index.sort_values().equals(kept_or_dropped)

    shared = geoms[list(SHARED_COLS)].rename(columns=SHARED_COLS)
    assert (results[shared.columns] == shared.loc[results.index]).all().all()
    table = (
        shared.join(results.drop(columns=shared.columns))
        .join(dropped)
        .join(geoms[WDPA_COLS])
    )
    # Whole numbers and flags as integers, blank for dropped sites
    ints = results.select_dtypes(["bool", "int64"]).columns
    table[ints] = table[ints].astype(float).astype("Int64")
    table["geometry"] = simplified_wkt(geoms.geometry)
    return table


def ingest(table, csv_path=STAGING_CSV, asset_id=ASSET_ID):
    """Write table to csv_path and start ingesting it into asset_id; return the
    task ID."""
    table.to_csv(csv_path)
    manifest = {
        "name": asset_id,
        "sources": [
            {
                "uris": [csv_path],
                "primaryGeometryColumn": "geometry",
                "crs": "EPSG:4326",
                # Straight edges in latitude/longitude, as the run used them
                "geodesic": False,
            }
        ],
        "properties": {"simplify_m": SIMPLIFY_M},
    }
    request_id = ee.data.newTaskId()[0]
    response = ee.data.startTableIngestion(request_id, manifest, allow_overwrite=True)
    task_id = response["id"]
    print(f"Started ingesting {csv_path} into {asset_id} (task {task_id})")
    return task_id


if __name__ == "__main__":
    ee.Initialize(project=PROJECT)
    table = site_table()
    print(f"{len(table):,} sites, {table['drop_step'].notna().sum():,} dropped")
    wait_for_task(ingest(table), "Ingestion")
