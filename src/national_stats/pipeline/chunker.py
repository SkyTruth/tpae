"""
List every country for the national run, one per chunk, and save each country's chunk to
NATIONAL_CHUNKS (Parquet in GCS) and the index of the last chunk to NATIONAL_CHUNKS_META
(JSON). Chunks are numbered from 0: chunk n is the n-th country.

Countries are the features of COUNTRY_BOUNDARIES_ASSET_ID (geoBoundaries ADM0, by
shapeGroup), sorted by area, largest first, so the longest-running countries start first
when tasks start in chunk order. Each step script runs one country (--country), and
load_chunk_country gives the country of a chunk.

Run once, before clean_country.py. The table records the WDPA release and boundaries
asset, which every country's clean_country summary must match (unchunker.py).

    python src/national_stats/pipeline/chunker.py
"""

from pathlib import Path
import json
import sys

_SRC = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(_SRC))

import ee
import fsspec
import pandas as pd

from cells.get_control_cells import init_ee
from national_stats.country_cells import (
    COUNTRY_BOUNDARIES_ASSET_ID,
    COUNTRY_ISO3_PROPERTY,
)
from utils.retries import with_retries
from utils.variables import (
    NATIONAL_CHUNKS,
    NATIONAL_CHUNKS_META,
    PAS_ASSET_ID,
    PROJECT,
)

# Largest error (m) of the boundary areas that order the chunks
AREA_MAX_ERROR_M = 1000


def country_areas():
    """One row per country: country (ISO3), name, and area_km2 (geodesic)."""
    areas = ee.FeatureCollection(COUNTRY_BOUNDARIES_ASSET_ID).map(
        lambda f: ee.Feature(
            None,
            {
                "country": f.get(COUNTRY_ISO3_PROPERTY),
                "name": f.get("shapeName"),
                "area_km2": f.geometry().area(AREA_MAX_ERROR_M).divide(1e6),
            },
        )
    )
    table = with_retries(
        ee.data.computeFeatures,
        {"expression": areas, "fileFormat": "PANDAS_DATAFRAME"},
        label="Country areas",
    )
    # A country with more than one feature gets their total area
    return table.groupby("country", as_index=False).agg(
        name=("name", "first"), area_km2=("area_km2", "sum")
    )


def save_chunks(chunks_path=NATIONAL_CHUNKS, meta_path=NATIONAL_CHUNKS_META):
    """Assign every country to its own chunk, largest first, and save the table and the
    last chunk index."""
    init_ee(PROJECT)
    wdpa = with_retries(ee.data.getAsset, PAS_ASSET_ID, label="WDPA asset")
    countries = (
        country_areas()
        .sort_values(["area_km2", "country"], ascending=[False, True])
        .reset_index(drop=True)
    )
    countries.insert(1, "chunk", range(len(countries)))
    countries["boundaries_asset_id"] = COUNTRY_BOUNDARIES_ASSET_ID
    countries["wdpa_update_time"] = wdpa["updateTime"]

    countries.to_parquet(chunks_path, index=False)
    last_chunk_index = len(countries) - 1
    with fsspec.open(meta_path, "w") as f:
        json.dump({"last_chunk_index": last_chunk_index}, f, indent=2)
    largest = ", ".join(countries["country"].head(5))
    print(
        f"Saved {len(countries)} countries in chunks 0–{last_chunk_index} (largest "
        f"first: {largest}, …) to {chunks_path}, and the last chunk index to "
        f"{meta_path}"
    )
    return countries


def load_chunk_country(chunk, chunks_path=NATIONAL_CHUNKS):
    """ISO3 of the country in chunk."""
    chunks = pd.read_parquet(chunks_path, columns=["country", "chunk"])
    return chunks.loc[chunks["chunk"] == chunk, "country"].item()


if __name__ == "__main__":
    save_chunks()
