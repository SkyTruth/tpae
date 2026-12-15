"""
Country boundary, protected areas, protected land, and treatment and control cells for
national statistics, where all of a country's protected land is analyzed as one site.

Same rules as get_treatment_cells.py, get_control_cells.py and
extract_cell_covariates.py, with the country as the region of every Earth Engine step.
PAs are not clipped to the country.
"""

from concurrent.futures import ThreadPoolExecutor
import math

import ee
import geopandas as gpd
import numpy as np
import pandas as pd
import shapely
from shapely.affinity import translate
from shapely.geometry import mapping, shape

from cells.export_control_mask import MERCATOR_CRS, load_control_mask, polygon_parts
from cells.get_control_cells import calc_n_control_samples, points_to_cells
from cells.get_treatment_cells import land_mask
from covariates.cell_features import (
    TILE_PX,
    covariate_image,
    drop_invalid_cells,
    extract_covariates,
    stack_pixels,
)
from covariates.export_covariate_stack import load_covariate_stack
from matching.match_cells import match_treatment_control_mdm
from sites.chunker import SITE_STATUSES
from sites.clean_sites import polygonal_part
from sites.site_selector import bounds_region, site_chunks
from utils.retries import with_retries
from utils.variables import (
    ANALYSIS_START_YR,
    CELL_SIZE_M,
    CONTROL_OUTER_BUFFER_M,
    CONTROL_SPACING_M,
    COVARIATES,
    EE_CRS_METERS,
    EE_N_WORKERS,
    GPD_CRS_METERS,
    INTACTNESS_CHUNK_KM,
    MAB_DESIGNATION,
    MAX_PIXELS,
    MIN_LAND_FRACTION,
    MIN_TREATMENT_CELLS,
    PAS_ASSET_ID,
    PROJECT,
    RAND_SEED,
    SITE_REALMS,
)

# Country boundaries, one feature per country (ISO3 code in COUNTRY_ISO3_PROPERTY)
COUNTRY_BOUNDARIES_ASSET_ID = "WM/geoLab/geoBoundaries/600/ADM0"
COUNTRY_ISO3_PROPERTY = "shapeGroup"
# Pixel size (m) of the protected land used to find cells fully inside it
INTERIOR_SCALE_M = 50
# tileScale of requests that read interior_land_image, to fit its 50 m pixels in memory
INTERIOR_TILE_SCALE = 16
# WDPA as of December 2017, an Earth Engine asset not in the Data Catalog
SNAPSHOT_ASSET_ID = "WCMC/WDPA/201712/polygons"
# MARINE codes of Terrestrial (0) and Coastal (1) PAs in the snapshot's older schema
SNAPSHOT_REALMS = ["0", "1"]
# Web Mercator pixel size (m) and reach (pixels) of the cross-border ring's distances;
# the reach covers CONTROL_OUTER_BUFFER_M up to about 67° latitude
RING_SCALE_M = 4000
RING_NEIGHBORHOOD_PX = 128
# Matched treatment cells to aim for: one per KM2_PER_TREATMENT_CELL of protected land,
# at least TREATMENT_FLOOR (README.md)
TREATMENT_FLOOR = 800
KM2_PER_TREATMENT_CELL = 500
# Treatment cells drawn per target cell, for topping up where match coverage is low
TREATMENT_OVERSAMPLE = 2
# Earth Engine requests in flight at once for a country's pieces, samples, tags, PA
# attributes and absolute sums
N_PIECE_WORKERS = 10
# Narrowest piece (km) map_pieces splits a too-heavy piece into
MIN_PIECE_KM = 25
# Failed pieces named in map_pieces' error when it keeps going
MAX_FAILED_NAMES = 5
# Width (km) of the pieces PA attributes are read in
PA_TABLE_PIECE_KM = 200
# Table of the polygon parts of national_pa_features, with their land (km²)
PA_PARTS_ASSET_ID = f"projects/{PROJECT}/assets/pa_part_sizes"
# IUCN categories, strictest first; every other value ranks after them as IUCN_OTHER
IUCN_ORDER = ["Ia", "Ib", "II", "III", "IV", "V", "VI"]
IUCN_OTHER = "Not reported/assigned/applicable"
# Treatment cells per tagging request; spread-out cells each need their own tiles, and
# 2,000 of them in Brazil exceed the request deadline
TAG_BATCH_SIZE = 250
# WDPA attributes downloaded for the PA summary
PA_COLUMNS = [
    "SITE_ID",
    "NAME",
    "ISO3",
    "PRNT_ISO3",
    "REALM",
    "STATUS",
    "STATUS_YR",
    "IUCN_CAT",
    "DESIG_ENG",
    "GIS_AREA",
]


def country_features(iso3):
    """A country's features in COUNTRY_BOUNDARIES_ASSET_ID (server side); their
    geometry() is the country's Earth Engine geometry, without downloading it."""
    return ee.FeatureCollection(COUNTRY_BOUNDARIES_ASSET_ID).filter(
        ee.Filter.eq(COUNTRY_ISO3_PROPERTY, iso3)
    )


def wrap_longitudes(geom):
    """The polygon parts of geom, with any part past ±180° of longitude moved 360° to
    the other side of the antimeridian."""
    parts = shapely.get_parts(geom)
    polygons = shapely.union_all(
        [p for p in parts if p.geom_type in ("Polygon", "MultiPolygon")]
    )
    # Each shift's window of longitudes, moved into [-180, 180]
    return shapely.union_all(
        [
            translate(
                polygons.intersection(shapely.box(-180 - s, -90, 180 - s, 90)), xoff=s
            )
            for s in (-360, 0, 360)
        ]
    )


def load_country(iso3):
    """A country's boundary: (Earth Engine geometry, shapely geometry in EPSG:4326).
    The shapely geometry's parts past ±180° of longitude are moved to the other side
    (wrap_longitudes), then it is cleaned as sites are (clean_sites.polygonal_part):
    repaired, and only its polygon parts kept."""
    country_fc = country_features(iso3)
    country_gdf = with_retries(
        ee.data.computeFeatures,
        {"expression": country_fc, "fileFormat": "GEOPANDAS_GEODATAFRAME"},
        label=f"Country {iso3}",
    )
    if country_gdf.empty:
        raise ValueError(
            f"No country with {COUNTRY_ISO3_PROPERTY} {iso3!r} in "
            f"{COUNTRY_BOUNDARIES_ASSET_ID}"
        )
    raw = country_gdf.set_crs("EPSG:4326").union_all()
    boundary = polygonal_part(wrap_longitudes(raw))
    if boundary is None or boundary.is_empty:
        raise ValueError(f"Country {iso3} has no polygon parts")
    return country_fc.geometry(), boundary


def pa_filters(fc):
    """PAs in SITE_STATUSES that aren't UNESCO-MAB Biosphere Reserves."""
    return fc.filter(ee.Filter.inList("STATUS", SITE_STATUSES)).filter(
        ee.Filter.eq("DESIG_ENG", MAB_DESIGNATION).Not()
    )


def national_pa_features():
    """Every current WDPA PA the national run uses, in any country: SITE_REALMS, and
    pa_filters (server side)."""
    return pa_filters(
        ee.FeatureCollection(PAS_ASSET_ID).filter(
            ee.Filter.inList("REALM", SITE_REALMS)
        )
    )


def national_pas(country_geom):
    """PAs that intersect the country, not clipped to it, as in wdpa_features but by
    designation year (server side):
    - "dated": designated from 1 to ANALYSIS_START_YR - 1;
    - "redated": undated (STATUS_YR 0) or designated from ANALYSIS_START_YR;
    - "snapshot": PAs in the December 2017 WDPA, which dates re-dated PAs' land.
    """
    current = national_pa_features().filterBounds(country_geom)
    snapshot = pa_filters(
        ee.FeatureCollection(SNAPSHOT_ASSET_ID).filter(
            ee.Filter.inList("MARINE", SNAPSHOT_REALMS)
        )
    ).filterBounds(country_geom)
    return {
        "dated": current.filter(
            ee.Filter.rangeContains("STATUS_YR", 1, ANALYSIS_START_YR - 1)
        ),
        "redated": current.filter(
            ee.Filter.Or(
                ee.Filter.eq("STATUS_YR", 0),
                ee.Filter.gte("STATUS_YR", ANALYSIS_START_YR),
            )
        ),
        "snapshot": snapshot,
    }


def export_pa_parts(asset_id=PA_PARTS_ASSET_ID):
    """Start exporting the polygon parts of national_pa_features, with their land, to
    the table asset_id, replacing it; return the task ID. Run once per WDPA release."""
    task = ee.batch.Export.table.toAsset(
        collection=polygon_parts(national_pa_features()),
        description=asset_id.rsplit("/", 1)[-1],
        assetId=asset_id,
        overwrite=True,
    )
    task.start()
    print(f"Started export task {task.id} to {asset_id}")
    return task.id


def pa_table(country_shape, piece_km=PA_TABLE_PIECE_KM):
    """PA_COLUMNS of every dated and re-dated PA feature that intersects the country
    (national_pas), without geometries, with its layer. Read in site_chunks pieces of
    country_shape (shapely, EPSG:4326), one request per piece; a feature in several
    pieces is kept once, by its Earth Engine feature ID."""
    columns = [*PA_COLUMNS, "layer", "feature_id"]

    def labelled(fc, layer):
        return fc.map(lambda f: f.set({"layer": layer, "feature_id": f.id()}))

    def piece_table(piece):
        pas = national_pas(piece)
        features = labelled(pas["dated"], "dated").merge(
            labelled(pas["redated"], "redated")
        )
        table = ee.data.computeFeatures(
            {
                "expression": features.select(columns, None, False),
                "fileFormat": "PANDAS_DATAFRAME",
            }
        )
        return table.reindex(columns=columns)

    pieces = site_chunks(country_shape, piece_km)
    tables = [t for t in map_requests(piece_table, pieces, "PA attributes") if len(t)]
    if not tables:
        return pd.DataFrame(columns=columns[:-1])
    table = pd.concat(tables, ignore_index=True).drop_duplicates("feature_id")
    return (
        table.sort_values(["layer", "feature_id"])
        .drop(columns="feature_id")
        .reset_index(drop=True)
    )


def protected_land(pas):
    """Protected land from national_pas (server side): 1 under a dated PA, or under a
    re-dated PA on land in the December 2017 WDPA; 0 elsewhere."""

    def paint(fc):
        return ee.Image(0).byte().paint(fc, 1)

    redated = paint(pas["redated"]).And(paint(pas["snapshot"]))
    return paint(pas["dated"]).Or(redated).rename("protected")


def interior_land_image(protected):
    """1 for each covariate stack pixel (1 km cell) fully inside protected land and
    mostly land, else 0 (server side)."""
    fine = protected.reproject(ee.Projection(EE_CRS_METERS).atScale(INTERIOR_SCALE_M))
    # A cell is fully protected if every INTERIOR_SCALE_M pixel in it is
    interior = fine.reduceResolution(
        ee.Reducer.min(), maxPixels=(CELL_SIZE_M // INTERIOR_SCALE_M) ** 2
    ).reproject(ee.Projection(EE_CRS_METERS).atScale(CELL_SIZE_M))
    return interior.And(land_mask()).rename("interior")


def count_piece_cells(protected, interior, piece):
    """Land cells with centers in piece: with protected land at the center (protected)
    and fully inside it (interior)."""
    image = ee.Image.cat(
        [
            protected.And(land_mask()).rename("protected"),
            interior.rename("interior"),
        ]
    )
    stats = image.reduceRegion(
        ee.Reducer.sum().unweighted(),
        piece,
        crs=EE_CRS_METERS,
        scale=CELL_SIZE_M,
        maxPixels=MAX_PIXELS,
        tileScale=INTERIOR_TILE_SCALE,
    )
    return {name: round(n) for name, n in stats.getInfo().items()}


def map_requests(fn, items, label, n_workers=N_PIECE_WORKERS):
    """fn(item) for each item, with retries, n_workers at a time, in order."""
    executor = ThreadPoolExecutor(max_workers=n_workers)
    try:
        return list(
            executor.map(
                lambda i: with_retries(fn, items[i], label=f"{label} {i}"),
                range(len(items)),
            )
        )
    finally:
        # Stop unstarted requests if one failed or was interrupted
        executor.shutdown(cancel_futures=True)


def too_heavy(exc):
    """True if a request failed for being too heavy to finish: no response within
    EE_DEADLINE_MS, or Earth Engine's own time or memory limits."""
    return isinstance(exc, TimeoutError) or any(
        text in str(exc)
        for text in (
            "Computation timed out",
            "memory limit exceeded",
            "memory capacity exceeded",
        )
    )


def map_pieces(
    fn,
    pieces,
    label,
    n_workers=N_PIECE_WORKERS,
    chunk_km=INTACTNESS_CHUNK_KM,
    keep_going=False,
):
    """fn(piece) for each site_chunks piece (chunk_km wide), with retries, n_workers at
    a time; a piece too heavy to finish (too_heavy) is split into quarters, down to
    MIN_PIECE_KM wide. A list of fn's results, one per piece or part of a piece, for
    results that add up across pieces. A piece that fails stops the rest; with
    keep_going, every piece is tried first, and the error names the pieces that
    failed."""

    def run(piece, km, name):
        try:
            return [with_retries(fn, piece, label=name)]
        except Exception as exc:
            if not too_heavy(exc) or km / 2 < MIN_PIECE_KM:
                raise
            parts = site_chunks(shape(piece.toGeoJSON()), km / 2)
            print(f"{name}: too heavy ({exc}); split into {len(parts)}", flush=True)
            return [
                result
                for j, part in enumerate(parts)
                for result in run(part, km / 2, f"{name}.{j}")
            ]

    failed = []

    def run_piece(i):
        name = f"{label} {i}"
        try:
            return run(pieces[i], chunk_km, name)
        except Exception as exc:
            if not keep_going:
                raise
            print(f"{name}: failed ({exc})", flush=True)
            failed.append((i, name, exc))
            return []

    executor = ThreadPoolExecutor(max_workers=n_workers)
    try:
        nested = executor.map(run_piece, range(len(pieces)))
        results = [result for piece_results in nested for result in piece_results]
    finally:
        # Stop unstarted requests if one failed or was interrupted
        executor.shutdown(cancel_futures=True)
    if failed:
        failed.sort(key=lambda f: f[0])
        named = "; ".join(
            f"{name} ({exc})" for _, name, exc in failed[:MAX_FAILED_NAMES]
        )
        more = len(failed) - MAX_FAILED_NAMES
        raise RuntimeError(
            f"{len(failed)} of {len(pieces)} pieces failed: {named}"
            + (f"; and {more} more" if more > 0 else "")
        ) from failed[0][2]
    return results


def allocate(n, sizes):
    """n split across pieces in proportion to sizes, by largest remainder; no piece gets
    more than its size if n is at most their sum."""
    shares = np.asarray(sizes) * n / sum(sizes)
    counts = np.floor(shares).astype(int)
    # The rest go to the pieces with the largest fractional shares
    counts[np.argsort(counts - shares)[: n - counts.sum()]] += 1
    return counts.tolist()


def calc_n_treatment_national(n_protected, n_interior):
    """Matched treatment cells to aim for: one per KM2_PER_TREATMENT_CELL of protected
    land (n_protected 1 km cells), at least TREATMENT_FLOOR, at most n_interior."""
    by_rate = math.ceil(n_protected / KM2_PER_TREATMENT_CELL)
    return min(n_interior, max(TREATMENT_FLOOR, by_rate))


# Steps after which a country with too few cells gets absolute results only, as the
# site run drops sites: the fewest cells each needs, and the reason ({n}: cells it has)
RELATIVE_DROP_RULES = {
    "treatment_cells": (
        MIN_TREATMENT_CELLS,
        "fewer than {minimum} interior treatment cells ({n})",
    ),
    "control_cells": (1, "no control cells"),
    "covariates": (
        MIN_TREATMENT_CELLS,
        "fewer than {minimum} treatment cells kept after covariate extraction ({n})",
    ),
    "matching": (
        MIN_TREATMENT_CELLS,
        "fewer than {minimum} matched treatment cells ({n})",
    ),
}


def relative_drop_reason(step, n_cells):
    """Why the country gets no relative results after step, with n_cells of the kind
    the step checks (RELATIVE_DROP_RULES), or None if it has enough."""
    minimum, reason = RELATIVE_DROP_RULES[step]
    return reason.format(minimum=minimum, n=n_cells) if n_cells < minimum else None


def sample_points_in(mask, region, n_samples, scale_m, site_id, tile_scale=1):
    """Up to n_samples random pixel centers on the scale_m grid of EE_CRS_METERS where
    mask is 1, within region, with site_id set (server side)."""
    points = (
        ee.Image.constant(0)
        .rename("stratum")
        .updateMask(mask)
        .stratifiedSample(
            numPoints=n_samples,
            classBand="stratum",
            region=region,
            scale=scale_m,
            projection=EE_CRS_METERS,
            seed=RAND_SEED,
            geometries=True,
            tileScale=tile_scale,
        )
    )
    return points.map(lambda f: f.set("site_id", site_id))


def sample_treatment_cells(country, country_shape, protected, interior):
    """The country's treatment cells in random order, so any first n are a random sample
    of its interior land cells (interior_land_image), and the counts that sized them:
    n_protected and n_interior land cells, and n_target (calc_n_treatment_national).

    Cells are counted and sampled by site_chunks piece, each piece's sample in
    proportion to its interior cells; a piece too heavy to count is split (map_pieces),
    and its parts are sampled as pieces. TREATMENT_OVERSAMPLE times n_target is drawn, for
    match_country_cells to top up from. None are drawn with fewer than
    MIN_TREATMENT_CELLS interior cells, which makes the country absolute-only
    (relative_drop_reason).
    """
    # Each piece, or part of a piece too heavy to count, with its counts
    counted = map_pieces(
        lambda piece: (piece, count_piece_cells(protected, interior, piece)),
        site_chunks(country_shape),
        "Count piece",
    )
    pieces = [piece for piece, _ in counted]
    piece_counts = [counts for _, counts in counted]
    piece_interior = [c["interior"] for c in piece_counts]
    counts = {
        "n_protected": sum(c["protected"] for c in piece_counts),
        "n_interior": sum(piece_interior),
    }
    counts["n_target"] = calc_n_treatment_national(
        counts["n_protected"], counts["n_interior"]
    )
    if counts["n_interior"] < MIN_TREATMENT_CELLS:
        print(f"{country}: {counts['n_interior']} interior cells; none drawn")
        return gpd.GeoDataFrame(geometry=[], crs=GPD_CRS_METERS), counts
    n_draw = min(counts["n_interior"], TREATMENT_OVERSAMPLE * counts["n_target"])
    jobs = [
        (piece, n)
        for piece, n in zip(pieces, allocate(n_draw, piece_interior))
        if n > 0
    ]

    def sample_piece(job):
        piece, n = job
        points = sample_points_in(
            interior,
            piece,
            n,
            CELL_SIZE_M,
            country,
            tile_scale=INTERIOR_TILE_SCALE,
        )
        return points_to_cells(points)

    cells = pd.concat(
        map_requests(sample_piece, jobs, "Sample piece"), ignore_index=True
    )
    # Random order, so any first n cells are a random sample
    cells = cells.sample(frac=1, random_state=RAND_SEED, ignore_index=True)
    cells["protected"] = 1
    print(
        f"{country}: {len(pieces)} piece(s), {len(cells)} treatment cells drawn for "
        f"a target of {counts['n_target']}"
    )
    return cells, counts


def parent_iso3(pa_attrs, country):
    """The country's parent country, for combining territories: the most common
    PRNT_ISO3 of its own PAs (pa_table rows with ISO3 country), else the country."""
    own = pa_attrs.loc[pa_attrs["ISO3"] == country, "PRNT_ISO3"].dropna()
    return own.mode().iloc[0] if not own.empty else country


def tag_images(pas):
    """Each pixel's tags from the PAs that cover it (national_pas), masked where none
    does (server side):
    - iucn_rank: the strictest IUCN category of dated and re-dated PAs, as its rank in
      IUCN_ORDER from 1, or len(IUCN_ORDER) + 1 for IUCN_OTHER;
    - year: the earliest STATUS_YR of dated PAs, masked on land dated only by the
      December 2017 WDPA;
    - size: the most land (km²) of a PA polygon part (PA_PARTS_ASSET_ID).
    """
    both = pas["dated"].merge(pas["redated"])
    # Least strict first, so each pixel keeps its strictest category; filtering
    # instead of mapping a rank onto features keeps Earth Engine's spatial index
    layers = [both.filter(ee.Filter.inList("IUCN_CAT", IUCN_ORDER).Not())] + [
        both.filter(ee.Filter.eq("IUCN_CAT", cat)) for cat in reversed(IUCN_ORDER)
    ]
    iucn = ee.Image(0).int()
    for rank, layer in zip(range(len(IUCN_ORDER) + 1, 0, -1), layers):
        iucn = iucn.paint(layer, rank)
    iucn = iucn.selfMask()
    year = pas["dated"].reduceToImage(["STATUS_YR"], ee.Reducer.min())
    size = ee.FeatureCollection(PA_PARTS_ASSET_ID).reduceToImage(
        ["land_km2"], ee.Reducer.max()
    )
    return ee.Image.cat(
        [iucn.rename("iucn_rank"), year.rename("year"), size.rename("size")]
    )


def tag_treatment_cells(cells, pas):
    """cells with the tag_images of the pixels in them, read at INTERIOR_SCALE_M, in
    batches of TAG_BATCH_SIZE; a batch too heavy to finish (too_heavy) is split in
    half, down to single cells:
    - iucn_cat: the strictest IUCN category (IUCN_ORDER, else IUCN_OTHER);
    - designation_year: the earliest designation year, or NaN on land dated only by
      the December 2017 WDPA;
    - largest_part_km2: the most land of a PA polygon part.
    """
    image = tag_images(pas)

    def tag_batch(batch):
        # Cells in the grid's own coordinates, so 50 m pixels tile them exactly
        fc = ee.FeatureCollection(
            [
                ee.Feature(
                    ee.Geometry(mapping(geom), EE_CRS_METERS, False), {"row": row}
                )
                for row, geom in batch.geometry.items()
            ]
        )
        tagged = image.reduceRegions(
            collection=fc,
            reducer=ee.Reducer.minMax(),
            crs=EE_CRS_METERS,
            scale=INTERIOR_SCALE_M,
        ).select(["row", "iucn_rank_min", "year_min", "size_max"], None, False)
        return ee.data.computeFeatures(
            {"expression": tagged, "fileFormat": "PANDAS_DATAFRAME"}
        )

    def tag_or_split(batch, name):
        try:
            return with_retries(tag_batch, batch, label=name)
        except Exception as exc:
            if not too_heavy(exc) or len(batch) < 2:
                raise
            half = len(batch) // 2
            print(f"{name}: too heavy ({exc}); split in half", flush=True)
            return pd.concat(
                [
                    tag_or_split(batch.iloc[:half], f"{name}.0"),
                    tag_or_split(batch.iloc[half:], f"{name}.1"),
                ]
            )

    cells_m = cells.to_crs(GPD_CRS_METERS).reset_index(drop=True)
    batches = [
        cells_m.iloc[i : i + TAG_BATCH_SIZE]
        for i in range(0, len(cells_m), TAG_BATCH_SIZE)
    ]
    with ThreadPoolExecutor(N_PIECE_WORKERS) as executor:
        parts = list(
            executor.map(
                lambda i: tag_or_split(batches[i], f"Tag batch {i}"),
                range(len(batches)),
            )
        )
    tags = (
        pd.concat(parts)
        .set_index("row")
        .reindex(range(len(cells)), columns=["iucn_rank_min", "year_min", "size_max"])
    )
    labels = dict(enumerate(IUCN_ORDER, start=1))
    return cells.assign(
        iucn_cat=[labels.get(rank, IUCN_OTHER) for rank in tags["iucn_rank_min"]],
        designation_year=tags["year_min"].to_numpy(),
        largest_part_km2=tags["size_max"].to_numpy(),
    )


def control_land_image():
    """1 on the 1 km cells that can be control cells, masked elsewhere (server side):
    no protected land and at least CONTROL_INNER_BUFFER_M from large PAs and OECMs
    (export_control_mask.load_control_mask), mostly land, and with every covariate."""
    stack = load_covariate_stack()
    land = stack.select("land_frac").gte(MIN_LAND_FRACTION)
    complete = stack.select(COVARIATES).mask().reduce(ee.Reducer.min())
    cells = load_control_mask().And(land).And(complete)
    # Read on the cells' own grid, so each sample point reads the cell it is in
    return cells.reproject(stack.projection()).selfMask().rename("control_land")


def neighbour_mask(country_geom):
    """1 within CONTROL_OUTER_BUFFER_M of the country but outside it, else 0 or masked
    (server side). Distances come from a distance transform on a Web Mercator grid, as
    in export_control_mask, so archipelagos don't need a vector buffer."""
    mercator = ee.Projection(MERCATOR_CRS).atScale(RING_SCALE_M)
    country = ee.FeatureCollection([ee.Feature(country_geom)])
    painted = ee.Image(0).byte().paint(country, 1).paint(country, 1, 2)
    cos_lat = ee.Image.pixelLonLat().select("latitude").multiply(math.pi / 180).cos()
    # Ground distance (m) to the country, up to RING_NEIGHBORHOOD_PX pixels
    distance = (
        painted.reproject(mercator)
        .fastDistanceTransform(RING_NEIGHBORHOOD_PX)
        .sqrt()
        .multiply(cos_lat.multiply(RING_SCALE_M))
        .reproject(mercator)
    )
    outside = ee.Image(1).byte().paint(country, 0)
    return distance.lte(CONTROL_OUTER_BUFFER_M).And(outside)


def sample_controls(country, region, n_samples, mask=None):
    """Up to n_samples control cells in region (control_land_image, within mask if
    given): on the CONTROL_SPACING_M grid, or on the 1 km grid if that grid has fewer
    than n_samples. Returns the cells and the grid spacing (m)."""
    land = control_land_image()
    if mask is not None:
        land = land.updateMask(mask)
    for spacing_m in (CONTROL_SPACING_M, CELL_SIZE_M):
        points = sample_points_in(land, region, n_samples, spacing_m, country)
        cells = with_retries(
            points_to_cells, points, label=f"Control cells ({spacing_m} m grid)"
        )
        if len(cells) >= n_samples:
            break
    return cells, spacing_m


def sample_control_cells(country, country_geom, country_shape, n_treat):
    """Control cells for n_treat target treatment cells, each sample from
    sample_controls: calc_n_control_samples(n_treat) with no cap in the country, and
    with its usual cap in neighbouring countries within CONTROL_OUTER_BUFFER_M of its
    border (the cross-border fallback)."""
    in_country, spacing_m = sample_controls(
        country, country_geom, calc_n_control_samples(n_treat, maximum=math.inf)
    )
    print(f"In-country control cells: {len(in_country)} on the {spacing_m} m grid")
    cross_border, spacing_m = sample_controls(
        country,
        bounds_region(country_shape, CONTROL_OUTER_BUFFER_M),
        calc_n_control_samples(n_treat),
        neighbour_mask(country_geom),
    )
    print(f"Cross-border control cells: {len(cross_border)} on the {spacing_m} m grid")
    cells = pd.concat([in_country, cross_border], ignore_index=True)
    # Drop cells sampled on both sides of the border
    return gpd.GeoDataFrame(cells, crs=in_country.crs).drop_duplicates(
        subset="geometry"
    )


def extract_country_covariates(cells, n_workers=EE_N_WORKERS):
    """Covariates, country, ecoregion and biome of cells (cell_ID, protected,
    geometry), read from the covariate stack in tiles as extract_cell_covariates.py
    does, with water cells and cells missing values dropped."""
    image, country_names = with_retries(
        covariate_image, load_covariate_stack(), label="Country names"
    )
    cells = cells[["cell_ID", "protected", "geometry"]].assign(
        cell_key=cells["cell_ID"]
    )
    cells["ix"], cells["iy"] = stack_pixels(cells)
    tiles = [
        tile[["cell_key", "ix", "iy"]]
        for _, tile in cells.groupby([cells["ix"] // TILE_PX, cells["iy"] // TILE_PX])
    ]

    def extract_tile(i):
        return with_retries(
            extract_covariates, tiles[i], image, country_names, label=f"Tile {i}"
        )

    with ThreadPoolExecutor(max_workers=n_workers) as executor:
        values = pd.concat(executor.map(extract_tile, range(len(tiles))))
    print(f"Extracted {len(cells)} cells in {len(tiles)} tile(s)")

    cells_df = cells[["cell_ID", "protected", "cell_key"]].merge(values, on="cell_key")
    n_unjoined = len(cells) - len(cells_df)
    if n_unjoined > 0:
        print(f"Dropped {n_unjoined} cell(s) with no matching country or ecoregion.")
    cells_df = cells_df.drop(columns="cell_key").sort_values("cell_ID")
    cells_df = drop_invalid_cells(cells_df.reset_index(drop=True))
    # Columns in alphabetical order, as extract_cell_covariates.py saves them
    return cells_df[sorted(cells_df.columns)]


def match_country_cells(cells_df, n_target):
    """match_treatment_control_mdm on the first n_target treatment cells (by cell_ID,
    a random sample when cells come from sample_treatment_cells) and every control
    cell. If fewer than n_target match and more were drawn, match once more with enough
    first cells for n_target at the first match coverage.

    Returns match_df, treat_df, control_df and the cells used.
    """
    treat_ids = cells_df.loc[cells_df["protected"] == 1, "cell_ID"].sort_values()

    def match_first(n):
        used = cells_df[
            (cells_df["protected"] == 0) | cells_df["cell_ID"].isin(treat_ids.iloc[:n])
        ]
        return (*match_treatment_control_mdm(used), used)

    n_used = min(n_target, len(treat_ids))
    results = match_first(n_used)
    n_matched = results[0]["treat_cell_id"].nunique()
    if 0 < n_matched < n_target and n_used < len(treat_ids):
        n_used = min(len(treat_ids), math.ceil(n_used * n_target / n_matched))
        print(
            f"Matched {n_matched} of a target of {n_target}; "
            f"matching again with the first {n_used} treatment cells"
        )
        results = match_first(n_used)
    return results
