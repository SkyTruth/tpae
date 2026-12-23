"""
Absolute effectiveness of a country's protected land: the habitat condition and loss
results absolute_effectiveness.py computes for a site, for every PA pixel in the
country, reduced over the country in grid pieces (site_chunks).
"""

import hashlib
import json
import re

import ee
import fsspec
import numpy as np
import pandas as pd
import shapely
from shapely.geometry import shape

from absolute_effectiveness.absolute_effectiveness import (
    COLUMNS as SITE_COLUMNS,
    DRIVER_COLUMNS,
    GROUP_BASE,
    N_HABITATS_LOST,
)
from absolute_effectiveness.data_processor import DataProcessor
from absolute_effectiveness.habitat_condition import HabitatConditionAnalyzer
from absolute_effectiveness.habitat_loss import HabitatLossAnalyzer
from national_stats.country_cells import (
    IUCN_ORDER,
    IUCN_OTHER,
    N_PIECE_WORKERS,
    map_pieces,
    national_pas,
    tag_images,
)
from sites.site_selector import (
    bounds_region,
    ee_geometry,
    padded_bounds,
    site_chunks,
)
from utils.retries import with_retries
from utils.variables import (
    ANALYSIS_END_YR,
    ANALYSIS_START_YR,
    BIOME_ASSET_ID,
    BIOME_LABELS,
    EE_CRS_METERS,
    GLC_LABELS,
    KERNEL_RADIUS_M,
    PAS_ASSET_ID,
)

# Results columns: absolute_effectiveness.py's, with country in place of site_id
COLUMNS = ["country", *SITE_COLUMNS[1:]]
# Width (km) of the pieces the absolute sums are reduced over
PIECE_KM = 200
# Margin (m) around a piece's PA bounding boxes that the piece is reduced within
PA_BOX_MARGIN_M = 2000
# Error (m) allowed in the PA bounding boxes
PA_BOX_MAX_ERROR_M = 100
# Longest edge (degrees) of the PA boxes sent to Earth Engine
PA_BOX_SEGMENT_DEG = 0.1
# tileScale for a piece that runs out of memory at the defaults
HEAVY_TILE_SCALE = 16
# Earth Engine errors for a request that ran out of memory
MEMORY_ERRORS = ("memory limit exceeded", "memory capacity exceeded")
# Masks whose areas are summed per group
AREA_NAMES = ("habitat_end", "land", "loss", "habitat_start", "no_land_cover")
# Area (km²) and intactness sums behind a row's scores, for pooling countries, and
# its protected land without land cover
SUM_COLUMNS = [f"{name}_km2" for name in AREA_NAMES] + [
    "intactness_sum",
    "intactness_weight",
]
# Number of values of each part of a tag code (tag_code_image), most significant first
TAG_RADICES = {"iucn_rank": 16, "biome": 16, "year": 256, "size_bin": 128}
# Years are stored as years after YEAR_ORIGIN (at least 1); 0 is unknown
YEAR_ORIGIN = 1800
# Size bins per power of ten of km², and the bin starting at 1 km²
SIZE_BINS_PER_DECADE = 10
SIZE_BIN_OF_1_KM2 = 50
# Biome group of protected land outside every RESOLVE ecoregion (tag code biome 0)
NO_BIOME = "no biome"
# Biome groups: name and the BIOME_NUMs (BIOME_LABELS) they merge
BIOME_GROUPS = {
    "Tropical & Subtropical Forests": [1, 2, 3],
    "Temperate Forests": [4, 5],
    "Boreal Forests & Tundra": [6, 11],
    "Grasslands, Savannas & Shrublands": [7, 8, 10],
    "Flooded Grasslands & Mangroves": [9, 14],
    "Mediterranean Forests, Woodlands & Scrub": [12],
    "Deserts & Xeric Shrublands": [13],
}
# Size classes: label and lower bound (km² of land of the largest polygon part)
SIZE_CLASSES = {
    "under 100": 0,
    "100-1,000": 100,
    "1,000-10,000": 1_000,
    "10,000+": 10_000,
}
# Designation-year classes are decades, with years before FIRST_DECADE together
FIRST_DECADE = 1950
# The last class runs from LAST_DECADE to the year before the analysis starts
LAST_DECADE = 2010
# Year class of land without a designation year
YEAR_UNKNOWN = "year unknown"

processor = DataProcessor.from_gee_defaults()
condition_analyzer = HabitatConditionAnalyzer()
loss_analyzer = HabitatLossAnalyzer()

# EE_CRS_METERS centred on 180° longitude, with the same pixel areas
CRS_AT_ANTIMERIDIAN = re.sub(
    r',\s*AUTHORITY\["EPSG","6933"\]',
    "",
    EE_CRS_METERS.replace('"central_meridian",0]', '"central_meridian",180]'),
)
# Pieces starting at -180° longitude are read with areas in lat/lon and intactness in
# CRS_AT_ANTIMERIDIAN; Earth Engine can't read them across EE_CRS_METERS's edge
antimeridian_loss_analyzer = HabitatLossAnalyzer(crs="EPSG:4326")
antimeridian_condition_analyzer = HabitatConditionAnalyzer(crs=CRS_AT_ANTIMERIDIAN)


def country_rasters(inputs_region, start_yr):
    """The rasters absolute_effectiveness.py builds for a site, from input images that
    overlap inputs_region, by name (server side). Land is only land with land cover in
    the start and end years; no_land_cover is the rest (GLC gaps over some islands)."""
    glc = processor.process_glc(inputs_region, start_yr)
    gpw = processor.process_gpw(start_yr)
    forty = processor.process_forty(inputs_region, start_yr)
    hgfc = processor.process_hgfc(start_yr)
    land = processor.get_land_mask()

    lc_end = condition_analyzer.get_land_cover(glc, gpw, forty, ANALYSIS_END_YR)
    habitat_end = condition_analyzer.get_habitat_binary_end(lc_end, hgfc)
    lc_start = condition_analyzer.get_land_cover(glc, gpw, forty, start_yr)
    habitat_start = condition_analyzer.get_habitat_binary_start(lc_start)
    loss = loss_analyzer.get_habitat_loss_raster(habitat_start, habitat_end)
    intactness = condition_analyzer.get_intactness_raster(
        habitat_end, condition_analyzer.build_kernel(), land
    )
    driver_class = loss_analyzer.get_driver_class_image(lc_end, loss)
    # Group code: (start land cover class + 1) * GROUP_BASE + driver class
    group = lc_start.add(1).unmask(0).multiply(GROUP_BASE).add(driver_class.unmask(0))
    has_land_cover = lc_start.mask().And(lc_end.mask())
    return {
        "glc": glc,
        "gpw": gpw,
        "forty": forty,
        "hgfc": hgfc,
        "land": land.And(has_land_cover),
        "no_land_cover": land.And(has_land_cover.Not()),
        "lc_end": lc_end,
        "lc_start": lc_start,
        "habitat_end": habitat_end,
        "habitat_start": habitat_start,
        "loss": loss,
        "intactness": intactness,
        "driver_class": driver_class,
        "group": group,
    }


def merge_groups(piece_groups):
    """Each group's areas summed over pieces ({group: {name: area}})."""
    total = {}
    for groups in piece_groups:
        for code, areas in groups.items():
            group_total = total.setdefault(code, dict.fromkeys(AREA_NAMES, 0))
            for name in AREA_NAMES:
                group_total[name] += areas[name]
    return total


def fill_absolute_row(row, groups, intactness_sums):
    """Add the results of absolute_effectiveness.py to row, from area sums by group
    (sum_areas_by_group_km2) and intactness sums (intactness_sums) of every piece."""
    areas = {name: sum(group[name] for group in groups.values()) for name in AREA_NAMES}
    driver_areas, lost_areas, start_areas = {}, {}, {}
    for code, group in groups.items():
        start_class, driver = divmod(code, GROUP_BASE)
        if driver:
            driver_areas[driver] = driver_areas.get(driver, 0) + group["loss"]
        if start_class:
            lc_class = start_class - 1
            lost_areas[lc_class] = lost_areas.get(lc_class, 0) + group["loss"]
            start_areas[lc_class] = (
                start_areas.get(lc_class, 0) + group["habitat_start"]
            )

    # Calculate Habitat Extent score
    row["extent"] = condition_analyzer.habitat_extent_from_areas(
        areas["habitat_end"], areas["land"]
    )

    # Calculate Habitat Loss score
    (
        row["loss_area_km2"],
        habitat_start_area_km2,
        row["site_land_area_km2"],
        row["loss_pct_site"],
        row["loss_pct_habitat"],
        row["loss"],
    ) = loss_analyzer.habitat_loss_from_areas(
        areas["loss"], areas["habitat_start"], areas["land"]
    )

    # Analyze drivers of habitat loss (absent drivers are 0)
    for class_id, driver in DRIVER_COLUMNS.items():
        area = driver_areas.get(class_id, 0) if habitat_start_area_km2 else 0
        row[f"{driver}_area_km2"] = area
        row[f"{driver}_pct_site"] = (
            area / row["site_land_area_km2"] * 100 if area else 0
        )
        row[f"{driver}_pct_habitat"] = (
            area / habitat_start_area_km2 * 100 if area else 0
        )

    # Analyze top types of habitat lost, largest first
    ranked = sorted(
        (c for c, area in lost_areas.items() if area > 0),
        key=lambda c: lost_areas[c],
        reverse=True,
    )[:N_HABITATS_LOST]
    for i, class_id in enumerate(ranked, start=1):
        row[f"habitat_lost_{i}"] = GLC_LABELS.get(class_id, f"Class {class_id}")
        row[f"habitat_lost_{i}_area_km2"] = lost_areas[class_id]
        row[f"habitat_lost_{i}_pct_start"] = (
            lost_areas[class_id] / start_areas[class_id] * 100
            if start_areas[class_id] > 0
            else 0
        )

    # Calculate Habitat Intactness and overall Habitat Condition scores
    row["intactness"] = condition_analyzer.intactness_from_sums(intactness_sums)
    row["condition"] = condition_analyzer.calc_habitat_condition_score(
        row["extent"], row["intactness"]
    )

    # Sums the scores come from, for pooling countries (SUM_COLUMNS)
    row.update({f"{name}_km2": areas[name] for name in AREA_NAMES})
    row["intactness_sum"] = sum(total for total, _ in intactness_sums)
    row["intactness_weight"] = sum(weight for _, weight in intactness_sums)


class NoLandCoverError(ValueError):
    """A country with no protected land under land cover, so no absolute results."""


def land_cover_drop_reason(inputs_region):
    """Why habitat can't be scored in inputs_region (no GLC images over it, so land
    cover has no bands to read), or None."""
    n_images = with_retries(
        processor.glc_collection.filterBounds(inputs_region).size().getInfo,
        label="Land cover images",
    )
    return None if n_images else "no land cover images over the country"


def at_antimeridian(piece):
    """True if piece (an Earth Engine geometry) starts at -180° longitude."""
    return shape(piece.toGeoJSON()).bounds[0] <= -180 + 1e-9


def pa_boxes(piece):
    """[west, south, east, north] bounding boxes (EPSG:4326) of the dated and re-dated
    PAs that intersect piece (national_pas), which hold all its protected land. A box
    that crosses ±180° longitude spans every longitude."""
    pas = national_pas(piece)
    features = (
        pas["dated"]
        .merge(pas["redated"])
        .map(lambda f: ee.Feature(f.geometry().bounds(PA_BOX_MAX_ERROR_M)))
    )
    table = ee.data.computeFeatures(
        {"expression": features, "fileFormat": "GEOPANDAS_GEODATAFRAME"}
    )
    if table.empty:
        return []
    boxes = table.geometry.bounds.to_numpy()
    # Boxes past ±180° or wider than 180° cross the antimeridian
    west, east = boxes[:, 0], boxes[:, 2]
    crosses = (west < -180) | (east > 180) | (east - west > 180)
    boxes[crosses, 0], boxes[crosses, 2] = -180, 180
    return boxes.tolist()


def pa_region(piece):
    """The part of piece (an Earth Engine geometry) within PA_BOX_MARGIN_M of its PAs'
    bounding boxes (pa_boxes), keeping the piece's own edges, or None if no PA
    intersects it."""
    boxes = pa_boxes(piece)
    if not boxes:
        return None
    near = shapely.union_all(
        [shapely.box(*padded_bounds(box, PA_BOX_MARGIN_M)) for box in boxes]
    )
    # Within the piece's bounds, so no box crosses the antimeridian
    bounds = padded_bounds(shape(piece.toGeoJSON()).bounds, PA_BOX_MARGIN_M)
    near = near.intersection(shapely.box(*bounds))
    # Short edges, so Earth Engine's geodesic edges stay on the boxes' edges
    near = shapely.segmentize(near, PA_BOX_SEGMENT_DEG)
    return piece.intersection(ee_geometry(near), ee.ErrorMargin(1))


def piece_key(piece, context):
    """File name of a piece's checkpoint: a hash of the piece (an Earth Engine geometry)
    and context."""
    text = json.dumps([piece.toGeoJSON(), context], sort_keys=True)
    return hashlib.sha256(text.encode()).hexdigest()[:24] + ".json"


def checkpointed(piece_sums, checkpoint_dir, context):
    """piece_sums, with each piece's sums written to a file in checkpoint_dir
    (piece_key) and read from it instead if written before; and the names of the files
    written before."""
    fs, root = fsspec.core.url_to_fs(checkpoint_dir)
    root = root.rstrip("/")
    try:
        saved = {path.rsplit("/", 1)[-1] for path in fs.ls(root, detail=False)}
    except FileNotFoundError:
        saved = set()
    fs.makedirs(root, exist_ok=True)

    def sums(piece):
        path = f"{root}/{piece_key(piece, context)}"
        if path.rsplit("/", 1)[-1] in saved:
            with fs.open(path) as f:
                group_areas, tag_areas, tag_intactness = json.load(f)
            # JSON keys are strings and pairs are lists
            return (
                {int(code): areas for code, areas in group_areas.items()},
                {int(code): areas for code, areas in tag_areas.items()},
                {int(code): tuple(sums) for code, sums in tag_intactness.items()},
            )
        result = piece_sums(piece)
        with fs.open(path, "w") as f:
            json.dump(result, f)
        return result

    return sums, saved


def clear_checkpoints(checkpoint_dir):
    """Delete the piece checkpoints in checkpoint_dir, if any."""
    fs, root = fsspec.core.url_to_fs(checkpoint_dir)
    if fs.exists(root):
        fs.rm(root, recursive=True)


def analyze_country(
    country,
    start_yr,
    country_shape,
    protected,
    tag_code,
    n_workers=N_PIECE_WORKERS,
    checkpoint_dir=None,
):
    """One results row (COLUMNS) for all protected pixels in the country, and their
    sums per tag code (merge_tag_sums): aggregate.pool_absolute of any set of tag rows
    gives those rows' absolute scores.

    country_shape: the country's shapely geometry (EPSG:4326), cut into PIECE_KM
    site_chunks pieces; protected: 0/1 protected land image
    (country_cells.protected_land); tag_code: tag_code_image. Each piece is reduced
    only near its PAs (pa_region), and skipped if it has none: one request for its
    PAs' boxes, then three (areas by group, areas by tag code, and intactness by tag
    code), n_workers pieces at a time. A piece that runs out of memory is read again
    at HEAVY_TILE_SCALE (very detailed PAs need smaller tiles, not smaller pieces); a
    piece still too heavy to finish is split (map_pieces), and a piece starting at
    -180° longitude is read in other
    projections (at_antimeridian). The country's intactness sums are those of all its
    tag codes. Raises NoLandCoverError if no protected land has land cover.

    With checkpoint_dir, for protected and tag_code made from the country's
    national_pas: each piece's sums are saved there as it finishes, and read back
    instead of recomputed on a later call with the same start_yr and WDPA release
    (checkpointed); and every piece is tried before failing (map_pieces keep_going).
    Delete them (clear_checkpoints) after a change to the sums of pieces that finished.
    """
    row = {"country": country, "start_year": start_yr, "end_year": ANALYSIS_END_YR}
    pieces = site_chunks(country_shape, PIECE_KM)
    # Input images are read within the country and the intactness kernel's reach
    inputs_region = bounds_region(country_shape, KERNEL_RADIUS_M)
    reason = land_cover_drop_reason(inputs_region)
    if reason:
        raise NoLandCoverError(f"no protected land with land cover ({reason})")
    rasters = country_rasters(inputs_region, start_yr)
    # Masks count only protected pixels
    masks = {name: rasters[name].updateMask(protected) for name in AREA_NAMES}
    intactness = rasters["intactness"].updateMask(protected)
    am = antimeridian_condition_analyzer
    am_intactness = am.get_intactness_raster(
        rasters["habitat_end"], am.build_kernel(), processor.get_land_mask()
    ).updateMask(protected)

    def reduce_piece(piece, region, heavy=False):
        # Clipped to the piece and reduced over its part near PAs
        site = (ee.FeatureCollection(piece), region)
        if at_antimeridian(piece):
            areas, intact, crs = antimeridian_loss_analyzer, am_intactness, am.crs
        else:
            areas, intact, crs = loss_analyzer, intactness, condition_analyzer.crs
        area_scale = HEAVY_TILE_SCALE if heavy else 1
        intact_scale = HEAVY_TILE_SCALE if heavy else condition_analyzer.tile_scale
        return (
            areas.sum_areas_by_group_km2(site, masks, rasters["group"], area_scale),
            areas.sum_areas_by_group_km2(site, masks, tag_code, area_scale),
            intactness_sums_by_group(intact, tag_code, region, crs, intact_scale),
        )

    def piece_sums(piece):
        region = pa_region(piece)
        if region is None:
            return {}, {}, {}
        try:
            return reduce_piece(piece, region)
        except Exception as exc:
            if not any(text in str(exc) for text in MEMORY_ERRORS):
                raise
            bounds = [round(b, 2) for b in shape(piece.toGeoJSON()).bounds]
            print(
                f"{country}: piece at {bounds} out of memory; "
                f"retrying at tileScale {HEAVY_TILE_SCALE}",
                flush=True,
            )
        # Smaller tiles, for very detailed PAs that smaller pieces don't help with
        return reduce_piece(piece, region, heavy=True)

    sums_fn, saved_note = piece_sums, ""
    if checkpoint_dir:
        wdpa = with_retries(ee.data.getAsset, PAS_ASSET_ID, label="WDPA asset")
        context = [start_yr, wdpa["updateTime"]]
        sums_fn, saved = checkpointed(piece_sums, checkpoint_dir, context)
        n_saved = sum(piece_key(piece, context) in saved for piece in pieces)
        saved_note = f", {n_saved} already saved in {checkpoint_dir}"
    print(f"{country}: {len(pieces)} piece(s){saved_note}, {n_workers} at a time")
    results = map_pieces(
        sums_fn, pieces, "Piece", n_workers, PIECE_KM, keep_going=bool(checkpoint_dir)
    )
    group_areas, tag_areas, tag_intactness = zip(*results)

    groups = merge_groups(group_areas)
    if not sum(group["land"] for group in groups.values()):
        no_cover = sum(group["no_land_cover"] for group in groups.values())
        raise NoLandCoverError(
            f"no protected land with land cover ({no_cover:.1f} km² without)"
        )
    # Intactness sums of every tag code, including codes without land
    intactness_sums = [sums for codes in tag_intactness for sums in codes.values()]
    fill_absolute_row(row, groups, intactness_sums)
    return row, merge_tag_sums(tag_areas, tag_intactness)


def tag_code_image(pas):
    """One integer per pixel packing its tags (country_cells.tag_images) and biome
    (BIOME_NUM of the RESOLVE ecoregions, as for cells), each in its range of
    TAG_RADICES; a part is 0 where no PA or ecoregion gives it (server side). Years
    count from YEAR_ORIGIN (earlier ones as 1), and the biome's highest value holds
    every code above it. Sizes are binned SIZE_BINS_PER_DECADE per power of ten, so
    classes can be formed from the bins later."""
    tags = tag_images(pas)
    biome = (
        ee.Image(0)
        .int()
        .paint(ee.FeatureCollection(BIOME_ASSET_ID), "BIOME_NUM")
        .min(TAG_RADICES["biome"] - 1)
    )
    year = tags.select("year").subtract(YEAR_ORIGIN).clamp(1, TAG_RADICES["year"] - 1)
    size_bin = (
        tags.select("size")
        .log10()
        .multiply(SIZE_BINS_PER_DECADE)
        .floor()
        .add(SIZE_BIN_OF_1_KM2)
        .clamp(0, TAG_RADICES["size_bin"] - 1)
    )
    parts = {
        "iucn_rank": tags.select("iucn_rank"),
        "biome": biome,
        "year": year,
        "size_bin": size_bin,
    }
    code = ee.Image(0)
    for name, radix in TAG_RADICES.items():
        code = code.multiply(radix).add(parts[name].unmask(0))
    return code.int().rename("tag_code")


def decode_tag_codes(codes):
    """The tags packed in tag codes (tag_code_image), as a DataFrame: iucn_rank, biome,
    year (NaN if unknown), size_bin and size_min_km2 (the bin's lower bound)."""
    rest = np.asarray(codes, dtype=np.int64)
    parts = {}
    for name, radix in reversed(TAG_RADICES.items()):
        parts[name] = rest % radix
        rest = rest // radix
    return pd.DataFrame(
        {
            "iucn_rank": parts["iucn_rank"],
            "biome": parts["biome"],
            "year": np.where(parts["year"] > 0, parts["year"] + YEAR_ORIGIN, np.nan),
            "size_bin": parts["size_bin"],
            "size_min_km2": 10.0
            ** ((parts["size_bin"] - SIZE_BIN_OF_1_KM2) / SIZE_BINS_PER_DECADE),
        }
    )


def biome_names(biomes):
    """BIOME_LABELS name of each BIOME_NUM, or NO_BIOME for 0 (no ecoregion)."""
    return pd.Series(biomes).map(BIOME_LABELS).fillna(NO_BIOME)


def biome_group_names(biomes):
    """BIOME_GROUPS name of each BIOME_NUM, or NO_BIOME for 0 (no ecoregion)."""
    group_of = {num: name for name, nums in BIOME_GROUPS.items() for num in nums}
    return pd.Series(biomes).map(group_of).fillna(NO_BIOME)


def size_classes(sizes):
    """SIZE_CLASSES label of each size (a Series of km² of land), NaN where unknown.
    Class bounds fall on size bin edges, so a bin's lower bound gives its class."""
    bounds = [*SIZE_CLASSES.values(), np.inf]
    return pd.cut(sizes, bounds, right=False, labels=list(SIZE_CLASSES)).astype(object)


def year_classes(years):
    """Designation-year class of each year (a Series): its decade, "before
    FIRST_DECADE", LAST_DECADE to the year before ANALYSIS_START_YR, or YEAR_UNKNOWN
    where NaN."""
    labels = (years // 10 * 10).map(lambda decade: f"{decade:.0f}s")
    labels[years < FIRST_DECADE] = f"before {FIRST_DECADE}"
    labels[years >= LAST_DECADE] = f"{LAST_DECADE}-{ANALYSIS_START_YR - 1}"
    labels[years.isna()] = YEAR_UNKNOWN
    return labels


def tag_groups(tag_table):
    """The group of each tag_sums row under each tag, labelled as treatment cells'
    tags are: iucn_cat (IUCN_ORDER, else IUCN_OTHER), biome (biome_names),
    biome_group (biome_group_names), size_class (size_classes of the size bin's lower
    bound) and year_class (year_classes)."""
    iucn_labels = dict(enumerate(IUCN_ORDER, start=1))
    return pd.DataFrame(
        {
            "iucn_cat": tag_table["iucn_rank"].map(iucn_labels).fillna(IUCN_OTHER),
            "biome": biome_names(tag_table["biome"]),
            "biome_group": biome_group_names(tag_table["biome"]),
            "size_class": size_classes(tag_table["size_min_km2"]),
            "year_class": year_classes(tag_table["year"]),
        }
    )


def cell_groups(cells, cells_df):
    """Each treatment cell's group under each tag, indexed by cell_ID and labelled as
    tag_groups labels the tag sums: iucn_cat (country_cells.tag_treatment_cells),
    biome (biome_names), biome_group (biome_group_names), size_class (size_classes of
    largest_part_km2) and year_class (year_classes of designation_year). cells:
    build_site_cells of the tagged treatment cells and the control cells; cells_df:
    their covariates."""
    treat = cells[cells["protected"] == 1].set_index("cell_ID")
    biomes = cells_df.set_index("cell_ID")["biome"]
    return treat[["iucn_cat"]].assign(
        biome=biome_names(biomes),
        biome_group=biome_group_names(biomes),
        size_class=size_classes(treat["largest_part_km2"]),
        year_class=year_classes(treat["designation_year"]),
    )


def group_land(tag_table):
    """Protected land (km²) of each tag and group (tag_groups) in a country's tag_sums
    rows, indexed by (tag, group): the weights of its group results."""
    groups = tag_groups(tag_table)
    return pd.concat(
        {tag: tag_table["land_km2"].groupby(groups[tag]).sum() for tag in groups}
    )


def intactness_sums_by_group(
    intactness,
    group_image,
    region,
    crs=condition_analyzer.crs,
    tile_scale=condition_analyzer.tile_scale,
):
    """condition_analyzer.intactness_sums per value of the integer group_image, in one
    request in crs at Earth Engine's tile_scale: {group: (sum of intactness, sum of
    pixel weights)}."""
    groups = (
        intactness.addBands(group_image.unmask(0).int().rename("group"))
        .reduceRegion(
            ee.Reducer.sum()
            .combine(ee.Reducer.mean(), sharedInputs=True)
            .group(groupField=1, groupName="group"),
            region,
            scale=condition_analyzer.intactness_scale_m,
            crs=crs,
            maxPixels=condition_analyzer.max_pixels,
            tileScale=tile_scale,
        )
        .get("groups")
        .getInfo()
    )
    # Weight = sum / mean, as in intactness_sums; no mean where a group has no habitat
    return {
        int(g["group"]): (g["sum"], g["sum"] / g["mean"] if g.get("mean") else 0)
        for g in groups
    }


def merge_tag_sums(piece_areas, piece_intactness):
    """SUM_COLUMNS per tag code summed over pieces, from each piece's areas and
    intactness sums by tag code, with the decoded tags (decode_tag_codes): one row per
    code with land."""
    rows = {}
    for areas in piece_areas:
        for code, group in areas.items():
            row = rows.setdefault(code, dict.fromkeys(SUM_COLUMNS, 0.0))
            for name in AREA_NAMES:
                row[f"{name}_km2"] += group[name]
    for intactness_groups in piece_intactness:
        for code, (total, weight) in intactness_groups.items():
            row = rows.setdefault(code, dict.fromkeys(SUM_COLUMNS, 0.0))
            row["intactness_sum"] += total
            row["intactness_weight"] += weight
    table = pd.DataFrame.from_dict(rows, orient="index").rename_axis("tag_code")
    table = table[table["land_km2"] > 0].reset_index()
    return pd.concat([table, decode_tag_codes(table["tag_code"])], axis=1)
