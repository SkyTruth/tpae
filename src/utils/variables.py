import math
import os
import re

PROJECT = "tpara-512319"
GCS_BUCKET = "tpara"

# Earth Engine public asset IDs
PAS_ASSET_ID = "WCMC/WDPA/current/polygons"
OECMS_ASSET_ID = "WCMC/WDOECM/current/polygons"
GLC_ASSET_ID = "projects/sat-io/open-datasets/GLC-FCS30D/annual"
HGFC_ASSET_ID = "UMD/hansen/global_forest_change_2025_v1_13"
GPW_ASSET_ID = "projects/global-pasture-watch/assets/ggc-30m/v1/grassland_c"
FORTY_2017_ASSET_ID = "projects/nature-trace/assets/forest_typology/v2_beta/2017"
FORTY_2018_ASSET_ID = "projects/nature-trace/assets/forest_typology/v2_beta/2018"
FORTY_2019_ASSET_ID = "projects/nature-trace/assets/forest_typology/v2_beta/2019"
FORTY_2020_ASSET_ID = "projects/nature-trace/assets/forest_typology/v2_beta/2020"
FORTY_2021_ASSET_ID = "projects/nature-trace/assets/forest_typology/v2_beta/2021"
FORTY_2022_ASSET_ID = "projects/nature-trace/assets/forest_typology/v2_beta/2022"
FORTY_2023_ASSET_ID = "projects/nature-trace/assets/forest_typology/v2_beta/2023"
FORTY_2024_ASSET_ID = "projects/nature-trace/assets/forest_typology/v2_beta/2024"
FORTY_2025_ASSET_ID = "projects/nature-trace/assets/forest_typology/v2_beta/2025"
FORTY_ASSET_IDS = {
    2017: FORTY_2017_ASSET_ID,
    2018: FORTY_2018_ASSET_ID,
    2019: FORTY_2019_ASSET_ID,
    2020: FORTY_2020_ASSET_ID,
    2021: FORTY_2021_ASSET_ID,
    2022: FORTY_2022_ASSET_ID,
    2023: FORTY_2023_ASSET_ID,
    2024: FORTY_2024_ASSET_ID,
    2025: FORTY_2025_ASSET_ID,
}
COUNTRIES_ASSET_ID = "USDOS/LSIB_SIMPLE/2017"
BIOME_ASSET_ID = "RESOLVE/ECOREGIONS/2017"
GLO30_ASSET_ID = "COPERNICUS/DEM/GLO30_2024_1"
ATC_ASSET_ID = "projects/malariaatlasproject/assets/accessibility/accessibility_to_cities/2015_v1_0"
POP_ASSET_ID = "JRC/GHSL/P2023A/GHS_POP/2000"

# GCS bucket paths for input data
INPUT_DATA_PREFIX = f"gs://{GCS_BUCKET}/input_data/"
GAEZ_WHEAT_PATH = INPUT_DATA_PREFIX + "GAEZ_wheat.tif"
GAEZ_RICE_PATH = INPUT_DATA_PREFIX + "GAEZ_dryland_rice.tif"
GAEZ_MAIZE_PATH = INPUT_DATA_PREFIX + "GAEZ_maize.tif"
GAEZ_SOYBEAN_PATH = INPUT_DATA_PREFIX + "GAEZ_soybean.tif"
HUMAN_FOOTPRINT_PATH = INPUT_DATA_PREFIX + "human_footprint_1993.tif"

# Site IDs (WDPA SITE_ID) of the selected sites for list-based site groups
SITE_IDS_65 = [
    555714961,
    1543,
    555557937,
    93538,
    2008,
    916,
    303317,
    352159,
    555626124,
    7949,
    214,
    306522,
    555786096,
    555599263,
    555759266,
    9436,
    1250,
    68399,
    11116292,
    67967,
    555512003,
    166970,
    26654,
    101664,
    2017,
    10711,
    164,
    555784006,
    1293,
    93500,
    555719309,
    883,
    2236,
    186,
    317205,
    19385,
    317260,
    555756384,
    301834,
    17157,
    107806,
    167051,
    36058,
    2349,
    33951,
    352412,
    34845,
    34000,
    34004,
    352396,
    352371,
    354001,
    1080,
    317056,
    555781112,
    555512077,
    349,
    7450,
    2253,
    779,
    308685,
    555784007,
    1240,
    2580,
    13704,
]


SITE_IDS_OG30 = [
    555714961,
    1543,
    555557937,
    93538,
    2008,
    916,
    303317,
    352159,
    555626124,
    7949,
    214,
    306522,
    555786096,
    555599263,
    555759266,
    9436,
    1250,
    68399,
    11116292,
    67967,
    555512003,
    555752316,
    166970,
    26654,
    101664,
    555766202,
    2017,
    10711,
    164,
    555784006,
]

# Held-out group for validating the method on sites not used to tune it. Random draw
# (numpy seed 42) of terrestrial WDPA/WDOECM sites that are Designated, Inscribed or
# Established, have STATUS_YR <= ANALYSIS_END_YR - 1 and GIS_AREA >= 20 km², and are not
# in OG30 or 65; one site per country (first ISO3), first 65 countries in draw order.
# Sites are much smaller than group 65 (median 91 vs ~2,000 km²), as most PAs are
SITE_IDS_HOLDOUT65 = [
    555703814,  # MLI
    555573476,  # JPN
    837,  # PAK
    11111300,  # USA
    29484,  # GIN
    62635,  # KAZ
    555785745,  # YEM
    19422,  # BRA
    301516,  # TZA
    555523562,  # ESP
    556123516,  # IND
    478106,  # DOM
    555557763,  # CAN
    18251,  # MYS
    2423,  # KEN
    555713523,  # RUS
    555786568,  # GBR
    555570466,  # ZAF
    11491,  # BGR
    555722186,  # SWE
    300838,  # CIV
    300083,  # ARG
    555579026,  # ROU
    555558544,  # DEU
    36823,  # NGA
    341555,  # GRC
    555547169,  # FRA
    555624255,  # TUN
    555580747,  # LVA
    555787293,  # UKR
    27034,  # ZMB
    555722667,  # ITA
    555549398,  # AZE
    309678,  # AUS
    555540767,  # POL
    903089,  # CMR
    68201,  # LKA
    10110,  # VNM
    902849,  # DZA
    4727,  # IDN
    555579905,  # NLD
    102910,  # GTM
    555527419,  # HUN
    555571310,  # TJK
    555590782,  # EST
    17229,  # JOR
    61942,  # THA
    555622905,  # KOR
    19174,  # AUT
    555569962,  # MAR
    555722305,  # BEL
    555622082,  # ARE
    12159,  # SVK
    555580203,  # FIN
    555757185,  # LTU
    11676,  # ALB
    33147,  # UGA
    300807,  # TGO
    40774,  # GHA
    555588627,  # SRB
    18887,  # LAO
    310901,  # NZL
    555547343,  # NAM
    101139,  # VEN
    1631,  # ARM
]

# Site groups, keyed by group ID, chosen from the eligible sites in SITE_CHUNKS. A group
# is a list of SITE_IDs, or a list of (column, operator, value) filters on SITE_CHUNKS
# columns (site_id, chunk, ISO3, gis_area_km2) a site must all pass, with operators
# ==, !=, <, <=, >, >=, in, not in, contains. Chunk n of SITE_CHUNKS is the group
# "chunk_<n>", with no entry here
SITE_GROUPS = {
    "OG30": SITE_IDS_OG30,
    "65": SITE_IDS_65,
    "holdout65": SITE_IDS_HOLDOUT65,
    "BOL": [("ISO3", "==", "BOL")],
    "BRA": [("ISO3", "==", "BRA")],
    "MEX": [("ISO3", "==", "MEX")],
}
# Active site group ("chunk_<n>" or a key of SITE_GROUPS), set with the SITE_GROUP
# environment variable (default chunk_0). The cleaned sites, treatment and control cells,
# and experiment outputs are all tagged with it, so groups never overwrite each other.
# A Cloud Run job run over chunks sets CHUNK_IDS instead, a comma-separated list of
# chunks: each task runs the chunk at its task index (CLOUD_RUN_TASK_INDEX)
if os.environ.get("CHUNK_IDS"):
    if os.environ.get("SITE_GROUP"):
        raise ValueError("Set SITE_GROUP or CHUNK_IDS, not both")
    _chunk_ids = os.environ["CHUNK_IDS"].split(",")
    _task_index = int(os.environ.get("CLOUD_RUN_TASK_INDEX", 0))
    SITE_GROUP = f"chunk_{_chunk_ids[_task_index].strip()}"
else:
    SITE_GROUP = os.environ.get("SITE_GROUP") or "chunk_0"
if SITE_GROUP not in SITE_GROUPS and not re.fullmatch(r"chunk_\d+", SITE_GROUP):
    raise ValueError(
        f"Unknown SITE_GROUP {SITE_GROUP!r}; use chunk_<n> or one of {list(SITE_GROUPS)}"
    )
# Tolerance (m) for simplifying cleaned site boundaries
SITE_SIMPLIFY_M = 15
# WDPA realms (REALM) of the features used for sites; Marine is left out
SITE_REALMS = ["Terrestrial", "Coastal"]
# DESIG_ENG of PAs left out of sites and the control-cell mask
MAB_DESIGNATION = "UNESCO-MAB Biosphere Reserve"
# Smallest GIS_AREA sum (km2) of a site's features
MIN_GIS_AREA_KM2 = 100

# Habitat loss analysis period
ANALYSIS_START_YR = 2018
ANALYSIS_END_YR = 2022

# Global Land Cover original class values
GLC_CLASSES = [
    10,
    11,
    12,
    20,
    51,
    52,
    61,
    62,
    71,
    72,
    81,
    82,
    91,
    92,
    120,
    121,
    122,
    130,
    140,
    150,
    152,
    153,
    181,
    182,
    183,
    184,
    185,
    186,
    187,
    190,
    200,
    201,
    202,
    210,
    220,
    0,
]

# Global Land Cover palette
GLC_PALETTE = [
    "#ffff64",
    "#ffff64",
    "#ffff00",
    "#aaf0f0",
    "#4c7300",
    "#006400",
    "#a8c800",
    "#00a000",
    "#005000",
    "#003c00",
    "#286400",
    "#285000",
    "#a0b432",
    "#788200",
    "#966400",
    "#964b00",
    "#966400",
    "#ffb432",
    "#ffdcd2",
    "#ffebaf",
    "#ffd278",
    "#ffebaf",
    "#00a884",
    "#73ffdf",
    "#9ebb3b",
    "#828282",
    "#f57ab6",
    "#66cdab",
    "#444f89",
    "#c31400",
    "#fff5d7",
    "#dcdcdc",
    "#fff5d7",
    "#0046c8",
    "#ffffff",
    "#ffffff",
]

# Global Land Cover class labels
GLC_LABELS = {
    1: "Rainfed cropland",
    2: "Herbaceous cover cropland",
    3: "Tree or shrub cover (Orchard) cropland",
    4: "Irrigated cropland",
    5: "Open evergreen broadleaved forest",
    6: "Closed evergreen broadleaved forest",
    7: "Open deciduous broadleaved forest (0.15<fc<0.4)",
    8: "Closed deciduous broadleaved forest (fc>0.4)",
    9: "Open evergreen needle-leaved forest (0.15< fc <0.4)",
    10: "Closed evergreen needle-leaved forest (fc >0.4)",
    11: "Open deciduous needle-leaved forest (0.15< fc <0.4)",
    12: "Closed deciduous needle-leaved forest (fc >0.4)",
    13: "Open mixed leaf forest (broadleaved and needle-leaved)",
    14: "Closed mixed leaf forest (broadleaved and needle-leaved)",
    15: "Shrubland",
    16: "Evergreen shrubland",
    17: "Deciduous shrubland",
    18: "Grassland",
    19: "Lichens and mosses",
    20: "Sparse vegetation (fc<0.15)",
    21: "Sparse shrubland (fc<0.15)",
    22: "Sparse herbaceous (fc<0.15)",
    23: "Swamp",
    24: "Marsh",
    25: "Flooded flat",
    26: "Saline",
    27: "Mangrove",
    28: "Salt marsh",
    29: "Tidal flat",
    30: "Impervious surfaces",
    31: "Bare areas",
    32: "Consolidated bare areas",
    33: "Unconsolidated bare areas",
    34: "Water body",
    35: "Permanent ice and snow",
    36: "Filled value",
}

# ForTy palette
FORTY_PALETTE = ["1B7837", "7FBF7B", "1D91C0", "E65FA9", "E6AB02", "white", "a0522e"]

# ForTy class labels
FORTY_LABELS = {
    1: "Primary forest: mature",
    2: "Naturally regenerating forest",
    3: "Planted forest",
    4: "Plantation forest",
    5: "Tree crops and agroforestry",
    6: "Other land (non-forest)",
    7: "Primary forest: regrowing",
}

# Driver of habitat loss class labels
DRIVER_LABELS = {
    1: "Cropland",
    2: "Built-up Land",
    3: "Pasture",
    4: "Deforestation without conversion",
    5: "Tree plantations",
}

# RESOLVE Ecoregions biome palette
BIOME_PALETTE = [
    "#38A700",
    "#CCCD65",
    "#88CE66",
    "#00734C",
    "#458970",
    "#7AB6F5",
    "#FEAA01",
    "#FEFF73",
    "#BEE7FF",
    "#D6C39D",
    "#FFEAAF",
    "#FE0000",
    "#CC6767",
    "#FE01C4",
]

# RESOLVE Ecoregions biome labels
BIOME_LABELS = {
    1: "Tropical & Subtropical Moist Broadleaf Forests",
    2: "Tropical & Subtropical Dry Broadleaf Forests",
    3: "Tropical & Subtropical Coniferous Forests",
    4: "Temperate Broadleaf & Mixed Forests",
    5: "Temperate Conifer Forests",
    6: "Boreal Forests/Taiga",
    7: "Tropical & Subtropical Grasslands, Savannas & Shrublands",
    8: "Temperate Grasslands, Savannas & Shrublands",
    9: "Flooded Grasslands & Savannas",
    10: "Montane Grasslands & Shrublands",
    11: "Tundra",
    12: "Mediterranean Forests, Woodlands & Scrub",
    13: "Deserts & Xeric Shrublands",
    14: "Mangroves",
}

# WKT for EPSG:6933 (NSIDC EASE-Grid 2.0 Global projection)
# Earth Engine is unable to parse "EPSG:6933" directly
# Equal-area projection used for calculations in meters
WKT_6933 = """
    PROJCS["WGS 84 / NSIDC EASE-Grid 2.0 Global",
        GEOGCS["WGS 84",
            DATUM["WGS_1984",
                SPHEROID["WGS 84",6378137,298.257223563,
                    AUTHORITY["EPSG","7030"]],
                AUTHORITY["EPSG","6326"]],
            PRIMEM["Greenwich",0,
                AUTHORITY["EPSG","8901"]],
            UNIT["degree",0.0174532925199433,
                AUTHORITY["EPSG","9122"]],
            AUTHORITY["EPSG","4326"]],
        PROJECTION["Cylindrical_Equal_Area"],
        PARAMETER["standard_parallel_1",30],
        PARAMETER["central_meridian",0],
        PARAMETER["false_easting",0],
        PARAMETER["false_northing",0],
        UNIT["metre",1,
            AUTHORITY["EPSG","9001"]],
        AXIS["Easting",EAST],
        AXIS["Northing",NORTH],
        AUTHORITY["EPSG","6933"]]
    """

# Parameters for reduceRegion raster calculations
EE_CRS_METERS = WKT_6933
SCALE_M = 30
MAX_PIXELS = 1e13

# Parameters for habitat intactness calculations
INTERACTION_DISTANCE_M = 500  # meters
BETA = 1 / INTERACTION_DISTANCE_M  # controls the rate of exponential decay
KERNEL_RADIUS_M = (
    5 * INTERACTION_DISTANCE_M
)  # should be proportional to beta to truncate the tail and reduce unnessary computation expense
INTACTNESS_SCALE_M = 60  # pixel size in meters
KERNEL_RADIUS_PIXELS = math.ceil(KERNEL_RADIUS_M / INTACTNESS_SCALE_M)
KERNEL_SIZE_PIXELS = KERNEL_RADIUS_PIXELS * 2 + 1  # width and height of the kernel
TILE_SCALE = 4
# Largest width and height (km, in GPD_CRS_METERS) of the pieces a site is split into
# for intactness, one Earth Engine request each
INTACTNESS_CHUNK_KM = 100

# Parameters for habitat loss calculations
LOSS_OPENING_RADIUS_M = 30  # meters

# General parameters for treatment and control cells
CELL_SIZE_M = 1000
GPD_CRS_PARQUET = "EPSG:4326"
GPD_CRS_METERS = "EPSG:6933"
RAND_SEED = 42

# Covariates used to match treatment and control cells
COVARIATES = [
    "elevation",
    "slope",
    "treecover2000",
    "travel_time",
    "log_pop_density",
    "human_footprint",
    "ag_suitability",
]

# Parameters for MDM
# Match diagnostics and report card of a site group ({group}) and of the active one,
# written by MDM_match_cells.py
MATCH_DIAGNOSTICS_TEMPLATE = (
    f"gs://{GCS_BUCKET}/match_diagnostics/diagnostics_{{group}}.csv"
)
MATCH_REPORT_CARD_TEMPLATE = (
    f"gs://{GCS_BUCKET}/match_diagnostics/report_card_{{group}}.csv"
)
MATCH_DIAGNOSTICS = MATCH_DIAGNOSTICS_TEMPLATE.format(group=SITE_GROUP)
MATCH_REPORT_CARD = MATCH_REPORT_CARD_TEMPLATE.format(group=SITE_GROUP)
CALIPER_MDM = 2.0
N_NEIGHBORS_MDM = 1  # number of control cells for every treatment cell
# How in-caliper candidates are assigned under the reuse cap:
# "greedy": hardest-to-match treatment cells first, each takes its nearest available controls
# "optimal": most matched treatment cells, then covariate balance (see BALANCE_SMD_TARGET),
# then most pairs, then least total distance
MATCHING_ALGORITHM = "optimal"
# Optimal matching only considers each treatment cell's nearest N in-caliper candidates
OPTIMAL_MAX_CANDIDATES = 20
# Each optimal matching solve stops after this many branch-and-bound nodes or seconds and
# keeps the best solution found.
OPTIMAL_NODE_LIMIT = 2000
OPTIMAL_TIME_LIMIT_S = 60
# Reuse cap: min(reuse_ceiling, max(1, ceil(reuse_frac × n_treat × k)))
MAX_CONTROL_REUSE_FRAC = (
    0.05  # reuse_frac: max share of matched pairs from any one control
)
MAX_CONTROL_REUSE_CEILING = (
    8  # reuse_ceiling: hard ceiling on number of times a control can be used
)
# Per-covariate calipers: a control must also be within this many pooled SDs of the
# treatment cell on each listed covariate (on top of the Mahalanobis caliper)
PER_COVARIATE_CALIPERS = {
    "elevation": 1,
    "travel_time": 1,
    "treecover2000": 1,
    "human_footprint": 1,
    "ag_suitability": 1,
    "log_pop_density": 1,
    "slope": 1,
}
# A covariate is balanced if its |SMD| after matching is at or below this (Feng et al. 2022)
BALANCED_SMD_THRESHOLD = 0.2
# Optimal matching aims to get every covariate's |SMD|
# at or below this target, without reducing the number of matched treatment cells.
# "None" turns balance constraints off. Supports N_NEIGHBORS_MDM <= 2
BALANCE_SMD_TARGET = BALANCED_SMD_THRESHOLD
# Variance ratios (matched treatment / matched control variance) are left
# blank when both groups have almost no spread (SD below this fraction of the pre-match
# pooled SD), since a ratio of two near-zero variances is meaningless
VARIANCE_RATIO_MIN_SD = 0.1

# Parameters for the per-site report card ("assessable": Yes / Caution / No)
# No if any: match coverage too low, or any covariate very imbalanced
REPORT_NO_MIN_COVERAGE = 0.50
REPORT_NO_MAX_SMD = 0.5
# Yes if all: enough matched treatment cells, high enough match coverage,
# every covariate balanced, matched cells representative of the whole site,
# few cross-border pairs
REPORT_YES_MIN_COVERAGE = 0.75
REPORT_YES_MAX_SMD = BALANCED_SMD_THRESHOLD
REPORT_YES_MAX_MATCHED_VS_ALL_TREAT_SMD = BALANCED_SMD_THRESHOLD
REPORT_YES_MAX_CROSS_BORDER = 0.10
# Caution otherwise

REPORT_CARD_COLUMNS = [
    "site_id",
    "n_matched_treat",
    "match_coverage_pct",
    "common_support_pct",
    "matched_vs_all_treat_smd",
    "max_abs_smd_after",
    "worst_covariate",
    "avg_abs_smd_after",
    "avg_abs_pair_diff",
    "n_covariates_balanced",
    "cross_border_pct",
    "reason",
    "assessable",
]

# Parameters for treatment cell sampling
# Treatment cells per site follow Cochran (1977, section 4.6): n = n0 / (1 + n0 / N), where
# n0 = 1 / e^2, N is the site's number of valid interior land cells, and e is the target
# standard error of the site's treatment-cell mean, in units of that site's standard deviation
TREATMENT_SE_TARGET = 0.05  # e; n0 = 400 cells for very large sites
MIN_LAND_FRACTION = 0.5  # drop treatment (and control) cells that are mostly water
# Sites are dropped with fewer than this many land treatment cells available, kept after
# covariate extraction, or matched
MIN_TREATMENT_CELLS = 1
# Smallest treatment sample: sites with fewer land cells than this take every land cell
TREATMENT_SAMPLE_FLOOR = 200

# Parameters for control cell sampling
CONTROL_INNER_BUFFER_M = 10_000  # minimum distance (m) from site
CONTROL_OUTER_BUFFER_M = 200_000  # maximum distance (m) from site
CONTROL_SIMPLIFY_M = 100  # tolerance (m) for simplifying site boundaries
CONTROL_SPACING_M = 3000  # minimum distance (m) between control cells
# number of control cells to sample for each site
CONTROL_N_SAMPLES_MIN = 4000  # floor on control cells per site (small sites still need plenty of samples to find rare matches)
CONTROL_N_SAMPLES_MAX = (
    10000  # cap on control cells per site so large parks do not over-sample
)
CONTROL_SAMPLES_PER_TREAT = 10  # target number of control cells per treatment cell (larger sites with more treatment cells need more control cells)

# Parameters for regression adjustment of relative effectiveness scores
REG_ADJ_MIN_CONTROLS_PER_COVARIATE = 10
# A regression model is fitted on a site's matched control cells only if there are at least this many per covariate;
# otherwise the site's scores are left unadjusted.
# A covariate gets a slope only if its SD among the matched controls is at least this share of its SD among all
# matched cells; below it the slope is extrapolated (data_analysis_plan.md, open item 1)
REG_ADJ_MIN_SD_RATIO = 0.01

# ------------------------------------------------------------------------------------------------
# FILE PATHS
# ------------------------------------------------------------------------------------------------

# Data directory
REPO_DATA_DIR = "data/"

# Inputs:
# ----------
# Every eligible site and its chunk, and the index of the last chunk (chunks are numbered
# from 0), written by chunker.py
CHUNKS_PREFIX = "chunks/"  # stored in the GCS bucket
SITE_CHUNKS = f"gs://{GCS_BUCKET}/{CHUNKS_PREFIX}site_chunks.parquet"
CHUNKS_META = f"gs://{GCS_BUCKET}/{CHUNKS_PREFIX}chunks.json"
# Paths ending in _TEMPLATE take a site group's name as {group}; the same names without
# _TEMPLATE are the paths of the active SITE_GROUP
# Cleaned geometries of a site group, written by clean_sites.py, with a JSON summary of
# the run (group, WDPA update times, counts)
SITE_GEOMS_PREFIX = "site_geoms/"  # stored in the GCS bucket
SITE_GEOMS_TEMPLATE = (
    f"gs://{GCS_BUCKET}/{SITE_GEOMS_PREFIX}site_geoms_{{group}}.parquet"
)
SITE_GEOMS_META_TEMPLATE = (
    f"gs://{GCS_BUCKET}/{SITE_GEOMS_PREFIX}site_geoms_{{group}}.json"
)
SITE_GEOMS = SITE_GEOMS_TEMPLATE.format(group=SITE_GROUP)
SITE_GEOMS_META = SITE_GEOMS_META_TEMPLATE.format(group=SITE_GROUP)
# Sites dropped for too few treatment cells, with the step and reason, written by
# get_treatment_cells.py and MDM_match_cells.py
DROPPED_SITES_TEMPLATE = (
    f"gs://{GCS_BUCKET}/{SITE_GEOMS_PREFIX}dropped_sites_{{group}}.csv"
)
DROPPED_SITES = DROPPED_SITES_TEMPLATE.format(group=SITE_GROUP)

# Outputs:
# ----------
# export_covariate_stack.py: global 1 km covariate stack (Earth Engine asset), read by
# extract_cell_covariates.py
COVARIATE_STACK_ASSET_ID = f"projects/{PROJECT}/assets/covariates_1km"
# GeoTIFF file name prefix the stack is exported to before ingestion into the asset
COVARIATE_STACK_GCS_PREFIX = f"gs://{GCS_BUCKET}/covariate_stack/covariates_1km"
# Band order of the stack
COVARIATE_STACK_BANDS = COVARIATES + ["land_frac"]
# Treatment and control cells for the active site group, stored in the GCS bucket
CELLS_PREFIX = "cells/"
# get_treatment_cells.py
TREATMENT_CELLS_TEMPLATE = (
    f"gs://{GCS_BUCKET}/{CELLS_PREFIX}treatment_cells_{{group}}.parquet"
)
TREATMENT_CELLS = TREATMENT_CELLS_TEMPLATE.format(group=SITE_GROUP)
# get_control_cells.py
CONTROL_CELLS_TEMPLATE = (
    f"gs://{GCS_BUCKET}/{CELLS_PREFIX}control_cells_{{group}}.parquet"
)
CONTROL_CELLS = CONTROL_CELLS_TEMPLATE.format(group=SITE_GROUP)
# extract_cell_covariates.py: covariates for each site's candidate cells, one file per
# site, read by MDM_match_cells.py
CELL_COVARIATES_PREFIX = f"cell_covariates/{SITE_GROUP}/"
# MDM_match_cells.py (optional): each site's match table and matched cells;
# relative_effectiveness.py: each site's scored pairs
MATCHES_PREFIX_TEMPLATE = "matches/{group}/"
MATCHES_PREFIX = MATCHES_PREFIX_TEMPLATE.format(group=SITE_GROUP)
# absolute_effectiveness.py: one row of habitat condition and loss results per site
ABSOLUTE_RESULTS_TEMPLATE = (
    f"gs://{GCS_BUCKET}/absolute_results/absolute_results_{{group}}.csv"
)
ABSOLUTE_RESULTS = ABSOLUTE_RESULTS_TEMPLATE.format(group=SITE_GROUP)
# relative_effectiveness.py: one row of relative scores per site
RELATIVE_RESULTS_TEMPLATE = (
    f"gs://{GCS_BUCKET}/relative_results/relative_results_{{group}}.csv"
)
RELATIVE_RESULTS = RELATIVE_RESULTS_TEMPLATE.format(group=SITE_GROUP)
# unchunker.py: every chunk's tables merged, with dropped sites and a summary
GLOBAL_RESULTS_PREFIX = f"gs://{GCS_BUCKET}/global_results/"

# National run (src/national_stats/pipeline/): one country per run; each _TEMPLATE takes
# the country's ISO3 as {country}
NATIONAL_RUN_PREFIX = f"gs://{GCS_BUCKET}/national_run/"
# chunker.py: every country and its chunk (one per chunk), and the last chunk index
NATIONAL_CHUNKS = f"{NATIONAL_RUN_PREFIX}chunks/country_chunks.parquet"
NATIONAL_CHUNKS_META = f"{NATIONAL_RUN_PREFIX}chunks/chunks.json"
# unchunker.py: every country's tables merged, with dropped steps and a summary
NATIONAL_GLOBAL_RESULTS_PREFIX = f"{NATIONAL_RUN_PREFIX}global_results/"
# clean_country.py: cleaned boundary, JSON summary of the run, and PA attributes
NATIONAL_COUNTRY_GEOMS_TEMPLATE = (
    f"{NATIONAL_RUN_PREFIX}country_geoms/country_geoms_{{country}}.parquet"
)
NATIONAL_COUNTRY_GEOMS_META_TEMPLATE = (
    f"{NATIONAL_RUN_PREFIX}country_geoms/country_geoms_{{country}}.json"
)
NATIONAL_PA_TABLE_TEMPLATE = (
    f"{NATIONAL_RUN_PREFIX}country_geoms/pa_table_{{country}}.parquet"
)
# Steps that dropped the country, with the reason (dropped_countries.py)
NATIONAL_DROPPED_COUNTRY_TEMPLATE = (
    f"{NATIONAL_RUN_PREFIX}country_geoms/dropped_country_{{country}}.csv"
)
# get_treatment_cells.py: tagged treatment cells, and the counts that sized them
NATIONAL_TREATMENT_CELLS_TEMPLATE = (
    f"{NATIONAL_RUN_PREFIX}cells/treatment_cells_{{country}}.parquet"
)
NATIONAL_TREATMENT_COUNTS_TEMPLATE = (
    f"{NATIONAL_RUN_PREFIX}cells/treatment_counts_{{country}}.json"
)
# get_control_cells.py
NATIONAL_CONTROL_CELLS_TEMPLATE = (
    f"{NATIONAL_RUN_PREFIX}cells/control_cells_{{country}}.parquet"
)
# extract_cell_covariates.py
NATIONAL_CELL_COVARIATES_TEMPLATE = (
    f"{NATIONAL_RUN_PREFIX}cell_covariates/cell_covariates_{{country}}.parquet"
)
# MDM_match_cells.py: match table, treatment table, cells used and matched cells
NATIONAL_MATCH_TABLE_TEMPLATE = (
    f"{NATIONAL_RUN_PREFIX}matches/match_table_mdm_{{country}}.parquet"
)
NATIONAL_TREAT_TABLE_TEMPLATE = (
    f"{NATIONAL_RUN_PREFIX}matches/treat_table_mdm_{{country}}.parquet"
)
NATIONAL_CELLS_USED_TEMPLATE = (
    f"{NATIONAL_RUN_PREFIX}matches/cells_used_mdm_{{country}}.parquet"
)
NATIONAL_MATCHED_CELLS_TEMPLATE = (
    f"{NATIONAL_RUN_PREFIX}matches/matched_cells_mdm_{{country}}.parquet"
)
# MDM_match_cells.py: match diagnostics and report card
NATIONAL_MATCH_DIAGNOSTICS_TEMPLATE = (
    f"{NATIONAL_RUN_PREFIX}match_diagnostics/diagnostics_{{country}}.csv"
)
NATIONAL_MATCH_REPORT_CARD_TEMPLATE = (
    f"{NATIONAL_RUN_PREFIX}match_diagnostics/report_card_{{country}}.csv"
)
# relative_effectiveness.py: scored pairs and the relative results row
NATIONAL_SCORED_PAIRS_TEMPLATE = (
    f"{NATIONAL_RUN_PREFIX}matches/scored_pairs_mdm_{{country}}.parquet"
)
NATIONAL_RELATIVE_RESULTS_TEMPLATE = (
    f"{NATIONAL_RUN_PREFIX}relative_results/relative_results_{{country}}.csv"
)
# absolute_effectiveness.py: the absolute results row and the tag sums
NATIONAL_ABSOLUTE_RESULTS_TEMPLATE = (
    f"{NATIONAL_RUN_PREFIX}absolute_results/absolute_results_{{country}}.csv"
)
NATIONAL_TAG_SUMS_TEMPLATE = (
    f"{NATIONAL_RUN_PREFIX}absolute_results/tag_sums_{{country}}.parquet"
)
# absolute_effectiveness.py: each piece's sums while the step runs, kept if it fails
NATIONAL_ABSOLUTE_PIECES_TEMPLATE = f"{NATIONAL_RUN_PREFIX}absolute_pieces/{{country}}/"
# Earth Engine request timeout (ms); a request with no response by then is not retried
EE_DEADLINE_MS = 360_000
# Number of Earth Engine requests to run at once
EE_N_WORKERS = 8
# Attempts per site (or chunk of cells) for transient Earth Engine errors other than
# rate limits
EE_MAX_ATTEMPTS = 5
# Wait (s) before the first retry; doubles before each later one, up to EE_MAX_RETRY_WAIT_S
EE_RETRY_WAIT_S = 30
EE_MAX_RETRY_WAIT_S = 300
# Total wait (s) for a rate-limited site (or chunk of cells) before it fails
EE_RATE_LIMIT_MAX_WAIT_S = 3600

# Archived:
# ----------
# PSM_fit_global_model.ipynb
STATE_FILE = REPO_DATA_DIR + "psm/psm_tile_state.json"
# PSM_global_grid_creation.py
PSM_GLOBAL_GRID = REPO_DATA_DIR + "Ghana_global_grid.parquet"
PSM_TEST_AOI = REPO_DATA_DIR + "Ghana.geojson"
PSM_TEST_PAS = REPO_DATA_DIR + "Ghana_PAs.geojson"
# PSM_grid_creation.py
BUFFER_10KM = REPO_DATA_DIR + "test_sites_10km_4326.parquet"
BUFFER_50KM = REPO_DATA_DIR + "test_sites_50km_4326.parquet"
EXCLUSION_ZONE = REPO_DATA_DIR + "test_sites_exclusion_zone_4326.parquet"
WIDER_LANDSCAPE = REPO_DATA_DIR + "test_sites_wider_landscape_4326.parquet"
GRID_1KM = REPO_DATA_DIR + "test_sites_1km_grid_4326.parquet"
PSM_GRID_1KM = REPO_DATA_DIR + "test_sites_TPA_PSM_GRID.parquet"

# ------------------------------------------------------------------------------------------------
# ARCHIVED PSM PARAMETERS (src/archive, notebooks/archive)
# ------------------------------------------------------------------------------------------------

# PSM_match_cells.py
CALIPER_PSM = 0.2
N_NEIGHBORS_PSM = 4  # number of control cells for every treatment cell

# PSM_fit_global_model.ipynb: global propensity score model
TOTAL_POINTS = 100000  # total number of samples to collect globally
TREAT_CONTROL = (1, 2)  # ratio of protected to unprotected samples
MIN_PER_STRATUM = 50  # minimum number of samples per stratum
PSM_SAMPLES_PREFIX = "psm_samples/covariates_7/"  # prefix for PSM samples in GCS bucket
STRATA_ASSET_ID = f"projects/{PROJECT}/assets/TPAE/strata_1km"
