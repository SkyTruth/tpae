# National statistics

Site-level results describe individual PAs but can't be aggregated into headline statistics: evaluated sites aren't a representative sample of PAs, overlapping PA area is double-counted, and each site has its own local control region. The national run answers the aggregate questions instead: how effective is a country's protected land, and are the world's PAs effective?

Each country's protected land is analyzed as one site and compared with unprotected land in the same country, or in neighbouring countries as a fallback. National results can then be combined into world results, or aggregated by categories such as biome, region, IUCN category, PA size class, designation year, etc.

The methodology stays consistent with the site-level run (`src/data_analysis/data_analysis_plan.md`): the same covariates, matching, scores, uncertainty method, match gate, thresholds, and tier tables. This document describes what differs and how the code in this folder works.

## Pipeline order

The processing pipeline is nine scripts in `src/national_stats/pipeline/`, run from the repository root in this order. Steps 0 and 8 run once; steps 1–7 run once per country.

| Step | Script | Runs | What it does |
|---|---|---|---|
| 0 | `chunker.py` | once | Lists the countries (the 218 geoBoundaries ADM0 features less Antarctica), one per chunk, smallest first, with Russia listed but without a chunk, and records the WDPA release and boundaries asset |
| 1 | `clean_country.py --country ISO3` | per country | Cleans the boundary, and saves the country's PAs and parent country |
| 2 | `get_treatment_cells.py --country ISO3` | per country | Samples and tags the treatment cells |
| 3 | `get_control_cells.py --country ISO3` | per country | Samples control cells in the country and across the border |
| 4 | `extract_cell_covariates.py --country ISO3` | per country | Reads the cells' covariates |
| 5 | `MDM_match_cells.py --country ISO3` | per country | Matches treatment and control cells |
| 6 | `relative_effectiveness.py --country ISO3` | per country | Scores the matched pairs |
| 7 | `absolute_effectiveness.py --country ISO3` | per country | Scores all the protected land, and saves the tag sums |
| 8 | `unchunker.py` | once | Checks every country's outputs and merges them (`--allow-partial` while the run is in progress) |

Notes:
- **Chunking is set up to mirror the site-level run, but each "chunk" is one country.** Each country is represented by its 3-letter ISO3 code (e.g. BRA for Brazil). This ISO3 code, `country`, is analogous to `SITE_ID` in the site-level run. Each `country` code then maps to a `chunk` ID in `gs://tpara/national_run/chunks/country_chunks.parquet`, numbered from 0, and `chunker.load_chunk_country(n)` returns the ISO3 of chunk n. The step scripts take only `--country`.
- **One step at a time per country.** Steps 1–7 run in order, each after the step before has finished for that country. No two steps may run for the same country at once.

- **Chunk order and exclusions.** Chunks go from the smallest country to the largest.
  - `chunker.SKIPPED_COUNTRIES` (Russia, run on its own) are listed with a blank chunk, so a run over chunks 0 to the last chunk index leaves them out, while the unchunker still checks and merges their outputs.
  - `chunker.EXCLUDED_COUNTRIES` (Antarctica) are left out of the table, so they are neither run nor in any results.

- **After a new WDPA release,** re-export the one-time assets before the run (see *One-time assets*).

- `notebooks/national_stats.ipynb` runs steps 1–7 for one country with the same functions, plus maps and checks, without saving anything. It is the way to test the pipeline on a single country and visualize results.

## Outputs

- Outputs all go under `gs://tpara/national_run/`.
- Every path is a `NATIONAL_*` constant in `src/utils/variables.py`.
- Files are labeled by the country's ISO3.
- There is one file per country, and the unchunker merges them.

| Folder | Files (example for Costa Rica) | Written by |
|---|---|---|
| `chunks/` | `country_chunks.parquet` (country, chunk, name, area, boundaries asset, WDPA update time), `chunks.json` (last chunk index) | `chunker.py` |
| `country_geoms/` | `country_geoms_CRI.parquet` (cleaned boundary, parent country), `country_geoms_CRI.json` (run summary), `pa_table_CRI.parquet` (attributes of every PA used) | `clean_country.py` |
| `country_geoms/` | `dropped_country_CRI.csv` (step and reason of each step that dropped the country) | every step |
| `cells/` | `treatment_cells_CRI.parquet` (with tags), `treatment_counts_CRI.json` (n_protected, n_interior, n_target, n_drawn) | `get_treatment_cells.py` |
| `cells/` | `control_cells_CRI.parquet` | `get_control_cells.py` |
| `cell_covariates/` | `cell_covariates_CRI.parquet` | `extract_cell_covariates.py` |
| `matches/` | `match_table_mdm_CRI.parquet`, `treat_table_mdm_CRI.parquet`, `cells_used_mdm_CRI.parquet`, `matched_cells_mdm_CRI.parquet` | `MDM_match_cells.py` |
| `match_diagnostics/` | `diagnostics_CRI.csv`, `report_card_CRI.csv` | `MDM_match_cells.py` |
| `matches/` | `scored_pairs_mdm_CRI.parquet` | `relative_effectiveness.py` |
| `relative_results/` | `relative_results_CRI.csv` | `relative_effectiveness.py` |
| `absolute_results/` | `absolute_results_CRI.csv` (with the area and intactness sums), `tag_sums_CRI.parquet` | `absolute_effectiveness.py` |
| `absolute_pieces/` | `CRI/*.json` (one piece's sums each), only while the step runs or after it failed | `absolute_effectiveness.py` |
| `global_results/` | `country_geoms.parquet`, `pa_tables.parquet`, `treatment_counts.csv`, `diagnostics.csv`, `report_card.csv`, `relative_results.csv`, `absolute_results.csv`, `tag_sums.parquet`, `dropped_countries.csv`, `summary.json` | `unchunker.py` |

## Dropped and absolute-only countries

Every cleaned country gets absolute results. A country that fails a relative step becomes absolute-only rather than dropped altogether.

- **Drop records.** `pipeline/dropped_countries.py` keeps the site run's table (country, step, reason), one file per country, and each step's dependencies (`DEPENDS_ON`). A step skips a country dropped at any step it depends on, so absolute effectiveness skips only countries dropped at cleaning. Recording a step clears the records of the steps that depend on it.
- **Stale outputs.** A step that drops a country deletes its own outputs from an earlier run, so later steps can't read them. The treatment counts, match diagnostics and report card are kept, as the record of why.
- **Absolute reruns.** The absolute step saves each piece's sums in `absolute_pieces/` as it finishes and tries every piece before failing, naming the pieces that failed. A rerun with the same WDPA release recomputes only the missing pieces. The folder is deleted once the country's results are saved. After a code change to the sums of pieces that already finished, delete the folder before rerunning.
- **Why a country might be dropped or absolute-only:**
  - cleaning: no PAs (Terrestrial or Coastal), so no results;
  - absolute effectiveness: no protected land with land cover (`NoLandCoverError`), so no results;
  - relative effectiveness: fewer interior, control, kept or matched cells than the site run's minimums (`relative_drop_reason`), or no land cover images over the country (`land_cover_drop_reason`), so absolute-only;
  - errors such as timeouts, recorded as "failed: …".

The unchunker checks, for every country, that:
- it was cleaned or dropped at cleaning;
- each file its steps should have written exists, unless a drop explains it; a missing file means a step hasn't run or was interrupted, e.g. a task killed before it could record a failure;
- each file is newer than the files it was built from;
- it was cleaned from the chunk table's WDPA release and boundaries asset, and its tables hold only its own rows.

Nothing is merged if a check fails. A table is merged only if no drop blocks it, so outputs left from an earlier run are never merged. Failed steps count as recorded drops, and `summary.json` lists them for rerunning.

## Protected land

Built in `country_cells.py`:

- **PAs** are every PA (not OECMs) that intersects the country boundary, of any size: Terrestrial or Coastal; Inscribed, Adopted, Designated or Established; not a UNESCO-MAB Biosphere Reserve; and designated before 2018.
- **PAs are painted onto one 0/1 layer**, so overlapping and adjacent PAs merge and none is double-counted.
- **Undated and re-dated PAs are dated with the December 2017 WDPA.** PAs with no reported designation year (`STATUS_YR = 0`) and PAs dated 2018 or later count when their land was already protected in the 2017 version of the WDPA (`WCMC/WDPA/201712/polygons`). The current WDPA decides what is protected; the 2017 snapshot only dates it.
  - There is 16.7 million km² of protected land dated pre-2018. This step adds 0.71 million km² of `STATUS_YR = 0` land and 0.57 million km² of >=2018-dated land, increasing the amount of analyzed protected land by 7.7% (`status_yr_zero.ipynb`). It restores most of the protected land of Indonesia, Nigeria, Côte d'Ivoire, Tanzania and Senegal.
  - IDs don't carry over between WDPA versions, so the 2017 version is compared spatially, not matched by ID.
- **Parent country** is the most common PRNT_ISO3 of the country's own PAs, so territory results can also be aggregated by sovereign country.

## Cells and matching

- **Treatment cells** are a random sample of 1 km land cells fully inside the protected land whose centers are in the country, counted and sampled in 100 km pieces (see *Treatment sample size*).
- Treatment cells are tagged with various attributes so that results can later be broken down by attribute. These tags are separate from covariates and are not used for matching.
  - IUCN category: the strictest where PAs overlap (Ia > Ib > II > III > IV > V > VI > not reported/assigned/applicable).
  - Designation year: the earliest of the dated PAs; blank on land dated only by the 2017 snapshot.
  - PA size (`largest_part_km2`): the land of the largest PA polygon part covering the cell.
- **Control cells** are sampled from unprotected land within the country, using the control mask (see *Control mask*). They are sampled at 3 km spacing, or at 1 km spacing when 3 km spacing can't supply enough controls.
- **Cross-border fallback.** A second control sample comes from land in neighbouring countries within 200 km of the border. Matching uses it only for treatment cells with no in-caliper control of the same biome in their own country.

## Treatment and control sample size

Each country's treatment sample size is proportional to its protected land area (1 cell per 500 km²), with a minimum (800 matched cells).

- **800 cell minimum:** Using the site-level results, we experimentally determined that at a sample size of 800 matched cells, relative condition is decisive (Better or No better) for 96% of large sites whatever the estimate, and relative loss for about 85% (`treatment_sample_size.ipynb`).
- **1 cell per 500 km²:** Seven countries go above the floor (Brazil with about 5,000 cells, Russia, Australia, the USA, Canada, India and Venezuela), holding 51% of the world's protected land. That makes 143,000 treatment cells in all, 10% more than the floor alone, and a world effective sample size of 51,000, against 7,500 for Yamane.
- **The target sample size is for matched cells, so treatment cells are oversampled to account for incomplete match coverage.** We sample 2x the target sample size. Matching is run first using only the target sample size; if fewer than the target match, then matching is run again using the additional sampled cells.
- **Controls:** 10 per target treatment cell in the country, at least 4,000, with no cap.
- **Sampling fraction:** the CIs' finite population correction uses each country's treatment cells used ÷ total interior cells, saved in the treatment counts.

## Control mask

**Rules:**
- No control cell may contain any protected land.
- Control cells must be at least 10 km from large PAs (>= 100 km² land area). They can be any distance from smaller PAs.

**Build:** The control mask is precomputed and exported once (see *One-time assets*).

## Scores, uncertainty and tiers

- **Absolute condition and loss** are computed over every protected pixel in the country, in 200 km pieces split into quarters when one is too heavy (`country_absolute.analyze_country`). The absolute row also saves its area and intactness sums, so countries and groups can be pooled.
- **Land cover gaps.** GLC-FCS30D has no data over some islands that the Hansen land mask counts as land. Absolute results and tag sums count only land with land cover in the start and end years; the rest is saved as `no_land_cover_km2`. A country with no protected land under land cover gets no results, and one with no land cover images at all can't be scored for relative results either.
- **Relative condition and loss** come from the matched pairs, regression adjusted. Relative loss is weighted by pair habitat weight. A covariate gets no regression slope if its SD among the matched controls is under 1% of its SD among all matched cells (`REG_ADJ_MIN_SD_RATIO`).
- **Avoided habitat loss** in km² is the mean pair loss difference with 1/k match weights only, times the country's protected land area, over the window. Relative loss isn't an area quantity, because pairs are weighted by habitat.
- **CIs** come from `data_analysis/relative_uncertainty.py`: 10 km blocks, the finite population correction, and a 90% t-CI with Satterthwaite df.
- **Match gate:** every covariate SMD ≤ 0.2; at least 15 matched treatment cells; representative matches (matched vs all treatment cells SMD ≤ 0.2); adjusted scores within −1 to 1. A country that fails gets absolute results only in its tier.
- **Thresholds and δ:** condition is Good at ≥ 0.9; loss is Good at ≤ 0.1% of land lost per year; condition δ is 0.1; loss δ is 0.1% per year × mean pair weight; relative loss is N/A below 5 effective loss pairs.
- **Tiers** come from `data_analysis/tiers.site_tiers` with `cleaned_results.RULES`.

## Aggregation

`aggregate.py`, run by `pipeline/aggregate_results.py`.

**Combine the scores, then apply the tier rules; never combine tiers.** The world's protected land is treated as one site: its four scores combine the national scores, and the same thresholds, δ and tables give it a tier. Continents combine their countries the same way, and IUCN categories, biomes, biome groups, size classes and designation-year classes combine their groups the same way.

`group_results.csv` holds every grouping, one row per group: the world, continents, IUCN categories, biomes, biome groups, size classes and designation-year classes. Absolute loss is saved both over the window and per year (`abs_loss_pct_per_year`, what the tier judges).

- **Biome groups** (`country_absolute.BIOME_GROUPS`) merge related RESOLVE biomes into 7: tropical & subtropical forests (moist broadleaf, dry broadleaf, coniferous); temperate forests (broadleaf & mixed, conifer); boreal forests & tundra; grasslands, savannas & shrublands (tropical & subtropical, temperate, montane); flooded grasslands & mangroves; Mediterranean forests, woodlands & scrub; and deserts & xeric shrublands. Land outside every ecoregion stays "no biome".
- **Size classes** (`country_absolute.SIZE_CLASSES`) by the land of the largest polygon part: under 100, 100–1,000, 1,000–10,000 and 10,000+ km². Smaller classes had too few matched cells for relative results.
- **Designation-year classes** (`country_absolute.year_classes`): before 1950, then decades from the 1950s to the 2000s, 2010–2017, and "year unknown" for land dated only by the 2017 snapshot.
- **Continents** (`continents.csv`): UN M49 regions with the Americas split into North America (with Central America and the Caribbean) and South America; Russia is in Europe. Areas M49 lacks (disputed areas, Kosovo, Taiwan) are placed by location. Each country counts whole in one continent, territories included (French Guiana counts with France, in Europe), since relative results can't be split.

| Score | Combined as |
| --- | --- |
| Absolute condition and loss | Pooled from the national area and intactness sums, as if all protected land were one site |
| Relative condition | Mean of national scores weighted by protected land area, over countries with relative results |
| Relative loss | Mean of national scores weighted by protected land area × mean pair weight, so it stays habitat-weighted; δ uses the combined mean pair weight |
| Avoided loss (km²) | Summed over countries |

- **Coverage:** absolute scores cover every country, relative scores only countries with relative results. Results report that share of protected land; missing countries aren't imputed.
- **Groups.** A group's relative scores within a country come from its own treatment cells and their pairs, with the gate applied within the group, and combine across countries weighted by the group's protected land in each country from the tag sums. A group with land but no treatment cells counts against coverage. A group's absolute scores pool the tag sums of its codes over countries.
  - Weighting by the group's share of treatment cells was rejected: treatment cells are interior cells, so they favour large PAs, and a cell takes the strictest category anywhere in it. Each country × group row still saves both shares; their ratio shows how well the cells cover the group.
  - **Tag sums:** each protected pixel's IUCN category, biome, designation year and size bin are packed into one tag code (`country_absolute.tag_code_image`), and the absolute step saves the area and intactness sums of each code. Size is binned a tenth of a power of ten wide, and year by year, so class boundaries can be set after the run; size class boundaries fall on bin edges, such as 1, 10, 100 and 1,000 km².
- **Balance.** Combining whole countries needs no new balance check: country is an exact matching stratum for every pair except the flagged cross-border ones, and the world SD is at least the average country SD, so if every included country has |SMD| ≤ 0.2, so does the world. Two diagnostics are reported instead of gating:
  - the area-weighted signed SMD of each covariate across included countries, since averaging shrinks the CI but not bias;
  - covered vs uncovered protected land: absolute condition, absolute loss and treatment-cell covariates of the countries with and without relative results.

  Groups that split a country's pairs (IUCN categories, biomes) are re-checked within each country × group, with the full site diagnostics and gate, since matching balances the country's pairs as a whole. The regression adjustment keeps the country's slopes.
- **Spread across national tiers:** the share of the world's protected land in each national tier.

## One-time assets

Earth Engine assets in `projects/tpara-512319/assets/`, built before a run. The control mask and the part tables are rebuilt after each WDPA release; the covariate stack only when the covariates change.

- **`covariates_1km`:** the global 1 km covariate stack, shared with the site run (`src/covariates/export_covariate_stack.py`).
- **`large_pa_parts`** and **`control_clearance_1km`:** `src/cells/export_control_mask.py` saves the PA and OECM polygon parts with at least 100 km² of land as a table, then exports each 1 km cell's distance to the nearest protected land and to the nearest large part, and ingests them as the control mask. It records the WDPA release it was built from; `clean_country.py` warns if that isn't the current one.
- **`pa_part_sizes`:** every polygon part of the PAs the national run uses, with its land, for the size tag (`country_cells.export_pa_parts`, about 4.5 hours).

## Code

- `country_cells.py`: countries, PAs and protected land, treatment and control sampling, tags, covariates, matching, and the relative-track drop rules.
- `country_absolute.py`: the rasters, absolute results, tag codes and tag sums, and the land cover checks.
- `country_relative.py`: scoring the matched cells, scored pairs and the relative results row.
- `country_summary.py`: CIs, diagnostics and the gate for a country and for each country × group.
- `aggregate.py`: combining countries and groups, and the tiers.
- `pipeline/`: the step scripts (*Pipeline order*), `dropped_countries.py`, and the post-processing scripts.
- Analysis notebooks behind the decisions above: `status_yr_zero.ipynb` (dating undated PAs), `control_mask_threshold.ipynb` and `control_land_by_country.ipynb` (control mask and control supply), `treatment_sample_size.ipynb` (sample size).

## To be decided in post-processing

The run saves what these need:
1. **The representativeness gate,** a parameter of `cleaned_results.py` and `aggregate_results.py`.
2. **Combining territories with their parent country,** from the national rows and `parent_iso3`.

Size classes, designation-year classes and regions (continents) were decided on 2026-12-23 (*Aggregation*).
