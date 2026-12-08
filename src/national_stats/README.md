# National statistics

Site-level results describe individual PAs but can't be aggregated into headline statistics: evaluated sites aren't a representative sample of PAs, overlapping PA area is double-counted, and each site has its own local control region. The national run answers the aggregate questions instead: how effective is a country's protected land, and are the world's PAs effective?

Each country's protected land is analyzed as one site and compared with unprotected land in the same country, or in neighbouring countries as a fallback. National results then combine into world, IUCN-category and biome results.

The methodology stays consistent with the site-level run (`src/data_analysis/data_analysis_plan.md`): the same covariates, matching, scores, uncertainty method, match gate, thresholds, δ and tier tables. This document describes what differs and how the code in this folder works.

## Pipeline order

The processing pipeline is nine scripts in `src/national_stats/pipeline/`, run from the repository root in this order. Steps 0 and 8 run once; steps 1–7 run once per country.

| Step | Script | Runs | What it does |
|---|---|---|---|
| 0 | `chunker.py` | once | Lists every country (218 geoBoundaries ADM0 features), one per chunk, largest first, and records the WDPA release and boundaries asset |
| 1 | `clean_country.py --country ISO3` | per country | Cleans the boundary, and saves the country's PAs and parent country |
| 2 | `get_treatment_cells.py --country ISO3` | per country | Samples and tags the treatment cells |
| 3 | `get_control_cells.py --country ISO3` | per country | Samples control cells in the country and across the border |
| 4 | `extract_cell_covariates.py --country ISO3` | per country | Reads the cells' covariates |
| 5 | `MDM_match_cells.py --country ISO3` | per country | Matches treatment and control cells |
| 6 | `relative_effectiveness.py --country ISO3` | per country | Scores the matched pairs |
| 7 | `absolute_effectiveness.py --country ISO3` | per country | Scores all the protected land, and saves the tag sums |
| 8 | `unchunker.py` | once | Checks every country's outputs and merges them (`--allow-partial` while the run is in progress) |

Setting up the jobs:
- **One country per task.** Chunk n is the n-th row of `gs://tpara/national_run/chunks/country_chunks.parquet` (its `country` column), and `chunker.load_chunk_country(n)` returns its ISO3. The step scripts take only `--country`, so the job setup maps each task to its country, as `CHUNK_IDS` does for the site run.
- **One step at a time per country.** Steps 1–7 run in order, each after the step before has finished for that country. Step 7 needs only step 1, but all steps of a country share its drop record (`dropped_country_ISO3.csv`), so no two steps may run for the same country at once. Running the steps as jobs one after another, as in the site run, does both.
- **Exit codes.** A step exits 0 when it finishes, when it skips a country dropped at an earlier step, and when it drops a country by one of its rules. It exits non-zero when the country fails with an error, after recording the failure, so rerunning the task retries it.
- **Parallelism.** Keep it low to start, about 3–5 tasks at a time: each country already keeps 20–30 Earth Engine requests in flight.
- **Run time is very uneven.** A microstate takes seconds and Costa Rica a few minutes, but Brazil took about 100 minutes, and Germany's treatment sampling alone 33 minutes. Russia, Canada, the USA, China and Australia are untested. The task timeout has to allow for the longest country; chunks are ordered largest first, so the longest start first.
- **Earth Engine** is initialized as in the site run (`init_ee`, project `tpara-512319`). Step 5 doesn't use it.
- **Outputs** all go under `gs://tpara/national_run/` (see *Outputs*).
- **After a new WDPA release,** re-export the one-time assets before the run (see *One-time assets*).

`notebooks/national_stats.ipynb` runs steps 1–7 for one country with the same functions, plus maps and checks, without saving anything. It is the way to test a country before or after a pipeline run.

## Outputs

Every path is a `NATIONAL_*` constant in `src/utils/variables.py`. Folders and file names follow the site run's, with the country's ISO3 in place of the site group; where the site run has a folder per group, a country's files sit in the step's folder. There is one file per country, even for single-row results, because tasks run in parallel and GCS can't append; the unchunker merges them.

| Folder | Files (for CRI) | Written by |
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
| `global_results/` | `country_geoms.parquet`, `pa_tables.parquet`, `treatment_counts.csv`, `diagnostics.csv`, `report_card.csv`, `relative_results.csv`, `absolute_results.csv`, `tag_sums.parquet`, `dropped_countries.csv`, `summary.json` | `unchunker.py` |
| `global_results/` | `national_results.csv`, `country_group_results.csv` | `cleaned_results.py` |
| `global_results/` | `world_results.csv`, `national_tier_shares.csv`, `world_balance.csv`, `group_results.csv` | `aggregate_results.py` |

Cell IDs restart from 0 in each country, as in each site of the site run. Pooling cell-level files across countries needs the country, which only the file name gives; and the `country` column of cells and covariates is the cell's LSIB country, used in matching, not the country analyzed.

## Dropped and absolute-only countries

```
clean_country ─┬─ treatment → controls → covariates → matching → relative
               └─ absolute (+ tag sums)
```

Every cleaned country gets absolute results. A country that fails a relative step becomes absolute-only rather than dropped, unlike the site run, where a site dropped at any step gets no results.

- **Drop records.** `pipeline/dropped_countries.py` keeps the site run's table (country, step, reason), one file per country, and each step's dependencies (`DEPENDS_ON`). A step skips a country dropped at any step it depends on, so absolute effectiveness skips only countries dropped at cleaning. Recording a step clears the records of the steps that depend on it.
- **Stale outputs.** A step that drops a country deletes its own outputs from an earlier run, so later steps can't read them. The treatment counts, match diagnostics and report card are kept, as the record of why.
- **Why a country leaves a track:**
  - cleaning: no PAs (Terrestrial or Coastal), so no results;
  - relative track: fewer interior, control, kept or matched cells than the site run's minimums (`relative_drop_reason`), or no land cover images over the country (`land_cover_drop_reason`), so absolute-only;
  - absolute effectiveness: no protected land with land cover (`NoLandCoverError`), so no results;
  - errors such as timeouts, recorded as "failed: …".

The unchunker checks, for every country, that:
- it was cleaned or dropped at cleaning;
- each file its steps should have written exists, unless a drop explains it; a missing file means a step hasn't run or was interrupted, e.g. a task killed before it could record a failure;
- each file is newer than the files it was built from;
- it was cleaned from the chunk table's WDPA release and boundaries asset, and its tables hold only its own rows.

Nothing is merged if a check fails. A table is merged only if no drop blocks it, so outputs left from an earlier run are never merged. Failed steps count as recorded drops, as in the site run, and `summary.json` lists them for rerunning.

## Post-processing

Run after the unchunker; both read `global_results/` and write there.

- **`pipeline/cleaned_results.py`** gives each country with absolute results one row in `national_results.csv`: its absolute scores and sums, and for a country with relative results its CIs, match diagnostics and every gate check (`country_summary`), its tier (`aggregate.country_result`), and why its tier has no relative level (`abs_only_reason`). `country_group_results.csv` has one row per country × IUCN category and biome (`group_summaries`); an absolute-only country's groups get land-only rows, so they count against coverage. It reads each country's match tables and scored pairs from `matches/`.
- **`pipeline/aggregate_results.py`** combines the national rows into the world result, the share of protected land in each national tier, the balance diagnostics, and the IUCN-category and biome results (see *Aggregation*).
- **The gate is a parameter of both** (`--without representative` leaves out the representativeness check), so the representativeness decision doesn't mean redoing the CIs. `aggregate_results.py` applies its own, which can differ from `cleaned_results.py`'s.
- Loss and avoided loss are saved as shares over the window, the units `aggregate.py` works in.

## What a national result means

- **The estimand is the average effect of protection per km² of protected land** in the country, over 2018–2022, for land protected by 2017.
- **It is area-weighted, so large PAs dominate.** It answers "how is this country's protected land doing?", not "how does the typical PA do?"
- **Relative results describe the matched part of the protected land.** The representativeness check (matched vs all sampled PA cells) makes sure that part looks like the whole, as at site level.

## Protected land

Built in `country_cells.py`:

- **Countries** are geoBoundaries ADM0 features (`shapeGroup`, ISO3), so a territory is its own country only where geoBoundaries separates it: Greenland is separate from Denmark, but Puerto Rico has no ADM0 feature of its own.
- **PAs** are every PA (not OECMs) that intersects the country boundary, of any size: Terrestrial or Coastal; Inscribed, Adopted, Designated or Established; not a UNESCO-MAB Biosphere Reserve; and designated 1–2017, or undated (STATUS_YR 0) or dated 2018 or later on land already protected in December 2017 (below).
- **PAs are painted onto one 0/1 layer**, so overlapping and adjacent PAs merge and none is double-counted. PAs are not clipped; the country is the region of every Earth Engine step, so only the parts of cross-border PAs inside the country are used.
- **Undated and re-dated PAs are dated with the December 2017 WDPA.** Year-0 PAs and PAs now dated 2018 or later count only where their land was already protected in `WCMC/WDPA/201712/polygons`, with the same filters (MARINE 0 or 1 for Terrestrial or Coastal). Current WDPA decides what is protected; the snapshot only dates it.
  - Protected land is: dated PAs, or (year-0 or later PAs and snapshot PAs).
  - This adds 0.71M km² of year-0 land and 0.57M km² of later-dated land to the 16.7M km² dated 1–2017, +7.7% (`status_yr_zero.ipynb`). It restores most of the protected land of Indonesia, Nigeria, Côte d'Ivoire, Tanzania and Senegal, and leaves out Emerald Network sites and PAs new since 2017.
  - IDs don't carry over between WDPA versions, so the snapshot is used spatially, not matched by ID.
  - The snapshot isn't in the Earth Engine Data Catalog. It is one of the dated WDPA versions in `projects/earthengine-public/assets/WCMC/WDPA`, which `ee.data.listAssets` lists. Its contents match December 2017: no PA is dated after 2017, and its feature count lies between the July 2017 and January 2018 versions.
- **Start year is 2018 for every country.** Land first protected in 2018 or later is left out, since it would need a shorter window of its own.
- **Parent country** is the most common PRNT_ISO3 of the country's own PAs, so territory results can also be combined by sovereign country.

## Cells and matching

- **Treatment cells** are a random sample of 1 km land cells fully inside the protected land (checked at 50 m) whose centers are in the country, counted and sampled in 100 km pieces (see *Treatment sample size*).
- **Tags on treatment cells**, from the PAs covering each cell, for breaking results down by group. Matching ignores them.
  - IUCN category: the strictest where PAs overlap (Ia > Ib > II > III > IV > V > VI > not reported/assigned/applicable).
  - Designation year: the earliest of the dated PAs; blank on land dated only by the 2017 snapshot.
  - PA size (`largest_part_km2`): the land of the largest PA polygon part covering the cell, so a small PA inside a larger one takes the larger size. Size is by polygon part, not by SITE_ID or feature, because a site's or feature's parcels are often disconnected: Sweden's "Strictly protected" feature has 53,658 km² of land in parcels spread across the country. A part's land is its area times its feature's land share ((GIS_AREA − GIS_M_AREA) / GIS_AREA), from the `pa_part_sizes` table asset.
- **Control cells** come from anywhere in the country (no site-level buffer zones), read from the control mask (see *Control mask*). They are sampled on the 3 km grid, or on the 1 km grid where the 3 km grid can't supply the controls requested; small countries need the finer grid (all of Costa Rica's land gives only about 5,700 points on the 3 km grid, against 8,000 requested). Denser controls don't overstate precision: the SE sums control cells within 10 km blocks, as with treatment cells, so clustered matched controls widen the CI.
- **Cross-border fallback.** A second control sample comes from land in neighbouring countries within 200 km of the border, as at site level, added to the in-country sample. Matching uses it only for treatment cells with no in-caliper control of the same biome in their own country, through the ecoregion and biome pools, which ignore country. A country with cross-border pairs reports their share (`cross_border_share`), and the report card flags a share over 10%. Countries with no land neighbours within 200 km, such as many islands, get no fallback.
- **Covariates and matching** are the site-level covariates and Mahalanobis matching. Exact strata are country × ecoregion, with the same fallbacks (country × biome, ecoregion, biome), which keeps controls local within large countries.
- Every cell is on the covariate stack's 1 km EASE-Grid 2.0 grid, as is the control mask.

## Treatment sample size

Each country's sample is proportional to its protected land, with a floor:

n_c = min(all of the country's interior cells, max(m, f × A_c))

where A_c is the country's protected land (km², counted as land cells whose centers are protected), m = 800 matched cells, and f = one cell per 500 km².

- **Why not Yamane's formula** (used for site-level TPARA): it gives about 290 cells at 1,000 km² of protected land, 370 at 5,000 km², and never more than 400, so every country gets about the same sample. Its e is a ±5% margin on a 50/50 proportion, unrelated to the scores' variance or δ.
- **Allocation affects precision, not fairness.** The aggregation's area weights give each matched cell weight A_c/n_c, so every km² of protected land counts equally in the world score, whatever the allocation. Minimizing the world variance for a fixed total, with a floor for every country, gives exactly n_c = max(m, λ A_c) if spread within countries is similar. With equal allocation instead, the world variance is dominated by the few countries that hold most protected land.
- **m = 800** (`treatment_sample_size.ipynb`, from site-level results): at that size, relative condition is decisive (Better or No better) for 96% of large sites whatever the estimate, and relative loss for about 85%.
- **f = one cell per 500 km²:** seven countries go above the floor (Brazil with about 5,000 cells, Russia, Australia, the USA, Canada, India and Venezuela), holding 51% of the world's protected land. That makes 143,000 treatment cells in all, 10% more than the floor alone, and a world effective sample size of 51,000, against 7,500 for Yamane.
- **The floor and rate are in matched cells.** Twice the target is drawn, in random order, so any first n cells are a random sample. Matching uses the first n_c; if fewer than n_c match, it matches once more with the first n_c ÷ (first match coverage) cells, up to all those drawn (`match_country_cells`).
- **Controls:** 10 per target treatment cell in the country, at least 4,000, with no cap. Cross-border controls keep the site run's 4,000–10,000 range, since they're only a fallback.
- **Sampling fraction:** the CIs' finite population correction uses each country's treatment cells used ÷ interior cells, saved in the treatment counts. (The site-level run didn't save the population of interior cells.)

## Control mask

**Rules:**
- No control cell may contain any protected land, from every PA and OECM in all realms except UNESCO-MAB Biosphere Reserve PAs.
- Control cells must be at least 10 km from large PAs: PA and OECM polygon parts with at least 100 km² of land (sized as for the tags). They can be any distance from smaller PAs.

**Why these rules:** a strict 10 km rule around every PA, however small, left almost no control land where PAs are small and dense: 0.0% of land in GBR, BEL, DNK, CZE and CHE, 0.1% in DEU and FIN, 0.2% in SWE and AUT. Features of at least 100 km² hold 94% of the world's PA and OECM land, so most protected land keeps its buffer, and 100 km² leaves 11–24% of land eligible as control in the European countries measured, Costa Rica and Japan (`control_mask_threshold.ipynb`). Sizing by part rather than feature raises Sweden's eligible land from 0.4% to 24.7%.

**Build:** painting PAs in every request is too slow where they are dense, so the mask is precomputed (see *One-time assets*). `country_cells.control_land_image` reads it through `load_control_mask`, and adds that the cell is mostly land and has every covariate.

## Scores, uncertainty and tiers

- **Absolute condition and loss** are computed over every protected pixel in the country, in 100 km pieces (`country_absolute.analyze_country`). The absolute row also saves its area and intactness sums, so countries and groups can be pooled.
- **Land cover gaps.** GLC-FCS30D has no data over some islands that the Hansen land mask counts as land. Absolute results and tag sums count only land with land cover in the start and end years; the rest is saved as `no_land_cover_km2`. A country with no protected land under land cover gets no results, and one with no land cover images at all can't be scored for relative results either.
- **Relative condition and loss** come from the matched pairs, regression adjusted. Relative loss is weighted by pair habitat weight. A covariate gets no regression slope if its SD among the matched controls is under 1% of its SD among all matched cells (`REG_ADJ_MIN_SD_RATIO`), shared with the site-level run.
- **Avoided habitat loss** in km² is the mean pair loss difference with 1/k match weights only, times the country's protected land area, over the window. Relative loss isn't an area quantity, because pairs are weighted by habitat.
- **CIs** come from `data_analysis/relative_uncertainty.py`: 10 km blocks, the finite population correction, and a 90% t-CI with Satterthwaite df.
- **Match gate:** every covariate SMD ≤ 0.2; at least 15 matched treatment cells; representative matches (matched vs all treatment cells SMD ≤ 0.2); adjusted scores within −1 to 1. A country that fails gets absolute results only in its tier.
- **Thresholds and δ:** condition is Good at ≥ 0.9; loss is Good at ≤ 0.1% of land lost per year; condition δ is 0.1; loss δ is 0.1% per year × mean pair weight; relative loss is N/A below 5 effective loss pairs.
- **Tiers** come from `data_analysis/tiers.site_tiers` with `cleaned_results.RULES`.

## Aggregation

`aggregate.py`, run by `pipeline/aggregate_results.py`.

**Combine the scores, then apply the tier rules; never combine tiers.** The world's protected land is treated as one site: its four scores combine the national scores, and the same thresholds, δ and tables give it a tier. IUCN categories and biomes work the same way.

| Score | Combined as |
| --- | --- |
| Absolute condition and loss | Pooled from the national area and intactness sums, as if all protected land were one site |
| Relative condition | Mean of national scores weighted by protected land area, over countries with relative results |
| Relative loss | Mean of national scores weighted by protected land area × mean pair weight, so it stays habitat-weighted; δ uses the combined mean pair weight |
| Avoided loss (km²) | Summed over countries |

- **Uncertainty:** countries are independent samples, so SE = √(Σ w² SE²) with weights summing to 1, and df comes from Welch–Satterthwaite. Better, No better and Uncertain follow from the 90% t-CI, as at site level.
- **Coverage:** absolute scores cover every country, relative scores only countries with relative results. Results report that share of protected land; missing countries aren't imputed.
- **Groups.** A group's relative scores within a country come from its own treatment cells and their pairs, with the gate applied within the group, and combine across countries weighted by the group's protected land in each country from the tag sums. A group with land but no treatment cells counts against coverage. A group's absolute scores pool the tag sums of its codes over countries.
  - Weighting by the group's share of treatment cells was rejected: treatment cells are interior cells, so they favour large PAs, and a cell takes the strictest category anywhere in it. Each country × group row still saves both shares; their ratio shows how well the cells cover the group.
  - **Tag sums:** each protected pixel's IUCN category, biome, designation year and size bin are packed into one tag code (`country_absolute.tag_code_image`), and the absolute step saves the area and intactness sums of each code. Size is binned a tenth of a power of ten wide, and year by year, so class boundaries can be set after the run; size class boundaries fall on bin edges, such as 1, 10, 100 and 1,000 km².
  - **No biome:** protected land outside every RESOLVE ecoregion is its own biome group. It gets absolute results only, because cells outside every ecoregion are dropped when covariates are extracted.
- **Balance.** Combining whole countries needs no new balance check: country is an exact matching stratum for every pair except the flagged cross-border ones, and the world SD is at least the average country SD, so if every included country has |SMD| ≤ 0.2, so does the world. Two diagnostics are reported instead of gating:
  - the area-weighted signed SMD of each covariate across included countries, since averaging shrinks the CI but not bias;
  - covered vs uncovered protected land: absolute condition, absolute loss and treatment-cell covariates of the countries with and without relative results.

  Groups that split a country's pairs (IUCN categories, biomes) are re-checked within each country × group, with the full site diagnostics and gate, since matching balances the country's pairs as a whole. The regression adjustment keeps the country's slopes.
- **Spread across national tiers:** the share of the world's protected land in each national tier.

**Reporting rules:**
- Don't average tier numbers; tiers are ordered categories.
- Don't lead with country counts: a count weights Monaco the same as Russia.
- The world tier can differ from the most common national tier, since thresholding after combining isn't combining after thresholding. Two countries with equal protected land and condition 0.95 and 0.86 give a world condition of 0.905, which is Good, while the countries split one Good and one Poor.
- A few countries dominate any area-weighted world figure (e.g. RUS, BRA, CAN, AUS, USA), so show the country breakdown next to it.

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

## Findings from development

- **Control supply** (`control_land_by_country.ipynb`): the 3 km grid is enough in 90 countries, which hold 94% of the world's protected land; 53 countries (5%) need the 1 km grid; and 49 (0.8%), mostly small islands and microstates, fall short even on the 1 km grid. Among larger ones, the share of the 8,000 controls requested they can supply is BEL 69%, CHE 59%, BTN 47%, HRV 36%, SVK 34%, SVN 6% and DNK 0.1%.
- **The 1 km grid fallback is worth keeping.** CRI rerun with controls from the 3 km grid only: match coverage fell from 82% to 76%, cross-border pairs rose from 18% to 23%, the representativeness SMD rose from 0.41 to 0.51, and the relative loss CI was 2.2 times as wide.
- **Matching at national size** (BRA, target 5,073): the first pass matched 5,028 (99.1%); the top-up with the first 5,119 cells matched 5,074. Every covariate SMD was ≤ 0.105, the representativeness SMD 0.017, and 1.6% of pairs cross-border.
- **Run time:** counting interior cells over a whole large country times out, so cells are counted and sampled in 100 km pieces (93 s for IDN, 230 s for BRA, but 33 minutes for DEU, where dense overlapping PAs are painted at 50 m). Absolute effectiveness takes two requests per piece; Indonesia's took 10–13 minutes at 30 requests at a time, with many "too many concurrent aggregations" retries. A piece that times out is split into quarters, down to 25 km (`map_pieces`).
- **Regression adjustment** (CRI, DNK, DEU, BRA): no covariate comes near the slope rule's threshold (lowest SD ratio 0.79), so the rule changes nothing there; the adjustment lowers relative condition by 0.7–2.2 SE and moves relative loss by under 0.5 SE.
- **Pipeline tests:** CRI through the pipeline matches the notebook exactly, through the tiers. Edge cases behaved as designed: SYC (absolute-only for no controls, then no land cover), WSM and LIE (no interior cells), AND (controls only across the border, none matching its high-elevation cells), FJI (crosses the antimeridian; no land cover images), BTN (in-country controls short, 39% cross-border pairs), KIR and disputed area `111` (no PAs).
- **Representativeness:** CRI (SMD 0.406) and DNK (0.474) fail it and would be absolute-only; BRA passes (0.017).

## Known data gaps

- **Protected land missing from current WDPA.** Results cover only the PAs WDPA has, without flags. Current WDPA has 109,000 km² of protected land in China, 1.2% of its land, while the December 2017 WDPA had another 1.14M km² that no current PA covers; Russia (0.54M km²) and Morocco (0.11M km², 13 times its current protected land) have the same kind of gap (`status_yr_zero.ipynb`).
- **GLC land cover.** A 1 km screen of every country but Canada, France, India, Russia and the USA found protected land without land cover in Vanuatu (449 km²), Fiji (447), the Solomon Islands (185), Seychelles (136) and Palau (36), all of their protected land, and in Papua New Guinea (191 km², 1.1%).
- **Hansen land mask.** It has no data over Seychelles' main islands or Samoa, Tonga, Tuvalu, Nauru and the Marshall Islands, so their land is left out, as in the site run.
- **Duplicate WDPA features.** The Earth Engine WDPA holds Danish and Swedish features 2–6 times with the same SITE_ID. Painting is unaffected, but sums of GIS_AREA over features are inflated there.

## Not in this version

- **Starting habitat as a matching covariate, or a change-based condition score.** At site level, relative condition mostly reflects the starting-habitat gap between PA cells and their controls, and national results will too; this is deferred to keep consistent with the site-level run.
- **Land first protected in 2018 or later**, which would need start-year pseudo-sites.
- **OECMs as protected land.** OECMs are used only in the control mask.
- **Size class from contiguous protected land** (adjacent PAs merged), too expensive to compute.

## Decided in post-processing

The run saves what these need:
1. **PA size class and designation year boundaries.** Cells save the land of their largest polygon part and their designation year, and the tag sums save both in fine bins.
2. **The representativeness gate,** a parameter of `cleaned_results.py` and `aggregate_results.py`.
3. **Regions and combining territories with their parent country,** from the national rows and `parent_iso3`.

## Open items

1. **Countries that cross the antimeridian:** FJI and KIR ran cleanly; RUS, the USA and NZL are untested.
2. **Large and dense countries** (RUS, CAN, USA, CHN, AUS, DEU, GBR, GRL): run time against the task timeout.
3. **Earth Engine concurrency:** whether about 20 requests at a time is faster than 30.
