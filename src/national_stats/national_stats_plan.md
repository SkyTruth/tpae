# National statistics plan

Site-level results describe individual PAs but can't be aggregated into headline statistics. Evaluated sites aren't a representative sample of PAs, overlapping PA area is double-counted, and each site has its own local control region. The national run answers the aggregate questions instead: how effective is a country's protected land, and are the world's PAs effective?

Each country's protected land is analyzed as one site and compared with unprotected land in the same country, or in neighbouring countries as a fallback. National results then combine into world, regional and IUCN-category results.

**The national run methodology stays consistent with the site-level run** (`src/data_analysis/data_analysis_plan.md`). It uses the same covariates, matching, scores, uncertainty method, match gate, thresholds, δ and tier tables. This plan describes only what differs.

## Overview

1. **Control mask.** Loosen the rule so control cells may lie within 10 km of small PAs, and read control land from a precomputed global mask instead of painting PAs in every request.
2. **Per-country analysis.** Dissolve each country's protected land into one site and tag each treatment cell with its PA's attributes. Then sample treatment and control cells, match them, and compute absolute and relative scores, CIs and a tier, all as for a site.
3. **Aggregation.** Combine the national scores into world, regional, biome, and IUCN-category scores, then apply the same tier rules. Report how protected land is spread across national tiers alongside.

## What a national result means

- **The estimand is the average effect of protection per km² of protected land** in the country, over 2018–2022, for land protected by 2017.
- **It is area-weighted, so large PAs dominate.** It answers "how is this country's protected land doing?", not "how does the typical PA do?"
- **Relative results describe the matched part of the protected land.** The representativeness check (matched vs all sampled PA cells) makes sure that part looks like the whole, as at site level.

## Protected land

As built in `country_cells.py` and `notebooks/national_stats.ipynb`:

- **Countries** are geoBoundaries ADM0 features (`shapeGroup`, ISO3), meaning territory ISO3, not PRNT_ISO3.
- **PAs** are every PA (not OECMs) that intersects the country boundary:
  - of any size;
  - Terrestrial or Coastal;
  - Inscribed, Adopted, Designated or Established;
  - not a UNESCO-MAB Biosphere Reserve;
  - designated 1–2017, or undated (STATUS_YR 0) or dated 2018 or later on land already protected in December 2017 (below).
- **PAs are painted onto one 0/1 layer**, so overlapping and adjacent PAs merge and none is double-counted. PAs are not clipped; the country is the region of every Earth Engine step, so only the parts of cross-border PAs inside the country are used.
- **Undated and re-dated PAs are dated with the December 2017 WDPA.** Year-0 PAs and PAs now dated 2018 or later count only where their land was already protected in `WCMC/WDPA/201712/polygons`, with the same filters (MARINE 0 or 1 for Terrestrial or Coastal). Current WDPA still decides what is protected; the snapshot only dates it.
  - Protected land is painted as: dated PAs, or (year-0 or later PAs and snapshot PAs).
  - This adds 0.71M km² of year-0 land and 0.57M km² of later-dated land to the 16.7M km² dated 1–2017, +7.7% (`status_yr_zero.ipynb`). It restores most of the protected land of Indonesia, Nigeria, Côte d'Ivoire, Tanzania and Senegal, and leaves out Emerald Network sites and PAs new since 2017.
  - IDs don't carry over between WDPA versions, so the snapshot is used spatially, not matched by ID.
  - The snapshot isn't in the Earth Engine Data Catalog. It is one of the dated WDPA versions in `projects/earthengine-public/assets/WCMC/WDPA`, which `ee.data.listAssets` lists. Its contents match December 2017: no PA is dated after 2017, and its feature count lies between the July 2017 and January 2018 versions.
- **Some countries' protected land is mostly missing from current WDPA**, and their results cover only the PAs it has; they are neither flagged nor left out. Current WDPA has 109,000 km² of protected land in China, 1.2% of its land, and the December 2017 WDPA had another 1.14M km² that no current PA covers. Russia (0.54M km²) and Morocco (0.11M km², 13 times its current protected land) have the same kind of gap (`status_yr_zero.ipynb`).
- **Start year is 2018 for every country.** Land first protected in 2018 or later is left out, since it would need a shorter window of its own. An earlier idea was a separate pseudo-site for each start year (up to 4 per country); it is not in this version.

## Cells and matching

- **Treatment cells:** a random sample of 1 km land cells fully inside the protected land (checked at 50 m) whose centers are in the country. The sample is proportional to the country's protected land, with a floor (see *Treatment sample size*).
- **PA attributes on treatment cells.** Before dissolving, tag each treatment cell with:
  - IUCN category: where PAs overlap, the strictest (Ia > Ib > II > III > IV > V > VI > not reported/assigned/applicable);
  - Designation year: where PAs overlap, the earliest; "before 2018, unknown" on land dated only by the 2017 snapshot;
  - PA size: from the land of the largest intersecting PA polygon part, among the PAs listed under *Protected land*, so a small PA inside a larger one takes the larger size.
    - Size is by polygon part, not summed by SITE_ID or by feature, because a site's parcels, and a feature's, are often disconnected. Sweden's "Strictly protected" feature has 53,658 km² of land in parcels spread across the country. The control mask's soft rule sizes the same way.
    - A part's land is its area times its feature's land share (GIS_AREA − GIS_M_AREA over GIS_AREA).
    - The parts are saved once per WDPA release as a table asset (`pa_part_sizes`, from `country_cells.export_pa_parts`). Each cell takes the most land of a part over its 50 m pixels (`reduceToImage` with a max reducer).
    - Cells record the land in km² (`largest_part_km2`). Size classes are set in post-processing;
  - Parent country (PRNT_ISO3) of the country's own PAs, so territory results can also be combined by sovereign country (e.g. Greenland with Denmark).

  Matching ignores the tags. They are used only to break results down by group during post-processing data analysis (see *Aggregation*).
- **Control cells:** land anywhere in the country (no site-level buffer zones), read from the control mask (below).
  - They are sampled on the 3 km grid, or on the 1 km grid where the 3 km grid can't supply the controls requested (`calc_n_control_samples`).
  - Small countries need the finer grid. On the 3 km grid, all of Costa Rica's land gives only about 5,700 points, against 8,000 requested at the floor.
  - Denser controls don't overstate precision, because the SE accounts for spatial autocorrelation by summing control cells within 10 km blocks, as with treatment cells. Clustered matched controls widen the CI instead. In other words, results on the 1km grid are less certain but still transparently reported.
- **Cross-border fallback.** A cross-border result with a warning flag is better than no result at all.
  - A second control sample is drawn from land in neighbouring countries within 200 km of the border, as at site level. It is added to the in-country sample, so in-country control density doesn't drop.
  - The matching waterfall uses it only for treatment cells with no in-caliper control of the same biome in their own country, through the ecoregion and biome pools, which ignore country.
  - A country with any cross-border pairs gets a warning flag and reports its cross-border share (`calc_cross_border_share`).
  - Countries with no land neighbours within 200 km, such as many islands, get no fallback.
- **Covariates and matching:** the site-level covariates and Mahalanobis matching. Exact strata are country × ecoregion, with the same fallbacks (country × biome, ecoregion, biome), which keeps controls local within large countries.

## Treatment sample size

**Each country's sample is proportional to its protected land, with a floor:**

n_c = min(all of the country's cells, max(m, f × A_c))

where A_c is the country's protected land (km²), f is one global sampling rate (cells per km²), and m is the minimum sample per country.

**Why not Yamane's formula (which is used for site-level TPARA):**
- Yamane's formula (e = 0.05, floor 200) gives about 290 cells at 1,000 km² of protected land, 370 at 5,000 km², and never more than 400, so every country gets about the same sample.
- Its e is a ±5% margin on a 50/50 proportion, unrelated to the scores' variance or δ.

**Allocation affects precision, not fairness:**
- The aggregation's area weights give each matched cell weight A_c/n_c, so every km² of protected land counts equally in the world score, whatever the allocation. The area-weighted mean of national scores equals the mean of all matched pairs pooled with these weights. For relative loss, this needs the mean pair weight in the combination weight (see *Aggregation*).
- With equal allocation, the world variance Σ W_c² σ² / n_c (W_c is the country's share of the world's protected land) is dominated by the few countries that hold most protected land. About 400 cells per country then act like about 400 / Σ W_c² cells, probably several thousand of the ~80,000 sampled.
- Minimizing the world variance for a fixed total, with a floor for every country, gives exactly n_c = max(m, λ A_c), if spread within countries is similar. Above the floor every cell stands for the same area, so the world score is close to a simple random sample of the world's protected land.
- Power allocation (n_c ∝ A_c^q) is the textbook alternative, but it doesn't guarantee a national minimum.

**Parameters (decided from `treatment_sample_size.ipynb`, using site-level results):**
- **m = 800 matched cells.**
  - At that size, relative condition is decisive (Better or No better) for 96% of large sites whatever the estimate. Relative loss is decisive for about 85%, given the sites' own estimates.
  - A loss CI narrower than δ would take thousands to hundreds of thousands of cells, so it isn't the target.
  - One usable relative score is enough for a relative level.
- **f = one cell per 500 km² of protected land.**
  - Seven countries go above the floor: Brazil (about 5,000 cells), Russia, Australia, USA, Canada, India and Venezuela. They hold 51% of the world's protected land.
  - That makes 143,000 treatment cells in all, 10% more than the floor alone.
  - The world effective sample size is 51,000, against 7,500 for Yamane.
- **Controls:** countries above the floor draw 10 controls per treatment cell, with no 10,000 cap (`calc_n_control_samples`). That is about 8% more controls in all. Other countries keep 4,000–10,000.

**Groups:** world IUCN and size-class scores get roughly f × (group area) cells, mostly from large countries. Small groups in floor countries may fail the 15-cell minimum, but they hold little protected land. National results by group aren't reported, so there are no per-country group floors.

**Implementation (`country_cells`):**
- **A_c** is counted as land cells whose centers are protected, as in `status_yr_zero.ipynb`, so the totals above hold. The target is capped at the country's interior cells.
- **The floor and the rate are in matched cells.** Twice the target is drawn, in random order, so any first n cells are a random sample. Matching uses the first n_c. If fewer than n_c match, it matches once more with the first n_c ÷ (first match coverage) cells, up to all those drawn (`match_country_cells`).
- **Cells are counted and sampled by 100 km piece,** each piece's share in proportion to its interior cells, so large countries don't time out.
- **Cross-border controls** keep the 4,000–10,000 range, since they're only a fallback. Only in-country controls lose the cap.
- **CIs:** the finite population correction needs each country's sampling fraction (treatment cells used ÷ interior cells). The site-level run neglected to save the total population size of interior cells for calculating sampling fraction, so the national run fixes this.

**Tested at full size on BRA** (target 5,073; first mask export). The site run never matched more than 400 treatment cells per site, so this checked the match solver at national size.
- 975 pieces. Treatment sampling took 230 s, controls 101 s (50,730 in the country and 10,000 across the border, both on the 3 km grid), covariates 15 s, and matching 9 s for both passes.
- Matching the first 5,073 cells drawn (the target) matched 5,028 (99.1%), 45 short. The top-up matched again with the first 5,119 cells (5,073 ÷ 0.991), and 5,074 matched, reaching the target.
- Match coverage was 99%, every covariate SMD ≤ 0.105, matched against all treatment cells SMD 0.017, and 1.6% of pairs cross-border.

## Control mask

**Why it must change:**
- Painting a new control mask from PAs in every request is too slow where PAs are dense.
- Painting on the 3 km grid misses small PAs that contain no pixel center. Thus, some "unprotected" cells actually contain protected land.
- A strict 10 km rule around every PA, no matter how small, leaves almost no control land in much of Europe (where PAs are small and dense). With the current global mask (`control_mask_1km`), the share of land cells far enough from PAs is:
  - 0.0% in GBR, BEL, DNK, CZE and CHE;
  - 0.1% in DEU and FIN;
  - 0.2% in SWE and AUT;
  - 1.5% in ITA;
  - 3.5% in ESP;
  - 5.1% in FRA.

**New control sampling rules:**
- No control cell may contain any protected land. This applies to every PA and OECM in all realms, except UNESCO-MAB Biosphere Reserves.
- Control cells must be at least 10 km from large PAs (PA and OECM polygon parts with at least 100 km² of land). Control cells can be any distance from smaller PAs.
  - A part's land is its area times its feature's land share ((GIS_AREA − GIS_M_AREA) / GIS_AREA).
  - Size is by polygon part, not by feature, because some PAs are multipart features in the form of many small disconnected parcels. (e.g. Sweden's "Strictly protected" feature (SITE_ID 555773377) has 53,658 km² of land in little parcels all over the country).
  - The threshold was chosen in `control_mask_threshold.ipynb`, which sized by feature.
  - Features of at least 100 km² hold 94% of the world's PA and OECM land, so most protected land keeps its buffer. Where PAs are small, much less does: 10% in Belgium, 26% in Switzerland and 42% in Germany.
  - 100 km² leaves 11–24% of land eligible as control in the European countries measured, Costa Rica and Japan. A 10 km² threshold would leave 3–15%.
- **Duplicate features.** The Earth Engine WDPA holds Danish and Swedish features 2–6 times with the same SITE_ID. Painting is unaffected, but sums of GIS_AREA over features are inflated there.

**Build:**
- `src/cells/export_control_mask.py` first saves the large parts as a table asset (`large_pa_parts`). Splitting features into parts on the fly is too slow to paint.
- It then exports two clearances for each 1 km cell of the covariate grid to the asset `control_clearance_1km`: to the nearest protected land, and to the nearest large part. Distances come from a distance transform on a Web Mercator grid. The first export, sized by feature, took 48 EECU-hours.
- `country_cells.control_land_image` reads the asset through `load_control_mask` instead of painting.

## Scores, uncertainty and tiers

- **Absolute condition and loss** are computed over every PA pixel in the country (`country_absolute.py`, in 100 km pieces).
- **Land cover gaps:** GLC-FCS30D has no data over some islands that the Hansen land mask counts as land. Absolute results and tag sums count only land with land cover in the start and end years; the rest is saved as `no_land_cover_km2`, and a country with none gets no results.
  - Before this, Seychelles got scores of 0 and tier 2 from its 135.6 km² of protected land on Aldabra, none of it under land cover. A site in a gap fails instead ("Image with no bands"), but a country's bounds reach some GLC images.
  - A 1 km screen of every country but Canada, France, India, Russia and the USA found protected land without land cover in Vanuatu (449 km²), Fiji (447), the Solomon Islands (185), Seychelles (136) and Palau (36), all of their protected land, and in Papua New Guinea (191 km², 1.1%).
  - The Hansen mask has no data over Seychelles' main islands or Samoa, Tonga, Tuvalu, Nauru and the Marshall Islands, so their land is left out of both runs.
- **Relative condition and loss** come from the matched pairs, with the regression adjustment. Relative loss is weighted by pair habitat weight.
- **CIs** come from `relative_uncertainty.py`: 10 km blocks, finite population correction, 90% t-CI with Satterthwaite df.
- **Match gate:**
  - every covariate SMD ≤ 0.2;
  - at least 15 matched treatment cells;
  - representative matches (SMD ≤ 0.2);
  - adjusted scores within −1 to 1.

  A country that fails gets absolute results only.
- **Thresholds and δ:**
  - Condition is Good at ≥ 0.9.
  - Loss is Good at ≥ 0.999 (≤ 0.1% of land lost per year).
  - Condition δ is 0.1.
  - Loss δ is 0.1% per year × mean pair weight.
  - Relative loss is N/A below 5 effective loss pairs.
- **Tiers** come from `tiers.site_tiers` with `cleaned_results.RULES`.

## Development checks

- **Control land:** its share of land eligible as control under the new mask, and whether the 3 km or 1 km grid can supply the requested controls (`control_land_by_country.ipynb`, every country, mask sized by part).
  - The 3 km grid is enough in 90 countries, which hold 94% of the world's protected land. 53 countries (5%) need the 1 km grid.
  - 49 countries (0.8%) fall short even on the 1 km grid, mostly small islands and microstates. Among larger ones, the share of the 8,000 requested they can supply is BEL 69%, CHE 59%, BTN 47%, HRV 36%, SVK 34%, SVN 6% and DNK 0.1%.
  - Eligible land is 18.0% in GBR, 16.5% in FIN and 24.7% in SWE (0.4% when sized by feature).
- **Control grid:** keep the 1 km fallback. CRI was rerun with the same treatment cells and controls from the 3 km grid only, which supplied 1,200 in-country and 4,153 cross-border controls (7,971 and 7,967 with the fallback, of 8,000 requested each). Against the run with the fallback:
  - match coverage fell from 82% to 76%, so 1,051 treatment cells were needed for about 800 matched (978 with the fallback);
  - cross-border pairs rose from 18% to 23%, and mean control reuse from 2.0 to 2.9;
  - every covariate stayed balanced, but the largest |SMD| rose from 0.181 to 0.200, and the representativeness SMD from 0.41 to 0.51;
  - the relative condition CI was 15% wider and the relative loss CI 2.2 times as wide. Relative loss rose from 0.14 to 0.34 percentage points per year, with fewer controls each carrying more weight.
- **Run time:**
  - Counting interior cells over a whole large country times out (Indonesia, even with dated PAs only). Counted in 100 km pieces, it takes about 1 minute, so treatment cells are counted and sampled by piece (implementation step 5).
  - With pieces, treatment sampling took 93 s for IDN and 230 s for BRA, but 33 minutes for DEU, where dense overlapping PAs are painted at 50 m for the interior check.
  - Absolute effectiveness takes two requests per 100 km piece. Indonesia's 930 requests, 30 at a time, took 10–13 minutes. There were 228 "too many concurrent aggregations" retries across two runs, each waiting 30–120 s. Check whether about 20 requests at a time is faster.
- **Regression adjustment** (CRI, DNK, DEU, BRA): no covariate comes near the fix's threshold. The lowest SD ratio (matched controls over all matched cells) is 0.79 (DNK, ag_suitability), against under 0.003 at the site run's impossible-score sites. So the fix leaves every adjusted difference unchanged and is just a safeguard. The adjustment lowers relative condition by 0.7–2.2 SE in all four countries, and moves relative loss by under 0.5 SE.

## Aggregation

### World, regional and group tiers

**Combine the scores, then apply the tier rules; never combine tiers.** The world's protected land is treated as one site. Its four scores combine the national scores, and the same thresholds, δ, and 2×2 and 3×3 tables turn them into one of the five tiers. Regions (defined once results are in) and IUCN groups work the same way.

| Score | Combined as |
| --- | --- |
| Absolute condition and loss | Pooled from the national area and intactness sums, as if all protected land were one site. The national run must save these sums per country, and per tag code for groups (below). |
| Relative condition | Mean of national scores weighted by protected land area, over countries with relative results |
| Relative loss | Mean of national scores weighted by protected land area × mean pair weight, so it stays habitat-weighted like the national score. δ uses the combined mean pair weight. |

- **Uncertainty:** countries are independent samples, so SE = √(Σ w² SE²) with weights summing to 1, and df comes from Welch–Satterthwaite. Better, No better and Uncertain follow from the 90% t-CI, as at site level.
- **IUCN categories** (and size classes, designation years and biomes) get all four scores and a tier, like the world.
  - **Relative:** within each country, a group's relative scores come from its own treatment cells (tagged as in *Cells and matching*) and their matched pairs, with balance checked within the group (see *Balance at aggregate levels*). The national group scores then combine as above, each weighted by the group's protected land in that country from the tag sums (below), as countries are weighted by theirs. A group with land but no treatment cells counts against coverage.
    - Weighting by the group's share of the treatment cells instead was rejected. Treatment cells are interior cells, so they favour large PAs, and a cell takes the strictest category anywhere in it. In the test countries this weighted DEU's IUCN II at 4,962 km² against 1,790 km² of land, and DNK's Not reported at 744 km² against 3,773 km².
    - Each country × group still saves its share of the country's treatment cells and of its protected land. Their ratio shows how well the cells cover the group, for the representativeness decision in post-processing.
  - **Absolute:** each protected pixel gets the same tags, packed into one tag code with its biome (`country_absolute.tag_code_image`). The national run saves the area and intactness sums of each tag code (`tag_sums`, two more requests per 100 km piece), and a group's absolute scores pool the sums of its codes over countries.
  - **No biome:** protected land outside every RESOLVE ecoregion is its own biome group, "no biome". In the test countries it was 3,100 km², including 737 km² (12%) of DNK's protected land. It gets absolute results only, because cells outside every ecoregion are dropped when covariates are extracted.
  - **Bins:** size is saved in bins a tenth of a power of ten wide, and year by year, so class boundaries can be set after the run without redoing it. Size class boundaries must fall on bin edges, such as 1, 10, 100 and 1,000 km² (2 and 5 km² are within 0.6%).
- **Coverage:** absolute scores cover every country, but relative scores cover only countries with relative results. Report that share of protected land, e.g. "relative results cover 85% of the world's protected land". Don't impute missing countries.

### Balance at aggregate levels

**Combining whole countries needs no new balance check.** This covers the world, and regions made of whole countries.
- Every pair except flagged cross-border fallback pairs is within one country, so country acts as an exact matching stratum for nearly all pairs.
- The world's mean covariate gap is the area-weighted mean of the country gaps. The world SD includes spread between countries as well as within them, so it is at least the average country SD. So if every included country has |SMD| ≤ 0.2, so does the world, as long as the world SMD is weighted the same way as the scores.

**Two diagnostics are reported, not used as gates:**
- **Area-weighted signed SMD of each covariate across countries.** Averaging shrinks the CI but not bias, so a small imbalance in the same direction in most countries can matter against the much narrower world CI. The regression adjustment removes its linear part within each country.
- **Covered vs uncovered protected land.** Countries that fail the gate drop out of relative results, which is the world-level version of the representativeness check. Alongside the coverage share, compare absolute condition, absolute loss and covariates between the two.

**Groups that split a country's pairs are re-checked within each country × group.** These are IUCN categories, size classes, designation years, biomes, and any region that cuts through countries.
- The matching aims for |SMD| ≤ 0.2 over the country's pairs as a whole, so it can offset one group's imbalance against another's. Per-covariate calipers (1 pooled SD) are much looser than 0.2, and groups are more uniform than the whole country, so the same gap gives a larger SMD.
- Every matching stratum, fallbacks included, lies within one biome, so controls always share their PA cell's biome. The other covariates still need the check.
- Run the site diagnostics on the group's pairs, with the group's treatment cells as the pre-match treatment pool and the country's controls as the control pool. Apply the same gate, including representativeness (matched vs all sampled group cells) and at least 15 matched cells.
- A country × group that fails drops out of that group's aggregate and counts against its coverage.
- The regression adjustment still applies pair by pair, with slopes fit on all the country's matched controls.
- If many groups fail during development, apply the balance target to each country × group in the matching. Matching would then use the tags (see *Cells and matching*).

### Spread across national tiers

- **Share of the world's (or a region's) protected land in each national tier.** For example: "40% of protected land is in countries rated Highly or Fully Effective."
- **A world map of national tiers.**

### Avoided habitat loss in km²

- **Relative loss isn't an area quantity,** because pairs are weighted by habitat. Avoided loss in km² is the mean pair loss difference with 1/k match weights only, times the country's protected land area, over the window.
- **The national run must also save that mean and its SE.** Avoided loss then sums across countries.

### Reporting rules

- **Don't average tier numbers.** Tiers are ordered categories.
- **Don't lead with country counts.** A count weights Monaco the same as Russia.
- **The world tier can differ from the most common national tier.** Thresholding after combining is not the same as combining after thresholding. For example, two countries with equal protected land and condition 0.95 and 0.86 give a world condition of 0.905, which is Good, while the countries split one Good and one Poor.
- **A few countries dominate any area-weighted world figure** (e.g. RUS, BRA, CAN, AUS, USA), so show the country breakdown next to it.

## Not in this version

- **Starting habitat as a matching covariate, or a change-based condition score.** At site level, relative condition mostly reflects the starting-habitat gap between PA cells and their controls, and national results will too. This is deferred to a later model version to stay consistent with the site-level run.
- **Land first protected in 2018 or later**, which would need start-year pseudo-sites.
- **OECMs as protected land.** OECMs are used only in the control mask.
- **Size class from contiguous protected area** (adjacent PAs merged). It would capture ecological size better where small PAs adjoin, but it's too expensive to compute.

## Left to post-processing

Processing saves what these need, so they are decided after the run:

1. **PA size class boundaries.** Cells save the land of their largest polygon part, and the tag sums save size in bins a tenth of a power of ten wide.
2. **The representativeness gate for national results.** CRI (SMD 0.406) and DNK (0.474) fail it and would be absolute-only; BRA passes (0.017). Processing saves the diagnostics and relative CIs of every country.

## Production pipeline

Step scripts in `src/national_stats/pipeline/`, modelled on the site run's (`src/sites/`, `cells/`, `covariates/`, `matching/`, the two effectiveness scripts, `unchunker.py` and `cleaned_results.py`). Each script handles one country (`python src/national_stats/pipeline/<step>.py --country CRI`): it loads its inputs, calls the `national_stats` functions, saves its outputs and records drops. `notebooks/national_stats.ipynb` calls the same functions, so it stays the single-country test of the pipeline, without saving anything.

### Chunks and outputs

- **One country per chunk:** chunk n is the n-th geoBoundaries ADM0 country (about 220). The country is the unit of analysis, and run times are very uneven (about 100 minutes for Brazil, a few minutes for a microstate). With one country per task, reruns, failures and logs map one-to-one onto countries.
- **Each step script handles one country** (`--country`), so there are no site groups to loop over and no `--countries` or `--retry-failed` flags. Rerunning a country means rerunning its task, and several countries are tested locally with a shell loop.
- The chunker sorts countries by land area, largest first, so the longest countries start first if tasks start in index order. Each Cloud Run task's index maps to a country on that list.
- Parallelism should stay low, about 3–5 tasks to start: each country already keeps about 20–30 Earth Engine requests in flight.
- **Outputs** go under `gs://tpara/national_run/`, with the site run's folders and file names and the country's ISO3 in place of the site group (e.g. `cells/treatment_cells_CRI.parquet`). Where the site run has a folder per group, the country's files sit in the step's folder. The paths are the `NATIONAL_*_TEMPLATE` constants in `utils/variables.py`.
- **One file per country,** even for single-row results. Tasks run in parallel and GCS can't append, so a shared file would lose rows. The unchunker merges them.

### Scripts

Files written are under `gs://tpara/national_run/`, shown for CRI.

| Script | What it does | Calls | Writes | Status |
|---|---|---|---|---|
| `chunker.py` | Lists the countries by land area and records the WDPA and geoBoundaries versions | site `chunker.py` structure | `chunks/` | to write |
| `clean_country.py` | Loads and cleans the boundary (valid, polygon parts only, longitudes clamped), and gets the PA table and parent country | `load_country`, `national_pas`, `pa_table`, `parent_iso3` | `country_geoms/country_geoms_CRI.parquet` + `.json`, `country_geoms/pa_table_CRI.parquet` | built |
| `get_treatment_cells.py` | Samples by 100 km piece with 2× oversampling, then tags the cells | `sample_treatment_cells`, `tag_treatment_cells` | `cells/treatment_cells_CRI.parquet`, `cells/treatment_counts_CRI.json` (n_protected, n_interior, n_target, n_drawn) | built |
| `get_control_cells.py` | Uncapped in-country controls with the 1 km fallback, and the capped cross-border sample | `sample_control_cells` | `cells/control_cells_CRI.parquet` | built |
| `extract_cell_covariates.py` | Rebuilds the cells with their IDs from the treatment and control files, and reads their covariates | `build_site_cells`, `extract_country_covariates` | `cell_covariates/cell_covariates_CRI.parquet` | built |
| `MDM_match_cells.py` | Matching with top-up, diagnostics, report card and the matched-cells table | `match_country_cells`, `site_diagnostics_row`, `build_report_card`, `matched_cells_table` | `matches/`: match table, treatment table, cells used and matched cells (`*_mdm_CRI.parquet`); `match_diagnostics/diagnostics_CRI.csv`, `report_card_CRI.csv` | built |
| `relative_effectiveness.py` | Scores matched cells in batches of `SCORE_BATCH_SIZE`, then pair differences with the regression adjustment and one row per country | `country_rasters`, `score_matched_cells`, `scored_pairs`, `relative_row` | `matches/scored_pairs_mdm_CRI.parquet`, `relative_results/relative_results_CRI.csv` | built |
| `absolute_effectiveness.py` | The absolute row with its sums, and the tag sums | `analyze_country`, `tag_sums` | `absolute_results/absolute_results_CRI.csv`, `absolute_results/tag_sums_CRI.parquet` | built |
| `dropped_countries.py` | Records the steps that dropped a country, and each step's dependencies (below) | `dropped_sites.failed_reason` | `country_geoms/dropped_country_CRI.csv` | built |
| `unchunker.py` | Checks and merges every country's files (below) | site unchunker helpers (`modified_time`, `stale_files`, `merge`) | `global_results/` | to write |
| `cleaned_results.py` | Per country: CIs with the sampling fraction, gate checks and tier; country × group rows weighted by tag-sum land | `country_summary`, `country_result`, `cell_groups`, `group_land`, `group_summaries` | `national_results.csv`, `country_group_results.csv` | to write |
| `aggregate_results.py` | World and group results, tier shares, covered and uncovered land, weighted SMD | `aggregate.py` | `world_results.csv`, `group_results.csv` | to write |

- Each step can run under `utils/timing.py`.
- `cleaned_results.py` and `aggregate_results.py` take the gate as a parameter, so the representativeness decision (left to post-processing) doesn't mean redoing the CIs.
- Outside `pipeline/`, `analyze_country` splits heavy pieces with `map_pieces`, as `tag_sums` does, and `country_features` gives each step the boundary in Earth Engine without downloading it.

### Two tracks and dropped countries

```
clean_country ─┬─ treatment → controls → covariates → matching → relative
               └─ absolute (+ tag sums)
```

- In the site run, a site dropped at any step gets no results, and the rungs of `dropped_sites.py` are a straight line. Here every cleaned country gets absolute results, and a country that fails a relative step becomes absolute-only, not dropped.
- `pipeline/dropped_countries.py` keeps the site run's table (country, step, reason), one file per country, and states each step's dependencies (`DEPENDS_ON`). A step skips a country dropped at any step it depends on, so absolute skips only countries dropped at cleaning. Recording a step clears the records of the steps that depend on it.
- Steps for one country share its file, so they must not run at the same time. Step jobs run one after another, so they don't.
- A step that drops a country deletes its own outputs from an earlier run, so later steps can't read them. The treatment counts, match diagnostics and report card are kept, as the record of why.
- Reasons a country leaves a track:
  - **cleaning:** no PAs, so no results;
  - **relative track:** the `relative_drop_reason` rules (too few interior, control, kept or matched cells), so absolute-only;
  - **absolute:** no protected land with land cover (`NoLandCoverError`), so no results;
  - **errors** such as timeouts, recorded as "failed: …" with the script exiting non-zero. Rerunning the country's task retries it.

### Unchunking

The national `unchunker.py` keeps the site version's checks, fitted to one country per chunk and the two tracks. For every country it checks that:
- it is cleaned, or dropped at cleaning;
- if cleaned, it has an absolute row and tag sums, or is dropped at absolute;
- if not dropped from the relative track, it has a relative row, diagnostics, a report card and scored pairs;
- no step has neither its outputs nor a drop record, which means the step was interrupted (e.g. a task killed before it could record a failure);
- each file is newer than its inputs;
- every country used the same WDPA and geoBoundaries versions.

Nothing is written if a check fails, and `--allow-partial` merges what exists while the run is in progress. It merges into `gs://tpara/national_run/global_results/`:
- absolute and relative results, diagnostics, report card and treatment counts, one row per country, and the PA tables;
- the tag sums of every country, with a country column;
- every country's dropped steps (`dropped_countries.csv`) and `summary.json`.

Per-country files (cells, covariates, match tables, scored pairs) stay in their folders, and `cleaned_results.py` reads them country by country, as the site version does with `load_site`.

### Differences from the site run

- **Not carried over:**
  - per-site eligibility (`MIN_GIS_AREA`), dissolving and simplifying sites, and packing chunks by size;
  - the per-site treatment grid and Yamane sample size;
  - the 10–200 km control rings, painting PAs and OECMs on the fly, and the in-country control cap;
  - running many sites at once. Here it's one country at a time, with parallel requests by 100 km piece.
- **Added:**
  - protected land dated with the 2017 snapshot;
  - treatment cell tags, the tag-code image and the tag sums;
  - the area and intactness sums in the absolute row, and land cover gaps left out (`no_land_cover_km2`);
  - 2× oversampling with top-up, and the sampling fraction;
  - the precomputed control mask, the 1 km fallback and cross-border controls;
  - splitting pieces that time out (`map_pieces`);
  - the independent absolute track;
  - country × group summaries and aggregation.

## To Do

1. **Countries that cross the antimeridian** (RUS, USA, FJI, KIR, NZL): their bounding boxes span the globe, which affects the pieces and the cross-border control region. The site run had failures there.
2. Write `chunker.py` and `unchunker.py` for the production run over all countries. The core steps (`clean_country.py` through `absolute_effectiveness.py`) are written and save per country the cells with their tags, matched pairs, absolute and relative rows, diagnostics (including the cross-border flag), and area and intactness sums (national and per tag code).
3. Write `cleaned_results.py`, which adds CIs, gate checks and tiers and the `country_summary` rows (country and country × group, including the unweighted mean loss difference for avoided loss), and `aggregate_results.py` for the aggregation.
4. Test on a few countries before running all of them. Use CRI, a country with high PA coverage (e.g. DEU or GBR), and a large country (e.g. BRA). Then on edge cases: RUS, a microstate, GRL (protected areas but no land in the Hansen mask), SYC (absolute-only, then no protected land with land cover) and WSM (no interior cells).
