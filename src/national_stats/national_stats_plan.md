# National statistics plan

Site-level results describe individual PAs but can't be aggregated into headline statistics. Evaluated sites aren't a representative sample of PAs, overlapping PA area is double-counted, and each site has its own local control region. The national run answers the aggregate questions instead: how effective is a country's protected land, and are the world's PAs effective?

Each country's protected land is analyzed as one site and compared with unprotected land in the same country. National results then combine into world, regional and IUCN-category results.

**The national run methodology stays consistent with the site-level run** (`src/data_analysis/data_analysis_plan.md`). It uses the same covariates, matching, scores, uncertainty method, match gate, thresholds, δ and tier tables. This plan describes only what differs.

## Overview

1. **Control mask.** Loosen the rule so control cells may lie within 10 km of small PAs, and read control land from a precomputed global mask instead of painting PAs in every request.
2. **Per-country analysis.** Dissolve each country's protected land into one site and tag each treatment cell with its PA's attributes. Then sample treatment and control cells, match them, and compute absolute and relative scores, CIs and a tier, all as for a site.
3. **Aggregation.** Combine the national scores into world, regional, biome, and IUCN-category scores, then apply the same tier rules. Report how protected land is spread across national tiers alongside.

## What a national result means

- **The estimand is the average effect of protection per km² of protected land** in the country, over 2018–2022, for PAs designated by 2017.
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
  - designated 1–2017.
- **PAs are painted onto one 0/1 layer**, so overlapping and adjacent PAs merge and none is double-counted. PAs are not clipped; the country is the region of every Earth Engine step, so only the parts of cross-border PAs inside the country are used.
- **Start year is 2018 for every country.** PAs designated 2018 or later are left out, since they would need shorter windows of their own. An earlier idea was a separate pseudo-site for each start year (up to 4 per country); it is not in this version.

## Cells and matching

- **Treatment cells:** a random sample of 1 km land cells fully inside the protected land (checked at 50 m) whose centers are in the country. The sample is sized as for a site (`calc_n_treatment`).
- **PA attributes on treatment cells (to add).** Before dissolving, tag each treatment cell with:
  - IUCN category: where PAs overlap, the strictest (Ia > Ib > II > III > IV > V > VI > not reported/assigned/applicable);
  - designation year: where PAs overlap, the earliest;
  - PA size class (see *Open items*).

  Matching ignores the tags. They are used only to break results down by group (see *Aggregation*).
- **Control cells:** land anywhere in the country, on the 3 km grid, with no 200 km limit, read from the control mask (below).
- **Covariates and matching:** the site-level covariates and Mahalanobis matching. Exact strata are country × ecoregion, with the same fallbacks (country × biome, ecoregion, biome), which keeps controls local within large countries.

## Control mask (to do)

**Why it must change:**
- Painting PAs and OECMs in every request is too slow where they are dense.
- Painting on the 3 km grid misses small PAs that contain no pixel center.
- A strict 10 km rule around every PA leaves almost no control land in much of Europe. With the current global mask (`control_mask_1km`), the share of land cells far enough from PAs is:
  - 0.0% in GBR, BEL, DNK, CZE and CHE;
  - 0.1% in DEU and FIN;
  - 0.2% in SWE and AUT;
  - 1.5% in ITA;
  - 3.5% in ESP;
  - 5.1% in FRA.

**New rule:**
- **Hard:** no control cell contains any protected land. This applies to every PA and OECM in all realms, except UNESCO-MAB Biosphere Reserve PAs.
- **Soft:** control cells are at least 10 km from PAs above a size threshold. Smaller PAs only need to be outside the cell.

**Build:**
- Re-run `src/cells/export_control_mask.py` with the size rule. It makes a global 1 km mask on the covariate grid, with distances from a distance transform on a Web Mercator grid.
- Switch `country_cells.control_land_image` to read the asset instead of painting.
- A reader for the old strict mask is stashed on `chunking` ("control mask reader (pending 10 km rule)") and is a starting point.

## Scores, uncertainty and tiers

Everything below is as in `data_analysis_plan.md`:

- **Absolute condition and loss** are computed over every PA pixel in the country (`country_absolute.py`, in 100 km pieces).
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

`tiers.py`, `relative_uncertainty.py` and `cleaned_results.py` are on `data_analysis`, which isn't merged into `main` or this branch yet, so merge it first.

## Development checks

For each country, during development:

- **Control land:** its share of land eligible as control under the new mask.
- **Matching:** match coverage, representativeness and balance.
- **Countries with too little control land, or that fail the gate,** need a fallback. The choice is to pool controls from neighbouring countries, or to report no relative estimate. See *Open items*.
- **Run time:**
  - Large countries may time out at the treatment cell step.
  - Absolute effectiveness takes two requests per 100 km piece.
- **CRI test:** the earlier test (before the MAB exclusion) matched only 43% of treatment cells and found 587 in-country controls. Re-check it with the new mask.

## Aggregation

### World, regional and group tiers

**Combine the scores, then apply the tier rules; never combine tiers.** The world's protected land is treated as one site. Its four scores combine the national scores, and the same thresholds, δ, and 2×2 and 3×3 tables turn them into one of the five tiers. Regions and IUCN groups work the same way.

| Score | Combined as |
| --- | --- |
| Absolute condition and loss | Pooled from the national area and intactness sums, as if all protected land were one site. The national run must save these sums per country. |
| Relative condition | Mean of national scores weighted by protected land area, over countries with relative results |
| Relative loss | Mean of national scores weighted by protected land area × mean pair weight, so it stays habitat-weighted like the national score. δ uses the combined mean pair weight. |

- **Uncertainty:** countries are independent samples, so SE = √(Σ w² SE²) with weights summing to 1, and df comes from Welch–Satterthwaite. Better, No better and Uncertain follow from the 90% t-CI, as at site level.
- **IUCN categories** (and size classes) come from the cell tags. Within each country, a group's relative scores come from its own treatment cells and their matched pairs, with balance checked within the group. The national group scores then combine as above.
- **Coverage:** absolute scores cover every country, but relative scores cover only countries with relative results. Report that share of protected land, e.g. "relative results cover 85% of the world's protected land". Don't impute missing countries.

### Spread across national tiers

- **Share of the world's (or a region's) protected land in each national tier.** For example: "40% of protected land is in countries rated Highly or Fully Effective."
- **A world map of national tiers,** color coded by effectiveness.

### Avoided habitat loss in km²

- **Relative loss isn't an area quantity,** because pairs are weighted by habitat. Avoided loss in km² is the mean pair loss difference with 1/k match weights only, times the country's protected land area, over the window.
- **The national run must also save that mean and its SE.** Avoided loss then sums across countries.

### Reporting rules

- **Don't average tier numbers.** Tiers are ordered categories.
- **Don't lead with country counts.** A count weights Monaco the same as Russia.
- **The world tier can differ from the most common national tier.** Thresholding after combining is not the same as combining after thresholding. For example, two countries with equal protected land and condition 0.95 and 0.86 give a world condition of 0.905, which is Good, while the countries split one Good and one Poor.
- **A few countries dominate any area-weighted world figure** (e.g. RUS, BRA, CAN, AUS, USA), so show the country breakdown next to it.

## Not in this version

- **Starting habitat as a matching covariate, or a change-based condition score.** At site level, relative condition mostly reflects the starting-habitat gap between PA cells and their controls (`data_analysis_plan.md`, open item 3), and national results will too. This is deferred to a later model version to stay consistent with the site-level run.
- **PAs designated 2018 or later**, which would need start-year pseudo-sites.
- **OECMs as protected land.** OECMs are used only in the control mask.

## Open items

1. **The size threshold for the 10 km rule.** To choose it, export distance bands per PA size class and compare each country's eligible control land.
2. **A fallback for countries with too little control land or a failed match gate:** pool neighbours' controls, or report no relative estimate.
3. **PA size classes,** and which PA's size a treatment cell takes where PAs of different sizes overlap.
4. **The region definition** for regional results.
5. **Sample size for groups.** The treatment sample is sized for the whole country, so small IUCN groups may have too few matched cells. They may need oversampling.
6. **PAs with no designation year (STATUS_YR 0)** are left out by the 1–2017 rule. Check how much protected land that drops in each country.
7. **The regression adjustment fix,** shared with the site-level run (`data_analysis_plan.md`, open item 1). Until it's fixed, the impossible-score guard stays.

## Implementation order

1. Merge `data_analysis` into `national_stats`.
2. Choose the size threshold, re-export the control mask, and switch `country_cells` to read it.
3. Tag treatment cells with PA attributes.
4. Write a production run over all countries. It saves per country the cells, matched pairs, absolute and relative rows, diagnostics, area and intactness sums, and the unweighted mean loss difference.
5. Write a script that adds CIs and tiers, like `cleaned_results.py`, and one for the aggregation.
6. Test on a few countries before running all of them. Use CRI, a country with high PA coverage (e.g. DEU or GBR), and a large country (e.g. BRA).
