# Data analysis and reporting plan for site-level run

Plan for analyzing and reporting each site's effectiveness from the site-level global run (`gs://tpara/global_results/`). The goal is to report results simply and honestly to a non-technical audience.

## Overview

1. Classify each of the four scores as Good (1) or Poor (0). These are absolute condition, absolute loss, relative condition and relative loss.
2. Combine condition and loss in a 2×2 table into an absolute level and a relative level, each High (2), Moderate (1) or Low (0).
3. Combine the absolute and relative levels in a 3×3 table into an overall 5-level tier from 4 (Fully Effective) to 0 (Ineffective).
4. Relative results are only used where the comparison with unprotected land is trustworthy. Elsewhere the site's tier comes from its absolute level alone.

All scores are oriented so that higher is better (loss is inverted). Absolute scores range from 0 to 1 and relative scores from −1 to 1.

## Absolute scores

Absolute scores are computed over every pixel of the site, so they have no sampling error.

**Absolute loss is reported per year and inverted, so higher is better:** 1 − the share of site land area lost per year, `1 − loss_pct_site / 100 / (end_year − start_year)`. It ranges from 0 to 1, with 1 meaning no loss. Sites designated after 2018 have 1–3 year windows instead of 4, and the per-year rate puts them on the same footing.

Thresholds reflect what a good PA should reasonably achieve, not percentiles of the results:


| Score         | Good (1) if                              | In plain words                            | Share of sites Good |
| ------------- | ---------------------------------------- | ----------------------------------------- | ------------------- |
| Condition     | ≥ 0.9                                    | At least 90% intact habitat               | 48%                 |
| Loss per year | ≥ 0.999 (≤ 0.1% of site lost per year)   | Loses less than 1% of its area per decade | 69%                 |

**The 0.1% per year loss threshold is fixed.** It also sets δ for relative loss. With it, absolute levels are 41% High, 35% Moderate and 24% Low. The threshold changes tiers modestly: in chunk 0, 6.4% of sites change tier between 0.05% and 0.1% per year, and 8.9% between 0.1% and 0.25% (`tier_sensitivity.ipynb`).




## Relative scores

Relative scores are the regression-adjusted difference between the PA and its matched unprotected controls (`condition_adj`, `loss_adj`). Relative loss is divided by the window length, so it is per year like absolute loss.

Each relative score has a **90% confidence interval (CI)**; see *Uncertainty method* below. The CI sorts each score into one of three results:


| Result    | Rule             | In plain words                                    | Counts as  |
| --------- | ---------------- | ------------------------------------------------- | ---------- |
| Better    | CI lower end > 0 | Made a measurable positive difference             | Good (1)   |
| No better | CI upper end < δ | Ruled out any meaningful benefit (includes worse) | Poor (0)   |
| Uncertain | anything else    | Not enough evidence to tell                       | not usable |


If a CI lies entirely between 0 and δ, it counts as Better: any significant positive effect counts.

**Two one-sided tests, each at 5%.** Each end of the 90% CI is a one-sided test at the 5% level:

- *Better* rejects "the PA is no better than its controls (effect ≤ 0)". This is the usual significance test.
- *No better* rejects "the PA has a meaningful benefit (effect ≥ δ)". This is the logic of equivalence testing (Schuirmann 1987; Lakens 2017): it shows an effect is small, rather than that it isn't zero.
- Neither test passing is *Uncertain*.

A plain "not significant" would lump No better and Uncertain together. The second test separates "no meaningful difference" from "can't tell".

### δ, the smallest benefit worth crediting

**One principle for both scores:** δ equals the tolerance already built into the corresponding absolute threshold. A difference smaller than what we would forgive in a good PA isn't worth crediting.


| Score     | Absolute threshold      | Tolerance a good PA is allowed | δ                                    |
| --------- | ----------------------- | ------------------------------ | ------------------------------------ |
| Condition | ≥ 0.9                   | up to 0.1 below perfect        | **0.1**                              |
| Loss      | ≥ 0.999 (≤ 0.1% of site lost per year) | up to 0.1% per year | **0.1% per year × mean pair weight** |


- **Relative loss δ is scaled by the site's mean pair weight** (`mean_pair_habitat_weight`), so it is measured against the habitat present rather than total area. For example, a site whose compared land is 30% habitat must rule out 0.03% of area per year.
  - Without the scaling, a site whose compared land is mostly non-habitat would rule out a fixed δ almost automatically. Its inconclusive results would read as "No better" instead of "Uncertain".
  - Habitat amount barely affects who gets Good, because with less habitat the estimate and its SE shrink together.
- **There is no threshold on mean pair weight.** A 0.5 threshold was considered and dropped as arbitrary. It would have marked about 14% of well-matched sites N/A, mostly sites with plenty of loss evidence (`loss_pairs.ipynb`). Sites with no habitat have no loss pairs, so they are already N/A.
- **δ never affects who gets Good.** Good uses only the CI's lower end against 0. δ only decides between No better (solid, Poor) and Uncertain.
- **δ is frozen** with this plan, before the full-run tiers are computed, and is not revisited after seeing the full-run map unless an error is found. Its sensitivity is reported instead (chunk 0, `tier_sensitivity.ipynb`):


| Change                          | Sites whose tier or hatching changes |
| ------------------------------- | ------------------------------------ |
| Condition δ 0.05 instead of 0.1 | 3.0%                                 |
| Condition δ 0.2 instead of 0.1  | 1.6%                                 |
| Loss δ halved                   | 0.1%                                 |
| Loss δ doubled                  | 0.4%                                 |


The share of Better results is identical in every case.

## When relative results are used

A site's relative results are used only if all of the following hold. Otherwise, only absolute results are reported.


| Requirement             | Value                                         | Source                                                                                                                                                                                         |
| ----------------------- | --------------------------------------------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| Covariate balance       | Every covariate SMD <= 0.2                    | Feng et al. 2022                                                                                                                                                                               |
| Matched treatment cells | ≥ 15                                          | `ci_coverage.ipynb`: relative condition CIs reach ≥ 88% coverage (within 2 points of 90%) from 15 matched cells. At 15, wrongly "better" happens 3.5% of the time, against 5% for an exact CI. |
| Representative matches  | Every covariate SMD between the matched and all sampled PA cells <= 0.2 | Same threshold as balance. Used instead of a match coverage cutoff; see below.                                                                                                       |
| Possible scores         | Every adjusted relative score within −1 to 1  | Temporary guard until the regression adjustment is fixed and re-run (see *Open items*).                                                                                                        |


All four together: 6,681 sites (52%). Balance and ≥ 15 matched cells alone: 8,432 sites (66%). Source: `score_distributions.ipynb`.

**Representative matches.** Relative results describe only the PA cells that could be matched. Leaving the rest out changes what the result is about, from the whole PA to its matched part (Rosenbaum & Rubin 1985; Stuart 2010). The tier pairs the relative level with absolute scores of the whole site, so the matched cells must look like the whole site. The check uses `matched_vs_all_treat_smd`: the largest covariate |SMD| between the matched and all sampled PA cells.

- **It covers what coverage is a proxy for.** The matched-minus-all difference equals (1 − coverage) × the matched-minus-unmatched difference. Leaving out many cells that resemble the rest passes; leaving out a few very different cells fails.
- **No coverage cutoff separates the two.** Among sites passing balance and ≥ 15 cells, matched cells are unrepresentative at 99% of sites with coverage ≤ 50%, 88% at 50–75%, 55% at 75–90% and 2% at 90–100%.
- **It matters for the results.** Relative condition is larger where the matched cells are less representative: the median |relative condition| is 0.037 with SMD ≤ 0.1, against 0.071 above 0.5.
- **It is stricter than the usual coverage cutoffs.** Of the 8,432 sites passing balance and ≥ 15 cells, it keeps 6,685, against 8,006 for coverage ≥ 50% and 7,324 for coverage ≥ 75%.

Match coverage is still reported per site.

**Impossible-score guard.** Four sites have adjusted scores outside −1 to 1 from a broken regression adjustment: 18491, 374508, 555708881 and 555711679. All four pass balance and ≥ 15 cells. If any of a site's adjusted scores is impossible, none of its relative results are used. The same broken fit produces its in-range scores too: site 555708881 has relative condition 315 and relative loss 0.109, against an unadjusted −0.001.

## Relative loss N/A

Relative loss is **N/A** when the site has fewer than 5 *effective loss pairs*:

- A **loss pair** is a matched pair in which the PA cell or its control lost habitat.
- The **effective count** is (Σw)²/Σw² over the loss pairs, where w is the pair's loss weight (`pair_habitat_weight` × 1/k). It equals the number of loss pairs when their weights are equal, and falls towards 1 when one pair carries most of the weight.

The site's reason is "too little habitat loss to compare". Its relative level comes from relative condition alone (see *Combining scores*).

**Why.** Habitat loss is rare: most cells lose none. A site's relative loss rests on the few pairs where loss happened, however many cells were matched.

- `ci_coverage.ipynb`: relative loss CIs reach ≥ 88% coverage from 5 effective loss pairs (89% at 5–10, with wrongly "better" at 3.8%). They fall to 79% with 1–2 and to 0% with none.
- Among subsamples with the same raw number of loss pairs, coverage still rises with the effective number, so the effective count is the better measure.

**How many.** Among the 6,681 sites passing the match gate (`loss_pairs.ipynb`), 26.5% are N/A: 11.6% with no loss pairs and 14.9% with fewer than 5 effective.

## Combining scores

**2×2 tables.** The same table gives the absolute level (from absolute condition and loss) and the relative level (from relative condition and loss):


|                    | Loss Good    | Loss Poor    |
| ------------------ | ------------ | ------------ |
| **Condition Good** | High (2)     | Moderate (1) |
| **Condition Poor** | Moderate (1) | Low (0)      |


**Relative level when only one relative score is usable.** A relative score is usable if it is Better or No better; it is not usable if it is Uncertain or N/A. When only one score is usable, the relative level comes from it alone: Good → High (2), Poor → Low (0).

**3×3 table.** The overall tier is the sum of the absolute and relative levels:


| Absolute ↓ / Relative → | High (2)            | Moderate (1)          | Low (0)               |
| ----------------------- | ------------------- | --------------------- | --------------------- |
| **High (2)**            | 4 Fully Effective   | 3 Highly Effective    | 2 Lightly Effective   |
| **Moderate (1)**        | 3 Highly Effective  | 2 Lightly Effective   | 1 Minimally Effective |
| **Low (0)**             | 2 Lightly Effective | 1 Minimally Effective | 0 Ineffective         |


If a site is not properly matched or has no usable relative score, its tier comes from the absolute level alone, treating the relative level as Moderate: High → 3, Moderate → 2, Low → 1.

## Mapping and communication

- **Color:** Overall effectiveness tier, 0–4.
- **Solid:** Both absolute and relative results were used to determine effectiveness.
- **Hatched:** Relative results are not used, due to a lack of valid matches, too little data to compare, or an inconclusive result. Overall effectiveness is based on absolute results only.

## Precision

- Precision is not reported for absolute results, since they are direct measurements of every pixel and thus have no sampling error. Error only comes from the input datasets.
- Precision is built into the way that relative results are converted into tiers, rather than being reported as a separate scale. "Good" for a relative score means that the evidence is strong enough to confidently say that a site performed significantly better than its controls. "Poor" for a relative score means that the evidence is strong enough to confidently say that a site performed no better than its controls. A site that passes neither significance test is reported as Uncertain.

## Caveats

- At 90% confidence, about 1 in 20 sites with no real effect will show as Better by chance (one-sided 5%). Likewise, about 1 in 20 sites with a real benefit of δ or more will show as No better. This matters only when counting sites; global and national aggregates come from the national run.
- Relative results are reported only for well-matched sites, and those are not a random subset of PAs.
- The CIs cover sampling noise, not bias from imperfect matching. The match gate covers that.
- Relative effects grow as matches get worse (`score_distributions.ipynb`), which is why the gate requires every covariate to be balanced.
- The coverage experiment's subsamples are scattered across large sites, while a small site's cells are next to each other and more alike. The minimum sample sizes may therefore be a little optimistic for small sites.

## Uncertainty method

The code is in `relative_uncertainty.py` (confidence level `CI_LEVEL` = 0.90). The evidence for its block size, finite population correction and CI method is in `relative_uncertainty.ipynb` (chunk 0). The minimum-sample experiment is `ci_coverage.ipynb`.

- **Decomposition.** A site's relative score splits into a PA-cell part and a control-cell part, using residuals from the control outcome regression the pipeline fits. Reused controls count once, with their combined weight.
- **Standard error.** Each part's terms are summed within 10 km square blocks before squaring. Residual correlation between treatment cells fades by about 10 km.
- **Finite population correction.** The PA part is scaled by 1 − f, where f is the share of the site's land cells that were sampled. f is bounded by inverting `calc_n_treatment`, and the lower (conservative) bound is used.
- **CI.** estimate ± t·SE, with t from Student's t with Satterthwaite degrees of freedom estimated from the block parts (df = 3·(Σv)²/Σv² − 2, at least 1). An SE that rests on few blocks therefore gets a wide CI.
- **Rejected: wild cluster bootstrap.** Its CIs were narrower than the normal ones when few blocks dominate.
- **Rejected: textbook paired t-test.** It ignores control reuse, spatial correlation and the regression adjustment.



## Per-site outputs

One row per evaluated site, saved to `gs://tpara/global_results/cleaned_results.csv`: 12,759 sites, 48 columns. Dropped sites (`dropped_sites.csv`) are left out. A blank cell means no value.

**Relative loss columns are multiplied by 100.** `rel_loss_score`, `rel_loss_se`, `rel_loss_lo`, `rel_loss_hi` and `rel_loss_delta` are in percentage points of site land area per year. For example, `rel_loss_score` = 0.05 means the PA lost 0.05% of its area per year less than its controls. `rel_loss_df` is not multiplied. The pipeline (`loss_adj`) and the analysis code keep relative loss as a share, where 0.001 is 0.1%. `abs_loss_score` is not multiplied: it stays on 0–1 like the other absolute scores.

Every score column is higher-is-better, including both loss scores.

**Site**

| Column               | Meaning                                    |
| -------------------- | ------------------------------------------ |
| `site_id`            | WDPA site ID                               |
| `chunk`              | Run chunk, which locates the site's match files |
| `name`               | Site name                                  |
| `iso3`               | Country                                    |
| `iucn_cat`           | IUCN category                              |
| `start_year`         | Start of the analysis window               |
| `end_year`           | End of the analysis window                 |
| `site_land_area_km2` | Land area (km²)                            |

**Absolute**

| Column             | Meaning                                              |
| ------------------ | ---------------------------------------------------- |
| `abs_extent_score` | Habitat extent, 0–1                                  |
| `abs_intact_score` | Habitat intactness, 0–1                              |
| `abs_cond_score`   | Condition, 0–1                                       |
| `abs_loss_score`   | 1 − share of site land area lost per year, 0–1       |
| `abs_cond_tier`    | 1 if `abs_cond_score` ≥ 0.9, else 0                  |
| `abs_loss_tier`    | 1 if `abs_loss_score` ≥ 0.999 (≤ 0.1% lost per year), else 0 |
| `abs_eff`          | Absolute level: 2 High, 1 Moderate, 0 Low            |

**Matching**

| Column                     | Meaning                                                                       |
| -------------------------- | ----------------------------------------------------------------------------- |
| `n_matched_treat`          | Matched PA cells                                                              |
| `match_coverage_pct`       | % of sampled PA cells matched. Reported only, not part of the gate            |
| `max_abs_smd_after`        | Largest covariate \|SMD\| after matching                                      |
| `matched_vs_all_treat_smd` | Largest covariate \|SMD\| between matched and all sampled PA cells (unrounded) |
| `balanced`                 | Every covariate SMD ≤ 0.2                                                     |
| `enough_matched`           | `n_matched_treat` ≥ 15                                                        |
| `representative`           | `matched_vs_all_treat_smd` ≤ 0.2                                              |
| `scores_in_range`          | Every adjusted relative score within −1 to 1                                  |
| `matched_well`             | All four checks above pass (the match gate)                                   |
| `cross_border_pct`         | % of matched pairs whose control is in another country. A flag, not part of the gate |

**Relative condition**

| Column                       | Meaning                                       |
| ---------------------------- | --------------------------------------------- |
| `rel_cond_score`             | Estimate (`condition_adj`)                    |
| `rel_cond_se`                | Standard error                                |
| `rel_cond_df`                | Satterthwaite degrees of freedom              |
| `rel_cond_lo`, `rel_cond_hi` | 90% CI                                        |
| `rel_cond_result`            | Better / No better / Uncertain / not assessed |
| `rel_cond_tier`              | 1 Better, 0 No better, blank otherwise        |

**Relative loss** (multiplied by 100, see above)

| Column                       | Meaning                                                   |
| ---------------------------- | --------------------------------------------------------- |
| `rel_loss_score`             | Estimate per year, ×100                                   |
| `rel_loss_se`                | Standard error, ×100                                      |
| `rel_loss_df`                | Satterthwaite degrees of freedom (not ×100)               |
| `rel_loss_lo`, `rel_loss_hi` | 90% CI, ×100                                              |
| `rel_loss_delta`             | The site's δ: 0.1 × `mean_pair_habitat_weight`            |
| `rel_loss_result`            | Better / No better / Uncertain / N/A / not assessed       |
| `rel_loss_tier`              | 1 Better, 0 No better, blank otherwise                    |
| `loss_pairs`                 | Matched pairs in which either cell lost habitat           |
| `effective_loss_pairs`       | Effective number of loss pairs; relative loss is N/A below 5 |
| `mean_pair_habitat_weight`   | Mean pair habitat weight, which scales δ                  |

**Overall**

| Column             | Meaning                                                                                      |
| ------------------ | -------------------------------------------------------------------------------------------- |
| `rel_eff`          | Relative level: 2 High, 1 Moderate, 0 Low. Blank when `abs_only`                             |
| `overall_eff`      | Overall tier, 4–0                                                                            |
| `overall_eff_name` | Fully Effective, Highly Effective, Lightly Effective, Minimally Effective or Ineffective     |
| `abs_only`         | True if relative results are not used, so the tier comes from `abs_eff` alone (hatched on the map) |
| `abs_only_reason`  | Each failed match check (e.g. "not representative; too few matched cells"), or "no usable relative score" |

Sites that fail the match gate keep their relative estimates and CIs, with result "not assessed" and a blank tier. The exception is the four impossible-score sites, whose relative estimates, SEs, df and CIs are blank.



## Open items

1. **Fix the regression adjustment and re-run.** Four sites have impossible adjusted scores (outside −1 to 1), and site 126263 has slopes of about 17,700 from nearly collinear covariates. Until then, the impossible-score guard keeps their relative results out of the tiers.
2. **Run the uncertainty step on all 21 chunks** and write `cleaned_results.csv`. Once it has run, check the share of sites with a significant positive relative loss by mean pair weight, to confirm that habitat amount doesn't affect who gets Good.

