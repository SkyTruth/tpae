"""
Standard errors and confidence intervals (CI_LEVEL) of sites' adjusted relative scores, from the
saved scored pairs and matched cells.

A site's adjusted relative score is a weighted mean of its pairs' regression-adjusted
differences, and each difference is the treatment cell's residual from the control
outcome regression minus its control's residual. So the score is
    Σ_t w_t·r_t − Σ_c W_c·s_c
over treatment cells t and control cells c, where W_c is the total weight of the pairs
that use control c. Its variance, with each side's terms summed within spatial blocks:
    SE² = (1 − f)·Σ_b [Σ_{t in b} w_t·(r_t − r̄)]² + Σ_b [Σ_{c in b} W_c·(s_c − s̄)]²
where f is the share of the site's land cells in its treatment sample (finite population
correction). The CI is estimate ± t·SE, with t from Student's t with Satterthwaite
degrees of freedom estimated from the block parts of SE², so an SE that rests on a few
blocks gets a wide CI. A wild cluster bootstrap-t CI (Webb weights, matches and
regression fixed; Otsu & Rai 2017) is kept for comparison: its t can't exceed about
√(blocks), so it is too narrow when few blocks dominate.
"""

import geopandas as gpd
import numpy as np
import pandas as pd
from scipy.spatial.distance import pdist
from scipy.stats import t as student_t

from cells.get_treatment_cells import calc_n_treatment
from matching.diagnostics import calc_match_weights
from relative_effectiveness.relative_scores import (
    _fit_control_outcome_slopes,
    slope_covariates,
)
from utils.variables import (
    COVARIATES,
    GCS_BUCKET,
    GPD_CRS_METERS,
    MATCHES_PREFIX_TEMPLATE,
    REG_ADJ_MIN_CONTROLS_PER_COVARIATE,
)

# Confidence level of CIs; each end is a one-sided test at (1 − CI_LEVEL) / 2
CI_LEVEL = 0.90
# Relative score name: its column in the scored pairs
SCORES = {"condition": "condition_score", "loss": "loss_score"}
# Webb six-point bootstrap weights
WEBB_WEIGHTS = np.array(
    [-np.sqrt(1.5), -1, -np.sqrt(0.5), np.sqrt(0.5), 1, np.sqrt(1.5)]
)
# Largest difference allowed between recomputed and stored scores (rounding with large slopes)
SCORE_TOLERANCE = 1e-6
# SEs below this are 0 (rounding when every outcome is equal)
SE_ZERO = 1e-12
# Largest site size (land cells) searched when inverting calc_n_treatment
MAX_LAND_CELLS = 1_000_000


def match_output_path(kind, site_id, group):
    """GCS path of a site's saved match output (kind: "scored_pairs" or
    "matched_cells") in site group group."""
    folder = f"gs://{GCS_BUCKET}/{MATCHES_PREFIX_TEMPLATE.format(group=group)}"
    return f"{folder}{kind}_mdm_{site_id}.parquet"


def load_site(site_id, group):
    """A site's scored pairs, and its matched cells' covariates and centroids (x, y in
    metres, GPD_CRS_METERS) indexed by cell_ID."""
    pairs = pd.read_parquet(match_output_path("scored_pairs", site_id, group))
    cells = gpd.read_parquet(match_output_path("matched_cells", site_id, group))
    centroids = cells.geometry.to_crs(GPD_CRS_METERS).centroid
    cells = pd.DataFrame(cells.drop(columns="geometry")).assign(
        x=centroids.x.to_numpy(), y=centroids.y.to_numpy()
    )
    cells["cell_ID"] = cells["cell_ID"].astype(int)
    pairs = pairs.astype({"treat_cell_id": int, "control_cell_id": int})
    return pairs, cells.set_index("cell_ID")


def is_regression_adjusted(pairs):
    """Whether the site had enough distinct matched controls for the regression
    (relative_scores.regression_adjust_score_diffs)."""
    n_controls = pairs["control_cell_id"].nunique()
    return n_controls >= REG_ADJ_MIN_CONTROLS_PER_COVARIATE * len(COVARIATES)


def pair_weights(pairs, score, adjusted=True):
    """Each pair's weight in the site's adjusted (or unadjusted) score, as in
    relative_scores.aggregate_site_relative_scores; 0 for pairs left out, sum 1."""
    diff = pairs[f"{SCORES[score]}_diff{'_adj' if adjusted else ''}"]
    if score == "loss":
        weights = pairs["pair_habitat_weight"] * calc_match_weights(pairs)
        weights = weights.where(diff.notna()).fillna(0)
    else:
        # Mean over each treatment cell's pairs, then over treatment cells
        valid = diff.notna().astype(float)
        k = valid.groupby(pairs["treat_cell_id"]).transform("sum")
        weights = (valid / k).fillna(0)
    total = weights.sum()
    return weights / total if total > 0 else weights * np.nan


def control_slopes(pairs, cells, score):
    """Slopes of the control outcome regression behind score's adjusted differences
    (relative_scores.regression_adjust_score_diffs); zeros if none was fit."""
    col = SCORES[score]
    if not is_regression_adjusted(pairs):
        return np.zeros(len(COVARIATES))
    match_weights = pd.Series(
        calc_match_weights(pairs).to_numpy(), index=pairs["control_cell_id"]
    )
    control_weights = match_weights.groupby(level=0).sum()
    controls = (
        pairs[["control_cell_id", f"control_{col}"]]
        .drop_duplicates("control_cell_id")
        .set_index("control_cell_id")[f"control_{col}"]
        .dropna()
    )
    slopes = _fit_control_outcome_slopes(
        cells.loc[controls.index, COVARIATES].to_numpy(dtype=float),
        controls.to_numpy(dtype=float),
        control_weights.loc[controls.index].to_numpy(),
        slope_covariates(pairs, cells[COVARIATES]),
    )
    return np.zeros(len(COVARIATES)) if slopes is None else slopes


def score_terms(pairs, cells, score, adjusted=True):
    """A site's adjusted (or unadjusted) score, and its treatment and control cells'
    residuals (e), weights (w), centred terms w·(e − ē) and centroids. None if the
    score is missing."""
    col = SCORES[score]
    weights = pair_weights(pairs, score, adjusted)
    if weights.isna().all():
        return None
    used = weights > 0
    p, w = pairs[used], weights[used].to_numpy()
    r = p[f"treat_{col}"].to_numpy(dtype=float)
    s = p[f"control_{col}"].to_numpy(dtype=float)
    if adjusted:
        slopes = control_slopes(pairs, cells, score)
        r = r - cells.loc[p["treat_cell_id"], COVARIATES].to_numpy(dtype=float) @ slopes
        s = (
            s
            - cells.loc[p["control_cell_id"], COVARIATES].to_numpy(dtype=float) @ slopes
        )
    diff = p[f"{col}_diff{'_adj' if adjusted else ''}"]
    assert np.allclose(r - s, diff, rtol=0, atol=SCORE_TOLERANCE)

    sides = {}
    for side, cell_ids, e in [
        ("treat", p["treat_cell_id"], r),
        ("control", p["control_cell_id"], s),
    ]:
        terms = (
            pd.DataFrame({"cell_ID": cell_ids.to_numpy(), "w": w, "e": e})
            .groupby("cell_ID")
            .agg(w=("w", "sum"), e=("e", "first"))
        )
        mean = (terms["w"] * terms["e"]).sum()
        terms["term"] = terms["w"] * (terms["e"] - mean)
        sides[side] = terms.join(cells[["x", "y"]])
    estimate = (sides["treat"]["w"] * sides["treat"]["e"]).sum() - (
        sides["control"]["w"] * sides["control"]["e"]
    ).sum()
    return estimate, sides["treat"], sides["control"]


def block_sums(terms, block_m=None):
    """Terms summed within square blocks of block_m metres (each cell alone if None)."""
    if block_m is None:
        return terms["term"].to_numpy()
    blocks = [np.floor(terms["x"] / block_m), np.floor(terms["y"] / block_m)]
    return terms["term"].groupby(blocks).sum().to_numpy()


def standard_error(treat_sums, control_sums, f):
    """SE from each side's block sums, with the treatment side scaled by 1 − f."""
    return np.sqrt((1 - f) * np.sum(treat_sums**2) + np.sum(control_sums**2))


def degrees_of_freedom(treat_sums, control_sums, f):
    """Satterthwaite degrees of freedom of SE², from the block parts v_b of SE² as
    3·(Σv)²/Σv² − 2 (moments of normal block sums), at least 1; NaN if SE is 0."""
    parts = np.r_[(1 - f) * treat_sums**2, control_sums**2]
    total = parts.sum()
    if total == 0:
        return np.nan
    return max(3 * total**2 / (parts**2).sum() - 2, 1)


def t_ci(estimate, se, df, level=CI_LEVEL):
    """estimate ± t·se, with t from Student's t with df (at least 1) degrees of freedom."""
    if se == 0:
        return estimate, estimate
    q = student_t.ppf((1 + level) / 2, max(df, 1))
    return estimate - q * se, estimate + q * se


def bootstrap_ci(estimate, treat_sums, control_sums, f, n_draws, rng, level=CI_LEVEL):
    """CI from a wild cluster bootstrap-t: each block sum times a Webb weight."""
    se = standard_error(treat_sums, control_sums, f)
    if se == 0:
        return estimate, estimate
    a = np.sqrt(1 - f)
    v = rng.choice(WEBB_WEIGHTS, size=(n_draws, len(treat_sums)))
    u = rng.choice(WEBB_WEIGHTS, size=(n_draws, len(control_sums)))
    delta = a * (v @ treat_sums) + u @ control_sums
    se_star = np.sqrt(a**2 * ((v**2) @ treat_sums**2) + (u**2) @ control_sums**2)
    lo_q, hi_q = np.quantile(delta / se_star, [(1 - level) / 2, (1 + level) / 2])
    return estimate - hi_q * se, estimate - lo_q * se


def relative_cis(pairs, cells, f, block_m, level=CI_LEVEL):
    """Each adjusted relative score's estimate, SE, degrees of freedom and t CI, with
    blocks of block_m metres and finite population correction f; NaNs for a missing
    score. {score: (estimate, se, df, lo, hi)}"""
    cis = {}
    for score in SCORES:
        terms = score_terms(pairs, cells, score)
        if terms is None:
            cis[score] = (np.nan,) * 5
            continue
        estimate, treat, control = terms
        treat_sums = block_sums(treat, block_m)
        control_sums = block_sums(control, block_m)
        se = standard_error(treat_sums, control_sums, f)
        df = degrees_of_freedom(treat_sums, control_sums, f)
        cis[score] = (estimate, se, df, *t_ci(estimate, se, df, level))
    return cis


def sampling_fraction_bounds(n_sampled):
    """Lowest and highest share of a site's land cells that a treatment sample of
    n_sampled cells can be, by inverting calc_n_treatment. {n: (f_low, f_high)}"""
    n_land = np.arange(1, MAX_LAND_CELLS + 1)
    n_drawn = np.array([calc_n_treatment(n) for n in n_land])
    bounds = {}
    for n in np.unique(n_sampled):
        possible = n_land[n_drawn == n]
        assert len(possible), f"no site size gives a sample of {n}"
        # The largest sample comes from arbitrarily large sites
        f_low = 0.0 if possible.max() == MAX_LAND_CELLS else n / possible.max()
        bounds[n] = (f_low, n / possible.min())
    return bounds


def effective_count(weights):
    """Effective number of weighted items (Kish): (Σw)² / Σw²; 0 if all weights are 0."""
    weights = np.asarray(weights, dtype=float)
    sum_sq = (weights**2).sum()
    return weights.sum() ** 2 / sum_sq if sum_sq > 0 else 0.0


def loss_pair_counts(pairs):
    """Number and effective number (effective_count of their weights) of the pairs in
    a site's adjusted relative loss score in which the treatment or control cell lost
    habitat (cell loss score below 1); NaNs if the site has no relative loss score."""
    weights = pair_weights(pairs, "loss")
    if weights.isna().all():
        return np.nan, np.nan
    lost = (pairs["treat_loss_score"] < 1) | (pairs["control_loss_score"] < 1)
    loss_weights = weights[(weights > 0) & lost]
    return len(loss_weights), effective_count(loss_weights)


def pair_arrays(pairs, cells, score, block_m):
    """Arrays over a site's matched pairs for subsampling its unadjusted score: weight
    (w, summing to 1), treatment and control outcomes (y_t, y_c; 0 where w is 0) and
    integer codes of the treatment and control cells' blocks. Requires one control
    per treatment cell, so each pair is one treatment cell."""
    assert pairs["treat_cell_id"].is_unique
    col = SCORES[score]
    w = pair_weights(pairs, score, adjusted=False).to_numpy()
    used = w > 0
    arrays = {"w": np.nan_to_num(w)}
    for side, cell_column in [("t", "treat_cell_id"), ("c", "control_cell_id")]:
        y = pairs[f"{'treat' if side == 't' else 'control'}_{col}"].to_numpy(float)
        arrays[f"y_{side}"] = np.where(used, y, 0.0)
        xy = cells.loc[pairs[cell_column], ["x", "y"]].to_numpy()
        blocks = np.unique(np.floor(xy / block_m), axis=0, return_inverse=True)[1]
        arrays[f"blocks_{side}"] = blocks.ravel()
    return arrays


def subsample_ci(arrays, idx, f, level=CI_LEVEL):
    """Unadjusted estimate, SE, degrees of freedom and t CI of the pairs idx of
    pair_arrays, with the treatment and control parts of SE² both scaled by 1 − f
    (f: share of the pairs drawn). All NaN if the pairs' weights sum to 0."""
    w = arrays["w"][idx]
    total = w.sum()
    if total == 0:
        return (np.nan,) * 5
    w = w / total
    estimate = w @ arrays["y_t"][idx] - w @ arrays["y_c"][idx]
    parts = []
    for side in ("t", "c"):
        y = arrays[f"y_{side}"][idx]
        terms = w * (y - w @ y)
        parts.append(np.bincount(arrays[f"blocks_{side}"][idx], weights=terms) ** 2)
    parts = (1 - f) * np.concatenate(parts)
    variance = parts.sum()
    if variance < SE_ZERO**2:
        return estimate, 0.0, np.nan, estimate, estimate
    se = np.sqrt(variance)
    df = max(3 * variance**2 / (parts**2).sum() - 2, 1)
    lo, hi = t_ci(estimate, se, df, level)
    return estimate, se, df, lo, hi


def correlogram_sums(terms, edges_m):
    """Per distance bin (edges_m), the sum over cell pairs of the product of their
    residuals standardized within the site, and the number of pairs."""
    n_bins = len(edges_m) - 1
    e = terms["e"].to_numpy()
    if len(e) < 2 or e.std() == 0:
        return np.zeros(n_bins), np.zeros(n_bins, dtype=int)
    z = (e - e.mean()) / e.std()
    i, j = np.triu_indices(len(z), 1)
    bins = np.digitize(pdist(terms[["x", "y"]].to_numpy()), edges_m) - 1
    keep = (bins >= 0) & (bins < n_bins)
    products = np.bincount(bins[keep], weights=(z[i] * z[j])[keep], minlength=n_bins)
    counts = np.bincount(bins[keep], minlength=n_bins)
    return products, counts
