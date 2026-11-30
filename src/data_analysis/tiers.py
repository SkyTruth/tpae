"""
Effectiveness tiers of sites, following data_analysis_plan.md.

Absolute condition and loss are Good or Poor by fixed cutoffs. Each relative score is
Better (CI above 0, Good), No better (CI below δ, Poor) or Uncertain; relative loss is
N/A with too few effective loss pairs. Better and No better are usable. Each level
(absolute and relative) is High 2, Moderate 1 or Low 0, and the overall tier is their
sum. With one usable relative score, the relative level comes from it alone (Good High,
Poor Low). A site that fails the match gate or has no usable relative score is hatched,
with tier absolute level + 1.
"""

import numpy as np
import pandas as pd

TIER_NAMES = {
    4: "Fully Effective",
    3: "Highly Effective",
    2: "Lightly Effective",
    1: "Minimally Effective",
    0: "Ineffective",
}


def relative_result(lo, hi, delta):
    """'Better' if the CI is above 0, 'No better' if it is below delta, else
    'Uncertain'."""
    return np.select([lo > 0, hi < delta], ["Better", "No better"], "Uncertain")


def site_tiers(sites, rules):
    """Each site's classes, levels and tier.

    sites columns: condition, loss_pct_site_per_year, balanced (all covariates
    balanced), representative (matched cells represent the site), scores_in_range
    (adjusted relative scores within −1 to 1), n_matched_treat,
    mean_pair_habitat_weight, effective_loss_pairs, and the CI bounds condition_lo,
    condition_hi, loss_lo, loss_hi (loss per year).
    rules keys: condition_cutoff, loss_cutoff_pct (% of site per year),
    condition_delta, loss_delta_factor (multiplies relative loss δ; 1 in the plan),
    min_matched_treat, min_effective_loss_pairs.
    """
    out = pd.DataFrame(index=sites.index)
    out["absolute_condition_good"] = sites["condition"] >= rules["condition_cutoff"]
    out["absolute_loss_good"] = (
        sites["loss_pct_site_per_year"] <= rules["loss_cutoff_pct"]
    )
    out["absolute_level"] = out["absolute_condition_good"].astype(int) + out[
        "absolute_loss_good"
    ].astype(int)

    gate = (
        sites["balanced"]
        & sites["representative"]
        & sites["scores_in_range"]
        & (sites["n_matched_treat"] >= rules["min_matched_treat"])
    )
    condition = relative_result(
        sites["condition_lo"], sites["condition_hi"], rules["condition_delta"]
    )
    # δ for loss: the absolute loss cutoff as a share per year, scaled by habitat
    loss_delta = (
        rules["loss_cutoff_pct"]
        / 100
        * sites["mean_pair_habitat_weight"]
        * rules["loss_delta_factor"]
    )
    loss = relative_result(sites["loss_lo"], sites["loss_hi"], loss_delta)
    loss_na = ~(sites["effective_loss_pairs"] >= rules["min_effective_loss_pairs"])
    loss = np.where(loss_na, "N/A", loss)
    out["relative_condition"] = np.where(gate, condition, "not assessed")
    out["relative_loss"] = np.where(gate, loss, "not assessed")

    usable = ["Better", "No better"]
    condition_usable, loss_usable = np.isin(condition, usable), np.isin(loss, usable)
    condition_good = (condition == "Better").astype(int)
    loss_good = (loss == "Better").astype(int)
    determined = gate & (condition_usable | loss_usable)
    relative_level = np.select(
        [condition_usable & loss_usable, condition_usable, loss_usable],
        [condition_good + loss_good, 2 * condition_good, 2 * loss_good],
        -1,
    )
    out["relative_level"] = pd.Series(relative_level, index=sites.index).where(
        determined
    )
    out["hatched"] = ~determined
    out["tier"] = np.where(
        determined, out["absolute_level"] + relative_level, out["absolute_level"] + 1
    )
    return out
