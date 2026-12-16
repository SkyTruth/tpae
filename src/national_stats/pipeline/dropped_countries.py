"""
Record and read the steps that dropped a country from the national run
(NATIONAL_DROPPED_COUNTRY_TEMPLATE: one row per step that dropped it, with why), as
sites/dropped_sites.py does for a site group. A step drops a country that fails one of
its rules (e.g. no control cells) or fails with an error (reason "failed: <error>",
dropped_sites.failed_reason).

Each step depends on the steps listed in DEPENDS_ON. The relative track runs from
treatment cells to relative effectiveness, and absolute effectiveness needs only the
cleaned country, so a country dropped from the relative track still gets absolute
results. A step skips a country dropped at any step it depends on. Recording a step
clears the records of the steps that depend on it, which are out of date until those
steps re-run. Steps share the country's file, so they must not run at the same time.
"""

import fsspec
import pandas as pd

from utils.variables import NATIONAL_DROPPED_COUNTRY_TEMPLATE

COLUMNS = ["country", "step", "reason"]
# Steps each step needs, in pipeline order
DEPENDS_ON = {
    "clean_country": [],
    "treatment_cells": ["clean_country"],
    "control_cells": ["clean_country", "treatment_cells"],
    "covariates": ["clean_country", "treatment_cells", "control_cells"],
    "matching": ["clean_country", "treatment_cells", "control_cells", "covariates"],
    "relative_effectiveness": [
        "clean_country",
        "treatment_cells",
        "control_cells",
        "covariates",
        "matching",
    ],
    "absolute_effectiveness": ["clean_country"],
}


def dropped_path(country):
    """GCS path of the country's dropped steps."""
    return NATIONAL_DROPPED_COUNTRY_TEMPLATE.format(country=country)


def read_dropped(country):
    """The steps that dropped the country (empty if none recorded yet)."""
    try:
        return pd.read_csv(dropped_path(country), dtype={"country": str})
    except FileNotFoundError:
        return pd.DataFrame(columns=COLUMNS)


def load_dropped_before(step, country):
    """{step: reason} of the steps step depends on that dropped the country."""
    dropped = read_dropped(country)
    dropped = dropped[dropped["step"].isin(DEPENDS_ON[step])]
    return dict(zip(dropped["step"], dropped["reason"]))


def dependents(step):
    """Steps that depend on step."""
    return [s for s, needs in DEPENDS_ON.items() if step in needs]


def record_dropped(step, country, reason=None):
    """Record why step dropped the country, or that it kept it (reason None), replacing
    step's earlier record and clearing those of the steps that depend on it."""
    dropped = read_dropped(country)
    later = dependents(step)
    stale = dropped["step"].isin(later)
    if stale.any():
        print(
            f"Cleared {country}'s records at {', '.join(dropped.loc[stale, 'step'])}; "
            "re-run those steps to update them"
        )
    rows = dropped[~dropped["step"].isin([step, *later])].to_dict("records")
    if reason:
        rows.append({"country": country, "step": step, "reason": reason})
        print(f"{country} dropped at {step}: {reason}")
    pd.DataFrame(rows, columns=COLUMNS).to_csv(dropped_path(country), index=False)


def remove_outputs(paths):
    """Delete the files at paths that exist: a dropped country's outputs from an earlier
    run, so later steps can't read them."""
    for path in paths:
        fs, fs_path = fsspec.core.url_to_fs(path)
        if fs.exists(fs_path):
            fs.rm(fs_path)
            print(f"Deleted {path}")
