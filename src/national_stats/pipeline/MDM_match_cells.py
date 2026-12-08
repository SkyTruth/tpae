"""
Mahalanobis Distance Matching of one country's treatment and control cells for the
national run, with the PA-level settings (country_cells.match_country_cells): the first
n_target treatment cells (get_treatment_cells) and every control cell. If fewer than
n_target match, it matches once more with enough first cells to reach the target at the
first match coverage, up to all the cells drawn.

Saves to GCS, as MDM_match_cells.py does for a site, with country in place of site_id:
- the match diagnostics and report card (NATIONAL_MATCH_DIAGNOSTICS_TEMPLATE,
  NATIONAL_MATCH_REPORT_CARD_TEMPLATE), for every country matched;
- the match table, treatment table, cells used and matched cells with their covariates
  (NATIONAL_MATCH_TABLE_TEMPLATE, NATIONAL_TREAT_TABLE_TEMPLATE,
  NATIONAL_CELLS_USED_TEMPLATE, NATIONAL_MATCHED_CELLS_TEMPLATE), read by
  relative_effectiveness.py and for the CIs.

A country with fewer than MIN_TREATMENT_CELLS matched treatment cells gets no relative
results (relative_drop_reason): it is recorded as dropped here (dropped_countries),
which clears the record of relative_effectiveness, and its match tables from an earlier
run are deleted. A country that fails with an error is recorded too. Countries dropped
at an earlier relative step are skipped.

    python src/national_stats/pipeline/MDM_match_cells.py --country CRI
"""

from pathlib import Path
import argparse
import sys

_SRC = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(_SRC))

import pandas as pd

from matching.diagnostics import (
    DIAGNOSTIC_COLUMNS,
    build_report_card,
    site_diagnostics_row,
)
from matching.match_cells import matched_cells_table
from national_stats.country_cells import match_country_cells, relative_drop_reason
from national_stats.pipeline.dropped_countries import (
    load_dropped_before,
    record_dropped,
    remove_outputs,
)
from national_stats.pipeline.extract_cell_covariates import load_country_cells
from national_stats.pipeline.get_treatment_cells import load_treatment_counts
from sites.dropped_sites import failed_reason
from utils.variables import (
    NATIONAL_CELL_COVARIATES_TEMPLATE,
    NATIONAL_CELLS_USED_TEMPLATE,
    NATIONAL_MATCH_DIAGNOSTICS_TEMPLATE,
    NATIONAL_MATCH_REPORT_CARD_TEMPLATE,
    NATIONAL_MATCH_TABLE_TEMPLATE,
    NATIONAL_MATCHED_CELLS_TEMPLATE,
    NATIONAL_TREAT_TABLE_TEMPLATE,
)

STEP = "matching"


def match_output_paths(country):
    """GCS paths of the country's match table, treatment table, cells used and matched
    cells."""
    return [
        template.format(country=country)
        for template in (
            NATIONAL_MATCH_TABLE_TEMPLATE,
            NATIONAL_TREAT_TABLE_TEMPLATE,
            NATIONAL_CELLS_USED_TEMPLATE,
            NATIONAL_MATCHED_CELLS_TEMPLATE,
        )
    ]


def match_country(country):
    """Match the country's cells and save the diagnostics, report card and match
    tables; return why the country is dropped from the relative steps, or None."""
    cells_df = pd.read_parquet(
        NATIONAL_CELL_COVARIATES_TEMPLATE.format(country=country)
    )
    n_target = load_treatment_counts(country)["n_target"]
    match_df, treat_df, _, cells_used = match_country_cells(cells_df, n_target)
    n_used = int((cells_used["protected"] == 1).sum())
    n_matched = match_df["treat_cell_id"].nunique()
    print(f"{country}: matched {n_matched} of {n_used} treatment cells used")
    reason = relative_drop_reason(STEP, n_matched)

    # Diagnostics and report card, also for a country dropped here
    row = site_diagnostics_row(match_df, treat_df, cells_used, country)
    results_df = pd.DataFrame([row]).reindex(columns=DIAGNOSTIC_COLUMNS)
    card = build_report_card(results_df, {country: reason} if reason else None)
    diagnostics_path = NATIONAL_MATCH_DIAGNOSTICS_TEMPLATE.format(country=country)
    card_path = NATIONAL_MATCH_REPORT_CARD_TEMPLATE.format(country=country)
    for table, path in ((results_df, diagnostics_path), (card, card_path)):
        table.rename(columns={"site_id": "country"}).to_csv(path, index=False)
    print(
        f"Report card: {card['assessable'].iloc[0]} ({card['reason'].iloc[0]}). "
        f"Saved to {diagnostics_path} and {card_path}"
    )

    paths = match_output_paths(country)
    if reason:
        remove_outputs(paths)
        return reason
    matched = matched_cells_table(
        load_country_cells(country), cells_used, match_df, country
    )
    # attrs hold in-memory matching details, which parquet metadata can't store
    match_table = match_df.copy()
    match_table.attrs = {}
    for table, path in zip((match_table, treat_df, cells_used, matched), paths):
        table.to_parquet(path, index=False)
    print(f"Saved match tables to {', '.join(paths)}")
    return None


def main(country):
    dropped_before = load_dropped_before(STEP, country)
    if dropped_before:
        print(f"Skipping {country}: dropped at {dropped_before}")
        return
    try:
        reason = match_country(country)
    except Exception as exc:
        record_dropped(STEP, country, failed_reason(exc))
        raise
    record_dropped(STEP, country, reason)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument(
        "--country", required=True, help="ISO3 code (shapeGroup in geoBoundaries ADM0)"
    )
    main(parser.parse_args().country.upper())
