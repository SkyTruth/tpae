"""
Check every country's outputs of the national run (the countries in NATIONAL_CHUNKS)
and merge them into NATIONAL_GLOBAL_RESULTS_PREFIX:
- country_geoms.parquet: every cleaned country's boundary and parent country;
- pa_tables.parquet: the attributes of every cleaned country's PAs, with a country
  column (ISO3 is each PA's own);
- treatment_counts.csv, diagnostics.csv, report_card.csv, relative_results.csv and
  absolute_results.csv: one row per country that has the table;
- tag_sums.parquet: every country's tag sums, with a country column;
- dropped_countries.csv: every country's dropped steps and why (reason "failed: <error>"
  for a step that failed with an error);
- summary.json: countries by outcome.

A country's table is merged only if the country wasn't dropped at the step that wrote it
or at any step that step depends on (dropped_countries.DEPENDS_ON), so outputs left from
an earlier run are never merged. The treatment counts, match diagnostics and report card
are also merged when their own step dropped the country by its rule, since they record
why. Cells, covariates, match tables and scored pairs stay per country, for
cleaned_results.py.

Before writing, checks that every country:
- is complete: it has every file its steps should have written (WRITTEN_BY), unless a
  drop explains it. A missing file means a step hasn't run yet or was interrupted (e.g.
  a task killed before it could record a failure);
- has each file newer than the files it was built from (INPUT_FILES);
- was cleaned from the chunk table's WDPA release and boundaries asset;
- has only its own rows in its results tables.
Nothing is written if a check fails. With --allow-partial, incomplete countries are
merged anyway, with only the tables they have, so the global files can be checked while
the run is in progress. As in the site run, a step that failed with an error counts as
a recorded drop; failed countries are listed in the summary for re-running.

    python src/national_stats/pipeline/unchunker.py [--allow-partial]
"""

from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from pathlib import Path
import argparse
import json
import sys

_SRC = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(_SRC))

import fsspec
import geopandas as gpd
import pandas as pd

from national_stats.pipeline.dropped_countries import (
    COLUMNS as DROPPED_COLUMNS,
    DEPENDS_ON,
)
from sites.dropped_sites import FAILED_PREFIX
from sites.unchunker import modified_time, read_json
from utils.variables import (
    NATIONAL_ABSOLUTE_RESULTS_TEMPLATE,
    NATIONAL_CELL_COVARIATES_TEMPLATE,
    NATIONAL_CELLS_USED_TEMPLATE,
    NATIONAL_CHUNKS,
    NATIONAL_CONTROL_CELLS_TEMPLATE,
    NATIONAL_COUNTRY_GEOMS_META_TEMPLATE,
    NATIONAL_COUNTRY_GEOMS_TEMPLATE,
    NATIONAL_DROPPED_COUNTRY_TEMPLATE,
    NATIONAL_GLOBAL_RESULTS_PREFIX,
    NATIONAL_MATCH_DIAGNOSTICS_TEMPLATE,
    NATIONAL_MATCH_REPORT_CARD_TEMPLATE,
    NATIONAL_MATCH_TABLE_TEMPLATE,
    NATIONAL_MATCHED_CELLS_TEMPLATE,
    NATIONAL_PA_TABLE_TEMPLATE,
    NATIONAL_RELATIVE_RESULTS_TEMPLATE,
    NATIONAL_SCORED_PAIRS_TEMPLATE,
    NATIONAL_TAG_SUMS_TEMPLATE,
    NATIONAL_TREAT_TABLE_TEMPLATE,
    NATIONAL_TREATMENT_CELLS_TEMPLATE,
    NATIONAL_TREATMENT_COUNTS_TEMPLATE,
)

# Each country's files written by the steps, by name
COUNTRY_FILES = {
    "country_geoms": NATIONAL_COUNTRY_GEOMS_TEMPLATE,
    "country_geoms_meta": NATIONAL_COUNTRY_GEOMS_META_TEMPLATE,
    "pa_table": NATIONAL_PA_TABLE_TEMPLATE,
    "treatment_cells": NATIONAL_TREATMENT_CELLS_TEMPLATE,
    "treatment_counts": NATIONAL_TREATMENT_COUNTS_TEMPLATE,
    "control_cells": NATIONAL_CONTROL_CELLS_TEMPLATE,
    "cell_covariates": NATIONAL_CELL_COVARIATES_TEMPLATE,
    "match_table": NATIONAL_MATCH_TABLE_TEMPLATE,
    "treat_table": NATIONAL_TREAT_TABLE_TEMPLATE,
    "cells_used": NATIONAL_CELLS_USED_TEMPLATE,
    "matched_cells": NATIONAL_MATCHED_CELLS_TEMPLATE,
    "diagnostics": NATIONAL_MATCH_DIAGNOSTICS_TEMPLATE,
    "report_card": NATIONAL_MATCH_REPORT_CARD_TEMPLATE,
    "scored_pairs": NATIONAL_SCORED_PAIRS_TEMPLATE,
    "relative_results": NATIONAL_RELATIVE_RESULTS_TEMPLATE,
    "absolute_results": NATIONAL_ABSOLUTE_RESULTS_TEMPLATE,
    "tag_sums": NATIONAL_TAG_SUMS_TEMPLATE,
}
# Step that writes each file, and whether the file is kept when that step drops the
# country by its rule
WRITTEN_BY = {
    "country_geoms": ("clean_country", False),
    "country_geoms_meta": ("clean_country", False),
    "pa_table": ("clean_country", False),
    "treatment_cells": ("treatment_cells", False),
    "treatment_counts": ("treatment_cells", True),
    "control_cells": ("control_cells", False),
    "cell_covariates": ("covariates", False),
    "match_table": ("matching", False),
    "treat_table": ("matching", False),
    "cells_used": ("matching", False),
    "matched_cells": ("matching", False),
    "diagnostics": ("matching", True),
    "report_card": ("matching", True),
    "scored_pairs": ("relative_effectiveness", False),
    "relative_results": ("relative_effectiveness", False),
    "absolute_results": ("absolute_effectiveness", False),
    "tag_sums": ("absolute_effectiveness", False),
}
# Files that must be newer than the files they are built from
INPUT_FILES = {
    "treatment_cells": ["country_geoms"],
    "treatment_counts": ["country_geoms"],
    "control_cells": ["treatment_counts"],
    "cell_covariates": ["treatment_cells", "control_cells"],
    **{
        name: ["cell_covariates"]
        for name in (
            "match_table",
            "treat_table",
            "cells_used",
            "matched_cells",
            "diagnostics",
            "report_card",
        )
    },
    "scored_pairs": ["match_table", "matched_cells"],
    "relative_results": ["match_table", "matched_cells"],
    "absolute_results": ["country_geoms"],
    "tag_sums": ["country_geoms"],
}
# Merged tables, by file name, and the file each is saved to in the output prefix
MERGED_TABLES = {
    "country_geoms": "country_geoms.parquet",
    "pa_table": "pa_tables.parquet",
    "treatment_counts": "treatment_counts.csv",
    "diagnostics": "diagnostics.csv",
    "report_card": "report_card.csv",
    "relative_results": "relative_results.csv",
    "absolute_results": "absolute_results.csv",
    "tag_sums": "tag_sums.parquet",
}
# Countries checked at once
N_WORKERS = 16


def country_paths(country):
    """{file name: path} of a country's files."""
    return {name: t.format(country=country) for name, t in COUNTRY_FILES.items()}


def read_dropped(path):
    """A country's dropped steps (empty if none recorded)."""
    try:
        return pd.read_csv(path, dtype={"country": str})
    except FileNotFoundError:
        return pd.DataFrame(columns=DROPPED_COLUMNS)


def expected(name, dropped):
    """Whether a country should have file name, given its dropped steps ({step:
    reason})."""
    step, kept_on_drop = WRITTEN_BY[name]
    if any(s in dropped for s in DEPENDS_ON[step]):
        return False
    if step in dropped:
        return kept_on_drop and not dropped[step].startswith(FAILED_PREFIX)
    return True


def read_table(name, path):
    """A merged file as a table."""
    if name == "country_geoms":
        return gpd.read_parquet(path)
    if path.endswith(".parquet"):
        return pd.read_parquet(path)
    if path.endswith(".json"):
        return pd.DataFrame([read_json(path)])
    # Codes like 113 stay text
    return pd.read_csv(path, dtype={"country": str})


def check_country(country, wdpa_update_time, boundaries_asset_id):
    """A country's problems (failed checks), missing files, merged tables and dropped
    steps."""
    paths = country_paths(country)
    times = {name: modified_time(path) for name, path in paths.items()}
    dropped = read_dropped(NATIONAL_DROPPED_COUNTRY_TEMPLATE.format(country=country))
    reasons = dict(zip(dropped["step"], dropped["reason"].astype(str)))
    wanted = [name for name in COUNTRY_FILES if expected(name, reasons)]

    missing = [f"no {name}" for name in wanted if times[name] is None]
    problems = [
        f"{name} is older than {input_name}"
        for name in wanted
        for input_name in INPUT_FILES.get(name, [])
        if input_name in wanted
        and times[name] is not None
        and times[input_name] is not None
        and times[name] < times[input_name]
    ]
    if "country_geoms_meta" in wanted and times["country_geoms_meta"] is not None:
        meta = read_json(paths["country_geoms_meta"])
        for key, value in (
            ("wdpa_update_time", wdpa_update_time),
            ("boundaries_asset_id", boundaries_asset_id),
        ):
            if meta.get(key) != value:
                problems.append(f"{key} is {meta.get(key)}, not {value}")

    tables = {}
    for name in MERGED_TABLES:
        if name not in wanted or times[name] is None:
            continue
        table = read_table(name, paths[name])
        if "country" in table and table["country"].ne(country).any():
            problems.append(f"{name} has rows of another country")
        if name in ("pa_table", "tag_sums"):
            table.insert(0, "country", country)
        tables[name] = table
    return problems, missing, tables, dropped.reindex(columns=DROPPED_COLUMNS)


def merge(frames):
    """Tables stacked, or an empty table with a country column if there are none."""
    if not frames:
        return pd.DataFrame({"country": pd.Series(dtype="object")})
    return pd.concat(frames, ignore_index=True)


def unchunk(
    allow_partial=False,
    chunks_path=NATIONAL_CHUNKS,
    output_prefix=NATIONAL_GLOBAL_RESULTS_PREFIX,
):
    """Check every country's outputs and merge them into output_prefix."""
    chunks = pd.read_parquet(chunks_path)
    wdpa_update_time = chunks["wdpa_update_time"].iloc[0]
    boundaries_asset_id = chunks["boundaries_asset_id"].iloc[0]
    countries = list(chunks["country"])
    with ThreadPoolExecutor(max_workers=N_WORKERS) as executor:
        results = dict(
            zip(
                countries,
                executor.map(
                    lambda c: check_country(c, wdpa_update_time, boundaries_asset_id),
                    countries,
                ),
            )
        )

    errors, incomplete = [], {}
    frames = {name: [] for name in MERGED_TABLES}
    dropped_frames = []
    for country, (problems, missing, tables, dropped) in results.items():
        errors += [f"{country}: {problem}" for problem in problems]
        if missing:
            incomplete[country] = missing
            print(f"{country}: {'; '.join(missing)}")
        for name, table in tables.items():
            frames[name].append(table)
        if len(dropped):
            dropped_frames.append(dropped)
    print(f"{len(countries) - len(incomplete)} of {len(countries)} countries complete")

    if incomplete and not allow_partial:
        errors.append(
            f"{len(incomplete)} incomplete country(ies): {sorted(incomplete)}; use "
            "--allow-partial to merge them anyway"
        )
    if errors:
        print("\n".join(errors))
        raise RuntimeError(
            f"{len(errors)} check(s) failed; nothing written to {output_prefix}"
        )

    merged = {name: merge(frames[name]) for name in MERGED_TABLES}
    dropped = merge(dropped_frames).reindex(columns=DROPPED_COLUMNS)
    if "://" not in output_prefix:  # local path; gs:// needs no folder
        Path(output_prefix).mkdir(parents=True, exist_ok=True)
    for name, file_name in MERGED_TABLES.items():
        table, path = merged[name], f"{output_prefix}{file_name}"
        if name == "country_geoms" and frames[name]:
            gpd.GeoDataFrame(table, crs=frames[name][0].crs).to_parquet(path)
        elif file_name.endswith(".parquet"):
            table.to_parquet(path, index=False)
        else:
            table.to_csv(path, index=False)
    dropped.to_csv(f"{output_prefix}dropped_countries.csv", index=False)

    failed = dropped[dropped["reason"].astype(str).str.startswith(FAILED_PREFIX)]
    with_relative = set(merged["relative_results"]["country"])
    with_absolute = set(merged["absolute_results"]["country"])
    summary = {
        "created_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "wdpa_update_time": wdpa_update_time,
        "boundaries_asset_id": boundaries_asset_id,
        "n_countries": len(countries),
        "n_cleaned": len(merged["country_geoms"]),
        "n_relative_and_absolute": len(with_relative & with_absolute),
        "n_absolute_only": len(with_absolute - with_relative),
        "n_without_absolute": len(countries) - len(with_absolute),
        "n_dropped": {k: int(n) for k, n in dropped["step"].value_counts().items()},
        "failed": {
            step: sorted(group["country"]) for step, group in failed.groupby("step")
        },
        "incomplete": incomplete,
    }
    with fsspec.open(f"{output_prefix}summary.json", "w") as f:
        json.dump(summary, f, indent=2)

    print(
        f"\n{summary['n_relative_and_absolute']} countries with relative and absolute "
        f"results, {summary['n_absolute_only']} absolute-only, "
        f"{summary['n_without_absolute']} without absolute results"
    )
    if summary["failed"]:
        print(f"Failed (re-run these steps): {summary['failed']}")
    print(f"Saved merged tables, dropped countries and summary to {output_prefix}")
    return merged, dropped


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument(
        "--allow-partial",
        action="store_true",
        help="merge incomplete countries instead of stopping",
    )
    unchunk(allow_partial=parser.parse_args().allow_partial)
