"""The country a step script runs: --country, or the Cloud Run task's country."""

import argparse
import os

from national_stats.pipeline.chunker import load_chunk_country


def task_country():
    """ISO3 of this Cloud Run task's country, from COUNTRIES or NATIONAL_CHUNK_IDS."""
    countries = os.environ.get("COUNTRIES")
    chunk_ids = os.environ.get("NATIONAL_CHUNK_IDS")
    if bool(countries) == bool(chunk_ids):
        raise ValueError("Set one of COUNTRIES and NATIONAL_CHUNK_IDS")
    task_index = int(os.environ.get("CLOUD_RUN_TASK_INDEX", 0))
    if countries:
        return countries.split(",")[task_index].strip()
    return load_chunk_country(int(chunk_ids.split(",")[task_index]))


def parse_country(description):
    """Uppercased --country, or else task_country()."""
    parser = argparse.ArgumentParser(
        description=description, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument(
        "--country",
        help="ISO3 code (shapeGroup in geoBoundaries ADM0); default: this Cloud Run "
        "task's country, from COUNTRIES or NATIONAL_CHUNK_IDS",
    )
    return (parser.parse_args().country or task_country()).upper()
