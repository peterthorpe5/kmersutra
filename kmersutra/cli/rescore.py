"""Replay species calls from cached evidence, without running a screen."""

from __future__ import annotations

import argparse
import csv
import logging
import zipfile
from pathlib import Path

from kmersutra.rescore import run


def main(*, argv: list[str] | None = None) -> None:
    """Parse named options, validate the cache and produce a new report.

    Args:
        argv: Optional command-line flags. Defaults to the current command.

    Returns:
        None. Invalid inputs leave no partial report and cause a non-zero exit.
    """
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--evidence",
        required=True,
        type=Path,
        help="Complete sample_species_kmer_evidence.tsv[.gz] or benchmark evidence.zip",
    )
    parser.add_argument(
        "--out-dir", required=True, type=Path, help="New directory for the report and audit"
    )
    parser.add_argument(
        "--grid",
        type=Path,
        help="TSV of named settings. Default scans the mixed fraction in 1%% steps.",
    )
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    try:
        run(source=args.evidence, output=args.out_dir, grid=args.grid)
    except (OSError, ValueError, KeyError, TypeError, csv.Error, zipfile.BadZipFile) as exc:
        parser.error(f"Could not rescore evidence. {exc}")


if __name__ == "__main__":
    main()
