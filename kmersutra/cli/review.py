"""Compare reporting rules and trace withheld species on saved exact evidence."""

from __future__ import annotations

import argparse
import csv
import logging
import zipfile
from pathlib import Path

from kmersutra.review import run


def main(*, argv: list[str] | None = None) -> None:
    """Publish an isolated experimental review of all panel species.

    Args:
        argv: Named flags or None to use command-line arguments.

    Returns:
        None. Invalid input exits with an explanatory message and non-zero status.
    """
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--evidence", required=True, type=Path, help="Complete native evidence TSV[.gz] or v7 ZIP"
    )
    parser.add_argument("--truth", type=Path, help="Optional exact-name key for native TSVs")
    parser.add_argument("--out-dir", required=True, type=Path, help="New comparison directory")
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    try:
        run(source=args.evidence, output=args.out_dir, truth=args.truth)
    except (OSError, ValueError, KeyError, TypeError, csv.Error, zipfile.BadZipFile) as exc:
        parser.error(f"Could not compare reports. {exc}")


if __name__ == "__main__":
    main()
