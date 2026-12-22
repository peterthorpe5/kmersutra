"""Explore reporting thresholds in a self-contained offline HTML file."""

from __future__ import annotations

import argparse
import csv
import logging
import zipfile
from pathlib import Path

from kmersutra.explorer import build


def main(*, argv: list[str] | None = None) -> None:
    """Generate an offline report without running a screen.

    Args:
        argv: Named command-line flags, or None for the process arguments.

    Returns:
        None. Writes one new file.

    Raises:
        SystemExit: Invalid or incompatible inputs cause a non-zero exit.
    """
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--evidence",
        required=True,
        type=Path,
        help="Complete species evidence TSV[.gz], v7 or paper evidence ZIP",
    )
    parser.add_argument("--output", required=True, type=Path, help="New .html file")
    parser.add_argument("--truth", type=Path, help="Optional sample_id and species_name truth TSV")
    parser.add_argument(
        "--pcr", type=Path, help="Positive and unassessed PCR records for cohort comparison"
    )
    parser.add_argument(
        "--panel-counts",
        type=Path,
        help="Optional sample_id, species_name, clade, panel_markers, evidence_sha256 TSV",
    )
    parser.add_argument("--by-k", type=Path, help="Matching sample_species_kmer_hits.tsv")
    parser.add_argument(
        "--read-hits", type=Path, help="Complete read-level hit TSV[.gz] for tracks"
    )
    parser.add_argument("--include-ids", action="store_true", help="Embed original sequence IDs")
    parser.add_argument("--reads", type=Path, help="Original FASTA or FASTQ for query lengths")
    parser.add_argument("--read-format", choices=("fasta", "fastq"), default="fastq")
    parser.add_argument(
        "--include-bases",
        action="store_true",
        help="Also embed previewed query sequences. Requires --reads.",
    )
    parser.add_argument(
        "--read-id",
        action="append",
        dest="read_ids",
        help="Preview a specific positive query ID. Repeat for several.",
    )
    parser.add_argument("--max-reads", type=int, help="Maximum previewed IDs per label (default 8)")
    parser.add_argument("--max-spans", type=int, help="Maximum spans per ID (default 400)")
    parser.add_argument(
        "--references",
        type=Path,
        help="TSV mapping panel labels and clades to reference assembly FASTAs",
    )
    parser.add_argument(
        "--support", type=Path, help="Optional explorer_support.zip from the saved screen"
    )
    parser.add_argument(
        "--panel-loci",
        type=Path,
        help="Optional species_kmer_panel.loci.zip from the matching build",
    )
    parser.add_argument("--title", default="", help="Study name, up to 160 characters")
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    try:
        build(**vars(args))
    except (
        OSError,
        ValueError,
        KeyError,
        TypeError,
        csv.Error,
        zipfile.BadZipFile,
        EOFError,
    ) as exc:
        parser.error(f"Could not build the explorer. {exc}")


if __name__ == "__main__":
    main()
