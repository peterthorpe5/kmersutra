"""Build a standalone, offline comparison from the archived public benchmark tables."""

from __future__ import annotations

import argparse
import csv
import hashlib
import logging
from pathlib import Path

from kmersutra.reporting import report_page, table_fragment

LOGGER = logging.getLogger(__name__)
DEFAULT_INPUT = Path(__file__).resolve().parents[1] / "benchmarks" / "public"


def load_tables(*, directory: Path) -> dict[str, list[dict[str, str]]]:
    """Verify archived checksums and load tables with unique file names.

    Args:
        directory: Directory holding checksums.tsv and the two accession directories.

    Returns:
        Table rows indexed by the short file name without its extension.

    Raises:
        ValueError: For a changed file, malformed row, repeated name or unsafe path.
        OSError: When a required file cannot be read.
    """
    tables = {}
    root = directory.parent.resolve()
    with (directory / "checksums.tsv").open(encoding="utf-8", newline="") as stream:
        for record in csv.DictReader(stream, delimiter="\t"):
            path = (root / record["file"]).resolve()
            if not path.is_relative_to(root) or path.stem in tables:
                raise ValueError(f"Unsafe or duplicate entry in benchmark manifest: {path.name}")
            if hashlib.sha256(path.read_bytes()).hexdigest() != record["sha256"]:
                raise ValueError(f"Changed benchmark table: {path.name}")
            with path.open(encoding="utf-8", newline="") as source:
                rows = list(csv.DictReader(source, delimiter="\t"))
            if not rows or any(None in row or None in row.values() for row in rows):
                raise ValueError(f"Empty or malformed benchmark table: {path.name}")
            tables[path.stem] = rows
    return tables


def render_comparison(*, directory: Path) -> str:
    """Separate raw marker support, consolidated species and compatible labels.

    Args:
        directory: Folder with the original public evidence and provenance manifest.

    Returns:
        A complete offline HTML document for the two archived experiments.

    Raises:
        ValueError: If a primary comparison is missing or ambiguous.
        KeyError: If a required table or field is absent.
    """
    tables = load_tables(directory=directory)
    presets = tables["hifi_kmersutra"]
    primary = [r for r in presets if r["setting_context"] == "locked_primary"]
    expanded = tables["zymo_expanded"]
    counts = {r["n_reportable_expected_organisms"] for r in expanded}
    if len(primary) != 1 or len(counts) != 1:
        raise ValueError("Check the primary HiFi row and expanded-panel ONT counts")
    settings = [
        {
            "Reporting preset": r["call_preset"].replace("_", " "),
            "Analysis": "Primary" if r in primary else "Comparison",
            "Expected with matches": r["raw_expected_species_with_evidence"],
            "Expected reported": r["reportable_expected_species"],
            "Additional reported": r["reportable_additional_species"],
        }
        for r in sorted(presets, key=lambda row: row not in primary)
    ]
    thresholds = [
        {
            "Mixed support": r["minimum_mixed_species_support_fraction"],
            "Expected species": r["n_expected_organisms_reportable"],
            "Report rows": r["n_reportable_rows"],
            "Extra compatible labels": r["n_extra_compatible_reference_label_rows"],
            "Additional species": r["n_reportable_nonexpected_rows"],
        }
        for r in tables["zymo_thresholds"]
    ]
    sections = [
        (
            "HiFi · effect of reporting rules",
            "<p>SRR9328980 · ATCC MSA-1003. Each preset uses the same exact matches. "
            "The lineage-aware preset was specified in advance.</p>"
            + table_fragment(records=settings),
        ),
        (
            "ONT · alternative reference labels",
            "<p>ERR5396170 · ZymoBIOMICS D6300. Extra compatible labels belong to the same species. "
            "The threshold of 0.05 was selected on this sample. It does not validate strain identity.</p>"
            + table_fragment(records=thresholds),
        ),
        (
            "ONT · expanded panel",
            "<p>The same reads were screened against 682 genomes. These rows use a separate "
            "same-genus threshold. Multiple labels may represent one organism.</p>"
            + table_fragment(records=expanded),
        ),
        ("ONT · evidence by organism", table_fragment(records=tables["organism_evidence"])),
        (
            "HiFi · classifier comparisons",
            "<p>Check the support rule before comparing rows. Directly assigned reads and "
            "consolidated species calls measure different things. The archived Metabuli summary "
            "counts one more read than the public run and Kraken2.</p>"
            + table_fragment(records=tables["hifi_overview"]),
        ),
    ]
    row = primary[0]
    return report_page(
        title="Species calls in two public mock communities",
        guide="Archived results from two long-read datasets. Each community has a known composition. "
        "Compare the species with marker matches against those retained in the report.",
        metrics={
            "HiFi · expected with matches": f"{row['raw_expected_species_with_evidence']} of {row['expected_species_total']}",
            "HiFi · primary report": f"{row['reportable_expected_species']} of {row['expected_species_total']}",
            "ONT · expanded panel matches": f"{expanded[0]['n_expected_organisms_with_raw_evidence']} of {len(tables['zymo_expected'])}",
            "ONT · expanded panel report": f"{next(iter(counts))} of {len(tables['zymo_expected'])}",
        },
        sections=sections,
    )


def main(*, argv: list[str] | None = None) -> int:
    """Write the public comparison to the chosen output path.

    Args:
        argv: Optional command options. Defaults to the process arguments.

    Returns:
        Zero on success, or one if input validation or output writing fails.
    """
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, default=DEFAULT_INPUT)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args(argv)
    try:
        if args.output.suffix.lower() != ".html":
            raise ValueError("Expected an HTML output path")
        page = render_comparison(directory=args.input_dir)
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(page, encoding="utf-8")
    except (ValueError, KeyError, OSError, csv.Error) as exc:
        LOGGER.error("Cannot generate benchmark report. %s", exc)
        return 1
    LOGGER.info("Wrote %s", args.output)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
