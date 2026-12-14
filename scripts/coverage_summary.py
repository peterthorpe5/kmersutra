"""Check unrounded line and combined coverage and render a portable badge."""

from __future__ import annotations

import argparse
import json
import logging
from pathlib import Path

LOGGER = logging.getLogger(__name__)
MINIMUM_PERCENT = 95


def read_counts(*, report: Path) -> dict[str, tuple[int, int]]:
    """Validate the coverage.py branch report and extract the raw counts.

    Args:
        report: Coverage JSON from the installed package test suite.

    Returns:
        Covered and total counts for statements, branches and their sum.

    Raises:
        ValueError: If a required count is missing, invalid or inconsistent.
        OSError: If the report cannot be read.
    """
    data = json.loads(report.read_text(encoding="utf-8"))
    totals = data.get("totals") if isinstance(data, dict) else None
    if not isinstance(totals, dict):
        raise ValueError("Coverage report has no totals")
    counts = {}
    for label, key, denominator in (
        ("Lines", "covered_lines", "num_statements"),
        ("Branches", "covered_branches", "num_branches"),
    ):
        covered, total = totals.get(key), totals.get(denominator)
        if (
            type(covered) is not int
            or type(total) is not int
            or total <= 0
            or not 0 <= covered <= total
        ):
            raise ValueError(f"Invalid {label.lower()} counts in {report}. Enable branch coverage.")
        counts[label] = covered, total
    counts["Combined"] = (sum(c for c, _ in counts.values()), sum(n for _, n in counts.values()))
    return counts


def write_badge(*, path: Path, covered: int, total: int) -> None:
    """Write a small accessible SVG showing measured combined coverage.

    Args:
        path: Output file, including the .svg suffix.
        covered: Number of executed statements and branches.
        total: Total number of statements and branches.

    Returns:
        None.

    Raises:
        ValueError: If either count is invalid.
        OSError: If the destination is not writable.
    """
    if total <= 0 or not 0 <= covered <= total:
        raise ValueError("Coverage counts are out of range")
    percent = f"{covered / total:.2%}"
    colour = "#007568" if 100 * covered > MINIMUM_PERCENT * total else "#a23922"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        '<svg xmlns="http://www.w3.org/2000/svg" width="186" height="22" role="img" '
        f'aria-label="Lines and branches covered: {percent}">\n'
        f"  <title>Lines and branches covered: {percent}</title>\n"
        '  <rect width="186" height="22" rx="4" fill="#294254"/>\n'
        f'  <path fill="{colour}" d="M125 0h57q4 0 4 4v14q0 4-4 4h-57Z"/>\n'
        '  <g fill="white" font-family="Verdana,DejaVu Sans,sans-serif" font-size="11" '
        'text-anchor="middle">\n'
        '    <text x="62" y="15">lines + branches</text>\n'
        f'    <text x="155" y="15">{percent}</text>\n'
        "  </g>\n</svg>\n",
        encoding="utf-8",
    )


def main(*, argv: list[str] | None = None) -> int:
    """Check coverage and print a Markdown table suitable for GitHub Actions.

    Args:
        argv: Optional argument list for testing. Defaults to the command line.

    Returns:
        Zero for a passing report, one for insufficient coverage or two for invalid input.
    """
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--report", type=Path, required=True)
    parser.add_argument("--badge", type=Path)
    args = parser.parse_args(argv)
    try:
        counts = read_counts(report=args.report)
        if args.badge:
            covered, total = counts["Combined"]
            write_badge(path=args.badge, covered=covered, total=total)
    except (OSError, ValueError) as error:
        LOGGER.error("Cannot prepare coverage results. %s", error)
        return 2
    print("### KmerSutra package coverage including CLI\n")
    print("| Metric | Covered | Total | Coverage |\n| --- | ---: | ---: | ---: |")
    for label, (covered, total) in counts.items():
        print(f"| {label} | {covered:,} | {total:,} | {covered / total:.2%} |")
    for label in ("Lines", "Combined"):
        covered, total = counts[label]
        if covered * 100 <= total * MINIMUM_PERCENT:
            LOGGER.error("%s coverage must be above %d%%", label, MINIMUM_PERCENT)
            return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
