"""Count sample–species pairs under fixed reporting rules, without fitting a model."""

from __future__ import annotations

import logging
from collections import defaultdict
from pathlib import Path

from compare import CONFIDENCES, DISTINCT_LIMITS, PRIMARY, READ_LIMITS
from support import table

from kmersutra import rescore, review

LOG = logging.getLogger("paper")
READ_COLUMNS = (
    "k2_conf000",
    "k2_conf020",
    "k2_conf050",
    "krakenuniq_reads",
    "krakenuniq_distinct",
    "perseus_species_reads",
)


def classifiers(*, support: list[dict]) -> dict[tuple[str, str], set[str]]:
    """Evaluate the original independent comparison grid.

    Args:
        support: One row of direct counts per biological species. No truth columns used.

    Returns:
        Reported species by classifier and setting. Zero-count rows are retained in the input.
    """
    if not support or len({r["species"] for r in support}) != len(support):
        raise ValueError("Classifier evidence must have one row per species")
    counts = {r["species"]: {k: int(r[k]) for k in READ_COLUMNS} for r in support}
    if any(min(values.values()) < 0 for values in counts.values()):
        raise ValueError("Negative support")
    results = {}
    for n in READ_LIMITS:
        for c in CONFIDENCES:
            key = "k2_conf" + c.replace(".", "")
            results["Kraken2", f"confidence={c} reads>={n}"] = {
                s for s, row in counts.items() if row[key] >= n
            }
        for d in DISTINCT_LIMITS:
            results["KrakenUniq", f"reads>={n} distinct>={d}"] = {
                s
                for s, row in counts.items()
                if row["krakenuniq_reads"] >= n and row["krakenuniq_distinct"] >= d
            }
        results["Perseus", f"parent=0.00 reads>={n}"] = {
            s for s, row in counts.items() if row["perseus_species_reads"] >= n
        }
    return results


def reports(*, sample: rescore.Sample, aliases: dict[str, str] | None = None) -> dict:
    """Apply controls on the original label scale and collapse names afterwards.

    Args:
        sample: One full exact screen including zero-hit labels.
        aliases: Explicit mapping of *all* panel labels to biological species, or identity.

    Returns:
        Species sets by rule. Withholding a genus is undefined for competing assembly labels.
    """
    names = {row["species_name"] for row in sample.evidence}
    mapping = aliases if aliases is not None else {s: s for s in names}
    if names != mapping.keys() or not all(mapping.values()):
        raise ValueError("Unmapped labels or wrong panel for this screen")
    choices, _, _ = review.decisions(sample=sample)
    if len(set(mapping.values())) < len(names):
        choices.pop(review.CANDIDATE)
    return {("KmerSutra", rule): {mapping[n] for n in values} for rule, values in choices.items()}


def score(
    *,
    group: str,
    sample_id: str,
    expected: set[str] | None,
    calls: dict[tuple[str, str], set[str]],
    missing: bool = False,
) -> list[dict]:
    """Keep negative, missing and unassessed samples distinct.

    Args:
        group: Study stratum. Depths, label panels and libraries stay separate.
        sample_id: Public run or private study pseudonym.
        expected: Reference species, an empty control set or None for unknown truth.
        calls: Complete method and setting sets on a common species scale.
        missing: True only for planned positives with missing original screens.

    Returns:
        Descriptive counts. PCR extras mean unconfirmed names and never false positives.
    """
    if missing and (not expected or any(calls.values())):
        raise ValueError("Only unreported planned positives may be marked missing")
    result = []
    archived = calls.get(("KmerSutra", "archived"))
    assess_change = expected is not None and archived is not None and not missing
    for (method, rule), seen in calls.items():
        known = expected is not None
        targets = expected or set()
        assessed = known and not missing
        result.append(
            dict(
                group=group,
                sample_id=sample_id,
                method=method,
                rule=rule,
                reference_rule=int(PRIMARY.get(method) == rule),
                status="missing" if missing else ("unassessed" if not known else "complete"),
                expected=len(targets) if known else "",
                recovered=len(targets & seen) if known else "",
                lost_vs_archive=len((targets & archived) - seen) if assess_change else "",
                gained_vs_archive=len((targets & seen) - archived) if assess_change else "",
                reported=len(seen) if not missing else "",
                additional=len(seen - targets) if assessed else "",
                all_expected=int(targets <= seen) if targets else "",
                exact_set=int(targets == seen) if assessed and group != "pcr" else "",
                extra_in_target_genus=sum(s.startswith("Plasmodium ") for s in seen - targets)
                if group == "pcr" and assessed
                else "",
            )
        )
    return result


def summarise(*, rows: list[dict]) -> list[dict]:
    """Aggregate each comparison without inflating denominators with repeated screens.

    Args:
        rows: Per-sample decisions from score.

    Returns:
        Descriptive sums with separate counts for the denominators of extras and recovery.
    """
    groups = defaultdict(list)
    for row in rows:
        groups[row["group"], row["method"], row["rule"]].append(row)
    summary = []
    for (group, method, rule), values in sorted(groups.items()):
        if len({v["sample_id"] for v in values}) != len(values):
            raise ValueError(f"Duplicate sample in {group} {method} {rule}")
        info = dict(
            group=group,
            method=method,
            rule=rule,
            records=len(values),
            completed_scored=sum(v["status"] == "complete" for v in values),
            missing=sum(v["status"] == "missing" for v in values),
            unassessed=sum(v["status"] == "unassessed" for v in values),
        )
        for key in (
            "expected",
            "recovered",
            "lost_vs_archive",
            "gained_vs_archive",
            "additional",
            "all_expected",
            "exact_set",
            "extra_in_target_genus",
        ):
            numbers = [int(v[key]) for v in values if v[key] != ""]
            info[key] = sum(numbers) if numbers else ""
        summary.append(info)
    return summary


def publish(*, dest: Path, rows: list[dict]) -> None:
    """Write fixed comparisons separately from the full reporting grid.

    Args:
        dest: New or managed results directory.
        rows: All comparisons, with the v7 reference rules flagged.

    Returns:
        None. Writes three TSVs. The reference slice excludes exploratory rule changes.
    """
    if not rows:
        raise ValueError("Empty comparison")
    summary = summarise(rows=rows)
    table(path=dest / "by_sample.tsv", rows=rows)
    table(path=dest / "summary.tsv", rows=summary)
    table(
        path=dest / "reference.tsv",
        rows=[r for r in summary if PRIMARY.get(r["method"]) == r["rule"]],
    )
    LOG.info("Saved %d group and rule summaries under %s", len(summary), dest)
