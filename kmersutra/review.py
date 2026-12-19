"""Compare species reports on complete exact-match tables, without rerunning a screen."""

from __future__ import annotations

import json
import logging
import tempfile
from collections import Counter, defaultdict
from importlib.resources import files
from pathlib import Path

from kmersutra import __version__, rescore
from kmersutra.call_consolidation import is_reportable_species_call
from kmersutra.thresholds import apply_species_call_preset

LOG = logging.getLogger(__name__)
DESIGN = "ks-reporting-review-1"
CANDIDATE = "genus_review"
CONTROLS = (*rescore.PRESETS, "legacy")
RULES = (*CONTROLS, CANDIDATE, "marker_count", "initial", "length_control")
CHECKS = {
    "n_unique_kmers": "min_unique_kmers",
    "n_positive_sequences": "min_positive_sequences",
    "n_k_values_positive": "min_k_values_positive",
    "best_k": "min_best_k",
    "n_exact_hits": "min_exact_hits",
    "n_hits": "min_total_hits",
    "signal_confidence_score": "min_confidence_score",
}


def profiles() -> list[dict]:
    """Resolve control profiles and a common rule for single- and multi-length panels.

    Returns:
        Named native calling profiles using the same genus fraction as the benchmark.
    """
    controls = [
        {
            "name": name,
            "preset": name,
            rescore.GENUS: 0.05,
            **apply_species_call_preset(preset_name=name),
        }
        for name in CONTROLS
    ]
    controls.append(
        {**controls[1], "name": "length_control", "min_k_values_positive": 1, "min_best_k": 0}
    )
    return controls


def truth_sets(*, path: Path, samples: list[rescore.Sample]) -> dict[str, set[str]]:
    """Validate an optional exact-name answer key without changing any evidence.

    Args:
        path: Tab-separated sample_id and species_name columns, one expected pair
            per row. A single dash explicitly marks a known empty sample.
        samples: Complete unlabelled native samples. Unknown names are rejected.

    Returns:
        Expected names for every sample, including any explicit negative controls.
    """
    if path.stat().st_size > rescore.LIMIT:
        raise ValueError("Truth table exceeds the input limit")
    rows = rescore._parse(
        data=path.read_bytes(), label="truth", required=("sample_id", "species_name")
    )
    values: dict[str, set[str]] = defaultdict(set)
    for row in rows:
        sample, name = row["sample_id"], row["species_name"]
        if not name.strip() or name in values[sample]:
            raise ValueError(f"Empty or duplicate expected name for {sample}")
        values[sample].add(name)
    if set(values) != {s.name for s in samples}:
        raise ValueError("Truth must explicitly cover the same samples as the evidence")
    for sample in samples:
        expected = values[sample.name]
        if expected == {"-"}:
            expected.clear()
        elif "-" in expected or not expected.issubset({r["species_name"] for r in sample.evidence}):
            raise ValueError(f"Check unmatched names or mixed negative labels for {sample.name}")
    return dict(values)


def decisions(*, sample: rescore.Sample) -> tuple[dict[str, set[str]], list[dict], str]:
    """Trace reporting on an exact screen, retaining every row including zero evidence.

    Args:
        sample: One entire species panel, with optional archived validation records.

    Returns:
        Reported species by rule, detailed decisions, and the genus used for the
        perturbation. No reference labels enter a decision.
    """
    if any(int(row["n_fuzzy_hits"]) for row in sample.evidence):
        raise ValueError("Review needs exact-only evidence. Use rescore for mixed evidence.")
    options = profiles()
    outputs = {}
    for profile in options:
        _, calls = rescore.evaluate(sample=sample, profile=profile)
        outputs[profile["name"]] = {r["species_name"]: r for r in calls}
    base = outputs["lineage_aware"]
    local = outputs["conservative"]
    selected = {
        key: {n for n, r in values.items() if r["report_layer"] == "reportable_species"}
        for key, values in outputs.items()
    }
    eligible = {
        n for n, r in local.items() if is_reportable_species_call(call=r["pre_consolidation_call"])
    }
    leader = min(eligible, key=lambda n: (-int(base[n]["n_unique_kmers"]), n), default="")
    lead_genus = str(base[leader]["taxon_genus"]) if leader else ""
    top = int(base[leader]["n_unique_kmers"]) if leader else 0
    floor = max(
        options[0]["min_unique_kmers"],
        rescore.mixed_marker_floor(strongest=top, fraction=options[0][rescore.GLOBAL]),
    )
    selected["marker_count"] = {n for n, r in base.items() if int(r["n_unique_kmers"]) >= 20}
    selected["initial"] = eligible
    surviving = selected["conservative"]
    numbers = Counter(base[n]["taxon_genus"] for n in surviving)
    initial_numbers = Counter(base[n]["taxon_genus"] for n in eligible)
    selected[CANDIDATE] = {n for n in surviving if numbers[base[n]["taxon_genus"]] == 1}
    details = []
    for n, row in sorted(base.items()):
        failures = [
            f"{k}<{options[0][v]}" for k, v in CHECKS.items() if float(row[k]) < options[0][v]
        ]
        if bool(failures) == (n in eligible):
            raise ValueError(f"Initial criteria drifted for {n}")
        if int(row["n_unique_kmers"]) == 0:
            stage = "no_marker"
        elif failures:
            stage = "initial_criteria"
        elif row["pre_consolidation_call"] == "neighbour_lineage_evidence":
            stage = "sample_fraction"
        elif n not in selected["lineage_aware"]:
            stage = "same_genus"
        else:
            stage = "reported"
        group = row["taxon_genus"]
        review = n in surviving and n not in selected[CANDIDATE]
        flags = []
        if stage == "sample_fraction":
            flags.append("relative_cutoff")
        if n in eligible and initial_numbers[group] > 1:
            flags.append("multiple_candidates")
        if review:
            flags.append("multiple_survivors")
        if n in eligible and n not in surviving:
            flags.append("genus_demotion")
        details.append(
            {
                "sample_id": sample.name,
                "species_name": n,
                "taxid": row["taxid"],
                "genus_token": group,
                **{field: row[field] for field in rescore.COUNTS},
                "signal_score": row["signal_confidence_score"],
                "pre_consolidation_call": row["pre_consolidation_call"],
                "call": row["call"],
                "report_layer": row["report_layer"],
                "primary_stage": stage,
                "failed_checks": "|".join(failures),
                "sample_leader": leader,
                "leader_markers": top,
                "primary_marker_floor": floor,
                "same_genus_as_leader": int(bool(leader) and group == lead_genus),
                "conservative_reason": local[n]["consolidation_reason"],
                "genus_leader": local[n]["primary_species"],
                "initial_in_genus": initial_numbers[group],
                "survivors_in_genus": numbers[group],
                "review_flags": "|".join(flags),
                "experimental_withheld": int(review),
                **{rule: int(n in selected[rule]) for rule in RULES},
            }
        )
    return selected, details, lead_genus


def compare(*, sample: rescore.Sample, expected: set[str] | None) -> tuple[list[dict], list[dict]]:
    """Score fixed reporting alternatives and test dependence on unrelated evidence.

    Args:
        sample: One validated exact screen.
        expected: Accepted panel names or None when no truth is available.

    Returns:
        Summary records by rule and detailed species rows with separate truth fields.
    """
    selected, details, genus = decisions(sample=sample)
    retained = {r["species_name"] for r in details if r["genus_token"] != genus}
    testable = bool(genus and retained)
    reduced = {}
    if testable:
        subset = [r for r in sample.evidence if r["species_name"] in retained]
        reduced, _, _ = decisions(sample=rescore.Sample(name=sample.name, evidence=subset))
    rows = []
    for row in details:
        row["expected"] = "" if expected is None else int(row["species_name"] in expected)
    for key in RULES:
        called = selected[key]
        old = selected["conservative"]
        unchanged_context = called & retained
        added = reduced[key] - unchanged_context if testable else set()
        lost = unchanged_context - reduced[key] if testable else set()
        if key in (
            "conservative",
            CANDIDATE,
            "initial",
            "length_control",
            "marker_count",
            "legacy",
        ) and (added or lost):
            raise ValueError(f"Unrelated genus affected {key} in {sample.name}")
        rows.append(
            {
                "sample_id": sample.name,
                "rule": key,
                "panel_species": len(details),
                "reported": len(called),
                "expected": len(expected) if expected is not None else "",
                "recovered": len(called & expected) if expected is not None else "",
                "additional": len(called - expected) if expected is not None else "",
                "missed": len(expected - called) if expected is not None else "",
                "lost_expected_vs_conservative": len((old - called) & expected)
                if expected is not None
                else "",
                "gained_expected_vs_conservative": len((called - old) & expected)
                if expected is not None
                else "",
                "removed_extra_vs_conservative": len((old - called) - expected)
                if expected is not None
                else "",
                "added_extra_vs_conservative": len((called - old) - expected)
                if expected is not None
                else "",
                "withheld_for_review": len(old - called) if key == CANDIDATE else 0,
                "removed_genus": genus if testable else "",
                "other_genera_gained": len(added) if testable else "",
                "other_genera_lost": len(lost) if testable else "",
                "gained_names": "|".join(sorted(added)),
                "lost_names": "|".join(sorted(lost)),
            }
        )
    return rows, details


def render(*, summaries: list[dict], details: list[dict]) -> str:
    """Build an offline browser for saved comparisons without executable input rows.

    Args:
        summaries: One record per rule and library.
        details: Complete decision rows including absent panel members.

    Returns:
        Standalone HTML including the values and column keys.
    """
    fields = list(details[0])
    data = {
        "rules": RULES,
        "summary": summaries,
        "fields": fields,
        "values": [[r[k] for k in fields] for r in details],
    }
    payload = json.dumps(data, ensure_ascii=True, allow_nan=False, separators=(",", ":"))
    template = files("kmersutra").joinpath("review.html").read_text(encoding="utf-8")
    return template.replace("__DATA__", payload.replace("<", "\\u003c"))


def run(*, source: Path, output: Path, truth: Path | None = None) -> dict:
    """Review cached calls and publish the complete result atomically.

    Args:
        source: Native exact-match TSV, gzip TSV or original independent evidence ZIP.
        output: Fresh output directory.
        truth: Optional list of expected names for a native input.

    Returns:
        Verified provenance record, checksums and number of rows.
    """
    if output.exists() or output.is_symlink():
        raise FileExistsError(f"Choose a fresh output directory instead of {output}")
    inputs = {"evidence": source}
    if truth is not None:
        inputs["truth"] = truth
    hashes = {key: rescore._hash(path=value) for key, value in inputs.items()}
    samples, plan = rescore.load_source(source=source)
    if plan and truth is not None:
        raise ValueError("A benchmark archive supplies its own fixed truth")
    if sum(len(s.evidence) for s in samples) > rescore.MAX_ROWS:
        raise ValueError("Split the evidence by whole samples")
    labels = truth_sets(path=truth, samples=samples) if truth is not None else {}
    summaries, details = [], []
    for sample in samples:
        expected = labels.get(sample.name)
        if sample.expected is not None and sample.taxids:
            expected = {name for name, taxid in sample.taxids.items() if taxid in sample.expected}
        rows, records = compare(sample=sample, expected=expected)
        summaries.extend(rows)
        details.extend(records)
        LOG.info("Reviewed %s with %d panel species", sample.name, len(records))
    if any(hashes[k] != rescore._hash(path=v) for k, v in inputs.items()):
        raise ValueError("Input changed during review")
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=output.parent) as parent:
        tmp = Path(parent) / "ready"
        tmp.mkdir()
        rescore._write(dest=tmp / "summary.tsv", rows=summaries)
        rescore._write(dest=tmp / "decisions.tsv", rows=details)
        rescore._write(dest=tmp / "profiles.tsv", rows=profiles())
        (tmp / "index.html").write_text(
            render(summaries=summaries, details=details), encoding="utf-8"
        )
        audit = {
            "version": __version__,
            "design": DESIGN,
            "inputs": hashes,
            "plan_sha256": plan,
            "samples": len(samples),
            "species_rows": len(details),
            "rules": list(RULES),
            "archived_control_sets_checked": len(samples) * 3 if plan else 0,
            "raw_reads_processed": 0,
            "labels_used_for_calling": False,
            "standalone_panel_completeness_verified": False,
            "sha256": {p.name: rescore._hash(path=p) for p in sorted(tmp.iterdir())},
        }
        (tmp / "audit.json").write_text(
            json.dumps(audit, indent=2, sort_keys=True) + "\n", encoding="utf-8"
        )
        if output.exists() or output.is_symlink():
            raise FileExistsError(f"Output now exists at {output}")
        tmp.rename(output)
    LOG.info("Saved report and tables in %s", output)
    return audit
