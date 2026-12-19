"""Compare the new default matcher with the locked reports on the same mock FASTQ."""

from __future__ import annotations

import csv
import gzip
import hashlib
import io
import json
import logging
import re
import sys
from functools import partial
from pathlib import Path

from compare import CONFIDENCES, classifier_report
from inputs import HERE, expectations
from outcomes import classifiers, reports, score
from screen import classify, perseus
from support import digest, execute, records, stage, table

from kmersutra import rescore, review
from kmersutra.call_consolidation import is_reportable_species_call
from kmersutra.thresholds import apply_species_call_preset, call_species_presence

LOG = logging.getLogger("paper")
OUTPUTS = ["by_sample.tsv", "support.tsv", "audit.json", "evidence.tsv", "calls.tsv"]
KS_FILES = [
    rescore.EVIDENCE,
    rescore.CALLS,
    "screen_reads.log",
    "profile_timing.tsv",
    "screen.command.json",
]


def count_input(*, path: Path, total: int) -> int:
    """Check the original four-line FASTQ independently of classifier outputs.

    Args:
        path: Gzipped single-end FASTQ.
        total: Locked number of records in the public run or depth subset.

    Returns:
        Base total to reconcile with the parent classifications.
    """
    n = bases = 0
    with gzip.open(path, "rb") as data:
        while header := data.readline():
            seq = data.readline().rstrip(b"\r\n")
            comment = data.readline()
            quality = data.readline().rstrip(b"\r\n")
            if not (
                header.startswith(b"@")
                and comment.startswith(b"+")
                and seq
                and len(seq) == len(quality)
            ):
                raise ValueError(f"Invalid FASTQ at record {n + 1}")
            n += 1
            bases += len(seq)
    if n != total or not n:
        raise ValueError(f"FASTQ has {n} records, expected {total}")
    return bases


def ks(*, folder: Path, run: dict, plan: dict) -> None:
    """Run the candidate from this checkout without forcing a matcher.

    Args:
        folder: Managed output folder.
        run: Sample and single-end FASTQ.
        plan: Frozen panel and CPU settings.

    Returns:
        None. Downstream checks require evidence of automatic acceleration.
    """
    execute(
        argv=[
            sys.executable,
            "-I",
            HERE / "candidate.py",
            "--input",
            run["path"],
            "--input_format",
            "fastq",
            "--out_dir",
            folder,
            "--sample_id",
            run["sample"],
            "--panel",
            plan["panel"],
            "--screen_mode",
            "flat",
            "--screen_preset",
            "exact",
            "--max_mismatches",
            0,
            "--call_preset",
            "lineage_aware",
            "--same_genus_reportable_min_fraction",
            "0.05",
            "--consolidate_species_calls",
            "--no_read_level_hits",
            "--threads",
            plan["threads"],
            "--chunk_size",
            10000,
            "--decompressor",
            "auto",
            "--profile",
            "--verbose",
        ],
        folder=folder,
        name="screen",
    )


def signature(*, rows: list[dict]) -> str:
    """Fingerprint the seven per-label counts independent of table order.

    Args:
        rows: Complete species evidence, including rows with no hits.

    Returns:
        SHA-256 of sorted label, clade and count vectors.
    """
    values = sorted(
        [r["species_name"], r["clade"], *(int(r[k]) for k in rescore.COUNTS)] for r in rows
    )
    return hashlib.sha256(json.dumps(values, separators=(",", ":")).encode()).hexdigest()


def checked_screen(*, folder: Path, run: dict, plan: dict, inventory: list[dict]) -> tuple:
    """Reconcile counts and final reports before interpreting any labels.

    Args:
        folder: Completed KmerSutra output.
        run: Sample and expected read count.
        plan: Current panel design and expected label count.
        inventory: Assemblies in the shared database.

    Returns:
        Rule-specific sets, exact evidence and an agreement record. The expanded Zymo
        screen can have several rows for a species under different clades. Preserve
        those rows in native calls and count each biological species once afterwards.
    """
    log = (folder / "screen_reads.log").read_text()
    end = re.findall(r"Screened (\d+) records and retained (\d+) hits", log)
    if (
        "Using exact prefix filter with full marker verification" not in log
        or len(end) != 1
        or int(end[0][0]) != run["reads"]
    ):
        raise ValueError("Default acceleration or full record count could not be verified")
    study = plan["study"]
    sample = run["sample"]
    rows = list(records(path=folder / rescore.EVIDENCE))
    actual = list(records(path=folder / rescore.CALLS))
    if len(rows) != plan["labels"] or any(r["sample_id"] != sample for r in rows + actual):
        raise ValueError(f"Wrong sample or label count in {folder}")
    # Validate each (species, clade) independently without changing any input to calling.
    checked = [dict(r, species_name=json.dumps([r["species_name"], r["clade"]])) for r in rows]
    stream = io.StringIO()
    writer = csv.DictWriter(stream, fieldnames=list(checked[0]), delimiter="\t")
    writer.writeheader()
    writer.writerows(checked)
    rescore._evidence(data=stream.getvalue().encode())
    if any(int(r["n_fuzzy_hits"]) for r in rows):
        raise ValueError("Unexpected fuzzy evidence")
    fingerprint = signature(rows=rows)
    if study == "atcc":
        expected = {r["sample_id"]: r["sha256"] for r in records(path=HERE / "atcc_evidence.tsv")}
        if fingerprint != expected[sample]:
            raise ValueError(
                f"{sample} evidence differs from the original seven counts per species"
            )
    else:
        keys, hits = (4037004, 83291640) if study == "zymo-expanded" else (1066626, 68408157)
        if int(end[0][1]) != hits or f" {keys} unique panel k-mer keys" not in log:
            raise ValueError(
                "Zymo key or hit totals differ. Check the original panel before scoring."
            )
    mapping = {r["label"]: r["species"] for r in inventory}
    # Some historical panels call the species itself a label as well as
    # emitting assembly-specific names. Never infer membership by splitting a name.
    if study == "zymo-labels":
        for item in inventory:
            mapping.setdefault(item["species"], item["species"])
    names = {r["species_name"] for r in rows}
    if not names <= mapping.keys():
        raise ValueError(f"Unknown panel labels {sorted(names - mapping.keys())[:5]}")
    aliases = {name: mapping[name] for name in names}
    if study == "zymo-labels":
        old = {
            r["species_name"]: r["zymo_species_name"]
            for r in records(path=HERE / "zymo_labels.tsv")
        }
        if aliases != old:
            raise ValueError("Zymo label-to-species mapping differs from the supplement")
    block = rescore.Sample(name=sample, evidence=rows)
    choices = {}
    for profile in review.profiles():
        _, decisions = rescore.evaluate(sample=block, profile=profile)
        if profile["name"] == "lineage_aware":
            fields = ("species_name", "clade", "call", "report_layer")
            if sorted(tuple(r[k] for k in fields) for r in decisions) != sorted(
                tuple(r[k] for k in fields) for r in actual
            ):
                raise ValueError("Reconstructed primary decisions differ from native calls")
        choices["KmerSutra", profile["name"]] = {
            aliases[r["species_name"]]
            for r in decisions
            if r["report_layer"] == "reportable_species"
        }
    if len(names) == len(rows):
        audited = reports(sample=block, aliases=aliases)
        if any(audited[key] != value for key, value in choices.items()):
            raise ValueError("Disagreement in rule reconstruction")
        choices.update(audited)
    else:
        LOG.warning(
            "Several clades have the same species name. Retaining native rows "
            "and counting organisms once. Omitting the separate genus review."
        )
    if study.startswith("zymo"):
        for value in (0.0, 0.25, 0.5) if study == "zymo-expanded" else (0.001, 0.05, 0.1):
            settings = apply_species_call_preset(preset_name="raw_ont_sensitive")
            if study == "zymo-expanded":
                _, decisions = rescore.evaluate(
                    sample=block,
                    profile=dict(
                        name="historical", same_genus_reportable_min_fraction=value, **settings
                    ),
                )
                selected = {
                    r["species_name"]
                    for r in decisions
                    if r["report_layer"] == "reportable_species"
                }
                rule = f"historical_genus_{value}"
            else:
                settings["min_mixed_species_fraction"] = value
                original = call_species_presence(evidence_records=rows, **settings)
                selected = {
                    r["species_name"]
                    for r in original
                    if is_reportable_species_call(call=r["call"])
                }
                rule = f"historical_mixed_{value}"
            choices["KmerSutra", rule] = {aliases[n] for n in selected}
    return (
        choices,
        rows,
        dict(
            count_sha256=fingerprint,
            labels=len(rows),
            distinct_names=len(names),
            hits=int(end[0][1]),
            control="seven_counts" if study == "atcc" else "keys_hits_labels",
        ),
    )


def native(*, root: Path, work: Path, run: dict, threads: int, ids: dict) -> tuple:
    """Run the matched classifiers and reconcile every Perseus decision.

    Args:
        root: Root with verified k2, ku and ete indexes.
        work: Isolated sample workspace.
        run: Original input path and checked read and base totals.
        threads: Application thread budget.
        ids: All shared species IDs mapped to biological names.

    Returns:
        Direct counts, the mutually exclusive rank audit and elapsed tool times.
    """
    reports_by_setting = {}
    times = {}
    for setting in ("ku", *CONFIDENCES):
        key = "ku" if setting == "ku" else "k2_" + setting
        folder = work / key
        name = "krakenuniq" if setting == "ku" else "kraken2"
        files = ["report.tsv", name + ".command.json"]
        if setting == "0.00":
            files.append("parent.kraken.gz")
        stage(
            folder=folder,
            outputs=files,
            action=partial(
                classify,
                root=root,
                folder=folder,
                reads=Path(run["path"]),
                setting=setting,
                threads=threads,
            ),
        )
        counts, distinct = classifier_report(
            path=folder / "report.tsv", unique=setting == "ku", ids=set(ids), total=run["reads"]
        )
        reports_by_setting[setting] = counts
        if setting == "ku":
            unique = distinct
        times[key] = json.loads((folder / (name + ".command.json")).read_text())["seconds"]
    refined, ranks = perseus(
        root=root,
        work=work,
        ids=set(ids),
        run=run,
        threads=threads,
        parent=reports_by_setting["0.00"],
    )
    for label in ("extract", "filter"):
        times["perseus_" + label] = sum(
            json.loads(p.read_text())["seconds"]
            for p in (work / "perseus").glob(f"part_*/{label}.command.json")
        )
    support = [
        dict(
            taxid=tid,
            species=name,
            **{"k2_conf" + c.replace(".", ""): reports_by_setting[c][tid] for c in CONFIDENCES},
            krakenuniq_reads=reports_by_setting["ku"][tid],
            krakenuniq_distinct=unique[tid],
            perseus_species_reads=refined[tid],
        )
        for tid, name in sorted(ids.items())
    ]
    return support, ranks, times


def analyse(*, root: Path, run: dict, plan: dict) -> None:
    """Resume a sample, preserving all verified classifier and inference blocks.

    Args:
        root: Dedicated study directory.
        run: Frozen sample definition.
        plan: Full immutable comparison.

    Returns:
        None. Publishes summaries only after all input and output checks succeed.
    """
    sample = run["sample"]
    work = root / sample
    reads = Path(run["path"])
    if digest(path=reads) != run["sha256"]:
        raise ValueError(f"Read archive changed for {sample}")
    stage(
        folder=work / "ks",
        outputs=KS_FILES,
        action=partial(ks, folder=work / "ks", run=run, plan=plan),
    )
    inventory = list(records(path=root / "shared/inventory.tsv"))
    ids = {r["taxid"]: r["species"] for r in inventory}
    choices, rows, audit = checked_screen(
        folder=work / "ks", run=run, plan=plan, inventory=inventory
    )
    support, ranks, times = native(root=root, work=work, run=run, threads=plan["threads"], ids=ids)
    choices.update(classifiers(support=support))
    expected = expectations(study=plan["study"])
    if not expected <= set(ids.values()):
        raise ValueError("Expected organism absent from the reference database")
    if (
        digest(path=reads) != run["sha256"]
        or digest(path=Path(plan["panel"])) != plan["panel_sha256"]
    ):
        raise ValueError("Study input changed during screening")
    group = sample.split("_seed_")[0] if plan["study"] == "atcc" else plan["study"]
    summary = score(group=group, sample_id=sample, expected=expected, calls=choices)
    times["kmersutra"] = json.loads((work / "ks/screen.command.json").read_text())["seconds"]
    audit.update(
        sample=sample,
        reads=run["reads"],
        bases=run["bases"],
        ranks=ranks,
        seconds=times,
        plan=digest(path=root / "plan.json"),
    )
    stage(
        folder=work / "checked",
        outputs=OUTPUTS,
        action=partial(
            save,
            folder=work / "checked",
            rows=rows,
            decisions=list(records(path=work / "ks" / rescore.CALLS)),
            summary=summary,
            support=support,
            audit=audit,
        ),
    )


def save(
    *, folder: Path, rows: list, decisions: list, summary: list, support: list, audit: dict
) -> None:
    """Store the small auditable tables separately from any per-read data.

    Args:
        folder: New managed result directory.
        rows: Full exact evidence.
        decisions: Original reporting decisions.
        summary: Counts per method and rule.
        support: Direct classifier counts and distinct estimates.
        audit: Run identity, elapsed times and Perseus rank totals.

    Returns:
        None. No reads or read identifiers are exported.
    """
    for name, data in (
        ("by_sample", summary),
        ("support", support),
        ("evidence", rows),
        ("calls", decisions),
    ):
        table(path=folder / (name + ".tsv"), rows=data)
    (folder / "audit.json").write_text(json.dumps(audit, sort_keys=True, indent=2) + "\n")
