"""Execute four methods on the same input bytes with resumable Perseus batches."""

from __future__ import annotations

import gzip
import hashlib
import json
import os
import shutil
import sys
from collections import Counter
from functools import partial
from itertools import islice
from pathlib import Path

from compare import CONFIDENCES, classifier_report, kmer_calls, raw_record, refinement
from panel import DUMMY, PANEL
from support import HERE, LOG, Row, digest, execute, stage

BATCH = 100_000


def screen(*, root: Path, folder: Path, reads: Path, sample: str, threads: int) -> None:
    """Apply the unchanged primary KmerSutra workflow to a full FASTQ.

    Args:
        root: Locked study directory.
        folder: Per-run KmerSutra directory.
        reads: Verified compressed FASTQ.
        sample: Accession or synthetic label.
        threads: Worker count.

    Returns:
        None. Both the underlying evidence and final calls remain available.
    """
    execute(
        argv=[
            "kmersutra-screen",
            "--input",
            reads,
            "--input_format",
            "fastq",
            "--out_dir",
            folder,
            "--sample_id",
            sample,
            "--screen_mode",
            "flat",
            "--panel",
            root / "ks" / PANEL,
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
            threads,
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


def classify(*, root: Path, folder: Path, reads: Path, setting: str, threads: int) -> None:
    """Create a native report and retain the exact Kraken2 parent classifications.

    Args:
        root: Database root.
        folder: Unique step output directory.
        reads: Verified single-end input.
        setting: Kraken2 confidence string, or ku for KrakenUniq.
        threads: Worker count.

    Returns:
        None. Only zero-confidence Kraken2 data are passed to Perseus.
    """
    report = folder / "report.tsv"
    if setting == "ku":
        execute(
            argv=[
                "krakenuniq",
                "--db",
                root / "ku",
                "--threads",
                threads,
                "--report-file",
                report,
                "--output",
                "off",
                reads,
            ],
            folder=folder,
            name="krakenuniq",
        )
        return
    raw = folder / "parent.kraken"
    keep = setting == "0.00"
    execute(
        argv=[
            "kraken2",
            "--db",
            root / "k2",
            "--threads",
            threads,
            "--confidence",
            setting,
            "--gzip-compressed",
            "--use-names",
            "--report",
            report,
            "--output",
            raw if keep else os.devnull,
            reads,
        ],
        folder=folder,
        name="kraken2",
    )
    if keep:
        with (
            raw.open("rb") as handle,
            gzip.open(folder / "parent.kraken.gz", "wb", compresslevel=1) as out,
        ):
            shutil.copyfileobj(handle, out, length=1024 * 1024)
        raw.unlink()


def infer(
    *,
    root: Path,
    folder: Path,
    lines: list[str],
    expected: dict,
    ids: set[str],
    threads: int,
    fingerprint: str,
) -> None:
    """Run the locked model once, retaining decisions and deleting scratch tensors.

    Args:
        root: Study root with the shared taxonomy.
        folder: Private directory for this block of reads.
        lines: Original five-field Kraken2 lines.
        expected: Input identifiers, parent taxids and lengths.
        ids: Allowed species IDs.
        threads: CPU allocation.
        fingerprint: SHA-256 of the input block.

    Returns:
        None. Reconciled counts, ranks and command metadata are retained.
    """
    raw, shards, filtered = folder / "raw.txt", folder / "shards", folder / "filtered.tsv"
    raw.write_text("".join(lines))
    execute(
        argv=[
            sys.executable,
            HERE / "features.py",
            "--raw",
            raw,
            "--out",
            shards,
            "--db",
            root / "ete",
            "--threads",
            min(threads, 5),
        ],
        name="extract",
        folder=folder,
    )
    execute(
        argv=[
            "perseus",
            "filter",
            shards,
            raw,
            filtered,
            root / "ete",
            "--num-workers",
            0,
            "--cpu-float32",
            "--seed",
            667,
        ],
        name="filter",
        folder=folder,
    )
    counts, ranks = refinement(path=filtered, expected=expected, ids=ids)
    with (
        filtered.open("rb") as source,
        gzip.open(folder / "decisions.tsv.gz", "wb", compresslevel=1) as target,
    ):
        shutil.copyfileobj(source, target)
    (folder / "counts.json").write_text(
        json.dumps({"sha256": fingerprint, "counts": counts, "ranks": ranks}, sort_keys=True) + "\n"
    )
    shutil.rmtree(shards)
    raw.unlink()
    filtered.unlink()


def perseus(
    *, root: Path, work: Path, ids: set[str], run: Row, threads: int, parent: Counter
) -> tuple:
    """Process bounded batches, matching every prediction back to its parent.

    Args:
        root: Study root.
        work: Sample-specific directory.
        ids: Known species taxids.
        run: Locked read and base totals.
        threads: Available cores.
        parent: Direct counts from the native zero-confidence report.

    Returns:
        Combined species and rank counts, including reads without a species assignment.
    """
    ranked, observed, counts = Counter(), Counter(), Counter()
    total = bases = 0
    with gzip.open(work / "k2_0.00" / "parent.kraken.gz", "rt") as handle:
        while lines := list(islice(handle, BATCH)):
            folder = work / "perseus" / f"part_{total // BATCH:05d}"
            expected = {}
            sha = hashlib.sha256()
            for line in lines:
                sha.update(line.encode())
                name, taxid, length = raw_record(line=line)
                if name in expected:
                    raise ValueError(f"Duplicate read {name} in {folder}")
                expected[name] = (taxid, length)
                if taxid in ids:
                    observed[taxid] += 1
                bases += length
            total += len(lines)
            stage(
                folder=folder,
                outputs=["counts.json", "decisions.tsv.gz"],
                action=partial(
                    infer,
                    root=root,
                    folder=folder,
                    lines=lines,
                    expected=expected,
                    ids=ids,
                    threads=threads,
                    fingerprint=sha.hexdigest(),
                ),
            )
            data = json.loads((folder / "counts.json").read_text())
            if data["sha256"] != sha.hexdigest():
                raise ValueError("Kraken2 parent changed across a restart")
            counts.update(data["counts"])
            ranked.update(data["ranks"])
            LOG.info(
                "%s • Perseus accounted for %d of %s reads", run["sample"], total, run["reads"]
            )
    if (
        total != int(run["reads"])
        or bases != int(run["bases"])
        or sum(ranked.values()) != total
        or observed != parent
    ):
        raise ValueError("Read count, length sum, or parent species assignments disagree")
    return counts, ranked


def analyse(*, root: Path, refs: list[Row], run: Row, threads: int) -> None:
    """Execute or resume one benchmark without selecting any settings from truth.

    Args:
        root: Locked work directory.
        refs: All candidate taxa.
        run: One study row.
        threads: Allocated cores.

    Returns:
        None. Compact evidence is written only after all read counts agree.
    """
    sample = run["sample"]
    work = root / sample
    total = int(run["reads"])
    reads = root / "inputs" / (sample + ".fastq.gz")
    if sample != DUMMY and (
        reads.stat().st_size != int(run["bytes"])
        or digest(path=reads, algorithm="md5") != run["md5"]
    ):
        raise ValueError(f"Read file changed for {sample}. Check the input archive.")
    ids = {r["taxid"] for r in refs}
    for setting in ["ku", *CONFIDENCES]:
        folder = work / ("ku" if setting == "ku" else "k2_" + setting)
        files = ["report.tsv"]
        if setting == "0.00":
            files.append("parent.kraken.gz")
        stage(
            folder=folder,
            outputs=files,
            action=partial(
                classify, root=root, folder=folder, reads=reads, setting=setting, threads=threads
            ),
        )
    ku, distinct = classifier_report(
        path=work / "ku" / "report.tsv", unique=True, ids=ids, total=total
    )
    k2 = {
        c: classifier_report(
            path=work / ("k2_" + c) / "report.tsv", unique=False, ids=ids, total=total
        )[0]
        for c in CONFIDENCES
    }
    refined, ranks = perseus(
        root=root, work=work, ids=ids, run=run, threads=threads, parent=k2["0.00"]
    )
    stage(
        folder=work / "ks",
        outputs=[
            "species_detection_calls.tsv",
            "sample_species_kmer_evidence.tsv",
            "screen_reads.log",
        ],
        action=partial(
            screen, root=root, folder=work / "ks", reads=reads, sample=sample, threads=threads
        ),
    )
    evidence, calls = kmer_calls(folder=work / "ks", refs=refs, sample=sample, total=total)
    data = {
        "evidence": evidence,
        "calls": calls,
        "ku": ku,
        "distinct": distinct,
        "k2": k2,
        "refined": refined,
        "ranks": ranks,
        "reads": total,
        "bases": int(run["bases"]),
        "plan": digest(path=root / "plan.json"),
    }
    stage(
        folder=work / "checked",
        outputs=["data.json"],
        action=partial(save_checked, path=work / "checked" / "data.json", data=data),
    )


def save_checked(*, path: Path, data: dict) -> None:
    """Serialise reconciled per-sample evidence in a stable order.

    Args:
        path: Private results file.
        data: Read, species and preset records.

    Returns:
        None. JSON retains zero counts without filling in missing methods.
    """
    path.write_text(json.dumps(data, sort_keys=True, indent=2) + "\n")
