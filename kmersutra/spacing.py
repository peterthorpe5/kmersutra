"""Audit and thin a completed panel using actual source intervals."""

from __future__ import annotations

import csv
import gzip
import logging
import sqlite3
from collections import Counter
from contextlib import closing
from pathlib import Path

from kmersutra import rescore
from kmersutra.explorer_evidence import place_markers

LOG = logging.getLogger(__name__)
KEYS = ("panel_type", "species_name", "clade", "evidence_taxid", "evidence_rank", "k")


def prune(*, spans: list, removed: bytearray) -> int:
    """Eliminate intersecting intervals on one contig, including repeated copies.

    Args:
        spans: Sorted zero-based start, length and row ID followed by optional fields.
        removed: Shared flags. Once removed, a panel row can never re-enter the panel.

    Returns:
        Number of input intervals touching at least one other interval, before pruning.
    """
    end = last = previous = affected = 0
    previous_counted = False
    for start, length, index, *_ in spans:
        if start < previous or length < 1:
            raise ValueError("Invalid or unsorted coordinates")
        previous = start
        if start < last:
            affected += 1 + (not previous_counted)
            previous_counted = True
        else:
            previous_counted = False
        last = max(last, start + length)
        if not removed[index]:
            if start < end:
                removed[index] = 1
            else:
                end = start + length
    return affected


def _index(*, db: sqlite3.Connection, panel: Path, ids: set[str]) -> bytearray:
    """Index every declared source, ignoring the unpaired contig and example fields.

    Args:
        db: Disposable disk-backed database.
        panel: Gzipped input table.
        ids: Permitted genome IDs.

    Returns:
        One exclusion flag per input row.
    """
    db.execute("CREATE TABLE links (genome TEXT, word TEXT, idx INTEGER)")
    removed = bytearray()
    with gzip.open(panel, "rt", encoding="utf-8") as stream:
        rows = csv.DictReader(stream, delimiter="\t")
        required = {"source_genomes", "kmer", *KEYS}
        if not required.issubset(rows.fieldnames or ()):
            raise ValueError("Incomplete panel schema")
        for i, row in enumerate(rows):
            sources = set(row["source_genomes"].split(";"))
            word = row["kmer"]
            if (
                not sources <= ids
                or not word
                or len(word) != int(row["k"])
                or set(word) - set("ACGT")
            ):
                raise ValueError(f"Invalid marker or undeclared source at row {i + 2}")
            db.executemany("INSERT INTO links VALUES(?,?,?)", ((g, word, i) for g in sources))
            removed.append(0)
    db.execute("CREATE INDEX ordered ON links(genome,idx)")
    return removed


def select(*, panel: Path, output: Path, configs, before: dict, mask_lowercase: bool) -> list:
    """Keep a row only if its placements survive across all its declared genomes.

    Args:
        panel: Candidate panel in the native compressed format.
        output: Fresh compressed output in a new build directory.
        configs: Source records with unique genome IDs and FASTA paths.
        before: Input fingerprints taken before the build.
        mask_lowercase: Apply the original masking convention.

    Returns:
        Summary of retained rows grouped by the native evidence keys.

    Raises:
        ValueError: Incomplete provenance or no surviving markers.
        FileExistsError: A destination already exists.
    """
    sources = {c.genome_id: c.genome_fasta for c in configs}
    if len(sources) != len(configs) or any(not g or ";" in g for g in sources):
        raise ValueError("Spacing requires unique unambiguous genome IDs")
    audit = output.with_name("source_intervals.tsv")
    loss = output.with_name("marker_retention.tsv")
    for dest in (output, audit, loss):
        if dest.exists():
            raise FileExistsError(dest)
    fingerprint = rescore._hash(path=panel)
    with closing(sqlite3.connect("")) as db, audit.open("x", encoding="utf-8") as log:
        log.write("genome\tsha256\tmarkers\tplacements\tintersecting_before\tintersecting_after\n")
        removed = _index(db=db, panel=panel, ids=set(sources))
        for genome, path in sorted(sources.items()):
            markers = {}
            for word, i in db.execute(
                "SELECT word,idx FROM links WHERE genome=? ORDER BY idx", (genome,)
            ):
                if word in markers:
                    raise ValueError(f"Duplicate marker in {genome}")
                markers[word] = (i, 0, 0)
            if not markers:
                log.write(f"{genome}\t{before[path]}\t0\t0\t0\t0\n")
                continue
            info = place_markers(
                path=path,
                assembly=genome,
                markers=markers,
                budget={"placements": 5_000_000, "contigs": 1_000_000},
                mask_lowercase=mask_lowercase,
            )
            if info["unplaced"] or info["sha256"] != before[path]:
                raise ValueError(f"Missing marker or changed input in {genome}")
            total = affected = 0
            for contig in info["contigs"]:
                spans = contig["spans"]
                total += len(spans)
                affected += prune(spans=spans, removed=removed)
                # Subsequent assemblies can only remove more rows.
                end = 0
                for start, length, index, *_ in spans:
                    if not removed[index]:
                        if start < end:
                            raise ValueError("Retained source placements intersect")
                        end = start + length
            log.write(f"{genome}\t{before[path]}\t{len(markers)}\t{total}\t{affected}\t0\n")
            log.flush()
            LOG.info("%s had %d intersecting placements out of %d", genome, affected, total)
            del info
    if not removed or all(removed):
        raise ValueError("No markers retained by source interval audit")
    if any(rescore._hash(path=p) != stamp for p, stamp in before.items()):
        raise ValueError("Source files changed during the interval audit")
    original, kept = Counter(), Counter()
    partial = output.with_name(output.name + ".partial")
    with (
        gzip.open(panel, "rt", encoding="utf-8") as src,
        gzip.open(partial, "xt", encoding="utf-8") as dst,
    ):
        rows = csv.DictReader(src, delimiter="\t")
        writer = csv.DictWriter(
            dst, fieldnames=rows.fieldnames, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        for row, skip in zip(rows, removed, strict=True):
            key = tuple(row[k] for k in KEYS)
            original[key] += 1
            if not skip:
                writer.writerow(row)
                kept[key] += 1
    if rescore._hash(path=panel) != fingerprint:
        raise ValueError("Candidate panel changed during the interval audit")
    with loss.open("x", encoding="utf-8") as log:
        writer = csv.writer(log, delimiter="\t", lineterminator="\n")
        writer.writerow((*KEYS, "before", "after", "removed"))
        for key, count in sorted(original.items()):
            writer.writerow((*key, count, kept[key], count - kept[key]))
    partial.rename(output)
    LOG.info("Kept %d of %d candidate rows", sum(kept.values()), len(removed))
    return [dict(zip(KEYS, key), diagnostic_kmers=count) for key, count in sorted(kept.items())]
