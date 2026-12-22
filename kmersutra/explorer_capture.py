"""Capture panel provenance and run support independently of the optional HTML views."""

from __future__ import annotations

import csv
import gzip
import hashlib
import json
import logging
import os
import sqlite3
import tempfile
import zipfile
import zlib
from collections import Counter, defaultdict
from collections.abc import Iterator, Sequence
from contextlib import closing, contextmanager
from itertools import groupby
from pathlib import Path

from kmersutra import __version__, rescore
from kmersutra.config import GenomeConfig
from kmersutra.explorer_evidence import (
    MAX_CONTIGS,
    MAX_MARKERS,
    MAX_PLACEMENTS,
    Key,
    place_markers,
    summarise_assembly,
)
from kmersutra.kmers import is_valid_kmer
from kmersutra.panel_labels import species_rows
from kmersutra.screen_reads import KmerHit

LOG = logging.getLogger(__name__)
LOCI = "species_kmer_panel.loci.zip"
SUPPORT = "explorer_support.zip"
OPTIONAL_ERRORS = (
    OSError,
    ValueError,
    TypeError,
    KeyError,
    IndexError,
    csv.Error,
    sqlite3.Error,
    EOFError,
    zipfile.BadZipFile,
    RuntimeError,
    zlib.error,
    OverflowError,
    StopIteration,
    AttributeError,
)


def token(*, word: str) -> str:
    """Identify a stored panel word without including a sequence string in the support files.

    Args:
        word: Panel word in its stored orientation.

    Returns:
        SHA-256 identifier for the exact panel entry.
    """
    return hashlib.sha256(word.encode("ascii")).hexdigest()


@contextmanager
def _archive(*, path: Path):
    """Publish a complete ZIP atomically, retaining previous distinct versions.

    Args:
        path: Destination alongside the panel or screen.

    Yields:
        A temporary ZIP writer on the destination filesystem.
    """
    with tempfile.TemporaryDirectory(dir=path.parent) as folder:
        tmp = Path(folder) / "staged.zip"
        with zipfile.ZipFile(tmp, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=4) as output:
            yield output
        if path.is_symlink():
            raise ValueError("Refusing a symbolic link for provenance data")
        if path.exists():
            old = rescore._hash(path=path)
            backup = path.with_name(f"{path.stem}.{old}.zip")
            if not backup.exists():
                os.link(path, backup)
            if backup.is_symlink() or rescore._hash(path=backup) != old:
                raise ValueError("Cannot preserve existing companion archive")
            LOG.warning("Previous companion retained at %s", backup)
        os.replace(tmp, path)


def _store(*, archive: zipfile.ZipFile, name: str, value: dict) -> str:
    """Write one bounded member and record a checksum of its uncompressed content.

    Args:
        archive: Open archive writer.
        name: Internally assigned member name.
        value: Structured evidence for one assembly, run or inventory.

    Returns:
        SHA-256 of the member.
    """
    raw = json.dumps(value, ensure_ascii=True, allow_nan=False, separators=(",", ":")).encode()
    if len(raw) > rescore.LIMIT:
        raise ValueError("Evidence member exceeds 64 MiB")
    archive.writestr(name, raw)
    return hashlib.sha256(raw).hexdigest()


def _load(*, archive: zipfile.ZipFile, name: str, digest: str = "") -> dict:
    """Read one bounded JSON member without extracting archive paths.

    Args:
        archive: Open local companion ZIP.
        name: Expected member name.
        digest: Expected SHA-256 when available.

    Returns:
        Verified dictionary.
    """
    if archive.getinfo(name).file_size > rescore.LIMIT:
        raise ValueError("Companion member exceeds 64 MiB")
    raw = archive.read(name)
    if digest and hashlib.sha256(raw).hexdigest() != digest:
        raise ValueError("Companion checksum mismatch")
    data = json.loads(raw)
    if not isinstance(data, dict):
        raise ValueError("Expected a structured companion file")
    return data


def _marker_groups(
    *, panel: Path, sources: dict[str, GenomeConfig]
) -> Iterator[tuple[Key, dict[str, list[int]]]]:
    """Stage associations on local temporary storage, keeping one source group in memory.

    Args:
        panel: Final gzipped marker table.
        sources: Genome identities available to this build.

    Yields:
        Source key and marker numbers in their original first-occurrence order.

    Raises:
        ValueError: A word, source identity or group cannot be represented.
    """
    with closing(sqlite3.connect("")) as db:
        db.execute("CREATE TABLE links (name TEXT, clade TEXT, genome TEXT, word TEXT)")
        with gzip.open(panel, "rt", encoding="utf-8", newline="") as stream:
            reader = csv.DictReader(stream, delimiter="\t", strict=True)
            for row in species_rows(records=reader):
                if row["panel_type"] != "species_unique":
                    continue
                word = row["kmer"]
                if len(word) != int(row["k"]) or not is_valid_kmer(kmer=word):
                    raise ValueError("Invalid retained panel marker")
                name = row["species_name"] or row["clade"]
                for assembly in sorted(set(row["source_genomes"].split(";"))):
                    if assembly not in sources:
                        raise ValueError("Panel source ID absent from this build configuration")
                    db.execute(
                        "INSERT INTO links VALUES (?, ?, ?, ?)",
                        (name, row["clade"], assembly, word),
                    )
        db.execute("CREATE INDEX by_source ON links (name, clade, genome)")
        ordered = db.execute(
            "SELECT name, clade, genome, word FROM links ORDER BY name, clade, genome, rowid"
        )
        for key, records in groupby(ordered, key=lambda record: record[:3]):
            group: dict[str, list[int]] = {}
            for *_, word in records:
                group.setdefault(word, [len(group) + 1, 0, 0])
                if len(group) > 2_000_000:
                    raise ValueError("One source group exceeds two million distinct markers")
            yield key, group


def build_loci(
    *,
    panel: Path,
    parquet: Path | None,
    configs: Sequence[GenomeConfig],
    config_path: Path,
    mask_lowercase: bool,
    before: dict[Path, str],
) -> Path:
    """Record all occurrences of retained species markers on their declared source records.

    Args:
        panel: Complete newly written panel TSV.GZ.
        parquet: Parquet generated from the very same panel, if available.
        configs: Genome identities used by the panel builder.
        config_path: Original configuration TSV.
        mask_lowercase: Apply the same lower-case masking as used in this build.
        before: SHA-256 digests of configuration and assemblies before panel construction.

    Returns:
        Path to a local, checked, sequence-free placement archive.

    Raises:
        ValueError: Provenance cannot be established unambiguously.
    """
    sources = {cfg.genome_id: cfg for cfg in configs}
    if len(sources) != len(configs) or any(not g or ";" in g for g in sources):
        raise ValueError("Marker provenance requires unique, non-empty assembly IDs without ';'")
    hashes = [rescore._hash(path=p) for p in (panel, parquet) if p]
    destination = panel.parent / LOCI
    records = []
    with (
        closing(_marker_groups(panel=panel, sources=sources)) as groups,
        _archive(path=destination) as archive,
    ):
        for i, ((name, clade, assembly), words) in enumerate(groups):
            cfg = sources[assembly]
            src = place_markers(
                path=cfg.genome_fasta,
                assembly=assembly,
                markers=words,
                budget={"placements": 2_000_000, "contigs": 1_000_000},
                mask_lowercase=mask_lowercase,
            )
            if src["sha256"] != before[cfg.genome_fasta] or src["unplaced"]:
                raise ValueError("A recorded marker is missing or a build input changed")
            member = f"assembly/{i}.json"
            digest = _store(
                archive=archive,
                name=member,
                value={
                    "id": assembly,
                    "species_name": name,
                    "clade": clade,
                    "source_name": cfg.species_name,
                    "accession": cfg.assembly_accession,
                    "sha256": src["sha256"],
                    "length": src["length"],
                    "markers": [[token(word=w), len(w)] for w in words],
                    "contigs": src["contigs"],
                },
            )
            records.append([name, clade, assembly, member, digest])
        if rescore._hash(path=config_path) != before[config_path] or hashes != [
            rescore._hash(path=p) for p in (panel, parquet) if p
        ]:
            raise ValueError("Build configuration or final panel changed")
        _store(
            archive=archive,
            name="manifest.json",
            value={
                "schema": "kmersutra.loci.1",
                "version": __version__,
                "panels": hashes,
                "config": before[config_path],
                "mask_lowercase": mask_lowercase,
                "coordinates": "zero-based start, length, local marker number, strand, copies",
                "assemblies": records,
            },
        )
    LOG.info("Recorded %d source assembly and label pairs in %s", len(records), destination)
    return destination


def save_support(
    *,
    path: Path,
    panel_hash: str,
    evidence: Path,
    settings: dict,
    background: set[str],
    calls: Sequence[dict],
    hits: Sequence[KmerHit],
    read_hits: Path | None,
) -> None:
    """Write observed marker totals and an optional length ledger aligned to the hit file.

    Args:
        path: Companion destination.
        panel_hash: Digest of the actual flat panel, or empty for a module screen.
        evidence: Completed species evidence table.
        settings: Actual resolved rules for this run.
        background: Names used in consolidation.
        calls: Final decisions used to verify recovered rules.
        hits: Native observations in exactly the order used for the hit TSV.
        read_hits: Existing hit file, or None to suppress all query-level data.

    Returns:
        None. No bases or identifiers are written to the companion.
    """
    catalogue = defaultdict(dict)
    n = 0
    for hit in hits:
        if hit.panel_type != "species_unique":
            continue
        group = catalogue[hit.sample_id, hit.species_name or hit.clade, hit.clade]
        if hit.matched_kmer not in group:
            n += 1
            if n > MAX_MARKERS:
                raise ValueError("Too many observed markers for portable support")
            group[hit.matched_kmer] = [token(word=hit.matched_kmer), hit.k, 0, 0]
        group[hit.matched_kmer][2 + int(hit.mismatches > 0)] += 1
    lengths = []
    if read_hits:
        # Run-length encoding follows only species-unique rows of the exact saved file.
        for length, records in groupby(
            h.query_length for h in hits if h.panel_type == "species_unique"
        ):
            if len(lengths) >= 2_000_000:
                LOG.warning("Omitting the optional length ledger above two million groups")
                lengths = []
                break
            lengths.append([sum(1 for _ in records), length])
    with _archive(path=path) as archive:
        controls = _store(
            archive=archive,
            name="rules.json",
            value={
                "settings": settings,
                "background": sorted(background),
                "calls": [
                    [r[k] for k in ("sample_id", "species_name", "clade", "call")] for r in calls
                ],
            },
        )
        digest = _store(
            archive=archive,
            name="support.json",
            value={
                "markers": [[*key, list(values.values())] for key, values in catalogue.items()],
                "lengths": lengths,
            },
        )
        _store(
            archive=archive,
            name="manifest.json",
            value={
                "schema": "kmersutra.support.1",
                "version": __version__,
                "panel": panel_hash,
                "evidence": rescore._hash(path=evidence),
                "read_hits": rescore._hash(path=read_hits) if read_hits else "",
                "support": digest,
                "rules": controls,
            },
        )
    LOG.info("Recorded %d observed markers in %s", n, path)


def load_support(*, path: Path, hashes: dict, facts: dict[Key, dict]) -> tuple[str, dict, list]:
    """Verify screen provenance and totals independently of the availability of coordinates.

    Args:
        path: Saved support archive for this screen.
        hashes: Verified evidence and optional read-hit digests.
        facts: Native evidence keyed by sample and panel label.

    Returns:
        Panel digest, ordered marker catalogue per row and optional length runs.
    """
    with zipfile.ZipFile(path) as archive:
        meta = _load(archive=archive, name="manifest.json")
        if (
            meta["schema"] != "kmersutra.support.1"
            or meta["evidence"] != hashes["evidence"]
            or ("read_hits" in hashes and meta["read_hits"] != hashes["read_hits"])
        ):
            raise ValueError("Support file differs from this screen")
        data = _load(archive=archive, name="support.json", digest=meta["support"])
    by_row = {}
    for sample, name, clade, items in data["markers"]:
        key = (sample, name, clade)
        if key not in facts or key in by_row:
            raise ValueError("Unknown or repeated marker catalogue")
        by_row[key] = items
    for key, r in facts.items():
        entries = by_row.get(key, [])
        seen = set()
        counts = Counter()
        for word, k, exact, fuzzy in entries:
            if (
                not isinstance(word, str)
                or len(word) != 64
                or word in seen
                or any(type(x) is not int for x in (k, exact, fuzzy))
                or k < 1
                or min(exact, fuzzy) < 0
                or exact + fuzzy < 1
            ):
                raise ValueError("Invalid marker support")
            seen.add(word)
            counts[k, False] += exact
            counts[k, True] += fuzzy
        lengths = {k for k, _ in counts}
        distinct = Counter(item[1] for item in entries)
        if (
            len(seen) != r["n_unique_kmers"]
            or max(lengths, default=0) != r["best_k"]
            or len(lengths) != r["n_k_values_positive"]
            or sum(counts[k, False] for k in lengths) != r["n_exact_hits"]
            or sum(counts[k, True] for k in lengths) != r["n_fuzzy_hits"]
            or any(
                (counts[k, False], counts[k, True], distinct[k]) != (e, f, unique)
                for k, unique, _, _, e, f in r["lengths"]
            )
        ):
            raise ValueError("Marker support disagrees with the species counts")
    runs = data["lengths"]
    if runs and (
        any(
            type(n) is not int or type(size) is not int or n <= 0 or not 0 < size < 2**53
            for n, size in runs
        )
        or sum(n for n, _ in runs) != sum(r["n_hits"] for r in facts.values())
    ):
        raise ValueError("Invalid query length ledger")
    return meta["panel"], by_row, runs


def _project(*, source: dict, entries: list, budget: dict, key: Key) -> dict:
    """Recompute per-sample breadth on observed markers only.

    Args:
        source: Complete retained marker catalogue for one source assembly.
        entries: Ordered observed markers and exact and fuzzy support counts.
        budget: Remaining portable report capacity.
        key: Verified panel row identity.

    Returns:
        Assembly view with source coordinates and row-local marker numbers.
    """
    lookup = {item[0]: (i, item[1]) for i, item in enumerate(entries, 1)}
    if (source["species_name"], source["clade"]) != key[1:] or len(
        {m[0] for m in source["markers"]}
    ) != len(source["markers"]):
        raise ValueError("Incorrect source label or duplicate marker")
    contigs = []
    names = set()
    for c in source["contigs"]:
        n = c["length"]
        if (
            type(n) is not int
            or not 0 < n < 2**53
            or not isinstance(c["name"], str)
            or c["name"] in names
        ):
            raise ValueError("Invalid source contig")
        names.add(c["name"])
        spans = []
        for start, k, j, strand, _ in c["spans"]:
            if (
                type(j) is not int
                or not 1 <= j <= len(source["markers"])
                or type(k) is not int
                or type(start) is not int
                or not 0 <= start < start + k <= n
                or strand not in ("+", "−", "±")
            ):
                raise ValueError("Invalid source interval")
            fingerprint, length = source["markers"][j - 1]
            if fingerprint in lookup:
                i, known = lookup[fingerprint]
                if length != k or known != k:
                    raise ValueError("Invalid source marker length")
                spans.append([start, k, i, strand])
        budget["placements"] -= len(spans)
        budget["contigs"] -= 1
        if min(budget.values()) < 0:
            raise ValueError("Portable coordinate display limit exceeded")
        contigs.append(dict(name=c["name"], length=n, spans=sorted(spans)))
    if not contigs or sum(c["length"] for c in contigs) != source["length"]:
        raise ValueError("Incomplete source assembly")
    result = summarise_assembly(
        contigs=contigs, assembly=source["id"], digest=source["sha256"], n_markers=len(entries)
    )
    result["origin"] = "panel"
    return result


def _projection_plan(*, path: Path, panel_hash: str, catalogues: dict) -> tuple[dict, dict]:
    """Look up observed words against only their build-linked source assemblies.

    Args:
        path: Optional build companion.
        panel_hash: Digest from the actual screen, never inferred from a label.
        catalogues: Complete observed support keyed by panel row.

    Returns:
        Validated views and distinct panel marker counts across source assemblies.
    """
    output = defaultdict(list)
    by_name = defaultdict(list)
    for key in catalogues:
        by_name[key[1:]].append(key)
    budget = dict(placements=MAX_PLACEMENTS, contigs=MAX_CONTIGS)
    seen = set()
    placed = defaultdict(set)
    with zipfile.ZipFile(path) as archive:
        meta = _load(archive=archive, name="manifest.json")
        if (
            meta["schema"] != "kmersutra.loci.1"
            or not panel_hash
            or panel_hash not in meta["panels"]
        ):
            raise ValueError("Companion does not match the screened panel")
        # Form one union per label. A marker can belong to many assemblies.
        totals = {}
        sources = sorted(meta["assemblies"], key=lambda x: x[:2])
        for pair, entries in groupby(sources, key=lambda x: tuple(x[:2])):
            keys = by_name.get(pair, [])
            words: set[str] | None = set()
            for name, clade, genome, member, digest in entries:
                if (name, clade, genome) in seen:
                    raise ValueError("Duplicate source assembly")
                seen.add((name, clade, genome))
                if not keys:
                    continue
                data = _load(archive=archive, name=member, digest=digest)
                if data["id"] != genome:
                    raise ValueError("Mismatched source name")
                for key in keys:
                    projected = _project(
                        source=data, entries=catalogues[key], budget=budget, key=key
                    )
                    for c in projected["contigs"]:
                        placed[key].update(span[2] for span in c["spans"])
                    output[key].append(projected)
                if words is not None:
                    for marker, _ in data["markers"]:
                        words.add(marker)
                        if len(words) > 500_000:
                            words = None
                            LOG.warning("Panel denominator omitted above 500,000 markers")
                            break
            if words:
                for key in keys:
                    totals[key] = len(words)
    if any(len(placed[key]) != len(entries) for key, entries in catalogues.items()):
        raise ValueError("Not all observed markers have a recorded source position")
    return dict(output), totals


def enrich(*, facts: dict[Key, dict], support: Path | None, loci: Path | None, hashes: dict) -> str:
    """Attach independently verified optional features and discard private join fields.

    Args:
        facts: Fixed measurements with optional read previews.
        support: Companion from the screen, when available.
        loci: Companion from the panel build, when available.
        hashes: Input digests for cross-checking and replay.

    Returns:
        Plain-language provenance or reason for reduced functionality.
    """
    try:
        if support is None:
            return "Read positions and genome positions need different evidence. No run companion supplied."
        support_hash = rescore._hash(path=support)
        panel, catalogues, runs = load_support(path=support, hashes=hashes, facts=facts)
        if support_hash != rescore._hash(path=support):
            raise ValueError("Support changed")
        # Count markers before optional coordinates. Hit counts do not identify separate reads.
        for key, row in facts.items():
            row["repeatedMarkers"] = sum(
                exact + fuzzy >= 2 for _, _, exact, fuzzy in catalogues.get(key, ())
            )
        hashes["support"] = support_hash
        if panel:
            hashes["screen_panel"] = panel
        if runs and "read_hits" in hashes:
            pending = sorted((t["_ordinal"], t) for row in facts.values() for t in row["tracks"])
            lengths = []
            end = 0
            iterator = iter(runs)
            for ordinal, track in pending:
                while end <= ordinal:
                    count, size = next(iterator)
                    end += count
                if size < track["end"] or track.get("length", size) != size:
                    raise ValueError("Inconsistent query length")
                lengths.append((track, size))
            for track, size in lengths:
                track["length"] = size
        if not loci or not loci.is_file():
            return "Build positions unavailable. Keep the panel companion with the database for future screens."
        digest = rescore._hash(path=loci)
        plan, totals = _projection_plan(path=loci, panel_hash=panel, catalogues=catalogues)
        if digest != rescore._hash(path=loci):
            raise ValueError("Panel companion changed")
        changes = []
        for key in plan:
            ids = {row[0]: i for i, row in enumerate(catalogues[key], 1)}
            for track in facts[key]["tracks"]:
                for span, word in zip(track["spans"], track["_matched"], strict=True):
                    changes.append((span, ids[token(word=word)]))
        for span, index in changes:
            span.append(index)
        for key, assemblies in plan.items():
            facts[key]["assemblies"] = assemblies
            if key in totals:
                facts[key].update(panelMarkers=totals[key], panelOrigin="linked inventory")
            facts[key]["markers"] = [item[1:] + [item[0]] for item in catalogues[key]]
        hashes["loci"] = digest
        return "Positions recorded at panel build and linked by panel and evidence checksums."
    except OPTIONAL_ERRORS as exc:
        LOG.warning("Optional coordinate information omitted: %s", exc)
        return "An optional file is incompatible, incomplete or exceeds the display limit. Genome view omitted. See the log."
    finally:
        for row in facts.values():
            for track in row["tracks"]:
                track.pop("_matched", None)
                track.pop("_ordinal", None)
