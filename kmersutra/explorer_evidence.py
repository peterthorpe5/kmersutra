"""Prepare read previews, complete per-ID counts and reference marker footprints."""

from __future__ import annotations

import csv
import gzip
import logging
import sqlite3
from collections import Counter, defaultdict
from collections.abc import Iterator, Sequence
from contextlib import closing
from pathlib import Path

from kmersutra import rescore
from kmersutra.fasta import read_fasta_records, read_fastq_records
from kmersutra.kmers import is_valid_kmer, reverse_complement
from kmersutra.screen_reads import KmerHit

LOG = logging.getLogger(__name__)
Key = tuple[str, str, str]
Observation = tuple[Key, str, int, int, int, str, str, int]
MAX_IDS = 100_000
MAX_BASES = 8_000_000
MAX_PLACEMENTS = 200_000
MAX_CONTIGS = 100_000
MAX_MARKERS = 200_000


def observations(*, path: Path | None, native: Sequence[KmerHit] | None) -> Iterator[Observation]:
    """Stream species-unique observations in native file order.

    Args:
        path: Complete hit TSV, optionally compressed, or None for integrated runs.
        native: In-memory hits in an integrated screen, including sequence lengths.

    Yields:
        Row key, query ID, start, k, mismatches, marker, query word and known length.

    Raises:
        ValueError: An input is missing or a record is malformed.
    """
    if native is not None:
        for h in native:
            if h.panel_type == "species_unique":
                yield (
                    (h.sample_id, h.species_name or h.clade, h.clade),
                    h.sequence_id,
                    h.query_position,
                    h.k,
                    h.mismatches,
                    h.matched_kmer,
                    h.query_kmer,
                    h.query_length,
                )
        return
    if path is None:
        raise ValueError("Supply a complete hit table")
    required = {
        "sample_id",
        "sequence_id",
        "panel_type",
        "species_name",
        "clade",
        "query_position",
        "k",
        "mismatches",
    }
    opener = gzip.open if path.suffix.lower() == ".gz" else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t", strict=True)
        fields = reader.fieldnames or []
        if not required <= set(fields) or len(fields) != len(set(fields)):
            raise ValueError("Invalid read-level header")
        for row in reader:
            if None in row or None in row.values():
                raise ValueError(f"Malformed read hit on line {reader.line_num}")
            if row["panel_type"] != "species_unique":
                continue
            key = row["sample_id"], row["species_name"] or row["clade"], row["clade"]
            yield (
                key,
                row["sequence_id"],
                int(row["query_position"]),
                int(row["k"]),
                int(row["mismatches"]),
                row.get("matched_kmer", ""),
                row.get("query_kmer", ""),
                int(row.get("query_length", "0")),
            )


def _flush(*, db: sqlite3.Connection, counts: Counter) -> None:
    """Spill one batch of observation counts to a temporary database.

    Args:
        db: Private temporary SQLite connection.
        counts: Counts by numeric panel row, original query ID and marker length.

    Returns:
        None. Clears the batch after a successful insert.
    """
    db.execute(
        "CREATE TABLE IF NOT EXISTS hits (i INTEGER, q TEXT, k INTEGER, n INTEGER, "
        "PRIMARY KEY(i,q,k)) WITHOUT ROWID"
    )
    db.executemany(
        "INSERT INTO hits VALUES (?, ?, ?, ?) ON CONFLICT(i,q,k) DO UPDATE SET n=n+excluded.n",
        ((i, q, k, n) for (i, q, k), n in counts.items()),
    )
    counts.clear()


def _queries(*, path: Path, read_format: str, selected: dict, include_bases: bool) -> None:
    """Validate previewed intervals against original, forward-orientation query bases.

    Args:
        path: FASTA or FASTQ input for a single sample.
        read_format: fasta or fastq.
        selected: Tracks keyed by panel row then original sequence identifier.
        include_bases: Explicit permission to embed bases in the HTML.

    Returns:
        None. Annotates previewed tracks with lengths and optional sequence.

    Raises:
        ValueError: Duplicate or missing identifiers, inconsistent words or excessive payload.
    """
    wanted = defaultdict(list)
    for group in selected.values():
        for name, track in group.items():
            wanted[name].append(track)
    seen = set()
    size = 0
    stream = (
        read_fasta_records(fasta_path=path)
        if read_format == "fasta"
        else read_fastq_records(fastq_path=path)
    )
    for record in stream:
        name, seq = record.identifier, record.sequence
        if name not in wanted:
            continue
        if name in seen:
            raise ValueError("Repeated previewed identifier in supplied queries")
        seen.add(name)
        for track in wanted[name]:
            if track["end"] > len(seq) or track.get("length", len(seq)) != len(seq):
                raise ValueError("Hit exceeds the supplied query or lengths disagree")
            for span, word in zip(track["spans"], track.pop("_words"), strict=True):
                start, k = span[:2]
                raw = seq[start : start + k]
                if not word or word not in (raw, reverse_complement(raw)):
                    raise ValueError(
                        "Query bases do not match saved query_kmer in either orientation"
                    )
            track["length"] = len(seq)
            if include_bases:
                size += len(seq)
                if size > MAX_BASES:
                    raise ValueError("Preview exceeds eight million bases. Select fewer read IDs")
                track["bases"] = seq
    if seen != set(wanted):
        raise ValueError("Previewed query missing from supplied reads")


def reference_plan(*, path: Path, facts: dict[Key, dict]) -> dict[Key, list[tuple[str, Path]]]:
    """Bind each supplied assembly to exact panel keys, without splitting taxon labels.

    Args:
        path: TSV with species_name, clade, assembly_id and genome_fasta. Relative
            paths resolve against the TSV directory. Optional sample_id scopes a row.
        facts: Complete panel rows indexed by sample, name and clade.

    Returns:
        Assembly names and FASTA paths per applicable panel row.

    Raises:
        ValueError: Missing, ambiguous, duplicate or unknown reference metadata.
    """
    if path.stat().st_size > rescore.LIMIT:
        raise ValueError("Reference manifest too large")
    rows = rescore._parse(
        data=path.read_bytes(),
        label="references",
        required=("species_name", "clade", "assembly_id", "genome_fasta"),
    )
    plan = defaultdict(list)
    lookup = defaultdict(list)
    for key in facts:
        lookup[key[1:]].append(key)
    for row in rows:
        name = row["assembly_id"]
        fasta = path.parent / row["genome_fasta"]
        keys = [
            key
            for key in lookup[row["species_name"], row["clade"]]
            if not row.get("sample_id") or row["sample_id"] == key[0]
        ]
        if not keys or not name.strip() or name != name.strip() or not fasta.is_file():
            raise ValueError(f"Unknown reference label, invalid ID or missing FASTA for {name}")
        for key in keys:
            if any(other == name for other, _ in plan[key]):
                raise ValueError(f"Duplicate assembly for {key} and {name}")
            plan[key].append((name, fasta))
    return dict(plan)


def _union(*, intervals: list[list], unique: bool) -> int:
    """Measure the union of matched bases on one contig, ignoring read multiplicity.

    Args:
        intervals: Start-sorted [start, k, marker ID, strand, multiplicity] entries.
        unique: Restrict to markers with one placement in the assembly.

    Returns:
        Number of distinct reference bases covered by the selected marker intervals.
    """
    total = end = 0
    for start, k, _, _, copies in intervals:
        if unique and copies != 1:
            continue
        total += max(0, start + k - max(end, start))
        end = max(end, start + k)
    return total


def place_markers(
    *,
    path: Path,
    assembly: str,
    markers: dict[str, list[int]],
    budget: dict,
    mask_lowercase: bool = False,
) -> dict:
    """Locate observed panel words, allowing overlapping matches on either strand.

    Args:
        path: User-supplied FASTA assembly. Every contig contributes to the denominator.
        assembly: Display name from the manifest.
        markers: Observed word to [local marker ID, exact hits, fuzzy hits].
        budget: Remaining contigs and placements across the report.
        mask_lowercase: Honour the assembly masking policy of a new build.

    Returns:
        Contig intervals, unique and possible breadth and placement counts. A repeated
        marker never assigns a read to a particular copy.

    Raises:
        ValueError: Empty, duplicate, altered or excessively large reference data.
    """
    digest = rescore._hash(path=path)
    lookup = defaultdict(dict)
    for word, (index, _, _) in markers.items():
        reverse = reverse_complement(word)
        lookup[len(word)].setdefault(word, []).append((index, "+" if reverse != word else "±"))
        if reverse != word:
            lookup[len(word)].setdefault(reverse, []).append((index, "−"))
    contigs = []
    names = set()
    for record in read_fasta_records(fasta_path=path, mask_lowercase=mask_lowercase):
        name, seq = record.identifier, record.sequence
        if name in names or not seq:
            raise ValueError(f"Duplicate or empty contig in {assembly}")
        names.add(name)
        budget["contigs"] -= 1
        if budget["contigs"] < 0:
            raise ValueError("Too many contigs. Supply a smaller set of complete assemblies")
        spans = []
        for k, words in lookup.items():
            for start in range(len(seq) - k + 1):
                for index, strand in words.get(seq[start : start + k], ()):
                    budget["placements"] -= 1
                    if budget["placements"] < 0:
                        raise ValueError("Too many placements. Supply fewer assemblies or samples")
                    spans.append([start, k, index, strand])
        contigs.append(dict(name=name, length=len(seq), spans=sorted(spans)))
    if not contigs or digest != rescore._hash(path=path):
        raise ValueError(f"Empty or changed FASTA for {assembly}")
    return summarise_assembly(
        contigs=contigs, assembly=assembly, digest=digest, n_markers=len(markers)
    )


def summarise_assembly(*, contigs: list[dict], assembly: str, digest: str, n_markers: int) -> dict:
    """Summarise the union of positions after accounting for all copies within an assembly.

    Args:
        contigs: Full lengths and sorted placements on each contig.
        assembly: Stable source accession or a supplied comparison ID.
        digest: SHA-256 digest of the exact FASTA.
        n_markers: Number of distinct observed panel words for the selected label.

    Returns:
        Reference footprint and copy-aware placements.
    """
    copies = Counter(span[2] for c in contigs for span in c["spans"])
    for contig in contigs:
        for span in contig["spans"]:
            span.append(copies[span[2]])
        contig["covered"] = _union(intervals=contig["spans"], unique=False)
        contig["unique"] = _union(intervals=contig["spans"], unique=True)
    contigs.sort(key=lambda c: (-c["length"], c["name"]))
    single = sum(n == 1 for n in copies.values())
    LOG.info(
        "%s: %d contigs, %d unique, %d repeated and %d unplaced markers",
        assembly,
        len(contigs),
        single,
        len(copies) - single,
        n_markers - len(copies),
    )
    return dict(
        id=assembly,
        sha256=digest,
        contigs=contigs,
        length=sum(c["length"] for c in contigs),
        covered=sum(c["covered"] for c in contigs),
        unique=sum(c["unique"] for c in contigs),
        single=single,
        multi=len(copies) - single,
        unplaced=n_markers - len(copies),
        placements=sum(copies.values()),
    )


def attach(
    *,
    path: Path | None,
    native: Sequence[KmerHit] | None,
    facts: dict[Key, dict],
    include_ids: bool,
    read_ids: set[str],
    reads: Path | None,
    read_format: str,
    include_bases: bool,
    references: Path | None,
    max_reads: int,
    max_spans: int,
    max_total: int,
    join_support: bool = False,
) -> None:
    """Validate the entire hit source and annotate bounded previews.

    Args:
        path: Complete native read TSV, or None for a new screen.
        native: Original in-memory hits when screening.
        facts: Panel rows to annotate in place.
        include_ids: Embed original identifiers instead of local numbers.
        read_ids: Restrict the preview to these positive IDs, or empty for file order.
        reads: Optional corresponding input to validate and show query lengths.
        read_format: fasta or fastq.
        include_bases: Embed normalised query sequence by explicit request.
        references: Optional reference manifest for marker placement.
        max_reads: Maximum previewed IDs per row.
        max_spans: Maximum retained intervals per previewed ID.
        max_total: Global interval limit across all rows.
        join_support: Keep transient hit ordinals and marker keys until enrichment.

    Returns:
        None. Counts and the hit-count distribution use all rows including those
        beyond any display limit. No original IDs or bases are exported by default.

    Raises:
        ValueError: Invalid positions, mismatched counts or incomplete references.
    """
    plan = reference_plan(path=references, facts=facts) if references else {}
    selected: dict[Key, dict] = {}
    per_k: dict[Key, Counter] = {}
    marker_sets = {key: {} for key in plan}
    keys = list(facts)
    index = {key: i for i, key in enumerate(keys)}
    remaining = max_total
    marker_budget = MAX_MARKERS
    counts: Counter = Counter()
    histogram = defaultdict(Counter)
    positive = defaultdict(Counter)
    ordinal = -1
    spilled = False
    with closing(sqlite3.connect("")) as db:
        for key, name, start, k, errors, marker, word, length in observations(
            path=path, native=native
        ):
            if (
                key not in facts
                or not name.strip()
                or not 0 < k <= facts[key]["best_k"]
                or not 0 <= errors <= k
                or not 0 <= start <= 2**53 - 1 - k
                or (length and not start + k <= length <= 2**53 - 1)
            ):
                raise ValueError("Invalid read interval, identifier or label")
            ordinal += 1
            counts[index[key], name, k] += 1
            if len(counts) >= MAX_IDS:
                _flush(db=db, counts=counts)
                spilled = True
            lengths = per_k.setdefault(key, Counter())
            lengths[k, errors > 0] += 1
            if len(lengths) > 2 * facts[key]["n_k_values_positive"]:
                raise ValueError("Unexpected marker lengths in read-level file")
            marker_id = 0
            if key in plan:
                catalogue = marker_sets[key]
                if marker not in catalogue:
                    if not is_valid_kmer(kmer=marker):
                        raise ValueError(
                            "Reference display requires unambiguous matched_kmer values"
                        )
                    marker_budget -= 1
                    if marker_budget < 0:
                        raise ValueError("Too many distinct markers for reference display")
                    catalogue[marker] = [len(catalogue) + 1, 0, 0]
                if len(marker) != k:
                    raise ValueError("Marker length disagrees with hit k")
                if word and (
                    len(word) != k
                    or sum(a != b for a, b in zip(word, marker, strict=True)) != errors
                ):
                    # The fast exact path retains query orientation, which can be reversed.
                    if errors or word != reverse_complement(marker):
                        raise ValueError("Saved query word disagrees with marker or mismatches")
                marker_id = catalogue[marker][0]
                catalogue[marker][1 + int(errors > 0)] += 1
            if read_ids and name not in read_ids:
                continue
            group = selected.setdefault(key, {})
            if name not in group:
                if len(group) >= max_reads or not remaining:
                    continue
                group[name] = dict(
                    id=name if include_ids else f"Sequence {len(group) + 1}",
                    total=0,
                    end=0,
                    spans=[],
                )
            track = group[name]
            if join_support:
                track.setdefault("_ordinal", ordinal)
            if length:
                if track.setdefault("length", length) != length:
                    raise ValueError("One sequence ID has inconsistent query lengths")
            track["total"] += 1
            track["end"] = max(track["end"], start + k)
            if len(track["spans"]) < max_spans and remaining:
                span = [start, k, errors]
                if marker_id:
                    span.append(marker_id)
                track["spans"].append(span)
                if join_support:
                    track.setdefault("_matched", []).append(marker)
                if reads:
                    track.setdefault("_words", []).append(word)
                remaining -= 1
        if spilled:
            _flush(db=db, counts=counts)
            for i, k, freq in db.execute("SELECT i,k,count(*) FROM hits GROUP BY i,k"):
                positive[keys[i]][k] = freq
            for i, n, freq in db.execute(
                "SELECT i,n,count(*) FROM (SELECT i,q,sum(n) AS n FROM hits GROUP BY i,q) "
                "GROUP BY i,n"
            ):
                histogram[keys[i]][n] = freq
        else:
            pooled: Counter = Counter()
            for (i, q, k), n in counts.items():
                positive[keys[i]][k] += 1
                pooled[i, q] += n
            for (i, _), n in pooled.items():
                histogram[keys[i]][n] += 1
    if read_ids - {name for group in selected.values() for name in group}:
        raise ValueError("A requested ID had no retained positive hits. Check the ID and limits")
    if reads:
        _queries(
            path=reads, read_format=read_format, selected=selected, include_bases=include_bases
        )
    budget = dict(contigs=MAX_CONTIGS, placements=MAX_PLACEMENTS)
    for key, item in facts.items():
        lengths = per_k.get(key, Counter())
        observed = {k for k, _ in lengths}
        if (
            len(observed) != item["n_k_values_positive"]
            or max(observed, default=0) != item["best_k"]
        ):
            raise ValueError("Read-level marker lengths disagree with evidence")
        for fuzzy, field in ((False, "n_exact_hits"), (True, "n_fuzzy_hits")):
            if sum(lengths[k, fuzzy] for k in observed) != item[field]:
                raise ValueError("Read-level exact or fuzzy totals disagree with evidence")
        if max(positive[key].values(), default=0) != item["n_positive_sequences"] or any(
            (lengths[k, False], lengths[k, True], positive[key][k]) != (exact, fuzzy, ids)
            for k, _, ids, _, exact, fuzzy in item["lengths"]
        ):
            raise ValueError("Read-level hits disagree with per-length counts")
        item["tracks"] = list(selected.get(key, {}).values())
        item["distribution"] = sorted(histogram[key].items())
        item["sizes"] = [[k, lengths[k, False], lengths[k, True]] for k in sorted(observed)]
        if key in plan:
            markers = marker_sets[key]
            by_k = Counter(map(len, markers))
            if len(markers) != item["n_unique_kmers"] or any(
                by_k[k] != n for k, n, *_ in item["lengths"]
            ):
                raise ValueError("Distinct marker count differs from the evidence")
            item["markers"] = [
                [len(word), exact, fuzzy] for word, (_, exact, fuzzy) in markers.items()
            ]
            item["assemblies"] = [
                place_markers(path=fasta, assembly=name, markers=markers, budget=budget)
                for name, fasta in plan[key]
            ]
