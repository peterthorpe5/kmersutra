"""Build a portable, read-only explorer of complete KmerSutra evidence tables."""

from __future__ import annotations

import csv
import gzip
import hashlib
import json
import logging
import math
import os
import re
import tempfile
import zipfile
from collections.abc import Sequence
from importlib.resources import files
from pathlib import Path

from kmersutra import __version__, rescore, review
from kmersutra.call_consolidation import (
    consolidate_species_calls,
    extract_genus,
    is_reportable_species_call,
)
from kmersutra.explorer_evidence import attach
from kmersutra.explorer_capture import OPTIONAL_ERRORS, _load, enrich
from kmersutra.panel_review import assess
from kmersutra.screen_reads import KmerHit
from kmersutra.summarise_hits import summarise_sample_species_evidence
from kmersutra.thresholds import (
    CALL_PRESETS,
    _passes_relative_support,
    apply_species_call_preset,
    call_species_presence,
)

LOG = logging.getLogger(__name__)
MAX_ROWS = 50_000
MAX_READS = 8
MAX_SPANS = 400
MAX_TRACK_SPANS = 100_000
MAX_INTEGER = 2**53 - 1
DECISION = ("sample_id", "species_name", "clade", "call", "report_layer")
PROFILES = {key: apply_species_call_preset(preset_name=key) for key in CALL_PRESETS}
PROFILES["review_one"] = {**PROFILES["lineage_aware"], rescore.GLOBAL: 0.01}
DEFAULTS = {
    **PROFILES["lineage_aware"],
    "allow_mixed_species": True,
    "min_unique_kmer_margin": 0,
    "min_unique_kmer_ratio": 0.0,
    "consolidate": True,
    "demote_same_genus_neighbours": True,
    rescore.FLAG: False,
    "dominant_species_min_margin": 25,
    "dominant_species_min_ratio": 2.0,
    rescore.GENUS: 0.05,
}
Key = tuple[str, str, str]


def _paper(*, archive: zipfile.ZipFile) -> tuple[list, dict, str]:
    """Read a compact paper archive without extracting paths or running bundled code.

    Args:
        archive: Open paper benchmark ZIP. The manifest authenticates internal consistency
            only. Verify the external ZIP checksum independently when comparing studies.

    Returns:
        Unmodified evidence order, explicit label mapping and study identifier.

    Raises:
        ValueError: Incomplete inventory, corrupt member, or ambiguous sample or label.
    """
    manifest = json.loads(rescore._member(archive=archive, name="manifest.json"))
    study = manifest["study"]
    members = manifest["members"]
    if study not in ("atcc", "zymo-labels", "zymo-expanded") or not isinstance(members, dict):
        raise ValueError("Unrecognised benchmark manifest")
    if (
        set(archive.namelist()) != {"manifest.json", *members}
        or sum(f.file_size for f in archive.infolist()) > 4 * rescore.LIMIT
    ):
        raise ValueError("Inconsistent or oversized archive inventory")
    data = {}
    for name, digest in members.items():
        content = rescore._member(archive=archive, name=name, expected=str(digest))
        if name.endswith(("/evidence.tsv", "/calls.tsv")) or name == "inventory.tsv":
            data[name] = content
    inventory = rescore._parse(
        data=data["inventory.tsv"], label="inventory", required=("label", "species")
    )
    aliases = {}
    for row in inventory:
        name, species = row["label"], row["species"]
        if not name or not species or aliases.setdefault(name, species) != species:
            raise ValueError("Conflicting or empty label in inventory")
    if study == "zymo-labels":
        for species in set(aliases.values()):
            aliases.setdefault(species, species)
    samples = []
    runs = rescore._index(rows=manifest["runs"], field="sample")
    if not runs or {n for n in data if n != "inventory.tsv"} != {
        f"{sample}/{table}.tsv" for sample in runs for table in ("calls", "evidence")
    }:
        raise ValueError("Archive samples disagree with the manifest")
    for sample in runs:
        if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", sample):
            raise ValueError("Invalid archive sample")
        groups = rescore._evidence(data=data[sample + "/evidence.tsv"], split_clades=True)
        if set(groups) != {sample} or any(r["species_name"] not in aliases for r in groups[sample]):
            raise ValueError("Wrong sample or unknown panel label")
        block = rescore.Sample(name=sample, evidence=groups[sample])
        saved = rescore._parse(data=data[sample + "/calls.tsv"], label="calls", required=DECISION)
        _, native = rescore.evaluate(sample=block, profile=review.profiles()[0])
        if sorted(tuple(r[k] for k in DECISION) for r in saved) != sorted(
            tuple(r[k] for k in DECISION) for r in native
        ):
            raise ValueError("Archived calls differ from Python replay")
        samples.append(block)
    return samples, aliases, study


def _source(*, path: Path) -> tuple[list, dict, str]:
    """Load standalone counts or check the native controls in a recognised archive.

    Args:
        path: TSV, TSV.GZ, v7 or paper ZIP.

    Returns:
        Complete samples, optional species mapping and source type.

    Raises:
        ValueError: Counts, input bounds or archive controls are invalid.
    """
    if path.suffix.lower() == ".zip":
        with zipfile.ZipFile(path) as archive:
            names = archive.namelist()
            if len(names) != len(set(names)):
                raise ValueError("Duplicate ZIP member")
            if "manifest.json" in names and "plan.json" not in names:
                return _paper(archive=archive)
            samples, _ = rescore._archived(archive=archive)
            for sample in samples:
                for profile in review.profiles()[:3]:
                    rescore.evaluate(sample=sample, profile=profile)
            return samples, {}, "v7"
    opener = gzip.open if path.suffix.lower() == ".gz" else open
    with opener(path, "rb") as handle:
        data = handle.read(rescore.LIMIT + 1)
    if len(data) > rescore.LIMIT:
        raise ValueError("Evidence exceeds 64 MiB")
    groups = rescore._evidence(data=data, split_clades=True)
    return [rescore.Sample(name=k, evidence=v) for k, v in groups.items()], {}, "table"


def _panel_counts(*, path: Path, facts: dict[Key, dict], hashes: dict) -> None:
    """Attach optional counts without inferring a panel from the scientific name.

    Args:
        path: User-supplied TSV keyed by sample, original label and clade.
        facts: Current report rows.
        hashes: Digests of the evidence and any linked companion files.

    Returns:
        None. Updates matching rows in place with validated panel counts.

    Raises:
        ValueError: Wrong source, duplicate row or impossible count.
    """
    required = ("sample_id", "species_name", "clade", "panel_markers", "evidence_sha256")
    if path.stat().st_size > rescore.LIMIT:
        raise ValueError("Panel counts exceed 64 MiB")
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != hashes["panel_counts"]:
        raise ValueError("Panel counts file changed")
    rows = rescore._parse(data=raw, label="panel counts", required=required)
    totals = {}
    for item in rows:
        key = (item["sample_id"], item["species_name"], item["clade"])
        value = item["panel_markers"]
        if key not in facts or key in totals or item["evidence_sha256"] != hashes["evidence"]:
            raise ValueError("Unmatched or duplicate panel count")
        if not value.isdecimal() or not 1 <= int(value) <= MAX_INTEGER:
            raise ValueError("Invalid panel count")
        count = int(value)
        row = facts[key]
        if count < row["n_unique_kmers"] or row.get("panelMarkers", count) != count:
            raise ValueError("Panel count disagrees with evidence or linked inventory")
        totals[key] = count
    for key, count in totals.items():
        if "panelMarkers" not in facts[key]:
            facts[key].update(panelMarkers=count, panelOrigin="supplied count")
    LOG.info("Checked %d supplied panel counts against the evidence table", len(totals))


def _by_k(*, path: Path, facts: dict[Key, dict]) -> None:
    """Attach validated per-length counts, including zero-hit screen support.

    Args:
        path: Native uncompressed sample_species_kmer_hits.tsv.
        facts: Rows indexed by sample, name and clade. Mutated in place.

    Returns:
        None. Only species-unique rows contribute.

    Raises:
        ValueError: Duplicate lengths or a disagreement with aggregate evidence.
    """
    required = (
        "sample_id",
        "panel_type",
        "label",
        "clade",
        "k",
        "n_hits",
        "n_unique_kmers",
        "n_positive_sequences",
        "n_exact_hits",
        "n_fuzzy_hits",
    )
    if path.stat().st_size > rescore.LIMIT:
        raise ValueError("Per-length data exceed 64 MiB")
    data = path.read_bytes()
    rows = rescore._parse(data=data, label="lengths", required=required, allow_empty=True)
    unique = set()
    checked = []
    for row in rows:
        if row["panel_type"] != "species_unique":
            continue
        key = (row["sample_id"], row["label"], row["clade"])
        k, hits, markers, reads, exact, fuzzy = (int(row[col]) for col in required[4:])
        if (
            key not in facts
            or k < 1
            or (key, k) in unique
            or not 1 <= markers <= hits
            or not 1 <= reads <= hits
            or min(exact, fuzzy) < 0
            or hits != exact + fuzzy
        ):
            raise ValueError("Invalid or duplicate per-length counts")
        unique.add((key, k))
        checked.append(row)
        facts[key]["lengths"].append([k, markers, reads, hits, exact, fuzzy])
    for row in summarise_sample_species_evidence(species_summary=checked):
        item = facts[row["sample_id"], row["species_name"], row["clade"]]
        if any(item[k] != row[k] for k in rescore.COUNTS):
            raise ValueError("Per-length totals disagree with evidence")
    if any(r["n_hits"] and not r["lengths"] for r in facts.values()):
        raise ValueError("Missing per-length counts")


def _sample(
    *,
    block: rescore.Sample,
    profile: dict,
    aliases: dict,
    expected: set | None,
    background: set[str],
) -> dict:
    """Calculate fixed scores and reference decisions with the installed Python caller.

    Args:
        block: Whole sample in native row order.
        profile: Complete threshold and consolidation parameters.
        aliases: Mapping used for display, review and counting after native calls.
        expected: Optional expected label set for display after calling.
        background: Fixed empirical background supplied by the screen.

    Returns:
        Portable evidence with Python tie ranks and baseline calls.

    Raises:
        ValueError: Counts exceed the exact integer range of the browser.
    """
    thresholds = {
        k: profile[k]
        for k in (
            *PROFILES["legacy"],
            "allow_mixed_species",
            "min_unique_kmer_ratio",
            "min_unique_kmer_margin",
        )
    }
    raw = call_species_presence(evidence_records=block.evidence, **thresholds)
    options = {
        k: profile[k]
        for k in (
            rescore.GENUS,
            "dominant_species_min_margin",
            "dominant_species_min_ratio",
            "demote_same_genus_neighbours",
        )
    }
    options[rescore.FLAG] = (
        profile[rescore.FLAG]
        and profile["consolidate"]
        and options["demote_same_genus_neighbours"]
        and profile["allow_mixed_species"]
    )
    native = consolidate_species_calls(
        species_calls=raw, background_candidate_taxa=background, **options
    )
    names = sorted({r["species_name"] for r in raw})
    order = {name: i for i, name in enumerate(names)}
    by_name = dict.fromkeys(names, 0)
    for record in raw:
        label = record["species_name"]
        by_name[label] = max(by_name[label], int(record["n_unique_kmers"]))
    leaders = sorted(by_name.values(), reverse=True) + [0]
    if sum(int(r["n_unique_kmers"]) for r in raw) > MAX_INTEGER:
        raise ValueError("Marker total exceeds browser integer range")
    rows = []
    for i, (r, call) in enumerate(zip(raw, native, strict=True)):
        name = r["species_name"]
        counts = {k: int(r[k]) for k in rescore.COUNTS}
        if max(counts.values()) > MAX_INTEGER:
            raise ValueError("Count exceeds browser integer range")
        other = leaders[int(by_name[name] == leaders[0])]
        relative = _passes_relative_support(
            target_unique_kmers=counts["n_unique_kmers"],
            second_best_unique_kmers=other,
            min_unique_kmer_margin=profile["min_unique_kmer_margin"],
            min_unique_kmer_ratio=profile["min_unique_kmer_ratio"],
        )
        if profile["consolidate"]:
            baseline = [call["call"], call["report_layer"], call["consolidation_reason"]]
        else:
            layer = (
                "reportable_species"
                if is_reportable_species_call(call=r["call"])
                else "raw_species_evidence"
            )
            baseline = [r["call"], layer, "unconsolidated"]
        rows.append(
            dict(
                i=i,
                name=name,
                clade=r["clade"],
                species=aliases.get(name, name),
                genus=extract_genus(species_name=name),
                mappedGenus=extract_genus(species_name=aliases.get(name, name)),
                rank=order[name],
                relative=relative,
                signal_confidence_score=r["signal_confidence_score"],
                background=bool(call["is_background_candidate"]),
                baseline=baseline,
                lengths=[],
                tracks=[],
                **counts,
            )
        )
    if block.expected is not None:
        expected = {n for n in names if block.taxids[n] in block.expected}
    return dict(
        id=block.name, rows=rows, expected=sorted(expected) if expected is not None else None
    )


def _validated_samples(
    *, profile: dict, blocks: list, aliases: dict, answers: dict, background: set
) -> list[dict]:
    """Validate reporting controls before replaying native decisions.

    Args:
        profile: All resolved reporting options.
        blocks: Complete evidence blocks.
        aliases: Mapping from panel labels to inventory names.
        answers: Expected names per sample for evaluation.
        background: Names marked as background.

    Returns:
        Reference samples using the supplied profile.
    """
    if profile.keys() != DEFAULTS.keys():
        raise ValueError("Unsupported reporting settings")
    for k, v in profile.items():
        if type(DEFAULTS[k]) is int and (
            type(v) is not int or not rescore.MINIMA.get(k, 0) <= v <= MAX_INTEGER
        ):
            raise ValueError(f"Invalid count threshold for {k}")
        if type(DEFAULTS[k]) is float and type(v) not in (int, float):
            raise ValueError(f"Invalid number for {k}")
        if k in rescore.FRACTIONS and not 0 <= v <= 1:
            raise ValueError(f"Invalid fraction for {k}")
        if isinstance(v, (float, int)) and (not math.isfinite(v) or not 0 <= v <= MAX_INTEGER):
            raise ValueError(f"Invalid numeric setting for {k}")
        if type(DEFAULTS[k]) is bool and type(v) is not bool:
            raise ValueError(f"Invalid switch for {k}")
    return [
        _sample(
            block=b,
            profile=profile,
            aliases=aliases,
            expected=answers.get(b.name),
            background=background or set(),
        )
        for b in blocks
    ]


def pcr_comparison(*, path: Path, samples: set[str]) -> dict[str, list[str] | None]:
    """Read a positive-only PCR comparison after computing the calls.

    Args:
        path: UTF-8 TSV with one assessment per library.
        samples: Exact IDs of all screened libraries.

    Returns:
        Canonical names by sample, with None for samples without an assessment.

    Raises:
        ValueError: Ambiguous records, missing samples or no assessed pair.
    """
    required = {"sample_id", "pcr_status", "pcr_species_canonical", "include_in_primary_comparison"}
    result: dict[str, list[str] | None] = {}
    with path.open(encoding="utf-8-sig", newline="") as stream:
        parser = csv.DictReader(stream, delimiter="\t", strict=True)
        fields = parser.fieldnames or []
        if not required <= set(fields) or len(set(fields)) != len(fields):
            raise ValueError("Check PCR comparison headers")
        for row in parser:
            if None in row or None in row.values():
                raise ValueError(f"Malformed PCR record on line {parser.line_num}")
            sample = row["sample_id"]
            status = row["pcr_status"].strip().lower()
            flag = row["include_in_primary_comparison"].strip().lower()
            text = row["pcr_species_canonical"].strip()
            if sample in result or sample not in samples or not sample.strip():
                raise ValueError(f"Unexpected or repeated PCR sample {sample}")
            if status == "unknown" and flag == "false" and not text:
                result[sample] = None
                continue
            names = [name.strip() for name in text.split(";")]
            if (
                status != "positive"
                or flag != "true"
                or not all(names)
                or len(set(names)) != len(names)
            ):
                raise ValueError(
                    f"Expected listed, unique positives or an unassessed row for {sample}"
                )
            result[sample] = names
    if set(result) != samples or not any(result.values()):
        raise ValueError("Include each sample once and at least one assessed pair")
    LOG.info("PCR comparison includes %d assessed samples", sum(bool(v) for v in result.values()))
    return result


def build(
    *,
    evidence: Path,
    output: Path,
    truth: Path | None = None,
    pcr: Path | None = None,
    by_k: Path | None = None,
    panel_counts: Path | None = None,
    read_hits: Path | None = None,
    include_ids: bool = False,
    title: str = "",
    settings: dict | None = None,
    background: set[str] | None = None,
    screen_calls: Path | None = None,
    native_hits: Sequence[KmerHit] | None = None,
    reads: Path | None = None,
    read_format: str = "fastq",
    include_bases: bool = False,
    read_ids: list[str] | None = None,
    references: Path | None = None,
    support: Path | None = None,
    panel_loci: Path | None = None,
    max_reads: int | None = None,
    max_spans: int | None = None,
) -> dict:
    """Publish a new self-contained report with reference decisions and source hashes.

    Args:
        evidence: Complete native species table, optionally gzipped, or benchmark archive.
        output: New HTML file. Existing files and symlinks are protected.
        truth: Optional full exact-name answer key for standalone TSVs.
        pcr: Optional PCR comparison for a complete cohort, used after calling only.
        by_k: Optional per-length summary from the same screen.
        read_hits: Optional complete hit table. Scanned once for intervals, never for calls.
        include_ids: Explicit permission to embed original read identifiers.
        title: Short study name displayed as plain text.
        settings: Resolved native options from a new screen. Standalone replay defaults
            to mixed lineage-aware calls and 5% within-genus consolidation.
        background: Fixed background candidate set for integrated screening.
        screen_calls: Complete native decisions to check for an integrated screen.
        native_hits: In-memory hits with query lengths, instead of a saved hit table.
        reads: Single-sample FASTA or FASTQ to validate previewed bases and lengths.
        read_format: fasta or fastq.
        include_bases: Embed previewed sequences only by explicit request.
        panel_counts: Optional per-row panel sizes tied to this evidence digest.
        support: Optional marker support and length ledger from the screen.
        panel_loci: Position archive from the panel builder, validated against support.
        read_ids: Limit previews to these positive IDs without filtering the caller.
        references: Optional per-label assembly manifest for marker footprints.
        max_reads: Previewed IDs per label, eight by default.
        max_spans: Previewed markers per sequence, 400 by default.

    Returns:
        Provenance, including input SHA-256 sums and number of rows.

    Raises:
        FileExistsError: Target already exists.
        ValueError: Invalid or altered input, incompatible settings or excessive report size.
        OSError: A file cannot be read or published.
    """
    if output.exists() or output.is_symlink():
        raise FileExistsError(f"Choose a new report path. Already exists: {output}")
    tracks = read_hits is not None or native_hits is not None
    if output.suffix.lower() != ".html" or len(title) > 160:
        raise ValueError("Use .html and a title up to 160 characters")
    if (include_ids or reads or read_ids or references or max_reads or max_spans) and not tracks:
        raise ValueError("Coordinate options require a read-level hit source")
    if read_hits and native_hits is not None:
        raise ValueError("Use one hit source")
    if (include_bases and not reads) or read_format not in ("fasta", "fastq"):
        raise ValueError("Use --reads with --include-bases and specify a valid query format")
    limit = MAX_READS if max_reads is None else max_reads
    spans = MAX_SPANS if max_spans is None else max_spans
    if not 1 <= limit <= 1000 or not 1 <= spans <= 10_000:
        raise ValueError("Use 1–1,000 reads and 1–10,000 intervals per read")
    sources = dict(
        evidence=evidence,
        truth=truth,
        pcr=pcr,
        by_k=by_k,
        panel_counts=panel_counts,
        read_hits=read_hits,
        calls=screen_calls,
        queries=reads,
        references=references,
    )
    hashes = {key: rescore._hash(path=p) for key, p in sources.items() if p}
    blocks, aliases, kind = _source(path=evidence)
    if reads and len(blocks) != 1:
        raise ValueError("Supply reads for one sample at a time")
    if pcr and (truth or kind != "table"):
        raise ValueError(
            "Supply PCR records only with a standalone evidence table and no truth set"
        )
    if kind != "table" and (truth or settings or background or screen_calls):
        raise ValueError("Benchmark archives use their own fixed reference profile and labels")
    size = sum(len(b.evidence) for b in blocks)
    if size > MAX_ROWS:
        raise ValueError(f"Split by whole samples. Maximum {MAX_ROWS} labels per report")
    answers = review.truth_sets(path=truth, samples=blocks) if truth else {}
    profile = {**DEFAULTS, **(settings or {})}
    samples = None
    if support and kind == "table" and not screen_calls and not settings and not background:
        try:
            with zipfile.ZipFile(support) as archive:
                manifest = _load(archive=archive, name="manifest.json")
                if (
                    manifest["schema"] != "kmersutra.support.1"
                    or manifest["evidence"] != hashes["evidence"]
                ):
                    raise ValueError("Different source for saved settings")
                saved = _load(archive=archive, name="rules.json", digest=manifest["rules"])
            # Pre-rc6 screens always used the hard dominance check.
            saved["settings"] = {rescore.FLAG: False, **saved["settings"]}
            proposed = _validated_samples(
                profile=saved["settings"],
                blocks=blocks,
                aliases=aliases,
                answers=answers,
                background=set(saved["background"]),
            )
            decisions = sorted(
                [b["id"], r["name"], r["clade"], r["baseline"][0]]
                for b in proposed
                for r in b["rows"]
            )
            if decisions != sorted(saved["calls"]):
                raise ValueError("Recovered rules disagree with the original calls")
            hashes["rules"] = manifest["rules"]
            samples = proposed
            profile = saved["settings"]
            kind = "recovered"
        except OPTIONAL_ERRORS as exc:
            LOG.warning("Original settings unavailable. Using standalone reference rules: %s", exc)
    if samples is None:
        samples = _validated_samples(
            profile=profile,
            blocks=blocks,
            aliases=aliases,
            answers=answers,
            background=background or set(),
        )
    facts = {(s["id"], r["name"], r["clade"]): r for s in samples for r in s["rows"]}
    if screen_calls:
        saved = rescore._parse(data=screen_calls.read_bytes(), label="calls", required=DECISION[:4])
        if sorted(tuple(r[k] for k in DECISION[:4]) for r in saved) != sorted(
            (*key, item["baseline"][0]) for key, item in facts.items()
        ):
            raise ValueError("Replay disagrees with the saved screen")
        kind = "screen"
    elif kind == "table":
        LOG.warning("Standalone reference replay. Supply the complete panel including zero rows.")
    if by_k:
        _by_k(path=by_k, facts=facts)
    if tracks:
        LOG.info("Checking positions and collecting complete per-ID hit counts")
        attach(
            path=read_hits,
            native=native_hits,
            facts=facts,
            include_ids=include_ids,
            reads=reads,
            read_ids=set(read_ids or []),
            read_format=read_format,
            include_bases=include_bases,
            references=references,
            max_reads=limit,
            max_spans=spans,
            max_total=MAX_TRACK_SPANS,
            join_support=bool(support and not references),
        )
    views = {}
    if pcr:
        views["pcr"] = pcr_comparison(path=pcr, samples={s["id"] for s in samples})
    if any(rescore._hash(path=src) != hashes[key] for key, src in sources.items() if src):
        raise ValueError("An input changed while building the report")
    if native_hits is not None and screen_calls is not None:
        hashes["read_hits"] = rescore._hash(
            path=screen_calls.parent / "read_level_species_kmer_hits.tsv.gz"
        )
    if references:
        message = (
            "External reference comparison. These occurrences do not establish panel provenance."
        )
    else:
        message = enrich(facts=facts, support=support, loci=panel_loci, hashes=hashes)
    if panel_counts is not None:
        _panel_counts(path=panel_counts, facts=facts, hashes=hashes)
    if any("panelMarkers" in r for r in facts.values()):
        # Keep the experimental decisions separate from the archived opening state.
        views["panel"] = []
        for sample in samples:
            rows = sample["rows"]
            views["panel"].append(
                assess(
                    rows=[
                        dict(r, sample_id=sample["id"], species_name=r["name"]) for r in rows
                    ],
                    species_map={r["name"]: r["species"] for r in rows},
                    background={r["name"] for r in rows if r["background"]},
                )
            )
    audit = dict(
        coordinates=message,
        version=__version__,
        kind=kind,
        sha256=hashes,
        rows=size,
        samples=len(samples),
        read_ids=include_ids,
        max_sequences=limit,
        max_intervals=spans,
        tracks=tracks,
        query_bases=include_bases,
        ids_requested=bool(read_ids),
        assemblies=[
            [item["id"], item["sha256"]]
            for row in facts.values()
            for item in row.get("assemblies", [])
        ],
        total_interval_limit=MAX_TRACK_SPANS,
    )
    content = dict(
        audit=audit,
        views=views,
        title=title,
        samples=samples,
        profiles=PROFILES,
        reference=profile,
        checks=review.CHECKS,
    )
    while True:
        payload = json.dumps(
            content, allow_nan=False, ensure_ascii=True, separators=(",", ":")
        ).replace("<", "\\u003c")
        if len(payload) <= rescore.LIMIT:
            break
        if not audit["assemblies"] or not panel_loci or references:
            raise ValueError("Report data exceed 64 MiB. Split by sample or omit read tracks")
        audit["coordinates"] = "Genome view omitted because the report exceeds 64 MiB."
        LOG.warning(audit["coordinates"])
        audit["assemblies"] = []
        hashes.pop("loci", None)
        for row in facts.values():
            row.pop("assemblies", None)
            row.pop("markers", None)
            for track in row["tracks"]:
                for span in track["spans"]:
                    del span[3:]
    page = files("kmersutra").joinpath("explorer.html").read_text(encoding="utf-8")
    for part in ("coordinates", "exports", "comparison"):
        section = files("kmersutra").joinpath(f"explorer_{part}.html").read_text(encoding="utf-8")
        page = page.replace(f"__{part.upper()}__", section)
    output.parent.mkdir(exist_ok=True, parents=True)
    with tempfile.TemporaryDirectory(dir=output.parent) as tmp:
        ready = Path(tmp) / "complete"
        ready.write_text(page.replace("__PAYLOAD__", payload), encoding="utf-8")
        os.link(ready, output)
    LOG.info("Wrote %s for %d sample(s) and %d rows", output, len(samples), size)
    return audit
