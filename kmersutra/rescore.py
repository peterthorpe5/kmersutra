"""Reapply the native species caller and consolidation to saved, unfiltered evidence."""

from __future__ import annotations

import csv
import gzip
import hashlib
import io
import json
import logging
import math
import re
import tempfile
import zipfile
from dataclasses import dataclass
from importlib.resources import files
from pathlib import Path

from kmersutra import __version__
from kmersutra.call_consolidation import CONSOLIDATED_CALL_FIELDNAMES, consolidate_species_calls
from kmersutra.thresholds import (
    apply_species_call_preset,
    call_species_presence,
    mixed_marker_floor,
)

LOG = logging.getLogger(__name__)
EVIDENCE = "sample_species_kmer_evidence.tsv"
CALLS = "species_detection_calls.tsv"
COUNTS = (
    "n_hits",
    "n_unique_kmers",
    "n_positive_sequences",
    "n_k_values_positive",
    "best_k",
    "n_exact_hits",
    "n_fuzzy_hits",
)
MINIMA = {
    "min_unique_kmers": 1,
    "min_positive_sequences": 1,
    "min_k_values_positive": 1,
    "min_best_k": 0,
    "min_exact_hits": 0,
    "min_total_hits": 0,
}
GLOBAL = "min_mixed_species_fraction"
GENUS = "same_genus_reportable_min_fraction"
FLAG = "flag_dominance"
FRACTIONS = {GLOBAL, GENUS, "min_confidence_score", "max_conflict_ratio"}
PRESETS = ("lineage_aware", "conservative", "strict")
LIMIT = 64 * 1024 * 1024
MAX_SCENARIOS = 256
MAX_ROWS = 250_000


@dataclass(frozen=True)
class Sample:
    """Retain a whole sample, optional metadata and the original benchmark decisions.

    Attributes:
        name: Sample ID shared by every evidence row.
        evidence: Per-species measurements including species with no hits.
        platform: Platform supplied by the archived protocol, if present.
        community: Identifier of the mock mixture, if present.
        taxids: Authoritative mapping from species names to identifiers.
        expected: Community members identified by taxid, or None for an unlabelled run.
        original: Saved calls keyed by species for the baseline audit.
        controls: Reference report sets keyed by predeclared preset.
    """

    name: str
    evidence: list[dict]
    platform: str = ""
    community: str = ""
    taxids: dict | None = None
    expected: frozenset[str] | None = None
    original: dict | None = None
    controls: dict | None = None


def _parse(
    *, data: bytes, label: str, required: tuple[str, ...], allow_empty: bool = False
) -> list[dict[str, str]]:
    """Read a strict rectangular UTF-8 TSV without silently replacing fields.

    Args:
        data: Uncompressed bytes.
        label: Table name for diagnostics.
        required: Fields needed for this table.
        allow_empty: Accept a header alone for optional per-length hit data.

    Returns:
        Non-empty rows indexed by header names.

    Raises:
        ValueError: The table contains a NUL byte or fails the column or row checks.
    """
    # Python 3.10's CSV reader rejects NUL before returning the affected row.
    # Check the entire input first so headers and values follow the same rule.
    offset = data.find(b"\x00")
    if offset >= 0:
        raise ValueError(f"{label} contains a NUL byte at offset {offset}")
    stream = io.StringIO(data.decode("utf-8-sig"), newline="")
    reader = csv.DictReader(stream, delimiter="\t", strict=True)
    header = reader.fieldnames or []
    if not set(required).issubset(header) or len(set(header)) != len(header) or "" in header:
        raise ValueError(f"{label} has missing or duplicate columns. Required {required}")
    result = []
    for row in reader:
        if None in row or None in row.values():
            raise ValueError(f"{label} line {reader.line_num} is malformed")
        result.append(row)
    if not result and not allow_empty:
        raise ValueError(f"{label} has no data")
    return result


def _index(*, rows: list[dict], field: str) -> dict[str, dict]:
    """Index rows while rejecting ambiguous keys.

    Args:
        rows: A collection with one row per item.
        field: Identifier column.

    Returns:
        Rows keyed by unique non-empty identifiers.
    """
    items = {row[field]: row for row in rows}
    if len(items) != len(rows) or any(not key.strip() or key != key.strip() for key in items):
        raise ValueError(f"Empty, padded or duplicate {field}")
    return items


def _evidence(*, data: bytes, split_clades: bool = False) -> dict[str, list[dict]]:
    """Check count invariants before processing a complete set of species per sample.

    Args:
        data: Original species evidence as TSV bytes.
        split_clades: Permit distinct clades for a name in row-preserving viewers only.

    Returns:
        Measurements grouped by sample without carrying any derived calls forward.
    """
    fields = ("sample_id", "species_name", "clade", *COUNTS)
    rows = _parse(data=data, label=EVIDENCE, required=fields)
    grouped = {}
    if "call" in rows[0] or "report_layer" in rows[0]:
        raise ValueError("Use the full species evidence table, not a filtered calls file")
    for source in rows:
        row = {k: source[k] for k in fields}
        sample = row["sample_id"]
        if (
            not sample.strip()
            or sample.strip() != sample
            or any(not row[field].isdecimal() for field in COUNTS)
        ):
            raise ValueError(
                f"Invalid sample ID or count in {EVIDENCE}. Use non-negative integers."
            )
        hits, unique, reads, lengths, best, exact, fuzzy = (int(row[k]) for k in COUNTS)
        if (
            hits != exact + fuzzy
            or not lengths <= unique <= hits
            or reads > hits
            or bool(hits) != bool(min(unique, reads, lengths, best))
            or (hits == 0 and best)
        ):
            raise ValueError(f"Inconsistent counts for {sample} {row['species_name']}")
        grouped.setdefault(sample, []).append(row)
    for group in grouped.values():
        if split_clades:
            keys = {(r["species_name"], r["clade"]) for r in group}
            if len(keys) != len(group) or any(not n or n.strip() != n for n, _ in keys):
                raise ValueError("Empty, padded or duplicate species and clade key")
        else:
            _index(rows=group, field="species_name")
    return grouped


def _member(*, archive: zipfile.ZipFile, name: str, expected: str | None = None) -> bytes:
    """Read one bounded data member in memory without extracting or executing code.

    Args:
        archive: Open benchmark archive.
        name: Exact member name.
        expected: Optional SHA-256 from the benchmark plan or the sample marker.

    Returns:
        Member contents after integrity checks.
    """
    try:
        info = archive.getinfo(name)
    except KeyError as exc:
        raise ValueError(f"Missing benchmark member {name}") from exc
    if info.file_size > LIMIT:
        raise ValueError(f"{name} exceeds the 64 MiB per-table limit")
    data = archive.read(info)
    if expected is not None and hashlib.sha256(data).hexdigest() != expected:
        raise ValueError(f"Checksum mismatch for {name}")
    return data


def _labels(*, value: str) -> set[str]:
    """Read a benchmark label set.

    Args:
        value: Pipe-delimited taxids from one archived metric.

    Returns:
        Distinct taxids, including an empty set for an empty field.
    """
    items = value.split("|") if value else []
    if len(items) != len(set(items)) or any(not item.isdecimal() for item in items):
        raise ValueError("Expected distinct numeric taxids in archived results")
    return set(items)


def _archived(*, archive: zipfile.ZipFile) -> tuple[list[Sample], str]:
    """Read the independent benchmark and attach its immutable scoring controls.

    Args:
        archive: Open results ZIP produced by the independent report.

    Returns:
        All samples in design order and the SHA-256 of the archived plan.
    """
    if len(archive.namelist()) != len(set(archive.namelist())):
        raise ValueError("Duplicate member in input ZIP")
    plan = _member(archive=archive, name="plan.json")
    hashes = json.loads(plan)["files"]

    def design(*, file: str, required: tuple[str, ...]) -> list[dict]:
        """Read one checksum-protected protocol table.

        Args:
            file: TSV basename.
            required: Required fields.

        Returns:
            Parsed design records.
        """
        key = f"design/{file}.tsv"
        data = _member(archive=archive, name=f"protocol/{key}", expected=str(hashes[key]))
        return _parse(data=data, label=key, required=required)

    runs = design(file="runs", required=("sample", "platform", "community"))
    refs = design(file="references", required=("species", "taxid"))
    truth = design(file="truth", required=("community", "taxid"))
    names = {key: r["taxid"] for key, r in _index(rows=refs, field="species").items()}
    _index(rows=refs, field="taxid")
    if any(not t.isdecimal() for t in names.values()):
        raise ValueError("The reference table needs numeric taxids")
    metrics = _parse(
        data=_member(archive=archive, name="settings.tsv"),
        label="settings.tsv",
        required=(
            "sample",
            "method",
            "setting",
            "recovered_taxids",
            "additional_taxids",
            "missed_taxids",
        ),
    )
    samples = []
    for sample, run in _index(rows=runs, field="sample").items():
        if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", sample):
            raise ValueError("Unsafe sample name in design")
        folder = f"{sample}/ks/"
        stamp = json.loads(_member(archive=archive, name=folder + "complete.json"))
        groups = _evidence(
            data=_member(archive=archive, name=folder + EVIDENCE, expected=str(stamp[EVIDENCE]))
        )
        calls = _parse(
            data=_member(archive=archive, name=folder + CALLS, expected=str(stamp[CALLS])),
            label=CALLS,
            required=tuple(CONSOLIDATED_CALL_FIELDNAMES),
        )
        original = _index(rows=calls, field="species_name")
        if (
            set(groups) != {sample}
            or {r["species_name"] for r in groups[sample]} != set(names)
            or set(original) != set(names)
        ):
            raise ValueError(f"Incomplete species panel or incorrect sample for {sample}")
        members = [r for r in truth if r["community"] == run["community"]]
        expected = frozenset(_index(rows=members, field="taxid"))
        if not expected or not expected.issubset(names.values()):
            raise ValueError(f"Invalid or empty truth set for {sample}")
        controls = {}
        for preset in PRESETS:
            matches = [
                r
                for r in metrics
                if r["sample"] == sample and r["method"] == "KmerSutra" and r["setting"] == preset
            ]
            if len(matches) != 1:
                raise ValueError(f"Expected one score for {sample} {preset}")
            hit, extra, miss = (
                _labels(value=matches[0][k])
                for k in ("recovered_taxids", "additional_taxids", "missed_taxids")
            )
            if hit & miss or (hit | miss) != expected or extra & expected:
                raise ValueError(f"Inconsistent benchmark labels for {sample} {preset}")
            controls[preset] = hit | extra
        samples.append(
            Sample(
                name=sample,
                evidence=groups[sample],
                platform=run["platform"],
                community=run["community"],
                taxids=names,
                expected=expected,
                original=original,
                controls=controls,
            )
        )
    return samples, hashlib.sha256(plan).hexdigest()


def load_source(*, source: Path) -> tuple[list[Sample], str]:
    """Load a v7 archive or a native, unfiltered per-species TSV.

    Args:
        source: Benchmark ZIP, TSV or gzipped TSV.

    Returns:
        Input samples and the benchmark plan hash if available.
    """
    if source.suffix.lower() == ".zip":
        with zipfile.ZipFile(source) as archive:
            return _archived(archive=archive)
    opener = gzip.open if source.suffix.lower() == ".gz" else open
    with opener(source, "rb") as handle:
        data = handle.read(LIMIT + 1)
    if len(data) > LIMIT:
        raise ValueError("Input table exceeds the 64 MiB limit")
    LOG.warning(
        "Standalone evidence. Supply the complete panel including zero-hit rows. No truth or archived calls assumed."
    )
    return [Sample(name=k, evidence=v) for k, v in _evidence(data=data).items()], ""


def _number(*, field: str, text: str) -> int | float | bool:
    """Convert and range-check a supported override.

    Args:
        field: Calling or consolidation parameter.
        text: User-supplied value.

    Returns:
        Integer support floor, finite fraction or explicit switch.
    """
    if field == FLAG:
        if text not in ("0", "1"):
            raise ValueError("flag_dominance must be 0 or 1")
        return text == "1"
    if field in MINIMA:
        if not text.isdecimal() or int(text) < MINIMA[field]:
            raise ValueError(f"{field} must be an integer >= {MINIMA[field]}")
        return int(text)
    value = float(text)
    if not math.isfinite(value) or not 0 <= value <= 1:
        raise ValueError(f"{field} must be a fraction between 0 and 1")
    return value


def scenarios(*, grid: Path | None = None) -> list[dict]:
    """Resolve explicit partial overrides without combining unrequested values.

    Args:
        grid: Optional named-row TSV. Blanks inherit the selected preset.

    Returns:
        Three comparison presets followed by the exploratory rows.
    """
    rows = [
        {"name": f"mixed_{i:02d}", "preset": "lineage_aware", GLOBAL: str(i / 100)}
        for i in range(1, 25)
    ]
    if grid is not None:
        if grid.stat().st_size > 1024 * 1024:
            raise ValueError("Grid exceeds the 1 MiB setting table limit")
        rows = _parse(data=grid.read_bytes(), label="grid", required=("name", "preset"))
        if any(r.get("max_conflict_ratio", "").strip() for r in rows):
            LOG.warning(
                "max_conflict_ratio has no effect with mixed calls enabled. "
                "This scan always uses mixed calls."
            )
        unknown = set(rows[0]) - {"name", "preset", FLAG, *MINIMA, *FRACTIONS}
        if unknown:
            raise ValueError(
                f"Unsupported settings {sorted(unknown)}. Matching requires a new screen."
            )
    if len(rows) + len(PRESETS) > MAX_SCENARIOS:
        raise ValueError(f"Maximum {MAX_SCENARIOS} settings including controls")
    profiles = []
    for row in [{"name": k, "preset": k} for k in PRESETS] + rows:
        if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]{0,63}", row["name"]):
            raise ValueError(
                "Use a short scenario name with letters, numbers, underscores or dashes"
            )
        params = apply_species_call_preset(preset_name=row["preset"])
        params[GENUS] = 0.05
        params[FLAG] = False
        for k, v in row.items():
            if k not in ("name", "preset") and v.strip():
                params[k] = _number(field=k, text=v.strip())
        profiles.append(dict(name=row["name"], preset=row["preset"], **params))
    _index(rows=profiles, field="name")
    return profiles


def evaluate(*, sample: Sample, profile: dict) -> tuple[dict, list[dict]]:
    """Recompute every call together, then score against the reference if present.

    Args:
        sample: One complete evidence table, with optional controls.
        profile: A resolved calling profile.

    Returns:
        One summary row and all species-level decisions.

    Raises:
        ValueError: A reconstructed control differs from the archived result.
    """
    name = profile["name"]
    params = {k: v for k, v in profile.items() if k not in ("name", "preset", GENUS, FLAG)}
    raw = call_species_presence(evidence_records=sample.evidence, **params)
    calls = consolidate_species_calls(
        species_calls=raw,
        same_genus_reportable_min_fraction=profile[GENUS],
        flag_dominance=profile.get(FLAG, False),
    )
    reported = set()
    for call in calls:
        species = call["species_name"]
        if name == "lineage_aware" and sample.original is not None:
            old = sample.original[species]
            for key in CONSOLIDATED_CALL_FIELDNAMES:
                if str(call[key]) != old[key]:
                    raise ValueError(f"Baseline changed for {sample.name} {species} in {key}")
        taxid = sample.taxids[species] if sample.taxids else ""
        if call["report_layer"] == "reportable_species":
            reported.add(taxid or species)
        call.update(
            scenario=name,
            taxid=taxid,
            expected=int(taxid in sample.expected) if sample.expected is not None else "",
        )
    if sample.controls is not None and name in PRESETS and reported != sample.controls[name]:
        raise ValueError(f"Control differs from archived {sample.name} {name}")
    passing = [int(r["n_unique_kmers"]) for r in raw if r["mixed_species_support_fraction"] > 0]
    strongest = max(passing, default=0)
    summary = dict(
        sample_id=sample.name,
        platform=sample.platform,
        community=sample.community,
        scenario=name,
        mixed_fraction=profile[GLOBAL],
        genus_fraction=profile[GENUS],
        flag_dominance=int(profile.get(FLAG, False)),
        strongest_passing_markers=strongest,
        effective_min_markers=max(
            profile["min_unique_kmers"],
            mixed_marker_floor(strongest=strongest, fraction=profile[GLOBAL]),
        ),
        reported=len(reported),
        expected="",
        recovered="",
        additional="",
        missed="",
        recall="",
        precision="",
        f1="",
    )
    if sample.expected is not None:
        expected = sample.expected
        hit = len(reported & expected)
        summary.update(
            expected=len(expected),
            recovered=hit,
            additional=len(reported - expected),
            missed=len(expected - reported),
            recall=round(hit / len(expected), 6),
            precision=round(hit / len(reported), 6) if reported else "NA",
            f1=round(2 * hit / (len(reported) + len(expected)), 6),
        )
    return summary, calls


def _write(*, dest: Path, rows: list[dict]) -> None:
    """Write a header and all records as UTF-8 tab-separated text.

    Args:
        dest: New TSV file.
        rows: Non-empty table.

    Returns:
        None.
    """
    with dest.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(
            stream, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


def _hash(*, path: Path) -> str:
    """Fingerprint one file for the run record.

    Args:
        path: Readable file.

    Returns:
        Lower-case SHA-256.
    """
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _html(*, profiles: list[dict], summaries: list[dict], calls: list[dict], audit: dict) -> str:
    """Embed precomputed decisions in a self-contained report without executable user input.

    Args:
        profiles: Fully resolved settings.
        summaries: Summary rows for each scenario.
        calls: Audited per-species results.
        audit: Input provenance and validation status.

    Returns:
        Offline HTML with data as escaped JSON.
    """
    template = files("kmersutra").joinpath("rescore.html").read_text(encoding="utf-8")
    keys = [
        "sample_id",
        "species_name",
        "taxid",
        "expected",
        "n_unique_kmers",
        "n_positive_sequences",
        "n_k_values_positive",
        "best_k",
        "n_exact_hits",
        "n_hits",
        "signal_confidence_score",
        "baseline_call",
        "baseline_layer",
    ]
    facts = [[c[k] for k in keys] for c in calls if c["scenario"] == "lineage_aware"]
    fields = [
        "pre_consolidation_call",
        "call",
        "report_layer",
        "consolidation_reason",
        "mixed_species_support_fraction",
        "change",
    ]
    decisions = [[c[k] for k in fields] for c in calls]
    data = dict(
        profiles=profiles,
        summaries=summaries,
        float_columns=["mixed_fraction", "genus_fraction", "recall", "precision", "f1"],
        audit=audit,
        keys=keys,
        fields=fields,
        facts=facts,
        decisions=decisions,
    )
    payload = json.dumps(data, ensure_ascii=True, allow_nan=False, separators=(",", ":")).replace(
        "<", "\\u003c"
    )
    return template.replace("__PAYLOAD__", payload)


def run(*, source: Path, output: Path, grid: Path | None = None) -> dict:
    """Run a bounded partial scan and publish the output only after every check succeeds.

    Args:
        source: Native species evidence or independent benchmark ZIP.
        output: New directory, never an existing run.
        grid: Optional table with named parameter changes.

    Returns:
        Audit metadata for this run.
    """
    if output.exists() or output.is_symlink():
        raise FileExistsError(f"Choose a new output directory. {output} already exists")
    stamp = _hash(path=source)
    grid_sha = _hash(path=grid) if grid else ""
    samples, plan = load_source(source=source)
    profiles = scenarios(grid=grid)
    size = sum(len(s.evidence) for s in samples)
    if size * len(profiles) > MAX_ROWS:
        raise ValueError(
            f"Use a smaller grid or separate whole samples. Maximum {MAX_ROWS} call rows"
        )
    LOG.info(
        "Replaying %d settings on %d samples and %d evidence rows",
        len(profiles),
        len(samples),
        size,
    )
    summaries = []
    all_calls = []
    baseline = {}
    for profile in profiles:
        for sample in samples:
            summary, calls = evaluate(sample=sample, profile=profile)
            gains = losses = 0
            for row in calls:
                key = (sample.name, row["species_name"])
                old, layer = baseline.setdefault(key, (row["call"], row["report_layer"]))
                then = layer == "reportable_species"
                now = row["report_layer"] == "reportable_species"
                gains += int(now and not then)
                losses += int(then and not now)
                row.update(
                    baseline_call=old,
                    baseline_layer=layer,
                    change="added"
                    if now and not then
                    else "removed"
                    if then and not now
                    else "unchanged",
                )
            summaries.append(dict(**summary, added=gains, removed=losses))
            all_calls.extend(calls)
    if stamp != _hash(path=source) or (grid and grid_sha != _hash(path=grid)):
        raise ValueError("Input changed during the scan")
    audit = dict(
        schema=1,
        version=__version__,
        input_sha256=stamp,
        plan_sha256=plan,
        grid_sha256=grid_sha,
        samples=len(samples),
        evidence_rows=size,
        settings=len(profiles),
        verified_baseline_rows=size if plan else 0,
        verified_control_sets=len(samples) * 3 if plan else 0,
        reference_preset="lineage_aware",
        same_genus_default=0.05,
        labels_used_for_calling=False,
        raw_reads_processed=0,
        source_kind="benchmark" if plan else "native",
    )
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=output.parent) as tmp:
        stage = Path(tmp) / "complete"
        stage.mkdir()
        _write(dest=stage / "summary.tsv", rows=summaries)
        _write(
            dest=stage / "parameters.tsv",
            rows=[{**p, FLAG: int(p[FLAG])} for p in profiles],
        )
        _write(dest=stage / "calls.tsv", rows=all_calls)
        (stage / "index.html").write_text(
            _html(profiles=profiles, summaries=summaries, calls=all_calls, audit=audit),
            encoding="utf-8",
        )
        audit["sha256"] = {p.name: _hash(path=p) for p in sorted(stage.iterdir())}
        (stage / "audit.json").write_text(
            json.dumps(audit, indent=2, sort_keys=True) + "\n", encoding="utf-8"
        )
        if output.exists() or output.is_symlink():
            raise FileExistsError(f"Output now exists at {output}")
        stage.rename(output)
    LOG.info("Wrote %s. No read files or indices needed.", output / "index.html")
    return audit
