"""Hierarchical cascade screening for KmerSutra modules.

This module implements a sample-level cascade screen. A small broad-rank gate
panel is used to decide which taxonomic modules should be activated. Activated
modules are then screened with their more detailed genus/species panels. The
current implementation deliberately reuses the existing exact/fuzzy screening
engine so that hierarchical mode changes panel selection and reporting, not the
underlying k-mer matching semantics.
"""

from __future__ import annotations

import logging
from collections import defaultdict
from collections.abc import Iterable
from dataclasses import dataclass
from pathlib import Path

from kmersutra.build_panel import DiagnosticKmer
from kmersutra.io import read_tsv
from kmersutra.panel_cache import load_panel_with_cache
from kmersutra.screen_reads import (
    KmerHit,
    screen_file_for_panel_index,
    screen_file_for_species_kmers,
)

MODULE_MANIFEST_FIELDNAMES = [
    "module_id",
    "module_name",
    "rank",
    "parent_module_id",
    "gate_panel_path",
    "module_panel_path",
    "min_gate_unique_kmers",
    "min_gate_positive_sequences",
    "min_gate_k_values",
    "min_gate_best_k",
]

MODULE_ACTIVATION_FIELDNAMES = [
    "sample_id",
    "module_id",
    "module_name",
    "rank",
    "parent_module_id",
    "gate_panel_path",
    "module_panel_path",
    "gate_n_hits",
    "gate_unique_kmers",
    "gate_positive_sequences",
    "gate_k_values",
    "gate_best_k",
    "activated",
    "activation_reason",
]


@dataclass(frozen=True)
class ModuleDefinition:
    """Definition of a screenable KmerSutra taxonomic module.

    Attributes:
        module_id (str): Stable module identifier, for example ``apicomplexa`` or ``plasmodium``.
        module_name (str): Human-readable module name.
        rank (str): Taxonomic or organisational rank represented by the module.
        parent_module_id (str): Parent module identifier. Empty means root-level module.
        gate_panel_path (str): Optional broad-rank gate panel used to activate this module.
        module_panel_path (str): Detailed panel screened if the module is activated.
        min_gate_unique_kmers (int): Minimum unique gate k-mers required for activation.
        min_gate_positive_sequences (int): Minimum independent gate-positive reads/contigs required.
        min_gate_k_values (int): Minimum number of positive k values required.
        min_gate_best_k (int): Minimum longest positive k value required.
    """

    module_id: str
    module_name: str
    rank: str
    parent_module_id: str
    gate_panel_path: str
    module_panel_path: str
    min_gate_unique_kmers: int = 1
    min_gate_positive_sequences: int = 1
    min_gate_k_values: int = 1
    min_gate_best_k: int = 0

    @classmethod
    def from_record(
        cls,
        *,
        record: dict[str, str],
        manifest_dir: Path,
    ) -> "ModuleDefinition":
        """Create a module definition from a manifest record.

        Args:
            record: Manifest row.
            manifest_dir: Directory used to resolve relative panel paths.

        Returns:
            Parsed module definition.

        Raises:
            ValueError: If required identifiers or panel paths are missing.
        """
        module_id = record.get("module_id", "").strip()
        if not module_id:
            raise ValueError("Module manifest row is missing module_id")

        gate_panel = _resolve_optional_path(
            value=record.get("gate_panel_path", ""),
            base_dir=manifest_dir,
        )
        module_panel = _resolve_optional_path(
            value=record.get("module_panel_path", ""),
            base_dir=manifest_dir,
        )
        if not gate_panel and not module_panel:
            raise ValueError(
                f"Module {module_id} must define gate_panel_path, module_panel_path, or both"
            )

        return cls(
            module_id=module_id,
            module_name=record.get("module_name", module_id).strip() or module_id,
            rank=record.get("rank", "module").strip() or "module",
            parent_module_id=record.get("parent_module_id", "").strip(),
            gate_panel_path=gate_panel,
            module_panel_path=module_panel,
            min_gate_unique_kmers=_parse_positive_int(
                value=record.get("min_gate_unique_kmers", ""),
                default=1,
                name="min_gate_unique_kmers",
            ),
            min_gate_positive_sequences=_parse_positive_int(
                value=record.get("min_gate_positive_sequences", ""),
                default=1,
                name="min_gate_positive_sequences",
            ),
            min_gate_k_values=_parse_positive_int(
                value=record.get("min_gate_k_values", ""),
                default=1,
                name="min_gate_k_values",
            ),
            min_gate_best_k=_parse_non_negative_int(
                value=record.get("min_gate_best_k", ""),
                default=0,
                name="min_gate_best_k",
            ),
        )


def _parse_positive_int(*, value: object, default: int, name: str) -> int:
    """Parse a positive integer with a default.

    Args:
        value: Value to parse or normalise.
        default: Value to use for missing input.
        name: Name of the field to include in validation errors.

    Returns:
        Validated positive integer, using the default for a blank value.
    """
    parsed = default if value in (None, "") else int(str(value))
    if parsed <= 0:
        raise ValueError(f"{name} must be positive")
    return parsed


def _parse_non_negative_int(*, value: object, default: int, name: str) -> int:
    """Parse a non-negative integer with a default.

    Args:
        value: Value to parse or normalise.
        default: Value to use for missing input.
        name: Name of the field to include in validation errors.

    Returns:
        Validated non-negative integer, using the default for a blank value.
    """
    parsed = default if value in (None, "") else int(str(value))
    if parsed < 0:
        raise ValueError(f"{name} must be zero or greater")
    return parsed


def _resolve_optional_path(*, value: str | None, base_dir: Path) -> str:
    """Resolve an optional manifest path.

    Args:
        value: Value to parse or normalise.
        base_dir: Directory against which relative paths are resolved.

    Returns:
        Absolute path string or an empty string if unspecified.
    """
    if value is None or not str(value).strip():
        return ""
    path = Path(str(value).strip())
    if not path.is_absolute():
        path = base_dir / path
    return str(path)


def load_module_manifest(*, manifest_path: str | Path) -> list[ModuleDefinition]:
    """Load a hierarchical module manifest.

    Args:
        manifest_path: Module manifest TSV.

    Returns:
        Parsed modules in manifest order.

    Raises:
        FileNotFoundError: If the manifest or referenced panels are missing.
        ValueError: If the manifest is empty, malformed, or contains duplicate module IDs.
    """
    path = Path(manifest_path)
    if not path.is_file() or path.stat().st_size == 0:
        raise FileNotFoundError(f"Module manifest is missing or empty: {path}")

    records = read_tsv(input_path=path)
    if not records:
        raise ValueError(f"Module manifest contains no modules: {path}")

    modules = [
        ModuleDefinition.from_record(record=record, manifest_dir=path.parent) for record in records
    ]
    module_ids = [module.module_id for module in modules]
    duplicates = sorted({module_id for module_id in module_ids if module_ids.count(module_id) > 1})
    if duplicates:
        raise ValueError(f"Duplicate module_id values in manifest: {', '.join(duplicates)}")

    known_ids = set(module_ids)
    for module in modules:
        if module.parent_module_id and module.parent_module_id not in known_ids:
            raise ValueError(
                f"Module {module.module_id} references unknown parent_module_id "
                f"{module.parent_module_id}"
            )
        for panel_path in [module.gate_panel_path, module.module_panel_path]:
            if panel_path and not Path(panel_path).is_file():
                raise FileNotFoundError(
                    f"Panel path for module {module.module_id} is missing: {panel_path}"
                )
    return modules


def order_modules_by_parentage(*, modules: list[ModuleDefinition]) -> list[ModuleDefinition]:
    """Return modules sorted so parents are screened before children.

    Args:
        modules: Parsed module definitions.

    Returns:
        Modules sorted by parent depth and then module identifier.

    Raises:
        ValueError: If a cyclic parent relationship is detected.
    """
    by_id = {module.module_id: module for module in modules}
    visiting: set[str] = set()
    depth_cache: dict[str, int] = {}

    def depth(module_id: str) -> int:
        """Count parent links and reject cycles in the module graph.

        Args:
            module_id: Unique identifier of the module being processed.

        Returns:
            Number of parent links between this module and its root.
        """
        if module_id in depth_cache:
            return depth_cache[module_id]
        if module_id in visiting:
            raise ValueError("Cyclic module parent relationship detected")
        visiting.add(module_id)
        module = by_id[module_id]
        if not module.parent_module_id:
            value = 0
        else:
            value = depth(module.parent_module_id) + 1
        visiting.remove(module_id)
        depth_cache[module_id] = value
        return value

    return sorted(modules, key=lambda module: (depth(module.module_id), module.module_id))


def summarise_gate_hits(*, hits: Iterable[KmerHit]) -> dict[str, int]:
    """Summarise gate hits for module activation.

    Args:
        hits: Hits observed against a gate panel.

    Returns:
        Hit, unique-marker, independent-sequence, k-value and best-k summary.
    """
    hit_list = list(hits)
    unique_kmers = {hit.matched_kmer for hit in hit_list}
    positive_sequences = {hit.sequence_id for hit in hit_list}
    k_values = {int(hit.k) for hit in hit_list}
    return {
        "gate_n_hits": len(hit_list),
        "gate_unique_kmers": len(unique_kmers),
        "gate_positive_sequences": len(positive_sequences),
        "gate_k_values": len(k_values),
        "gate_best_k": max(k_values) if k_values else 0,
    }


def gate_summary_passes(*, module: ModuleDefinition, summary: dict[str, int]) -> bool:
    """Return whether a gate summary activates a module.

    Args:
        module: Module thresholds.
        summary: Gate hit summary from :func:`summarise_gate_hits`.

    Returns:
        True when all module activation thresholds are met.
    """
    return (
        summary["gate_unique_kmers"] >= module.min_gate_unique_kmers
        and summary["gate_positive_sequences"] >= module.min_gate_positive_sequences
        and summary["gate_k_values"] >= module.min_gate_k_values
        and summary["gate_best_k"] >= module.min_gate_best_k
    )


def unique_hits(*, hits: Iterable[KmerHit]) -> list[KmerHit]:
    """Deduplicate hits produced by overlapping gate and module panels.

    Args:
        hits: Candidate hit records.

    Returns:
        First-seen unique hits in deterministic insertion order.
    """
    seen: set[tuple[object, ...]] = set()
    output: list[KmerHit] = []
    for hit in hits:
        key = (
            hit.sample_id,
            hit.sequence_id,
            hit.sequence_type,
            hit.k,
            hit.query_position,
            hit.matched_kmer,
            hit.query_kmer,
            hit.mismatches,
            hit.panel_type,
            hit.species_name,
            hit.clade,
            hit.evidence_taxid,
            hit.evidence_name,
            hit.evidence_rank,
        )
        if key in seen:
            continue
        seen.add(key)
        output.append(hit)
    return output


@dataclass(frozen=True)
class HierarchicalScreenResult:
    """Result from hierarchical screening.

    Attributes:
        hits (list[KmerHit]): Combined gate and activated-module hits.
        activation_records (list[dict[str, object]]): Per-module activation summary records.
    """

    hits: list[KmerHit]
    activation_records: list[dict[str, object]]


def _module_cache_path(
    *,
    panel_path: str,
    panel_cache_path: str | Path | None,
) -> str | Path | None:
    """Resolve a safe cache path for a module panel.

    Args:
        panel_path: Panel TSV or TSV.GZ path.
        panel_cache_path: Optional base cache path. In module mode, panel-specific suffixes are
            derived from this path so modules do not overwrite each other's caches.

    Returns:
        Cache path specific to the panel, or None when caching is disabled.
    """
    if panel_cache_path is None:
        return None
    base = Path(panel_cache_path)
    safe_name = Path(panel_path).name.replace(".gz", "").replace(".tsv", "")
    return base.with_name(f"{base.stem}.{safe_name}{base.suffix}")


def _screen_panel(
    *,
    input_path: str | Path,
    panel_path: str,
    sample_id: str,
    input_format: str,
    max_mismatches: int,
    fuzzy_min_k: int,
    threads: int,
    chunk_size: int,
    max_pending_chunks: int | None,
    panel_cache_path: str | Path | None,
    use_panel_cache: bool,
    write_panel_cache: bool,
    profile_records: list[dict[str, object]] | None,
    logger: logging.Logger | None,
) -> list[KmerHit]:
    """Screen one panel with cache handling suitable for module mode.

    Args:
        input_path: Source file.
        panel_path: Panel TSV or TSV.GZ path.
        sample_id: Sample identifier.
        input_format: Sequence format of the input records.
        max_mismatches: Maximum mismatches for fuzzy matching.
        fuzzy_min_k: Minimum k value eligible for fuzzy matching.
        threads: Number of worker processes.
        chunk_size: Number of records to process in one batch.
        max_pending_chunks: Maximum number of submitted chunks kept in the worker queue. If
            omitted, twice the worker count is used. This avoids materialising all chunks in memory
            for large FASTQ/FASTA files.
        panel_cache_path: Optional base cache path. In module mode, panel-specific suffixes are
            derived from this path so modules do not overwrite each other's caches.
        use_panel_cache: Use current panel caches when available.
        write_panel_cache: Write panel caches after TSV loading.
        profile_records: Optional profile sink.
        logger: Logger for progress messages and warnings.

    Returns:
        Hit records for the requested module panel.
    """
    return screen_file_for_species_kmers(
        fast_exact=False,
        input_path=input_path,
        panel_path=panel_path,
        sample_id=sample_id,
        input_format=input_format,
        max_mismatches=max_mismatches,
        fuzzy_min_k=fuzzy_min_k,
        threads=threads,
        chunk_size=chunk_size,
        max_pending_chunks=max_pending_chunks,
        panel_cache_path=_module_cache_path(
            panel_path=panel_path,
            panel_cache_path=panel_cache_path,
        ),
        use_panel_cache=use_panel_cache,
        write_panel_cache=write_panel_cache,
        profile_records=profile_records,
        logger=logger,
    )


def diagnostic_signature(*, diagnostic: DiagnosticKmer) -> tuple[str, ...]:
    """Return a stable signature for a diagnostic marker record.

    Args:
        diagnostic: Diagnostic marker from a panel index.

    Returns:
        Signature that can be matched back from a :class:`KmerHit`.
    """
    return (
        str(diagnostic.k),
        diagnostic.kmer,
        diagnostic.panel_type,
        diagnostic.species_name,
        diagnostic.clade,
        diagnostic.evidence_taxid,
        diagnostic.evidence_name,
        diagnostic.evidence_rank,
    )


def hit_signature(*, hit: KmerHit) -> tuple[str, ...]:
    """Return the diagnostic-marker signature represented by a hit.

    Args:
        hit: Hit to sort.

    Returns:
        The diagnostic-marker signature represented by a hit.
    """
    return (
        str(hit.k),
        hit.matched_kmer,
        hit.panel_type,
        hit.species_name,
        hit.clade,
        hit.evidence_taxid,
        hit.evidence_name,
        hit.evidence_rank,
    )


def merge_panel_indices(
    *,
    panel_indices: Iterable[dict[int, dict[str, list[DiagnosticKmer]]]],
) -> dict[int, dict[str, list[DiagnosticKmer]]]:
    """Merge multiple panel indices into one lookup index.

    Args:
        panel_indices: Panel indices to merge.

    Returns:
        Combined panel index. Duplicate diagnostic records for the same k-mer are collapsed using
            their stable diagnostic signature.
    """
    merged: dict[int, dict[str, list[DiagnosticKmer]]] = defaultdict(lambda: defaultdict(list))
    seen: set[tuple[str, ...]] = set()
    for panel_index in panel_indices:
        for k, kmer_map in panel_index.items():
            for kmer, diagnostics in kmer_map.items():
                for diagnostic in diagnostics:
                    key = diagnostic_signature(diagnostic=diagnostic)
                    if key in seen:
                        continue
                    seen.add(key)
                    merged[int(k)][kmer].append(diagnostic)
    return {int(k): dict(kmer_map) for k, kmer_map in merged.items()}


def _load_panel_index_for_hierarchical(
    *,
    panel_path: str,
    panel_cache_path: str | Path | None,
    use_panel_cache: bool,
    write_panel_cache: bool,
    logger: logging.Logger | None,
) -> dict[int, dict[str, list[DiagnosticKmer]]]:
    """Load one module panel with safe per-panel cache handling.

    Args:
        panel_path: Panel TSV or TSV.GZ path.
        panel_cache_path: Optional base cache path. In module mode, panel-specific suffixes are
            derived from this path so modules do not overwrite each other's caches.
        use_panel_cache: Use current panel caches when available.
        write_panel_cache: Write panel caches after TSV loading.
        logger: Logger for progress messages and warnings.

    Returns:
        Marker lookup indexed by length and sequence.
    """
    if logger:
        logger.info("Loading hierarchical panel: %s", panel_path)
    panel_index, source = load_panel_with_cache(
        panel_path=panel_path,
        cache_path=_module_cache_path(
            panel_path=panel_path,
            panel_cache_path=panel_cache_path,
        ),
        use_cache=use_panel_cache,
        write_cache=write_panel_cache,
    )
    if logger:
        n_keys = sum(len(kmer_map) for kmer_map in panel_index.values())
        logger.info(
            "Loaded hierarchical panel from %s with %d k values and %d keys",
            source,
            len(panel_index),
            n_keys,
        )
    return panel_index


def load_combined_gate_index(
    *,
    modules: list[ModuleDefinition],
    panel_cache_path: str | Path | None,
    use_panel_cache: bool,
    write_panel_cache: bool,
    logger: logging.Logger | None,
) -> tuple[dict[int, dict[str, list[DiagnosticKmer]]], dict[tuple[str, ...], set[str]]]:
    """Load all gate panels into one combined index.

    Returns a mapping from diagnostic signature to the module IDs whose gate
    panels contain that diagnostic marker. This allows gate hits from one file
    pass to be assigned back to the correct module activation summaries.

    Args:
        modules: Parsed module definitions.
        panel_cache_path: Optional base cache path. In module mode, panel-specific suffixes are
            derived from this path so modules do not overwrite each other's caches.
        use_panel_cache: Use current panel caches when available.
        write_panel_cache: Write panel caches after TSV loading.
        logger: Logger for progress messages and warnings.

    Returns:
        Combined lookup and the modules associated with each signature.
    """
    panel_indices = []
    signature_to_modules: dict[tuple[str, ...], set[str]] = defaultdict(set)
    for module in modules:
        if not module.gate_panel_path:
            continue
        panel_index = _load_panel_index_for_hierarchical(
            panel_path=module.gate_panel_path,
            panel_cache_path=panel_cache_path,
            use_panel_cache=use_panel_cache,
            write_panel_cache=write_panel_cache,
            logger=logger,
        )
        panel_indices.append(panel_index)
        for kmer_map in panel_index.values():
            for diagnostics in kmer_map.values():
                for diagnostic in diagnostics:
                    signature_to_modules[diagnostic_signature(diagnostic=diagnostic)].add(
                        module.module_id
                    )
    combined = merge_panel_indices(panel_indices=panel_indices)
    if logger:
        logger.info(
            "Prepared combined gate index from %d gate panel(s); %d k values; %d keys",
            len(panel_indices),
            len(combined),
            sum(len(kmer_map) for kmer_map in combined.values()),
        )
    return combined, dict(signature_to_modules)


def load_combined_module_index(
    *,
    modules: list[ModuleDefinition],
    active_module_ids: set[str],
    panel_cache_path: str | Path | None,
    use_panel_cache: bool,
    write_panel_cache: bool,
    logger: logging.Logger | None,
) -> dict[int, dict[str, list[DiagnosticKmer]]]:
    """Load activated module panels into one combined index.

    Args:
        modules: Parsed module definitions.
        active_module_ids: Identifiers of modules that passed the activation checks.
        panel_cache_path: Optional base cache path. In module mode, panel-specific suffixes are
            derived from this path so modules do not overwrite each other's caches.
        use_panel_cache: Use current panel caches when available.
        write_panel_cache: Write panel caches after TSV loading.
        logger: Logger for progress messages and warnings.

    Returns:
        Marker lookup for the activated modules.
    """
    panel_indices = []
    seen_paths: set[str] = set()
    for module in modules:
        if module.module_id not in active_module_ids or not module.module_panel_path:
            continue
        if module.module_panel_path in seen_paths:
            continue
        seen_paths.add(module.module_panel_path)
        panel_indices.append(
            _load_panel_index_for_hierarchical(
                panel_path=module.module_panel_path,
                panel_cache_path=panel_cache_path,
                use_panel_cache=use_panel_cache,
                write_panel_cache=write_panel_cache,
                logger=logger,
            )
        )
    combined = merge_panel_indices(panel_indices=panel_indices)
    if logger:
        logger.info(
            "Prepared combined activated-module index from %d module panel(s); "
            "%d k values; %d keys",
            len(panel_indices),
            len(combined),
            sum(len(kmer_map) for kmer_map in combined.values()),
        )
    return combined


def split_gate_hits_by_module(
    *,
    gate_hits: Iterable[KmerHit],
    signature_to_modules: dict[tuple[str, ...], set[str]],
) -> dict[str, list[KmerHit]]:
    """Assign combined gate hits back to module IDs.

    Args:
        gate_hits: Matches found in the combined gate panel.
        signature_to_modules: Mapping from marker signatures to the modules containing them.

    Returns:
        Lists of gate hits indexed by module identifier.
    """
    hits_by_module: dict[str, list[KmerHit]] = defaultdict(list)
    for hit in gate_hits:
        for module_id in signature_to_modules.get(hit_signature(hit=hit), set()):
            hits_by_module[module_id].append(hit)
    return dict(hits_by_module)


def screen_file_hierarchical(
    *,
    input_path: str | Path,
    module_manifest_path: str | Path,
    sample_id: str,
    input_format: str,
    decompressor: str = "python",
    max_mismatches: int = 0,
    fuzzy_min_k: int = 71,
    threads: int = 1,
    chunk_size: int = 1000,
    max_pending_chunks: int | None = None,
    panel_cache_path: str | Path | None = None,
    use_panel_cache: bool = False,
    write_panel_cache: bool = False,
    hierarchical_fail_open: bool = False,
    profile_records: list[dict[str, object]] | None = None,
    logger: logging.Logger | None = None,
) -> HierarchicalScreenResult:
    """Run sample-level hierarchical cascade screening.

    Args:
        input_path: Query FASTA/FASTQ path.
        module_manifest_path: Hierarchical module manifest TSV.
        sample_id: Sample identifier.
        input_format: Input format, either ``fastq`` or ``fasta``.
        decompressor: Text decompressor for gzip inputs. ``python`` preserves historical behaviour;
            ``pigz`` uses external pigz; ``auto`` uses pigz when available and falls back to Python
            gzip.
        max_mismatches: Maximum mismatches for fuzzy matching.
        fuzzy_min_k: Minimum k value eligible for fuzzy matching.
        threads: Worker count for each panel screen.
        chunk_size: Records per chunk.
        max_pending_chunks: Maximum queued chunks.
        panel_cache_path: Optional base cache path. In module mode, panel-specific suffixes are
            derived from this path so modules do not overwrite each other's caches.
        use_panel_cache: Use current panel caches when available.
        write_panel_cache: Write panel caches after TSV loading.
        hierarchical_fail_open: If no module passes its gate but weak gate evidence is observed,
            activate detailed module panels in fail-open mode. This preserves sensitivity for
            unresolved/novel signals while recording the reason.
        profile_records: Optional profile sink.
        logger: Logger.

    Returns:
        Combined hits and activation records.
    """
    modules = load_module_manifest(manifest_path=module_manifest_path)
    if logger:
        logger.info("Loaded %d hierarchical module definitions", len(modules))

    modules = order_modules_by_parentage(modules=modules)
    all_hits: list[KmerHit] = []
    activation_records: list[dict[str, object]] = []
    active_modules: set[str] = set()
    weak_gate_modules: set[str] = set()

    if logger:
        logger.info(
            "Running two-pass hierarchical cascade: combined gate screen followed "
            "by one combined activated-module screen"
        )

    gate_index, signature_to_modules = load_combined_gate_index(
        modules=modules,
        panel_cache_path=panel_cache_path,
        use_panel_cache=use_panel_cache,
        write_panel_cache=write_panel_cache,
        logger=logger,
    )
    if gate_index:
        if logger:
            logger.info("Screening combined gate index once for all modules")
        gate_hits = screen_file_for_panel_index(
            input_path=input_path,
            panel_index=gate_index,
            sample_id=sample_id,
            input_format=input_format,
            decompressor=decompressor,
            max_mismatches=max_mismatches,
            fuzzy_min_k=fuzzy_min_k,
            threads=threads,
            chunk_size=chunk_size,
            max_pending_chunks=max_pending_chunks,
            profile_records=profile_records,
            logger=logger,
        )
    else:
        gate_hits = []
        if logger:
            logger.info("No gate panels found in module manifest")
    all_hits.extend(gate_hits)
    gate_hits_by_module = split_gate_hits_by_module(
        gate_hits=gate_hits,
        signature_to_modules=signature_to_modules,
    )

    for module in modules:
        parent_active = not module.parent_module_id or module.parent_module_id in active_modules
        if not parent_active:
            summary = {
                "gate_n_hits": 0,
                "gate_unique_kmers": 0,
                "gate_positive_sequences": 0,
                "gate_k_values": 0,
                "gate_best_k": 0,
            }
            activation_records.append(
                _activation_record(
                    sample_id=sample_id,
                    module=module,
                    summary=summary,
                    activated=False,
                    reason="parent_not_active",
                )
            )
            continue

        if module.gate_panel_path:
            module_gate_hits = gate_hits_by_module.get(module.module_id, [])
            summary = summarise_gate_hits(hits=module_gate_hits)
            passes = gate_summary_passes(module=module, summary=summary)
            if module_gate_hits and not passes:
                weak_gate_modules.add(module.module_id)
        else:
            summary = {
                "gate_n_hits": 0,
                "gate_unique_kmers": 0,
                "gate_positive_sequences": 0,
                "gate_k_values": 0,
                "gate_best_k": 0,
            }
            passes = True

        if passes:
            active_modules.add(module.module_id)
            activation_records.append(
                _activation_record(
                    sample_id=sample_id,
                    module=module,
                    summary=summary,
                    activated=True,
                    reason="gate_passed" if module.gate_panel_path else "root_without_gate",
                )
            )
        else:
            activation_records.append(
                _activation_record(
                    sample_id=sample_id,
                    module=module,
                    summary=summary,
                    activated=False,
                    reason="gate_below_threshold",
                )
            )

    if hierarchical_fail_open and not active_modules and weak_gate_modules:
        if logger:
            logger.info("Hierarchical fail-open activated because weak gate evidence was observed")
        for module in modules:
            if module.module_panel_path:
                active_modules.add(module.module_id)
                activation_records.append(
                    _activation_record(
                        sample_id=sample_id,
                        module=module,
                        summary={
                            "gate_n_hits": 0,
                            "gate_unique_kmers": 0,
                            "gate_positive_sequences": 0,
                            "gate_k_values": 0,
                            "gate_best_k": 0,
                        },
                        activated=True,
                        reason="fail_open_weak_gate_signal",
                    )
                )

    module_index = load_combined_module_index(
        modules=modules,
        active_module_ids=active_modules,
        panel_cache_path=panel_cache_path,
        use_panel_cache=use_panel_cache,
        write_panel_cache=write_panel_cache,
        logger=logger,
    )
    if module_index:
        if logger:
            logger.info("Screening combined activated-module index once")
        module_hits = screen_file_for_panel_index(
            input_path=input_path,
            panel_index=module_index,
            sample_id=sample_id,
            input_format=input_format,
            decompressor=decompressor,
            max_mismatches=max_mismatches,
            fuzzy_min_k=fuzzy_min_k,
            threads=threads,
            chunk_size=chunk_size,
            max_pending_chunks=max_pending_chunks,
            profile_records=profile_records,
            logger=logger,
        )
        all_hits.extend(module_hits)
    elif logger:
        logger.info("No activated module panels to screen")

    return HierarchicalScreenResult(
        hits=unique_hits(hits=all_hits),
        activation_records=activation_records,
    )


def _activation_record(
    *,
    sample_id: str,
    module: ModuleDefinition,
    summary: dict[str, int],
    activated: bool,
    reason: str,
) -> dict[str, object]:
    """Build one module activation record.

    Args:
        sample_id: Sample identifier.
        module: Module whose activation or contents are being evaluated.
        summary: Observed counts and support values for this module.
        activated: Whether the module passed the configured gate.
        reason: Explanation recorded for the activation decision.

    Returns:
        Row describing the module, evidence and activation decision.
    """
    return {
        "sample_id": sample_id,
        "module_id": module.module_id,
        "module_name": module.module_name,
        "rank": module.rank,
        "parent_module_id": module.parent_module_id,
        "gate_panel_path": module.gate_panel_path,
        "module_panel_path": module.module_panel_path,
        "gate_n_hits": summary["gate_n_hits"],
        "gate_unique_kmers": summary["gate_unique_kmers"],
        "gate_positive_sequences": summary["gate_positive_sequences"],
        "gate_k_values": summary["gate_k_values"],
        "gate_best_k": summary["gate_best_k"],
        "activated": str(bool(activated)),
        "activation_reason": reason,
    }
