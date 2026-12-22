"""Consolidate KmerSutra species calls into reportable interpretation layers.

This module sits after raw species thresholding. It does not discard raw
species evidence. Instead, it labels dominated same-genus neighbours as
neighbour-lineage evidence and separates user-specified empirical-background
candidate taxa from ordinary off-target species calls.
"""

from __future__ import annotations

import logging
import math
import re
from collections import defaultdict
from collections.abc import Iterable, Mapping, Sequence
from pathlib import Path

REPORTABLE_SPECIES_CALLS = {
    "present_high_confidence",
    "present_in_mixed_sample",
    "mixed_species_present",
    "present",
}
BACKGROUND_CANDIDATE_CALL = "background_candidate_signal"
NEIGHBOUR_LINEAGE_CALL = "neighbour_lineage_evidence"
CONSOLIDATED_CALL_FIELDNAMES = [
    "sample_id",
    "species_name",
    "clade",
    "n_hits",
    "n_unique_kmers",
    "n_positive_sequences",
    "n_k_values_positive",
    "best_k",
    "n_exact_hits",
    "n_fuzzy_hits",
    "conflicting_unique_kmers",
    "conflict_ratio",
    "reportable_conflicting_unique_kmers",
    "reportable_conflict_ratio",
    "mixed_species_support_fraction",
    "confidence_score",
    "signal_confidence_score",
    "pre_consolidation_call",
    "call",
    "report_layer",
    "consolidation_reason",
    "taxon_genus",
    "primary_species",
    "primary_unique_kmers",
    "primary_to_candidate_unique_margin",
    "primary_to_candidate_unique_ratio",
    "primary_to_candidate_unique_fraction",
    "same_genus_reportable_min_fraction",
    "is_background_candidate",
]


def normalise_taxon_name(*, value: object) -> str:
    """Normalise a taxon label for robust matching.

    Args:
        value: Raw taxon label.

    Returns:
        Lower-case, whitespace-normalised taxon label.
    """
    if value is None:
        return ""
    text = str(value).replace("_", " ").strip().lower()
    text = re.sub(r"\s+", " ", text)
    return text


def extract_genus(*, species_name: object) -> str:
    """Extract the first binomial token as a genus proxy.

    Args:
        species_name: Raw species name.

    Returns:
        Normalised genus token, or an empty string when unavailable.
    """
    label = normalise_taxon_name(value=species_name)
    if not label:
        return ""
    return label.split(" ", maxsplit=1)[0]


def numeric_value(*, row: Mapping[str, object], key: str, default: float = 0.0) -> float:
    """Return a numeric field from a row with defensive coercion.

    Args:
        row: Input record.
        key: Field to parse.
        default: Value returned for missing, blank or unparsable fields.

    Returns:
        Parsed value.
    """
    value = row.get(key, default)
    if value in (None, ""):
        return default
    try:
        parsed = float(value)
    except (TypeError, ValueError):
        return default
    if math.isnan(parsed):
        return default
    return parsed


def read_taxon_list(*, path: str | Path | None) -> list[str]:
    """Read one taxon label per line from a text file.

    Args:
        path: Optional file path.

    Returns:
        Normalised taxon labels, preserving first-seen order.

    Raises:
        FileNotFoundError: If a non-empty path is supplied but does not exist.
    """
    if path is None or str(path).strip() == "":
        return []
    input_path = Path(path)
    if not input_path.is_file():
        raise FileNotFoundError(f"Taxon list file not found: {input_path}")
    labels: list[str] = []
    seen: set[str] = set()
    for line in input_path.read_text(encoding="utf-8").splitlines():
        if line.strip().startswith("#"):
            continue
        label = normalise_taxon_name(value=line)
        if not label or label in seen:
            continue
        seen.add(label)
        labels.append(label)
    return labels


def merge_background_taxa(
    *,
    background_candidate_taxa: Sequence[str] | None = None,
    background_candidate_file: str | Path | None = None,
) -> set[str]:
    """Merge background-candidate labels from CLI values and a file.

    Args:
        background_candidate_taxa: Taxon labels supplied directly.
        background_candidate_file: Optional text file with one taxon label per line.

    Returns:
        Normalised taxon labels.
    """
    labels = {
        normalise_taxon_name(value=label)
        for label in (background_candidate_taxa or [])
        if normalise_taxon_name(value=label)
    }
    labels.update(read_taxon_list(path=background_candidate_file))
    return labels


def is_reportable_species_call(*, call: object) -> bool:
    """Return whether a call label represents reportable species presence.

    Args:
        call: Call label.

    Returns:
        True for reportable species calls.
    """
    return str(call) in REPORTABLE_SPECIES_CALLS


def _rank_species_rows(*, rows: Sequence[dict[str, object]]) -> list[dict[str, object]]:
    """Sort species rows by descending support.

    Args:
        rows: Species-call rows.

    Returns:
        Ranked rows.
    """
    return sorted(
        rows,
        key=lambda row: (
            -numeric_value(row=row, key="n_unique_kmers"),
            -numeric_value(row=row, key="n_positive_sequences"),
            -numeric_value(row=row, key="best_k"),
            str(row.get("species_name", "")),
        ),
    )


def _dominates_candidate(
    *,
    primary: Mapping[str, object],
    candidate: Mapping[str, object],
    min_margin: int,
    min_ratio: float,
) -> tuple[bool, float, float]:
    """Return whether a primary species dominates a candidate species.

    Args:
        primary: Highest-supported same-genus species row.
        candidate: Candidate row being evaluated.
        min_margin: Minimum unique-k-mer margin for demotion.
        min_ratio: Minimum primary/candidate unique-k-mer ratio for demotion.

    Returns:
        Whether the candidate is dominated, the margin and the ratio.
    """
    primary_unique = numeric_value(row=primary, key="n_unique_kmers")
    candidate_unique = numeric_value(row=candidate, key="n_unique_kmers")
    margin = primary_unique - candidate_unique
    if candidate_unique <= 0:
        ratio = math.inf if primary_unique > 0 else 0.0
    else:
        ratio = primary_unique / candidate_unique
    return margin >= min_margin and ratio >= min_ratio, margin, ratio


def consolidate_species_calls(
    *,
    species_calls: Iterable[Mapping[str, object]],
    background_candidate_taxa: Sequence[str] | set[str] | None = None,
    demote_same_genus_neighbours: bool = True,
    flag_dominance: bool = False,
    dominant_species_min_margin: int = 25,
    dominant_species_min_ratio: float = 2.0,
    same_genus_reportable_min_fraction: float = 0.0,
    logger: logging.Logger | None = None,
) -> list[dict[str, object]]:
    """Consolidate raw species calls into reportable interpretation layers.

    Args:
        species_calls: Raw species-call rows from thresholding.
        background_candidate_taxa: Taxa treated as plausible empirical-background candidates rather
            than ordinary off-target species calls.
        demote_same_genus_neighbours: Whether to demote dominated same-genus reportable species
            calls to neighbouring-lineage evidence.
        flag_dominance: Retain a reportable row with a warning when only the gap
            and ratio rule would withhold it. All other checks still apply.
        dominant_species_min_margin: Minimum unique-k-mer margin required for same-genus demotion.
        dominant_species_min_ratio: Minimum primary/candidate unique-k-mer ratio required for
            demotion.
        same_genus_reportable_min_fraction: Optional co-dominance gate for same-genus reportable
            species. When set above zero, a non-primary same-genus species must have at least this
            fraction of the primary species unique-k-mer support to remain a reportable species
            call. Species below the fraction are retained as ``neighbour_lineage_evidence`` rather
            than discarded. The default of zero preserves existing behaviour.
        logger: Optional logger for summary messages.

    Returns:
        Consolidated call rows. The original call is retained in ``pre_consolidation_call`` and the
            reportable call is written to ``call``.
    """
    if type(flag_dominance) is not bool or (flag_dominance and not demote_same_genus_neighbours):
        raise ValueError("flag_dominance requires a boolean and an active genus review")
    if not 0.0 <= same_genus_reportable_min_fraction <= 1.0:
        raise ValueError("same_genus_reportable_min_fraction must be between 0 and 1")
    background_taxa = {
        normalise_taxon_name(value=taxon) for taxon in (background_candidate_taxa or [])
    }
    rows = [dict(row) for row in species_calls]
    by_sample_genus: dict[tuple[str, str], list[dict[str, object]]] = defaultdict(list)
    for row in rows:
        sample_id = str(row.get("sample_id", ""))
        genus = extract_genus(species_name=row.get("species_name", ""))
        if sample_id and genus:
            by_sample_genus[(sample_id, genus)].append(row)

    primary_by_sample_genus: dict[tuple[str, str], dict[str, object]] = {}
    for key, group in by_sample_genus.items():
        reportable = [row for row in group if is_reportable_species_call(call=row.get("call"))]
        if reportable:
            primary_by_sample_genus[key] = _rank_species_rows(rows=reportable)[0]

    output: list[dict[str, object]] = []
    demoted = 0
    fraction_demoted = 0
    flagged = 0
    background = 0
    for row in rows:
        species_name = str(row.get("species_name", ""))
        taxon_norm = normalise_taxon_name(value=species_name)
        sample_id = str(row.get("sample_id", ""))
        genus = extract_genus(species_name=species_name)
        original_call = str(row.get("call", ""))
        call = original_call
        report_layer = "raw_species_evidence"
        reason = "unchanged"
        primary_species = ""
        primary_unique = ""
        margin_value: float | str = ""
        ratio_value: float | str = ""
        fraction_value: float | str = ""
        is_background = taxon_norm in background_taxa

        if is_background and is_reportable_species_call(call=original_call):
            call = BACKGROUND_CANDIDATE_CALL
            report_layer = "background_candidate"
            reason = "taxon_supplied_as_empirical_background_candidate"
            background += 1
        elif demote_same_genus_neighbours and is_reportable_species_call(call=original_call):
            primary = primary_by_sample_genus.get((sample_id, genus))
            if primary is not None and str(primary.get("species_name", "")) != species_name:
                dominated, margin, ratio = _dominates_candidate(
                    primary=primary,
                    candidate=row,
                    min_margin=dominant_species_min_margin,
                    min_ratio=dominant_species_min_ratio,
                )
                primary_species = str(primary.get("species_name", ""))
                primary_unique = int(numeric_value(row=primary, key="n_unique_kmers"))
                candidate_unique = numeric_value(row=row, key="n_unique_kmers")
                margin_value = round(margin, 4)
                ratio_value = "inf" if math.isinf(ratio) else round(ratio, 4)
                if primary_unique <= 0:
                    fraction = 0.0
                else:
                    fraction = candidate_unique / primary_unique
                fraction_value = round(fraction, 4)
                if (
                    same_genus_reportable_min_fraction > 0
                    and fraction < same_genus_reportable_min_fraction
                ):
                    call = NEIGHBOUR_LINEAGE_CALL
                    report_layer = "neighbour_lineage_evidence"
                    reason = "below_same_genus_reportable_fraction"
                    demoted += 1
                    fraction_demoted += 1
                elif dominated and flag_dominance:
                    report_layer = "reportable_species"
                    reason = "same_genus_dominance_flagged"
                    flagged += 1
                elif dominated:
                    call = NEIGHBOUR_LINEAGE_CALL
                    report_layer = "neighbour_lineage_evidence"
                    reason = "dominated_same_genus_neighbour"
                    demoted += 1
                else:
                    report_layer = "reportable_species"
                    reason = "co_dominant_or_insufficiently_dominated_species"
            else:
                report_layer = "reportable_species"
                reason = "primary_species_for_sample_genus"
        elif is_reportable_species_call(call=original_call):
            report_layer = "reportable_species"
            reason = "same_genus_demotion_disabled"
        elif call in {
            "neighbour_lineage_evidence",
            "observed_below_threshold",
            "present_low_confidence",
        }:
            report_layer = "lineage_context"
            reason = "non_reportable_species_context"
        elif call == "not_detected":
            report_layer = "not_detected"
            reason = "no_reportable_signal"

        row["pre_consolidation_call"] = original_call
        row["call"] = call
        row["report_layer"] = report_layer
        row["consolidation_reason"] = reason
        row["taxon_genus"] = genus
        row["primary_species"] = primary_species
        row["primary_unique_kmers"] = primary_unique
        row["primary_to_candidate_unique_margin"] = margin_value
        row["primary_to_candidate_unique_ratio"] = ratio_value
        row["primary_to_candidate_unique_fraction"] = fraction_value
        row["same_genus_reportable_min_fraction"] = same_genus_reportable_min_fraction
        row["is_background_candidate"] = int(is_background)
        output.append(row)

    if logger is not None:
        if flag_dominance:
            logger.warning(
                "Exploratory reporting. Retained %d rows with dominance warnings.", flagged
            )
        logger.info(
            "Consolidated %d species calls; demoted_same_genus=%d; "
            "fraction_demoted=%d; background_candidates=%d",
            len(output),
            demoted,
            fraction_demoted,
            background,
        )
    return output
