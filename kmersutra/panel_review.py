"""Compare fixed reporting policies on complete, saved marker evidence."""

from __future__ import annotations

import logging
from collections.abc import Mapping, Sequence
from fractions import Fraction
from math import ceil

from kmersutra.call_consolidation import consolidate_species_calls, normalise_taxon_name
from kmersutra.review import CHECKS
from kmersutra.thresholds import apply_species_call_preset, call_species_presence

LOG = logging.getLogger(__name__)
POLICY = "marker-breadth-v1"


def assess(
    *,
    rows: Sequence[dict],
    species_map: Mapping[str, str] | None = None,
    background: set[str] | None = None,
    fraction: float = 0.25,
    use_breadth: bool = True,
    check_all_rivals: bool = True,
    single_length: int | None = None,
) -> dict:
    """Review a whole sample without modifying the supplied calls or evidence.

    Apply lineage-aware minima, then compare each passing row against both the
    largest count and the largest proportion of its own markers observed. Apply
    genus checks to surviving rows using mapped identities. Keep a warning distinct
    from a report. Neither expected names nor outcomes are inputs.

    Args:
        rows: One sample of validated native counts, with optional panelMarkers per row.
        species_map: Complete label to species mapping, or None for original names.
        background: Names or labels explicitly masked from this review.
        fraction: Inclusive share of each leader, as a number between zero and one.
        check_all_rivals: Let an initially eligible rival compete even below the sample floor.
        use_breadth: Disable the second route for a matched count-only control.
        single_length: Known panel length for a separate single-length control.
            Never infer this from a sample with weak support.

    Returns:
        Status, decision records in input order and distinct species totals.
        No decisions are returned if a required denominator is unavailable.

    Raises:
        ValueError: Inconsistent sample, label, denominator or threshold.
    """
    if not rows or len({r["sample_id"] for r in rows}) != 1:
        raise ValueError("Supply one complete sample")
    if type(fraction) not in (float, int) or not 0 <= fraction <= 1:
        raise ValueError("Review fraction must lie between zero and one")
    if type(use_breadth) is not bool or type(check_all_rivals) is not bool:
        raise ValueError("Expected a boolean breadth switch")
    ratio = Fraction(str(fraction))
    limits = apply_species_call_preset(preset_name="lineage_aware", min_mixed_species_fraction=0)
    policy = POLICY
    if single_length is not None:
        if type(single_length) is not int or single_length <= 0:
            raise ValueError("Specify the positive integer length of the control panel")
        for row in rows:
            positive = int(row["n_hits"]) > 0
            if row["n_k_values_positive"] != int(positive) or row["best_k"] != (
                single_length if positive else 0
            ):
                raise ValueError("Evidence disagrees with the single-length control")
        limits.update(min_k_values_positive=1, min_best_k=0)
        policy = f"{POLICY}-single-k-{single_length}"
    raw = call_species_presence(evidence_records=rows, **limits)
    aliases = (
        species_map
        if species_map is not None
        else {r["species_name"]: r["species_name"] for r in raw}
    )
    blocked = {normalise_taxon_name(value=v) for v in (background or set())}
    masked = {
        species
        for label, species in aliases.items()
        if normalise_taxon_name(value=label) in blocked
        or normalise_taxon_name(value=species) in blocked
    }
    keys = set()
    eligible = []
    records = []
    missing = 0
    for i, row in enumerate(raw):
        name = row["species_name"]
        species = aliases.get(name)
        key = (name, row["clade"])
        if (
            key in keys
            or not isinstance(name, str)
            or not name.strip()
            or not isinstance(species, str)
            or not species.strip()
            or species != species.strip()
        ):
            raise ValueError(f"Duplicate row or unresolved identity for {key}")
        keys.add(key)
        count = int(row["n_unique_kmers"])
        total = row.get("panelMarkers")
        if total is not None and (type(total) is not int or total < max(1, count)):
            raise ValueError(f"Invalid marker denominator for {key}")
        failed = [k for k, limit in CHECKS.items() if float(row[k]) < limits[limit]]
        state = "initial" if count else "no_match"
        if species in masked:
            state = "background"
        elif count and not failed:
            eligible.append(i)
            missing += total is None
            state = "sample"
        records.append(
            dict(
                species=species,
                state=state,
                failed=failed,
                count=count,
                total=total,
                route="",
                needed=None,
                rival="",
                rivalCount=None,
            )
        )
    if missing and use_breadth:
        LOG.info("%s | %d eligible rows lack marker counts", rows[0]["sample_id"], missing)
        return dict(policy=policy, missing=missing, decisions=[])
    largest = max((records[i]["count"] for i in eligible), default=0)
    breadth = max(
        (Fraction(records[i]["count"], records[i]["total"]) for i in eligible if use_breadth),
        default=Fraction(0),
    )
    floor = ceil(ratio * largest)
    passing = []
    for i in eligible:
        record = records[i]
        if use_breadth:
            record["needed"] = ceil(ratio * breadth * record["total"])
        by_count = record["count"] >= floor
        by_share = use_breadth and record["count"] >= record["needed"]
        if by_count or by_share:
            record["route"] = (
                "both" if by_count and by_share else "count" if by_count else "breadth"
            )
            passing.append(i)
    # Compare against all initially eligible names. A large panel can miss
    # both relative cut-offs while supplying more markers than a small rival.
    competitors = eligible if check_all_rivals else passing
    reviewed = consolidate_species_calls(
        species_calls=[dict(raw[i], species_name=records[i]["species"]) for i in competitors],
        same_genus_reportable_min_fraction=0.05,
        dominant_species_min_margin=25,
        dominant_species_min_ratio=2.0,
        flag_dominance=True,
    )
    for i, call in zip(competitors, reviewed, strict=True):
        record = records[i]
        if not record["route"]:
            continue
        record["rival"] = call["primary_species"]
        record["rivalCount"] = call["primary_unique_kmers"] or None
        reason = call["consolidation_reason"]
        if reason == "below_same_genus_reportable_fraction":
            record["state"] = "genus"
        elif reason == "same_genus_dominance_flagged":
            record["state"] = "warning"
        elif call["report_layer"] == "reportable_species":
            record["state"] = "reported"
        else:
            raise ValueError(f"Unrecognised genus decision {reason}")
    selected = [i for i in passing if records[i]["state"] == "reported"]
    names = {records[i]["species"] for i in selected}
    warnings = {r["species"] for r in records if r["state"] == "warning"} - names
    return dict(
        policy=policy,
        fraction=fraction,
        useBreadth=use_breadth,
        checkAllRivals=check_all_rivals,
        missing=0,
        countLeader=largest,
        countFloor=floor,
        breadthLeader=[breadth.numerator, breadth.denominator],
        reportRows=len(selected),
        reportLabels=len({raw[i]["species_name"] for i in selected}),
        reported=sorted(names),
        warnings=sorted(warnings),
        decisions=records,
    )
