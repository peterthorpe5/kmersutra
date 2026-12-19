"""Read versioned tool outputs and compare sample-level sets of species."""

from __future__ import annotations

import csv
import re
from collections import Counter
from pathlib import Path

from support import Row, records

PRESETS = ("lineage_aware", "conservative", "strict")
CONFIDENCES = ("0.00", "0.20", "0.50")
READ_LIMITS = (1, 2, 10, 100)
DISTINCT_LIMITS = (0, 10, 100, 1000, 10000)
PRIMARY = {
    "KmerSutra": "lineage_aware",
    "Kraken2": "confidence=0.20 reads>=10",
    "KrakenUniq": "reads>=10 distinct>=100",
    "Perseus": "parent=0.00 reads>=10",
}


def classifier_report(
    *, path: Path, unique: bool, ids: set[str], total: int
) -> tuple[Counter, Counter]:
    """Count only direct assignments at the species rank.

    Args:
        path: Six-column Kraken2 report or native KrakenUniq report.
        unique: True for a KrakenUniq report.
        ids: Valid species taxids in the shared panel.
        total: Number of reads in the input archive.

    Returns:
        Read and distinct k-mer counts indexed by species taxid.
    """
    counts, distinct = Counter(), Counter()
    seen = set()
    roots = assigned = 0
    with path.open() as handle:
        rows = csv.reader((line for line in handle if not line.startswith("#")), delimiter="\t")
        if unique:
            header = next(rows, [])
            if header[:8] != ["%", "reads", "taxReads", "kmers", "dup", "cov", "taxID", "rank"]:
                raise ValueError(f"Unexpected KrakenUniq columns in {path}")
        for row in rows:
            if len(row) != (9 if unique else 6):
                raise ValueError(f"Malformed classifier report {path}")
            taxid, rank = (row[6], row[7]) if unique else (row[4], row[3])
            clade, direct = int(row[1]), int(row[2])
            if taxid in seen or not taxid.isdecimal() or not 0 <= direct <= clade:
                raise ValueError(f"Invalid counts or duplicate taxid {taxid} in {path}")
            seen.add(taxid)
            assigned += direct
            if taxid in {"0", "1"}:
                roots += clade
            if rank in {"S", "species"}:
                if taxid not in ids or clade != direct:
                    raise ValueError(f"Panel mismatch or unexpected subspecies for {taxid}")
                counts[taxid] = direct
                if unique:
                    distinct[taxid] = int(row[3])
                    if distinct[taxid] < 0:
                        raise ValueError(f"Invalid distinct count for {taxid}")
            elif taxid in ids:
                raise ValueError(f"Species {taxid} has rank {rank}")
    if not total or assigned != total or roots != total:
        raise ValueError(
            f"Read totals disagree in {path}. Direct {assigned}, root + U {roots}, expected {total}"
        )
    return counts, distinct


def kmer_calls(*, folder: Path, refs: list[Row], sample: str, total: int) -> tuple[dict, dict]:
    """Check screen completeness and reapply frozen rules to the evidence.

    Args:
        folder: KmerSutra output directory.
        refs: Shared reference metadata.
        sample: Expected sample ID.
        total: Archive read count.

    Returns:
        Evidence by species taxid and consolidated rows by preset and taxid.
    """
    from kmersutra.call_consolidation import consolidate_species_calls
    from kmersutra.thresholds import apply_species_call_preset, call_species_presence

    log = (folder / "screen_reads.log").read_text()
    found = re.findall(r"Screened ([\d,]+) records and retained", log)
    if not found or int(found[-1].replace(",", "")) != total:
        raise ValueError("KmerSutra screen did not account for all reads")
    names = {r["species"]: r["taxid"] for r in refs}
    rows = list(
        records(
            path=folder / "sample_species_kmer_evidence.tsv",
            required=["species_name", "n_positive_sequences", "n_unique_kmers", "n_exact_hits"],
        )
    )
    original = list(
        records(
            path=folder / "species_detection_calls.tsv",
            required=["species_name", "report_layer", "call"],
        )
    )
    for data in (rows, original):
        if (
            len(data) != len(names)
            or {r["species_name"] for r in data} != set(names)
            or any(r["sample_id"] != sample for r in data)
        ):
            raise ValueError(f"Missing or duplicate species rows or wrong sample in {folder}")
    evidence = {names[r["species_name"]]: r for r in rows}
    for row in rows:
        if int(row["n_hits"]) != int(row["n_exact_hits"]) or int(row["n_fuzzy_hits"]) != 0:
            raise ValueError("Unexpected approximate matching")
    calls = {}
    for preset in PRESETS:
        decisions = call_species_presence(
            evidence_records=rows, **apply_species_call_preset(preset_name=preset)
        )
        final = consolidate_species_calls(
            species_calls=decisions, same_genus_reportable_min_fraction=0.05
        )
        calls[preset] = {names[r["species_name"]]: r for r in final}
    for row in original:
        check = calls["lineage_aware"][names[row["species_name"]]]
        if any(check[k] != row[k] for k in ("report_layer", "call")):
            raise ValueError(f"Reconstructed call differs for {row['species_name']}")
    return evidence, calls


def raw_record(*, line: str) -> tuple[str, str, int]:
    """Validate a Kraken2 record with its original minimiser string.

    Args:
        line: One five-field assignment in named or numeric format.

    Returns:
        Read identifier, Kraken2 taxid and sequence length.
    """
    row = line.rstrip("\n").split("\t", 4)
    if len(row) != 5 or row[0] not in {"C", "U"} or not row[1] or ":" not in row[4]:
        raise ValueError("Perseus requires per-read Kraken2 output with minimiser assignments")
    match = re.fullmatch(r"(?:.*\(taxid )?(\d+)\)?", row[2])
    if not match or (row[0] == "U") != (match[1] == "0") or int(row[3]) <= 0:
        raise ValueError(f"Invalid Kraken2 record for {row[1]}")
    return row[1], match[1], int(row[3])


def refinement(
    *, path: Path, expected: dict[str, tuple[str, int]], ids: set[str]
) -> tuple[Counter, Counter]:
    """Reconcile each final Perseus row to the Kraken2 input it refined.

    A species-rank decision can lack a species identifier after the final
    rank lookup in Perseus 1.2.0. A literal zero has its own audit category.
    The Kraken2 identifier is checked only for parent consistency.

    Args:
        path: Native tab-delimited filter output.
        expected: Parent taxid and length by read ID for the current block.
        ids: Species taxids represented in the common panel.

    Returns:
        Counts of resolved species and mutually exclusive read audit categories.
    """
    fields = ["sequence_id", "length", "kraken_taxid", "perseus_taxid", "chosen_rank"]
    out, ranks = Counter(), Counter()
    pending = expected.copy()
    for row in records(path=path, required=fields):
        name = row["sequence_id"]
        if pending.pop(name, None) != (row["kraken_taxid"], int(row["length"])):
            raise ValueError(f"Unmatched or duplicated Perseus record {name}")
        rank = row["chosen_rank"] or "withheld"
        if rank == "species":
            value = row["perseus_taxid"]
            if not re.fullmatch(r"[0-9]{1,12}(?:\.0+)?", value):
                raise ValueError(f"Malformed Perseus species taxid {value!r}")
            key = str(int(value.partition(".")[0]))
            if key == "0":
                rank = "species_taxid_zero"
            elif key not in ids:
                raise ValueError(f"Invalid Perseus species taxid {value}")
            else:
                out[key] += 1
        elif rank == "species_taxid_zero":
            raise ValueError("Reserved Perseus audit label found in native output")
        ranks[rank] += 1
    if pending:
        raise ValueError(f"Perseus omitted {len(pending)} reads")
    return out, ranks


def metrics(*, expected: set[str], reported: set[str]) -> dict:
    """Measure recovery and additional labels for one community.

    Args:
        expected: Distinct species specified by the product.
        reported: Distinct species passing the method's reporting rule.

    Returns:
        Counts and descriptive measures. Precision is undefined for an empty report.
    """
    if not expected:
        raise ValueError("Empty expected community")
    hit = len(expected & reported)
    return {
        "expected": len(expected),
        "recovered": hit,
        "missed": len(expected - reported),
        "additional": len(reported - expected),
        "reported": len(reported),
        "recall": round(hit / len(expected), 6),
        "precision": round(hit / len(reported), 6) if reported else "NA",
        "f1": round(2 * hit / (len(reported) + len(expected)), 6),
    }


def compare(
    *,
    run: Row,
    refs: list[Row],
    truth: list[Row],
    evidence: dict,
    calls: dict,
    k2: dict,
    ku: Counter,
    distinct: Counter,
    refined: Counter,
) -> tuple[list, list, list]:
    """Evaluate all prespecified settings with identical expected memberships.

    Args:
        run: Run identifier and design metadata.
        refs: All candidate species.
        truth: Expected composition for each product.
        evidence: KmerSutra exact support per species.
        calls: Consolidated rows grouped by preset.
        k2: Direct species counts grouped by Kraken2 confidence.
        ku: KrakenUniq direct species counts.
        distinct: KrakenUniq estimated distinct k-mers per species.
        refined: Direct species assignments after Perseus.

    Returns:
        Setting-level scores, per-species evidence and every matched-recovery comparison.
    """
    ids = {r["taxid"] for r in refs}
    targets = {
        r["taxid"]: r["nominal_dna_pct"] for r in truth if r["community"] == run["community"]
    }
    expected = set(targets)
    if not expected <= ids or not set(evidence) == ids or not set(refined) <= ids:
        raise ValueError("Study membership differs from the reference manifest")
    settings = []
    for preset in PRESETS:
        reported = {k for k in ids if calls[preset][k]["report_layer"] == "reportable_species"}
        settings.append(("KmerSutra", preset, reported))
    for limit in READ_LIMITS:
        for confidence in CONFIDENCES:
            settings.append(
                (
                    "Kraken2",
                    f"confidence={confidence} reads>={limit}",
                    {k for k in ids if k2[confidence][k] >= limit},
                )
            )
        for minimum in DISTINCT_LIMITS:
            settings.append(
                (
                    "KrakenUniq",
                    f"reads>={limit} distinct>={minimum}",
                    {k for k in ids if ku[k] >= limit and distinct[k] >= minimum},
                )
            )
        settings.append(
            ("Perseus", f"parent=0.00 reads>={limit}", {k for k in ids if refined[k] >= limit})
        )
    meta = {k: run[k] for k in ("sample", "role", "platform", "community")}
    summary = []
    primary = {}
    for method, setting, labels in settings:
        main = setting == PRIMARY[method]
        if main:
            primary[method] = labels
        summary.append(
            dict(
                **meta,
                method=method,
                setting=setting,
                main_rule=int(main),
                **metrics(expected=expected, reported=labels),
                recovered_taxids="|".join(sorted(labels & expected, key=int)),
                missed_taxids="|".join(sorted(expected - labels, key=int)),
                additional_taxids="|".join(sorted(labels - expected, key=int)),
            )
        )
    species = []
    for ref in refs:
        k = ref["taxid"]
        row = evidence[k]
        species.append(
            dict(
                **meta,
                taxid=k,
                species=ref["species"],
                expected=int(k in expected),
                nominal_dna_pct=targets.get(k, ""),
                ks_exact_hits=row["n_exact_hits"],
                ks_distinct_markers=row["n_unique_kmers"],
                ks_positive_sequences=row["n_positive_sequences"],
                ks_k_lengths=row["n_k_values_positive"],
                ks_call=calls["lineage_aware"][k]["call"],
                ks_report_layer=calls["lineage_aware"][k]["report_layer"],
                ks_conservative=calls["conservative"][k]["report_layer"],
                ks_strict=calls["strict"][k]["report_layer"],
                k2_conf000=k2["0.00"][k],
                k2_conf020=k2["0.20"][k],
                k2_conf050=k2["0.50"][k],
                krakenuniq_reads=ku[k],
                krakenuniq_distinct=distinct[k],
                perseus_species_reads=refined[k],
                **{f"main_{method}": int(k in primary[method]) for method in PRIMARY},
            )
        )
    pairs = []
    for ref in summary[: len(PRESETS)]:
        for method in list(PRIMARY)[1:]:
            matches = [
                s for s in summary if s["method"] == method and s["recovered"] == ref["recovered"]
            ]
            for match in matches or [None]:
                pairs.append(
                    {
                        "sample": run["sample"],
                        "ks_rule": ref["setting"],
                        "recovered": ref["recovered"],
                        "ks_additional": ref["additional"],
                        "method": method,
                        "setting": match["setting"] if match else "NO_MATCH",
                        "comparator_additional": match["additional"] if match else "NA",
                        "difference": match["additional"] - ref["additional"] if match else "NA",
                        "same_species": int(match["recovered_taxids"] == ref["recovered_taxids"])
                        if match
                        else "NA",
                    }
                )
    return summary, species, pairs
