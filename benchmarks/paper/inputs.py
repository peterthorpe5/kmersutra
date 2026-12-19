"""Locate the existing public mock data. Never download reads or regenerate panels."""

from __future__ import annotations

import logging
import re
from pathlib import Path

from support import digest, records

HERE = Path(__file__).resolve().parent
LOG = logging.getLogger("paper")
ATCC = "atcc_msa1003_hifi_srr9328980_heldout_v0512_20260731"
PANEL_SHA = "b58423bfbe31c8e00cab769689001e60847df4d1afc951d3d9a04b3fdc5ee34c"
GENOME_SHA = "264a1336a117430501429bd28b194724f0df78fbeec5c0c5aeb7f2d2e1ef6d49"
STUDIES = ("atcc", "zymo-expanded", "zymo-labels")


def required(*, path: Path) -> Path:
    """Require one existing, non-empty study file.

    Args:
        path: Path from a panel configuration or archived layout.

    Returns:
        Resolved file path, without changing the source.
    """
    if not path.is_file() or not path.stat().st_size:
        raise FileNotFoundError(f"Missing or empty input {path}")
    return path.resolve()


def layout(
    *,
    study: str,
    project: Path,
    databases: Path,
    depths: bool,
    panel: Path | None = None,
    genomes: Path | None = None,
    taxonomy: Path | None = None,
    reads: Path | None = None,
) -> dict:
    """Resolve site paths and define independent units before opening results.

    Args:
        study: One public data and reference design.
        project: Directory containing the original benchmarks and ONT data.
        databases: KmerSutra database root.
        depths: Also classify the twelve existing ATCC subsets.
        panel: Optional original KmerSutra panel override.
        genomes: Optional complete reference manifest override.
        taxonomy: Optional NCBI taxdump directory.
        reads: Optional full compressed FASTQ override.

    Returns:
        Serialisable paths and expected record counts for one reference design.
    """
    if study not in STUDIES or (depths and study != "atcc"):
        raise ValueError("Only ATCC has a depth series")
    root = project / "benchmarks/kmersutra_atcc_msa1003" / ATCC / "stages"
    if study == "atcc":
        db = databases / "atcc_msa1003_heldout_v1"
        panel = panel or db / "panel_build/species_kmer_panel.tsv.gz"
        genomes = genomes or db / "kmersutra_genome_config.tsv"
        reads = reads or root / "01_acquire_reads/fastq/SRR9328980.fastq.gz"
        sample, total, labels = "SRR9328980", 2419037, 383
    else:
        zymo = project / "ONT_ZymoBIOMICS_ENAERR5396170"
        expanded = study == "zymo-expanded"
        variant = "expanded_reference" if expanded else "same_species_reference_labels"
        prefix = f"kmersutra_zymo_d6300_{variant}_v046_rawont_lodbalanced_k51_77_101_151_"
        panel = (
            panel or zymo / "builds" / (prefix + "20260605_150721") / "species_kmer_panel.tsv.gz"
        )
        genomes = genomes or zymo / (
            "kmersutra_config/kmersutra_zymo_d6300_expanded_reference_genome_config_v3."
            "valid_roles.fixed_paths.tsv"
            if expanded
            else "kmersutra_config/kmersutra_zymo_d6300_same_species_reference_label_config_v1."
            "fixed_paths.tsv"
        )
        reads = reads or zymo / "reads/ERR5396170.fastq.gz"
        sample, total, labels = "ERR5396170", 5436512, 116 if expanded else 216
    tax = taxonomy or databases / "ncbi_taxonomy"
    if study == "atcc" and taxonomy is None:
        original = db / "kraken2_matched_475genomes_v1/taxonomy"
        if all((original / name).is_file() for name in ("nodes.dmp", "names.dmp")):
            tax = original
    paths = dict(panel=panel, genomes=genomes, nodes=tax / "nodes.dmp", names=tax / "names.dmp")
    result = {k: str(required(path=p)) for k, p in paths.items()}
    runs = [dict(sample=sample, reads=total, path=str(required(path=reads)))]
    if depths:
        for row in records(path=HERE / "atcc_depth.tsv"):
            sub = row["sample_id"]
            path = root / "02_depth_subsets/reads" / (sub + ".fastq.gz")
            runs.append(
                dict(
                    sample=sub, reads=int(row["n_selected_records"]), path=str(required(path=path))
                )
            )
    return dict(**result, study=study, labels=labels, runs=runs)


def reference(*, plan: dict) -> list[dict]:
    """Confirm reference membership, including assemblies with no retained markers.

    Args:
        plan: Resolved panel and genome manifest with original assembly paths.

    Returns:
        Complete list of reference assemblies. Taxids are resolved at database preparation.
    """
    path = Path(plan["genomes"])
    study = plan["study"]
    manifest = list(records(path=path, required=("genome_fasta", "species_name", "taxid", "clade")))
    expected = {"atcc": 475, "zymo-expanded": 682, "zymo-labels": 240}[study]
    if len(manifest) != expected:
        raise ValueError(
            f"{study} needs all {expected} original genomes. Found {len(manifest)} in {path}"
        )
    locked = {}
    if study == "atcc":
        if digest(path=Path(plan["panel"])) != PANEL_SHA or digest(path=path) != GENOME_SHA:
            raise ValueError("ATCC panel or genome configuration differs from the frozen input")
        locked = {r["assembly_accession"]: r for r in records(path=HERE / "atcc_reference.tsv")}
    refs = []
    seen = set()
    for row in manifest:
        fasta = required(path=path.parent / row["genome_fasta"])
        if fasta in seen:
            raise ValueError(f"Duplicate reference file {fasta}")
        seen.add(fasta)
        name = row["species_name"].strip()
        taxid = row.get("taxid", "").strip()
        accession = row.get("assembly_accession", "").strip()
        if study == "atcc":
            if not accession:
                match = re.search(r"GC[AF]_\d+\.\d+", fasta.name)
                accession = match[0] if match else ""
            ref = locked.pop(accession, None)
            if not ref or (name, taxid) != (ref["species_name"], ref["taxid"]):
                raise ValueError(f"Wrong ATCC reference {accession} {name} {taxid}")
        else:
            ref = {}
        species = row["clade"].strip() if study == "zymo-labels" else name
        if not name or not species or not taxid.isdecimal() or int(taxid) < 2:
            raise ValueError(f"Invalid species or NCBI identifier in {path} for {fasta}")
        refs.append(
            dict(
                path=str(fasta),
                label=name,
                species=species,
                taxid=taxid,
                accession=accession,
                records=int(ref.get("sequence_record_count", 0)),
                bases=int(ref.get("sequence_base_count", 0)),
            )
        )
    if locked:
        raise ValueError("Incomplete ATCC reference inventory")
    return refs


def expectations(*, study: str) -> set[str]:
    """Read the supplied mock composition after prediction.

    Args:
        study: Public study identifier.

    Returns:
        Organisms under the original panel spelling, with ATCC synonyms reconciled by ID.
    """
    if study == "atcc":
        targets = {
            r["ncbi_taxid"]
            for r in records(path=HERE.parent / "atcc_msa1003_hifi/truth_manifest.tsv")
            if r["expected"] == "true"
        }
        names = {
            r["species_name"]
            for r in records(path=HERE / "atcc_reference.tsv")
            if r["taxid"] in targets
        }
        if len(names) != 20 or len(targets) != 20:
            raise ValueError("Unexpected ATCC membership")
        return names
    names = {
        r["expected_label"]
        for r in records(path=HERE.parent / "public/ERR5396170/zymo_expected.tsv")
    }
    if len(names) != 10:
        raise ValueError("Unexpected Zymo membership")
    return names
