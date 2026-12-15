"""Use identical, species-labelled sequence collections for all database builds."""

from __future__ import annotations

import gzip
import random
import shutil
from functools import partial
from pathlib import Path

from support import DESIGN, Row, digest, download, execute, records, stage, table

SMOKE_IDS = {"4932", "27291", "301301"}
DUMMY = "SYNTHETIC"
PANEL = "species_kmer_panel.tsv.gz"
BUILD_ARGS = [
    "--k_values",
    "51",
    "77",
    "101",
    "151",
    "--evidence_ranks",
    "species",
    "genus",
    "family",
    "order",
    "class",
    "phylum",
    "superkingdom",
    "--global_candidate_evidence",
    "--marker_profile",
    "raw_ont_lod_balanced",
    "--candidate_k_order",
    "input",
    "--global_source_index_mode",
    "candidate_universe",
    "--global_index_progress_interval",
    "5000000",
    "--sqlite_batch_size",
    "50000",
    "--max_per_species_per_k",
    "100000",
    "--marker_selection",
    "independent_multik_genome_spread",
    "--min_cross_k_marker_distance",
    "150",
    "--genome_bin_size",
    "10000",
    "--max_per_genome_bin",
    "10",
    "--max_per_genome_bin_by_k",
    "51:4,77:6,101:4,151:1",
    "--assembly_aware_binning",
    "--panel_storage_format",
    "auto",
    "--profile",
    "--verbose",
]


def inputs(*, smoke: bool) -> tuple[list[Row], list[Row], list[Row]]:
    """Load the fixed manifests or their synthetic test equivalents.

    Args:
        smoke: Use three artificial sequences and one artificial read set.

    Returns:
        Reference rows, run metadata and expected species in that order.
    """
    refs = list(records(path=DESIGN / "references.tsv"))
    runs = list(records(path=DESIGN / "runs.tsv"))
    truth = list(records(path=DESIGN / "truth.tsv"))
    if smoke:
        refs = [
            dict(r, bp="55000", accession="artificial" + r["taxid"])
            for r in refs
            if r["taxid"] in SMOKE_IDS
        ]
        runs = [
            {
                "sample": DUMMY,
                "role": "software_test",
                "platform": "random",
                "reads": "52",
                "bases": "130000",
                "community": DUMMY,
            }
        ]
        truth = [
            {
                "community": DUMMY,
                "taxid": r["taxid"],
                "species": r["species"],
                "nominal_dna_pct": "",
            }
            for r in refs
            if r["taxid"] != "27291"
        ]
    return refs, runs, truth


def artificial(*, root: Path, refs: list[Row]) -> None:
    """Make deterministic random strings using taxids only as software labels.

    Args:
        root: Private test directory.
        refs: Three test metadata records.

    Returns:
        None. Two labels have reads, the third has none and four reads are unrelated.
    """
    rng = random.Random(931)
    with gzip.open(root / f"{DUMMY}.fastq.gz", "wt") as fq:
        for row in refs:
            seq = "".join(rng.choices("ACGT", k=55000))
            with gzip.open(root / (row["accession"] + ".fna.gz"), "wt") as fa:
                fa.write(f">random_{row['taxid']}\n{seq}\n")
            if row["taxid"] != "27291":
                for i in range(24):
                    start = i * 2000
                    fq.write(
                        f"@random_{row['taxid']}_{i}\n{seq[start : start + 2500]}\n+\n{'I' * 2500}\n"
                    )
        for i in range(4):
            seq = "".join(rng.choices("ACGT", k=2500))
            fq.write(f"@unrelated_{i}\n{seq}\n+\n{'I' * 2500}\n")


def acquire(*, root: Path, smoke: bool, refs: list[Row], runs: list[Row]) -> None:
    """Prepare input files from the immutable manifests.

    Args:
        root: Work directory for the study.
        smoke: Synthesize small inputs when true.
        refs: Reference assembly metadata.
        runs: Expected sequence archives.

    Returns:
        None. Each external file is checked against its provider MD5.
    """
    data = root / "inputs"
    data.mkdir(exist_ok=True)
    if smoke:
        artificial(root=data, refs=refs)
        return
    for row in refs:
        download(entry=row, dest=data / (row["accession"] + ".fna.gz"))
    for run in runs:
        download(entry=run, dest=data / (run["sample"] + ".fastq.gz"))


def prepare(*, root: Path, refs: list[Row], smoke: bool) -> None:
    """Build neutral genome tables and a sequence-to-species map.

    Args:
        root: Locked work directory containing the downloaded assemblies.
        refs: One row per candidate species. Expected membership is never read.
        smoke: Allow only synthetic files to bypass archive checksum verification.

    Returns:
        None. Every method receives the same nucleotide records and species IDs.
    """
    shared = root / "shared"
    cfg = []
    totals = []
    with (shared / "common.fna").open("wb") as library, (shared / "seq.map").open("w") as mapping:
        for row in refs:
            key = row["accession"]
            src = root / "inputs" / (key + ".fna.gz")
            if not smoke and digest(path=src, algorithm="md5") != row["md5"]:
                raise ValueError(f"Invalid genome {key}")
            taxid = row["taxid"]
            path = shared / (key + ".fna")
            n = bp = 0
            with gzip.open(src, "rb") as fa, path.open("wb") as target:
                for line in fa:
                    if line.startswith(b">"):
                        n += 1
                        identifier = f"ref_{taxid}_{n}"
                        mapping.write(f"{identifier}\t{taxid}\n")
                        line = f">{identifier}\n".encode()
                    else:
                        if not n:
                            raise ValueError(f"No FASTA header in {key}")
                        bases = line.strip().upper()
                        bp += len(bases)
                        line = bases + b"\n"
                    target.write(line)
                    library.write(line)
            if not n or bp != int(row["bp"]):
                raise ValueError(
                    f"Unexpected sequence length for {key}. Observed {bp}, expected {row['bp']}"
                )
            cfg.append(
                {
                    "genome_fasta": str(path),
                    "species_name": row["species"],
                    "clade": row["species"],
                    "taxid": taxid,
                    "role": "target_species",
                    "assembly_accession": key,
                }
            )
            totals.append(
                {
                    "taxid": taxid,
                    "accession": key,
                    "records": n,
                    "bases": bp,
                    "sha256": digest(path=path),
                }
            )
    table(path=shared / "genomes.tsv", rows=cfg)
    table(path=shared / "inventory.tsv", rows=totals)


def taxonomy(*, folder: Path) -> None:
    """Install the NCBI lineage subset for the reference species.

    Args:
        folder: Parent of the tool's taxonomy folder.

    Returns:
        None. Only current species and their ancestors are required.
    """
    tax = folder / "taxonomy"
    tax.mkdir()
    for name in ["nodes.dmp", "names.dmp"]:
        shutil.copyfile(DESIGN / name, tax / name)
    for name in ["merged.dmp", "delnodes.dmp"]:
        (tax / name).touch()


def database(*, root: Path, kind: str, threads: int) -> None:
    """Build one index from the common inputs, without using expected labels.

    Args:
        root: Locked study directory.
        kind: Name of the index or taxonomy database.
        threads: Requested worker count.

    Returns:
        None. Tool output, command and log stay in the index directory.
    """
    folder = root / kind
    shared = root / "shared"
    if kind == "ete":
        cmd = ["perseus", "setup", folder, "--kraken-db", root / "k2"]
    else:
        taxonomy(folder=folder)
        if kind == "ks":
            cmd = [
                "kmersutra-build-panel",
                "--genome_config",
                shared / "genomes.tsv",
                "--out_dir",
                folder,
                "--taxonomy_dir",
                folder / "taxonomy",
                "--threads",
                threads,
                *BUILD_ARGS,
            ]
        else:
            lib = folder / "library"
            lib.mkdir()
            (lib / "common.fna").hardlink_to(shared / "common.fna")
            if kind == "k2":
                shutil.copyfile(shared / "seq.map", folder / "seqid2taxid.map")
                cmd = [
                    "kraken2-build",
                    "--build",
                    "--db",
                    folder,
                    "--threads",
                    threads,
                    "--kmer-len",
                    35,
                    "--minimizer-len",
                    31,
                ]
            elif kind == "ku":
                shutil.copyfile(shared / "seq.map", lib / "common.map")
                cmd = [
                    "krakenuniq-build",
                    "--build",
                    "--db",
                    folder,
                    "--threads",
                    threads,
                    "--kmer-len",
                    31,
                    "--minimizer-len",
                    11,
                    "--jellyfish-bin",
                    shutil.which("jellyfish"),
                ]
            else:
                raise ValueError(f"Unknown index {kind}")
    execute(argv=cmd, folder=folder, name="build")


def build(*, root: Path, refs: list[Row], smoke: bool, threads: int, verify: bool = False) -> None:
    """Construct or validate the complete database set before any screening.

    Args:
        root: Work directory.
        refs: Candidate species manifest.
        smoke: Select synthetic mode.
        threads: Worker count.
        verify: Require existing complete databases instead of building.

    Returns:
        None. Changed products cannot be reused on a resumed run.
    """
    outputs = [
        "common.fna",
        "seq.map",
        "genomes.tsv",
        "inventory.tsv",
        *(r["accession"] + ".fna" for r in refs),
    ]
    stage(
        folder=root / "shared",
        outputs=outputs,
        action=None if verify else partial(prepare, root=root, refs=refs, smoke=smoke),
    )
    for kind, files in {
        "k2": ["hash.k2d", "taxo.k2d", "opts.k2d", "taxonomy/names.dmp", "taxonomy/nodes.dmp"],
        "ku": ["database.kdb", "database.idx", "taxDB", "seqid2taxid.map"],
        "ete": ["taxa.sqlite"],
        "ks": [PANEL],
    }.items():
        stage(
            folder=root / kind,
            outputs=files,
            action=None if verify else partial(database, root=root, kind=kind, threads=threads),
        )
