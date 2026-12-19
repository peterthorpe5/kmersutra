"""Build two species-level indexes from the same existing mock-community reference files."""

from __future__ import annotations

import gzip
import json
import logging
import shutil
from functools import partial
from pathlib import Path

from inputs import reference
from panel import database
from support import digest, execute, stage, table

LOG = logging.getLogger("paper")
PRODUCTS = {
    "shared": ["common.fna", "seq.map", "nodes.dmp", "names.dmp", "inventory.tsv"],
    "k2": ["hash.k2d", "opts.k2d", "taxo.k2d", "taxonomy/nodes.dmp", "taxonomy/names.dmp"],
    "ku": ["database.kdb", "database.idx", "taxDB", "seqid2taxid.map"],
    "ete": ["taxa.sqlite"],
}


def lineages(*, nodes: Path, names: Path, dest: Path, taxa: set[str]) -> None:
    """Copy only the declared species and ancestors into the shared taxonomy.

    Args:
        nodes: Original NCBI nodes dump.
        names: Corresponding names dump.
        dest: New managed output directory.
        taxa: Species taxids in the complete genome table.

    Returns:
        None. Rejects unsupported ranks, missing names and broken lineages.
    """
    parents = {}
    with nodes.open() as handle:
        for line in handle:
            tid, parent, rank = (x.strip() for x in line.split("|", 3)[:3])
            if tid in taxa and rank != "species":
                raise ValueError(f"Expected species rank for {tid}, found {rank}")
            parents[tid] = parent
    keep = {"1"}
    for leaf in taxa:
        path = set()
        node = leaf
        while node not in keep:
            if node in path or node not in parents:
                raise ValueError(f"Incomplete or cyclic taxonomy for {leaf} at {node}")
            path.add(node)
            node = parents[node]
        keep.update(path)
    del parents
    for file in (nodes, names):
        seen = set()
        with file.open() as source, (dest / file.name).open("w") as target:
            for line in source:
                tid = line.partition("|")[0].strip()
                if tid in keep and (
                    file == nodes or line.split("|", 4)[3].strip() == "scientific name"
                ):
                    target.write(line)
                    seen.add(tid)
        if seen != keep:
            raise ValueError(f"Incomplete {file.name}, missing {sorted(keep - seen)[:5]}")


def prepare(*, plan: dict, folder: Path) -> None:
    """Give every input contig an unambiguous ID, including repeated species.

    Args:
        plan: Validated input configuration for one original public panel.
        folder: Empty database staging directory owned by this job.

    Returns:
        None. Writes shared nucleotide records, species mapping, taxonomy and source audit.
    """
    refs = reference(plan=plan)
    by_id = {}
    by_label = {}
    by_reference = {}
    for row in refs:
        tid, name = row["taxid"], row["species"]
        if (
            by_id.setdefault(tid, name) != name
            or by_label.setdefault(name, tid) != tid
            or by_reference.setdefault(row["label"], tid) != tid
        ):
            raise ValueError(f"Inconsistent species mapping for {tid} {name}")
    if plan["study"] == "zymo-labels" and len(by_id) != 10:
        raise ValueError("Expected ten biological species in the alternative-label panel")
    lineages(nodes=Path(plan["nodes"]), names=Path(plan["names"]), dest=folder, taxa=set(by_id))
    inventory = []
    with (folder / "common.fna").open("wb") as output, (folder / "seq.map").open("w") as mapping:
        for i, ref in enumerate(refs):
            fasta = Path(ref["path"])
            opener = gzip.open if fasta.suffix == ".gz" else open
            n = bp = length = 0
            with opener(fasta, "rb") as source:
                for raw in source:
                    if raw.startswith(b">"):
                        if n and not length:
                            raise ValueError(f"Empty record in {fasta}")
                        n += 1
                        length = 0
                        label = f"ref_{i}_{n}"
                        mapping.write(f"{label}\t{ref['taxid']}\n")
                        output.write(f">{label}\n".encode())
                    elif bases := raw.strip().upper():
                        if not n or not bases.isalpha():
                            raise ValueError(f"Malformed FASTA in {fasta}")
                        bp += len(bases)
                        length += len(bases)
                        output.write(bases + b"\n")
            if not length or (ref["records"] and (n, bp) != (ref["records"], ref["bases"])):
                raise ValueError(f"Wrong reference size for {fasta}")
            inventory.append(
                dict(
                    taxid=ref["taxid"],
                    species=ref["species"],
                    label=ref["label"],
                    accession=ref["accession"],
                    records=n,
                    bases=bp,
                    sha256=digest(path=fasta),
                )
            )
    table(path=folder / "inventory.tsv", rows=inventory)
    LOG.info(
        "Shared library has %d assemblies, %d species and %d records",
        len(refs),
        len(by_id),
        sum(r["records"] for r in inventory),
    )


def index(*, root: Path, kind: str, threads: int) -> None:
    """Build an index with the v7 settings, using this study's own taxonomy.

    Args:
        root: Dedicated output root, separate from historical runs.
        kind: k2, ku or ete for Kraken2, KrakenUniq or Perseus.
        threads: Fixed application budget.

    Returns:
        None. The source assemblies and the original databases remain untouched.
    """
    if kind == "ete":
        database(root=root, kind=kind, threads=threads)
        return
    if kind not in {"k2", "ku"}:
        raise ValueError(f"Unknown database {kind}")
    folder = root / kind
    shared = root / "shared"
    tax = folder / "taxonomy"
    tax.mkdir()
    for name in ("nodes.dmp", "names.dmp"):
        shutil.copyfile(shared / name, tax / name)
    for name in ("merged.dmp", "delnodes.dmp"):
        (tax / name).touch()
    lib = folder / "library"
    lib.mkdir()
    (lib / "common.fna").hardlink_to(shared / "common.fna")
    if kind == "k2":
        shutil.copyfile(shared / "seq.map", folder / "seqid2taxid.map")
        exe = "kraken2-build"
        settings = ["--kmer-len", 35, "--minimizer-len", 31]
    else:
        shutil.copyfile(shared / "seq.map", lib / "common.map")
        exe = "krakenuniq-build"
        settings = [
            "--kmer-len",
            31,
            "--minimizer-len",
            11,
            "--jellyfish-bin",
            shutil.which("jellyfish"),
        ]
    execute(
        argv=[exe, "--build", "--db", folder, "--threads", threads, *settings],
        folder=folder,
        name="build",
    )


def build(*, root: Path, plan: dict, verify: bool = False) -> None:
    """Create or verify the matched references in dependency order.

    Args:
        root: Dedicated run root.
        plan: Frozen inputs and CPU budget.
        verify: Require successful previous stages, without launching builds.

    Returns:
        None. The expensive shared library is verified once at build or restart.
    """
    for kind, files in PRODUCTS.items():
        if verify and kind == "shared":
            # Readers only access the inventory, never the staged sequence library.
            stamp = json.loads((root / kind / "complete.json").read_text())
            if digest(path=root / kind / "inventory.tsv") != stamp["inventory.tsv"]:
                raise ValueError("Reference inventory changed")
            continue
        action = (
            partial(prepare, plan=plan, folder=root / "shared")
            if kind == "shared"
            else partial(index, root=root, kind=kind, threads=plan["threads"])
        )
        stage(folder=root / kind, outputs=files, action=None if verify else action)
