"""Run Perseus 1.2 feature workers with a directory-local shard inventory."""

from __future__ import annotations

import argparse
import json
import logging
import tempfile
from multiprocessing import Pool
from pathlib import Path


def extract(*, raw: Path, out: Path, db: Path, threads: int) -> None:
    """Use the upstream inference path and index completed shards on disk.

    Args:
        raw: Five-column Kraken2 classifications with minimiser assignments.
        out: New directory for the model inputs.
        db: ETE database built from the Kraken2 taxonomy.
        threads: Maximum number of worker processes.

    Returns:
        None. Produces the tensor shards and manifest consumed by Perseus.
    """
    import pandas as pd
    from perseus.commands import extract as pe

    out.mkdir()
    pe.globals_mod.NCBI = pe.get_ncbi(str(db))
    lineage, canonical, ranks = {}, {}, {}
    for tid in sorted(pe.collect_unique_taxids(str(raw))):
        key, ancestors, tax, index = pe.fetch_feature_maps(tid)
        if key > 0 and not ancestors:
            raise ValueError(f"Unrecognised taxid {key} in Kraken2 output")
        lineage[key], canonical[key], ranks[key] = ancestors, tax, index
    args = ({}, lineage, {}, canonical, ranks, str(out), str(db), 4096, 0, "float32", None)
    schema = {
        "Classified": "category",
        "ID": "string",
        "Taxonomy": "string",
        "Length": "int32",
        "Kmers": "string",
    }
    # These are the pinned release's inference defaults. A private temporary
    # folder confines each worker's ETE copy to this invocation.
    with tempfile.TemporaryDirectory(dir=out) as scratch:
        previous = tempfile.tempdir
        try:
            tempfile.tempdir = scratch
            with (
                pd.read_csv(
                    raw, sep="\t", header=None, names=list(schema), dtype=schema, chunksize=20_000
                ) as reader,
                Pool(processes=threads, initializer=pe.init_feature_worker, initargs=args) as pool,
            ):
                jobs = ((chunk, None, None, None, None, 0, None, False) for chunk in reader)
                for _ in pool.imap_unordered(pe.process_chunk_and_write_wrapper, jobs):
                    logging.getLogger(__name__).info("Processed one chunk of Kraken2 output")
        finally:
            tempfile.tempdir = previous
    files = sorted(p.name for p in out.glob("part-*.pt"))
    if not files:
        raise ValueError(f"No model inputs produced for {raw}")
    manifest = {
        "source": str(raw),
        "outputs": files,
        "channels": pe.N_CHANNELS,
        "target_length": 0,
        "dtype": "float32",
        "shard_size": 4096,
        "min_tax_kmers": 0,
        "neg_extra": None,
        "topk_taxa": None,
    }
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ["raw", "out", "db"]:
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--threads", type=int, required=True)
    extract(**vars(parser.parse_args()))
