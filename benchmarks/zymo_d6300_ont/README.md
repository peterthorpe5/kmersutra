# ONT ZymoBIOMICS D6300 benchmark

Use the [public evidence tables](../public/README.md) to check the original
comparison for ERR5396170. For a new run, select the matching panel, change the
example paths and replace the account and partition with those used at your site.

```bash
bash benchmarks/zymo_d6300_ont/submit_zymo_d6300_screen.sh \
    --reads /absolute/path/to/ERR5396170.fastq.gz \
    --panel /absolute/path/to/species_kmer_panel.tsv.gz \
    --output-root /absolute/path/to/zymo_d6300_screen \
    --min-mixed 0.05 \
    --account barton \
    --partition barton \
    --threads 24 \
    --conda-env kmersutra
```

The 0.05 setting was selected after examining the same reads. The panel with
alternative labels reported one row per expected species at this setting. The
separate expanded panel reported two species. Counts depend on panel membership.

The wrapper records the complete command, input paths, Slurm allocation,
observed `/usr/bin/time` metrics and `sacct` metrics when available. It writes
TSV, TSV.GZ and Parquet outputs through `kmersutra-screen`.

This benchmark is historical evidence and may be rerun for reproducibility. It
must not be used to retune the locked ATCC MSA-1003 primary analysis.
