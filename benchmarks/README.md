# Benchmarks

The [paper comparison](paper/README.md) covers the two original public mock
libraries, the retrospective reporting analysis and the matched KrakenUniq,
Kraken2 and Perseus runs. Each panel has its own directory and reference checks.

The [reporting comparison](recovery/README.md) separates sample-wide and
same-genus decisions, tests the effect of an unrelated group, and compares
saved depth and marker-length screens. It requires no FASTQ files.

The [species threshold scan](rescore/README.md) uses saved per-species counts
to compare reporting rules without reopening the reads. It accepts an independent
benchmark archive and checks all three original KmerSutra rules before publishing
the new results.

The [paired speed benchmark](speed/README.md) reuses a completed panel and
the four downloaded read archives from the independent comparison. It records
screening costs separately from the other tools and checks agreement between
the standard and accelerated implementations.

Start with the [public datasets and results](public/README.md). Each run has an accession,
a link to its reads, the expected community composition and small tables from the manuscript.
You can check the published counts without a cluster or a reference download.

The [ONT launcher](zymo_d6300_ont/README.md) and [HiFi specification](atcc_msa1003_hifi/locked_analysis_specification.json)
are kept at their original paths so existing jobs continue to work. The [HiFi example configuration](atcc_msa1003_hifi/config.example.json)
needs local file paths. Keep site-specific settings in an ignored `config.cluster.json`.
Write new runs outside this directory. The [benchmark guide](../docs/source/benchmarks/index.rst)
explains the two experiments.
