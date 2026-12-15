# Public long-read mock communities

These are the two public sequencing runs used in the manuscript. Each contains DNA from
a known mixture. Count each expected organism once, even if several reference labels
match it. An additional label names a species outside the expected list. Establishing
why that label appears requires a separate investigation.

| Run and source | Community | Reads screened | What to open first |
| --- | --- | ---: | --- |
| [ERR5396170](https://www.ebi.ac.uk/ena/browser/view/ERR5396170) · ONT Q20 | ZymoBIOMICS D6300, 8 bacteria and 2 yeasts | 5,436,512 | [Expanded panel](ERR5396170/zymo_expanded.tsv) and [alternative labels](ERR5396170/zymo_thresholds.tsv) |
| [SRR9328980](https://www.ncbi.nlm.nih.gov/sra/SRX6095783) · PacBio HiFi | ATCC MSA-1003, 20 bacteria | 2,419,037 | [KmerSutra calls](SRR9328980/hifi_kmersutra.tsv) and [three methods](SRR9328980/hifi_overview.tsv) |

[Portik et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC9749362/) describe the public data.
The counts here come from the full runs in the supplied manuscript supplement.
The [run index](datasets.tsv) includes project accessions and links to archive download manifests.
The FASTQs and reference databases are too large to store here.

## Read the results without rerunning a screen

For an interactive view, run the following from the repository root. Open the resulting
file locally. The report checks the source tables before it renders them.

```bash
python scripts/public_benchmark_report.py --output benchmark_runs/public.html
```

### ONT · what changes when a species has several reference labels?

Use the `expected_label` column of [zymo_expected.tsv](ERR5396170/zymo_expected.tsv) for the
ten organism names. The other fields in that file are observations at the selected 0.05
setting. The [organism table](ERR5396170/organism_evidence.tsv) gives the strongest label
and support for each expected organism in six runs. Filter on **both** `run_type` and
`threshold` before counting.

* With the expanded panel, all ten organisms had raw matches. Only *Cryptococcus neoformans*
  and *Pseudomonas aeruginosa* were reportable at each of the three same-genus settings.
  Two labels for one organism still count as one organism.
* A separate panel tested competing labels within the same species. Summarise the
  [individual report rows](ERR5396170/reportable_rows.tsv) by `run_key`. At 0.001, 27 rows
  represented ten expected organisms and 17 extra compatible labels. At 0.05, ten rows
  represented all ten organisms. At 0.10, *Bacillus subtilis* dropped out.
* We selected 0.05 after inspecting this series. It describes this mixture and panel.
  It does not independently validate a general threshold or identify strains.

### HiFi · which species survive the reporting rules?

The [truth manifest](../atcc_msa1003_hifi/truth_manifest.tsv) lists species, aliases,
abundances and known strain accessions. The [analysis specification](../atcc_msa1003_hifi/locked_analysis_specification.json)
records the primary comparison. All four KmerSutra rows reuse the same exact matches.

| Evidence or reporting rule | Expected species out of 20 | Additional species |
| --- | ---: | ---: |
| At least one distinct marker | 20 | 60 |
| Lineage-aware, specified in advance | 10 | 0 |
| Conservative | 19 | 3 |
| Strict | 5 | 0 |
| Legacy | 19 | 4 |

In the [classifier table](SRR9328980/hifi_classifiers.tsv), `ge_1`, `ge_2`, `ge_10` and
`ge_100` refer to minimum numbers of reads assigned directly to a species. Choose one
support rule before comparing rows. A direct read assignment and a consolidated species
call answer different questions. The archived Metabuli summaries total 2,419,038 reads,
one more than the archive and Kraken 2. We kept those totals unchanged. Check that
difference against the original report before comparing read fractions to high precision.

## Retrieve the reads

From the repository root, download the small ENA file lists first. Inspect `fastq_bytes`
to check space and `fastq_md5` to verify each download. ENA lists multiple files in
corresponding order when present.

```bash
mkdir -p benchmark_runs/reads
for run in ERR5396170 SRR9328980
do
    curl --fail --location --retry 3 --get 'https://www.ebi.ac.uk/ena/portal/api/filereport' \
        --data-urlencode "accession=${run}" --data-urlencode 'result=read_run' \
        --data-urlencode 'fields=run_accession,fastq_ftp,fastq_md5,fastq_bytes' \
        --data-urlencode 'format=tsv' --output "benchmark_runs/reads/${run}.tsv"
done
```

For each `fastq_ftp` entry, prepend `https://` to the archive host and path. Download with
`curl --fail --location --retry 3 --remote-name` in the reads directory. Compare
`md5sum` (Linux) or `md5 -q` (macOS) with the corresponding checksum. If the archive
offers only submitted files, use the run links above. Record the format and any conversion.

For a new analysis use the [ONT launcher](../zymo_d6300_ont/README.md) or
[HiFi instructions](../../docs/source/benchmarks/atcc_msa1003.rst).
Keep the original reference and exclusion lists, panel hashes, software versions and
commands alongside each run. A new reference download may change marker membership.
The archived tables let you check the paper's counts independently of that rebuild.

## Provenance and checks

[checksums.tsv](checksums.tsv) records byte sizes and SHA-256 digests relative to
`benchmarks/`, plus the original paths and hashes in the November 2026 supplementary
data. The six figure tables agree with the figure source manifest before normalisation.
Only line endings and the machine-specific `report_path` column changed, as recorded
per file. The HiFi truth table already exists at its original path. The two public runs
are independent of the internal spike-in and PCR comparison datasets.

```bash
python -m unittest discover -s tests -p 'test_public_benchmarks.py' -v
```

This checks the bundled files and verifies counts. It does not download or classify reads.
