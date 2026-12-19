# Independent long-read comparison for KmerSutra

The counting and reporting files match the amended v7 comparison.
The first version stopped when Perseus selected species rank but supplied
taxid zero. The amended parser records those reads as unresolved and keeps
them in the read total. It never substitutes the parent identifier. See
`perseus_resolution.tsv` for the reconciliation in each library. The panels,
thresholds and expected lists were unchanged. Use a separate directory
for a new run. Keep any existing v7 protocol and results intact.

The launcher passes the application budget explicitly to each job. Build and
analysis default to eight threads. A larger allocation for memory does not
increase that budget. The child running Perseus uses the selected environment's
Linux runtime libraries when available. These launcher changes give new
submissions a different plan fingerprint. The historical installation still
pins the original screener. For saved decisions use
[`kmersutra-review`](../recovery/README.md) outside the benchmark environment.

This benchmark asks two questions. How many members of a defined community does each method recover? How many additional species does it report?

The four methods are KmerSutra, Kraken2, KrakenUniq and Perseus. They use identical reads and a common collection of 99 public reference assemblies. Every reference species is eligible for reporting. The script records results for 39 settings per sample, including one fixed rule for each method. It never selects a rule using the observed results.

## Run on Dundee Slurm

Use a Linux x86-64 node with Conda, Mamba or Micromamba available. Extract the ZIP into a new directory on shared storage. The archive has a single directory called `benchmarks/independent`. No existing checkout or local reference database is required. All files in this directory must stay together. Run from inside it.

```bash
cd benchmarks/independent
export KS_ENV="$PWD/../../ks_external_env"
export WORK="$PWD/../../ks_external_results"
bash install.sh --prefix "$KS_ENV"
bash launch.sh --mode slurm --root "$WORK" --prefix "$KS_ENV"
```

Use absolute paths without spaces. If home is quota-limited, set both variables to locations on project storage. The work directory is separate from the code. Use the same values on subsequent logins. No GitHub token, API key, system-wide installation or GPU is needed.

The defaults follow the repository's Dundee example. Use these options to change resource requests before submission.

```bash
bash launch.sh --mode slurm --root "$WORK" --prefix "$KS_ENV" \
    --account barton --partition barton --threads 8 --memory 192G \
    --time 72:00:00 --parallel 2
```

Use **one** of the two launch commands. Each submits the whole workflow. The memory, time and storage figures are planning estimates. The four FASTQ downloads total 62.60 GB compressed and the reference downloads total 145 MB. Allow several hundred GB of shared space for working files, indexes, read assignments and outputs. Start with about 350 GB free and monitor disk use, especially if increasing concurrency. Long-read screening can use substantial RAM. Change the resource requests if the queue requires it.

The jobs run in sequence, with two samples in parallel by default.

| Job | Purpose | Success check |
| --- | --- | --- |
| KS_smoke | End-to-end test with random strings | The four tools complete on 52 records |
| KS_fetch | Resume public HTTPS downloads | Each archive passes its MD5 and size checks |
| KS_build | Build the common FASTA, KmerSutra panel, Kraken databases and Perseus taxonomy | Each stage records checksums |
| KS_analyse | Array tasks 0 to 3 in manifest order | Each run reconciles to its own read count |
| KS_report | Combine the four runs | The complete results ZIP is written |

Job IDs are printed and saved to `logs/jobs_*.tsv`. Dependent jobs require an upstream success. A failure may therefore cancel the rest of the chain. Inspect the first failing job.

```bash
squeue --user "$USER"
ls -lh "$WORK/logs"
du -sh "$WORK"
```

### If compute nodes have no internet access

Run the download on a network-enabled transfer node with the same shared filesystem. The second command omits the download job.

```bash
bash launch.sh --mode fetch --prefix "$KS_ENV" --root "$WORK"
bash launch.sh --mode slurm --offline --prefix "$KS_ENV" --root "$WORK"
```

### On a Linux server without Slurm

```bash
bash launch.sh --mode local --prefix "$KS_ENV" --root "$WORK" --threads 8
```

Local execution processes one sample at a time. Add `--offline` if every input is already present. For an installation check only, use `--mode smoke --threads 2` on a compute node. It needs no public reads. Its outputs are under `smoke/` and are excluded from the study. The real run begins only with the local or Slurm launch.

## What to send back

Open `results/summary.html` in a browser. Copy **`results/evidence.zip`** for the manuscript review. This archive contains the compact tables, editable SVG, plan, code, reference inventory, tools' native summary reports, KmerSutra evidence and calls, per-block Perseus counts and command records. It omits the large reads, indices, feature tensors and per-read classifications. The plan and command records contain local paths. Review those paths before public deposition.

| File within results | How to read it |
| --- | --- |
| `primary.tsv` | Four fixed-rule rows per run. Start with SRR13128014. |
| `settings.tsv` | All 39 settings per run, including the four fixed rules. Each row lists recovered, missed and additional taxids. |
| `species.tsv` | All candidate species, including those missed by every method. Check exact hits and reporting status separately. |
| `matched_recovery.tsv` | Every classifier setting that recovered the same number as a given KmerSutra rule. `NO_MATCH` means no tie in the grid. |
| `read_audit.tsv` | Final Perseus ranks and withheld reads. Within a run, sum only `perseus_reads`. The input totals are repeated for context. |
| `comparison.svg` | Editable, fixed-rule figure. Recovery bars show proportions. Additional-label bars show counts on one shared scale. |
| `summary.html` | Offline overview with expandable species lists and every prespecified rule. |

For example, a method that reports 14 expected species from a 17-member standard plus three additional names has recovery 14/17 and precision 14/17. If it issues no calls, recovery is zero and precision is undefined (`NA`). F1 is twice the number recovered divided by the sum of the expected and reported counts. All counts refer to distinct species per sample. An additional species is absent from the declared list. Possible explanations include taxonomic revisions, carry-over, contamination and classification error.

In the matched table, `difference` is the comparator's additional count minus KmerSutra's. A positive number means KmerSutra had fewer additional labels at the same recovery count. Check `same_species` before interpreting the tie. A zero means the methods recovered different members. All ties are retained, including those that favour a comparator. The rows share reads and rules and must not be treated as independent replicates. The fixed-rule results take precedence.

## Prespecified design

### Datasets

| Accession | Role | Product | Reads | Expected species |
| --- | --- | --- | ---: | ---: |
| [SRR13128014](https://www.ncbi.nlm.nih.gov/sra/SRR13128014) | Primary, standard-input PacBio HiFi | D6331 gut standard | 1,978,852 | 17 |
| [ERR3152366](https://www.ebi.ac.uk/ena/browser/view/ERR3152366) | External ONT GridION check | D6310 logarithmic mixture | 3,667,480 | 10 |
| [SRR13128013](https://www.ncbi.nlm.nih.gov/sra/SRR13128013) | Low-input HiFi | D6331 | 2,770,833 | 17 |
| [SRR13128012](https://www.ncbi.nlm.nih.gov/sra/SRR13128012) | Ultra-low-input HiFi | D6331 | 2,480,208 | 17 |

The D6331 material contains 21 strains, including five strains of *E. coli*. We count these as one species. D6310 is an independent sequencing experiment with a different abundance distribution from the earlier D6300 study, but shares its ten species. The three D6331 runs are technical comparisons from one project. Do not pool them as three biological replicates. The low-input labels refer to library preparation, not to read count. The underlying datasets are public. Their earlier use in any third-party training or assessment has not been excluded.

These runs were absent from the KmerSutra 0.52.0 benchmark records and manuscript checked for this release. The ATCC SRR9328980 and Zymo ERR5396170 results remain historical. Neither supplies test outcomes for this analysis. Agreement here measures transfer to new sequencing runs and mixtures. It cannot establish clinical sensitivity, specificity or a universal detection limit.

The two primary outcomes per sample are expected species recovered and additional species reported. Recovery, precision and F1 are descriptive. There is no aggregate winner, pooled significance test or retrospective threshold selection. Save the unmodified ZIP and the initial `plan.json` before inspecting outputs. The protocol is fixed locally. It has no public registration.

### Rules fixed before the public runs

| Method | Main rule | Prespecified checks |
| --- | --- | --- |
| KmerSutra 0.52.0 | Flat exact screen at k = 51, 77, 101 and 151. Use the consolidated `reportable_species` layer from `lineage_aware`. The same-genus fraction is 0.05. | Reapply `conservative` and `strict` to the very same evidence. Replaying the main rule must reproduce the original calls. |
| Kraken2 2.1.3 | Confidence 0.20 and at least 10 direct species reads | Confidences 0.00, 0.20 and 0.50 crossed with 1, 2, 10 and 100 reads |
| KrakenUniq 1.0.4 | At least 10 direct species reads and at least 100 estimated distinct k-mers | Same four read counts crossed with 0, 10, 100, 1,000 and 10,000 distinct k-mers |
| Perseus 1.2.0 | At least 10 final species-rank assignments after refining Kraken2 at confidence 0.00 | Same four read counts. Use the supplied model, seed 667 and upstream rank selection. |

The read and distinct-marker cut-offs are study decisions. Ten reads sets a common minimum for the three read-based methods. A hundred distinct k-mers gives KrakenUniq an explicit diversity criterion while the zero cut-off isolates the effect of read count alone. These values have no claim to optimality. Earlier KmerSutra work informed the fixed call settings. They are now frozen for new data. KmerSutra evaluates multiple sample-level signals and has no direct equivalent of a single read-count threshold.

Kraken2 uses a nucleotide index with k = 35 and minimiser length 31. KrakenUniq uses k = 31 and minimiser length 11. The latter reduces the index footprint. All references enter at species rank, so there are no descendant assemblies to add on top of direct counts. KrakenUniq `taxReads` provides direct support and `kmers` provides distinct k-mer support. Kraken2 version 2.1.3 is pinned for this comparison. The historical ATCC run used 2.17.1, so do not combine those tables as if they used identical software and references.

Perseus refines the original per-read output with minimiser strings. Genus calls and withheld assignments never count as species. A high confidence Kraken2 result is not equivalent to Perseus. To assess refinement alone, compare each Perseus row with the corresponding zero-confidence Kraken2 row at the same read threshold. The driver passes blocks of 100,000 reads to the upstream Perseus feature workers and `perseus filter`. It records the tensor shards that each worker writes to disk. The original extraction settings and trained weights are retained. It processes final assignments by identifier within each block, checks the parent taxid and length, reconciles total bases and read counts, then deletes temporary model tensors. Compressed per-read decisions remain on the cluster.

### Common references and potential biases

The same 99 assemblies, totalling 479,253,228 FASTA bases, are used for all four runs. The input is a defined panel. Its composition was informed by the two products. All 22 unique expected species across the two products are included, alongside 77 other species. The selection used one RefSeq reference genome per species and up to four further named members of each represented genus. We took the first eligible accessions in RefSeq summary order for each species and sorted the remaining species by accession within genus. Eligible assemblies were current, full reference genomes up to 30 Mb. Additional species required a binomial scientific name. The exact frozen manifest is authoritative.

Each species receives the same candidate role, whether expected or absent in a given sample. The panel builder and the classifiers receive no per-sample membership or expected abundances. The reporting step joins the expected lists after inference. Reference representation is deliberate. This design cannot establish performance on unseen strains or unrestricted database searches. Some references may match strains in the products. For example, the *Methanobrevibacter smithii* reference has the DSM 861 strain designation. No exact strain exclusion is claimed.

Each FASTA has a pinned archive checksum. Lengths are the measured number of FASTA bases, including additional records in fungal files. Header IDs are made unique, and the identical bases are supplied to the database builders. The taxonomy subset contains the species and all of their ancestors. Comparisons use taxids instead of text matching. *Lactobacillus fermentum* is recorded under *Limosilactobacillus fermentum*. Preserve the declared product species even when a recent taxonomic split might explain an apparent mismatch. Any later synonym sensitivity analysis must be labelled separately.

The original [KmerSutra panel recipe](https://github.com/peterthorpe5/kmersutra/blob/bd6c2d6b841eb590faca32a4d5d565821c0937bc/benchmarks/atcc_msa1003_hifi/build_atcc_reference_panel.slurm) supplies the marker selection settings. Panel settings and all threshold grids are bound to `release.json`. On the first invocation the software also records the work path and software versions. The resulting fingerprint detects changes during a restart. It is not a trusted timestamp.

## Restart and troubleshooting

- Run the same launch command with the same work directory after a failed job has stopped. Successful outputs are checked by SHA-256. An interrupted step restarts in its own marked directory. A failed Perseus pass restarts at the first unfinished block. A failed KmerSutra screen restarts that screen.
- If a finished file has been changed or a software version differs, use a fresh work directory. The workflow refuses to combine incompatible partial results. Never delete the initial plan to force a restart.
- Transfers use HTTPS and curl resume. Interrupted files keep the suffix `.part`. Check drive quotas and outbound internet access first. For manually staged inputs, use `inputs/ACCESSION.fastq.gz` and `inputs/GCF_ACCESSION.fna.gz` under the work directory. The files must be the original compressed bytes listed in the manifests. The archive name on ENA can include `_subreads`. Renaming is fine, recompressing changes the checksum.
- Every read-based report must have the expected number of reads. A changed upstream format, a missing species row, a mismatched parent read, a non-specific assignment recorded as a species or a changed output file is grounds to inspect the run. Missing results must never be entered as zeros.
- To examine a failed job, read `logs/KS_*` and the relevant stage's `*.log` and `*.command.json` files. Slurm log filenames include the parent job ID and array index. Index 0 is the primary run.
- The environment lock targets Linux x86-64. If an old cluster cannot load its binaries, keep the failure log. The human-readable environment specification is supplied alongside the exact package lock. Record any replacement environment as a separate protocol version.

The following advanced commands operate on an existing work directory after the same environment has been installed. Use a compute allocation for the heavy steps.

```bash
export PATH="$KS_ENV/bin:$PATH"
export PYTHONNOUSERSITE=1
unset PYTHONPATH
python run.py --stage check --root "$WORK"
python run.py --stage build --root "$WORK" --threads 16
python run.py --stage analyse --root "$WORK" --sample SRR13128014 --threads 16
python run.py --stage report --root "$WORK"
```

The report step requires all four completed samples. The single-sample example is for recovering a failed array member. The study produces no partial combined report.

## Tests and source records

Run the coverage check in this directory on a small compute allocation after setting the environment as above. The native integration test is offline. No biological reads are needed.

```bash
KS_TOOL_TEST=1 python -m coverage run -m unittest discover -s tests -v
python -m coverage report
ruff check .
```

The coverage gate applies to this benchmark's Python workload. The original KmerSutra package, third-party tools and Slurm service have separate tests. The synthetic fixture contains random strings under real taxonomic identifiers to test the software. It must never appear in the paper's results.

- [PacBio public catalogue](https://github.com/PacificBiosciences/pb-metagenomics-tools/blob/master/docs/PacBio-Data.md) and [ENA project PRJNA680590](https://www.ebi.ac.uk/ena/browser/view/PRJNA680590).
- [Zymo D6331 composition](https://files.zymoresearch.com/protocols/_d6331_zymobiomics_gut_microbiome_standard.pdf), Table 1, genomic DNA column. These percentages describe the inputs and do not determine whether a species counts as present.
- [Nicholls and colleagues, 2019](https://doi.org/10.1093/gigascience/giz043), experiment assignments in [Table 2](https://academic.oup.com/view-large/494018040) and [log-standard proportions](https://academic.oup.com/view-large/371760678).
- [NCBI taxonomy archive](https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump_archive/taxdmp_2026-12-01.zip), SHA-256 `1efbd2880906ec84aa120f803b381be4dbd310ffffaa6935c63f9d4e80df5d53`. [RefSeq assembly summary](https://ftp.ncbi.nlm.nih.gov/genomes/refseq/assembly_summary_refseq.txt), retrieved 15 December 2026, SHA-256 `d10869b5d96046df8d8dd81d9dc69509d2039ee784097b16f713a9331ccf23b2`.
- [KmerSutra source](https://github.com/peterthorpe5/kmersutra/tree/bd6c2d6b841eb590faca32a4d5d565821c0937bc), [Kraken2](https://doi.org/10.1186/s13059-019-1891-0), [KrakenUniq](https://doi.org/10.1186/s13059-018-1568-0) and [Perseus](https://doi.org/10.1093/bioinformatics/btag687). Perseus is pinned to [the reviewed 1.2.0 source revision](https://github.com/matnguyen/perseus/tree/7d0ad344eedba41be7a0dbcd3d27904b0a5f3fb3).

## Release validation

Version 1.0.0 was checked on Linux before analysing the public reads. In the locked Python 3.11 environment, all 18 tests passed, including an end-to-end run of all four methods on generated strings and a repeat run to check restart behaviour. The seven Python modules measured 99.90% combined line and branch coverage. The shell tests used a recorder in place of a live Slurm scheduler.

The 99 compressed public assembly files were fetched and checked against NCBI MD5s. The common FASTA contained 1,755 sequence records and was accepted by Kraken2. The public FASTQ accessions, sizes and MD5s come from the ENA file reports. The four complete public runs and their scientific results remain to be produced on the cluster. The package does not include any benchmark outcomes.
