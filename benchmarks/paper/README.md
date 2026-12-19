# Recheck the paper datasets

Two experiments answer different questions. `replay.py` recomputes species decisions on saved
counts with no FASTQs. `run.py` screens the original public mock reads and runs Kraken2,
KrakenUniq and Perseus against matched references. Neither script changes a reporting default.
The new screens are retrospective comparisons on previously inspected data.

## Scope

| Study | Biological material | Comparison |
| --- | --- | --- |
| `atcc` | SRR9328980, 2,419,037 HiFi reads | Full panel and optionally 12 saved depth subsets, with 475 held-out reference assemblies and 20 expected organisms |
| `zymo-expanded` | ERR5396170, 5,436,512 ONT reads | 682 genomes including other species, with 10 expected organisms |
| `zymo-labels` | The same ERR5396170 reads | 240 genomes representing 10 organisms. Assess label ambiguity. Off-panel specificity cannot be measured here. |
| Saved internal experiments | 532 planned spike and control samples, 11 empirical ONT libraries | KmerSutra decision replay only. Keep the original reporting settings as a separate historical row. |
| Saved v7 comparison | Four long-read libraries | Recompute the fixed classifier grid from counts and compare with the archived reference sets |
| ATCC single marker lengths | Four existing screens of the full library | Compare the common length control with the multi-length result. No additional classifier runs. |

The three public designs have separate work areas and databases. The two Zymo designs share
one library. Depth subsets share their parent. Never count those as independent replicates.
Historic Metabuli summaries stay separate because their reference scope and read totals differ.
The original fuzzy ONT and hierarchical analyses are outside the exact replay.

## What the fresh comparison runs

1. The submitter checks the original environment, panel and assembly paths. The build job
   hashes the reads and taxonomy, parses FASTQ lengths, validates assembly membership
   and creates a common FASTA with unique contig IDs. Each sequence maps to a species.
   A strain-level taxid, conflicting mapping or missing reference stops the build.
2. Kraken2 and KrakenUniq get the same nucleotide records and the same species plus
   ancestors. Perseus sets up its taxonomy from this Kraken2 build. The KmerSutra
   panel is the original prebuilt one. An assembly can contribute to the classifiers
   even when it has no retained KmerSutra markers.
3. Each array task runs the current checkout via isolated Python with a flat exact screen,
   zero mismatches, automatic acceleration, lineage-aware reporting and 0.05 within-genus
   consolidation. The programme verifies the actual matcher from its log, compares saved
   evidence checks and reconstructs the native report. Single-panel screens retain all
   seven per-label counts, including rows without hits.
4. The task runs KrakenUniq and Kraken2 at confidences 0.00, 0.20 and 0.50. The complete
   confidence-zero Kraken2 classifications feed Perseus in blocks of 100,000. A species
   decision with taxid zero stays unresolved. Every filtered ID, parent assignment and
   length must reconcile. The task verifies total reads, bases and parent counts.
5. Truth enters the scoring step. The v7 reference rules are fixed below. The published
   grid includes all predefined alternatives without choosing a different cut-off per sample.

| Method | Reference rule |
| --- | --- |
| KmerSutra | `lineage_aware` with consolidation at 0.05 |
| Kraken2 | Confidence 0.20 and at least 10 direct species reads |
| KrakenUniq | At least 10 direct species reads and at least 100 distinct k-mers |
| Perseus | Confidence-zero parent and at least 10 resolved species reads |

Read counts use direct species assignments in these species-level databases. These rules
have different operating points. Compare recovered expected organisms alongside additional
organisms, including the full grid. A higher count of recovered species alone does not
establish better performance.

## Inputs and controls

Keep the original `ks_environment` from the [independent comparison](../independent/README.md).
It supplies the pinned classifier tools and Python dependencies. Do not install the candidate
into it. The new runner selects its own source tree for the candidate process. Use a separate
read-only checkout and a new directory for each design. No public downloads are performed.

The defaults assume the original project layout, with the launcher run one directory
below the project. Override `--project`, `--databases`, `--reads`, `--panel`, `--genomes`
or `--taxonomy` with local paths if necessary. Use the original genome configuration with
`genome_fasta`, `species_name`, `clade`, `taxid` and assembly identifiers. Both taxdump
files, `nodes.dmp` and `names.dmp`, must be available in the same directory.

* ATCC uses the frozen panel and genome configuration SHA-256 values. The assembly
  metadata in [atcc_reference.tsv](atcc_reference.tsv) comes from the matched database
  inventory, stripped of local paths. The runner checks 30,582 contigs and 3,013,755,662
  bases by assembly. [atcc_depth.tsv](atcc_depth.tsv) lists the twelve original subsets.
  [atcc_evidence.tsv](atcc_evidence.tsv) pins the sorted species, clade and seven
  per-label counts for the full screen and each subset. Each hash must match.
* Zymo defaults to the two 5 June v0.46 panel builds and the complete fixed-path genome
  configurations. The 6 June expanded build is a separate candidate. Verify provenance
  before overriding `--panel`. The June run summaries supply checks for retained hits,
  unique marker keys and label rows (83,291,640, 4,037,004 and 116 for expanded,
  68,408,157, 1,066,626 and 216 for alternative labels). These are weaker than the ATCC
  checks. A match does not certify every Zymo assignment. The archived alternative
  [label map](zymo_labels.tsv) reconciles 216 labels after scoring. The expanded design
  can repeat a species in multiple clades. Retain those rows for the native calculation
  and score a biological species once. The extra genus-review diagnostic is omitted
  for ambiguous label groupings.
* `historical_genus_*` repeats the expanded same-genus settings. `historical_mixed_*`
  repeats the alternative-label sample-wide settings without consolidation. These use
  ONT-sensitive **reporting** on exact evidence. The two fractions have different meanings.
  A run with only the ten expected species cannot test exclusion of unrelated species.

## Run on Slurm

From the project subdirectory containing `ks_environment` and a separate checkout
named `kmersutra-paper-053`, start with the ATCC preflight. This is a file and
environment check. Expensive count checks take place in the compute jobs.

```bash
runner=kmersutra-paper-053/benchmarks/paper/run.py
ks_environment/bin/python -I "$runner" --preflight --study atcc --depths --work benchmark_paper/atcc_01
ks_environment/bin/python -I "$runner" --submit --study atcc --depths --work benchmark_paper/atcc_01 --parallel 2
ks_environment/bin/python -I "$runner" --check --work benchmark_paper/atcc_01
```

If the 12 original subsets are unavailable, omit `--depths` throughout and use a new work
directory. Do not regenerate subsets as if they were the originals. Use the same three
commands with `--study zymo-expanded` or `--study zymo-labels`, without `--depths`,
and separate work directories. The default account and partition are both `barton`.
The launcher requests eight threads, 192 GB and 72 hours for build and analysis.
Jobs use eight application workers even if the memory request increases the CPU allocation.
The report needs all array tasks to succeed. Set `--parallel` to 1–4 for ATCC. On a
suitable compute allocation `--local` runs the stages sequentially without Slurm.

Reserve space for new indexes, native reports and compressed classifications. Check
project quota separately from filesystem free space. If a job fails, inspect `--check`,
the named log and the stage command record. After all jobs stop, resubmit the same command
to verify and reuse completed stages and Perseus blocks. Changed source, inputs or
environment require a new work directory. Keep successful historical directories intact.

## Read the results

Open `results/reference.tsv` first. The `summary.tsv` and `by_sample.tsv` files give all
settings, grouped and individually. `results/evidence.zip` contains those tables, the
assembly inventory, run and software metadata, per-sample counts, calls, profile and rank
audit. Per-read data remain in the work directory. Tool times are descriptive. Perseus
requires the parent classification and feature extraction. Do not compare filter time
alone with end-to-end times. Use [the paired design](../speed/README.md) for speed claims.

## Replay the archived paper counts

The full replay needs the original supplementary ZIP, private PCR call table, v7 ZIP and
[recovery inputs](../recovery/README.md). Their digests are checked before use. Keep all
private source files and the row-level output outside Git.

```bash
python -I benchmarks/paper/replay.py \
    --supplement "$data/KmerSutra_supplementary_submission_pack_20261105.zip" \
    --pcr "$data/kmersutra_species_calls.tsv.gz" \
    --recovery "$data/recovery_v2/data" --v7 "$data/evidence.zip" \
    --out-dir "$data/review_053"
```

The file contents determine identity. Renaming the original ZIP is harmless. The
replay cannot reconstruct the full expanded Zymo panel from ten summary rows. It uses
the separate alternative-label feature table as an exploratory count source. All other
saved screens must have complete panels. Spike recovery includes two missing positives
as non-detections. Additional labels use completed samples only. The unassessed empirical
library contributes no PCR metrics. PCR extras are unconfirmed, and negative agreement
cannot be estimated. Lost and gained columns refer only to paired archived reports.

Run `python -m unittest discover -s benchmarks/paper -v` from the checkout. These tests
exercise the real KmerSutra CLI with synthetic input and simulate the external binaries
and Slurm. The tests cannot validate a site's native executables or establish accuracy.
