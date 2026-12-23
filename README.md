# KmerSutra

[![CI](https://github.com/peterthorpe5/kmersutra/actions/workflows/ci.yml/badge.svg)](https://github.com/peterthorpe5/kmersutra/actions/workflows/ci.yml)
[![Measured package coverage including command modules](docs/coverage.svg)](https://github.com/peterthorpe5/kmersutra/actions/workflows/ci.yml)

**Which species do the reads support, and why did a name appear in the report?**
KmerSutra screens long-read metagenomes against a panel of short DNA sequences
called *k*-mers. It records matches at several lengths, groups them by taxon and
checks how widely the evidence is distributed across reads. You can inspect the
matches even when a species falls below the reporting criteria.

Use it when you have a defined group of organisms and want to examine support
for each one in the presence of close relatives. Its results depend on which
genomes went into the panel. An organism missing from the references cannot
receive its own species call. A result with no calls cannot rule out infection.

[First run](#first-run) · [How it works](#how-it-works) · [Interpret a report](#interpret-a-report) ·
[Evidence explorer](#explore-the-evidence) ·
[Public benchmarks](benchmarks/public/README.md) · [User guide](https://peterthorpe5.github.io/kmersutra/) ·
[Commands](docs/source/cli_reference.rst) · [Changes](CHANGELOG.md)

## First run

The example uses three small artificial references included in this repository.
It runs locally and needs no downloaded genomes, taxonomy database or cluster.
Use Python 3.10–3.12. Run the commands from the repository root so the paths in
[the example configuration](examples/example_genome_config.tsv) resolve.

### 1. Install

```bash
git clone https://github.com/peterthorpe5/kmersutra.git
cd kmersutra
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -e .
kmersutra-screen --help
```

For Conda, use `conda env create --file environment.yml` and `conda activate kmersutra`
in the cloned repository. For a pip installation with all optional analyses,
use `python -m pip install -e ".[all]"`. You can also install just one extra,
such as `".[parquet]"`. See the [installation guide](docs/source/installation.rst).

### 2. Build a small panel

```bash
kmersutra-build-panel \
    --genome_config examples/example_genome_config.tsv \
    --k_values 5 7 \
    --out_dir demo/panel \
    --panel_storage_format tsv \
    --no_write_module_manifest
```

Open `demo/panel/species_detection_report.html` to see the marker counts.
The compressed file `species_kmer_panel.tsv.gz` is the input to the next step.
The example uses short markers to fit the tiny sequences. These lengths have
no biological interpretation.

### 3. Screen a sequence and check the answer

```bash
kmersutra-screen \
    --input examples/species_a.fna \
    --input_format fasta \
    --panel demo/panel/species_kmer_panel.tsv.gz \
    --sample_id example \
    --out_dir demo/screen \
    --screen_preset exact \
    --consolidate_species_calls \
    --call_preset lineage_aware
```

Open **`demo/screen/species_detection_report.html`** in a browser or inspect
`demo/screen/species_detection_calls.tsv`. A successful run produces these results.

| Species | Hits | Distinct markers | Supporting sequences | Lengths | Longest match | Final call |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| Species alpha | 19 | 10 | 1 | 2 | 7 | `observed_below_threshold` |
| Species beta | 0 | 0 | 0 | 0 | 0 | `not_detected` |

**Why is there no positive call for alpha?** The 19 hits come from just ten
distinct markers on one sequence. The signal score is 0.5472, above the 0.50
minimum, but the marker count, read count, number of exact hits and longest
match all fall short. The score cannot override those criteria. Beta provides
a useful contrast because it has no matching marker at all.

## How it works

### What can a marker distinguish?

A marker is specific only within the reference collection used to build the
panel. If two strains of the same species share it, the marker can still support
that species. If a close relative also has it, the same match may resolve only
a genus. Outgroups help reveal matches shared more widely.

```mermaid
flowchart TD
    A["Target genomes and alternative assemblies"] --> C["Compare markers at each length"]
    B["Relatives and outgroups"] --> C
    C --> D{"Which genomes share the marker?"}
    D -->|"One species"| E["Species evidence"]
    D -->|"Several species"| F["Check their common ancestor"]
    F -->|"Supported rank"| G["Genus or broader evidence"]
    F -->|"No supported rank"| H["Exclude the marker"]
    E --> I["Panel with marker ranks and sources"]
    G --> I
```

A short exact match is more likely to survive a sequencing error. A longer one
covers more bases. Where the panel design uses marker spacing, neighbouring
or nested matches are limited so that one genomic region contributes less
repeated evidence. See [panel construction](docs/source/panel_building.rst) and
[marker concepts](docs/source/concepts.rst).

### How does a match become a call?

```mermaid
flowchart TD
    A["FASTA or FASTQ reads"] --> C["Find marker matches"]
    B["Reference panel"] --> C
    C --> D["Summarise distinct markers, reads and lengths"]
    D --> E["Save evidence at each supported rank"]
    D --> F{"Does the species meet the evidence criteria?"}
    F -->|"No"| G["Keep sparse or absent evidence in the table"]
    F -->|"Yes"| H["Compare support for competing species"]
    H --> I["Apply requested genus and background checks"]
    I --> J["Report qualifying species"]
    I --> K["Retain weaker relatives and background signals separately"]
```

The `--screen_preset` controls how markers are matched. The `--call_preset`
controls how the pooled evidence is assessed. `--consolidate_species_calls`
adds a review of related species and any listed background candidates.
In a mixture, more than one species can be reportable. The optional calibration
model works downstream of the rules and is unnecessary for a standard screen.

## Screen your own sample

Use a panel that contains your intended species, plausible relatives and suitable
outgroups. Record the panel metadata, reference list, program version and settings.
Keep different samples and configurations in separate output directories.

```bash
kmersutra-screen \
    --input sample.fastq.gz \
    --input_format fastq \
    --panel panel/species_kmer_panel.tsv.gz \
    --sample_id sample_001 \
    --out_dir results/sample_001 \
    --screen_preset exact \
    --call_preset lineage_aware \
    --consolidate_species_calls \
    --no_read_level_hits \
    --profile
```

Omit `--no_read_level_hits` if you want to trace individual matches. On a large
run the read-level table may be the largest output. For a new panel, start
with [the example TSV](examples/example_genome_config.tsv). Supply one reference
per row and check the FASTA path, species, role, clade and taxid. Do not reuse
the artificial identifiers. The [screening guide](docs/source/screening.rst)
and [Slurm examples](docs/source/hpc.rst) cover larger jobs.

## Interpret a report

**Start with the final `call` column.** The HTML report works offline. Filter a
table by species or sample ID, or select a heading to sort it. Summary counts
refer to the whole input table. Filtering a preview affects only the rows shown.
The full TSV is the source for downstream analysis.

| Call | What it means | What to inspect |
| --- | --- | --- |
| `present_high_confidence` | A species passed the applied evidence and competition checks. | Verify distinct markers, read support and representation of relatives. |
| `present_in_mixed_sample` | Several species passed together. | Compare their relative support and check the final consolidation decisions. |
| `observed_below_threshold` or `present_low_confidence` | Some evidence was recorded, but it was insufficient for a reportable call. | Compare the counts with the actual settings in `screen_reads.log`. |
| `neighbour_lineage_evidence` | A stronger candidate or the mixed-support rule limited the assignment. | Check `primary_species`, the support fraction and `consolidation_reason`. |
| `ambiguous_conflicting_signal` | Competing support prevented a clear species assignment. | Examine conflicts and evidence shared at a broader rank. |
| `background_candidate_signal` | The species matched a background taxon supplied for separate review. | Check the background list and controls. This label alone does not identify contamination. |
| `not_detected` | No distinct species marker was observed for this row. | Check coverage, read quality, panel scope and broader lineage evidence. |

Legacy output may contain `present` or `mixed_species_present`. These are also
reportable labels. Count distinct species per sample when several reference rows
refer to the same organism. A label outside a mock community’s expected set
is an additional label. Its cause requires investigation.

### Read the evidence columns

| Column | How to use it |
| --- | --- |
| `n_hits`, `n_exact_hits`, `n_fuzzy_hits` | Count match events, including repeated matches. An exact screen has no fuzzy hits. |
| `n_unique_kmers` | Count distinct matched markers. A marker seen repeatedly contributes only once. |
| `n_positive_sequences` | Take the largest number of distinct supporting sequence IDs at any one marker length. Adding counts across lengths would count some reads repeatedly. |
| `n_k_values_positive`, `best_k` | Count how many lengths matched and record the longest. A high `best_k` alone says nothing about the number of reads. |
| `signal_confidence_score` | Combines distinct markers, sequence support, the number of lengths and the longest match on a 0–1 scale. |
| `confidence_score` | Includes a penalty for competing support. Accepted mixed calls use the unpenalised signal score. Neither score estimates an infection probability. |
| `conflict_ratio`, `reportable_conflict_ratio` | Compare the fraction of support from other species before and after restricting competitors to reportable candidates. |
| `mixed_species_support_fraction` | Distinct markers relative to the strongest passing species in the sample. A value of zero is also used when the candidate failed the initial checks. |
| `pre_consolidation_call`, `call`, `report_layer`, `consolidation_reason` | Trace changes after the initial call when consolidation is enabled. The final `call` drives the report. |

For the `lineage_aware` preset, the initial checks require at least **20 distinct
markers, 20 exact hits, five supporting sequences at one length, two marker
lengths, a longest match of at least 101 bases and a signal score of 0.50**.
When multiple species pass, the mixed-support minimum is 0.25 of the strongest
passing count even if it comes from a different genus. With mixed reporting
enabled the conflict limit cannot remove another candidate. Multiple survivors
are reported as mixed and a sole survivor has no reportable competitor.
The separate `--same_genus_reportable_min_fraction` applies within
a genus during consolidation. Its CLI default is 0.0. The manuscript’s primary
ONT/PCR and HiFi analyses explicitly used 0.05 for this separate check.

The percentage checks are separate from the **dominance rule**. By default
during same-genus consolidation, the leader can still suppress a candidate
if it has at least twice as many distinct markers and at least 25 more.
A candidate with 40 markers beside a leader with 100 passes the 25% and 5%
checks. The gap of 60 and ratio of 2.5 still demote it.

For an exploratory comparison, tick **Flag dominance only** in the Evidence
explorer. On a fresh mixed screen, add `--flag-dominance` alongside
`--consolidate_species_calls`. This retains an otherwise passing candidate with
the reason `same_genus_dominance_flagged`. The initial evidence requirements,
both percentage checks and explicit background exclusions remain in force.
The warning makes no claim about why the second name has fewer markers.
Changing a decision after inspecting known answers requires independent validation.

To replay the comparison on an existing, complete one-row-per-species evidence table,
put the following tab-separated rows in `rules.tsv` and choose a fresh output path.

```tsv
name	preset	min_mixed_species_fraction	same_genus_reportable_min_fraction	flag_dominance
warning	lineage_aware	0.25	0.05	1
```

```bash
kmersutra-rescore --evidence sample_species_kmer_evidence.tsv --grid rules.tsv --out-dir comparison
```

The output also contains the original preset controls. A blank or zero
`flag_dominance` keeps the original rule. Use an Evidence explorer for tables
containing a species under multiple clades.

For fresh screens, `--audit-read-support` writes `sample_species_read_support.tsv`.
It compares the largest number of distinct sequence IDs at any one length (the count
used by the caller) with the number across all lengths. It works even when read-level
output is disabled and requires additional memory proportional to the number of
distinct ID, label and length combinations. Repeated IDs count once per label and
clade in the pooled column. Distinct IDs need not represent independent molecules.
The audit does not alter a call or export individual IDs.

For example, a candidate with 30 distinct markers alongside a passing species
with 150 has a relative fraction of 0.20. With mixed calls enabled and the
0.25 rule, the weaker candidate stays in the evidence table. That fraction
does not measure organism abundance.

### Find the right file

| Question | Output in the screen directory |
| --- | --- |
| Which species passed? | `species_detection_report.html` and `species_detection_calls.tsv` |
| What would change under other rules? | `evidence_explorer.html` with `--explorer` |
| Did consolidation change a call? | `species_detection_calls_raw.tsv` when consolidation was requested |
| What matched before the rules? | `sample_species_kmer_evidence.tsv` and `sample_species_kmer_hits.tsv` |
| Is there support for a broader lineage? | `sample_taxonomic_kmer_evidence.tsv` and `sample_lineage_interpretation.tsv` |
| Which reads contributed? | `read_level_species_kmer_hits.tsv.gz` if read-level output was enabled |
| Which modules ran? | `module_activation.tsv`. A flat screen can produce a header-only table. |
| Which settings and timings were used? | `screen_reads.log` and, with profiling enabled, `profile_timing.tsv` |

See the [output reference](docs/source/outputs.rst) for auxiliary files.

## Explore the evidence

Click **?** by a decision for its meaning and the selected row's measurements.
**Threshold map** shows which species pass as the sample percentage changes.
**Rule breakdown** separates rows failing one check from those failing several.
Choose a lane in **Read browser** for stacked intervals at full resolution.
The hit table now includes `query_length` as a final column so the browser
can show unmatched flanks after the query file is removed. Read the
[guide](docs/source/explorer.rst) for legacy data, limits and optional
positive-only `--pcr` cohort comparisons.

New screens write **`evidence_explorer.html`** by default. Open this file locally.
The three reporting options use the same evidence and lineage-aware initial
checks. Each restores mixed calls, consolidation, a 5% genus minimum and
dominance thresholds of twofold and 25 distinct markers. The original
background list and fixed alternative-name separation test remain in force.

| Option | Sample minimum | Dominance rule |
| --- | ---: | --- |
| Conservative | 25% of the strongest passing count | Withhold the dominated name |
| Mixed-sample review | 25% | Report an otherwise eligible name with a warning |
| Exploratory | 1% | Report with a warning, then adjust the sliders as needed |

Opening a report or choosing **Reset** always uses its starting settings,
which may differ from all three options. **No sample floor** identifies the
older CLI `conservative` preset, whose sample minimum is zero. The comparison
below the table retains the original presets, names and live settings.
Choose **Compare names** and **Show differences only** to audit a change.

**Withheld after initial checks** lists every passing panel row stopped by a
later rule. Select a row for observed counts, the relevant limit and the
reason. **Below minimum** and **No hits** are separate. Several labels may
represent one species. A withheld name does not establish absence. The full
TSV and Excel exports record the active option and each decision, and the
print view explains the selected row. No file or original call is overwritten.

**Evidence checks** adds three filters to the Explorer and columns to the
full TSV and Excel exports. The original species calls stay unchanged.

- **Same-genus alternatives** shows other names passing the initial checks,
  including names withheld later. The first token is a genus proxy. Where the
  archive supplies an explicit species mapping, these checks group aliases.
  Related names can reflect a mixture or uncertainty in the reference panel.
- **Few repeated markers** identifies initial passes for which fewer than the
  current marker minimum can have two or more hits. An observation can recur
  on a single read. Low coverage can give this pattern for a genuine species.
- **Review only** lists exact-only rows withheld at the sample fraction.
  They pass all initial checks, have a genus token and no competing passing
  name in that genus. Their mapped name is neither reported nor marked as
  background. The number of repeated markers could reach the marker minimum.
  These are leads for review. No names are added to the report.

A verified run companion gives the number of markers seen at least twice.
Given only H hits on U distinct markers, the count is at most min(U, H − U).
At least one marker recurs if H exceeds U. The displayed bounds can be wide,
so an aggregate-only report can suggest more names for review. The optional
companion can narrow this list. No expected names enter these checks.

**Panel breadth** divides distinct observed markers by distinct available
markers in the same panel row. When the run and build companions match,
the Explorer counts their union across source assemblies for observed rows,
up to 500,000 distinct markers per row. One marker shared by several source
assemblies counts once. The denominator is absent without sufficient data.
For older reports, the optional `kmersutra-explore --panel-counts` TSV takes
`sample_id`, `species_name`, `clade`, `panel_markers` and `evidence_sha256`.
Use the digest of the complete input to `--evidence`. Only supply counts
from that sample's panel. Partial tables are allowed. The digest binds the
table to the input but cannot validate how the supplied counts were obtained.
A small marker inventory can inflate this fraction. Marker breadth measures
neither genome coverage nor abundance.

### Panel-aware review (experimental)

Expand **How much of each marker panel matched?** to compare the live report
with a fixed alternative. The opening report, three live options and original
call table remain available. Changing a slider changes the live side of this
comparison. The fixed side uses the following procedure.

1. Apply the `lineage_aware` initial minima to each label and clade independently.
   Require 20 distinct markers, 20 exact hits, five supporting IDs at one
   length, two positive lengths, longest k of at least 101 and signal score
   of at least 0.50. That heuristic can saturate. It is not a probability.
   Exclude supplied background candidates and their mapped aliases before
   ranking. The legacy options preserve their original background behaviour.
2. Let C be the largest passing distinct count and B the highest passing
   fraction of retained markers observed. With M markers available on
   the row, require at least `ceil(C / 4)` observed markers **or**
   `ceil(B × M / 4)`. Different rows may lead the two comparisons. An
   eligible row without a denominator disables this review for the sample.
   An impossible denominator or a conflicting supplied count is an error.
3. Compare with the strongest initially eligible row in the same genus by
   observed count, including rivals below the sample minimum. Use the first
   token of the mapped name as a genus proxy. Withhold below 5% of that leader.
   If a different species has at least twice the count and 25 more markers,
   record a warning. Warnings alone do not enter the reported set.
4. Count each mapped species once if any row qualifies. Without an explicit
   inventory the original labels define the identities. Never add overlapping
   clade counts. The panel TSV and **Panel review** worksheet keep the source
   rows, both cut-offs and rival. Small panels and related species can still
   give misleading results. This policy needs evaluation on independent data.

To review a saved table with a matching denominator file, choose a new output
path and run

```bash
kmersutra-explore --evidence sample_species_kmer_evidence.tsv \
  --panel-counts panel_counts.tsv --output panel_review.html
```

The Python entry point `kmersutra.panel_review.assess` expects validated
evidence for one whole sample with a positive integer `panelMarkers` on each
eligible row. Provide a complete `species_map` to group aliases. The returned
`reported` and `warnings` lists are disjoint. Never convert unavailable
decisions into negative results. Neither policy reads expected species.

Competition diagnostics in the native caller use the largest count per
other label. The lineage table distinguishes reportable rows, original
labels and species. Pass a verified `species_map` to
`interpret_lineage_evidence` when collapsing known aliases.

### Additional live presets

In a mixed sample, the percentages compare distinct markers to the strongest
label passing the initial checks. The **1% review** uses Lineage-aware evidence
minima and a 1% sample fraction. The CLI **conservative** preset keeps the same minima and has
no sample fraction. The Explorer labels this preset **No sample floor**. Both retain the starting within-genus settings. Strict also
raises the absolute minima. When mixed calls, consolidation and same-genus
review are enabled at the start, a separate card toggles the dominance rule
alone. The warning and 1% views are exploratory. No rule uses the expected list
or limits the number of additional names. If present, a comparison list is
applied after reporting. An unlisted name warrants review. The comparison
table and live settings can be saved in Excel. All names can be exported to TSV.

For species markers missing their species label, the panel reader requires a
species rank, a non-root numerical taxid, a matching evidence name and clade,
and consistent source taxids when present. This is an internal consistency
check. It cannot verify an external taxonomy. Unresolved rows remain in hit
summaries as `species_unassigned` and cannot generate a species call. Conflicting
recovered label pairs stop loading. Panels with explicit names retain them.

Use **Read browser** for overlapping marker hits and **Overview** for the reporting
controls. Use `--explorer summary` for counts only or `--no-explorer` to skip this
file and screen companion. Running with `--no_read_level_hits` excludes individual
reads and their distributions. A matching database companion can still supply
**Genome browser** from aggregate marker counts.

**Database builds now save a separate `species_kmer_panel.loci.zip`.** Keep
it beside the panel. New flat screens find it automatically and record
`explorer_support.zip` alongside the output tables. The database companion
links retained markers to their source assembly and contig. The screen
companion records which markers actually had hits. The explorer checks
that the files belong together. A missing or incompatible companion disables
the corresponding view. Existing panels and count tables remain usable.
Source verification adds a build pass. Use `--no-marker-loci` to skip it
or `--require-marker-loci` to require complete provenance.

For example, rebuild the small artificial report with the saved positions
and add bases for the previewed query. Omit the line beginning with
`--reads` for a sequence-free display.

```bash
kmersutra-explore \
    --evidence demo/screen/sample_species_kmer_evidence.tsv \
    --by-k demo/screen/sample_species_kmer_hits.tsv \
    --read-hits demo/screen/read_level_species_kmer_hits.tsv.gz \
    --support demo/screen/explorer_support.zip \
    --panel-loci demo/panel/species_kmer_panel.loci.zip \
    --reads examples/species_a.fna --read-format fasta --include-bases \
    --output demo/explorer.html
```

Open **`demo/explorer.html`**. Select a marker in **Genome browser** and use
**Show on read**. Colours indicate marker lengths in the read view. The
reference rings distinguish single and repeated locations. Marker breadth is
the fraction of reference bases overlapped by marker intervals. It cannot
establish sequencing depth or whole-genome recovery.

Choose **Overview**. Try the Legacy preset and lower Positive sequences to one.
The specimen now meets the reporting criteria. The same ten distinct markers
support the call throughout. Click **Reset** to restore the starting rules.

Use **Excel** to save the active settings, all label rows and available evidence.
Use **Save PDF** and select PDF in the print dialogue. Check privacy before
sharing. Original read IDs and query bases are omitted unless requested.

For older panels, `--references examples/explorer_references.tsv` illustrates
a comparison with supplied FASTAs. These positions are labelled as an external
comparison. They cannot establish which assembly contributed a panel marker.

An integrated report or a verified screen companion restores the screen settings.
For saved evidence, only
`--evidence` and a new `--output` path are required. The standalone TSV replay
starts with lineage-aware reporting and a 5% within-genus minimum. The browser
performs all calculations locally. No service or connection is needed.

See the [explorer guide](docs/source/explorer.rst) for available controls, checks,
mock-community labels, benchmarks, examples and limits.

## Revisit reporting thresholds without screening again

Keep the complete `sample_species_kmer_evidence.tsv` from each screen, including
the rows with zero hits. The evidence survives even if you disable read-level
hit export. A second command can now rerun the species caller and consolidation
directly on these counts.

```bash
kmersutra-rescore \
    --evidence demo/screen/sample_species_kmer_evidence.tsv \
    --out-dir demo/review
```

Open `demo/review/index.html`. Move the slider to see how the minimum marker
count changes with the strongest signal in each sample. Select **Changed report
status** to see which species enter or leave the report. The default comparison
holds the within-genus minimum at 5%. Settings selected after inspecting results
are exploratory.

You can also supply a complete independent benchmark `evidence.zip`. The command
checks the saved decisions before publishing an alternative report. Use
[`--grid` for a partial parameter scan](benchmarks/rescore/README.md), including
the minimum number of reads, distinct markers or supported lengths. A different
panel, mismatch allowance or read subset still requires a new screen.

### Find the rule that withheld a species

For a complete exact screen, compare the original benchmark rule with the
other presets and inspect the same-genus review flags in a separate folder.

```bash
kmersutra-review \
    --evidence demo/screen/sample_species_kmer_evidence.tsv \
    --out-dir demo/decisions
```

Open `demo/decisions/index.html` and choose **Changed report status**. A
sample-wide cut-off can be set by an unrelated species. In contrast, a
same-genus demotion identifies the other species in the group. The
[reporting comparison](benchmarks/recovery/README.md) explains the fixed
controls, optional truth table, and why review flags preserve genuine mixtures.

## Public benchmarks

**Accelerated exact screening is automatic from 0.53.0rc1** for a single
exact panel when every marker is at least 48 bases long. This includes a
plain `--panel` command with no module manifest. A shared 16 MiB NumPy table
rejects impossible positions. Every candidate still has to match the full
marker. Check `screen_reads.log` for “Using exact prefix filter”. Mixed panels
containing a shorter marker, hierarchical cascades and fuzzy rescue keep the
standard paths. Use `--no_fast_exact` for the original matcher or `--fast_exact`
to require acceleration. Reporting presets and thresholds are unchanged.

The [speed comparison](benchmarks/speed/README.md) checks saved table agreement.
The [paper benchmarks](benchmarks/paper/README.md) compare reporting rules and
run KrakenUniq and Perseus alongside Kraken2 on the original public mock panels.

The [public benchmark directory](benchmarks/public/README.md) contains archived
tables, expected organisms, checksums, accession links and instructions for
obtaining the reads. The multi-gigabyte read files remain at the public archives.
Build an interactive summary from the bundled data without a new screen.

```bash
python scripts/public_benchmark_report.py --output benchmark_runs/public.html
```

| Public community | Species with exact matches | Reported by the indicated rules |
| --- | --- | --- |
| ONT Zymo D6300 · ERR5396170 | 10 of 10 | Expanded panel, 2 of 10. A separate reference-label panel reported 10 of 10 at a threshold selected on that sample. |
| HiFi ATCC MSA-1003 · SRR9328980 | 20 of 20 | Primary rules, 10 expected and no additional species. Conservative preset on the same matches, 19 expected and three additional species. |

A change in the panel can alter which markers match. A change in the reporting
rules can alter the species list even when the matches stay fixed. These are
results from two mixtures. They do not establish clinical performance.

For a new comparison, check the [ONT](docs/source/benchmarks/zymo_d6300.rst)
and [HiFi](docs/source/benchmarks/atcc_msa1003.rst) instructions first.
Audit references before building and label the resulting calls against a truth
manifest. The audit can check declared accessions and FASTA checksums where
available. Missing information limits what the audit can exclude.

```bash
kmersutra-audit-reference-panel \
    --genome_config kmersutra_genome_config.tsv \
    --truth_manifest mock_community_truth.tsv \
    --out_table reference_panel_audit.tsv \
    --fail_on_leakage

kmersutra-label-mock-calls \
    --calls_table species_detection_calls.tsv \
    --truth_manifest mock_community_truth.tsv \
    --out_table labelled_calls.tsv.gz \
    --out_category_counts truth_category_counts.tsv \
    --out_coarse_label_counts coarse_label_counts.tsv
```

## Troubleshooting

- **The command is missing.** Activate the environment used for installation.
  Check `python -m pip show kmersutra` and `command -v kmersutra-screen`.
- **The panel is missing or has few markers.** Check paths relative to the
  working directory, reference roles and retained counts by rank in the panel
  report. Adding relatives can reduce the number of species-specific markers.
- **There are hits but no calls.** Read the example above. Check each minimum
  in the log and the separate within-genus decision. Keep the original evidence
  when comparing settings.
- **A sample looks empty.** Confirm that the input was read successfully, that the
  run completed, and that the report belongs to this sample. A missing output
  and a completed screen with zero matches have different meanings.
- **A benchmark stopped partway through.** Inspect the task log and failed-task
  directory. Use the same configuration for a resume. Keep changed inputs in a
  separate run directory. See [reproducibility](docs/source/reproducibility.rst)
  and [troubleshooting](docs/source/troubleshooting.rst).

## Tests and documentation

```bash
python -m pip install -e ".[dev,all,docs]"
bash run_quality_checks.sh --results-dir "$PWD/test_results" --run-label local
bash scripts/build_documentation.sh --output-dir docs/html
```

Open `test_results/local/coverage_html/index.html` for uncovered lines and branches
or `docs/html/index.html` for the local guide. The badge above is a measured
release snapshot. [GitHub Actions](https://github.com/peterthorpe5/kmersutra/actions/workflows/ci.yml)
reports the current line, branch and combined percentages for each tested revision.
Both line coverage and combined coverage must exceed 95%. The measured scope
is the installed `kmersutra` package including the CLI. Supporting scripts and
supplementary analyses are checked separately. The [development guide](docs/source/development.rst)
describes how to refresh the badge. Generated test results and site builds stay
out of Git.

## Citation and licence

See [CITATION.cff](CITATION.cff) for software citation details. A permanent
software identifier and [licence selection](docs/LICENCE_SELECTION_REQUIRED.md)
are pending. Earlier entry points are documented in [command compatibility](docs/CLI_COMPATIBILITY.md)
and [legacy scripts](scripts/legacy/README.md).

## Auditing marker spacing

Add `--non-overlapping --require-marker-loci` to a panel build with a fresh
output directory. Keep the unfiltered `candidates.tsv.gz` for audit and
screen the final `species_kmer_panel.tsv.gz`. This option costs extra reference
passes and temporary disk space. Individual module Parquet export is unsupported
in this mode. The historical settings remain available without the new flag.

The cross-k distance is an interval gap for different lengths. Alone it
does not guarantee disjoint intervals. With physical spacing enabled, the
global candidate sampler also avoids reusing bases between consecutive
same-length proposals. A separate check maps every completed candidate to
both strands of every declared source. It uses every exact copy in the
original linear contig, including repeated and reverse-complement placements.
Coordinates are zero-based, with the end excluded. Adjacent intervals are allowed.

The check visits assemblies in genome ID order, then each FASTA contig and its
placements in increasing start and length order. An intersection removes the
later marker from the entire panel, including other copies. Earlier exclusions
are permanent, even if a subsequent assembly eliminates the earlier winner.
This conservative procedure never fills vacated quotas or maximises retention.
It applies after existing ranking and limits, including the compact build cap.
Check `marker_retention.tsv` by label and length, including rows with zero
survivors. `source_intervals.tsv` counts placements intersecting any other
placement before filtering and checks that none survive in conflict. Earlier
candidate sampling summaries still describe the unfiltered stages.

Missing markers or ambiguous sources stop the check. The guarantee applies
only to recorded source assemblies and masked regions included by the build.
It cannot establish where a marker occurs in undeclared assemblies, across
circular origins or on every query read. The Explorer displays actual query
matches. Overlap there is possible and should remain visible.
