# Changelog

All notable user-facing changes are recorded here. Historical release notes are
retained under [`docs/history/release_notes`](docs/history/release_notes).

## 0.53.0rc10 (unreleased)

- Count competing names once using their strongest row and separate lineage
  counts for rows, labels and mapped species. Repeated clades of a single
  species no longer indicate a mixture or multiple weak neighbours.
- Add a separate experimental panel-aware review in the offline Explorer.
  Compare row-level marker breadth and counts, check all eligible genus
  rivals and distinguish warnings from reports. Export TSV and Excel.
- Keep the primary settings, saved evidence, matching and database build
  unchanged. Display a clear reason when counts are unavailable.

## 0.53.0rc9 (unreleased)

- Offer three complete reporting options and explain each decision in the
  offline Explorer and exports. Show all rows withheld after initial checks
  separately from the narrower review shortlist.
- Preserve original screen settings on opening and reset. Matching, panel
  construction, CLI presets and the default caller remain unchanged.

## 0.53.0rc8 (unreleased)

- Inspect names withheld by the sample fraction, competing names in a genus,
  and the number of markers seen more than once. Keep suggestions separate
  from calls. Show bounds when only aggregate counts are available.
- Check the distinct count for every marker length against verified support.
  Export review fields to TSV and Excel, including columns beyond Z.
- Display the fraction of retained markers observed when matching build
  records or explicit counts are available. Pool assembly copies only once.
- Preserve all default screen, panel, call and consolidation settings.

## 0.53.0rc7 (unreleased)

- Compare fixed reporting rules and live settings in the offline Explorer.
  Inspect changes by name, open each row's evidence and save the comparison
  as TSV or in the Excel workbook. No default threshold has changed.
- Handle blank species fields consistently during panel loading, zero-hit
  completion and optional coordinate capture. Preserve unresolved markers
  separately and reject ambiguous recovered labels.

## 0.53.0rc6 (unreleased)

- Keep the existing caller as the default. Offer a dominance warning in mixed
  screens, named replay scenarios and the offline Evidence explorer. The warning
  leaves both percentage thresholds in effect.
- Add an optional count-only audit for sequence IDs pooled across marker lengths.
  Keep existing evidence tables and the original single-length support metric.
- Apply the historical dominance rule to saved support files that predate the switch.

## 0.53.0rc5 (unreleased)

- Keep zero-support species and clade combinations when one species occurs
  under more than one clade.
- Add optional physical source interval checks for all panel build modes. The
  global candidate sampler also spaces same-length proposals in this mode.
  Existing panels and reporting defaults are unchanged.

## 0.53.0rc4 (unreleased)

- Save query length in the hits table. Stream records to the writer and retain
  existing read-level opt-outs and support for earlier files.
- Add aligned read schematics, threshold maps, rule breakdowns, explanatory
  buttons and an optional PCR comparison to the offline explorer.
- Keep resolved marker profile, sampling order and quotas with the database.
  Use temporary SQLite storage for marker associations across assemblies.
- Keep the existing marker matching and species reporting rules.

## 0.53.0rc3 (unreleased)

- Record verified source positions in `species_kmer_panel.loci.zip` at panel
  build time and per-marker support in `explorer_support.zip` at screen time.
  Loading saved rules requires agreement with all original calls. Both files
  are optional for viewing a table of counts.
- Write the offline explorer by default. Use `--no-explorer` to opt out.
- Link colour-coded, stacked query intervals to marker positions on supplied
  assemblies. Keep repeated placements, unplaced markers and empty contigs
  explicit. Summarise hits across every positive sequence ID per label.
- Add downloadable Excel workbooks, vector graphics and printable PDF reports.
  Keep original identifiers and query bases opt-in. Existing hit tables,
  evidence counts and species calls use their original formats.

## 0.53.0rc2 (unreleased)

- Add `kmersutra-explore` for interactive reporting on saved evidence, with
  optional per-length summaries, sampled query positions and mock answer keys.
- Add opt-in `kmersutra-screen --explorer` and `--explorer tracks`. Existing
  screening, reporting defaults and benchmark commands remain unchanged.
- Check the offline rule engine against native calls, including repeated names
  in different clades, and export settings, full TSVs and SVG figures.

## 0.53.0rc1 (unreleased)

- Automatically use the verified exact prefix filter on compatible single panels.
  Use `--no_fast_exact` to request the standard matcher. The Python API accepts
  `None` for automatic choice and keeps explicit booleans as overrides.
- Add a separate archived reporting comparison and matched public mock benchmarks
  for KrakenUniq, Kraken2 and Perseus. Preserve all existing reporting defaults.

## 0.52.0 (unreleased)

- Check canonical paths in four benchmark tests and exercise a symlinked
  temporary directory in CI, covering macOS temporary directory aliases.

- Added `kmersutra-review` for saved exact evidence, a fixed comparison of
  reporting rules, and an offline inspection page. Flags identify co-occurring
  candidates without changing the original report or any default preset.
- Corrected decimal cut-off equality and the report layer when same-genus
  demotion is disabled. Reuse sample totals when computing competing support.
- Updated the independent benchmark to account for unresolved Perseus IDs
  and to pass the requested thread budget through Slurm and OpenMP.

- Added `kmersutra-rescore` for reapplying the species caller and consolidation
  to saved evidence, with configurable settings, per-species changes and an
  interactive report. The original screening defaults are unchanged.
- Fixed the paired benchmark rejecting larger CPU allocations. It now records
  the scheduler allocation separately from the eight application threads.
- Added an opt-in exact matcher for flat panels with all k values at least 48.
  A separate Slurm benchmark compares runtime, CPU time, peak memory and
  output checksums on four public libraries.

- Added an offline, searchable HTML report with sortable tables, explicit preview
  limits, reportable rows and separate context for subthreshold evidence.
- Added a worked example, diagrams and field definitions. Included compact
  benchmark tables, accession links and SHA-256 manifests for two public runs.
- Checked command entry points and error paths with synthetic data. The coverage
  gate now includes the CLI and requires both line and combined coverage above 95%.
- Converted Python function documentation to Google style and added checks for
  missing parameter, return and yield descriptions.
- Fixed benchmark startup and resume checks, redacted NCBI keys in run metadata
  and protected complete downloads from interrupted replacements.
- Rejected incomplete input records and ambiguous paths in transferred reports.
- Removed checked-in test outputs, generated web pages and duplicate historical
  files. Kept source documentation, release history, benchmark inputs and tests.

## 0.51.2 - 2026-07-31

### Fixed

- Replaced the unusable ATCC placeholder panel path with a complete,
  leakage-controlled reference-preparation workflow.
- Removed the shell-specific AWK reference gate that failed on implementations
  where `index` is reserved; the gate is now implemented and tested in Python.
- Prevented the established Plasmodium/outgroup v4 panel from being treated as
  an ATCC target panel. It remains background evidence in the extended build.

### Added

- `kmersutra-prepare-atcc-reference` commands for taxid planning, genome-config
  finalisation and reference-gate evaluation.
- Restartable Slurm stages for target and genus-neighbour acquisition, truth
  accession exclusion, reference audit, v0.46-profile panel construction and
  atomic completion tokens.
- Unit tests for target/genus planning, role and accession deduplication,
  held-out target coverage, truth-sequence leakage and gate blocking.

### Changed

- Package version increased from 0.51.1 to 0.51.2.
- The ATCC example configuration now enables the hierarchical module manifest
  produced by the reference build.

## 0.51.1 - 2026-07-30

### Fixed

- ATCC benchmark submission now requires explicit `--database-root` and
  `--ai-model` paths, while retaining environment-variable compatibility.
- Unresolved `${VARIABLE}` placeholders fail before stage execution with the
  missing variable names and corrective guidance.
- Removed the invalid `nose2` table that caused third-party `nose2` to fail
  while reading `pyproject.toml`; KmerSutra continues to use `unittest`.
- Restored the public ONT Zymo D6300 screening workflow as a current
  Slurm-native wrapper.

### Added

- Read the Docs-style Sphinx source, offline HTML build and automated
  documentation validation.
- A browsable guide covering installation, concepts, panel construction,
  screening, outputs, Slurm, reproducibility, troubleshooting, ATCC and Zymo.
- Named-output test and quality scripts that collect all generated artefacts
  beneath a dated result directory.
- Deterministic `kmersutra-package-inventory` TSV generation.
- Shell syntax and benchmark-interface regression tests.
- Expanded compressed-I/O, deterministic depth-subset, Parquet and taxonomy
  tests, raising whole-package branch coverage from 78% to 80%.

### Changed

- Package version increased from 0.51.0 to 0.51.1.
- Generated test logs, coverage outputs and package inventories no longer
  belong in the repository root or the user's home directory.
- Historical shell workflows are documented separately from current benchmark
  entry points.
- The enforced branch-coverage floor is ratcheted from 75% to 80%.

## 0.51.0 - 2026-07-30

### Added

- Generic, manifest-driven mock-community truth labelling.
- Reference-panel leakage audit for truth assembly accessions, sequence
  accessions in FASTA headers and exact FASTA checksums.
- Downloader support for explicit accession exclusions.
- Deterministic, one-pass FASTQ/FASTA depth-series generation.
- Restartable benchmark controller with checksummed stage manifests, atomic
  output publication, safe resume and controlled stage reruns.
- Locked Slurm workflow for ATCC MSA-1003 PacBio HiFi dataset SRR9328980.
- Publication-facing README, citation metadata, continuous integration,
  coverage configuration and packaging checks.
- Compatibility regression tests for every v0.50.1 console command.

### Changed

- Package version increased from 0.50.1 to 0.51.0.
- Python package discovery now excludes the separate historical AI validation
  scripts and all tests from built wheels.
- Historical inventories, release notes and test logs moved under
  `docs/history`.

### Compatibility

- Every v0.50.1 console command is retained unchanged.
- Historical option aliases such as `--calls_tsv`, `--out_tsv`,
  `--training_tsv`, `--out_summary_tsv` and `--out_evaluation_tsv` remain
  supported.
- The Zymo-specific truth command remains available. New benchmarks should use
  `kmersutra-label-mock-calls`.

## 0.50.1 - 2026-06-09

- Canonical bounded transformed-feature AI validation release.
- See
  [`docs/history/release_notes/V0_50_1_RELEASE_NOTES.txt`](docs/history/release_notes/V0_50_1_RELEASE_NOTES.txt).
