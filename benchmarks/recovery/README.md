# Review species decisions from a saved exact screen

Use this comparison to locate a reporting decision. It keeps the original read
matches and writes a separate report. No preset, primary benchmark result,
database or previous screen is replaced.

## Run a comparison

From a checkout installed with `python3 -m pip install -e .`, use one of the
following examples with a new output directory.

```bash
kmersutra-review \
    --evidence benchmark_results_v7/results/evidence.zip \
    --out-dir review/v7

kmersutra-review \
    --evidence results/sample_species_kmer_evidence.tsv \
    --out-dir review/sample
```

Keep the complete evidence table, including zero-hit rows. A filtered list
changes competitors and cannot be reconstructed. The command accepts a native
TSV or TSV.GZ from an exact screen, or the original independent evidence ZIP.
It rejects observed fuzzy hits. A table without fuzzy hits cannot by itself
prove the screen settings or completeness. Check the original configuration.
Review assumes a flat panel, mixed reporting, ordinary consolidation with a
0.05 genus minimum and no background list. Non-standard settings, grouped
reference labels or a different taxonomy need separate review.

For a native input, the optional `--truth expected.tsv` takes the tab-separated
columns `sample_id` and `species_name`, one expected name per row. Use exactly
the panel spelling. Every sample must be represented. A single dash as the
species name is an explicitly empty control. Without a key, scoring columns
remain blank. The ZIP has its own reference membership and immutable controls.
Truth is only used for evaluation. Keep a separate record of any aliases.

## Read the output

Open `index.html` offline. Use **Compare all libraries and saved subsets**
to select a library, then compare the primary rule against one alternative.
Use **Changed report status** to see the names behind apparent gains.
For a candidate absent from the primary report, read `primary_stage`,
`failed_checks`, `sample_leader`, `primary_marker_floor` and
`conservative_reason` in `decisions.tsv`. The 0/1 columns give the outcome
of each rule. Missing markers and failed criteria remain visible. Review flags
do not change the underlying calls.

| Rule | What it tests |
| --- | --- |
| lineage_aware | The fixed benchmark rule. It compares passing marker counts across the whole sample at 25%, then applies within-genus consolidation. |
| conservative | The same initial checks and consolidation, with the across-sample fraction set to zero. |
| legacy and strict | Additional controls using the existing presets. The normal CLI defaults to legacy. This comparison explicitly enables consolidation for all four controls. |
| genus_review | An experimental test of withholding every remaining multi-species genus after conservative reporting. It can exclude genuine co-occurrences. Never treat these cases as negatives. |
| marker_count | At least 20 distinct markers only, without consolidation. |
| initial | All absolute primary checks, before either relative comparison. |
| length_control | The conservative checks with at least one supported length and no longest-length minimum. Use this same rule for single-length and multi-length comparisons. |

`multiple_candidates` means that more than one species passed the initial checks
in that genus. `multiple_survivors` means that at least two survived conservative
consolidation. A name token is used as the genus proxy. Non-standard names,
uncultured taxa and synonyms can group incorrectly. Check the reference map.
`relative_cutoff` marks a sample-wide effect. A `genus_demotion` flag refers to a
separate step that compares members of one genus. Record both when they coincide.

`summary.tsv` reports outcomes and changes relative to conservative. For the
stress test the strongest initially passing species determines which genus
to omit. The remaining species retain their original measurements. Counts
in `other_genera_gained` and `other_genera_lost` measure how report membership
changes for these unchanged rows. This is a software test. Removing genomes
from a real panel could change the measurements themselves.

`profiles.tsv` records the five underlying native configurations. The other
three comparisons are derived from those calls as specified in `plan.json`.
`audit.json` records input and output digests and the number of archived checks.

## Reproduce the fixed comparison

The companion recovery package contains the public summary tables. Keep its
data outside the source checkout. With the updated checkout installed, run

```bash
python3 -I benchmarks/recovery/reproduce.py \
    --data "$HOME/Downloads/KmerSutra_recovery_v2/data" \
    --out-dir "$HOME/kmersutra-review-01"
```

The driver checks the fixed plan and input digests, 5,375 original decisions
and 12 v7 species sets. It also writes `depth.tsv`, `lengths.tsv` and
`verified.json`. Single-length rows are excluded from historical parity.
The original primary rule requires two lengths and cannot be used to compare
a single-length panel. Depth subsets share reads and source material.

This retrospective exercise does not estimate specificity or independently
validate a setting. For a new test, set aside a new community and fix the
panel, naming scheme, positive and empty controls and reporting rules before
seeing the answers. Include both genuinely co-occurring relatives and
species whose close relatives are absent. Preserve the unlabelled review
before supplying an answer key, and compare the two decision tables
excluding `expected`. Report expected species lost as well as gains in each
library. Keep KrakenUniq and Kraken2 comparisons on the same references.
