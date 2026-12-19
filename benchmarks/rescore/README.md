# Revisit species calls from saved evidence

Keep the complete `sample_species_kmer_evidence.tsv` from each screen. It contains
the counts for the whole panel, including species that fell short of the
reporting criteria. This table is small enough to keep even when you disable
read-level hit export. Keep the input manifest, panel identity, original
settings and calls for provenance.

## Run a partial parameter scan

Install the checkout with `python3 -m pip install -e .` to register the command.
From the repository root, use either the [worked example](../../README.md)
or a complete archive from the independent benchmark. Choose a new output
directory each time. Existing directories are protected.

```bash
kmersutra-rescore \
    --evidence demo/screen/sample_species_kmer_evidence.tsv \
    --out-dir review/demo

kmersutra-rescore \
    --evidence benchmark_results_v7/results/evidence.zip \
    --out-dir review/benchmark
```

Open `index.html` locally in a browser. The slider shows the settings that
change only the relative support required across the sample. Choose a separate
preset or combination from the menu. Select **Changed report status** to see
which species entered or left the report, then inspect their marker counts,
supporting reads and the reason for the decision. Export the visible rows as
TSV or use the full tables on disk.

## What the command reuses

For a plain or gzipped TSV, include **all** species in each sample. Dropping rows
can change the strongest signal, conflict scores and same-genus comparisons.
A standalone file cannot prove the panel is complete. The command assumes
mixed samples, standard consolidation and no background list. It uses
`lineage_aware` as a comparison point. It cannot infer non-standard settings
from the counts. Expected species and accuracy fields are blank.

For the independent benchmark ZIP, the command reads tables in memory. It
checks the design and sample tables against the hashes in the archive,
checks that each panel is complete and reproduces every field of the saved
baseline decisions. It also compares the reported species sets with the
archived results at all three predefined settings. Disagreement stops the
scan. Community labels are used to score the resulting calls, never to make
them. Keep the original archive and its separate checksum record.

The same species caller and consolidation functions run for every setting.
Changing the panel, marker matching, permitted mismatches, read subset or
quality criteria requires a fresh screen. Counts cannot reveal discarded
matches, read positions or a different assignment of reads.

## How the controls work

The default scan covers 0% to 25% in steps of one percentage point. The
`conservative` and `lineage_aware` presets are the two ends. The additional
`strict` control changes several criteria, so it is separate from this curve.

In a mixed sample the relative threshold compares each passing species with
the largest distinct marker count among passing species in that sample.
The two species can belong to different genera. With 1,000 markers for the
strongest species, a fraction of 0.25 requires 250 markers. Lowering it to
0.08 requires 80 markers. The absolute marker minimum and the checks for
supporting sequences, marker lengths and signal strength still apply.
These percentages describe **relative marker support**, not organism
abundance. Consolidation applies a separate within-genus check, with a
default minimum fraction of 0.05, and retains its other safeguards.

## Compare only the combinations you want

Copy [example_grid.tsv](example_grid.tsv) and edit the rows. A custom grid
replaces the exploratory rows and keeps the three controls. Every row is a
single named combination. There is no automatic cross-product.

```bash
kmersutra-rescore \
    --evidence benchmark_results_v7/results/evidence.zip \
    --grid benchmarks/rescore/example_grid.tsv \
    --out-dir review/selected
```

Use the required columns `name` and `preset` in a UTF-8 tab-separated file.
Use a unique name starting with a letter or digit, up to 64 characters,
using letters, digits, full stops, dashes and underscores. The three control
names are reserved. A preset may be `lineage_aware`, `conservative`, `strict`,
`raw_ont_sensitive` or `legacy`. Leave other cells empty or omit columns to
inherit their preset values. The same-genus setting defaults to 0.05.

| Optional column | Meaning | Permitted values |
| --- | --- | --- |
| `min_unique_kmers` | Distinct markers observed | Integer ≥ 1 |
| `min_positive_sequences` | Supporting sequences | Integer ≥ 1 |
| `min_k_values_positive` | Distinct marker lengths supported | Integer ≥ 1 |
| `min_best_k` | Longest supported marker length | Integer ≥ 0 |
| `min_exact_hits` | Exact matches | Integer ≥ 0 |
| `min_total_hits` | Matches including fuzzy hits | Integer ≥ 0 |
| `min_confidence_score` | Minimum signal score | Fraction from 0 to 1 |
| `max_conflict_ratio` | Recorded for compatibility. It cannot affect decisions in this mixed-mode replay. | Fraction from 0 to 1 |
| `min_mixed_species_fraction` | Minimum support relative to the strongest passing species in the sample | Fraction from 0 to 1 |
| `same_genus_reportable_min_fraction` | Minimum relative support for a same-genus alternative | Fraction from 0 to 1 |

The interactive report allows up to 256 settings including controls, 250,000
species decisions in total, 64 MiB per uncompressed input table and 1 MiB for
the grid. Split a larger scan by **whole samples** or by settings.

## Read and retain the output

| File | Contents |
| --- | --- |
| `index.html` | Standalone explorer with all settings and per-species changes |
| `parameters.tsv` | Effective values, including inherited thresholds |
| `summary.tsv` | Per-sample counts, strongest signal, effective marker minimum and, where labelled, recovery and additional calls |
| `calls.tsv` | Every species under every setting, with original comparison, pre-consolidation call, final layer and reason |
| `audit.json` | Software version, input and output hashes, validation counts and plan hash where available |

`added` and `removed` mark a change in reportable status against
`lineage_aware`. The detailed call can change while reportable status stays the
same. In labelled samples, additional calls are outside the specified mixture.
A zero count alone does not establish specificity on new samples. Precision
is undefined when there are no predictions. Counts across samples can include
the same species repeatedly. Treat settings chosen after viewing recovery as
exploratory and assess them on independent mixtures before changing a default.
