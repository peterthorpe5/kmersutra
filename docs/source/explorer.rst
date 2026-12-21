Evidence explorer
=================

The explorer runs in a modern browser. Its HTML file contains the data, the
reporting rules and the graphics. Opening it requires no server or connection.
The original screen and its species calls remain unchanged.

Build a report
--------------

New species screens produce ``evidence_explorer.html`` by default alongside
the existing report. The explorer starts with the resolved settings for
that run. The default includes read tracks when read-level output is
enabled. Use a fresh output directory. Existing explorers are protected
against replacement. Options for ``kmersutra-screen`` are as follows.

* ``--explorer summary`` keeps counts and omits the coordinate views.
  With the default explorer, ``--no_read_level_hits`` omits read evidence.
  Per-marker totals can still be linked to recorded assembly positions.
* ``--explorer tracks`` requires read-level output.
* ``--explorer-references`` takes the reference TSV described below.
* ``--explorer-bases`` includes the original normalised query sequence
  for retained previews. ``--explorer-ids`` retains original names.
* ``--no-explorer`` omits the interactive report.

With default options a warning is logged if no species rows exist, the
50,000-row limit is exceeded, or minimum marker, positive ID or length
counts are set below one. For a timing comparison, record the display
options. Reference checks add file access and computation. They run after
the existing profiling stages.

To explore a completed screen, point the installed command at a complete
evidence file. Here the screen is in the directory ``screen``.

.. code-block:: bash

   kmersutra-explore \
       --evidence screen/sample_species_kmer_evidence.tsv \
       --output explore.html

You must keep all rows, including those with no matches. The viewer cannot
detect omitted names in a standalone table. It rejects a calls table in
place of measurements. Multiple samples can share one TSV or TSV.GZ.
Each combination of sample, species name and clade must be unique.

With no verified original settings, the standalone reference uses the lineage-aware preset, mixed calls and
consolidation with a 5% within-genus minimum. A table of counts alone cannot
establish the settings used for the original screen. An integrated screen
checks the reference calls against its own saved decisions. When the HTML
opens, it compares every starting decision, report layer and explanation
with the Python reference embedded at generation time.

Database and screen companions
------------------------------

The default panel builder writes **species_kmer_panel.loci.zip** beside
the ordinary TSV.GZ and optional Parquet. The small JSON manifest identifies
the exact panel bytes, configuration, masking policy and checksums. For
every retained species-unique marker the builder checks both strands of
each declared source FASTA. It records the source identity, file digest,
all contig names and lengths, and each occurrence as a zero-based start,
length, local marker number, strand and copy count. Marker keys use SHA-256
of the stored panel word. A palindrome has one position. The builder
never pairs old lists of genome and contig names by their order.

This extra pass reads the configured inputs and can be expensive for
large databases. For timing comparisons record this setting. Use
``--no-marker-loci`` to skip capture. Use ``--require-marker-loci`` to
fail explicitly if a complete companion cannot be produced. By default
the builder logs a warning and keeps the panel on a capture failure.
Use unique assembly IDs and a fresh output directory. A temporary SQLite file groups associations by source and label. Reserve
local space for these links and their index. A single source and label may
hold up to two million distinct markers, two million positions and one
million contigs, subject to the 64 MiB limit per JSON member.

The default flat screen looks for this file beside its panel. If moved,
pass ``--panel-loci`` with the full path. A different panel digest disables
this view. Hierarchical module collections without a single validated panel
identity use the other evidence views. The screen saves **explorer_support.zip**
alongside the tables. Keep both ZIPs intact. The HTML itself is self-contained.

* The support file records counts by marker fingerprint, original settings,
  background names, saved calls and checksums. It holds no read identifiers
  or sequence strings. Review sample labels and assembly metadata before sharing.
* With read output enabled the companion also records query lengths in
  species-unique hit order. Consecutive equal lengths are grouped. More than
  two million groups disables this extra length record. The original hit
  file is required to use these lengths. Recompression changes its checksum.
* A matching support file restores the original rules only after they
  reproduce all saved calls. A missing file leaves the standalone reference
  rules clearly labelled. The genome view needs both files. The screen
  can omit read output and still show assembly positions using marker counts.
  Older aggregate evidence cannot reveal which individual markers matched.
* Use ``--explorer summary`` for a report without a screen companion or
  ``--no-explorer`` to omit both. Missing, mismatched or unreadable companions
  leave the usable parts of the report intact. A corrupt primary evidence
  table is still an error.

For example, re-open the saved screen without supplying genomes or reads.

.. code-block:: bash

   kmersutra-explore \
       --evidence screen/sample_species_kmer_evidence.tsv \
       --by-k screen/sample_species_kmer_hits.tsv \
       --support screen/explorer_support.zip \
       --panel-loci panel/species_kmer_panel.loci.zip \
       --output recorded.html

Add ``--read-hits screen/read_level_species_kmer_hits.tsv.gz`` to include
the read browser if available. Only observed markers contribute to the
footprint. In the panel source view, unplaced means that the marker was
not recorded as coming from that particular assembly. A marker with a
single position in one assembly can occur in several different assemblies.

Additional evidence
-------------------

Include any available optional tables from the same screen. Omit
``--read-hits`` for runs made with ``--no_read_level_hits``.

.. code-block:: bash

   kmersutra-explore \
       --evidence screen/sample_species_kmer_evidence.tsv \
       --by-k screen/sample_species_kmer_hits.tsv \
       --read-hits screen/read_level_species_kmer_hits.tsv.gz \
       --output with_positions.html

The per-length panel checks all seven aggregate measurements. The read
view checks exact and fuzzy counts, positive IDs, supported lengths and
longest k. With per-length counts it checks the corresponding totals for
each k. Counts cannot prove that files came from the same analysis. Keep
the input checksums and records of the original run.

Read browser
------------

Pick a sequence in **Read browser**. The upper trace counts overlapping
intervals. In dense views the trace shows the peak in each display bin.
Overlapping hits stack in separate lanes, coloured by length. Select a bar
or table row to inspect its interval. Use the plus and minus controls to
zoom and drag the slider to pan. A stack shows up to 700 intervals at once.
Paging through the table lets you access every retained interval.

Query positions start at one and include both endpoints. A native start
of 10 and k of 21 occupy bases 11 to 31. A new screen records the query
length in the final column, ``query_length``, of the compressed hits TSV.
It also records the lengths in the companion as a consistency check.
The overview shows a lane for each retained read. Select a lane to inspect
overlaps. Compare absolute base pairs or scale complete reads to 100%.
The overview widens narrow bars for legibility. For exact endpoints use
the interval table. When replaying an older hit table, use
``--reads reads.fastq.gz --read-format fastq`` to check previewed words
and show the whole length. FASTA is also supported. Without a known
length the axis stops at the last hit and no percentage is given.
The footprint merges overlapping displayed intervals. A truncated
preview therefore gives a lower bound.

The violin pools hits across marker lengths for **every positive ID**
in the full hit table for the selected label. Each ID contributes one
observation. Width represents a frequency-weighted Gaussian kernel density
on log10 counts with bandwidth 6% of the plotted range (minimum 0.006).
Dots show observed counts. The median uses unsmoothed counts. A single
value is drawn as a dot. Reused identifiers are grouped. Use distinct IDs
per read. The caller uses the highest ID count at any one k.

The default preview keeps the first eight IDs in hit order for each
panel label, up to 400 intervals per ID and 100,000 intervals overall.
These examples do not estimate prevalence. With ``kmersutra-explore``
use ``--max-reads`` (1 to 1,000) and ``--max-spans`` (1 to 10,000), or
request specific positive IDs using one ``--read-id`` per ID. The complete
histogram and assembly placements remain independent of these limits.
Large ID counts use local temporary SQLite storage.

Identifiers and sequences are omitted by default. ``--include-ids`` keeps
the original identifiers. ``--include-bases`` requires ``--reads`` and
includes the full normalised sequences of retained examples, up to eight
million bases overall. Check the HTML and exports before sharing.

Genome browser
--------------

For panels without recorded positions, compare observed markers with
supplied reference assemblies. This separate view is labelled **External
reference**. The comparison cannot establish the historical source of a
panel word. For example, run this command from the repository root after
following the small example in the README.

.. code-block:: bash

   kmersutra-explore \
       --evidence demo/screen/sample_species_kmer_evidence.tsv \
       --by-k demo/screen/sample_species_kmer_hits.tsv \
       --read-hits demo/screen/read_level_species_kmer_hits.tsv.gz \
       --references examples/explorer_references.tsv \
       --reads examples/species_a.fna --read-format fasta --include-bases \
       --output demo/browser.html

The manifest is a tab-separated file with columns ``species_name``,
``clade``, ``assembly_id`` and ``genome_fasta``. Use the exact panel
name and clade from the evidence table. A relative FASTA or FASTA.GZ path
resolves against the manifest directory. An optional ``sample_id`` limits a
row to that sample. Assign different names to alternative assemblies.
Only supplied references are shown. Record the assembly accession and
version. Supplying the right assembly remains the researcher's responsibility.

KmerSutra searches both strands for the matched panel words observed
in the complete hit table. For fuzzy hits this is the panel word,
which can differ from the sequenced word. Palindromes count once per
position. The strand symbol is relative to the stored panel word. The
viewer keeps all overlapping positions including repeated loci. A single
example position from an old panel cannot substitute for this check.
Positions are within individual FASTA records. There is no wrap across a
record end. A circular overview makes no assumption of circular topology.

* Blue sectors follow contig length, ranked longest first. Teal shows
  markers with a single placement in this assembly. Purple shows every
  possible locus of markers with more than one placement. Orange indicates
  the selected contig and marker. Very short intervals are widened for
  visibility. Use the linked linear track and table for exact coordinates.
* Up to 22 contigs are drawn individually. The grey sector represents the
  remaining length. Choose any contig from the list to bring it into view.
  Each assembly has its own coordinate system. No adjacency is implied.
* **Show on genome** and **Show on read** link the same observed marker.
  Local marker numbers are specific to a panel row in this report. Only
  retained query intervals can be opened. A repeat cannot assign a query
  to a particular copy. Unplaced markers remain in the marker totals.
* Marker breadth is the union of marker intervals per contig summed across
  the assembly, divided by its full length including records without hits.
  A second calculation uses only singly placed markers. Report both. These
  measures depend on marker selection, repeats and fragmentation. They
  cannot estimate sequencing depth, genome recovery or organism abundance.

For portable reports the limits are 100,000 contigs, 200,000 distinct
marker entries across referenced labels and 200,000 placements in total.
Oversized database views are omitted with a warning. Explicit external
comparisons over the limits are rejected. Supply fewer complete assemblies or
samples. The placement pass scans each supplied assembly for each observed
length and may take time for large references.

Follow one decision
-------------------

1. Select a bar, dot or row. Compare the seven initial checks, the
   sample-wide fraction and the same-genus assessment. The signal score
   is a bounded heuristic. It is not a calibrated probability.
2. Change a preset, a slider or a numeric field. Numeric fields accept counts
   above the slider range. Presets replace calling thresholds. They leave
   mixed-call mode, consolidation, background and genus controls unchanged.
   The original gap and ratio against other names remain fixed.
3. Open **Sensitivity** to see calls across a 0–100% range of sample-wide
   minimum fractions. The strip follows the selected row. Select a 1% step
   to apply it. The other rules stay fixed.
4. Use **Across samples** to inspect matching name and clade pairs. Columns
   follow the sample menu. Select a cell to inspect it. The view ranks rows by
   peak marker count for the displayed samples and keeps the selection in
   view. A dash means the row was missing. Grey means zero hits.
5. Filter the table to **Added or removed**. Search and sorting only change
   the table. The full panel always determines thresholds. **Reset** restores
   the original reporting rules in this file.

The evidence map uses logarithmic axes and omits zero-hit rows. Distinct
markers sum across lengths. Positive sequences use the maximum number of
distinct sequence IDs at any one length. Hits include repeated occurrences.
The table percentage uses the maximum marker count across all rows in the
sample. The sample-wide threshold uses the strongest row that passed the
initial checks. These denominators can differ. Neither estimates abundance.

Mixed calls compare passing names. Where a name occurs under several clades,
one qualifying row can retain the name for other passing rows. Genus review
uses the first token of the label as a proxy for genus. Both a sufficient
marker gap and ratio can demote a neighbour even with the genus fraction
set to zero. The default gap is 25 markers and the default ratio is two.
The panel, k-mer lengths searched, mismatch allowance and matching method
are fixed. Changing them requires a new screen.

Mock communities and archives
-----------------------------

Add ``--truth expected.tsv`` to a standalone replay to score known samples.
Use the exact columns ``sample_id`` and ``species_name`` with one expected
pair per row. A single dash as the sole name for a sample declares a known
negative. Cover all samples explicitly. Expected names never enter the
caller. Additional reports are names outside the expected set.

The command also accepts a complete v7 or paper benchmark ZIP directly
with ``--evidence``. It checks v7 controls or the paper manifest, member
digests and saved decision pairs. Verify the external archive hash separately.
Paper archives preserve the inventory mapping between labels and organisms.
Reported rows count panel entries. Distinct species totals count a mapped
organism once. Standalone tables without a mapping count distinct names.
A repeated sample or a depth subset is not an independent validation library.

Save and verify
---------------

Use **Export** to save the full sample as a TSV, the active chart as SVG or
the rules and source hashes as JSON. **Load saved settings** checks the
version, source hashes and reference settings. The TSV includes zero rows
even if they were hidden. Spreadsheet formula prefixes in text fields are
escaped. Keep the original inputs as the authoritative records.

**Excel** creates a real XLSX workbook locally. The evidence sheet covers
all rows in the active sample. Optional sheets contain the complete
per-ID frequency distribution, retained intervals for the selected label,
contigs, marker multiplicity, all positions for the selected assembly,
rules and provenance. Bases are excluded. **Save PDF** opens the local
print dialogue. Choose Save as PDF, A4, with browser headers and footers
disabled. This is a summary of the strongest ten rows, active rules and
the selected evidence. Use the workbook for complete tabular results.

For compatible rules, **Replay in Python** exports a one-row settings TSV.
Use the same source with the existing rescoring command. For example,
save the grid as ``rules.tsv`` and run the following command.

.. code-block:: bash

   kmersutra-rescore \
       --evidence screen/sample_species_kmer_evidence.tsv \
       --grid rules.tsv \
       --out-dir independent_check

Compare the ``explorer`` scenario in ``independent_check/calls.tsv`` for the
same sample. The other three scenarios are preset controls. The grid is
available for a standard mixed, consolidated replay with unique names,
default dominance settings and no background or alternative-name constraints.
Paper archives and other configurations retain the JSON export.

The viewer accepts up to 50,000 evidence rows and 64 MiB of embedded data.
Separate very large runs by whole samples. Use fresh output paths on a file
system supporting hard links. Large position tables require extra I/O.
Exploratory decisions must remain separate from predeclared benchmark
results. Assess any rule chosen with a known answer key on new material.

Interpreting a decision
-----------------------

Use the question mark beside a decision for an explanation with current
observed and required values. A reported name passes the current rules.
A neighbour passed the first checks but a relative rule kept it out. The
strongest row in the sample can be from another genus. Below minimum
indicates some matches and a failed initial check. No hits means zero
observed matches. These are reporting decisions on fixed observations.

The threshold map changes just the sample fraction. Select a cell to apply
the displayed value. The rule breakdown shows losses at each stage and
separates single from multiple failures. When the initial checks leave one
name, the sample fraction has no effect. The full-range option extends
count sliders to the observed maxima.

PCR comparison
--------------

To explore a positive-only comparison, use a complete evidence TSV for
all libraries and a separate UTF-8 tab-separated assessment file.

.. code-block:: bash

    kmersutra-explore --evidence cohort.tsv --pcr assessment.tsv --output cohort.html

Provide one row per sample with exact ``sample_id``, ``pcr_status``,
``pcr_species_canonical`` and ``include_in_primary_comparison`` columns.
For positives, use ``positive``, semicolon-separated canonical names, and
``true``. For an unassessed sample, use ``unknown``, an empty name and
``false``. No negatives are inferred. Every listed name contributes one
sample–species pair, even if missing from the panel. Calls outside these
records are unconfirmed. Assessment data enter after calling. No labels
are used to fit thresholds. This view does not estimate specificity.
