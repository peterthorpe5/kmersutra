Output guide
============

Primary screening tables
------------------------

.. list-table::
   :header-rows: 1
   :widths: 35 65

   * - File
     - Purpose
   * - ``species_detection_calls.tsv``
     - Final calls, marker counts, scores and any consolidation decisions.
   * - ``sample_species_kmer_evidence.tsv``
     - Per-species evidence across marker lengths before the reporting rules.
   * - ``sample_species_kmer_hits.tsv``
     - Marker and read counts for each supported label and k value.
   * - ``sample_taxonomic_kmer_evidence.tsv``
     - Evidence retained at the most specific supported taxonomic rank.
   * - ``sample_lineage_interpretation.tsv``
     - Unresolved, near-neighbour and broader-lineage interpretation.
   * - ``module_activation.tsv``
     - Gate decisions for hierarchical screening, when populated.
   * - ``explorer_support.zip``
     - Optional marker counts, original rules and calls, and query length runs when available.
       Keep ``species_kmer_panel.loci.zip`` with the panel for source coordinates.
   * - ``profile_timing.tsv``
     - Observed timings for major steps.

TSV is the portable default. Large tables may also be emitted as TSV.GZ or
Parquet. KmerSutra does not use comma-separated result files.

Interpretation order
--------------------

Open ``evidence_explorer.html`` to inspect the active rules and available
read or reference intervals. See :doc:`explorer` for input requirements,
privacy, coverage definitions and exports.

Open ``species_detection_report.html`` locally and review the final ``call``
column in ``species_detection_calls.tsv``. Use the per-length counts in
``sample_species_kmer_hits.tsv`` to check how many distinct sequence IDs
contributed to the strongest length. When consolidation was requested, compare
``pre_consolidation_call`` with ``call`` and read ``consolidation_reason``.
A missing call cannot establish absence. Check that screening completed
and that the panel included the species.

A hit counts one match. A distinct marker can contribute many hits. In the
repository example, 19 hits come from ten distinct markers on a single
sequence. That row is ``observed_below_threshold``. A row without any
species-specific marker is ``not_detected``. The
`worked example <https://github.com/peterthorpe5/kmersutra#first-run>`_
gives the complete commands and expected output.
