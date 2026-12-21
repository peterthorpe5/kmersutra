KmerSutra documentation
=======================

KmerSutra screens metagenomic reads against a panel of DNA markers of
different lengths. The results show which markers matched, how many reads
support each taxon and which species passed the reporting rules. Inspect
the evidence alongside the final calls to distinguish sparse matches from
support shared between close relatives.

The optional model summarises categories derived from these reporting rules.
The benchmarks use the underlying rule-based calls.

Start here
----------

* :doc:`quickstart` — install KmerSutra and run a small screen.
* :doc:`concepts` — understand marker ranks, raw evidence and reportable calls.
* :doc:`panel_building` — construct an outgroup-aware multi-k panel.
* :doc:`screening` — screen reads and interpret the output tables.
* :doc:`explorer` — change reporting thresholds and inspect the evidence for each label.
* :doc:`hpc` — run reproducibly on Slurm.
* :doc:`benchmarks/index` — inspect the Zymo and ATCC datasets and run a new comparison.

.. note::

   KmerSutra is not intended to maximise read assignment or claim the earliest
   possible detection. Use it when conservative, inspectable species-level
   evidence is more important than permissive classification.

.. toctree::
   :maxdepth: 2
   :caption: User guide

   quickstart
   concepts
   installation
   panel_building
   screening
   explorer
   outputs
   hpc
   reproducibility
   troubleshooting

.. toctree::
   :maxdepth: 2
   :caption: Benchmarks

   benchmarks/index

.. toctree::
   :maxdepth: 2
   :caption: Reference

   cli_reference
   api
   development
