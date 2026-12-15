ONT ZymoBIOMICS D6300
=====================

The ONT Q20 run ERR5396170 contains ten known organisms. The example below
uses the panel with alternative references for each organism. The Slurm
launcher takes named arguments. Change the account and partition for your site.

.. code-block:: bash

   bash benchmarks/zymo_d6300_ont/submit_zymo_d6300_screen.sh \
       --reads /absolute/path/to/ERR5396170.fastq.gz \
       --panel /absolute/path/to/species_kmer_panel.tsv.gz \
       --output-root /absolute/path/to/zymo_d6300_screen \
       --min-mixed 0.05 \
       --account barton \
       --partition barton \
       --threads 24 \
       --conda-env kmersutra

The value 0.05 was chosen after inspecting these same data. Each expected
organism then had one reportable reference label. The separate 682-genome
expanded panel found markers for all ten organisms and reported two. Neither
comparison establishes strain identity. See the
`archived public tables <https://github.com/peterthorpe5/kmersutra/tree/main/benchmarks/public>`_.

Use ``kmersutra-label-zymo-calls`` and the existing benchmark-summary commands
to separate expected organisms, same-species alternatives and non-expected
species in the resulting report.
