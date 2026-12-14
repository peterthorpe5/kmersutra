Benchmark workflows
===================

The public benchmark directory contains small TSV files from two real
sequencing runs, with source checksums and links to the reads. See the
`dataset guide <https://github.com/peterthorpe5/kmersutra/tree/main/benchmarks/public>`_
for archive access and an offline comparison of the results.

* :doc:`atcc_msa1003` compares reports across settings in one PacBio HiFi
  mixture of 20 bacteria. The primary reporting preset was specified in advance.
* :doc:`zymo_d6300` examines two different reference panels on the same ten
  organisms. The alternative-label threshold was selected after inspection.

Neither launcher reruns the internal spike-ins or the PCR comparison.

.. toctree::
   :maxdepth: 1

   atcc_msa1003
   zymo_d6300
