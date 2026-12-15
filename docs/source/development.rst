Development and testing
=======================

Code changes require unit tests, defensive validation, logging and Google-style
docstrings. Python code follows a 100-character line length. Result tables are
tab-separated; compressed TSV and Parquet are used for large outputs.

Run the complete quality workflow:

.. code-block:: bash

   bash run_quality_checks.sh \
       --results-dir /absolute/project/path/kmersutra_test_results \
       --run-label local_validation

The command saves coverage reports, test and build logs, a wheel audit and a
package inventory outside the source tree. Install the dev, docs and all extras
first. The tests measure the installed kmersutra package, including all command
modules. Both line coverage and combined line and branch coverage must exceed
95%. The summary also shows branch coverage separately.

The CI workflow publishes the measured counts to the GitHub Actions summary and
attaches the detailed HTML report. To refresh the README snapshot at release
time, run the quality checks and copy the resulting coverage.svg to
docs/coverage.svg. Keep all other test output outside Git.

Build the documentation:

.. code-block:: bash

   bash scripts/build_documentation.sh \
       --output-dir docs/html

Open ``docs/html/index.html`` locally or publish the same build through the
included GitHub Pages workflow or Read the Docs configuration.
