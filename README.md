# Amazon hydropower stress reproduction software

**Variant B • 1.2.0**

Version DOI: `10.5281/zenodo.25755328`. The identifier resolves once the Zenodo record is published.

This package provides the software and study definitions for Santo Antônio and Belo Monte. It contains no external data or derived results files. Only the metadata route runs without additional files. No access arrangements for external inputs are implied. For source attribution see docs/providers.md. For model identifiers see docs/scope.md.

## Quick start

Use a clean export with no additional files. If using a GitHub source archive, rename the extracted root folder to candidate. Do not run from a Git checkout containing .git. Verify the ZIP digest independently before extracting it. Run the following commands from the parent of candidate. Replace MANIFEST_SHA with the independent SHA-256 of manifest.json. Keep byte content and line endings unchanged. Never place output, input or administrative files inside candidate. Use a fresh destination each time.

    python -I -B candidate/verify.py MANIFEST_SHA
    python -I -B candidate/launch.py MANIFEST_SHA metadata metadata_output

The standard library suffices for this test. Expect table2.csv and table3.csv containing model definitions and scenario settings. Footnote markers in the article are omitted.

## Optional routes for authorised holders

- **tables** additionally transcribes the seven Table 1 pairs from a separately authenticated summary. See docs/inputs.md.
- **aggregate** requires one external directory with exactly slopes.csv, weights.csv, delta_inputs.csv, mc_summary.csv and quarterly.csv from the approved vintage. Use the original bytes. Do not override a failed check. See docs/aggregate.md and docs/rights.md.
- **illustrated** uses those same five files and adds three figures in PDF and SVG. Install the dependencies below.
- **fixed** uses a different set of 17 prepared files, a separate contract and its trusted digest. This private route includes W6. Keep outputs private. See docs/inputs.md and docs/outputs.md.


    python -I -B candidate/launch.py MANIFEST_SHA tables tabs --source summary.csv --sha256 SUMMARY_SHA
    python -I -B candidate/launch.py MANIFEST_SHA aggregate means --source authorised_inputs

For illustrated and fixed, the reference profile uses 64-bit CPython 3.12.16. Use an isolated Python environment and an approved package source. Direct versions are specified in requirements.txt. Set OPENBLAS_NUM_THREADS and OMP_NUM_THREADS to 1 for reference comparisons.

    python -m pip install -r candidate/requirements.txt
    python -I -B candidate/launch.py MANIFEST_SHA illustrated figures --source authorised_inputs
    python -I -B candidate/launch.py MANIFEST_SHA fixed full --source private_inputs --contract contract.json --sha256 CONTRACT_SHA

## Interpretation and verification

Check complete.json on aggregate, illustrated and fixed. The first two routes produce 3,426 mean records across eligible windows other than W6, including 1,104 central records, plus 4,416 interval records and four quarterly table rows. Overlap with W7 motivates the exclusion of W6 weights. The fixed route covers 4,530 combinations. No route fits new models or draws new samples. Monte Carlo summaries are read from archived results. The workflow does not recreate the original data collection, estimation, model search, post-omission fits or full sampling process. Financial estimates are conditional associations.

See NOTICE.md and LICENSE-CODE.txt for the 19 software files, LICENSE-DOCS.md for the author's documentation and metadata, and CITATION.cff for the software citation. This software is separate from the historical analysis. See the accompanying distribution record for the checksums of the ZIP and manifest.json.

## Inspecting the methods

Selected historical functions are in origin/. See docs/origin.md for assumptions and limits. None is called by the five routes. Do not use these excerpts as a replication pipeline.
