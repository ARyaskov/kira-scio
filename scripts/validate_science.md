# Verify matrix ingestion against external tools

Build the audit example in the project checkout.

```sh
cargo build --release --example verify_matrix --features h5ad,tenx-h5
```

For the Python comparisons, use Python 3.14 and install the CI requirements
with `python -m pip install -r tests/requirements-interop.txt`.
The runner prints package versions and the path and mode of each executed
comparison. It creates the synthetic inputs in a temporary directory.

```sh
python3 scripts/validate_science.py compare target/release/examples/verify_matrix
```

Provide real Cell Ranger MEX directories with `--mex PATH` and v3 HDF5 files
with `--tenx-h5 PATH`. Both options are repeatable. A useful coverage set
includes a PBMC 3k MEX, a PBMC 10k MEX, a CITE-seq feature-barcode matrix and a
combined mouse-human reference. Pair each input with the producer version and
the original feature IDs. Use an optimized build and run the large-input
benchmark separately from these matrix-by-matrix comparisons. Optional real
inputs are reported as `NOT_RUN` when omitted. Missing reference packages fail
the command by default. With `--allow-missing`, the available comparisons still
run and missing coverage is reported explicitly. SciPy is required.

Run the R comparison from an R environment with Seurat, Matrix,
SingleCellExperiment and scuttle. For a quick synthetic run, create a fresh
directory with the fixture generator.

```sh
fixtures_dir="$(mktemp -d)"
python3 scripts/validate_science.py fixtures "$fixtures_dir"
Rscript scripts/validate_seurat.R target/release/examples/verify_matrix "$fixtures_dir/gzip"
```

The last argument may be an existing Cell Ranger MEX directory. If the
Bioconductor packages are unavailable, `--seurat-only` executes the Seurat
comparison and records scuttle coverage as `NOT_RUN`.

The Python harness compares labels in their original order, every sparse
coordinate, exact integer values, fractional values with a numerical
tolerance, library sizes, detection counts, and top-50 and mitochondrial
fractions. It uses SciPy to test integer values beyond the exact range of
single-precision and double-precision floats. The Scanpy comparison uses
canonical sparse data for QC so explicitly stored zeros do not count as
detected features. Empty libraries use a zero fraction in the Rust output.
The H5AD cases exercise dense, CSR and CSC storage and the feature axes of
distinct `X`, `raw/X` and `layers/counts` slots. The R harness checks Seurat's
multimodal split against both reader modes and compares scuttle QC on a
SingleCellExperiment when those packages are present.
