# Ingestion validation for 0.4.0

## Timings and memory

One local macOS comparison of baseline 685992a and the 0.4.0 candidate.
Both were built with all features, Rust 1.100.1 and the release profile
with debug information disabled. Inputs represent 2,000 cells, 4,000 genes
and 512,000 stored entries. The HDF5 data are uncompressed u32 fixtures.
Each process verifies the coordinates, values and cell totals after timing
the public read_all call. Median peak RSS covers the entire process.
One warm-up per executable and input was excluded. The six measured pairs
alternated execution order. Negative percentages mean lower elapsed time.

| Input | Before ms | After ms | Time change | Before MiB | After MiB |
|---|---:|---:|---:|---:|---:|
| mtx-sorted | 23.52 | 23.17 | -1.5% | 13.5 | 9.1 |
| mtx-unsorted | 42.17 | 35.92 | -14.8% | 19.4 | 15.2 |
| mtx-gzip | 36.02 | 35.82 | -0.6% | 13.6 | 9.2 |
| tenx.h5 | 7.02 | 9.13 | +30.1% | 14.9 | 12.0 |
| csr.h5ad | 6.71 | 9.25 | +37.9% | 14.9 | 12.1 |
| csc.h5ad | 8.31 | 13.49 | +62.3% | 16.8 | 12.2 |
| dense.h5ad | 19.64 | 14.44 | -26.4% | 20.8 | 17.0 |

Small timing differences for sorted and compressed MTX should be treated
as inconclusive. The largest gains were on shuffled MTX and dense H5AD.
Sparse HDF5 uses less peak memory on these inputs and takes longer.
The current CSC AnnData reader counts survivors and reads the blocks a
second time for stable placement. The other sparse layouts use a single
visit. Native allocations and final CSC storage fall outside the input
buffer budget. The benchmark does not isolate the cost of each check.

To reproduce, build the two revisions separately and use the candidate
generator for both executables. The output contains individual measurements
and medians in JSON Lines format. The probe command measures shape, matrix
and two successive metadata requests. Text metadata may be shared while
external HDF5 links preclude reuse.

~~~sh
candidate=target/release/examples/ingest_bench
"$candidate" generate target/ingest-cases
python3 scripts/benchmark.py "$baseline" "$candidate" target/ingest-cases
"$candidate" probe target/ingest-cases/mtx-sorted
~~~

## Numerical validation

The [reference comparison](../scripts/validate_science.md) used SciPy
1.18.1, Scanpy 1.13.1 and AnnData 0.14.0. The real input was the
[10x PBMC 3k filtered hg19 archive](https://cf.10xgenomics.com/samples/cell-exp/1.1.0/pbmc3k/pbmc3k_filtered_gene_bc_matrices.tar.gz)
with SHA-256
`847d6ebd9a1ec9a768f2be7e40ca42cbfe75ebeb6d76a4c24167041699dc28b5`.
All 2,286,884 stored coordinates matched across 2,700 barcodes and
32,738 features. The comparisons included ordered identifiers and symbols,
cell and gene totals, detection counts, top-50 and mitochondrial fractions.
This legacy input uses a real banner and integer tokens. The RNA and all
selections coincide on its two-column annotation file.

Synthetic cases included multimodal MEX and 10x HDF5, three AnnData
storage layouts, distinct raw and layer axes, fractional values and exact
integer cases. Corruption controls check the comparator itself. Seurat
6.0.1 and Matrix 1.7.6 matched the synthetic compressed MEX for the whole
matrix and the RNA subset. On the same input, scuttle 1.24.0 with
SingleCellExperiment 1.36.0 matched cell totals, detection counts,
top-feature fractions and mitochondrial fractions in both modes.
Zarr conversion was checked through AnnData
and the Rust counts reader. Loom and single-assay alevin-fry coverage
uses local generated fixtures. Real PBMC 10k, CITE-seq and mixed-species
inputs remain untested. These checks validate ingestion semantics.
They do not establish the biological meaning of an undocumented matrix.
