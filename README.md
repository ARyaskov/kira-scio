# kira-scio

Requires Rust 1.100.1 or newer. The default toolchain can follow stable.

`kira-scio` is a standalone **library crate** for deterministic single-cell input ingestion in the Kira stack.

## Scope

- Auto-detect input format:
  - 10x Genomics MTX (v2/v3), including prefixed (`<sample>_matrix.mtx.gz`, `<sample>.matrix.mtx`) triplets
  - BD Rhapsody WTA: Sequence Analysis Pipeline `*_{DBEC,RSEC}_MolsPerCell.csv(.gz)` (cell-major, `Cell_Index` first column) and the legacy `raw_counts.tsv(.gz)` convention
  - Dense TSV/CSV (`.tsv/.csv`, gz supported), gene-major or cell-major by header label
  - H5AD (feature `h5ad`)
  - 10x Cell Ranger HDF5 `*_feature_bc_matrix.h5`, v2 and v3 layouts (feature `tenx-h5`)
  - Loom matrix and named layers (feature `hdf5`)
- Unified canonical model:
  - features × cells in storage, with shape probes returning `(n_cells, n_genes)`
  - sparse CSC (SoA layout), canonical form: rows strictly increasing within a column, duplicate coordinates summed, no explicit zeros
  - deterministic ordering
- Unified API:
  - `read_shape()` — `(n_cells, n_genes)` from headers and label files, no entries parsed
  - `read_metadata()` returns labels, statistics, marginals, the ingest report, and provenance
  - `read_matrix()` reads the validated, filtered matrix without computing statistics or marginals
  - `read_all()`
- Strict error taxonomy with stable error codes.
- Zero biology in this crate.

## API

```rust
use kira_scio::Reader;

let reader = Reader::new("/path/to/input");
let all = reader.read_all()?;

// What the reader had to tolerate or repair.
let report = &all.metadata.report;
assert!(report.is_lossless());

// Whole-matrix summary and per-cell / per-gene marginals.
// Units require producer evidence. Integer values alone cannot establish them.
let library_size = &all.metadata.marginals.cell_total_counts;
let genes_detected = &all.metadata.marginals.cell_n_features;
```

See the [0.4 migration guide](docs/migration.md) for typed CSC integration.
For exact counts use `read_typed::<u64>()` or `read_typed::<u32>()`.
Use `read_modalities::<u64>()` to split a labeled assay in one parse,
or `require_feature_types(true)` to reject unclassified inputs.
`with_qc(QcOptions::sums_only())` skips ranking and detection.
`QcOptions::scanpy()` requests top 50, 100, 200 and 500 fractions.
Signed matrices have no concentration fractions.

Use `read_all()` when you need both the matrix and metadata from one parse.
Use `read_matrix()` when you only need the matrix.

For text input, `read_metadata()` reuses cached statistics and labels only
while the resolved matrix and label files have matching filesystem metadata.
Changes to the choice of files in a dataset directory also invalidate reuse.
HDF5 metadata reads parse the input each time because HDF5 may reference data
in external files. The cache is never populated by `read_matrix()`. Update
source files between reads to obtain a consistent dataset snapshot.

### CSC arrays

`SoaCscMatrix` exposes dimensions with `n_cells()` and `n_genes()`.
Use `col_ptr()`, `row_idx()`, and `values()` to borrow its storage as slices.
Code that previously read public fields should use these methods.

To import cached CSC data, pass the owned arrays to
`SoaCscMatrix::try_from_csc`. The constructor retains the existing
allocations and validates the dimensions, offsets, row ordering, and stored
values. For coordinate lists that still need sorting and deduplication, use
`SoaCscMatrix::try_from_triplets`.

```rust
use kira_scio::SoaCscMatrix;

let matrix = SoaCscMatrix::try_from_csc(
    2, // cell columns
    3, // gene rows
    vec![0, 2, 3],
    vec![0, 2, 1],
    vec![5.0, 1.0, 3.0],
)?;
assert_eq!(matrix.col_ptr(), [0, 2, 3]);
```

## Options

```rust
use kira_scio::{FeatureTypeFilter, H5adSource, Reader, ReaderOptions};

let reader = Reader::with_options("/path/to/input", ReaderOptions {
    strict: true,
    force_format: None,
    // Keep only `Gene Expression` rows of a Feature Barcoding matrix.
    feature_types: FeatureTypeFilter::GeneExpression,
    // Select the AnnData snapshot. Confirm units with its producer.
    h5ad_source: H5adSource::RawX,
    // Keep Ensembl ids exactly as written (the default).
    strip_ensembl_versions: false,
    // scanpy-style `-1`, `-2` suffixes for repeated gene labels.
    make_gene_labels_unique: true,
});
```

- `feature_types` accepts `All` (default), `GeneExpression`, or `Only([...])`. Applies when the source declares feature types (10x v3 `features.tsv`, 10x `.h5`, anndata `var/feature_types`); the excluded count is recorded in `report.excluded_features`. If no usable column is available, `report.feature_type_filter_skipped` is set for a requested filter. `report.invalid_feature_types` explains why a declared column was discarded in lenient mode. An absent column has no error detail.
- `h5ad_source`: `X` (default), `RawX` (labels from `raw/var`), or `Layer(name)`. A missing source is a `MissingFile` error.
- `strip_ensembl_versions` (default `false`): strips the `.N` suffix from Ensembl stable ids of any species and feature type (`ENSG`, `ENSMUSG`, `ENSDARG`, `ENST`, …).
- `make_gene_labels_unique` (default `false`): renames repeated gene ids and symbols `X`, `X-1`, `X-2`, … The original duplicates stay listed in `report.duplicate_gene_ids`; duplicates are detected the same way for every format.

## Provenance

`InputMetadata::provenance` records the resolved source file, a dialect tag (`mtx-v3`, `mtx-v2`, `bd-molspercell-dbec`, `dense-cell-major`, `anndata-0.1.0`, `cellranger-h5-v3`, …), the MEX dataset prefix, the AnnData matrix source, and `MatrixKind::{Raw, Filtered, Unknown}` inferred from Cell Ranger / BD naming (`raw_feature_bc_matrix`, `filtered_…`, `_Unfiltered_`). Empty-droplet and ambient-RNA methods need `Raw`.

## Statistics

`InputMetadata::stats` (`MatrixStats`) summarizes stored entries: `nnz`, `total_counts`, `min_count`, `max_count`, `sparsity`, plus two integrity flags, `is_integer` and `has_negative`, that describe stored values. Declare known units with `with_expression_scale`. The raw/filtered barcode classification is independent of expression units.

`InputMetadata::marginals` (`Marginals`) holds the first-pass QC covariates computed in one pass over the canonical matrix: per cell `cell_total_counts`, `cell_n_features`, `cell_top_fraction` (share of the 50 largest entries); per gene `gene_total_counts`, `gene_n_cells`. `Marginals::fraction_in_gene_set` computes the per-cell share of any caller-defined gene set (mitochondrial, ribosomal, spike-ins) so the crate stays free of biology.

## Strict and lenient mode

`Reader::new` and `ReaderOptions::default()` are strict. Use `ReaderOptions::lenient()` to opt into repairs. `Reader::with_options` with `strict: false` is lenient. The rules are the same for every format and are recorded in `InputMetadata::report` (`IngestReport`):

| Situation | Strict | Lenient |
|---|---|---|
| Coordinate outside the declared shape | error | dropped, counted |
| NaN / infinite value | error | dropped, counted |
| MTX header entry count ≠ entries found (truncation) | error | accepted, recorded |
| Label vector length differs from matrix dimension | error | trailing labels truncated or missing labels supplied, mismatch recorded |
| Declared feature types are unreadable, incomplete, or the wrong length | error | column discarded, reason recorded, requested filter skipped |
| Duplicate coordinates | summed, counted | summed, counted |
| Duplicate sum cannot fit in a finite `f32` | error | coordinate dropped, counted |
| Explicit zeros in a sparse input | dropped, counted | dropped, counted |
| Duplicate gene ids / barcodes | kept as separate rows/columns, listed | same |
| UTF-8 BOM on a text file | stripped, flagged | same |
| MTX stored cells x genes, both label files fit the swapped shape | transposed, flagged | same |
| Structural corruption (inconsistent `indptr`, unreadable header) | error | error |

## Read limits

`Reader` applies limits before feature filtering, in strict and lenient mode.
The defaults are 10 million labels or positions per axis, 100 million matrix
entries (including zeros), 16 GiB of decoded text per file, 64 MiB per decoded
line, and 1 GiB per HDF5 read buffer. Exceeding a limit returns
`ErrorCode::ResourceLimit`. The shape probe applies the limits to the data it
reads or counts, without loading sparse matrix arrays.

```rust
use kira_scio::{ReadLimits, Reader};

let reader = Reader::new("/path/to/input").with_limits(ReadLimits {
    max_entries: 10_000_000,
    max_text_bytes: 512 * 1024 * 1024,
    ..ReadLimits::default()
});
```

HDF5 dataset buffers and decoded label bytes are bounded individually. Native
HDF5 allocations, including variable-length string payloads during decoding,
are outside the buffer limit.

## HDF5-based formats

Build with `--features h5ad` and/or `--features tenx-h5`. The bindings are `hdf5-metno` (HDF5 1.8 through 2.x); point `HDF5_DIR` at your installation if it is not on the default search path (for example `HDF5_DIR=/opt/homebrew/opt/hdf5`).

### 10x `.h5`

Cell Ranger ≥ 3 `/matrix` layout (`features/{id,name,feature_type}`) and the Cell Ranger 2 single-genome layout (`genes`, `gene_names`). Multi-genome Cell Ranger 2 files are rejected. Fixtures: `tests/fixtures/tenx_h5` (`generate.py`, requires `h5py`).

### H5AD

Supported layouts:

- `/X` as `csr_matrix`, `csc_matrix` (also the legacy `h5sparse_format` attribute) or a dense 2-D dataset; int32/int64 index arrays; integer or float data.
- `obs`/`var` index resolved through the group's `_index` attribute, with conventional names as fallback.
- String columns as variable- or fixed-length string datasets, `nullable-string-array` groups (anndata ≥ 0.10) or `categorical` groups.
- Gene symbols from the first of `gene_symbols`, `feature_name`, `gene_symbol`, `gene_name`, `symbol`.

`ReaderOptions::h5ad_source` selects `/X`, `raw/X` or `layers/<name>`. In lenient mode, label counts are repaired against the selected matrix shape. Missing barcodes and gene IDs receive placeholders. Missing symbols fall back to the corresponding gene IDs. `.h5ad.gz` must be decompressed first.

Sparse HDF5 pointers, indices and values are read in bounded slices. AnnData
CSC uses a counting pass followed by a scatter pass. The complete output,
validated pointers and column scratch storage are outside the per-buffer limit.

Dense matrices are read in blocks of cells and appended directly to CSC.
The HDF5 buffer limit applies to each block and must accommodate at least one
row for nonempty matrices. The entry limit still applies to the full shape.

Test fixtures live in `tests/fixtures/h5ad` and are regenerated with `python3 tests/fixtures/h5ad/generate.py tests/fixtures/h5ad` (requires `anndata`, `h5py`, `scipy`).

## Matrix Market

The banner is validated: `matrix coordinate {integer|real|pattern} general` is accepted (`pattern` entries count as 1); `array`, `complex` and non-`general` symmetry are `UnsupportedFormat`. A missing banner is an error in strict mode and means `real general` in lenient mode. Entries are parsed on bytes with a reused buffer; the canonical sort is skipped when entries already arrive column-major, as Cell Ranger and SciPy write them.

A directory must hold a single prefixed dataset; to read one of several (`A_matrix.mtx`, `B_matrix.mtx`), pass the matrix file itself.

## Other inputs and aligned layers

Use the explicit `quants_mat.mtx[.gz]` file for a single-assay
[alevin-fry](https://alevin-fry.readthedocs.io/en/latest/) export. Rows are cells,
columns are genes, and both matching label files are required. Split USA
outputs before import. This reader does not interpret quant.json or classify
splicing states. For STARsolo use the MEX triplet for one selected assay.

Enable `hdf5` for Loom. Select `matrix` with `H5adSource::X` or a named
layer with `H5adSource::Layer`. Graphs and legacy XML encodings are outside
this reader. For Loom and H5AD, `read_layers::<u64>(&sources)` checks
ordered axes and returns one matrix per request. It reads each source
individually. Read differing raw and filtered axes separately.
For local AnnData Zarr stores see the [conversion bridge](docs/zarr-import.md).

## Format detection

Extension first (`.mtx`, `.h5ad`, `.h5`, `.tsv`, `.csv`, `.gz` variants, BD `*_MolsPerCell.csv` and `raw_counts.tsv` names), then content sniffing for other files: a Matrix Market header, a `#`-commented table or a `Cell_Index` first column identify MTX and BD Rhapsody; everything else is a dense table. The value type is not a signal: fractional values may represent weighted assignments or transformations. AnnData raw/X is a snapshot with no guaranteed measurement scale.

## Development

```bash
cargo test                       # text formats
cargo test --all-features        # + h5ad and 10x .h5 (needs libhdf5; set HDF5_DIR if not on the default path)
cargo clippy --all-features --all-targets -- -D warnings
cargo run --release --example mtx_throughput   # synthetic 10x MTX, prints MB/s for read_all
```

Integration tests write only under a per-test scratch directory that is removed
on drop. Cross-format tests check CSC coordinates, feature filtering and QC
against fixed expected results. Property tests include fractional MTX counts
checked against exact integer sums.

[CI](.github/workflows/ci.yml) runs the minimum Rust version declared in
`Cargo.toml` on Linux and stable Rust on Linux, macOS and Windows. It checks
formatting, Clippy, documentation, individual features, debug and release
tests, the packaged crate and the committed lockfile against RustSec.
The [reference comparisons](scripts/validate_science.md) exercise SciPy,
Scanpy, AnnData, Zarr, Seurat and Bioconductor. CI also regenerates the
HDF5 fixtures and compares their structure, attributes and values.

### Publishing

The [publish workflow](.github/workflows/publish.yml) accepts stable tags
such as `v0.4.0` or `0.4.0` on a tag push or a published GitHub release.
For a manual retry, run it from `main` with the existing tag. The tag must
identify a commit reachable from `main` whose package name and version match.
CI runs on that exact commit. The publish job checks the tag again and skips
versions already present on crates.io, including yanked versions.

Trusted Publishing uses the GitHub repository `ARyaskov/kira-scio`,
workflow `publish.yml` and environment `crates-io`. Only the publish job
requests an OIDC token. No long-lived registry token is required.

### Ingestion benchmarks

See the [validation report](docs/validation.md) for measured regressions,
memory usage, external comparisons and the paired benchmark command.

`ingest_bench` generates equivalent inputs in sorted MTX, shuffled MTX,
gzip-compressed MTX, 10x HDF5, and sparse and dense H5AD. The HDF5 fixtures
are generated when their corresponding Cargo features are enabled.

```bash
cargo build --release --example ingest_bench --all-features
bench=target/release/examples/ingest_bench
"$bench" generate target/ingest-cases
for input in mtx-sorted mtx-unsorted mtx-gzip tenx.h5 csr.h5ad csc.h5ad dense.h5ad; do
  "$bench" measure "target/ingest-cases/$input"
done
```

The default workload is 2,000 cells, 4,000 genes and 256 nonzero entries per
cell. To change it, pass all three dimensions to both commands. Generation
requires a new destination directory. Each measurement times one
`Reader::read_all()` call, then checks every stored coordinate, value and
cell total against the workload. On Linux it also reports peak process RSS
in KiB. On macOS, use `/usr/bin/time -l` for peak memory. Compare multiple
fresh processes with the same fixtures, release profile and page-cache
conditions.

## Notes

- Parsing is streaming-oriented for text formats (line-by-line).
- `.gz` variants are supported where applicable.
- MTX prefix variants are supported for both underscore and dot naming styles.
