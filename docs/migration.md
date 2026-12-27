# Migrating Kira consumers to kira-scio 0.4

The standalone crate owns ingestion and QC. Matrix algorithms belong in
kira-matrix. To test before publication use a sibling checkout and a path
dependency on ../kira-scio with version 0.4.0. Switch to the registry after
publication. Update each consumer lockfile and check its resolved dependency
tree. A Cargo patch alone cannot satisfy a 0.2 or 0.3 version constraint.

## Shared contract

- CSC rows represent features and columns represent cells. The shape probe
  returns (cells, features). The offsets are u64 and the row indices are u32.
  Borrow col_ptr(), row_idx() and values(), or consume into_parts() in that
  order after recording the dimensions.
- Use read_typed::<u32>() or read_typed::<u64>() for exact counts. Unsigned
  text reads accept integer tokens, including legacy Cell Ranger real banners.
  Decimal tokens, even 1.0, are rejected. For weighted or normalized values
  choose read_typed::<f64>(). Keep exact_total and exact_cell_totals for
  integers above the f64 precision threshold. read_all() and read_metadata()
  use f32 and may reject inexact integer conversions.
- The defaults are strict and retain versioned IDs. Use explicit dataset
  paths, declare shared labels only if verified, and keep the report with
  the selected layer, expression scale and feature selection. A raw barcode
  set and an AnnData raw snapshot establish no count units.
- read_shape() does not validate the complete matrix. Use read_metadata_shared()
  for repeated text metadata requests, or reuse one typed read for validation
  and processing. The cache tracks filesystem metadata, not a content digest.

## kira-matrix

The [migration patch](kira-matrix.patch) targets 00b9b15. From that checkout,
with the two repositories side by side, run

~~~sh
git apply --check ../kira-scio/docs/kira-matrix.patch
git apply ../kira-scio/docs/kira-matrix.patch
cargo test -p kira-matrix --no-default-features --features kira --test workspace --test interoperability
~~~

The patch detaches crates/kira-scio from the workspace and routes the
optional dependency to this crate. It leaves the old source files on disk.
Retire the embedded copy after reviewing local changes and redirect any
release jobs that publish it. src/integration.rs constructs a borrowed
SparseView with shape (genes, cells) and Layout::Csc. This validates the
arrays and does not copy them. In tests/workspace.rs, take views through
integration::scio and expect validation errors for negative counts and
parse errors for decimal count tokens. Keep the explicit F32 CLI path for
floating-point analysis. Use the typed reader before exact integer reductions.

## kira-scg

Replace the 0.3 dependency while retaining default-features = false.
In src/matrix.rs, src/input/mod.rs, src/input/anndata.rs and
src/input/hdf5_sparse.rs, qualify static calls as
SoaCscMatrix::<f32>::check_dims. In From<SoaCscMatrix>, obtain n_genes()
first, then move the buffers with into_parts() instead of cloning three
vectors. Use discover on the chosen matrix file in src/input/mod.rs and
src/sketch/disk.rs. Require matching prefixes and compare sketch and
in-memory results on the same barcodes. The independent HDF5 readers
remain a separate code path. Before enabling scio HDF5 features, unify
the native HDF5 dependency and verify that only one links=hdf5 provider
remains. Test both the default build and the build without default features.

## kira-spliceqc

Replace the 0.2 dependency. Keep h5ad enabled. Reconcile the direct
hdf5 and hdf5-sys bindings (including dev-dependencies and static builds)
with the provider used by scio, or remove direct bindings after migrating
the remaining obs and junction reads. Check native linkage on each platform.

- In src/input/h5ad.rs, src/input/tenx.rs and src/io/mod.rs, complete
  ReaderOptions literals with ..Default::default(). Probe dimensions with
  read_shape() and validate labels during the full read. Pass the actual
  matrix_path for prefixed MEX. Remove the hard-coded CSR assumption.
- In src/io/mod.rs, use read_typed::<u32>(), iterate col_ptr().windows(2)
  and borrow row_idx() and values(). Remove FRAC_TOL, U32_MAX_F32 and
  the float-to-integer cast. Keep the (gene, cell, count) triplet order.
- In src/io/layers.rs use read_layers::<u32>() with named spliced and
  unspliced layers. Reject axis mismatches. For separate MTX files
  verify both ordered axes before combining. Keep junction coordinates
  and obs annotations separate from the expression matrix.
- In src/input/metadata.rs, src/io/junctions.rs and src/io/layers.rs,
  use kira_scio::cache_paths::{exists_plain_or_gz, gz_path} where needed.
  Replace open_maybe_gz_existing with a local bounded plain or multi-member
  gzip reader for auxiliary tables. Exercise concatenated members, a
  fractional input, u32 overflow and permuted layer IDs.

## kira-count

Only the dev-dependency is pinned to =0.3.0. Update it and migrate
tests/kira_scio.rs to read_typed::<u64>() with integer value assertions.
Keep both gzip and plain round trips and add a value above 2^24.
Preserve src/output.rs write_bulk_bundle as a feature-by-sample export.
Test that samples.tsv is rejected as a barcode axis. Use the bulk reader
for weighted sample data. No production scio dependency is needed.

## Indirect integrations

kira-shared-sc-cache and kira-nextflow have no direct dependency in the
reviewed manifests. Preserve the existing binary schema. Cache writers
can borrow a checked u32 CSC directly. Include the version, layer, units,
feature policy and label normalization in the cache key or invalidate
older derived outputs. Workflows should pass one unambiguous assay path.
