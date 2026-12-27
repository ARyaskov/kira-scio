# Import AnnData Zarr

Use the optional Python bridge for local [AnnData Zarr](https://anndata.scverse.org/en/stable/fileformat-prose.html) directory stores. It uses the installed AnnData Python package with Zarr and HDF5 support and does not add a Rust dependency.

~~~console
python3 scripts/zarr_to_h5ad.py experiment.zarr experiment.h5ad
~~~

The bridge loads the AnnData object into memory and writes a gzip-compressed H5AD file. Allow enough memory for the decoded object and enough disk space for the output. The destination directory must exist, support hard links, and contain no file at the requested destination. The converter publishes the finished file in that directory. Matrix data and annotations pass through AnnData's serializers without axis selection or intentional numerical conversion.

Read the resulting file using the Rust crate's h5ad feature. Select the appropriate source with H5adSource::X, H5adSource::RawX, or H5adSource::Layer. Use the producing workflow's metadata to determine which source contains counts. The Zarr conversion does not establish expression units or enable any additional H5AD encodings in the Rust reader.

Run the integration tests in the same Python environment.

~~~console
python3 tests/zarr_to_h5ad.py
~~~

Set SCIO_VERIFY_MATRIX to the built verify_matrix example to check the exported counts with the Rust reader in the same test.
