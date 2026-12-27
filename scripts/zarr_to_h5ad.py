#!/usr/bin/env python3
"""Convert a local AnnData Zarr store to H5AD for kira-scio."""

import argparse
import os
from pathlib import Path
import sys
import tempfile


def convert(source: Path, destination: Path) -> None:
    """Write a complete H5AD file and publish it without replacing any file."""
    if not source.is_dir():
        raise ValueError(f"expected a local AnnData Zarr directory: {source}")
    if destination.suffix.lower() != ".h5ad":
        raise ValueError("destination must have an .h5ad suffix")
    if os.path.lexists(destination):
        raise FileExistsError(f"destination already exists: {destination}")

    from anndata.io import read_zarr

    dataset = read_zarr(source)
    with tempfile.TemporaryDirectory(prefix=".zarr-to-h5ad-", dir=destination.parent) as work:
        scratch = Path(work) / "matrix.h5ad"
        dataset.write_h5ad(
            scratch,
            compression="gzip",
            convert_strings_to_categoricals=False,
        )
        # Both names are on the same filesystem. Linking publishes the
        # completed file and fails if another writer claimed the destination.
        os.link(scratch, destination)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="local AnnData Zarr directory")
    parser.add_argument("destination", type=Path, help="new .h5ad file")
    args = parser.parse_args()
    try:
        convert(args.source, args.destination)
    except ModuleNotFoundError as error:
        print(f"zarr_to_h5ad: missing AnnData conversion dependency: {error}", file=sys.stderr)
        return 1
    except (ValueError, OSError) as error:
        print(f"zarr_to_h5ad: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
