"""Regenerate both HDF5 fixture families and check their stored data."""

import subprocess
import sys
import tempfile
from pathlib import Path

import h5py
import numpy as np


def compare(expected, actual):
    with h5py.File(expected) as original, h5py.File(actual) as generated:
        def names(handle):
            items = ["/"]
            handle.visit(items.append)
            return sorted(items)

        if names(original) != names(generated):
            raise ValueError(f"Object layout changed in {expected}")
        for name in names(original):
            left, right = original[name], generated[name]
            label = f"{expected}:{name}"
            if type(left) is not type(right) or set(left.attrs) != set(right.attrs):
                raise ValueError(f"Type or attributes changed in {label}")
            for key in left.attrs:
                np.testing.assert_array_equal(left.attrs[key], right.attrs[key],
                                              err_msg=f"{label}@{key}")
            if isinstance(left, h5py.Dataset):
                np.testing.assert_array_equal(left[()], right[()], strict=True, err_msg=label)


def main():
    with tempfile.TemporaryDirectory() as scratch:
        for family in ("h5ad", "tenx_h5"):
            source = Path("tests/fixtures") / family
            destination = Path(scratch) / family
            destination.mkdir()
            subprocess.run([sys.executable, source / "generate.py", destination], check=True)
            names = {p.name for p in source.glob("*.h5*")}
            if not names or names != {p.name for p in destination.iterdir()}:
                raise ValueError(f"Unexpected fixture list for {family}")
            for name in sorted(names):
                compare(source / name, destination / name)
            print(f"Verified {len(names)} {family} fixtures")


if __name__ == "__main__":
    main()
