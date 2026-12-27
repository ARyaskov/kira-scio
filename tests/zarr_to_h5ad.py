"""Exercise the public conversion command on a real AnnData Zarr store."""

import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse


SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "zarr_to_h5ad.py"


class ConvertZarrTest(unittest.TestCase):
    def test_convert_preserves_axes_values_dtypes_and_layers(self):
        with tempfile.TemporaryDirectory() as work:
            source = Path(work) / "matrix.zarr"
            destination = Path(work) / "matrix.h5ad"
            obs = pd.DataFrame(index=["002", "001"])
            var = pd.DataFrame(
                {
                    "gene_ids": ["ENSG00000001.2", "ENSG00000003.1", "ENSG00000002.3"],
                    "feature_types": pd.Categorical(
                        ["Gene Expression", "Antibody Capture", "Gene Expression"],
                        categories=["Antibody Capture", "Gene Expression"],
                    ),
                },
                index=["G1", "ADT1", "G2"],
            )
            counts = np.array([[16777217, 0, 4], [0, 7, 9]], dtype=np.int64)
            normalized = np.array([[0.5, 0, 0.125], [0, 0.25, 0.625]], dtype=np.float64)
            raw = np.array([[11, 0, 14, 7], [0, 17, 19, 0]], dtype=np.int64)
            original = ad.AnnData(sparse.csr_matrix(normalized), obs=obs, var=var)
            original.layers["counts"] = sparse.csc_matrix(counts)
            original.raw = ad.AnnData(
                sparse.csr_matrix(raw),
                obs=obs,
                var=pd.DataFrame(index=["G1", "ADT1", "G2", "G3"]),
            )
            original.write_zarr(source)

            subprocess.run([sys.executable, SCRIPT, source, destination], check=True)
            if binary := os.environ.get("SCIO_VERIFY_MATRIX"):
                output = subprocess.check_output(
                    [binary, destination, "u64", "counts", "all"], text=True
                ).splitlines()
                self.assertEqual([row for row in output if row.startswith("entry")], [
                    "entry\t0\t0\t16777217", "entry\t0\t2\t4",
                    "entry\t1\t1\t7", "entry\t1\t2\t9",
                ])
            observed = ad.read_h5ad(destination)
            self.assertEqual(list(observed.obs_names), ["002", "001"])
            self.assertEqual(list(observed.var_names), ["G1", "ADT1", "G2"])
            self.assertEqual(list(observed.var["gene_ids"]), list(var["gene_ids"]))
            self.assertEqual(
                list(observed.var["feature_types"].cat.categories),
                ["Antibody Capture", "Gene Expression"],
            )
            self.assertTrue(sparse.isspmatrix_csr(observed.X))
            self.assertTrue(sparse.isspmatrix_csc(observed.layers["counts"]))
            np.testing.assert_array_equal(observed.X.toarray(), normalized, strict=True)
            np.testing.assert_array_equal(
                observed.layers["counts"].toarray(), counts, strict=True
            )
            self.assertEqual(list(observed.raw.var_names), ["G1", "ADT1", "G2", "G3"])
            np.testing.assert_array_equal(observed.raw.X.toarray(), raw, strict=True)
            self.assertEqual(sorted(path.name for path in Path(work).iterdir()),
                             ["matrix.h5ad", "matrix.zarr"])

    def test_existing_destination_is_preserved(self):
        with tempfile.TemporaryDirectory() as work:
            source = Path(work) / "matrix.zarr"
            destination = Path(work) / "matrix.h5ad"
            source.mkdir()
            destination.write_bytes(b"original data")
            result = subprocess.run(
                [sys.executable, SCRIPT, source, destination],
                capture_output=True,
                text=True,
            )
            self.assertEqual(result.returncode, 1)
            self.assertIn("destination already exists", result.stderr)
            self.assertEqual(destination.read_bytes(), b"original data")


if __name__ == "__main__":
    unittest.main()
