"""Compare kira-scio with independent Python matrix readers and QC.

The fixtures subcommand only uses the standard library. See validate_science.md.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import importlib
import io
import math
import subprocess
import sys
import tempfile
from dataclasses import dataclass
from pathlib import Path

TOP = 50


@dataclass
class Reference:
    # Observations by features, as in AnnData.
    matrix: object
    cells: list[str]
    genes: list[str]
    symbols: list[str]


def write_mex(path, features, cells, entries, *, compress, field="integer"):
    path.mkdir()
    suffix = ".gz" if compress else ""
    opener = gzip.open if compress else open
    with opener(path / f"features.tsv{suffix}", "wt", encoding="utf-8") as stream:
        csv.writer(stream, delimiter="\t", lineterminator="\n").writerows(features)
    with opener(path / f"barcodes.tsv{suffix}", "wt", encoding="utf-8") as stream:
        stream.writelines(f"{cell}\n" for cell in cells)
    with opener(path / f"matrix.mtx{suffix}", "wt", encoding="utf-8") as stream:
        stream.write(f"%%MatrixMarket matrix coordinate {field} general\n")
        stream.write(f"{len(features)} {len(cells)} {len(entries)}\n")
        stream.writelines(f"{g + 1} {c + 1} {v}\n" for g, c, v in entries)


def write_fixtures(root):
    root.mkdir(parents=True, exist_ok=True)
    features = [
        (f"ENSG{i + 1:011d}.1", "MT-A" if i == 0 else f"Gene{i}", "Gene Expression")
        for i in range(52)
    ]
    features.insert(2, ("ADT001", "CD3", "Antibody Capture"))
    cells = ["001-1", "002-1", "003-1"]
    # Cover more than 50 detected features, a sparse cell and an empty RNA cell.
    # Coordinates are shuffled, with a duplicate, an explicit zero and an ADT.
    entries = [(g, 0, g + 1) for g in range(len(features)) if g != 2]
    entries += [(0, 0, 7), (1, 1, 6), (6, 1, 2), (8, 1, 0), (2, 2, 900)]
    entries.reverse()
    write_mex(root / "plain", features, cells, entries, compress=False)
    write_mex(root / "gzip", features, cells, entries, compress=True)
    write_mex(
        root / "exact",
        features[:2],
        cells,
        [(0, 0, 2**24 + 1), (1, 0, 2**24), (1, 0, 1), (0, 1, 2**53 + 1)],
        compress=False,
    )
    write_mex(
        root / "fractional",
        features[:2],
        cells,
        [(0, 0, 0.75), (1, 0, 1.125), (1, 1, 0.03125), (0, 1, 0.01)],
        compress=False,
        field="real",
    )


def files(root, stem):
    plain = root / stem
    return plain if plain.is_file() else root / f"{stem}.gz"


def read_tsv(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8", newline="") as stream:
        return list(csv.reader(stream, delimiter="\t"))


def scipy_mex(root, modality):
    from scipy.io import mmread
    from scipy.sparse import csr_matrix

    features = files(root, "features.tsv")
    legacy = not features.is_file()
    if legacy:
        features = files(root, "genes.tsv")
    rows = read_tsv(features)
    cells = [row[0] for row in read_tsv(files(root, "barcodes.tsv"))]
    path = files(root, "matrix.mtx")
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rb") as stream:
        matrix = csr_matrix(mmread(stream).T)
    selected = [
        i for i, row in enumerate(rows)
        if modality == "all" or legacy or row[2] == "Gene Expression"
    ]
    return Reference(
        matrix[:, selected],
        cells,
        [rows[i][0] for i in selected],
        [rows[i][1] for i in selected],
    )


def canonical(reference):
    from scipy.sparse import csr_matrix

    matrix = csr_matrix(reference.matrix, copy=True)
    matrix.sum_duplicates()
    matrix.eliminate_zeros()
    matrix.sort_indices()
    if matrix.shape != (len(reference.cells), len(reference.genes)):
        raise ValueError("reference labels have inconsistent dimensions")
    if len(reference.symbols) != len(reference.genes):
        raise ValueError("reference symbols have inconsistent dimensions")
    return matrix


def construct_expected(reference, numeric):
    import numpy as np

    matrix = canonical(reference)
    cell_totals = np.asarray(matrix.sum(axis=1, dtype=np.float64)).ravel()
    gene_totals = np.asarray(matrix.sum(axis=0, dtype=np.float64)).ravel()
    gene_n = np.bincount(matrix.indices, minlength=len(reference.genes))
    mito = [i for i, symbol in enumerate(reference.symbols) if symbol.startswith("MT-")]
    mito_totals = np.asarray(matrix[:, mito].sum(axis=1, dtype=np.float64)).ravel()
    yield ["matrix", *map(int, matrix.shape), int(matrix.nnz), math.fsum(cell_totals)]
    for i, (gene, symbol) in enumerate(zip(reference.genes, reference.symbols, strict=True)):
        yield ["gene", i, gene.encode().hex(), symbol.encode().hex(), gene_totals[i], int(gene_n[i])]
    for i, cell in enumerate(reference.cells):
        start, end = matrix.indptr[i : i + 2]
        values = matrix.data[start:end]
        first_top = max(0, len(values) - TOP)
        top = np.partition(values, first_top)[first_top:] if len(values) else []
        total = cell_totals[i]
        yield [
            "cell", i, cell.encode().hex(), total, int(end - start),
            math.fsum(top) / total if total != 0 else 0.0,
            mito_totals[i] / total if total != 0 else 0.0,
        ]
    for cell in range(len(reference.cells)):
        start, end = matrix.indptr[cell : cell + 2]
        for i in range(start, end):
            value = matrix.data[i]
            if numeric == "u64":
                if value < 0 or value != int(value):
                    raise ValueError(f"invalid integer reference at ({cell}, {matrix.indices[i]})")
                value = int(value)
            yield ["entry", cell, int(matrix.indices[i]), value]


def close(actual, expected, *, tolerance=1e-12):
    return math.isclose(float(actual), float(expected), rel_tol=tolerance, abs_tol=tolerance)


def compare_snapshot(lines, reference, numeric):
    lines = iter(lines)
    for expected in construct_expected(reference, numeric):
        line = next(lines, None)
        if line is None:
            raise AssertionError(f"snapshot ended before {expected!r}")
        actual = line.rstrip("\n").split("\t")
        if len(actual) != len(expected):
            raise AssertionError(f"expected {expected!r}, read {actual!r}")
        for i, (field, expected_value) in enumerate(zip(actual, expected, strict=True)):
            if isinstance(expected_value, (int, str)):
                matches = field == str(expected_value)
            else:
                # Top and gene-set fractions are represented by f32.
                tolerance = 2e-7 if expected[0] == "cell" and i in (5, 6) else 1e-12
                matches = close(field, expected_value, tolerance=tolerance)
            if not matches:
                identity = expected[:3]
                if expected[0] == "entry":
                    identity += [reference.cells[expected[1]], reference.genes[expected[2]]]
                raise AssertionError(
                    f"{identity!r}, field {i}: expected {expected_value!r}, read {field!r}"
                )
    if extra := next(lines, None):
        raise AssertionError(f"unexpected extra snapshot row {extra!r}")


def reader_cmd(binary, source, numeric, slot, modality):
    return [str(binary), str(source), numeric, slot, modality]


def compare_file(binary, path, reference, numeric, *, slot="X", modality="all"):
    command = reader_cmd(binary, path, numeric, slot, modality)
    with subprocess.Popen(command, stdout=subprocess.PIPE, text=True, encoding="utf-8") as process:
        try:
            compare_snapshot(process.stdout, reference, numeric)
        except BaseException:
            if process.poll() is None:
                process.terminate()
            raise
        if status := process.wait():
            raise subprocess.CalledProcessError(status, command)


def reject_snapshot(lines, reference, numeric, expected_diagnostic):
    try:
        compare_snapshot(iter(lines), reference, numeric)
    except AssertionError as error:
        if expected_diagnostic not in str(error):
            raise AssertionError(f"rejected for the wrong reason: {error}") from error
    else:
        raise AssertionError(f"accepted a corrupted snapshot: {expected_diagnostic}")


def exact_and_negative_controls(binary, input_dir):
    reference = scipy_mex(input_dir, "all")
    snapshot = subprocess.check_output(
        reader_cmd(binary, input_dir, "u64", "X", "all"), text=True, encoding="utf-8"
    )
    compare_snapshot(io.StringIO(snapshot), reference, "u64")
    rows = snapshot.splitlines()
    cells = [i for i, row in enumerate(rows) if row.startswith("cell\t")]
    corrupt = rows.copy()
    left, right = [corrupt[i].split("\t") for i in cells[:2]]
    left[2], right[2] = right[2], left[2]
    corrupt[cells[0]], corrupt[cells[1]] = "\t".join(left), "\t".join(right)
    reject_snapshot(corrupt, reference, "u64", "field 2")
    entry = next(i for i, row in enumerate(rows) if row.startswith("entry\t0\t0\t"))
    corrupt = rows.copy()
    fields = corrupt[entry].split("\t")
    fields[-1] = str(int(fields[-1]) - 1)
    corrupt[entry] = "\t".join(fields)
    reject_snapshot(corrupt, reference, "u64", "field 3")
    corrupt[entry] = "\t".join([*fields[:-1], "NaN"])
    reject_snapshot(corrupt, reference, "u64", "field 3")
    print(f"PASS SciPy exact counts and three corruption controls {input_dir}")


def assert_qc(adata, reference):
    import numpy as np
    import scanpy as sc

    adata.var["mito"] = [symbol.startswith("MT-") for symbol in reference.symbols]
    obs, var = sc.pp.calculate_qc_metrics(
        adata, qc_vars=("mito",), percent_top=[TOP] if adata.n_vars >= TOP else [],
        log1p=False, inplace=False,
    )
    for row in construct_expected(reference, "f64"):
        if row[0] == "gene":
            i = row[1]
            if int(var.iloc[i]["n_cells_by_counts"]) != row[5] or not close(
                var.iloc[i]["total_counts"], row[4]
            ):
                raise AssertionError(f"Scanpy QC differs for gene {reference.genes[i]}")
        elif row[0] == "cell":
            i = row[1]
            top = obs.iloc[i].get(f"pct_counts_in_top_{TOP}_genes", 100.0)
            mito = obs.iloc[i]["pct_counts_mito"]
            if row[3] == 0:
                # Scanpy's percentages can be undefined for an empty library.
                # kira-scio defines both fractions as zero for that case.
                fractions_match = row[5] == row[6] == 0
            else:
                fractions_match = close(top, row[5] * 100, tolerance=1e-6) and close(
                    mito, row[6] * 100, tolerance=1e-6
                )
            if (
                not close(obs.iloc[i]["total_counts"], row[3])
                or int(obs.iloc[i]["n_genes_by_counts"]) != row[4]
                or not fractions_match
            ):
                raise AssertionError(f"Scanpy QC differs for cell {reference.cells[i]}")
        elif row[0] == "entry":
            break
    # A sparse producer may retain explicitly stored zeros. Reject any such
    # structural count mismatch by calculating Scanpy QC on canonical values.
    if not np.isfinite(adata.X.data).all():
        raise AssertionError("Scanpy reference matrix contains non-finite data")


def verify_scanpy(binary, path, modality, *, tenx_h5=False):
    import scanpy as sc

    if tenx_h5:
        adata = sc.read_10x_h5(path, gex_only=modality == "rna")
        genes = list(adata.var["gene_ids"])
        symbols = list(adata.var_names)
    else:
        kwargs = {
            "var_names": "gene_ids",
            "make_unique": False,
            "gex_only": modality == "rna",
        }
        # Older Scanpy can read compressed v3 and plain v2 without this option.
        if not (path / "matrix.mtx.gz").is_file() and (path / "features.tsv").is_file():
            kwargs["compressed"] = False
        adata = sc.read_10x_mtx(path, **kwargs)
        genes = list(adata.var_names)
        symbols = list(adata.var["gene_symbols"])
    reference = Reference(adata.X, list(adata.obs_names), genes, symbols)
    compare_file(binary, path, reference, "u64", modality=modality)
    adata.X = canonical(reference).astype("float64")
    reference.matrix = adata.X
    assert_qc(adata, reference)
    print(f"PASS Scanpy matrix and per-axis QC {modality} {path}")


def write_tenx_h5(path, mex_dir):
    import h5py
    import numpy as np

    source = scipy_mex(mex_dir, "all")
    matrix = canonical(source)
    data = matrix.data.astype("uint32")
    # Verify the exact boundary of f32 with the uint32 on-disk format.
    data[0] = 2**24 + 1
    with h5py.File(path, "w") as h5:
        group = h5.create_group("matrix")
        group["barcodes"] = np.asarray(source.cells, dtype="S")
        group["shape"] = np.asarray(matrix.shape[::-1], dtype="uint64")
        group["data"] = data
        group["indices"] = matrix.indices.astype("uint32")
        group["indptr"] = matrix.indptr.astype("uint32")
        features = group.create_group("features")
        features["id"] = np.asarray(source.genes, dtype="S")
        features["name"] = np.asarray(source.symbols, dtype="S")
        features["feature_type"] = np.asarray(
            [row[2] for row in read_tsv(files(mex_dir, "features.tsv"))], dtype="S"
        )
        features["genome"] = np.asarray(["GRCh38"] * len(source.genes), dtype="S")
        features["_all_tag_keys"] = np.asarray(["genome"], dtype="S")


def verify_h5ad(binary, root):
    import anndata as ad
    import pandas as pd
    from scipy import sparse

    exact = scipy_mex(root / "exact", "all")
    obs = pd.DataFrame(index=exact.cells)
    var = pd.DataFrame({"gene_ids": exact.genes}, index=exact.symbols)
    exact_matrix = canonical(exact)
    for layout, values in [
        ("csr", exact_matrix),
        ("csc", sparse.csc_matrix(exact_matrix)),
        ("dense", exact_matrix.toarray()),
    ]:
        path = root / f"{layout}.h5ad"
        ad.AnnData(values, obs=obs, var=var).write_h5ad(path)
        loaded = ad.read_h5ad(path)
        reference = Reference(
            loaded.X, list(loaded.obs_names), list(loaded.var["gene_ids"]), list(loaded.var_names)
        )
        compare_file(binary, path, reference, "u64")
        print(f"PASS AnnData {layout} exact int64 {path}")

    source = scipy_mex(root / "gzip", "all")
    matrix = canonical(source)
    var = pd.DataFrame(
        {
            "gene_ids": source.genes,
            "feature_types": pd.Categorical([
                "Antibody Capture" if gene == "ADT001" else "Gene Expression" for gene in source.genes
            ]),
        },
        index=source.symbols,
    )
    adata = ad.AnnData(matrix, obs=pd.DataFrame(index=source.cells), var=var)
    adata.raw = adata.copy()
    adata = adata[:, 1:].copy()
    adata.layers["counts"] = adata.X.copy()
    adata.X = adata.X.astype("float64") * 0.117
    path = root / "layers.h5ad"
    adata.write_h5ad(path)
    loaded = ad.read_h5ad(path)
    for slot, values, features, numeric in [
        ("X", loaded.X, loaded.var, "f64"),
        ("raw/X", loaded.raw.X, loaded.raw.var, "u64"),
        ("counts", loaded.layers["counts"], loaded.var, "u64"),
    ]:
        for modality in ("all", "rna"):
            keep = (
                [True] * len(features) if modality == "all"
                else list(features["feature_types"] == "Gene Expression")
            )
            selected = features.iloc[keep]
            reference = Reference(
                values[:, keep], list(loaded.obs_names),
                list(selected["gene_ids"]), list(selected.index),
            )
            compare_file(binary, path, reference, numeric, slot=slot, modality=modality)
            print(f"PASS AnnData {slot} {modality} {path}")


def available_modules():
    ready = {}
    for name in ["scipy", "anndata", "scanpy"]:
        try:
            module = importlib.import_module(name)
        except ImportError as err:
            print(f"NOT_RUN {name}: {err}", file=sys.stderr)
            ready[name] = False
        else:
            from importlib.metadata import version
            print(f"REFERENCE {name} {version(module.__name__)}")
            ready[name] = True
    return ready


def compare(args):
    ready = available_modules()
    if not args.mex and not args.tenx_h5:
        print("NOT_RUN real datasets: no --mex or --tenx-h5 path provided")
    if not ready["scipy"]:
        return 1
    binary = args.reader.resolve(strict=True)
    with tempfile.TemporaryDirectory(prefix="scio-science-") as directory:
        root = Path(directory)
        write_fixtures(root)
        for path in [root / "plain", root / "gzip", *args.mex]:
            for modality in ("all", "rna"):
                compare_file(binary, path, scipy_mex(path, modality), "u64", modality=modality)
                print(f"PASS SciPy matrix and per-axis QC {modality} {path}")
                if ready["scanpy"] and path != root / "plain":
                    verify_scanpy(binary, path, modality)
        if ready["scanpy"]:
            h5_fixture = root / "filtered_feature_bc_matrix.h5"
            write_tenx_h5(h5_fixture, root / "gzip")
            for path in [h5_fixture, *args.tenx_h5]:
                for modality in ("all", "rna"):
                    verify_scanpy(binary, path, modality, tenx_h5=True)
        exact_and_negative_controls(binary, root / "exact")
        fractional = root / "fractional"
        compare_file(binary, fractional, scipy_mex(fractional, "all"), "f64")
        print(f"PASS SciPy fractional values {fractional}")
        if ready["anndata"]:
            verify_h5ad(binary, root)
    return int(not args.allow_missing and not all(ready.values()))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    subcommands = parser.add_subparsers(dest="command", required=True)
    fixtures = subcommands.add_parser("fixtures", help="generate fixtures without Python packages")
    fixtures.add_argument("directory", type=Path)
    validate = subcommands.add_parser("compare", help="run SciPy, AnnData and Scanpy oracles")
    validate.add_argument("reader", type=Path)
    validate.add_argument("--mex", type=Path, action="append", default=[])
    validate.add_argument("--tenx-h5", type=Path, action="append", default=[])
    validate.add_argument("--allow-missing", action="store_true")
    args = parser.parse_args()
    if args.command == "fixtures":
        write_fixtures(args.directory)
        return 0
    return compare(args)


if __name__ == "__main__":
    raise SystemExit(main())
