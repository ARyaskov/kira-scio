//! Independent expectations shared by text and HDF5 ingestion paths.

use std::fs::File;
use std::io::Write;
use std::path::{Path, PathBuf};

use flate2::{Compression, write::GzEncoder};
use kira_scio::{FeatureTypeFilter, Reader, ReaderOptions};

mod common;
use common::{temp_dir, write};

fn write_mtx(path: &Path, dir: &Path, body: &str) {
    if path.extension().is_some_and(|ext| ext == "gz") {
        let mut encoder = GzEncoder::new(File::create(path).unwrap(), Compression::default());
        encoder.write_all(body.as_bytes()).unwrap();
        encoder.finish().unwrap();
    } else {
        write(path, body);
    }
    write(
        &dir.join("features.tsv"),
        "ENSG1\tA\tGene Expression\nENSG2\tB\tGene Expression\nENSG3\tC\tAntibody Capture\n",
    );
    write(&dir.join("barcodes.tsv"), "C1\nC2\n");
}

#[test]
fn equivalent_inputs_match_the_same_matrix_and_qc_reference() {
    let dir = temp_dir("cross_format");
    let mtx = dir.join("matrix.mtx");
    let gz = dir.join("matrix.mtx.gz");
    let body = "%%MatrixMarket matrix coordinate integer general\n3 2 5\n2 2 3\n1 1 2\n3 1 1\n1 1 3\n2 1 0\n";
    write_mtx(&mtx, dir.path(), body);
    write_mtx(&gz, dir.path(), body);
    let dense = dir.file(
        "counts.tsv",
        "gene\tC1\tC2\nENSG1\t5\t0\nENSG2\t0\t3\nENSG3\t1\t0\n",
    );
    let bd = dir.file(
        "sample_DBEC_MolsPerCell.csv",
        "Cell_Index,ENSG1,ENSG2,ENSG3\nC1,5,0,1\nC2,0,3,0\n",
    );

    let mut cases = vec![
        (mtx, ["C1", "C2"], "ENSG3", true),
        (gz, ["C1", "C2"], "ENSG3", true),
    ];
    cases.extend([
        (dense, ["C1", "C2"], "ENSG3", false),
        (bd, ["C1", "C2"], "ENSG3", false),
    ]);
    #[cfg(feature = "h5ad")]
    for name in ["csr", "csc", "dense"] {
        cases.push((
            fixture("h5ad").join(format!("{name}.h5ad")),
            ["AAAC-1", "AAAG-1"],
            "ENSG3",
            false,
        ));
    }
    #[cfg(feature = "tenx-h5")]
    cases.push((
        fixture("tenx_h5").join("v3_filtered.h5"),
        ["AAACCCAAGAAACACT-1", "AAACCCAAGAAACCAT-1"],
        "CD3_TotalSeqB",
        false,
    ));

    for (path, barcodes, last_gene, repaired) in cases {
        let reader = Reader::new(&path);
        assert_eq!(reader.read_shape().unwrap(), (2, 3), "{path:?}");
        let data = reader.read_all().unwrap();
        assert_eq!(data.metadata.barcodes, barcodes, "{path:?}");
        assert_eq!(
            data.metadata.gene_ids,
            ["ENSG1", "ENSG2", last_gene],
            "{path:?}"
        );
        assert_eq!(data.matrix.col_ptr(), [0, 2, 3], "{path:?}");
        assert_eq!(data.matrix.row_idx(), [0, 2, 1], "{path:?}");
        assert_eq!(data.matrix.values(), [5.0, 1.0, 3.0], "{path:?}");
        assert_eq!(data.metadata.stats.total_counts, 9.0, "{path:?}");
        assert_eq!(
            data.metadata.marginals.cell_total_counts,
            [6.0, 3.0],
            "{path:?}"
        );
        assert_eq!(
            data.metadata.marginals.gene_total_counts,
            [5.0, 3.0, 1.0],
            "{path:?}"
        );
        assert_eq!(data.metadata.marginals.cell_n_features, [2, 1], "{path:?}");
        assert_eq!(
            data.metadata.report.explicit_zeros,
            usize::from(repaired),
            "{path:?}"
        );
        assert_eq!(
            data.metadata.report.merged_duplicates,
            usize::from(repaired),
            "{path:?}"
        );
        assert!(data.metadata.report.is_lossless(), "{path:?}");
    }
}

#[cfg(any(feature = "h5ad", feature = "tenx-h5"))]
fn fixture(format: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fixtures")
        .join(format)
}

#[test]
fn filtering_agrees_across_formats_that_declare_feature_types() {
    let dir = temp_dir("cross_format_filter");
    let mtx = dir.join("matrix.mtx");
    write_mtx(
        &mtx,
        dir.path(),
        "%%MatrixMarket matrix coordinate integer general\n3 2 4\n1 1 5\n2 2 3\n3 2 8000\n3 1 9000\n",
    );
    let paths: &[PathBuf] = &[
        mtx,
        #[cfg(feature = "h5ad")]
        fixture("h5ad").join("feature_types.h5ad"),
        #[cfg(feature = "tenx-h5")]
        fixture("tenx_h5").join("v3_filtered.h5"),
    ];
    for path in paths {
        let reader = Reader::with_options(
            path,
            ReaderOptions {
                strict: true,
                feature_types: FeatureTypeFilter::GeneExpression,
                ..ReaderOptions::default()
            },
        );
        assert_eq!(reader.read_shape().unwrap(), (2, 2), "{path:?}");
        let data = reader.read_all().unwrap();
        assert_eq!(data.matrix.col_ptr(), [0, 1, 2], "{path:?}");
        assert_eq!(data.matrix.row_idx(), [0, 1], "{path:?}");
        assert_eq!(data.matrix.values(), [5.0, 3.0], "{path:?}");
        assert_eq!(data.metadata.gene_ids, ["ENSG1", "ENSG2"], "{path:?}");
        assert_eq!(data.metadata.stats.total_counts, 8.0, "{path:?}");
        assert_eq!(
            data.metadata.marginals.cell_total_counts,
            [5.0, 3.0],
            "{path:?}"
        );
        assert_eq!(data.metadata.report.excluded_features, 1, "{path:?}");
        assert!(
            !data.metadata.report.feature_type_filter_skipped,
            "{path:?}"
        );
    }
}

#[test]
fn text_readers_preserve_representable_float_boundaries() {
    let dir = temp_dir("float_boundaries");
    let smallest = f32::from_bits(1);
    let greatest = f32::MAX;
    let mtx = dir.file("matrix.mtx", &format!(
        "%%MatrixMarket matrix coordinate real general\n3 2 4\n1 1 {smallest:e}\n2 1 -0\n2 2 {greatest:e}\n3 2 {}\n", -greatest
    ));
    let dense = dir.file(
        "values.csv",
        &format!(
            "gene,C1,C2\nA,{smallest:e},0\nB,-0,{greatest:e}\nC,0,{}\n",
            -greatest
        ),
    );
    for path in [mtx, dense] {
        let data = Reader::new(&path).read_all().unwrap();
        assert_eq!(data.matrix.col_ptr(), [0, 1, 3], "{path:?}");
        assert_eq!(data.matrix.row_idx(), [0, 1, 2], "{path:?}");
        assert_eq!(
            data.matrix
                .values()
                .iter()
                .copied()
                .map(f32::to_bits)
                .collect::<Vec<_>>(),
            [
                smallest.to_bits(),
                greatest.to_bits(),
                (-greatest).to_bits()
            ],
            "{path:?}"
        );
        assert_eq!(
            data.metadata.marginals.cell_total_counts,
            [f64::from(smallest), 0.0]
        );
        assert!(data.metadata.stats.has_negative);
        assert!(!data.metadata.stats.is_integer);
        assert_eq!(data.metadata.report.entry_count_mismatch, None);
    }
}
