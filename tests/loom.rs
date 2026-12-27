//! Loom 3.x matrix and layer cases with distinguishable feature and cell axes.
#![cfg(feature = "hdf5")]

use std::path::Path;

use hdf5::{File, Group, H5Type, types::VarLenUnicode};
use kira_scio::{ErrorCode, FeatureTypeFilter, H5adSource, ReadLimits, Reader, ReaderOptions};

mod common;

fn labels(group: &Group, name: &str, input: &[&str]) {
    let values: Vec<VarLenUnicode> = input.iter().map(|value| value.parse().unwrap()).collect();
    group
        .new_dataset_builder()
        .with_data(&values)
        .create(name)
        .unwrap();
}

fn matrix<T: H5Type>(group: &Group, name: &str, shape: [usize; 2], values: &[T]) {
    group
        .new_dataset::<T>()
        .shape(shape)
        .create(name)
        .unwrap()
        .write_raw(values)
        .unwrap();
}

fn fixture(path: &Path) {
    let file = File::create(path).unwrap();
    let attrs = file.create_group("attrs").unwrap();
    let version: VarLenUnicode = "3.0.0".parse().unwrap();
    attrs
        .new_dataset::<VarLenUnicode>()
        .shape(())
        .create("LOOM_SPEC_VERSION")
        .unwrap()
        .write_scalar(&version)
        .unwrap();
    file.create_group("row_graphs").unwrap();
    file.create_group("col_graphs").unwrap();
    let rows = file.create_group("row_attrs").unwrap();
    labels(
        &rows,
        "Accession",
        &["ENSG00000000003.1", "ENSG00000000001", "CD3"],
    );
    labels(&rows, "Gene", &["G3", "G1", "CD3"]);
    labels(
        &rows,
        "FeatureType",
        &["Gene Expression", "Gene Expression", "Antibody Capture"],
    );
    labels(
        &file.create_group("col_attrs").unwrap(),
        "CellID",
        &["C2", "C1"],
    );
    matrix(&file, "matrix", [3, 2], &[4.0_f64, 0.0, 2.0, 8.0, 0.0, 3.0]);
    let layers = file.create_group("layers").unwrap();
    matrix(&layers, "spliced", [3, 2], &[16_777_217_u64, 0, 0, 2, 1, 0]);
    matrix(&layers, "wrong_shape", [2, 3], &[0_u64; 6]);
}

fn layer(path: &Path, name: &str) -> Reader {
    Reader::with_options(
        path,
        ReaderOptions {
            h5ad_source: H5adSource::Layer(name.to_owned()),
            strict: true,
            ..ReaderOptions::default()
        },
    )
}

#[test]
fn loom_preserves_named_coordinates_and_selects_an_exact_layer() {
    let dir = common::temp_dir("loom_axes");
    let path = dir.join("matrix.loom");
    fixture(&path);
    let reader = Reader::new(&path);
    assert_eq!(reader.read_shape().unwrap(), (2, 3));
    let data = reader.read_all().unwrap();
    assert_eq!(
        data.metadata.gene_ids,
        ["ENSG00000000003.1", "ENSG00000000001", "CD3"]
    );
    assert_eq!(data.metadata.gene_symbols, ["G3", "G1", "CD3"]);
    assert_eq!(data.metadata.barcodes, ["C2", "C1"]);
    assert_eq!(data.metadata.provenance.dialect, "loom-3.0.0");
    assert_eq!(
        data.metadata.provenance.matrix_source.as_deref(),
        Some("matrix")
    );
    assert_eq!(data.matrix.col_ptr(), [0, 2, 4]);
    assert_eq!(data.matrix.row_idx(), [0, 1, 1, 2]);
    assert_eq!(data.matrix.values(), [4.0, 2.0, 8.0, 3.0]);
    assert_eq!(data.metadata.marginals.cell_total_counts, [6.0, 11.0]);

    let data = layer(&path, "spliced").read_typed::<u64>().unwrap();
    assert_eq!(
        data.metadata.provenance.matrix_source.as_deref(),
        Some("layers/spliced")
    );
    assert_eq!(data.metadata.barcodes, ["C2", "C1"]);
    assert_eq!(data.matrix.col_ptr(), [0, 2, 3]);
    assert_eq!(data.matrix.row_idx(), [0, 2, 1]);
    assert_eq!(data.matrix.values(), [16_777_217, 1, 2]);
}

#[test]
fn loom_rejects_absent_layers_and_axes_that_do_not_match() {
    let dir = common::temp_dir("loom_layers");
    let path = dir.join("matrix.loom");
    fixture(&path);
    let missing = layer(&path, "not_present");
    assert_eq!(
        missing.read_shape().unwrap_err().code,
        ErrorCode::MissingFile
    );
    assert_eq!(
        missing.read_matrix().unwrap_err().code,
        ErrorCode::MissingFile
    );
    let wrong_shape = layer(&path, "wrong_shape");
    assert_eq!(
        wrong_shape.read_shape().unwrap_err().code,
        ErrorCode::DimensionMismatch
    );
    assert_eq!(
        wrong_shape.read_all().unwrap_err().code,
        ErrorCode::DimensionMismatch
    );
}

#[test]
fn loom_can_filter_feature_types() {
    let dir = common::temp_dir("loom_modalities");
    let path = dir.join("matrix.loom");
    fixture(&path);
    let reader = Reader::with_options(
        &path,
        ReaderOptions {
            feature_types: FeatureTypeFilter::GeneExpression,
            strict: true,
            ..ReaderOptions::default()
        },
    );
    assert_eq!(reader.read_shape().unwrap(), (2, 2));
    let data = reader.read_all().unwrap();
    assert_eq!(data.metadata.gene_symbols, ["G3", "G1"]);
    assert_eq!(data.matrix.col_ptr(), [0, 2, 3]);
    assert_eq!(data.matrix.row_idx(), [0, 1, 1]);
    assert_eq!(data.matrix.values(), [4.0, 2.0, 8.0]);
    assert_eq!(data.metadata.marginals.cell_total_counts, [6.0, 8.0]);
}

#[test]
fn loom_reads_rows_in_slices_when_one_column_exceeds_the_input_budget() {
    let dir = common::temp_dir("loom_tiles");
    let path = dir.join("matrix.loom");
    {
        let file = File::create(&path).unwrap();
        file.create_group("row_attrs").unwrap();
        labels(
            &file.create_group("col_attrs").unwrap(),
            "CellID",
            &["C2", "C1"],
        );
        matrix(
            &file,
            "matrix",
            [5, 2],
            &[1.0_f64, 2.0, 0.0, 3.0, 4.0, 0.0, 5.0, 6.0, 0.0, 7.0],
        );
    }
    let reader = Reader::new(&path).with_limits(ReadLimits {
        max_hdf5_dataset_bytes: 16,
        ..ReadLimits::default()
    });
    let data = reader.read_all().unwrap();
    assert_eq!(data.matrix.col_ptr(), [0, 3, 7]);
    assert_eq!(data.matrix.row_idx(), [0, 2, 3, 0, 1, 3, 4]);
    assert_eq!(data.matrix.values(), [1.0, 4.0, 5.0, 2.0, 3.0, 6.0, 7.0]);
    assert_eq!(data.metadata.report.synthesized_gene_ids, 5);
    assert!(!data.metadata.report.is_lossless());
}

#[test]
fn loom_counts_invalid_values_and_claims_no_loss_only_for_complete_labels() {
    let dir = common::temp_dir("loom_repairs");
    let path = dir.join("matrix.loom");
    {
        let file = File::create(&path).unwrap();
        let rows = file.create_group("row_attrs").unwrap();
        labels(&rows, "Accession", &["G2", "G1"]);
        labels(&rows, "Gene", &["", "G1"]);
        let cols = file.create_group("col_attrs").unwrap();
        labels(&cols, "CellID", &["C1", ""]);
        matrix(&file, "matrix", [2, 2], &[0.0_f64, f64::NAN, 2.0, 1.0]);
    }
    assert_eq!(
        Reader::new(&path).read_all().unwrap_err().code,
        ErrorCode::ValidationError
    );
    let data = Reader::with_options(
        &path,
        ReaderOptions {
            strict: false,
            ..ReaderOptions::default()
        },
    )
    .read_all()
    .unwrap();
    assert_eq!(data.metadata.gene_symbols, ["G2", "G1"]);
    assert_eq!(data.metadata.barcodes, ["C1", "cell_00000002"]);
    assert_eq!(data.metadata.report.synthesized_barcodes, 1);
    assert_eq!(data.metadata.report.substituted_symbols, 1);
    assert_eq!(data.metadata.report.dropped_non_finite, 1);
    assert_eq!(data.matrix.values(), [2.0, 1.0]);
    assert!(!data.metadata.report.is_lossless());
}

#[test]
fn loom_rejects_nonfinite_values_with_named_axes_present() {
    let dir = common::temp_dir("loom_nonfinite");
    let path = dir.join("matrix.loom");
    {
        let file = File::create(&path).unwrap();
        labels(
            &file.create_group("row_attrs").unwrap(),
            "Accession",
            &["G2", "G1"],
        );
        labels(
            &file.create_group("col_attrs").unwrap(),
            "CellID",
            &["C2", "C1"],
        );
        matrix(&file, "matrix", [2, 2], &[1.0_f64, 0.0, 2.0, f64::NAN]);
    }
    let error = Reader::new(&path).read_matrix().unwrap_err();
    assert_eq!(error.code, ErrorCode::ValidationError);
    assert!(error.message.contains("Loom /matrix at (1, 1)"), "{error}");
}

#[test]
fn loom_reads_legacy_ascii_labels_and_version() {
    use hdf5::types::FixedAscii;

    fn ascii(value: &str) -> FixedAscii<8> {
        FixedAscii::from_ascii(value).unwrap()
    }

    let dir = common::temp_dir("loom_legacy");
    let path = dir.join("matrix.loom");
    {
        let file = File::create(&path).unwrap();
        file.new_attr::<FixedAscii<8>>()
            .create("LOOM_SPEC_VERSION")
            .unwrap()
            .write_scalar(&ascii("2.0.1"))
            .unwrap();
        file.create_group("row_attrs")
            .unwrap()
            .new_dataset_builder()
            .with_data(&[ascii("G2"), ascii("G1")])
            .create("Gene")
            .unwrap();
        file.create_group("col_attrs")
            .unwrap()
            .new_dataset_builder()
            .with_data(&[ascii("C1")])
            .create("CellID")
            .unwrap();
        matrix(&file, "matrix", [2, 1], &[7_u32, 3]);
    }
    let data = Reader::new(&path).read_all().unwrap();
    assert_eq!(data.metadata.gene_ids, ["G2", "G1"]);
    assert_eq!(data.metadata.barcodes, ["C1"]);
    assert_eq!(data.metadata.provenance.dialect, "loom-2.0.1");
    assert_eq!(data.matrix.values(), [7.0, 3.0]);
}

#[test]
fn aligned_layers_preserve_requested_order() {
    let dir = common::temp_dir("loom_group");
    let path = dir.join("matrix.loom");
    fixture(&path);
    let result = Reader::new(&path)
        .read_layers::<u64>(&[H5adSource::Layer("spliced".into()), H5adSource::X])
        .unwrap();
    assert_eq!(result[0].matrix.values()[0], 16777217);
    assert_eq!(result[1].matrix.values()[0], 4);
}
