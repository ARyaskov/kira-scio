use kira_scio::{DenseOptions, ErrorCode, MissingValuePolicy, Reader, ReaderOptions};

mod common;
use common::temp_dir;

#[test]
fn missing_measurements_are_rejected_by_default_in_both_modes() {
    let dir = temp_dir("missing_measurements");
    for (name, data) in [
        ("short.csv", "gene,C1,C2\nG1,5\n"),
        ("empty.tsv", "gene\tC1\tC2\nG1\t\t5\n"),
        ("Sample_DBEC_MolsPerCell.csv", "Cell_Index,G1,G2\nC1,5,\n"),
    ] {
        let path = dir.file(name, data);
        for strict in [true, false] {
            let reader = Reader::with_options(
                &path,
                ReaderOptions {
                    strict,
                    ..ReaderOptions::default()
                },
            );
            assert_eq!(reader.read_shape().unwrap_err().code, ErrorCode::ParseError);
            assert_eq!(
                reader.read_matrix().unwrap_err().code,
                ErrorCode::ParseError
            );
            assert_eq!(reader.read_all().unwrap_err().code, ErrorCode::ParseError);
        }
    }
}

#[test]
fn explicit_zero_fill_counts_only_missing_values_for_dense_and_bd_tables() {
    let dir = temp_dir("fill_missing_measurements");
    for (name, data) in [
        ("matrix.csv", "gene,C1,C2\nG1,5\nG2,,7\nG3,2,0\n"),
        (
            "Sample_DBEC_MolsPerCell.csv",
            "Cell_Index,G1,G2,G3\nC1,5,,2\nC2,,7,0\n",
        ),
    ] {
        let path = dir.file(name, data);
        let reader = Reader::new(&path).with_dense_options(DenseOptions {
            missing_values: MissingValuePolicy::TreatAsZero,
            ..DenseOptions::default()
        });
        assert_eq!(reader.read_shape().unwrap(), (2, 3));
        let data = reader.read_all().unwrap();
        assert_eq!(data.metadata.gene_ids, ["G1", "G2", "G3"]);
        assert_eq!(data.metadata.barcodes, ["C1", "C2"]);
        assert_eq!(data.matrix.col_ptr(), [0, 2, 3]);
        assert_eq!(data.matrix.row_idx(), [0, 2, 1]);
        assert_eq!(data.matrix.values(), [5.0, 2.0, 7.0]);
        assert_eq!(data.metadata.report.missing_values, 2);
        assert!(!data.metadata.report.is_lossless());
        assert_eq!(data.metadata.marginals.cell_total_counts, [7.0, 7.0]);
    }
}

#[test]
fn zero_fill_does_not_accept_excess_fields() {
    let dir = temp_dir("excess_measurements");
    let path = dir.file("matrix.csv", "gene,C1\nG1,0,3\n");
    let reader = Reader::new(&path).with_dense_options(DenseOptions {
        missing_values: MissingValuePolicy::TreatAsZero,
        ..DenseOptions::default()
    });
    assert_eq!(reader.read_shape().unwrap_err().code, ErrorCode::ParseError);
    assert_eq!(reader.read_all().unwrap_err().code, ErrorCode::ParseError);
}
