use kira_scio::{
    DenseOptions, DenseOrientation, DenseRowLabelHeader, ErrorCode, ReadLimits, Reader,
};

mod common;
use common::temp_dir;

#[test]
fn quoted_header_and_measurements_preserve_named_coordinates() {
    let dir = temp_dir("quoted_dense_csv");
    let path = dir.file(
        "quoted.csv",
        "\"ID\",\"cell,one\",\"cell\"\"two\"\r\n\"gene,one\",\"5\",0\r\n\"gene\"\"two\",0,7\r\n",
    );
    let reader = Reader::new(&path);
    assert_eq!(reader.read_shape().unwrap(), (2, 2));
    let data = reader.read_all().unwrap();
    assert_eq!(data.metadata.gene_ids, ["gene,one", "gene\"two"]);
    assert_eq!(data.metadata.barcodes, ["cell,one", "cell\"two"]);
    assert_eq!(data.matrix.col_ptr(), [0, 1, 2]);
    assert_eq!(data.matrix.row_idx(), [0, 1]);
    assert_eq!(data.matrix.values(), [5.0, 7.0]);
}

#[test]
fn quoted_bd_records_preserve_embedded_crlf_and_ignore_only_real_comments() {
    let dir = temp_dir("quoted_bd_csv");
    let path = dir.file(
        "Sample_DBEC_MolsPerCell.csv",
        "\u{feff}# Export metadata\r\n\"Cell_Index\",\"G1, alpha\",\"G2\"\r\n\"cell\r\n#one\",1,3\r\n\"#two\",0,4",
    );
    let reader = Reader::new(&path);
    assert_eq!(reader.read_shape().unwrap(), (2, 2));
    let data = reader.read_all().unwrap();
    assert_eq!(data.metadata.barcodes, ["cell\r\n#one", "#two"]);
    assert_eq!(data.metadata.gene_ids, ["G1, alpha", "G2"]);
    assert_eq!(data.matrix.col_ptr(), [0, 2, 3]);
    assert_eq!(data.matrix.row_idx(), [0, 1, 1]);
    assert_eq!(data.matrix.values(), [1.0, 3.0, 4.0]);
    assert!(data.metadata.report.bom_stripped);
}

#[test]
fn unknown_corner_requires_an_explicit_interpretation_when_widths_match() {
    let dir = temp_dir("ambiguous_dense_header");
    let path = dir.file("matrix.csv", "Label,G1,G2\nC1,0,3\n");
    let reader = Reader::new(&path);
    assert_eq!(reader.read_shape().unwrap_err().code, ErrorCode::ParseError);
    assert_eq!(reader.read_all().unwrap_err().code, ErrorCode::ParseError);

    let reader = reader.with_dense_options(DenseOptions {
        orientation: DenseOrientation::CellsByGenes,
        row_label_header: DenseRowLabelHeader::Present,
        ..DenseOptions::default()
    });
    assert_eq!(reader.read_shape().unwrap(), (1, 2));
    let data = reader.read_all().unwrap();
    assert_eq!(data.metadata.barcodes, ["C1"]);
    assert_eq!(data.metadata.gene_ids, ["G1", "G2"]);
    assert_eq!(data.matrix.row_idx(), [1]);
    assert_eq!(data.matrix.values(), [3.0]);
}

#[test]
fn truncated_omitted_corner_is_not_read_as_a_header_name() {
    let dir = temp_dir("truncated_dense_header");
    let path = dir.file("matrix.csv", "C1,C2\nG1,5\n");
    let reader = Reader::new(&path);
    assert_eq!(reader.read_all().unwrap_err().code, ErrorCode::ParseError);
    let path = dir.file("complete.csv", "C1,C2\nG1,5,7\n");
    let reader = Reader::new(&path);
    assert_eq!(reader.read_shape().unwrap(), (2, 1));
    let data = reader.read_all().unwrap();
    assert_eq!(data.metadata.barcodes, ["C1", "C2"]);
    assert_eq!(data.matrix.values(), [5.0, 7.0]);
}

#[test]
fn malformed_quoting_is_rejected_by_shape_and_full_read() {
    let dir = temp_dir("malformed_dense_csv");
    for (name, data) in [
        ("unterminated.csv", "gene,C1\n\"bad\nlabel,5\n"),
        ("embedded.csv", "gene,C1\nbad\"label,5\n"),
        ("suffix.csv", "gene,C1\n\"bad\"label,5\n"),
    ] {
        let path = dir.file(name, data);
        let reader = Reader::new(&path);
        assert_eq!(reader.read_shape().unwrap_err().code, ErrorCode::ParseError);
        assert_eq!(reader.read_all().unwrap_err().code, ErrorCode::ParseError);
    }
}

#[test]
fn a_multiline_csv_record_cannot_exceed_the_line_budget() {
    let dir = temp_dir("bounded_dense_csv");
    let path = dir.file("matrix.csv", "gene,C1\n\"aaaaaa\nbbbbbb\",5\n");
    let reader = Reader::new(&path).with_limits(ReadLimits {
        max_line_bytes: 12,
        ..ReadLimits::default()
    });
    assert_eq!(
        reader.read_shape().unwrap_err().code,
        ErrorCode::ResourceLimit
    );
    assert_eq!(
        reader.read_all().unwrap_err().code,
        ErrorCode::ResourceLimit
    );

    let reader = Reader::new(&path).with_limits(ReadLimits {
        max_line_bytes: 18,
        ..ReadLimits::default()
    });
    assert_eq!(reader.read_shape().unwrap(), (1, 1));
    assert_eq!(
        reader.read_all().unwrap().metadata.gene_ids,
        ["aaaaaa\nbbbbbb"]
    );
}

#[test]
fn extension_takes_precedence_over_unquoted_punctuation_counts() {
    let dir = temp_dir("dense_tsv_delimiter");
    let path = dir.file("matrix.tsv", "gene\tC1,run,1\nG1\t4\n");
    let reader = Reader::new(&path);
    assert_eq!(reader.read_shape().unwrap(), (1, 1));
    let data = reader.read_all().unwrap();
    assert_eq!(data.metadata.barcodes, ["C1,run,1"]);
    assert_eq!(data.matrix.values(), [4.0]);
}
