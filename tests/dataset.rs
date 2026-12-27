mod common;
use common::temp_dir;
use kira_scio::{ErrorCode, Reader};
const MTX: &str = "%%MatrixMarket matrix coordinate integer general\n1 1 1\n1 1 7\n";
#[test]
fn mixed_files_require_an_explicit_dataset_and_shared_labels() {
    let d = temp_dir("mixed");
    let m = d.file("A_matrix.mtx", MTX);
    let f = d.file("A_features.tsv", "G\tA\n");
    let b = d.file("barcodes.tsv", "other\n");
    d.file("matrix.mtx", MTX);
    assert!(Reader::new(&d).read_shape().is_err());
    let r = Reader::new(&m);
    assert!(r.read_shape().is_err());
    assert!(r.read_all().is_err());
    let md = r.with_shared_labels(true).read_metadata().unwrap();
    assert_eq!(md.barcodes, ["other"]);
    assert_eq!(md.provenance.barcode_path, Some(b));
    assert_eq!(md.provenance.feature_path, Some(f));
}
#[test]
fn bulk_samples_are_never_synthesized_as_cells() {
    let d = temp_dir("bulk");
    d.file("matrix.mtx", MTX);
    d.file("samples.tsv", "sample1\n");
    assert_eq!(
        Reader::new(&d).read_all().unwrap_err().code,
        ErrorCode::UnsupportedFormat
    );
}
#[test]
fn bd_does_not_select_another_sample_by_rank() {
    let d = temp_dir("bd_samples");
    let csv = "Cell_Index,G\n1,42\n";
    let p = d.file("A_RSEC_MolsPerCell_Unfiltered.csv", csv);
    assert_eq!(
        Reader::new(&d)
            .read_metadata()
            .unwrap()
            .provenance
            .source_path,
        p
    );
    d.file("B_DBEC_MolsPerCell.csv", csv);
    assert_eq!(
        Reader::new(&d).read_shape().unwrap_err().code,
        ErrorCode::ValidationError
    );
}

#[test]
fn alevin_square_input_is_cells_by_genes_and_requires_matching_labels() {
    let d = temp_dir("alevin");
    let path = d.file(
        "quants_mat.mtx",
        "%%MatrixMarket matrix coordinate integer general\n2 2 2\n1 2 7\n2 1 3\n",
    );
    let reader = Reader::new(path);
    assert!(reader.read_all().is_err());
    d.file("quants_mat_cols.txt", "G2\nG1\n");
    d.file("quants_mat_rows.txt", "C2\nC1\n");
    assert_eq!(reader.read_shape().unwrap(), (2, 2));
    let data = reader.read_typed::<u32>().unwrap();
    assert_eq!(data.metadata.gene_ids, ["G2", "G1"]);
    assert_eq!(data.metadata.barcodes, ["C2", "C1"]);
    assert_eq!(data.matrix.row_idx(), [1, 0]);
    assert_eq!(data.matrix.values(), [7, 3]);
    assert!(data.metadata.report.transposed);
    d.file("quants_mat_cols.txt", "G2\n");
    assert!(reader.read_shape().is_err());
    assert!(reader.with_strict(false).read_all().is_err());
}
