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
