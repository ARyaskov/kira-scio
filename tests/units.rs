mod common;
use kira_scio::{ExpressionScale, Marginals, Reader, ScaleEvidence};
#[test]
fn integral_values_are_not_provenance() {
    let d = common::temp_dir("units");
    let p = d.file("norm.csv", "gene,C\nA,5000\nB,5000\n");
    let r = Reader::new(p);
    let md = r.read_metadata().unwrap();
    assert!(md.stats.is_integer);
    assert_eq!(md.provenance.expression_scale, ExpressionScale::Unknown);
    assert!(
        r.clone()
            .with_expression_scale(ExpressionScale::Binary)
            .read_matrix()
            .is_err()
    );
    let md = r
        .with_expression_scale(ExpressionScale::Normalized)
        .read_metadata()
        .unwrap();
    assert_eq!(md.provenance.scale_evidence, ScaleEvidence::Caller);
}
#[test]
fn negative_expression_has_no_fractions() {
    let d = common::temp_dir("negative");
    let p = d.file("scaled.tsv", "gene\tC\nA\t-2\nB\t3\n");
    let r = Reader::new(p);
    let x = r.read_all().unwrap();
    assert!(x.metadata.marginals.cell_top_fraction.is_empty());
    assert!(Marginals::fraction_in_gene_set(&x.matrix, &[false, true]).is_err());
    assert!(
        r.with_expression_scale(ExpressionScale::RawUmi)
            .read_matrix()
            .is_err()
    );
}
#[test]
fn merging_does_not_conceal_fractional_measurements() {
    let d = common::temp_dir("units_merge");
    let p = d.file(
        "matrix.mtx",
        "%%MatrixMarket matrix coordinate real general\n1 1 2\n1 1 0.25\n1 1 0.75\n",
    );
    let r = Reader::new(p);
    assert_eq!(r.read_metadata().unwrap().report.fractional_inputs, 2);
    assert!(
        r.with_expression_scale(ExpressionScale::RawReadCounts)
            .read_matrix()
            .is_err()
    );
}
