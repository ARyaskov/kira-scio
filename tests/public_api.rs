mod common;
use kira_scio::{Reader, ReaderOptions, formats};
#[test]
fn format_entry_points_return_complete_metadata_and_strict_defaults() {
    let d = common::temp_dir("paths");
    let p = d.file("matrix.tsv", "gene\tC\nA\t1\nA\t3\n");
    let direct = formats::dense::read_metadata(&p, true).unwrap();
    let reader = Reader::new(&p).read_metadata().unwrap();
    assert_eq!(direct.report.duplicate_gene_ids, ["A"]);
    assert_eq!(direct.marginals, reader.marginals);
    assert_eq!(direct.marginals.cell_total_counts, [4.]);
    let p = d.file("bad.csv", "gene,C\nA,NaN\n");
    assert!(
        Reader::with_options(&p, ReaderOptions::default())
            .read_all()
            .is_err()
    );
    assert_eq!(
        Reader::new(&p)
            .with_strict(false)
            .read_metadata()
            .unwrap()
            .report
            .dropped_non_finite,
        1
    );
}
