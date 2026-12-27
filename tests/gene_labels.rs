//! Gene label post-processing shared by every format: Ensembl version
//! stripping (any species / feature type), duplicate detection, and the
//! opt-in scanpy-style de-duplication.

use kira_scio::{Reader, ReaderOptions};

mod common;
use common::{TestDir, temp_dir, write};

fn mtx(label: &str, features: &str, barcodes: &str) -> TestDir {
    let d = temp_dir(label);
    write(
        &d.join("matrix.mtx"),
        "%%MatrixMarket matrix coordinate integer general\n3 2 2\n1 1 1\n3 2 2\n",
    );
    write(&d.join("features.tsv"), features);
    write(&d.join("barcodes.tsv"), barcodes);
    d
}

const VERSIONED: &str =
    "ENSDARG00000000001.3\tzf\nENSRNOG00000000002.1\trat\nENST00000380152.8\tENST00000380152.8\n";

#[test]
fn ensembl_versions_are_stripped_for_every_species_on_request() {
    let d = mtx("strip", VERSIONED, "C1\nC2\n");
    let data = Reader::new(&d)
        .with_ensembl_stripping(true)
        .read_all()
        .unwrap();
    assert_eq!(
        data.metadata.gene_ids,
        vec![
            "ENSDARG00000000001",
            "ENSRNOG00000000002",
            "ENST00000380152"
        ]
    );
    // Symbols that are themselves Ensembl ids are stripped too.
    assert_eq!(
        data.metadata.gene_symbols,
        vec!["zf", "rat", "ENST00000380152"]
    );
}

#[test]
fn ensembl_versions_can_be_kept() {
    let d = mtx("keep", VERSIONED, "C1\nC2\n");
    let data = Reader::with_options(
        &d,
        ReaderOptions {
            strict: true,
            strip_ensembl_versions: false,
            ..Default::default()
        },
    )
    .read_all()
    .unwrap();
    assert_eq!(data.metadata.gene_ids[0], "ENSDARG00000000001.3");
    assert_eq!(data.metadata.gene_symbols[2], "ENST00000380152.8");
}

#[test]
fn duplicates_are_reported_for_mtx_inputs_too() {
    // Two versions of the same gene collapse to one id after stripping; the
    // duplicate is detected on the final labels.
    let d = mtx(
        "dups",
        "ENSG00000000001.1\tA\nENSG00000000001.2\tA\nENSG00000000003\tC\n",
        "C1\nC1\n",
    );
    let data = Reader::new(&d)
        .with_ensembl_stripping(true)
        .read_all()
        .unwrap();
    assert_eq!(
        data.metadata.report.duplicate_gene_ids,
        vec!["ENSG00000000001"]
    );
    assert_eq!(data.metadata.report.duplicate_barcodes, vec!["C1"]);
    assert_eq!(data.metadata.gene_symbols, vec!["A", "A", "C"]);
    assert_eq!(data.metadata.report.normalized_id_collisions, 1);
    assert_eq!(
        data.metadata.report.original_gene_ids[1].1,
        "ENSG00000000001.2"
    );
    assert!(!data.metadata.report.labels_preserved());
    // Rows are kept; nothing is merged.
    assert_eq!(data.metadata.n_genes, 3);
}

#[test]
fn make_gene_labels_unique_renames_later_occurrences() {
    let d = mtx(
        "unique",
        "ENSG00000000001.1\tA\nENSG00000000001.2\tA\nENSG00000000003\tA\n",
        "C1\nC2\n",
    );
    let data = Reader::with_options(
        &d,
        ReaderOptions {
            strict: true,
            strip_ensembl_versions: true,
            make_gene_labels_unique: true,
            ..Default::default()
        },
    )
    .read_all()
    .unwrap();
    assert_eq!(
        data.metadata.gene_ids,
        vec!["ENSG00000000001", "ENSG00000000001-1", "ENSG00000000003"]
    );
    assert_eq!(data.metadata.gene_symbols, vec!["A", "A-1", "A-2"]);
    // The report still names the original duplicates.
    assert_eq!(
        data.metadata.report.duplicate_gene_ids,
        vec!["ENSG00000000001"]
    );
}

#[test]
fn dense_duplicates_are_detected_the_same_way() {
    let d = temp_dir("dense");
    let p = d.join("m.tsv");
    write(&p, "gene\tC1\tC2\tC1\nMT-ND1\t1\t0\t2\nMT-ND1\t0\t3\t0\n");
    let data = Reader::with_options(
        &p,
        ReaderOptions {
            strict: true,
            make_gene_labels_unique: true,
            ..Default::default()
        },
    )
    .read_all()
    .unwrap();
    assert_eq!(data.metadata.report.duplicate_gene_ids, vec!["MT-ND1"]);
    assert_eq!(data.metadata.report.duplicate_barcodes, vec!["C1"]);
    assert_eq!(data.metadata.gene_ids, vec!["MT-ND1", "MT-ND1-1"]);
    assert_eq!(data.metadata.barcodes, vec!["C1", "C2", "C1"]);
}

#[test]
fn synthetic_axes_and_blank_labels_are_reported() {
    let d = temp_dir("generated");
    let p = d.file(
        "matrix.mtx",
        "%%MatrixMarket matrix coordinate integer general\n1 2 1\n1 1 2\n",
    );
    let r = Reader::new(&p).read_metadata().unwrap().report;
    assert_eq!((r.synthesized_gene_ids, r.synthesized_barcodes), (1, 2));
    assert!(!r.is_lossless());
    assert!(r.values_preserved());
    d.file("features.tsv", "ENSG00000000001.7\tA\n");
    d.file("barcodes.tsv", "\nC2\n");
    let md = Reader::new(&p).read_metadata().unwrap();
    assert_eq!(md.gene_ids, ["ENSG00000000001.7"]);
    assert_eq!(md.barcodes, ["cell_00000001", "C2"]);
    assert_eq!(md.report.synthesized_barcodes, 1);
    assert!(!md.report.is_lossless());
}
