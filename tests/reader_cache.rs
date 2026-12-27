//! Changes between reads must be visible through every Reader entry point.

use std::fs;

use kira_scio::{DetectedFormat, FeatureTypeFilter, Reader, ReaderOptions};

mod common;
use common::{temp_dir, write};

#[test]
fn metadata_refreshes_after_an_in_place_edit_and_a_full_read() {
    let dir = temp_dir("cache_edit");
    let path = dir.file("matrix.tsv", "gene\tC1\nG1\t1\n");
    let reader = Reader::new(&path);
    assert_eq!(reader.read_metadata().unwrap().stats.total_counts, 1.0);

    write(&path, "gene\tC1\nG1\t12\nG2\t8\n");
    let metadata = reader.read_metadata().unwrap();
    assert_eq!(metadata.gene_ids, ["G1", "G2"]);
    assert_eq!(metadata.stats.total_counts, 20.0);
    assert_eq!(metadata.marginals.cell_total_counts, [20.0]);

    write(&path, "gene\tC3\nG5\t100\n");
    let data = reader.read_all().unwrap();
    assert_eq!(data.matrix.values(), [100.0]);
    let metadata = reader.read_metadata().unwrap();
    assert_eq!(metadata.barcodes, ["C3"]);
    assert_eq!(metadata.stats.total_counts, 100.0);
}

#[test]
fn metadata_is_invalidated_on_removal_and_recovers_on_recreation() {
    let dir = temp_dir("cache_removal");
    let path = dir.file("matrix.tsv", "gene\tC1\nG1\t1\n");
    let reader = Reader::new(&path);
    assert_eq!(reader.read_metadata().unwrap().stats.total_counts, 1.0);
    fs::remove_file(&path).unwrap();
    assert!(reader.read_metadata().is_err());
    assert!(reader.read_matrix().is_err());

    write(&path, "gene\tC1\nG1\t10\n");
    assert_eq!(reader.read_matrix().unwrap().values(), [10.0]);
    assert_eq!(reader.read_metadata().unwrap().stats.total_counts, 10.0);
}

#[cfg(unix)]
#[test]
fn atomic_replacement_with_the_same_size_and_mtime_invalidates_metadata() {
    let dir = temp_dir("cache_same_time");
    let path = dir.file("matrix.tsv", "gene\tC1\nG1\t1\n");
    let replacement = dir.file("replacement.tsv", "gene\tC1\nG1\t9\n");
    let mtime = fs::metadata(&path).unwrap().modified().unwrap();
    fs::File::open(&replacement)
        .unwrap()
        .set_times(fs::FileTimes::new().set_modified(mtime))
        .unwrap();
    let reader = Reader::new(&path);
    assert_eq!(reader.read_metadata().unwrap().stats.total_counts, 1.0);
    fs::rename(&replacement, &path).unwrap();
    assert_eq!(fs::metadata(&path).unwrap().modified().unwrap(), mtime);
    assert_eq!(reader.read_metadata().unwrap().stats.total_counts, 9.0);
}

#[test]
fn mtx_cache_tracks_sidecar_selection_and_contents() {
    let dir = temp_dir("cache_mtx");
    let matrix = dir.file(
        "matrix.mtx",
        "%%MatrixMarket matrix coordinate integer general\n2 1 2\n1 1 2\n2 1 7\n",
    );
    dir.file("genes.tsv", "A\tA\nB\tB\n");
    dir.file("barcodes.tsv", "CELL1\n");
    let reader = Reader::with_options(
        &matrix,
        ReaderOptions {
            strict: true,
            feature_types: FeatureTypeFilter::GeneExpression,
            ..ReaderOptions::default()
        },
    );
    assert_eq!(reader.read_metadata().unwrap().stats.total_counts, 9.0);

    let features = dir.file(
        "features.tsv",
        "A\tA\tGene Expression\nB\tB\tAntibody Capture\n",
    );
    let metadata = reader.read_metadata().unwrap();
    assert_eq!(metadata.gene_ids, ["A"]);
    assert_eq!(metadata.marginals.cell_total_counts, [2.0]);

    write(
        &features,
        "A\tA\tAntibody Capture\nBBB\tB\tGene Expression\n",
    );
    assert_eq!(reader.read_matrix().unwrap().values(), [7.0]);
    let metadata = reader.read_metadata().unwrap();
    assert_eq!(metadata.gene_ids, ["BBB"]);
    assert_eq!(metadata.stats.total_counts, 7.0);
}

#[test]
fn metadata_follows_bd_directory_selection() {
    let dir = temp_dir("cache_bd");
    let rsec = dir.file("sample_RSEC_MolsPerCell.csv", "Cell_Index,G1\nC1,1\n");
    let reader = Reader::new(&dir);
    assert_eq!(reader.read_metadata().unwrap().provenance.source_path, rsec);
    let dbec = dir.file("sample_DBEC_MolsPerCell.csv", "Cell_Index,G1\nC1,7\n");
    let metadata = reader.read_metadata().unwrap();
    assert_eq!(metadata.provenance.source_path, dbec);
    assert_eq!(metadata.stats.total_counts, 7.0);
}

#[test]
fn sniffed_format_is_reevaluated_after_replacing_the_input() {
    let dir = temp_dir("cache_format");
    let path = dir.file("matrix", "gene\tC1\nG1\t1\n");
    let reader = Reader::new(&path);
    assert_eq!(
        reader.detected_format().unwrap(),
        DetectedFormat::DenseTsvCsv
    );
    assert_eq!(reader.read_metadata().unwrap().format, "dense_tsv_csv");
    write(&path, "Cell_Index,G1,G2\nC1,2,3\n");
    assert_eq!(
        reader.detected_format().unwrap(),
        DetectedFormat::BdRhapsodyWta
    );
    let metadata = reader.read_metadata().unwrap();
    assert_eq!(metadata.format, "bd_rhapsody_wta");
    assert_eq!(metadata.stats.total_counts, 5.0);
}

#[test]
fn shared_metadata_snapshots_survive_replacement() {
    let dir = temp_dir("shared_cache");
    let path = dir.file("matrix.tsv", "gene\tC1\nG1\t1\n");
    let reader = Reader::new(&path);
    let first = reader.read_metadata_shared().unwrap();
    assert!(std::sync::Arc::ptr_eq(
        &first,
        &reader.read_metadata_shared().unwrap()
    ));
    write(&path, "gene\tC2\nG2\t12\n");
    let second = reader.read_metadata_shared().unwrap();
    assert!(!std::sync::Arc::ptr_eq(&first, &second));
    assert_eq!(first.gene_ids, ["G1"]);
    assert_eq!(second.gene_ids, ["G2"]);
}
