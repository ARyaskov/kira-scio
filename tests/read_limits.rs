use std::io::Write;

use kira_scio::{ErrorCode, ReadLimits, Reader, ReaderOptions};

mod common;
use common::{temp_dir, write};

#[test]
fn mtx_rejects_oversized_axes_and_declared_entries_in_probes_and_full_reads() {
    let dir = temp_dir("mtx_limits");
    let path = dir.join("matrix.mtx");
    let reader = Reader::new(&path).with_limits(ReadLimits {
        max_axis_len: 2,
        max_entries: 4,
        ..ReadLimits::default()
    });

    for header in ["3 2 0", "2 2 5"] {
        write(
            &path,
            &format!("%%MatrixMarket matrix coordinate integer general\n{header}\n"),
        );
        for err in [
            reader.read_shape().unwrap_err(),
            reader.read_matrix().unwrap_err(),
        ] {
            assert_eq!(err.code, ErrorCode::ResourceLimit);
            assert_eq!(err.path.as_deref(), Some(path.as_path()));
        }
    }
}

#[test]
fn mtx_counts_records_beyond_the_declared_size_in_lenient_mode() {
    let dir = temp_dir("mtx_actual_entries");
    let path = dir.join("matrix.mtx");
    write(
        &path,
        "%%MatrixMarket matrix coordinate integer general\n1 1 1\n1 1 0\n1 1 9\n",
    );
    let reader = Reader::with_options(&path, ReaderOptions::default());
    let limits = ReadLimits {
        max_entries: 1,
        ..ReadLimits::default()
    };
    assert_eq!(
        reader
            .clone()
            .with_limits(limits)
            .read_all()
            .unwrap_err()
            .code,
        ErrorCode::ResourceLimit
    );
    let data = reader
        .with_limits(ReadLimits {
            max_entries: 2,
            ..limits
        })
        .read_all()
        .unwrap();
    assert_eq!(data.matrix.values(), [9.0]);
    assert_eq!(data.metadata.report.entry_count_mismatch.unwrap().found, 2);
}

#[test]
fn text_budget_counts_decoded_gzip_bytes_and_accepts_exact_limits() {
    let dir = temp_dir("gzip_limits");
    let path = dir.join("counts.csv.gz");
    let comment = format!("#{}\n", "a".repeat(500));
    let text = format!("{comment}gene,C1\r\nG1,1");
    let mut encoder = flate2::write::GzEncoder::new(
        std::fs::File::create(&path).unwrap(),
        flate2::Compression::default(),
    );
    encoder.write_all(text.as_bytes()).unwrap();
    encoder.finish().unwrap();
    let bytes = text.len() as u64;
    assert!(std::fs::metadata(&path).unwrap().len() < bytes);

    let limits = ReadLimits {
        max_text_bytes: bytes,
        max_line_bytes: comment.len(),
        ..ReadLimits::default()
    };
    let reader = Reader::new(&path).with_limits(limits);
    assert_eq!(reader.read_shape().unwrap(), (1, 1));
    assert_eq!(reader.read_matrix().unwrap().values(), [1.0]);

    for reduced in [
        ReadLimits {
            max_text_bytes: bytes - 1,
            ..limits
        },
        ReadLimits {
            max_line_bytes: comment.len() - 1,
            ..limits
        },
    ] {
        let reader = reader.clone().with_limits(reduced);
        assert_eq!(
            reader.read_shape().unwrap_err().code,
            ErrorCode::ResourceLimit
        );
        assert_eq!(
            reader.read_matrix().unwrap_err().code,
            ErrorCode::ResourceLimit
        );
    }
}

#[test]
fn mtx_sidecar_labels_have_their_own_limits() {
    let dir = temp_dir("sidecar_limits");
    let path = dir.join("matrix.mtx");
    let barcodes = dir.join("barcodes.tsv");
    write(
        &path,
        "%%MatrixMarket matrix coordinate integer general\n1 1 1\n1 1 9\n",
    );
    write(&barcodes, "a\nb\n");
    let reader = Reader::new(&path).with_limits(ReadLimits {
        max_axis_len: 1,
        ..ReadLimits::default()
    });
    for err in [
        reader.read_shape().unwrap_err(),
        reader.read_metadata().unwrap_err(),
    ] {
        assert_eq!(err.code, ErrorCode::ResourceLimit);
        assert_eq!(err.path.as_deref(), Some(barcodes.as_path()));
    }
}

#[test]
fn dense_and_bd_limits_count_zero_values() {
    let dir = temp_dir("dense_entries");
    let dense = dir.join("counts.tsv");
    let bd = dir.join("test_DBEC_MolsPerCell.csv");
    write(&dense, "gene\tC1\tC2\nG1\t0\t0\nG2\t0\t0\n");
    write(&bd, "Cell_Index,G1,G2\nC1,0,0\nC2,0,0\n");
    for path in [dense, bd] {
        let reader = Reader::new(path).with_limits(ReadLimits {
            max_entries: 3,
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
    }
}

#[test]
fn format_sniffing_respects_the_decoded_line_limit() {
    let dir = temp_dir("sniff_limits");
    let path = dir.join("counts");
    write(&path, "gene,C1\nG1,1\n");
    let reader = Reader::new(&path);
    assert!(reader.detected_format().is_ok());
    let reader = reader.with_limits(ReadLimits {
        max_line_bytes: 5,
        ..ReadLimits::default()
    });
    assert_eq!(
        reader.detected_format().unwrap_err().code,
        ErrorCode::ResourceLimit
    );
}

#[cfg(feature = "h5ad")]
fn h5ad_fixture(name: &str) -> std::path::PathBuf {
    std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fixtures/h5ad")
        .join(format!("{name}.h5ad"))
}

#[cfg(feature = "h5ad")]
#[test]
fn h5ad_limits_dense_entries_and_sparse_read_buffers() {
    let dense = Reader::new(h5ad_fixture("dense")).with_limits(ReadLimits {
        max_entries: 5,
        ..ReadLimits::default()
    });
    assert_eq!(
        dense.read_shape().unwrap_err().code,
        ErrorCode::ResourceLimit
    );
    assert_eq!(dense.read_all().unwrap_err().code, ErrorCode::ResourceLimit);

    let limits = ReadLimits {
        max_hdf5_dataset_bytes: 32,
        ..ReadLimits::default()
    };
    let sparse = Reader::new(h5ad_fixture("messy")).with_limits(limits);
    assert_eq!(sparse.read_shape().unwrap(), (2, 3));
    let err = sparse.read_all().unwrap_err();
    assert_eq!(err.code, ErrorCode::ResourceLimit);
    assert!(err.message.contains("HDF5 read buffer size"));
    assert_eq!(
        sparse
            .with_limits(ReadLimits {
                max_hdf5_dataset_bytes: 40,
                ..limits
            })
            .read_matrix()
            .unwrap()
            .values(),
        [6.0, 1.0, 3.0]
    );
}

#[cfg(feature = "h5ad")]
#[test]
fn h5ad_checks_sparse_dataset_shapes_before_reading_values() {
    let dir = temp_dir("h5ad_sparse_preflight");
    let path = dir.join("matrix.h5ad");
    std::fs::copy(h5ad_fixture("messy"), &path).unwrap();
    {
        let file = hdf5::File::open_rw(&path).unwrap();
        let group = file.group("X").unwrap();
        group.unlink("indices").unwrap();
        group
            .new_dataset::<i32>()
            .shape((1, 5))
            .create("indices")
            .unwrap();
        group.unlink("data").unwrap();
        group
            .new_dataset::<hdf5::types::FixedAscii<8>>()
            .shape(5)
            .create("data")
            .unwrap();
    }

    let err = Reader::new(&path).read_matrix().unwrap_err();
    assert_eq!(err.code, ErrorCode::ParseError);
    assert!(err.message.contains("/X/indices must be one-dimensional"));
}

#[cfg(feature = "tenx-h5")]
#[test]
fn tenx_h5_rejects_entries_over_the_budget() {
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fixtures/tenx_h5/v3_filtered.h5");
    let reader = Reader::new(&path).with_limits(ReadLimits {
        max_entries: 1,
        ..ReadLimits::default()
    });
    let err = reader.read_matrix().unwrap_err();
    assert_eq!(err.code, ErrorCode::ResourceLimit);
    assert_eq!(err.path.as_deref(), Some(path.as_path()));
}

#[cfg(feature = "h5ad")]
#[test]
fn lenient_h5ad_does_not_ignore_resource_limits_on_optional_labels() {
    let dir = temp_dir("h5ad_optional_labels");
    let path = dir.join("matrix.h5ad");
    std::fs::copy(h5ad_fixture("csr"), &path).unwrap();
    {
        use hdf5::types::FixedAscii;
        let file = hdf5::File::open_rw(&path).unwrap();
        file.group("var")
            .unwrap()
            .new_dataset::<FixedAscii<16>>()
            .shape(4)
            .create("feature_types")
            .unwrap();
    }

    let reader = Reader::with_options(&path, ReaderOptions::default()).with_limits(ReadLimits {
        max_axis_len: 3,
        ..ReadLimits::default()
    });
    assert_eq!(
        reader.read_shape().unwrap_err().code,
        ErrorCode::ResourceLimit
    );
    assert_eq!(
        reader.read_metadata().unwrap_err().code,
        ErrorCode::ResourceLimit
    );
}
