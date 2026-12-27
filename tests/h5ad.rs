//! H5AD reader against fixtures written by anndata/h5py; see
//! `tests/fixtures/h5ad/generate.py` for the layouts and the expected matrix.
#![cfg(feature = "h5ad")]

use std::path::PathBuf;

mod common;

use kira_scio::{DetectedFormat, ErrorCode, Reader, ReaderOptions, detect_input_format};

fn fixture(name: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fixtures/h5ad")
        .join(format!("{name}.h5ad"))
}

fn lenient() -> ReaderOptions {
    ReaderOptions {
        strict: false,
        force_format: None,
        feature_types: Default::default(),
        h5ad_source: Default::default(),
        ..Default::default()
    }
}

/// The reference matrix shared by most fixtures (2 cells x 3 genes).
fn assert_reference_matrix(data: &kira_scio::CanonicalData) {
    assert_eq!(data.metadata.n_cells, 2);
    assert_eq!(data.metadata.n_genes, 3);
    assert_eq!(data.metadata.barcodes, vec!["AAAC-1", "AAAG-1"]);
    assert_eq!(data.metadata.gene_ids, vec!["ENSG1", "ENSG2", "ENSG3"]);
    assert_eq!(data.matrix.col_ptr(), vec![0, 2, 3]);
    assert_eq!(data.matrix.row_idx(), vec![0, 2, 1]);
    assert_eq!(data.matrix.values(), vec![5.0, 1.0, 3.0]);
    assert_eq!(data.metadata.stats.nnz, 3);
    assert_eq!(data.metadata.stats.total_counts, 9.0);
    data.matrix.validate().unwrap();
}

#[test]
fn detects_h5ad_by_extension() {
    assert_eq!(
        detect_input_format(&fixture("csr")).unwrap(),
        DetectedFormat::H5ad
    );
}

#[test]
fn modern_layouts_all_yield_the_same_canonical_matrix() {
    for name in ["csr", "csc", "dense", "named_index"] {
        let data = Reader::new(fixture(name)).read_all().unwrap();
        assert_reference_matrix(&data);
        assert_eq!(data.metadata.format, "h5ad");
        assert_eq!(data.metadata.gene_symbols, vec!["A", "B", "C"], "{name}");
        assert!(
            data.metadata.report.is_clean(),
            "{name}: {:?}",
            data.metadata.report
        );
    }
}

#[test]
fn legacy_string_datasets_variable_and_fixed_width() {
    for name in ["legacy_vlen", "legacy_fixed"] {
        let data = Reader::new(fixture(name)).read_all().unwrap();
        assert_reference_matrix(&data);
        assert_eq!(data.metadata.gene_symbols, vec!["A", "B", "C"], "{name}");
    }
}

#[test]
fn categorical_symbols_and_int64_data() {
    let data = Reader::new(fixture("categorical_int64"))
        .read_all()
        .unwrap();
    assert_reference_matrix(&data);
    assert_eq!(data.metadata.gene_symbols, vec!["A", "B", "C"]);
}

#[test]
fn messy_csr_is_canonicalized_losslessly() {
    let data = Reader::new(fixture("messy")).read_all().unwrap();
    assert_eq!(data.matrix.col_ptr(), vec![0, 2, 3]);
    assert_eq!(data.matrix.row_idx(), vec![0, 2, 1]);
    assert_eq!(data.matrix.values(), vec![6.0, 1.0, 3.0]);
    let r = &data.metadata.report;
    assert_eq!(r.explicit_zeros, 1);
    assert_eq!(r.merged_duplicates, 1);
    assert!(r.is_lossless());
    assert_eq!(data.metadata.stats.nnz, 3);
}

#[test]
fn non_finite_values_follow_strict_semantics() {
    let err = Reader::new(fixture("nonfinite")).read_all().unwrap_err();
    assert_eq!(err.code, ErrorCode::ValidationError);

    let data = Reader::with_options(fixture("nonfinite"), lenient())
        .read_all()
        .unwrap();
    assert_eq!(data.metadata.report.dropped_non_finite, 1);
    assert_eq!(data.matrix.col_ptr(), vec![0, 1, 2]);
    assert_eq!(data.matrix.row_idx(), vec![1, 1]);
    assert_eq!(data.matrix.values(), vec![1.0, 2.0]);
}

#[test]
fn out_of_range_indices_follow_strict_semantics() {
    let err = Reader::new(fixture("out_of_range")).read_all().unwrap_err();
    assert_eq!(err.code, ErrorCode::ValidationError);
    assert!(err.message.contains("out of range"), "{}", err.message);

    let data = Reader::with_options(fixture("out_of_range"), lenient())
        .read_all()
        .unwrap();
    assert_eq!(data.metadata.report.dropped_out_of_range, 1);
    assert_eq!(data.metadata.stats.nnz, 2);
    data.matrix.validate().unwrap();
}

#[test]
fn structural_corruption_is_an_error_in_both_modes() {
    for strict in [true, false] {
        let err = Reader::with_options(
            fixture("short_indptr"),
            ReaderOptions {
                strict,
                force_format: None,
                feature_types: Default::default(),
                h5ad_source: Default::default(),
                ..Default::default()
            },
        )
        .read_all()
        .unwrap_err();
        assert_eq!(err.code, ErrorCode::ParseError, "strict={strict}");
        assert!(err.message.contains("indptr"), "{}", err.message);
    }
}

#[test]
fn x_is_read_even_when_raw_counts_exist() {
    // Documents current behavior: /X (here log-normalized) is what is read;
    // raw/X is not consulted.
    let data = Reader::new(fixture("raw_layer")).read_all().unwrap();
    assert_eq!(data.metadata.n_cells, 2);
    assert!(data.matrix.values().iter().all(|v| v.fract() != 0.0));
}

#[test]
fn gzip_compressed_h5ad_is_rejected_with_a_clear_error() {
    let d = common::temp_dir("h5ad_gz");
    let p = d.join("x.h5ad.gz");
    std::fs::write(&p, b"not really gzip").unwrap();
    let err = Reader::new(&p).read_all().unwrap_err();
    assert_eq!(err.code, ErrorCode::UnsupportedFormat);
}

#[test]
fn feature_types_column_is_read_and_filterable() {
    use kira_scio::FeatureTypeFilter;
    let data = Reader::new(fixture("feature_types")).read_all().unwrap();
    assert_eq!(
        data.metadata.feature_types.as_deref(),
        Some(&["Gene Expression", "Gene Expression", "Antibody Capture"].map(String::from)[..])
    );
    assert_eq!(data.metadata.stats.max_count, 9000.0);

    let data = Reader::with_options(
        fixture("feature_types"),
        ReaderOptions {
            strict: true,
            force_format: None,
            feature_types: FeatureTypeFilter::GeneExpression,
            h5ad_source: Default::default(),
            ..Default::default()
        },
    )
    .read_all()
    .unwrap();
    assert_eq!(data.metadata.gene_ids, vec!["ENSG1", "ENSG2"]);
    assert_eq!(data.matrix.col_ptr(), vec![0, 1, 2]);
    assert_eq!(data.matrix.row_idx(), vec![0, 1]);
    assert_eq!(data.matrix.values(), vec![5.0, 3.0]);
    assert_eq!(data.metadata.stats.max_count, 5.0);
    assert_eq!(data.metadata.report.excluded_features, 1);
}

#[test]
fn matrix_source_selects_x_raw_x_or_a_layer() {
    use kira_scio::H5adSource;
    let opts = |src: H5adSource| ReaderOptions {
        strict: true,
        force_format: None,
        feature_types: Default::default(),
        h5ad_source: src,
        ..Default::default()
    };

    // /X is log-normalized in this fixture.
    let x = Reader::with_options(fixture("raw_layer"), opts(H5adSource::X))
        .read_all()
        .unwrap();
    assert!(!x.metadata.stats.is_integer);

    // raw/X and layers/counts both hold the reference counts.
    let raw = Reader::with_options(fixture("raw_layer"), opts(H5adSource::RawX))
        .read_all()
        .unwrap();
    assert_reference_matrix(&raw);
    assert!(raw.metadata.stats.is_integer);
    assert_eq!(raw.metadata.gene_symbols, vec!["A", "B", "C"]);

    let layer = Reader::with_options(
        fixture("raw_layer"),
        opts(H5adSource::Layer("counts".to_string())),
    )
    .read_all()
    .unwrap();
    assert_reference_matrix(&layer);
    assert!(layer.metadata.stats.is_integer);

    // Absent sources are reported, not silently substituted.
    let err = Reader::with_options(fixture("csr"), opts(H5adSource::RawX))
        .read_all()
        .unwrap_err();
    assert_eq!(err.code, ErrorCode::MissingFile);
    let err = Reader::with_options(
        fixture("raw_layer"),
        opts(H5adSource::Layer("missing".to_string())),
    )
    .read_all()
    .unwrap_err();
    assert_eq!(err.code, ErrorCode::MissingFile);
}

#[test]
fn read_shape_matches_read_all_for_each_source_and_filter() {
    use kira_scio::{FeatureTypeFilter, H5adSource};
    for name in ["csr", "csc", "dense", "legacy_fixed"] {
        let r = Reader::new(fixture(name));
        assert_eq!(r.read_shape().unwrap(), (2, 3), "{name}");
    }
    let r = Reader::with_options(
        fixture("feature_types"),
        ReaderOptions {
            strict: true,
            feature_types: FeatureTypeFilter::GeneExpression,
            ..Default::default()
        },
    );
    assert_eq!(r.read_shape().unwrap(), (2, 2));
    let data = r.read_all().unwrap();
    assert_eq!((data.metadata.n_cells, data.metadata.n_genes), (2, 2));
    let r = Reader::with_options(
        fixture("raw_layer"),
        ReaderOptions {
            strict: true,
            h5ad_source: H5adSource::RawX,
            ..Default::default()
        },
    );
    assert_eq!(r.read_shape().unwrap(), (2, 3));
}

#[test]
fn provenance_records_dialect_and_matrix_source() {
    use kira_scio::{H5adSource, MatrixKind};
    let md = Reader::new(fixture("csr")).read_metadata().unwrap();
    assert_eq!(md.provenance.dialect, "anndata-0.1.0");
    assert_eq!(md.provenance.matrix_source.as_deref(), Some("X"));
    assert_eq!(md.provenance.matrix_kind, MatrixKind::Unknown);
    assert_eq!(md.provenance.source_path, fixture("csr"));
    let md = Reader::with_options(
        fixture("raw_layer"),
        ReaderOptions {
            strict: true,
            h5ad_source: H5adSource::Layer("counts".to_string()),
            ..Default::default()
        },
    )
    .read_metadata()
    .unwrap();
    assert_eq!(
        md.provenance.matrix_source.as_deref(),
        Some("layers/counts")
    );
}

#[test]
fn csr_duplicate_sum_overflow_is_reported() {
    let dir = common::temp_dir("csr_overflow");
    let path = dir.join("overflow.h5ad");
    std::fs::copy(fixture("messy"), &path).unwrap();
    {
        let file = hdf5::File::open_rw(&path).unwrap();
        file.dataset("X/data")
            .unwrap()
            .write_raw(&[1.0_f32, f32::MAX, 0.0, f32::MAX, 3.0])
            .unwrap();
    }

    let err = Reader::new(&path).read_matrix().unwrap_err();
    assert_eq!(err.code, ErrorCode::ValidationError);
    assert_eq!(err.path.as_deref(), Some(path.as_path()));

    let data = Reader::with_options(&path, lenient()).read_all().unwrap();
    assert_eq!(data.matrix.col_ptr(), [0, 1, 2]);
    assert_eq!(data.matrix.row_idx(), [2, 1]);
    assert_eq!(data.matrix.values(), [1.0, 3.0]);
    assert_eq!(data.metadata.report.dropped_non_finite_sums, 1);
}

#[test]
fn sparse_orientations_keep_duplicate_order_and_repair_counts() {
    let dir = common::temp_dir("sparse_orientation_repairs");
    let large = 16_777_216.0_f32;
    // Both files describe the same matrix, including a cancelled coordinate
    // and a sum whose value depends on the order of its duplicate records.
    for (layout, ptr, indices, values) in [
        (
            "csr",
            [0, 5, 9, 9],
            [2, 1, 7, 2, 0, 0, 2, 0, 0],
            [9.0, 0.0, f32::NAN, -9.0, f32::NAN, large, 4.0, -large, 1.0],
        ),
        (
            "csc",
            [0, 4, 6, 9],
            [1, 0, 1, 1, 0, 5, 0, 1, 0],
            [large, f32::NAN, -large, 1.0, 0.0, f32::NAN, 9.0, 4.0, -9.0],
        ),
    ] {
        let path = dir.join(format!("{layout}.h5ad"));
        std::fs::copy(fixture(layout), &path).unwrap();
        {
            let file = hdf5::File::open_rw(&path).unwrap();
            let group = file.group("X").unwrap();
            for name in ["indptr", "indices", "data"] {
                group.unlink(name).unwrap();
            }
            let ptr = if layout == "csr" { &ptr[..3] } else { &ptr[..] };
            group
                .new_dataset_builder()
                .with_data(ptr)
                .create("indptr")
                .unwrap();
            group
                .new_dataset_builder()
                .with_data(&indices)
                .create("indices")
                .unwrap();
            group
                .new_dataset_builder()
                .with_data(&values)
                .create("data")
                .unwrap();
        }
        let data = Reader::with_options(&path, lenient()).read_all().unwrap();
        assert_eq!(data.matrix.col_ptr(), [0, 0, 2], "{layout}");
        assert_eq!(data.matrix.row_idx(), [0, 2], "{layout}");
        assert_eq!(data.matrix.values(), [1.0, 4.0], "{layout}");
        assert_eq!(data.metadata.marginals.cell_total_counts, [0.0, 5.0]);
        assert_eq!(data.metadata.marginals.gene_total_counts, [1.0, 0.0, 4.0]);
        let report = &data.metadata.report;
        assert_eq!(report.merged_duplicates, 3, "{layout}");
        assert_eq!(report.dropped_out_of_range, 1, "{layout}");
        assert_eq!(report.dropped_non_finite, 1, "{layout}");
        assert_eq!(report.explicit_zeros, 1, "{layout}");
        assert_eq!(report.dropped_non_finite_sums, 0, "{layout}");
        assert!(!report.is_lossless(), "{layout}");
        data.matrix.validate().unwrap();
    }
}

#[test]
fn sparse_input_errors_take_precedence_over_duplicate_sum_overflow() {
    let dir = common::temp_dir("csr_error_precedence");
    let path = dir.join("invalid.h5ad");
    std::fs::copy(fixture("messy"), &path).unwrap();
    {
        let file = hdf5::File::open_rw(&path).unwrap();
        file.dataset("X/data")
            .unwrap()
            .write_raw(&[1.0_f32, f32::MAX, 0.0, f32::MAX, f32::NAN])
            .unwrap();
    }
    let err = Reader::new(&path).read_matrix().unwrap_err();
    assert_eq!(err.code, ErrorCode::ValidationError);
    assert!(err.message.contains("X/data[4]"), "{err}");
}

#[test]
fn h5ad_label_count_mismatches_follow_strictness() {
    use hdf5::types::FixedAscii;
    let dir = common::temp_dir("h5ad_label_lengths");
    let path = dir.join("labels.h5ad");
    std::fs::copy(fixture("feature_types"), &path).unwrap();
    {
        let file = hdf5::File::open_rw(&path).unwrap();
        for (name, labels) in [
            ("obs/_index", &["CELL1", "CELL2", "EXTRA"][..]),
            ("var/_index", &["ENSG1", "ENSG2"][..]),
            ("var/gene_symbols", &["A"][..]),
        ] {
            if file.link_exists(name) {
                file.unlink(name).unwrap();
            }
            let labels: Vec<FixedAscii<16>> = labels
                .iter()
                .map(|s| FixedAscii::from_ascii(*s).unwrap())
                .collect();
            file.new_dataset_builder()
                .with_data(&labels)
                .create(name)
                .unwrap();
        }
    }
    assert_eq!(
        Reader::new(&path).read_all().unwrap_err().code,
        ErrorCode::DimensionMismatch
    );

    let data = Reader::with_options(&path, lenient()).read_all().unwrap();
    assert_eq!(data.metadata.barcodes, ["CELL1", "CELL2"]);
    assert_eq!(data.metadata.gene_ids, ["ENSG1", "ENSG2", "gene_00000003"]);
    assert_eq!(data.metadata.gene_symbols, ["A", "ENSG2", "gene_00000003"]);
    assert_eq!(data.matrix.values(), [5.0, 9000.0, 3.0, 8000.0]);
    assert!(data.metadata.feature_types.is_some());
    let report = &data.metadata.report;
    use kira_scio::CountMismatch;
    assert_eq!(
        report.relabeled_barcodes,
        Some(CountMismatch {
            expected: 2,
            found: 3
        })
    );
    assert_eq!(
        report.relabeled_genes,
        Some(CountMismatch {
            expected: 3,
            found: 2
        })
    );
    assert_eq!(
        report.relabeled_gene_symbols,
        Some(CountMismatch {
            expected: 3,
            found: 1
        })
    );
    assert!(!report.is_lossless());

    let filtered = Reader::with_options(
        &path,
        ReaderOptions {
            feature_types: kira_scio::FeatureTypeFilter::GeneExpression,
            ..lenient()
        },
    );
    assert_eq!(filtered.read_shape().unwrap(), (2, 2));
    let data = filtered.read_all().unwrap();
    assert_eq!(data.matrix.values(), [5.0, 3.0]);
    assert_eq!(data.metadata.report.excluded_features, 1);
    assert!(!data.metadata.report.feature_type_filter_skipped);
}

#[test]
fn h5ad_rejects_invalid_feature_types_in_strict_shape_and_full_reads() {
    let dir = common::temp_dir("h5ad_invalid_feature_types");
    let path = dir.join("types.h5ad");
    std::fs::copy(fixture("feature_types"), &path).unwrap();
    {
        let file = hdf5::File::open_rw(&path).unwrap();
        file.unlink("var/feature_types").unwrap();
        file.new_dataset_builder()
            .with_data(&[1_i32, 2, 3])
            .create("var/feature_types")
            .unwrap();
    }
    let strict = Reader::new(&path);
    assert!(strict.read_shape().is_err());
    assert!(strict.read_all().is_err());
    let lenient = Reader::with_options(
        &path,
        ReaderOptions {
            feature_types: kira_scio::FeatureTypeFilter::GeneExpression,
            ..lenient()
        },
    );
    assert_eq!(lenient.read_shape().unwrap(), (2, 3));
    let data = lenient.read_all().unwrap();
    assert_eq!(data.matrix.n_genes(), 3);
    assert_eq!(data.metadata.feature_types, None);
    let report = &data.metadata.report;
    assert!(report.feature_type_filter_skipped);
    assert!(
        report
            .invalid_feature_types
            .as_deref()
            .unwrap()
            .contains("expected a string dataset")
    );
    assert_eq!(report.excluded_features, 0);
    assert!(!report.is_lossless());
    assert!(!report.is_clean());

    let report = Reader::with_options(&path, ReaderOptions::lenient())
        .read_metadata()
        .unwrap()
        .report;
    assert!(report.invalid_feature_types.is_some());
    assert!(!report.feature_type_filter_skipped);
}

#[test]
fn h5ad_raw_symbol_mismatch_is_isolated_to_the_selected_matrix() {
    use hdf5::types::FixedAscii;
    use kira_scio::{CountMismatch, H5adSource};
    let dir = common::temp_dir("h5ad_raw_symbol_count");
    let path = dir.join("raw.h5ad");
    std::fs::copy(fixture("raw_layer"), &path).unwrap();
    {
        let file = hdf5::File::open_rw(&path).unwrap();
        let column = "raw/var/gene_symbols";
        file.unlink(column).unwrap();
        let symbols =
            ["RAW_A", "RAW_B", "RAW_C", "EXTRA"].map(|s| FixedAscii::<16>::from_ascii(s).unwrap());
        file.new_dataset_builder()
            .with_data(&symbols)
            .create(column)
            .unwrap();
    }

    let main = Reader::new(&path).read_metadata().unwrap();
    assert_eq!(main.gene_symbols, ["A", "B", "C"]);
    assert_eq!(main.report.relabeled_gene_symbols, None);

    let options = ReaderOptions {
        h5ad_source: H5adSource::RawX,
        strict: true,
        ..ReaderOptions::default()
    };
    let strict = Reader::with_options(&path, options.clone());
    let err = strict.read_all().unwrap_err();
    assert_eq!(err.code, ErrorCode::DimensionMismatch);
    assert!(err.message.contains("gene symbol"), "{err}");

    let lenient = Reader::with_options(
        &path,
        ReaderOptions {
            strict: false,
            ..options
        },
    );
    let data = lenient.read_all().unwrap();
    assert_eq!(data.metadata.gene_symbols, ["RAW_A", "RAW_B", "RAW_C"]);
    assert_eq!(data.metadata.report.relabeled_genes, None);
    assert_eq!(
        data.metadata.report.relabeled_gene_symbols,
        Some(CountMismatch {
            expected: 3,
            found: 4
        })
    );
    assert_eq!(data.matrix.values(), [5.0, 1.0, 3.0]);
}

#[test]
fn metadata_observes_changes_to_external_hdf5_data() {
    let dir = common::temp_dir("h5ad_external_cache");
    let path = dir.join("input.h5ad");
    let donor = dir.join("donor.h5ad");
    std::fs::copy(fixture("csr"), &path).unwrap();
    std::fs::copy(fixture("csr"), &donor).unwrap();
    {
        let file = hdf5::File::open_rw(&path).unwrap();
        file.unlink("X").unwrap();
        file.link_external(donor.to_str().unwrap(), "/X", "X")
            .unwrap();
    }
    let reader = Reader::new(&path);
    assert_eq!(reader.read_metadata().unwrap().stats.total_counts, 9.0);
    {
        let file = hdf5::File::open_rw(&donor).unwrap();
        file.dataset("X/data")
            .unwrap()
            .write_raw(&[10.0_f32, 1.0, 3.0])
            .unwrap();
    }
    assert_eq!(reader.read_matrix().unwrap().values(), [10.0, 1.0, 3.0]);
    let metadata = reader.read_metadata().unwrap();
    assert_eq!(metadata.stats.total_counts, 14.0);
    assert_eq!(metadata.marginals.cell_total_counts, [11.0, 3.0]);
}

fn dense_file(path: &std::path::Path, cells: usize, genes: usize) -> hdf5::File {
    use hdf5::types::VarLenUnicode;

    let file = hdf5::File::create(path).unwrap();
    for (group, len, prefix) in [("obs", cells, "C"), ("var", genes, "G")] {
        let labels: Vec<VarLenUnicode> = (0..len)
            .map(|i| format!("{prefix}{i}").parse().unwrap())
            .collect();
        file.create_group(group)
            .unwrap()
            .new_dataset_builder()
            .with_data(&labels)
            .create("_index")
            .unwrap();
    }
    file
}

#[test]
fn dense_h5ad_streams_cell_blocks_within_the_read_budget() {
    use kira_scio::ReadLimits;

    let dir = common::temp_dir("dense_block_budget");
    let path = dir.join("blocks.h5ad");
    let (cells, genes) = (5, 20);
    {
        let file = dense_file(&path, cells, genes);
        let mut values = vec![0.0_f64; cells * genes];
        for (cell, gene, value) in [
            (1, 0, 2.0),
            (1, 19, -3.0),
            (2, 4, f64::NAN),
            (2, 11, 4.0),
            (3, 1, f64::INFINITY),
            (3, 19, 5.0),
            (4, 0, -0.0),
            (4, 3, 6.0),
        ] {
            values[cell * genes + gene] = value;
        }
        file.new_dataset::<f64>()
            .shape((cells, genes))
            .chunk((2, 5))
            .create("X")
            .unwrap()
            .write_raw(&values)
            .unwrap();
    }

    // Two converted f32 rows fit, while the full matrix exceeds the limit.
    let limits = ReadLimits {
        max_hdf5_dataset_bytes: 192,
        ..ReadLimits::default()
    };
    let reader = Reader::new(&path).with_limits(limits);
    assert_eq!(reader.read_shape().unwrap(), (5, 20));
    let err = reader.read_matrix().unwrap_err();
    assert_eq!(err.code, ErrorCode::ValidationError);
    assert!(err.message.contains("(2, 4)"), "{err}");

    let data = Reader::with_options(&path, lenient())
        .with_limits(limits)
        .read_all()
        .unwrap();
    assert_eq!(data.matrix.col_ptr(), [0, 0, 2, 3, 4, 5]);
    assert_eq!(data.matrix.row_idx(), [0, 19, 11, 19, 3]);
    assert_eq!(data.matrix.values(), [2.0, -3.0, 4.0, 5.0, 6.0]);
    assert_eq!(
        data.metadata.marginals.cell_total_counts,
        [0.0, -1.0, 4.0, 5.0, 6.0]
    );
    assert_eq!(data.metadata.report.dropped_non_finite, 2);
    assert_eq!(data.metadata.report.explicit_zeros, 0);
    assert_eq!(data.metadata.report.merged_duplicates, 0);
}

#[test]
fn dense_h5ad_preserves_empty_axes() {
    let dir = common::temp_dir("dense_empty_axes");
    for (cells, genes) in [(0, 3), (3, 0), (0, 0)] {
        let path = dir.join(format!("empty_{cells}_{genes}.h5ad"));
        {
            let file = dense_file(&path, cells, genes);
            file.new_dataset::<f32>()
                .shape((cells, genes))
                .create("X")
                .unwrap();
        }
        let data = Reader::new(&path).read_all().unwrap();
        assert_eq!(
            (data.matrix.n_cells(), data.matrix.n_genes()),
            (cells, genes)
        );
        assert_eq!(data.matrix.col_ptr(), vec![0; cells + 1]);
        assert!(data.matrix.row_idx().is_empty());
        assert!(data.matrix.values().is_empty());
        assert!(data.metadata.report.is_clean());
    }
}

#[test]
fn scanpy_index_is_distinct_from_gene_ids() {
    use hdf5::types::FixedAscii;
    let dir = common::temp_dir("scanpy_names");
    let path = dir.join("scanpy.h5ad");
    std::fs::copy(fixture("csr"), &path).unwrap();
    {
        let f = hdf5::File::open_rw(&path).unwrap();
        f.unlink("var/gene_symbols").unwrap();
        let ids = ["001", "002", "003"].map(|s| FixedAscii::<8>::from_ascii(s).unwrap());
        f.new_dataset_builder()
            .with_data(&ids)
            .create("var/gene_ids")
            .unwrap();
    }
    let r = Reader::new(&path);
    let md = r.read_metadata().unwrap();
    assert_eq!(md.gene_ids, ["001", "002", "003"]);
    assert_eq!(md.gene_symbols, ["ENSG1", "ENSG2", "ENSG3"]);
    assert_eq!(md.var_index.unwrap(), md.gene_symbols);
    assert_eq!(md.provenance.gene_id_column.as_deref(), Some("gene_ids"));
    let overrides = kira_scio::GeneColumns {
        id: Some("_index".into()),
        symbol: Some("gene_ids".into()),
    };
    let md = r.with_gene_columns(overrides).read_metadata().unwrap();
    assert_eq!(md.gene_symbols, ["001", "002", "003"]);
    assert_eq!(md.gene_ids, ["ENSG1", "ENSG2", "ENSG3"]);
}

#[test]
fn aligned_count_layers_share_the_same_axes() {
    use kira_scio::H5adSource;
    let layers = Reader::new(fixture("raw_layer"))
        .read_layers::<u64>(&[H5adSource::RawX, H5adSource::Layer("counts".into())])
        .unwrap();
    assert_eq!(layers[0].matrix.values(), layers[1].matrix.values());
}

#[test]
fn layers_with_reordered_identifiers_are_rejected() {
    use hdf5::types::FixedAscii;
    use kira_scio::H5adSource;
    let dir = common::temp_dir("reordered_raw");
    let path = dir.join("raw.h5ad");
    std::fs::copy(fixture("raw_layer"), &path).unwrap();
    {
        let f = hdf5::File::open_rw(&path).unwrap();
        let ids = ["ENSG3", "ENSG2", "ENSG1"].map(|s| FixedAscii::<8>::from_ascii(s).unwrap());
        f.new_dataset_builder()
            .with_data(&ids)
            .create("raw/var/gene_ids")
            .unwrap();
    }
    let e = Reader::new(&path)
        .read_layers::<f64>(&[H5adSource::X, H5adSource::RawX])
        .unwrap_err();
    assert_eq!(e.code, ErrorCode::DimensionMismatch);
}
