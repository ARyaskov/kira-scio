//! Public reader coverage for HDF5 arrays larger than one input buffer.
#![cfg(any(feature = "h5ad", feature = "tenx-h5"))]

use std::path::Path;

use hdf5::{File, Group, H5Type, types::VarLenUnicode};
use kira_scio::{CanonicalData, ReadLimits, Reader};

mod common;

const CELLS: [&str; 4] = ["C0", "C1", "C2", "C3"];
const GENES: [&str; 3] = ["G0", "G1", "G2"];
const BUFFER_BYTES: usize = 32;

fn write<T: H5Type>(group: &Group, name: &str, values: &[T]) {
    group
        .new_dataset_builder()
        .with_data(values)
        .create(name)
        .unwrap();
}

fn write_labels(group: &Group, name: &str, labels: &[&str]) {
    let labels: Vec<VarLenUnicode> = labels.iter().map(|label| label.parse().unwrap()).collect();
    write(group, name, &labels);
}

fn limited(path: &Path) -> Reader {
    Reader::new(path).with_limits(ReadLimits {
        max_hdf5_dataset_bytes: BUFFER_BYTES,
        ..ReadLimits::default()
    })
}

fn check_sparse_result(data: &CanonicalData) {
    assert_eq!(data.metadata.barcodes, CELLS);
    assert_eq!(data.metadata.gene_ids, GENES);
    assert_eq!(data.matrix.col_ptr(), [0, 0, 3, 3, 5]);
    assert_eq!(data.matrix.row_idx(), [0, 1, 2, 1, 2]);
    assert_eq!(data.matrix.values(), [10.0, 3.0, 4.0, 7.0, 2.0]);
    assert_eq!(
        data.metadata.marginals.cell_total_counts,
        [0.0, 17.0, 0.0, 9.0]
    );
    assert_eq!(data.metadata.marginals.gene_total_counts, [10.0, 10.0, 6.0]);
    assert_eq!(data.metadata.report.merged_duplicates, 3);
    assert_eq!(data.metadata.report.explicit_zeros, 1);
    assert!(data.metadata.report.is_lossless());
}

#[cfg(feature = "h5ad")]
fn h5ad_matrix(path: &Path, layout: &str, cells: &[&str], genes: &[&str]) -> Group {
    let file = File::create(path).unwrap();
    write_labels(&file.create_group("obs").unwrap(), "_index", cells);
    write_labels(&file.create_group("var").unwrap(), "_index", genes);
    let group = file.create_group("X").unwrap();
    let encoding: VarLenUnicode = layout.parse().unwrap();
    group
        .new_attr::<VarLenUnicode>()
        .create("encoding-type")
        .unwrap()
        .write_scalar(&encoding)
        .unwrap();
    group
        .new_attr_builder()
        .with_data(&[cells.len() as i64, genes.len() as i64])
        .create("shape")
        .unwrap();
    group
}

#[cfg(feature = "h5ad")]
#[test]
fn h5ad_reads_blocks_and_merges_duplicates_in_both_layouts() {
    let dir = common::temp_dir("h5ad_sparse_blocks");
    let csr = dir.join("csr.h5ad");
    {
        let group = h5ad_matrix(&csr, "csr_matrix", &CELLS, &GENES);
        write(&group, "indptr", &[0_i64, 0, 7, 7, 9]);
        write(&group, "indices", &[2_i64, 0, 1, 0, 1, 0, 1, 2, 1]);
        write(
            &group,
            "data",
            &[4.0_f64, 2.0, 1.0, 3.0, 0.0, 5.0, 2.0, 2.0, 7.0],
        );
    }
    let csc = dir.join("csc.h5ad");
    {
        let group = h5ad_matrix(&csc, "csc_matrix", &CELLS, &GENES);
        write(&group, "indptr", &[0_u64, 3, 7, 9]);
        write(&group, "indices", &[1_u64, 1, 1, 1, 1, 1, 3, 1, 3]);
        write(
            &group,
            "data",
            &[2.0_f64, 3.0, 5.0, 1.0, 0.0, 2.0, 7.0, 4.0, 2.0],
        );
    }

    for path in [csr, csc] {
        assert_eq!(limited(&path).read_shape().unwrap(), (4, 3));
        check_sparse_result(&limited(&path).read_all().unwrap());
    }
}

#[cfg(feature = "h5ad")]
#[test]
fn h5ad_sparse_blocks_validate_pointer_order_across_boundaries() {
    let dir = common::temp_dir("h5ad_pointer_blocks");
    let path = dir.join("matrix.h5ad");
    {
        let group = h5ad_matrix(&path, "csr_matrix", &CELLS, &GENES);
        write(&group, "indptr", &[0_i64, 0, 3, 5, 4]);
        write(&group, "indices", &[0_i32, 1, 2, 1, 2]);
        write(&group, "data", &[1.0_f64; 5]);
    }
    let error = limited(&path).read_matrix().unwrap_err();
    assert_eq!(error.code, kira_scio::ErrorCode::ParseError);
    assert!(
        error
            .message
            .contains("indptr must start at 0 and be non-decreasing")
    );
}

#[cfg(feature = "h5ad")]
#[test]
fn h5ad_sparse_blocks_prioritize_structural_errors_in_later_blocks() {
    let dir = common::temp_dir("h5ad_sparse_block_error_order");
    let path = dir.join("matrix.h5ad");
    {
        let group = h5ad_matrix(&path, "csr_matrix", &CELLS, &GENES);
        write(&group, "indptr", &[0_i64, 0, 7, 7, 9]);
        write(&group, "indices", &[0_i64, 1, 2, 0, 1, 2, 0, 0, -1]);
        write(
            &group,
            "data",
            &[f64::NAN, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0],
        );
    }
    let error = limited(&path).read_matrix().unwrap_err();
    assert_eq!(error.code, kira_scio::ErrorCode::ParseError);
    assert!(error.message.contains("indices contains a negative index"));
}

#[cfg(feature = "h5ad")]
#[test]
fn h5ad_sparse_blocks_support_empty_axes_in_both_layouts() {
    let dir = common::temp_dir("h5ad_sparse_empty_axes");
    for layout in ["csr_matrix", "csc_matrix"] {
        for (cells, genes) in [(&CELLS[..], &[][..]), (&[][..], &GENES[..])] {
            let path = dir.join(format!("{layout}_{}.h5ad", cells.len()));
            {
                let group = h5ad_matrix(&path, layout, cells, genes);
                let major = if layout == "csr_matrix" {
                    cells.len()
                } else {
                    genes.len()
                };
                write(&group, "indptr", &vec![0_i64; major + 1]);
                write::<i64>(&group, "indices", &[]);
                write::<f64>(&group, "data", &[]);
            }
            let matrix = limited(&path).read_matrix().unwrap();
            assert_eq!(matrix.col_ptr(), vec![0; cells.len() + 1]);
            assert!(matrix.row_idx().is_empty());
            assert!(matrix.values().is_empty());
        }
    }
}

#[cfg(feature = "tenx-h5")]
#[test]
fn cell_ranger_h5_reads_numeric_arrays_in_blocks() {
    let dir = common::temp_dir("tenx_h5_sparse_blocks");
    let path = dir.join("matrix.h5");
    {
        let file = File::create(&path).unwrap();
        let group = file.create_group("matrix").unwrap();
        let features = group.create_group("features").unwrap();
        write_labels(&features, "id", &GENES);
        write_labels(&group, "barcodes", &CELLS);
        write(&group, "shape", &[3_u64, 4]);
        write(&group, "indptr", &[0_u32, 0, 7, 7, 9]);
        write(&group, "indices", &[2_u32, 0, 1, 0, 1, 0, 1, 2, 1]);
        write(&group, "data", &[4_u32, 2, 1, 3, 0, 5, 2, 2, 7]);
    }
    check_sparse_result(&limited(&path).read_all().unwrap());
}
