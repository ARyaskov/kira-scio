use kira_scio::{ErrorCode, Marginals, SoaCscMatrix};

#[test]
fn imports_canonical_arrays_and_exposes_the_original_storage() {
    let col_ptr = vec![0, 2, 2, 3];
    let row_idx = vec![0, 3, 1];
    let values = vec![2.0, -1.5, 7.0];
    let pointers = (col_ptr.as_ptr(), row_idx.as_ptr(), values.as_ptr());

    let matrix = SoaCscMatrix::<f32>::try_from_csc(3, 4, col_ptr, row_idx, values).unwrap();
    assert_eq!((matrix.n_cells(), matrix.n_genes()), (3, 4));
    assert_eq!(matrix.col_ptr(), [0, 2, 2, 3]);
    assert_eq!(matrix.row_idx(), [0, 3, 1]);
    assert_eq!(matrix.values(), [2.0, -1.5, 7.0]);
    assert_eq!(
        (
            matrix.col_ptr().as_ptr(),
            matrix.row_idx().as_ptr(),
            matrix.values().as_ptr(),
        ),
        pointers
    );
    assert_eq!(
        Marginals::from_matrix(&matrix).cell_total_counts,
        [0.5, 0.0, 7.0]
    );

    let filtered = matrix.retain_genes(&[false, true, false, true]).unwrap();
    assert_eq!((filtered.n_cells(), filtered.n_genes()), (3, 2));
    assert_eq!(filtered.col_ptr(), [0, 1, 1, 2]);
    assert_eq!(filtered.row_idx(), [1, 0]);
    assert_eq!(filtered.values(), [-1.5, 7.0]);
    filtered.validate().unwrap();
}

#[test]
fn accepts_empty_axes_and_trailing_empty_columns() {
    for (cells, genes) in [(0, 0), (0, 3), (3, 0)] {
        let matrix =
            SoaCscMatrix::<f32>::try_from_csc(cells, genes, vec![0; cells + 1], vec![], vec![])
                .unwrap();
        assert_eq!((matrix.n_cells(), matrix.n_genes()), (cells, genes));
        assert_eq!(matrix.col_ptr(), vec![0; cells + 1]);
        assert!(matrix.row_idx().is_empty());
        assert!(matrix.values().is_empty());
    }

    let matrix =
        SoaCscMatrix::<f32>::try_from_csc(3, 1, vec![0, 1, 1, 1], vec![0], vec![9.0]).unwrap();
    assert_eq!(
        Marginals::from_matrix(&matrix).cell_total_counts,
        [9.0, 0.0, 0.0]
    );
}

#[test]
fn rejects_invalid_shapes_and_offsets() {
    for (cells, cols, rows, values) in [
        (usize::MAX, vec![0], vec![], vec![]),
        (2, vec![0, 1], vec![0], vec![1.0]),
        (1, vec![1, 2], vec![0, 1], vec![1.0, 2.0]),
        (2, vec![0, 3, 2], vec![0, 1], vec![1.0, 2.0]),
        (1, vec![0, 3], vec![0, 1], vec![1.0, 2.0]),
        (1, vec![0, u64::MAX], vec![0], vec![1.0]),
        (1, vec![0, 1], vec![0], vec![]),
    ] {
        let error = SoaCscMatrix::<f32>::try_from_csc(cells, 2, cols, rows, values).unwrap_err();
        assert_eq!(error.code, ErrorCode::ValidationError);
    }
    if let Some(genes) = (u32::MAX as usize).checked_add(1) {
        let error =
            SoaCscMatrix::<f32>::try_from_csc(0, genes, vec![0], vec![], vec![]).unwrap_err();
        assert_eq!(error.code, ErrorCode::ValidationError);
    }
}

#[test]
fn rejects_noncanonical_rows_and_values() {
    for (rows, values) in [
        (vec![0, 2], vec![1.0, 2.0]),
        (vec![1, 0], vec![1.0, 2.0]),
        (vec![0, 0], vec![1.0, 2.0]),
        (vec![0, 1], vec![1.0, 0.0]),
        (vec![0, 1], vec![1.0, -0.0]),
        (vec![0, 1], vec![1.0, f32::NAN]),
        (vec![0, 1], vec![1.0, f32::INFINITY]),
        (vec![0, 1], vec![1.0, f32::NEG_INFINITY]),
    ] {
        let error = SoaCscMatrix::<f32>::try_from_csc(1, 2, vec![0, 2], rows, values).unwrap_err();
        assert_eq!(error.code, ErrorCode::ValidationError);
    }
}

#[test]
fn transfer_keeps_typed_buffer_identity() {
    let m =
        kira_scio::SoaCscMatrix::try_from_csc(1, 2, vec![0, 1], vec![1], vec![u64::MAX]).unwrap();
    let ptrs = (
        m.col_ptr().as_ptr(),
        m.row_idx().as_ptr(),
        m.values().as_ptr(),
    );
    let (p, r, v) = m.into_parts();
    assert_eq!(ptrs, (p.as_ptr(), r.as_ptr(), v.as_ptr()));
    assert_eq!(v, [u64::MAX]);
}
