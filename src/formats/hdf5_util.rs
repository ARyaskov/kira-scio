//! Helpers shared by the HDF5-based readers (`h5ad`, 10x `.h5`): string
//! datasets in every encoding HDF5 writers use, scalar string attributes,
//! and conversion of compressed-sparse arrays into the canonical CSC matrix
//! under the crate's strict/lenient rules.

use std::path::Path;

#[cfg(feature = "h5ad")]
use hdf5::Location;
use hdf5::types::{FixedAscii, FixedUnicode, TypeDescriptor, VarLenAscii, VarLenUnicode};
use hdf5::{Dataset, Group};

use crate::error::{ErrorCode, ScioError, ScioResult};
use crate::limits::{ReadLimits, check_limit, limit_error};
use crate::model::{IngestReport, SoaCscMatrix, recover_non_finite_sum};

pub(crate) fn parse_err(msg: impl Into<String>, source: &Path) -> ScioError {
    ScioError::new(ErrorCode::ParseError, msg).with_path(source.to_path_buf())
}

pub(crate) fn hdf5_err(e: hdf5::Error, source: &Path) -> ScioError {
    parse_err(e.to_string(), source)
}

pub(crate) fn matrix_dimensions(
    shape: &[i64],
    cells_first: bool,
    limits: ReadLimits,
    source: &Path,
) -> ScioResult<(usize, usize)> {
    let [a, b] = *shape else {
        return Err(parse_err(
            "matrix shape must contain two dimensions",
            source,
        ));
    };
    if a < 0 || b < 0 {
        return Err(parse_err("matrix dimensions must be nonnegative", source));
    }
    let convert = |dim| {
        usize::try_from(dim).map_err(|_| limit_error("matrix axis length", usize::MAX, source))
    };
    let (a, b) = (convert(a)?, convert(b)?);
    let (cells, genes) = if cells_first { (a, b) } else { (b, a) };
    limits.check_shape(cells, genes, source)?;
    Ok((cells, genes))
}

pub(crate) fn vector_len(ds: &Dataset, source: &Path) -> ScioResult<usize> {
    let shape = ds.space().map_err(|e| hdf5_err(e, source))?.shape();
    match shape.as_slice() {
        [len] => Ok(*len),
        _ => Err(parse_err(
            format!("{} must be one-dimensional", ds.name()),
            source,
        )),
    }
}

pub(crate) fn check_read_buffer(
    count: usize,
    item_bytes: usize,
    limits: ReadLimits,
    source: &Path,
) -> ScioResult<()> {
    let max = limits.max_hdf5_dataset_bytes.min(isize::MAX as usize);
    if count.checked_mul(item_bytes).is_none_or(|n| n > max) {
        return Err(limit_error("HDF5 read buffer size", max, source));
    }
    Ok(())
}

pub(crate) fn read_label_vector<T: hdf5::H5Type>(
    ds: &Dataset,
    source: &Path,
    limits: ReadLimits,
) -> ScioResult<Vec<T>> {
    let len = vector_len(ds, source)?;
    check_limit(len, limits.max_axis_len, "HDF5 label vector length", source)?;
    check_read_buffer(len, size_of::<T>(), limits, source)?;
    ds.read_raw().map_err(|e| hdf5_err(e, source))
}

/// Reads a string dataset regardless of whether it is stored as
/// variable-length or fixed-length, ASCII or UTF-8.
pub(crate) fn read_string_dataset(
    ds: &Dataset,
    source: &Path,
    limits: ReadLimits,
) -> ScioResult<Vec<String>> {
    fn strings<T: hdf5::H5Type>(
        ds: &Dataset,
        source: &Path,
        limits: ReadLimits,
        as_str: impl Fn(&T) -> &str,
    ) -> ScioResult<Vec<String>> {
        let raw = read_label_vector::<T>(ds, source, limits)?;
        let mut bytes = 0usize;
        let mut out = Vec::with_capacity(raw.len());
        for value in &raw {
            let label = as_str(value);
            bytes = bytes.saturating_add(label.len());
            check_limit(
                bytes,
                limits.max_hdf5_dataset_bytes,
                "HDF5 decoded label bytes",
                source,
            )?;
            out.push(label.to_owned());
        }
        Ok(out)
    }
    let desc = ds
        .dtype()
        .and_then(|t| t.to_descriptor())
        .map_err(|e| hdf5_err(e, source))?;
    macro_rules! fixed {
        ($ty:ident, $n:expr) => {{
            // HDF5 converts between fixed-length string widths; pick the
            // smallest bucket that fits so buffers stay small.
            match $n {
                0..=32 => strings::<$ty<32>>(ds, source, limits, |s| s.as_str()),
                33..=128 => strings::<$ty<128>>(ds, source, limits, |s| s.as_str()),
                129..=512 => strings::<$ty<512>>(ds, source, limits, |s| s.as_str()),
                513..=2048 => strings::<$ty<2048>>(ds, source, limits, |s| s.as_str()),
                n => {
                    return Err(parse_err(
                        format!(
                            "fixed-length string width {n} exceeds the supported maximum of 2048"
                        ),
                        source,
                    ));
                }
            }
        }};
    }
    match desc {
        TypeDescriptor::VarLenUnicode => {
            strings::<VarLenUnicode>(ds, source, limits, |s| s.as_str())
        }
        TypeDescriptor::VarLenAscii => strings::<VarLenAscii>(ds, source, limits, |s| s.as_str()),
        TypeDescriptor::FixedAscii(n) => fixed!(FixedAscii, n),
        TypeDescriptor::FixedUnicode(n) => fixed!(FixedUnicode, n),
        other => Err(parse_err(
            format!("expected a string dataset, found {other}"),
            source,
        )),
    }
}

/// Reads a scalar string attribute (variable- or fixed-length). `None` when
/// the attribute is absent or not a string.
#[cfg(feature = "h5ad")]
pub(crate) fn read_attr_string(
    loc: &Location,
    name: &str,
    source: &Path,
) -> ScioResult<Option<String>> {
    let Ok(attr) = loc.attr(name) else {
        return Ok(None);
    };
    let desc = attr
        .dtype()
        .and_then(|t| t.to_descriptor())
        .map_err(|e| hdf5_err(e, source))?;
    let value: hdf5::Result<String> = match desc {
        TypeDescriptor::VarLenUnicode => attr
            .read_scalar::<VarLenUnicode>()
            .map(|s| s.as_str().to_string()),
        TypeDescriptor::VarLenAscii => attr
            .read_scalar::<VarLenAscii>()
            .map(|s| s.as_str().to_string()),
        TypeDescriptor::FixedAscii(n) if n <= 512 => attr
            .read_scalar::<FixedAscii<512>>()
            .map(|s| s.as_str().to_string()),
        TypeDescriptor::FixedUnicode(n) if n <= 512 => attr
            .read_scalar::<FixedUnicode<512>>()
            .map(|s| s.as_str().to_string()),
        _ => return Ok(None),
    };
    value.map(Some).map_err(|e| hdf5_err(e, source))
}

/// h5py stores booleans as an int8-backed enum; fall back to raw int8 when
/// the enum conversion is unavailable.
#[cfg(feature = "h5ad")]
pub(crate) fn read_bool_dataset(
    ds: &Dataset,
    source: &Path,
    limits: ReadLimits,
) -> ScioResult<Vec<bool>> {
    match read_label_vector::<bool>(ds, source, limits) {
        Ok(values) => Ok(values),
        Err(e) if e.code == ErrorCode::ResourceLimit => Err(e),
        Err(_) => read_label_vector::<i8>(ds, source, limits)
            .map(|values| values.into_iter().map(|value| value != 0).collect()),
    }
}

/// Which axis `indptr` runs over in a compressed-sparse group.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum MajorAxis {
    /// One `indptr` slot per cell; `indices` are gene indices. AnnData
    /// `csr_matrix` (cells x genes) and 10x `.h5` (features x barcodes, CSC).
    Cells,
    /// One `indptr` slot per gene; `indices` are cell indices. AnnData
    /// `csc_matrix`.
    #[cfg(feature = "h5ad")]
    Genes,
}

/// Builds the canonical CSC matrix from a group holding `indptr`, `indices`
/// and `data` datasets (AnnData sparse `X`, 10x `matrix`). `label` names the
/// group in messages, e.g. `/X`.
///
/// Structural inconsistency between the three arrays is always a
/// `ParseError`. Out-of-range indices and non-finite values follow the
/// strict/lenient rules and are counted in `report`; explicit zeros and
/// duplicate coordinates are normalized and counted in both modes.
#[allow(clippy::too_many_arguments)]
pub(crate) fn compressed_to_csc(
    group: &Group,
    label: &str,
    major_axis: MajorAxis,
    n_cells: usize,
    n_genes: usize,
    strict: bool,
    source: &Path,
    report: &mut IngestReport,
    limits: ReadLimits,
) -> ScioResult<SoaCscMatrix> {
    limits.check_shape(n_cells, n_genes, source)?;
    let (major, minor) = match major_axis {
        MajorAxis::Cells => (n_cells, n_genes),
        #[cfg(feature = "h5ad")]
        MajorAxis::Genes => (n_genes, n_cells),
    };
    let dataset = |name| {
        group
            .dataset(name)
            .map_err(|_| parse_err(format!("missing {label}/{name}"), source))
    };
    let pointers = dataset("indptr")?;
    let index_dataset = dataset("indices")?;
    let data_dataset = dataset("data")?;
    let pointer_count = vector_len(&pointers, source)?;
    let index_count = vector_len(&index_dataset, source)?;
    let data_count = vector_len(&data_dataset, source)?;
    if major.checked_add(1) != Some(pointer_count) {
        return Err(parse_err(
            format!(
                "{label}/indptr has {pointer_count} entries, expected one more than axis length {major}"
            ),
            source,
        ));
    }
    if index_count != data_count {
        return Err(parse_err(
            format!(
                "{label}/indices ({index_count}) and {label}/data ({data_count}) length mismatch"
            ),
            source,
        ));
    }
    limits.check_entries(data_count, source)?;
    check_read_buffer(pointer_count, size_of::<i64>(), limits, source)?;
    check_read_buffer(index_count, size_of::<i64>(), limits, source)?;
    check_read_buffer(data_count, size_of::<f32>(), limits, source)?;

    let indptr: Vec<i64> = pointers.read_raw().map_err(|e| hdf5_err(e, source))?;
    if indptr.first().copied() != Some(0) || indptr.windows(2).any(|w| w[0] > w[1]) {
        return Err(parse_err(
            format!("{label}/indptr must start at 0 and be non-decreasing"),
            source,
        ));
    }
    if usize::try_from(*indptr.last().unwrap_or(&0)).ok() != Some(index_count) {
        return Err(parse_err(
            format!("{label}/indptr tail does not match {label}/indices length"),
            source,
        ));
    }
    let indices: Vec<i64> = index_dataset.read_raw().map_err(|e| hdf5_err(e, source))?;
    if indices.iter().any(|&i| i < 0) {
        return Err(parse_err(
            format!("{label}/indices contains a negative index"),
            source,
        ));
    }

    let mut data: Vec<f32> = data_dataset.read_raw().map_err(|e| hdf5_err(e, source))?;
    // Validate in file order before reducing any coordinates, so a bad
    // input record retains precedence over a later canonicalization error.
    let mut kept = data.len();
    for (k, (&index, value)) in indices.iter().zip(&mut data).enumerate() {
        if index as u64 >= minor as u64 {
            if strict {
                return Err(ScioError::new(
                    ErrorCode::ValidationError,
                    format!(
                        "{label}/indices[{k}] = {index} is out of range for shape \
                         {n_cells}x{n_genes} (use strict=false to drop)"
                    ),
                )
                .with_path(source));
            }
            report.dropped_out_of_range += 1;
        } else if !value.is_finite() {
            if strict {
                return Err(ScioError::new(
                    ErrorCode::ValidationError,
                    format!("non-finite value in {label}/data[{k}] (use strict=false to drop)"),
                )
                .with_path(source));
            }
            report.dropped_non_finite += 1;
        } else if *value == 0.0 {
            report.explicit_zeros += 1;
        } else {
            continue;
        }
        *value = 0.0;
        kept -= 1;
    }

    let mut columns = match major_axis {
        MajorAxis::Cells => columns_from_cells(&indptr, &indices, data, kept),
        #[cfg(feature = "h5ad")]
        MajorAxis::Genes => {
            let columns = columns_from_genes(&indptr, &indices, &data, kept, n_cells);
            drop(data);
            columns
        }
    };
    drop(indices);

    canonicalize_columns(&mut columns, major_axis, strict, report)
        .map_err(|e| e.with_path(source))?;
    SoaCscMatrix::try_from_csc(
        n_cells,
        n_genes,
        columns.col_ptr,
        columns.row_idx,
        columns.values,
    )
    .map_err(|e| e.with_path(source))
}

// Scratch arrays may contain unordered or repeated indices until finalized.
struct CscBuffers {
    col_ptr: Vec<u64>,
    row_idx: Vec<u32>,
    values: Vec<f32>,
}

/// Cell-major input already has the output column layout. Reuse the data
/// allocation and shift surviving values left only if entries were dropped.
fn columns_from_cells(
    indptr: &[i64],
    indices: &[i64],
    mut values: Vec<f32>,
    kept: usize,
) -> CscBuffers {
    let mut row_idx = Vec::with_capacity(kept);
    let mut col_ptr = Vec::with_capacity(indptr.len());
    if kept == values.len() {
        row_idx.extend(indices.iter().map(|&index| index as u32));
        col_ptr.extend(indptr.iter().map(|&offset| offset as u64));
    } else {
        col_ptr.push(0);
        for offsets in indptr.windows(2) {
            for read in offsets[0] as usize..offsets[1] as usize {
                let value = values[read];
                if value != 0.0 {
                    values[row_idx.len()] = value;
                    row_idx.push(indices[read] as u32);
                }
            }
            col_ptr.push(row_idx.len() as u64);
        }
        values.truncate(kept);
        if kept < values.capacity() / 2 {
            values.shrink_to_fit();
        }
    }
    CscBuffers {
        col_ptr,
        row_idx,
        values,
    }
}

/// Count entries per destination column, then scatter in gene order.
/// This also preserves source order among duplicates of each coordinate.
#[cfg(feature = "h5ad")]
fn columns_from_genes(
    indptr: &[i64],
    indices: &[i64],
    data: &[f32],
    kept: usize,
    n_cells: usize,
) -> CscBuffers {
    let mut col_ptr = vec![0u64; n_cells + 1];
    for (&cell, &value) in indices.iter().zip(data) {
        if value != 0.0 {
            col_ptr[cell as usize + 1] += 1;
        }
    }
    for cell in 0..n_cells {
        col_ptr[cell + 1] += col_ptr[cell];
    }

    let mut next = col_ptr[..n_cells].to_vec();
    let mut row_idx = vec![0u32; kept];
    let mut values = vec![0.0; kept];
    for (gene, offsets) in indptr.windows(2).enumerate() {
        for read in offsets[0] as usize..offsets[1] as usize {
            let value = data[read];
            if value != 0.0 {
                let cursor = &mut next[indices[read] as usize];
                row_idx[*cursor as usize] = gene as u32;
                values[*cursor as usize] = value;
                *cursor += 1;
            }
        }
    }
    CscBuffers {
        col_ptr,
        row_idx,
        values,
    }
}

/// Finish the CSC in place: only unsorted cell-major columns need a stable
/// sort, and only repeated rows need the duplicate reduction.
fn canonicalize_columns(
    columns: &mut CscBuffers,
    major_axis: MajorAxis,
    strict: bool,
    report: &mut IngestReport,
) -> ScioResult<()> {
    let mut scratch = Vec::new();
    let mut start = 0;
    let mut write = 0;
    let n_cells = columns.col_ptr.len() - 1;
    for cell in 0..n_cells {
        let end = columns.col_ptr[cell + 1] as usize;
        columns.col_ptr[cell] = write as u64;
        let rows = &mut columns.row_idx[start..end];
        if rows.is_sorted_by(|a, b| a < b) {
            if write != start {
                columns.row_idx.copy_within(start..end, write);
                columns.values.copy_within(start..end, write);
            }
            write += end - start;
        } else {
            if major_axis == MajorAxis::Cells && !rows.is_sorted() {
                let values = &mut columns.values[start..end];
                scratch.clear();
                scratch.extend(rows.iter().copied().zip(values.iter().copied()));
                scratch.sort_by_key(|&(row, _)| row);
                for ((row, value), &(sorted_row, sorted_value)) in
                    rows.iter_mut().zip(values).zip(&scratch)
                {
                    *row = sorted_row;
                    *value = sorted_value;
                }
            }

            let mut read = start;
            while read < end {
                let gene = columns.row_idx[read];
                let first = read;
                let mut value = columns.values[read];
                read += 1;
                while read < end && columns.row_idx[read] == gene {
                    value += columns.values[read];
                    read += 1;
                }
                report.merged_duplicates += read - first - 1;
                if !value.is_finite() {
                    value = recover_non_finite_sum(
                        columns.values[first..read].iter().copied(),
                        cell,
                        gene,
                        strict,
                        report,
                    )?;
                }
                if value != 0.0 {
                    columns.row_idx[write] = gene;
                    columns.values[write] = value;
                    write += 1;
                }
            }
        }
        start = end;
    }
    columns.col_ptr[n_cells] = write as u64;
    columns.row_idx.truncate(write);
    columns.values.truncate(write);
    Ok(())
}
