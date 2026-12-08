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
use crate::model::{IngestReport, SoaCscMatrix};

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

    let data: Vec<f32> = data_dataset.read_raw().map_err(|e| hdf5_err(e, source))?;
    let mut triplets: Vec<(u32, u32, f32)> = Vec::with_capacity(data.len());
    for major_i in 0..major {
        let start = indptr[major_i] as usize;
        let end = indptr[major_i + 1] as usize;
        for k in start..end {
            let minor_i = indices[k] as u64;
            let val = data[k];
            if minor_i >= minor as u64 {
                if strict {
                    return Err(ScioError::new(
                        ErrorCode::ValidationError,
                        format!(
                            "{label}/indices[{k}] = {minor_i} is out of range for shape \
                             {n_cells}x{n_genes} (use strict=false to drop)"
                        ),
                    )
                    .with_path(source.to_path_buf()));
                }
                report.dropped_out_of_range += 1;
                continue;
            }
            if !val.is_finite() {
                if strict {
                    return Err(ScioError::new(
                        ErrorCode::ValidationError,
                        format!("non-finite value in {label}/data[{k}] (use strict=false to drop)"),
                    )
                    .with_path(source.to_path_buf()));
                }
                report.dropped_non_finite += 1;
                continue;
            }
            if val == 0.0 {
                report.explicit_zeros += 1;
                continue;
            }
            let minor_i = minor_i as usize;
            let (cell, gene) = match major_axis {
                MajorAxis::Cells => (major_i, minor_i),
                #[cfg(feature = "h5ad")]
                MajorAxis::Genes => (minor_i, major_i),
            };
            triplets.push((cell as u32, gene as u32, val));
        }
    }

    let matrix = SoaCscMatrix::from_triplets(n_cells, n_genes, triplets, strict, report)
        .map_err(|e| e.with_path(source))?;
    matrix.validate()?;
    Ok(matrix)
}
