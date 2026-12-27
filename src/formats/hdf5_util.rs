//! Shared HDF5 readers for dimensions, labels, and compressed sparse arrays.

use std::path::Path;

use hdf5::types::{FixedAscii, FixedUnicode, TypeDescriptor, VarLenAscii, VarLenUnicode};
use hdf5::{Dataset, Location};

use crate::error::{ErrorCode, ScioError, ScioResult};
use crate::limits::{ReadLimits, check_limit, limit_error};

pub(crate) fn parse_err(msg: impl Into<String>, source: &Path) -> ScioError {
    ScioError::new(ErrorCode::ParseError, msg).with_path(source.to_path_buf())
}

pub(crate) fn hdf5_err(e: hdf5::Error, source: &Path) -> ScioError {
    parse_err(e.to_string(), source)
}

#[cfg(any(feature = "h5ad", feature = "tenx-h5"))]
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

#[cfg(any(feature = "h5ad", feature = "tenx-h5"))]
mod sparse;
#[cfg(any(feature = "h5ad", feature = "tenx-h5"))]
pub(crate) use sparse::{MajorAxis, compressed_to_csc};
