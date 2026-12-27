//! Helpers shared by the HDF5-based readers (`h5ad`, 10x `.h5`): string
//! datasets in every encoding HDF5 writers use, scalar string attributes,
//! and conversion of compressed-sparse arrays into the canonical CSC matrix
//! under the crate's strict/lenient rules.

use std::{ops::Range, path::Path};

#[cfg(feature = "h5ad")]
use hdf5::Location;
use hdf5::types::{FixedAscii, FixedUnicode, IntSize, TypeDescriptor, VarLenAscii, VarLenUnicode};
use hdf5::{Dataset, Group};

use crate::error::{ErrorCode, ScioError, ScioResult};
use crate::limits::{ReadLimits, check_limit, limit_error};
use crate::model::{IngestReport, SoaCscMatrix};
use crate::numeric::{Scalar, read_block};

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
pub(crate) fn compressed_to_csc<T: Scalar>(
    group: &Group,
    label: &str,
    major_axis: MajorAxis,
    n_cells: usize,
    n_genes: usize,
    strict: bool,
    source: &Path,
    report: &mut IngestReport,
    limits: ReadLimits,
) -> ScioResult<SoaCscMatrix<T>> {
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
    let pointers = IntegerDataset::new(pointers, source)?;
    let indptr = read_pointers(&pointers, pointer_count, index_count, label, source, limits)?;
    let indices = IntegerDataset::new(index_dataset, source)?;
    let data_bytes = data_dataset
        .dtype()
        .map_err(|e| hdf5_err(e, source))?
        .size();
    // Numeric conversion can use a native value buffer alongside its output.
    let item_bytes = data_bytes
        .max(size_of::<T>())
        .max(size_of::<u64>())
        .max(indices.item_bytes());
    let block_len = if data_count == 0 {
        1
    } else {
        block_len(&data_dataset, item_bytes, limits, source)?
    };
    let entries = SparseEntries {
        indices,
        data: data_dataset,
        indptr: &indptr,
        len: data_count,
        minor,
        label,
        source,
        strict,
        block_len,
    };
    let mut columns = match major_axis {
        MajorAxis::Cells => columns_from_cells(&entries, n_cells, report)?,
        #[cfg(feature = "h5ad")]
        MajorAxis::Genes => columns_from_genes(&entries, n_cells, report)?,
    };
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

// HDF5 converts the file's endianness while retaining the integer range.
#[derive(Clone, Copy)]
enum IntegerKind {
    I32,
    U32,
    I64,
    U64,
}

struct IntegerDataset {
    dataset: Dataset,
    kind: IntegerKind,
}

enum IntegerBlock {
    I32(Vec<i32>),
    U32(Vec<u32>),
    I64(Vec<i64>),
    U64(Vec<u64>),
}

impl IntegerBlock {
    fn get(&self, offset: usize) -> i128 {
        match self {
            Self::I32(values) => values[offset].into(),
            Self::U32(values) => values[offset].into(),
            Self::I64(values) => values[offset].into(),
            Self::U64(values) => values[offset].into(),
        }
    }
}

impl IntegerDataset {
    fn new(dataset: Dataset, source: &Path) -> ScioResult<Self> {
        let descriptor = dataset
            .dtype()
            .and_then(|dtype| dtype.to_descriptor())
            .map_err(|e| hdf5_err(e, source))?;
        let kind = match descriptor {
            TypeDescriptor::Integer(IntSize::U8) => IntegerKind::I64,
            TypeDescriptor::Unsigned(IntSize::U8) => IntegerKind::U64,
            TypeDescriptor::Integer(_) => IntegerKind::I32,
            TypeDescriptor::Unsigned(_) => IntegerKind::U32,
            other => {
                return Err(parse_err(
                    format!("{} must contain integers, found {other}", dataset.name()),
                    source,
                ));
            }
        };
        Ok(Self { dataset, kind })
    }

    fn item_bytes(&self) -> usize {
        match self.kind {
            IntegerKind::I32 | IntegerKind::U32 => 4,
            IntegerKind::I64 | IntegerKind::U64 => 8,
        }
    }

    fn read(&self, range: Range<usize>, source: &Path) -> ScioResult<IntegerBlock> {
        fn read<T: hdf5::H5Type>(
            dataset: &Dataset,
            range: Range<usize>,
            source: &Path,
        ) -> ScioResult<Vec<T>> {
            dataset
                .read_slice_1d::<T, _>(range)
                .map(|array| array.into_iter().collect())
                .map_err(|e| hdf5_err(e, source))
        }
        match self.kind {
            IntegerKind::I32 => read(&self.dataset, range, source).map(IntegerBlock::I32),
            IntegerKind::U32 => read(&self.dataset, range, source).map(IntegerBlock::U32),
            IntegerKind::I64 => read(&self.dataset, range, source).map(IntegerBlock::I64),
            IntegerKind::U64 => read(&self.dataset, range, source).map(IntegerBlock::U64),
        }
    }
}

fn block_len(
    dataset: &Dataset,
    item_bytes: usize,
    limits: ReadLimits,
    source: &Path,
) -> ScioResult<usize> {
    const TARGET_BLOCK_BYTES: usize = 8 * 1024 * 1024;

    check_read_buffer(1, item_bytes, limits, source)?;
    let mut entries = limits.max_hdf5_dataset_bytes.min(TARGET_BLOCK_BYTES) / item_bytes;
    if let Some(chunk) = dataset.chunk().and_then(|dims| dims.first().copied())
        && (1..=entries).contains(&chunk)
    {
        entries -= entries % chunk;
    }
    Ok(entries)
}

fn block_ranges(length: usize, block_len: usize) -> impl Iterator<Item = Range<usize>> {
    (0..length)
        .step_by(block_len)
        .map(move |start| start..start + block_len.min(length - start))
}

fn read_pointers(
    dataset: &IntegerDataset,
    pointer_count: usize,
    index_count: usize,
    label: &str,
    source: &Path,
    limits: ReadLimits,
) -> ScioResult<Vec<usize>> {
    let block_len = block_len(&dataset.dataset, dataset.item_bytes(), limits, source)?;
    let mut pointers = Vec::with_capacity(pointer_count);
    for range in block_ranges(pointer_count, block_len) {
        let len = range.len();
        let block = dataset.read(range, source)?;
        for offset in 0..len {
            let raw = block.get(offset);
            let prev = pointers.last().copied().unwrap_or(0);
            if raw < prev as i128 || (pointers.is_empty() && raw != 0) {
                return Err(parse_err(
                    format!("{label}/indptr must start at 0 and be non-decreasing"),
                    source,
                ));
            }
            let value = usize::try_from(raw)
                .ok()
                .filter(|value| *value <= index_count)
                .ok_or_else(|| {
                    parse_err(
                        format!("{label}/indptr exceeds {label}/indices length"),
                        source,
                    )
                })?;
            pointers.push(value);
        }
    }
    if pointers.last().copied() != Some(index_count) {
        return Err(parse_err(
            format!("{label}/indptr tail does not match {label}/indices length"),
            source,
        ));
    }
    Ok(pointers)
}

struct SparseEntries<'a> {
    indices: IntegerDataset,
    data: Dataset,
    indptr: &'a [usize],
    len: usize,
    minor: usize,
    label: &'a str,
    source: &'a Path,
    strict: bool,
    block_len: usize,
}

impl SparseEntries<'_> {
    /// Visits surviving entries in file order. Finishing index validation
    /// first gives negative indices precedence over value errors even across
    /// blocks. Duplicate reduction runs only after the full visit succeeds.
    fn visit<T: Scalar>(
        &self,
        report: &mut IngestReport,
        mut accept: impl FnMut(usize, u32, T) -> ScioResult<()>,
    ) -> ScioResult<()> {
        let mut major = 0;
        let mut first_value_error = None;
        if self.len == 0 {
            // Keep numeric type validation for explicitly empty datasets.
            read_block::<T>(&self.data, 0..0, self.strict, report, self.source)?;
        }
        for range in block_ranges(self.len, self.block_len) {
            let indices = self.indices.read(range.clone(), self.source)?;
            if (0..range.len()).any(|offset| indices.get(offset) < 0) {
                return Err(parse_err(
                    format!("{}/indices contains a negative index", self.label),
                    self.source,
                ));
            }
            if first_value_error.is_some() {
                continue;
            }
            let start = range.start;
            let values = match read_block::<T>(&self.data, range, self.strict, report, self.source)
            {
                Ok(values) => values,
                Err(error) => {
                    first_value_error = Some(error);
                    continue;
                }
            };
            for (offset, value) in values.into_iter().enumerate() {
                let position = start + offset;
                let minor = indices.get(offset);
                match self.keep(position, minor, value, report) {
                    Ok(true) => {
                        while position >= self.indptr[major + 1] {
                            major += 1;
                        }
                        accept(major, minor as u32, value)?;
                    }
                    Ok(false) => {}
                    Err(error) => {
                        first_value_error = Some(error);
                        break;
                    }
                }
            }
        }
        first_value_error.map_or(Ok(()), Err)
    }

    fn keep<T: Scalar>(
        &self,
        position: usize,
        minor: i128,
        value: T,
        report: &mut IngestReport,
    ) -> ScioResult<bool> {
        let message = if minor >= self.minor as i128 {
            if !self.strict {
                report.dropped_out_of_range += 1;
                return Ok(false);
            }
            format!(
                "{0}/indices[{position}] = {minor} is out of range for the minor axis                  of length {1} (use strict=false to drop)",
                self.label, self.minor,
            )
        } else if !value.is_finite() {
            if !self.strict {
                report.dropped_non_finite += 1;
                return Ok(false);
            }
            format!(
                "non-finite value in {}/data[{position}] (use strict=false to drop)",
                self.label,
            )
        } else if value == T::default() {
            report.explicit_zeros += 1;
            return Ok(false);
        } else {
            return Ok(true);
        };
        Err(ScioError::new(ErrorCode::ValidationError, message).with_path(self.source))
    }
}

// Scratch arrays may contain unordered or repeated indices until finalized.
struct CscBuffers<T> {
    col_ptr: Vec<u64>,
    row_idx: Vec<u32>,
    values: Vec<T>,
}

fn columns_from_cells<T: Scalar>(
    entries: &SparseEntries<'_>,
    n_cells: usize,
    report: &mut IngestReport,
) -> ScioResult<CscBuffers<T>> {
    let mut col_ptr = Vec::with_capacity(n_cells + 1);
    let mut row_idx = Vec::with_capacity(entries.len);
    let mut values = Vec::with_capacity(entries.len);
    col_ptr.push(0);
    entries.visit(report, |cell, gene, value: T| {
        col_ptr.resize(col_ptr.len().max(cell + 1), row_idx.len() as u64);
        row_idx.push(gene);
        values.push(value);
        Ok(())
    })?;
    col_ptr.resize(n_cells + 1, row_idx.len() as u64);
    Ok(CscBuffers {
        col_ptr,
        row_idx,
        values,
    })
}

#[cfg(feature = "h5ad")]
fn columns_from_genes<T: Scalar>(
    entries: &SparseEntries<'_>,
    n_cells: usize,
    report: &mut IngestReport,
) -> ScioResult<CscBuffers<T>> {
    let mut col_ptr = vec![0u64; n_cells + 1];
    entries.visit(report, |_, cell, _: T| {
        col_ptr[cell as usize + 1] += 1;
        Ok(())
    })?;
    for cell in 0..n_cells {
        col_ptr[cell + 1] += col_ptr[cell];
    }

    // Read each block again to scatter into preallocated cell columns.
    // Traversing genes in file order preserves the order of duplicates.
    let kept = col_ptr[n_cells] as usize;
    let mut next = col_ptr[..n_cells].to_vec();
    let mut row_idx = vec![0u32; kept];
    let mut values = vec![T::default(); kept];
    let mut second_report = IngestReport::default();
    let changed = || {
        parse_err(
            format!("{}/indices or data changed during reading", entries.label),
            entries.source,
        )
    };
    entries.visit(&mut second_report, |gene, cell, value: T| {
        let cell = cell as usize;
        let cursor = &mut next[cell];
        if *cursor == col_ptr[cell + 1] {
            return Err(changed());
        }
        row_idx[*cursor as usize] = gene as u32;
        values[*cursor as usize] = value;
        *cursor += 1;
        Ok(())
    })?;
    if next.as_slice() != &col_ptr[1..] {
        return Err(changed());
    }
    Ok(CscBuffers {
        col_ptr,
        row_idx,
        values,
    })
}

/// Finish the CSC in place: only unsorted cell-major columns need a stable
/// sort, and only repeated rows need the duplicate reduction.
fn canonicalize_columns<T: Scalar>(
    columns: &mut CscBuffers<T>,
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
                read += 1;
                while read < end && columns.row_idx[read] == gene {
                    read += 1;
                }
                report.merged_duplicates += read - first - 1;
                let value = if read == first + 1 {
                    columns.values[first]
                } else {
                    T::sum(&columns.values[first..read], cell, gene, strict, report)?
                };
                if value != T::default() {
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
