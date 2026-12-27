use std::path::Path;

use crate::error::{ErrorCode, ScioError, ScioResult};
use crate::model::SoaCscMatrix;

/// Resource limits applied to the input, before feature filtering.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ReadLimits {
    /// Maximum length of either matrix axis or label vector.
    pub max_axis_len: usize,
    /// Maximum number of sparse records or dense values, including zeros.
    pub max_entries: usize,
    /// Maximum decoded bytes read from each text file, including line endings.
    pub max_text_bytes: u64,
    /// Maximum decoded bytes in one text line, including its line ending.
    pub max_line_bytes: usize,
    /// Maximum fixed-size read buffer or decoded label bytes per HDF5 dataset.
    /// Dense H5AD reads blocks of cells. Sparse pointers, indices and values
    /// use bounded slices. Output storage and validated offsets remain resident.
    ///
    /// Native allocations, including variable-length payloads during decoding,
    /// are outside this limit.
    pub max_hdf5_dataset_bytes: usize,
}

impl Default for ReadLimits {
    fn default() -> Self {
        Self {
            max_axis_len: 10_000_000,
            max_entries: 100_000_000,
            max_text_bytes: 16 * 1024 * 1024 * 1024,
            max_line_bytes: 64 * 1024 * 1024,
            max_hdf5_dataset_bytes: 1024 * 1024 * 1024,
        }
    }
}

impl ReadLimits {
    pub(crate) fn check_shape(self, cells: usize, genes: usize, path: &Path) -> ScioResult<()> {
        check_limit(
            cells.max(genes),
            self.max_axis_len,
            "matrix axis length",
            path,
        )?;
        SoaCscMatrix::<f32>::check_dims(cells, genes).map_err(|e| e.with_path(path))
    }

    pub(crate) fn check_entries(self, count: usize, path: &Path) -> ScioResult<()> {
        check_limit(count, self.max_entries, "matrix entry count", path)
    }

    pub(crate) fn check_dense_entries(
        self,
        cells: usize,
        genes: usize,
        path: &Path,
    ) -> ScioResult<()> {
        let count = cells.checked_mul(genes).ok_or_else(|| {
            ScioError::new(
                ErrorCode::ResourceLimit,
                "dense entry count exceeds addressable size",
            )
            .with_path(path)
        })?;
        self.check_entries(count, path)
    }
}

pub(crate) fn limit_error(resource: &str, max: impl std::fmt::Display, path: &Path) -> ScioError {
    ScioError::new(
        ErrorCode::ResourceLimit,
        format!("{resource} exceeds limit of {max}"),
    )
    .with_path(path)
}

pub(crate) fn check_limit(count: usize, max: usize, resource: &str, path: &Path) -> ScioResult<()> {
    if count > max {
        return Err(limit_error(resource, max, path));
    }
    Ok(())
}
