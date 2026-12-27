use std::fs;
use std::path::{Path, PathBuf};
use std::time::SystemTime;

use crate::detect::DetectedFormat;
use crate::error::ScioResult;
use crate::formats::{bd_rhapsody, mtx10x};

/// The paths chosen for one read, shared by the parser and the cache key.
pub(crate) enum InputSource {
    Mtx(mtx10x::MtxDatasetPaths),
    Bd(PathBuf),
    Dense(PathBuf),
    H5ad(PathBuf),
    TenxH5(PathBuf),
    Loom(PathBuf),
}

impl InputSource {
    pub(crate) fn resolve(path: &Path, format: DetectedFormat, shared: bool) -> ScioResult<Self> {
        match format {
            DetectedFormat::Mtx10x => mtx10x::resolve_dataset(path, shared).map(Self::Mtx),
            DetectedFormat::BdRhapsodyWta => bd_rhapsody::resolve_bd_input_path(path).map(Self::Bd),
            DetectedFormat::DenseTsvCsv => Ok(Self::Dense(path.to_path_buf())),
            DetectedFormat::H5ad => Ok(Self::H5ad(path.to_path_buf())),
            DetectedFormat::TenxH5 => Ok(Self::TenxH5(path.to_path_buf())),
            DetectedFormat::Loom => Ok(Self::Loom(path.to_path_buf())),
        }
    }

    pub(crate) fn metadata_version(&self) -> Option<SourceVersion> {
        let (format, files) = match self {
            Self::Mtx(ds) => (
                DetectedFormat::Mtx10x,
                [
                    Some(ds.matrix.as_path()),
                    ds.features.as_deref().or(ds.genes.as_deref()),
                    ds.barcodes.as_deref(),
                ],
            ),
            Self::Bd(path) => (
                DetectedFormat::BdRhapsodyWta,
                [Some(path.as_path()), None, None],
            ),
            Self::Dense(path) => (
                DetectedFormat::DenseTsvCsv,
                [Some(path.as_path()), None, None],
            ),
            // HDF5 can resolve data through external links. The main file's
            // metadata cannot certify the freshness of those targets.
            Self::H5ad(_) | Self::TenxH5(_) | Self::Loom(_) => return None,
        };
        let files = files
            .into_iter()
            .flatten()
            .map(FileVersion::capture)
            .collect::<Option<_>>()?;
        Some(SourceVersion { format, files })
    }
}

#[derive(Debug, PartialEq, Eq)]
pub(crate) struct SourceVersion {
    format: DetectedFormat,
    files: Vec<FileVersion>,
}

#[derive(Debug, PartialEq, Eq)]
struct FileVersion {
    path: PathBuf,
    len: u64,
    modified: SystemTime,
    #[cfg(unix)]
    identity_and_change_time: (u64, u64, i64, i64),
    #[cfg(not(unix))]
    created: Option<SystemTime>,
}

impl FileVersion {
    fn capture(path: &Path) -> Option<Self> {
        let metadata = fs::metadata(path).ok()?;
        if !metadata.is_file() {
            return None;
        }
        #[cfg(unix)]
        use std::os::unix::fs::MetadataExt;
        Some(Self {
            path: path.to_path_buf(),
            len: metadata.len(),
            modified: metadata.modified().ok()?,
            #[cfg(unix)]
            identity_and_change_time: (
                metadata.dev(),
                metadata.ino(),
                metadata.ctime(),
                metadata.ctime_nsec(),
            ),
            #[cfg(not(unix))]
            created: metadata.created().ok(),
        })
    }
}
