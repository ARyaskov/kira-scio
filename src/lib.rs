#![forbid(unsafe_code)]

pub mod api;
pub mod cache_paths;
pub mod cli;
mod columns;
pub mod detect;
pub mod error;
pub mod formats;
mod input_source;
mod limits;
mod numeric;
pub use numeric::Scalar;
pub mod model;
pub mod normalize;
mod text_input;

pub use api::{FeatureTypeFilter, GeneColumns, H5adSource, Reader, ReaderOptions};
pub use detect::{DetectedFormat, detect_input_format};
pub use error::{ErrorCode, ScioError, ScioResult};
pub use formats::bd_rhapsody::resolve_bd_input_path;
pub use formats::dense::{DenseOptions, DenseOrientation, DenseRowLabelHeader, MissingValuePolicy};
pub use formats::mtx10x::{MtxDatasetPaths, detect_prefix, discover};
pub use limits::ReadLimits;
pub use model::{
    CanonicalData, CountMismatch, ExpressionScale, IngestReport, InputMetadata, Marginals,
    MatrixKind, MatrixStats, Provenance, QcOptions, ScaleEvidence, SoaCscMatrix, TOP_FEATURES,
};
