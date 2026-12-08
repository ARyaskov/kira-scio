pub mod bd_rhapsody;
pub mod dense;
pub mod h5ad;
#[cfg(any(feature = "h5ad", feature = "tenx-h5"))]
pub(crate) mod hdf5_util;
pub mod loom;
pub mod mtx10x;
pub mod tenx_h5;

use std::path::Path;

use crate::error::{ErrorCode, ScioError, ScioResult};
use crate::model::{IngestReport, InputMetadata, MatrixStats, SoaCscMatrix};

/// An absent column is normal. A declared column must classify every row
/// before it can be used to select features.
fn checked_feature_types(
    column: ScioResult<Option<Vec<String>>>,
    n_genes: usize,
    strict: bool,
    source: &Path,
    report: &mut IngestReport,
) -> ScioResult<Option<Vec<String>>> {
    let checked = column.and_then(|types| match types {
        Some(types) if types.len() != n_genes => Err(ScioError::new(
            ErrorCode::DimensionMismatch,
            format!(
                "feature type count {} does not match gene count {n_genes}",
                types.len()
            ),
        )
        .with_path(source)),
        Some(types) => {
            if let Some(row) = types.iter().position(|value| value.trim().is_empty()) {
                return Err(ScioError::new(
                    ErrorCode::ValidationError,
                    format!("missing feature type at row {}", row + 1),
                )
                .with_path(source));
            }
            Ok(Some(types))
        }
        None => Ok(None),
    });
    match checked {
        Ok(types) => Ok(types),
        Err(err) if strict || err.code == ErrorCode::ResourceLimit => Err(err),
        Err(err) => {
            tracing::warn!(path = %source.display(), "ignoring invalid feature types: {err}");
            report.invalid_feature_types = Some(err.message);
            Ok(None)
        }
    }
}

/// Direct format metadata readers expose whole-matrix statistics.
fn metadata_with_stats((mut metadata, matrix): (InputMetadata, SoaCscMatrix)) -> InputMetadata {
    metadata.stats = MatrixStats::from_matrix(&matrix);
    metadata
}
