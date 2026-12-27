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
use crate::model::{CountMismatch, IngestReport};
use tracing::warn;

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

fn reader(path: &Path, strict: bool, format: crate::DetectedFormat) -> crate::Reader {
    crate::Reader::with_options(
        path,
        crate::ReaderOptions {
            strict,
            force_format: Some(format),
            ..Default::default()
        },
    )
}

/// One warning per repair category, with counts rather than per-entry noise.
pub(crate) fn log_report(source: &Path, report: &IngestReport) {
    let path = source.display();
    if report.dropped_out_of_range > 0 {
        warn!(%path, count = report.dropped_out_of_range, "dropped entries with out-of-range coordinates");
    }
    if report.dropped_non_finite > 0 {
        warn!(%path, count = report.dropped_non_finite, "dropped non-finite values");
    }
    if report.dropped_non_finite_sums > 0 {
        warn!(%path, count = report.dropped_non_finite_sums, "dropped coordinates with non-finite sums");
    }
    if report.merged_duplicates > 0 {
        warn!(%path, count = report.merged_duplicates, "duplicate coordinates were summed");
    }
    if let Some(m) = report.entry_count_mismatch {
        warn!(%path, expected = m.expected, found = m.found, "entry count does not match header");
    }
    if let Some(m) = report.relabeled_genes {
        warn!(%path, expected = m.expected, found = m.found, "gene label count resized to matrix");
    }
    if let Some(m) = report.relabeled_gene_symbols
        && Some(m) != report.relabeled_genes
    {
        warn!(%path, expected = m.expected, found = m.found, "gene symbol count resized to matrix");
    }
    if let Some(m) = report.relabeled_barcodes {
        warn!(%path, expected = m.expected, found = m.found, "barcode count resized to matrix");
    }
    if report.transposed {
        warn!(%path, "matrix was stored cells x genes; transposed to genes x cells");
    }
}

/// Resizes a label vector to the matrix dimension. Returns the recorded
/// mismatch in lenient mode; strict mode errors instead.
pub(crate) fn fix_length(
    out: &mut Vec<String>,
    expected: usize,
    strict: bool,
    label: &'static str,
    source: &Path,
    synth: impl Fn(usize) -> String,
) -> ScioResult<Option<CountMismatch>> {
    if out.len() == expected {
        return Ok(None);
    }
    let mismatch = CountMismatch {
        expected,
        found: out.len(),
    };
    if strict {
        return Err(ScioError::new(
            ErrorCode::DimensionMismatch,
            format!(
                "{} vector length {} != matrix {} count {}",
                label,
                out.len(),
                label,
                expected
            ),
        )
        .with_path(source.to_path_buf()));
    }
    out.resize_with(expected, String::new);
    for (i, v) in out.iter_mut().enumerate() {
        if v.is_empty() {
            *v = synth(i);
        }
    }
    Ok(Some(mismatch))
}
