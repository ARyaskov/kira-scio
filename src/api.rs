use std::path::{Path, PathBuf};
use std::sync::OnceLock;

use crate::detect::{DetectedFormat, detect_with_limits};
use crate::error::{ErrorCode, ScioError, ScioResult};
use crate::limits::ReadLimits;
use crate::model::{CanonicalData, InputMetadata, Marginals, MatrixStats, SoaCscMatrix};
use crate::normalize::{make_labels_unique, strip_ensembl_version};

/// Which feature modalities to keep when the source declares them.
///
/// 10x Feature Barcoding runs store antibody (`Antibody Capture`), CRISPR
/// and multiplexing features in the same matrix as genes; their counts are
/// on a different scale and distort gene-level statistics. Sources without a
/// feature type column are left untouched by every variant.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
#[non_exhaustive]
pub enum FeatureTypeFilter {
    /// Keep every feature (default).
    #[default]
    All,
    /// Keep only features typed `Gene Expression` (case-insensitive).
    GeneExpression,
    /// Keep only features whose type matches one of these (case-insensitive).
    Only(Vec<String>),
}

impl FeatureTypeFilter {
    fn keeps(&self, feature_type: &str) -> bool {
        match self {
            Self::All => true,
            Self::GeneExpression => feature_type.eq_ignore_ascii_case("Gene Expression"),
            Self::Only(types) => types.iter().any(|t| t.eq_ignore_ascii_case(feature_type)),
        }
    }
}

/// Which matrix of an AnnData file to read.
///
/// Public h5ad files frequently carry a normalized `X` while the raw counts
/// live in `raw/X` or in a layer such as `layers/counts`. Check
/// `MatrixStats::is_integer` on the result if you need counts.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
#[non_exhaustive]
pub enum H5adSource {
    /// The main matrix `/X` (default).
    #[default]
    X,
    /// `raw/X`, with gene labels taken from `raw/var`.
    RawX,
    /// `layers/<name>`, with gene labels from `/var`.
    Layer(String),
}

#[derive(Debug, Clone)]
pub struct ReaderOptions {
    pub force_format: Option<DetectedFormat>,
    pub strict: bool,
    pub feature_types: FeatureTypeFilter,
    /// Only consulted for H5AD inputs.
    pub h5ad_source: H5adSource,
    /// Strip the `.N` version suffix from Ensembl stable ids in gene ids and
    /// symbols (default `true`). Turn off to keep ids exactly as written.
    pub strip_ensembl_versions: bool,
    /// Rename repeated gene ids and symbols with `-1`, `-2`, … suffixes
    /// (scanpy's `var_names_make_unique`; default `false`). The original
    /// duplicates are still listed in `IngestReport::duplicate_gene_ids`.
    pub make_gene_labels_unique: bool,
}

impl Default for ReaderOptions {
    fn default() -> Self {
        Self {
            force_format: None,
            strict: false,
            feature_types: FeatureTypeFilter::All,
            h5ad_source: H5adSource::X,
            strip_ensembl_versions: true,
            make_gene_labels_unique: false,
        }
    }
}

#[derive(Debug)]
pub struct Reader {
    input: PathBuf,
    options: ReaderOptions,
    limits: ReadLimits,
    detected: OnceLock<DetectedFormat>,
    /// Metadata of the last full parse; serves later `read_metadata` calls
    /// without touching the input again. The matrix is never cached.
    metadata: OnceLock<InputMetadata>,
}

impl Clone for Reader {
    fn clone(&self) -> Self {
        Self {
            input: self.input.clone(),
            options: self.options.clone(),
            limits: self.limits,
            detected: OnceLock::new(),
            metadata: OnceLock::new(),
        }
    }
}

impl Reader {
    pub fn new(input: impl AsRef<Path>) -> Self {
        Self {
            input: input.as_ref().to_path_buf(),
            options: ReaderOptions {
                strict: true,
                ..ReaderOptions::default()
            },
            limits: ReadLimits::default(),
            detected: OnceLock::new(),
            metadata: OnceLock::new(),
        }
    }

    pub fn with_options(input: impl AsRef<Path>, options: ReaderOptions) -> Self {
        Self {
            input: input.as_ref().to_path_buf(),
            options,
            limits: ReadLimits::default(),
            detected: OnceLock::new(),
            metadata: OnceLock::new(),
        }
    }

    /// Sets the input resource limits and discards any cached reads.
    pub fn with_limits(mut self, limits: ReadLimits) -> Self {
        self.limits = limits;
        self.detected = OnceLock::new();
        self.metadata = OnceLock::new();
        self
    }

    /// `(n_cells, n_genes)` of the matrix `read_all` would return, obtained
    /// from headers, label files and shape metadata without parsing matrix
    /// entries. Honors MTX transposition and the feature-type filter. Invalid
    /// declared feature types are rejected in strict mode.
    pub fn read_shape(&self) -> ScioResult<(usize, usize)> {
        let probe = match self.detected_format()? {
            DetectedFormat::Mtx10x => {
                crate::formats::mtx10x::read_shape(&self.input, self.options.strict, self.limits)?
            }
            DetectedFormat::BdRhapsodyWta => {
                crate::formats::bd_rhapsody::read_shape(&self.input, self.limits)?
            }
            DetectedFormat::DenseTsvCsv => {
                crate::formats::dense::read_shape(&self.input, self.limits)?
            }
            DetectedFormat::H5ad => crate::formats::h5ad::read_shape(
                &self.input,
                &self.options.h5ad_source,
                self.options.strict,
                self.limits,
            )?,
            DetectedFormat::TenxH5 => {
                crate::formats::tenx_h5::read_shape(&self.input, self.options.strict, self.limits)?
            }
            DetectedFormat::Loom => crate::formats::loom::read_shape(&self.input)?,
        };
        let n_genes = match (&self.options.feature_types, probe.feature_types.as_ref()) {
            (FeatureTypeFilter::All, _) | (_, None) => probe.n_genes,
            (filter, Some(types)) => types.iter().filter(|t| filter.keeps(t)).count(),
        };
        Ok((probe.n_cells, n_genes))
    }

    pub fn detected_format(&self) -> ScioResult<DetectedFormat> {
        if let Some(fmt) = self.options.force_format {
            return Ok(fmt);
        }
        if let Some(fmt) = self.detected.get() {
            return Ok(*fmt);
        }
        let fmt = detect_with_limits(&self.input, self.limits)?;
        let _ = self.detected.set(fmt);
        Ok(fmt)
    }

    pub fn read_metadata(&self) -> ScioResult<InputMetadata> {
        if let Some(cached) = self.metadata.get() {
            return Ok(cached.clone());
        }
        Ok(self.load()?.0)
    }

    pub fn read_matrix(&self) -> ScioResult<SoaCscMatrix> {
        Ok(self.load()?.1)
    }

    pub fn read_all(&self) -> ScioResult<CanonicalData> {
        let (metadata, matrix) = self.load()?;
        Ok(CanonicalData { metadata, matrix })
    }

    /// Single parse of the input followed by the format-independent
    /// post-processing (feature-type filtering, marginals). Every public
    /// reader goes through here so labels, matrix and statistics always
    /// agree.
    fn load(&self) -> ScioResult<(InputMetadata, SoaCscMatrix)> {
        let strict = self.options.strict;
        let (mut metadata, mut matrix) = match self.detected_format()? {
            DetectedFormat::Mtx10x => {
                crate::formats::mtx10x::read_mtx(&self.input, strict, self.limits)?
            }
            DetectedFormat::BdRhapsodyWta => {
                crate::formats::bd_rhapsody::read_all(&self.input, strict, self.limits)?
            }
            DetectedFormat::DenseTsvCsv => {
                crate::formats::dense::parse_dense_full(&self.input, strict, self.limits)?
            }
            DetectedFormat::H5ad => crate::formats::h5ad::read_all(
                &self.input,
                strict,
                &self.options.h5ad_source,
                self.limits,
            )?,
            DetectedFormat::TenxH5 => {
                crate::formats::tenx_h5::read_all(&self.input, strict, self.limits)?
            }
            DetectedFormat::Loom => {
                // Stub backend; surfaces FeatureDisabled.
                let m = crate::formats::loom::read_metadata(&self.input, strict)?;
                let mx = crate::formats::loom::read_matrix(&self.input, strict)?;
                (m, mx)
            }
        };
        if metadata.n_cells != matrix.n_cells || metadata.n_genes != matrix.n_genes {
            return Err(ScioError::new(
                ErrorCode::DimensionMismatch,
                format!(
                    "metadata/matrix dimensions mismatch: metadata={}x{}, matrix={}x{}",
                    metadata.n_cells, metadata.n_genes, matrix.n_cells, matrix.n_genes
                ),
            )
            .with_path(self.input.clone()));
        }
        self.apply_feature_filter(&mut metadata, &mut matrix)?;
        self.finalize_labels(&mut metadata);
        metadata.marginals = Marginals::from_matrix(&matrix);
        let _ = self.metadata.set(metadata.clone());
        Ok((metadata, matrix))
    }

    /// Ensembl version stripping, duplicate-label detection (uniform across
    /// formats) and optional de-duplication of gene labels.
    fn finalize_labels(&self, metadata: &mut InputMetadata) {
        if self.options.strip_ensembl_versions {
            for label in metadata
                .gene_ids
                .iter_mut()
                .chain(metadata.gene_symbols.iter_mut())
            {
                let stripped = strip_ensembl_version(label);
                if stripped.len() != label.len() {
                    *label = stripped.to_string();
                }
            }
        }
        metadata.report.duplicate_gene_ids = duplicates(&metadata.gene_ids);
        metadata.report.duplicate_barcodes = duplicates(&metadata.barcodes);
        if self.options.make_gene_labels_unique {
            make_labels_unique(&mut metadata.gene_ids);
            make_labels_unique(&mut metadata.gene_symbols);
        }
        if !metadata.report.duplicate_gene_ids.is_empty() {
            tracing::warn!(
                path = %self.input.display(),
                count = metadata.report.duplicate_gene_ids.len(),
                renamed = self.options.make_gene_labels_unique,
                "duplicate gene ids"
            );
        }
        if !metadata.report.duplicate_barcodes.is_empty() {
            tracing::warn!(
                path = %self.input.display(),
                count = metadata.report.duplicate_barcodes.len(),
                "duplicate barcodes kept as separate columns"
            );
        }
    }

    fn apply_feature_filter(
        &self,
        metadata: &mut InputMetadata,
        matrix: &mut SoaCscMatrix,
    ) -> ScioResult<()> {
        if self.options.feature_types == FeatureTypeFilter::All {
            return Ok(());
        }
        let Some(types) = metadata.feature_types.as_ref() else {
            metadata.report.feature_type_filter_skipped = true;
            return Ok(());
        };
        let keep: Vec<bool> = types
            .iter()
            .map(|t| self.options.feature_types.keeps(t))
            .collect();
        let excluded = keep.iter().filter(|k| !**k).count();
        if excluded == 0 {
            return Ok(());
        }
        *matrix = matrix
            .retain_genes(&keep)
            .map_err(|e| e.with_path(self.input.clone()))?;
        let filter = |v: &Vec<String>| -> Vec<String> {
            v.iter()
                .zip(&keep)
                .filter(|(_, k)| **k)
                .map(|(s, _)| s.clone())
                .collect()
        };
        metadata.gene_ids = filter(&metadata.gene_ids);
        metadata.gene_symbols = filter(&metadata.gene_symbols);
        metadata.feature_types = Some(filter(types));
        metadata.n_genes = matrix.n_genes;
        metadata.stats = MatrixStats::from_matrix(matrix);
        metadata.report.excluded_features = excluded;
        Ok(())
    }
}

/// Labels that occur more than once, one entry per repeated occurrence, in
/// input order.
fn duplicates(labels: &[String]) -> Vec<String> {
    use rustc_hash::FxHashSet;
    let mut seen: FxHashSet<&str> = FxHashSet::default();
    labels
        .iter()
        .filter(|l| !seen.insert(l.as_str()))
        .cloned()
        .collect()
}
