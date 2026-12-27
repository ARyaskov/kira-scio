use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};

use crate::detect::{DetectedFormat, detect_with_limits};
use crate::error::{ErrorCode, ScioError, ScioResult};
use crate::input_source::{InputSource, SourceVersion};
use crate::limits::ReadLimits;
use crate::model::{CanonicalData, InputMetadata, Marginals, SoaCscMatrix};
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
/// live in `raw/X` or in a layer such as `layers/counts`. Verify
/// units with the producer before declaring counts.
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
    /// symbols (default `false`). Turn off to keep ids exactly as written.
    pub strip_ensembl_versions: bool,
    /// Rename repeated gene ids and symbols with `-1`, `-2`, … suffixes
    /// (scanpy's `var_names_make_unique`; default `false`). The original
    /// duplicates are still listed in `IngestReport::duplicate_gene_ids`.
    pub make_gene_labels_unique: bool,
}

impl ReaderOptions {
    pub fn lenient() -> Self {
        Self {
            strict: false,
            ..Self::default()
        }
    }
}
impl Default for ReaderOptions {
    fn default() -> Self {
        Self {
            force_format: None,
            strict: true,
            feature_types: FeatureTypeFilter::All,
            h5ad_source: H5adSource::X,
            strip_ensembl_versions: false,
            make_gene_labels_unique: false,
        }
    }
}

/// Optional AnnData var column overrides. Use the actual index column name
/// to force index semantics when an annotation column is also present.
#[derive(Debug, Default, Clone)]
pub struct GeneColumns {
    pub id: Option<String>,
    pub symbol: Option<String>,
}

#[derive(Debug)]
pub struct Reader {
    input: PathBuf,
    options: ReaderOptions,
    shared_labels: bool,
    dense_options: crate::DenseOptions,
    gene_columns: GeneColumns,
    scale: Option<crate::ExpressionScale>,
    qc: crate::QcOptions,
    require_types: bool,
    limits: ReadLimits,
    /// Metadata from one stable version of the selected source files.
    metadata: Mutex<Option<(SourceVersion, Arc<InputMetadata>)>>,
}

impl Clone for Reader {
    fn clone(&self) -> Self {
        Self {
            input: self.input.clone(),
            options: self.options.clone(),
            shared_labels: self.shared_labels,
            dense_options: self.dense_options,
            gene_columns: self.gene_columns.clone(),
            scale: self.scale,
            qc: self.qc.clone(),
            require_types: self.require_types,
            limits: self.limits,
            metadata: Mutex::new(None),
        }
    }
}

impl Reader {
    pub fn new(input: impl AsRef<Path>) -> Self {
        Self::with_options(input, ReaderOptions::default())
    }

    pub fn with_options(input: impl AsRef<Path>, options: ReaderOptions) -> Self {
        Self {
            input: input.as_ref().to_path_buf(),
            options,
            shared_labels: false,
            dense_options: Default::default(),
            gene_columns: GeneColumns::default(),
            scale: None,
            qc: Default::default(),
            require_types: false,
            limits: ReadLimits::default(),
            metadata: Mutex::new(None),
        }
    }

    pub fn with_shared_labels(mut self, enabled: bool) -> Self {
        self.shared_labels = enabled;
        self.metadata = Mutex::new(None);
        self
    }

    pub fn with_dense_options(mut self, options: crate::DenseOptions) -> Self {
        self.dense_options = options;
        self.metadata = Mutex::new(None);
        self
    }

    pub fn with_gene_columns(mut self, columns: GeneColumns) -> Self {
        self.gene_columns = columns;
        self.metadata = Mutex::new(None);
        self
    }

    pub fn with_h5ad_source(mut self, source: H5adSource) -> Self {
        self.options.h5ad_source = source;
        self.metadata = Mutex::new(None);
        self
    }

    pub fn with_feature_types(mut self, value: FeatureTypeFilter) -> Self {
        self.options.feature_types = value;
        self.metadata = Mutex::new(None);
        self
    }

    pub fn with_ensembl_stripping(mut self, value: bool) -> Self {
        self.options.strip_ensembl_versions = value;
        self.metadata = Mutex::new(None);
        self
    }

    pub fn with_strict(mut self, value: bool) -> Self {
        self.options.strict = value;
        self.metadata = Mutex::new(None);
        self
    }

    pub fn with_expression_scale(mut self, scale: crate::ExpressionScale) -> Self {
        self.scale = Some(scale);
        self.metadata = Mutex::new(None);
        self
    }

    pub fn with_qc(mut self, options: crate::QcOptions) -> Self {
        self.qc = options;
        self.metadata = Mutex::new(None);
        self
    }

    pub fn require_feature_types(mut self, required: bool) -> Self {
        self.require_types = required;
        self.metadata = Mutex::new(None);
        self
    }

    /// Sets the input resource limits and discards any cached reads.
    pub fn with_limits(mut self, limits: ReadLimits) -> Self {
        self.limits = limits;
        self.metadata = Mutex::new(None);
        self
    }

    /// `(n_cells, n_genes)` of the matrix `read_all` would return, obtained
    /// from headers, label files and shape metadata without parsing matrix
    /// entries. Honors MTX transposition and the feature-type filter. Invalid
    /// declared feature types are rejected in strict mode.
    pub fn read_shape(&self) -> ScioResult<(usize, usize)> {
        let probe = match self.detected_format()? {
            DetectedFormat::Mtx10x => crate::formats::mtx10x::read_shape(
                &self.input,
                self.options.strict,
                self.limits,
                self.shared_labels,
            )?,
            DetectedFormat::BdRhapsodyWta => crate::formats::bd_rhapsody::read_shape(
                &self.input,
                self.limits,
                self.dense_options,
            )?,
            DetectedFormat::DenseTsvCsv => {
                crate::formats::dense::read_shape(&self.input, self.limits, self.dense_options)?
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
            DetectedFormat::Loom => crate::formats::loom::read_shape(
                &self.input,
                &self.options.h5ad_source,
                self.options.strict,
                self.limits,
            )?,
        };
        self.check_types(probe.feature_types.as_deref(), probe.n_genes)?;
        let n_genes = match (&self.options.feature_types, probe.feature_types.as_ref()) {
            (FeatureTypeFilter::All, _) | (_, None) => probe.n_genes,
            (filter, Some(types)) => types.iter().filter(|t| filter.keeps(t)).count(),
        };
        Ok((probe.n_cells, n_genes))
    }

    pub fn detected_format(&self) -> ScioResult<DetectedFormat> {
        match self.options.force_format {
            Some(format) => Ok(format),
            None => detect_with_limits(&self.input, self.limits),
        }
    }

    /// Reads metadata and QC, reusing a text input's cached result while the
    /// selected matrix and label files retain the same filesystem metadata.
    pub fn read_metadata(&self) -> ScioResult<InputMetadata> {
        Ok(Arc::unwrap_or_clone(self.read_metadata_shared()?))
    }

    /// Reuse labels and QC without copying their vectors on cache hits.
    pub fn read_metadata_shared(&self) -> ScioResult<Arc<InputMetadata>> {
        let source = self.resolve_source()?;
        let version = source.metadata_version();
        if let Some(version) = &version
            && let Ok(cache) = self.metadata.lock()
            && let Some((cached_version, metadata)) = cache.as_ref()
            && cached_version == version
        {
            return Ok(metadata.clone());
        }
        let (mut metadata, matrix) = self.load::<f32>(&source)?;
        (metadata.stats, metadata.marginals) = Marginals::summarize(&matrix, &self.qc);
        let metadata = Arc::new(metadata);
        self.remember_metadata(&source, version, Arc::clone(&metadata));
        Ok(metadata)
    }

    /// Reads and validates the filtered matrix without calculating statistics
    /// or QC marginals.
    pub fn read_matrix(&self) -> ScioResult<SoaCscMatrix> {
        let source = self.resolve_source()?;
        Ok(self.load(&source)?.1)
    }

    /// Exact count import. Use a typed read for other formats.
    pub fn read_mtx_counts(&self) -> ScioResult<SoaCscMatrix<u64>> {
        let source = self.resolve_source()?;
        if !matches!(source, InputSource::Mtx(_)) {
            return Err(ScioError::new(
                ErrorCode::UnsupportedFormat,
                "expected Matrix Market counts",
            )
            .with_path(&self.input));
        }
        Ok(self.clone().with_strict(true).load::<u64>(&source)?.1)
    }

    /// Read values directly into the requested storage without an intermediate f32 matrix.
    pub fn read_typed<T: crate::Scalar>(&self) -> ScioResult<CanonicalData<T>> {
        let (mut metadata, matrix) = self.load::<T>(&self.resolve_source()?)?;
        (metadata.stats, metadata.marginals) = Marginals::summarize(&matrix, &self.qc);
        Ok(CanonicalData { metadata, matrix })
    }

    /// Read aligned H5AD or Loom layers in request order. Every selected
    /// matrix must have the same ordered feature and cell identities.
    pub fn read_layers<T: crate::Scalar>(
        &self,
        sources: &[H5adSource],
    ) -> ScioResult<Vec<CanonicalData<T>>> {
        if !matches!(
            self.detected_format()?,
            DetectedFormat::H5ad | DetectedFormat::Loom
        ) {
            return Err(ScioError::new(
                ErrorCode::UnsupportedFormat,
                "layers require H5AD or Loom",
            )
            .with_path(&self.input));
        }
        let mut layers: Vec<CanonicalData<T>> = Vec::with_capacity(sources.len());
        for source in sources {
            let data = self
                .clone()
                .with_h5ad_source(source.clone())
                .read_typed::<T>()?;
            if let Some(first) = layers.first() {
                let a = &first.metadata;
                let b = &data.metadata;
                if a.barcodes != b.barcodes
                    || a.gene_ids != b.gene_ids
                    || a.feature_types != b.feature_types
                    || a.var_index != b.var_index
                    || a.report.original_gene_ids != b.report.original_gene_ids
                {
                    return Err(ScioError::new(
                        ErrorCode::DimensionMismatch,
                        "layer axes differ; read separately and align by identifier",
                    )
                    .with_path(&self.input));
                }
            }
            layers.push(data);
        }
        Ok(layers)
    }

    pub fn read_all(&self) -> ScioResult<CanonicalData> {
        let source = self.resolve_source()?;
        let version = source.metadata_version();
        self.load_with_metadata(&source, version)
    }

    fn resolve_source(&self) -> ScioResult<InputSource> {
        InputSource::resolve(&self.input, self.detected_format()?, self.shared_labels)
    }

    fn load_with_metadata(
        &self,
        source: &InputSource,
        version: Option<SourceVersion>,
    ) -> ScioResult<CanonicalData> {
        let (mut metadata, matrix) = self.load(source)?;
        (metadata.stats, metadata.marginals) = Marginals::summarize(&matrix, &self.qc);
        if version.is_some() {
            self.remember_metadata(source, version, Arc::new(metadata.clone()));
        }
        Ok(CanonicalData { metadata, matrix })
    }

    fn remember_metadata(
        &self,
        source: &InputSource,
        version: Option<SourceVersion>,
        metadata: Arc<InputMetadata>,
    ) {
        // Never cache a parse if a selected file changed during the read.
        // Every lookup resolves the source again, including directory inputs.
        if let Some(version) = version
            && source.metadata_version().as_ref() == Some(&version)
            && let Ok(mut cache) = self.metadata.lock()
        {
            *cache = Some((version, metadata));
        }
    }

    /// Common parse and filtering path, including validation and diagnostics.
    fn load<T: crate::Scalar>(
        &self,
        source: &InputSource,
    ) -> ScioResult<(InputMetadata, SoaCscMatrix<T>)> {
        let (mut metadata, mut matrix) = self.load_raw(source)?;
        self.apply_feature_filter(&mut metadata, &mut matrix)?;
        self.finalize_labels(&mut metadata);
        Ok((metadata, matrix))
    }

    fn check_types(&self, types: Option<&[String]>, n: usize) -> ScioResult<()> {
        if self.require_types
            && types.is_none_or(|ts| ts.len() != n || ts.iter().any(|s| s.trim().is_empty()))
        {
            return Err(ScioError::new(
                ErrorCode::ValidationError,
                "complete feature types required",
            )
            .with_path(&self.input));
        }
        Ok(())
    }

    /// Split the selected modalities from one parse. Keys use the first spelling
    /// in the input. Each matrix keeps the original cell axis, including empty cells.
    pub fn read_modalities<T: crate::Scalar>(
        &self,
    ) -> ScioResult<std::collections::BTreeMap<String, CanonicalData<T>>> {
        let reader = self.clone().require_feature_types(true);
        let (raw, matrix) = reader.load_raw(&reader.resolve_source()?)?;
        let types = raw.feature_types.as_ref().expect("types validated");
        let mut names = std::collections::BTreeMap::new();
        for name in types.iter().filter(|t| self.options.feature_types.keeps(t)) {
            names.entry(name.to_ascii_lowercase()).or_insert(name);
        }
        let mut out = std::collections::BTreeMap::new();
        for name in names.into_values() {
            let keep: Vec<_> = types.iter().map(|t| t.eq_ignore_ascii_case(name)).collect();
            let matrix = matrix.retain_genes(&keep)?;
            let mut metadata = raw.clone();
            Self::filter_labels(&mut metadata, &keep, matrix.n_genes());
            self.finalize_labels(&mut metadata);
            (metadata.stats, metadata.marginals) = Marginals::summarize(&matrix, &self.qc);
            out.insert(name.clone(), CanonicalData { metadata, matrix });
        }
        Ok(out)
    }

    fn load_raw<T: crate::Scalar>(
        &self,
        source: &InputSource,
    ) -> ScioResult<(InputMetadata, SoaCscMatrix<T>)> {
        let strict = self.options.strict;
        let (mut metadata, matrix) = match source {
            InputSource::Mtx(dataset) => {
                crate::formats::mtx10x::read_mtx::<T>(dataset, strict, self.limits)?
            }
            InputSource::Bd(path) => crate::formats::bd_rhapsody::read_resolved(
                path,
                strict,
                self.limits,
                self.dense_options,
            )?,
            InputSource::Dense(path) => crate::formats::dense::parse_dense_full(
                path,
                strict,
                self.limits,
                self.dense_options,
            )?,
            InputSource::H5ad(path) => crate::formats::h5ad::read_all(
                path,
                strict,
                &self.options.h5ad_source,
                &self.gene_columns,
                self.limits,
            )?,
            InputSource::TenxH5(path) => {
                crate::formats::tenx_h5::read_all(path, strict, self.limits)?
            }
            InputSource::Loom(path) => crate::formats::loom::read_all(
                path,
                strict,
                &self.options.h5ad_source,
                self.limits,
            )?,
        };
        if metadata.n_cells != matrix.n_cells() || metadata.n_genes != matrix.n_genes() {
            return Err(ScioError::new(
                ErrorCode::DimensionMismatch,
                format!(
                    "metadata/matrix dimensions mismatch: metadata={}x{}, matrix={}x{}",
                    metadata.n_cells,
                    metadata.n_genes,
                    matrix.n_cells(),
                    matrix.n_genes()
                ),
            )
            .with_path(self.input.clone()));
        }
        if let Some(m) = metadata.report.relabeled_genes {
            metadata.report.synthesized_gene_ids += m.expected.saturating_sub(m.found);
        }
        if let Some(m) = metadata.report.relabeled_barcodes {
            metadata.report.synthesized_barcodes += m.expected.saturating_sub(m.found);
        }
        use crate::{ExpressionScale, ScaleEvidence};
        let provenance = &mut metadata.provenance;
        if let Some(scale) = self.scale {
            provenance.expression_scale = scale;
            provenance.scale_evidence = ScaleEvidence::Caller;
        }
        match provenance.expression_scale {
            ExpressionScale::RawUmi | ExpressionScale::RawReadCounts | ExpressionScale::Binary => {
                if metadata.report.negative_inputs > 0
                    || metadata.report.fractional_inputs > 0
                    || !metadata.report.values_preserved()
                    || matrix.values().iter().any(|v| {
                        let x = v.as_f64();
                        x < 0.0
                            || x.fract() != 0.0
                            || (provenance.expression_scale == ExpressionScale::Binary && x != 1.0)
                    })
                {
                    return Err(ScioError::new(
                        ErrorCode::ValidationError,
                        "invalid values for declared counts or binary data",
                    )
                    .with_path(&self.input));
                }
            }
            ExpressionScale::WeightedCounts if metadata.report.negative_inputs > 0 => {
                return Err(
                    ScioError::new(ErrorCode::ValidationError, "negative weighted count")
                        .with_path(&self.input),
                );
            }
            _ => {}
        }
        self.check_types(metadata.feature_types.as_deref(), metadata.n_genes)?;
        Ok((metadata, matrix))
    }

    /// Ensembl version stripping, duplicate-label detection (uniform across
    /// formats) and optional de-duplication of gene labels.
    fn finalize_labels(&self, metadata: &mut InputMetadata) {
        let report = &mut metadata.report;
        let transform = |labels: &mut [String], originals: &mut Vec<(usize, String)>| {
            if !self.options.strip_ensembl_versions && !self.options.make_gene_labels_unique {
                return (0, 0, 0);
            }
            let original = labels.to_vec();
            let before = duplicates(labels).len();
            let mut stripped = 0;
            if self.options.strip_ensembl_versions {
                for label in labels.iter_mut() {
                    let len = strip_ensembl_version(label).len();
                    if len != label.len() {
                        label.truncate(len);
                        stripped += 1;
                    }
                }
            }
            let collisions = duplicates(labels).len().saturating_sub(before);
            let renamed = if self.options.make_gene_labels_unique {
                make_labels_unique(labels)
            } else {
                0
            };
            originals.extend(
                original
                    .into_iter()
                    .enumerate()
                    .filter(|(i, v)| *v != labels[*i]),
            );
            (stripped, renamed, collisions)
        };
        let ids = &mut metadata.gene_ids;
        report.duplicate_gene_ids = if self.options.strip_ensembl_versions {
            duplicates(
                &ids.iter()
                    .map(|id| strip_ensembl_version(id).to_owned())
                    .collect::<Vec<_>>(),
            )
        } else {
            duplicates(ids)
        };
        let (stripped, renamed, collisions) = transform(ids, &mut report.original_gene_ids);
        report.normalized_id_collisions = collisions;
        report.renamed_gene_ids = renamed;
        let (symbols, renamed, _) = transform(
            &mut metadata.gene_symbols,
            &mut report.original_gene_symbols,
        );
        report.stripped_ensembl_versions = stripped + symbols;
        report.renamed_symbols = renamed;
        report.duplicate_barcodes = duplicates(&metadata.barcodes);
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

    fn apply_feature_filter<T: crate::Scalar>(
        &self,
        metadata: &mut InputMetadata,
        matrix: &mut SoaCscMatrix<T>,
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
        matrix
            .compact_rows(&keep)
            .map_err(|e| e.with_path(self.input.clone()))?;
        Self::filter_labels(metadata, &keep, matrix.n_genes());
        Ok(())
    }

    fn filter_labels(metadata: &mut InputMetadata, keep: &[bool], n: usize) {
        let filter = |v: &mut Vec<String>| {
            let mut it = keep.iter();
            v.retain(|_| it.next().copied().unwrap_or(false));
        };
        if let Some(index) = &mut metadata.var_index {
            filter(index);
        }
        filter(&mut metadata.gene_ids);
        filter(&mut metadata.gene_symbols);
        if let Some(types) = &mut metadata.feature_types {
            filter(types);
        }
        metadata.report.excluded_features = metadata.n_genes - n;
        metadata.n_genes = n;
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

#[cfg(test)]
#[path = "../tests/common/mod.rs"]
mod test_support;

#[cfg(test)]
mod tests {
    use super::{FeatureTypeFilter, Reader, ReaderOptions, test_support::temp_dir};
    use crate::model::qc_calls;

    #[test]
    fn matrix_only_skips_qc_and_metadata_reads_reuse_the_filtered_qc() {
        let dir = temp_dir("reader_qc");
        dir.file(
            "matrix.mtx",
            "%%MatrixMarket matrix coordinate integer general\n2 1 2\n1 1 2\n2 1 7\n",
        );
        dir.file(
            "features.tsv",
            "G1\tG1\tGene Expression\nG2\tG2\tAntibody Capture\n",
        );
        let reader = Reader::with_options(
            &dir,
            ReaderOptions {
                strict: true,
                feature_types: FeatureTypeFilter::GeneExpression,
                ..ReaderOptions::default()
            },
        );
        assert_eq!(reader.read_matrix().unwrap().values(), [2.0]);
        assert_eq!(qc_calls::counts(), (0, 0));

        let data = reader.read_all().unwrap();
        assert_eq!(data.metadata.stats.total_counts, 2.0);
        assert_eq!(data.metadata.marginals.cell_total_counts, [2.0]);
        assert_eq!(qc_calls::counts(), (1, 1));

        let metadata = reader.read_metadata().unwrap();
        assert_eq!(metadata.stats.total_counts, 2.0);
        assert_eq!(metadata.marginals.cell_top_fraction, [1.0]);
        assert_eq!(qc_calls::counts(), (1, 1));

        assert_eq!(reader.read_matrix().unwrap().values(), [2.0]);
        assert_eq!(qc_calls::counts(), (1, 1));
    }

    #[test]
    fn a_read_that_finishes_after_an_edit_cannot_replace_fresh_metadata() {
        let dir = temp_dir("reader_cache_refill");
        let path = dir.file("matrix.tsv", "gene\tC1\nG1\t1\n");
        let reader = Reader::new(&path);
        let old_source = reader.resolve_source().unwrap();
        let old_version = old_source.metadata_version();
        let old_metadata = reader
            .load_with_metadata(&old_source, None)
            .unwrap()
            .metadata;
        assert_eq!(old_metadata.stats.total_counts, 1.0);

        super::test_support::write(&path, "gene\tC1\nG1\t12\n");
        assert_eq!(reader.read_metadata().unwrap().stats.total_counts, 12.0);
        let calls_before = qc_calls::counts();

        reader.remember_metadata(&old_source, old_version, std::sync::Arc::new(old_metadata));
        assert_eq!(reader.read_metadata().unwrap().stats.total_counts, 12.0);
        assert_eq!(qc_calls::counts(), calls_before);
    }
}
