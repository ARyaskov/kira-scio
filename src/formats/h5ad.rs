//! H5AD (AnnData) reader.
//!
//! Supported on-disk layouts:
//!
//! * `/X` as a sparse group (`encoding-type` = `csr_matrix` / `csc_matrix`,
//!   or the legacy `h5sparse_format` attribute) or as a dense 2-D dataset.
//!   Index arrays may be int32 or int64; data may be any integer or float
//!   type (converted to `f32` by HDF5).
//! * `obs` / `var` index resolved through the group's `_index` attribute
//!   (anndata >= 0.7), with conventional names as fallback.
//! * String columns stored as variable- or fixed-length string datasets,
//!   as `nullable-string-array` groups (anndata >= 0.10) or as
//!   `categorical` groups (`codes` + `categories`).
//!
//! Strict/lenient semantics follow [`crate::model::IngestReport`]: structural
//! corruption (inconsistent `indptr`/`indices`/`data`) is always an error;
//! out-of-range indices and non-finite values are errors in strict mode and
//! are dropped and counted in lenient mode; explicit zeros and duplicate
//! coordinates are normalized and counted in both modes.

use std::path::Path;

use crate::error::ScioResult;
#[cfg(not(feature = "h5ad"))]
use crate::error::{ErrorCode, ScioError};
#[cfg(not(feature = "h5ad"))]
use crate::model::ShapeProbe;
use crate::model::{InputMetadata, SoaCscMatrix};

use crate::api::H5adSource;
use crate::limits::ReadLimits;

pub fn read_metadata(path: &Path, strict: bool) -> ScioResult<InputMetadata> {
    let (md, _) = read_all(path, strict, &H5adSource::X, ReadLimits::default())?;
    Ok(md)
}

pub fn read_matrix(path: &Path, strict: bool) -> ScioResult<SoaCscMatrix> {
    let (_, mx) = read_all(path, strict, &H5adSource::X, ReadLimits::default())?;
    Ok(mx)
}

#[cfg(not(feature = "h5ad"))]
pub(crate) fn read_all(
    path: &Path,
    _strict: bool,
    _source: &H5adSource,
    _limits: ReadLimits,
) -> ScioResult<(InputMetadata, SoaCscMatrix)> {
    Err(ScioError::new(
        ErrorCode::FeatureDisabled,
        "h5ad feature is disabled for this build",
    )
    .with_path(path.to_path_buf()))
}

#[cfg(not(feature = "h5ad"))]
pub(crate) fn read_shape(
    path: &Path,
    _source: &H5adSource,
    _limits: ReadLimits,
) -> ScioResult<ShapeProbe> {
    Err(ScioError::new(
        ErrorCode::FeatureDisabled,
        "h5ad feature is disabled for this build",
    )
    .with_path(path.to_path_buf()))
}

#[cfg(feature = "h5ad")]
pub(crate) use imp::{read_all, read_shape};

#[cfg(feature = "h5ad")]
mod imp {
    use std::path::Path;

    use hdf5::{Dataset, File, Group};
    use tracing::warn;

    use super::ReadLimits;
    use crate::api::H5adSource;
    use crate::error::{ErrorCode, ScioError, ScioResult};
    use crate::formats::hdf5_util::{
        MajorAxis, check_read_buffer, compressed_to_csc, hdf5_err, matrix_dimensions, parse_err,
        read_attr_string, read_bool_dataset, read_label_vector, read_string_dataset,
    };
    use crate::limits::check_limit;
    use crate::model::{
        IngestReport, InputMetadata, MatrixKind, MatrixStats, Provenance, ShapeProbe, SoaCscMatrix,
    };
    use crate::normalize::{normalize_barcode, normalize_gene_id, normalize_gene_symbol};

    /// Matrix location and the var group labelling its gene axis.
    fn matrix_and_var_paths(which: &H5adSource) -> (String, &'static str) {
        match which {
            H5adSource::X => ("X".to_string(), "var"),
            H5adSource::RawX => ("raw/X".to_string(), "raw/var"),
            H5adSource::Layer(name) => (format!("layers/{name}"), "var"),
        }
    }

    fn open(path: &Path) -> ScioResult<File> {
        if path
            .extension()
            .and_then(|e| e.to_str())
            .is_some_and(|e| e.eq_ignore_ascii_case("gz"))
        {
            return Err(ScioError::new(
                ErrorCode::UnsupportedFormat,
                "gzip-compressed .h5ad cannot be opened by HDF5; decompress it first",
            )
            .with_path(path.to_path_buf()));
        }
        File::open(path)
            .map_err(|e| ScioError::new(ErrorCode::Io, e.to_string()).with_path(path.to_path_buf()))
    }

    enum MatrixInput {
        Sparse(Group),
        Dense(Dataset),
    }

    impl MatrixInput {
        fn open(file: &File, matrix_path: &str, source: &Path) -> ScioResult<Self> {
            if !file.link_exists(matrix_path) {
                return Err(ScioError::new(
                    ErrorCode::MissingFile,
                    format!("requested matrix /{matrix_path} is not present in the file"),
                )
                .with_path(source));
            }
            if let Ok(group) = file.group(matrix_path) {
                return Ok(Self::Sparse(group));
            }
            if let Ok(dataset) = file.dataset(matrix_path) {
                return Ok(Self::Dense(dataset));
            }
            Err(parse_err(
                format!("/{matrix_path} is neither a group nor a dataset"),
                source,
            ))
        }

        fn shape(&self, source: &Path, limits: ReadLimits) -> ScioResult<(usize, usize)> {
            match self {
                Self::Sparse(group) => read_shape_attr(group, source, limits),
                Self::Dense(dataset) => {
                    let dims = dataset.space().map_err(|e| hdf5_err(e, source))?.shape();
                    let [cells, genes] = dims.as_slice() else {
                        return Err(parse_err(format!("{} must be 2D", dataset.name()), source));
                    };
                    limits.check_shape(*cells, *genes, source)?;
                    limits.check_dense_entries(*cells, *genes, source)?;
                    Ok((*cells, *genes))
                }
            }
        }
    }

    /// Shape from the matrix metadata plus the feature-type column; no
    /// entries are read.
    pub(crate) fn read_shape(
        path: &Path,
        which: &H5adSource,
        limits: ReadLimits,
    ) -> ScioResult<ShapeProbe> {
        let file = open(path)?;
        let (matrix_path, var_path) = matrix_and_var_paths(which);
        let (n_cells, n_genes) =
            MatrixInput::open(&file, &matrix_path, path)?.shape(path, limits)?;
        let feature_types = read_var_column(
            &file,
            var_path,
            FEATURE_TYPE_COLUMNS,
            n_genes,
            false,
            path,
            limits,
        )?;
        Ok(ShapeProbe {
            n_cells,
            n_genes,
            feature_types,
        })
    }

    /// Index column names tried when the group carries no `_index` attribute.
    const BARCODE_FALLBACKS: &[&str] = &[
        "_index", "index", "barcode", "barcodes", "cell_id", "cellid",
    ];
    const GENE_ID_FALLBACKS: &[&str] = &["_index", "index", "gene_ids", "gene_id", "feature_id"];
    /// `var` columns that may hold the 10x feature modality.
    const FEATURE_TYPE_COLUMNS: &[&str] = &["feature_types", "feature_type"];
    /// `var` columns that may hold display symbols, in preference order.
    const GENE_SYMBOL_COLUMNS: &[&str] = &[
        "gene_symbols",
        "feature_name",
        "gene_symbol",
        "gene_name",
        "symbol",
    ];

    pub(crate) fn read_all(
        path: &Path,
        strict: bool,
        which: &H5adSource,
        limits: ReadLimits,
    ) -> ScioResult<(InputMetadata, SoaCscMatrix)> {
        let file = open(path)?;
        let mut report = IngestReport::default();
        let (matrix_path, var_path) = matrix_and_var_paths(which);
        let input = MatrixInput::open(&file, &matrix_path, path)?;
        let (n_cells, n_genes) = input.shape(path, limits)?;

        let barcodes = read_index(&file, "obs", BARCODE_FALLBACKS, path, limits)?
            .into_iter()
            .enumerate()
            .map(|(i, b)| normalize_barcode(&b, i))
            .collect::<Vec<_>>();
        let gene_raw_ids = read_index(&file, var_path, GENE_ID_FALLBACKS, path, limits)?;
        let gene_symbols_raw = read_var_column(
            &file,
            var_path,
            GENE_SYMBOL_COLUMNS,
            gene_raw_ids.len(),
            strict,
            path,
            limits,
        )?;
        let feature_types = read_var_column(
            &file,
            var_path,
            FEATURE_TYPE_COLUMNS,
            gene_raw_ids.len(),
            strict,
            path,
            limits,
        )?;

        let gene_ids = gene_raw_ids
            .iter()
            .enumerate()
            .map(|(i, g)| normalize_gene_id(g, None, i))
            .collect::<Vec<_>>();
        let gene_symbols = match gene_symbols_raw {
            Some(syms) => syms
                .iter()
                .enumerate()
                .map(|(i, s)| normalize_gene_symbol(&gene_raw_ids[i], Some(s), i))
                .collect(),
            None => gene_raw_ids
                .iter()
                .enumerate()
                .map(|(i, g)| normalize_gene_symbol(g, None, i))
                .collect(),
        };

        let matrix = match input {
            MatrixInput::Sparse(group) => compressed_to_csc(
                &group,
                &matrix_path,
                sparse_layout(&group, path)?,
                n_cells,
                n_genes,
                strict,
                path,
                &mut report,
                limits,
            )?,
            MatrixInput::Dense(dataset) => read_dense_x(
                &dataset,
                (n_cells, n_genes),
                strict,
                path,
                &mut report,
                limits,
            )?,
        };
        if matrix.n_cells != barcodes.len() || matrix.n_genes != gene_ids.len() {
            return Err(ScioError::new(
                ErrorCode::DimensionMismatch,
                format!(
                    "h5ad metadata/matrix mismatch: barcodes={} genes={} matrix={}x{}",
                    barcodes.len(),
                    gene_ids.len(),
                    matrix.n_cells,
                    matrix.n_genes
                ),
            )
            .with_path(path.to_path_buf()));
        }
        let stats = MatrixStats::from_matrix(&matrix);
        crate::formats::mtx10x::log_report(path, &report);
        let metadata = InputMetadata {
            format: "h5ad".to_string(),
            n_cells: matrix.n_cells,
            n_genes: matrix.n_genes,
            gene_ids,
            gene_symbols,
            barcodes,
            stats,
            feature_types,
            marginals: Default::default(),
            report,
            provenance: Provenance {
                source_path: path.to_path_buf(),
                dialect: match read_attr_string(&file, "encoding-version", path)? {
                    Some(v) => format!("anndata-{v}"),
                    None => "anndata-legacy".to_string(),
                },
                dataset_prefix: None,
                matrix_kind: MatrixKind::from_path(path),
                matrix_source: Some(matrix_path),
            },
        };
        Ok((metadata, matrix))
    }

    /// Reads one string column of an anndata dataframe group. Missing values
    /// (nullable mask, negative categorical code) become empty strings so the
    /// caller can synthesize a label.
    fn read_string_column(
        group: &Group,
        name: &str,
        source: &Path,
        limits: ReadLimits,
    ) -> ScioResult<Vec<String>> {
        if let Ok(ds) = group.dataset(name) {
            return read_string_dataset(&ds, source, limits);
        }
        let sub = group.group(name).map_err(|_| {
            parse_err(
                format!("column {name} is neither a dataset nor a group"),
                source,
            )
        })?;
        let enc = read_attr_string(&sub, "encoding-type", source)?.unwrap_or_default();
        match enc.as_str() {
            "nullable-string-array" => {
                let values_ds = sub.dataset("values").map_err(|_| {
                    parse_err(format!("column {name}: missing values dataset"), source)
                })?;
                let mut values = read_string_dataset(&values_ds, source, limits)?;
                if let Ok(mask_ds) = sub.dataset("mask") {
                    let mask = read_bool_dataset(&mask_ds, source, limits)?;
                    if mask.len() != values.len() {
                        return Err(parse_err(
                            format!("column {name}: mask/values length mismatch"),
                            source,
                        ));
                    }
                    for (v, masked) in values.iter_mut().zip(mask) {
                        if masked {
                            v.clear();
                        }
                    }
                }
                Ok(values)
            }
            "categorical" => {
                let categories_ds = sub.dataset("categories").map_err(|_| {
                    parse_err(format!("column {name}: missing categories dataset"), source)
                })?;
                let categories = read_string_dataset(&categories_ds, source, limits)?;
                let dataset = sub.dataset("codes").map_err(|_| {
                    parse_err(format!("column {name}: missing codes dataset"), source)
                })?;
                let codes = read_label_vector::<i64>(&dataset, source, limits)?;
                let mut bytes = 0usize;
                codes
                    .into_iter()
                    .map(|c| {
                        if c < 0 {
                            return Ok(String::new());
                        }
                        let label = usize::try_from(c)
                            .ok()
                            .and_then(|index| categories.get(index))
                            .ok_or_else(|| {
                                parse_err(
                                    format!("column {name}: categorical code {c} out of range"),
                                    source,
                                )
                            })?;
                        bytes = bytes.saturating_add(label.len());
                        check_limit(
                            bytes,
                            limits.max_hdf5_dataset_bytes,
                            "HDF5 decoded label bytes",
                            source,
                        )?;
                        Ok(label.clone())
                    })
                    .collect()
            }
            other => Err(ScioError::new(
                ErrorCode::UnsupportedFormat,
                format!("column {name}: unsupported encoding-type `{other}`"),
            )
            .with_path(source.to_path_buf())),
        }
    }

    /// Resolves the index column of `obs` or `var`: the `_index` attribute
    /// first, then conventional names.
    fn read_index(
        file: &File,
        group_name: &str,
        fallbacks: &[&str],
        source: &Path,
        limits: ReadLimits,
    ) -> ScioResult<Vec<String>> {
        let group = file.group(group_name).map_err(|_| {
            ScioError::new(
                ErrorCode::UnsupportedFormat,
                format!(
                    "/{group_name} is not a group (legacy compound-dataset layout is not supported)"
                ),
            )
            .with_path(source.to_path_buf())
        })?;
        let mut candidates: Vec<String> = Vec::with_capacity(fallbacks.len() + 1);
        if let Some(name) = read_attr_string(&group, "_index", source)? {
            candidates.push(name);
        }
        for f in fallbacks {
            if !candidates.iter().any(|c| c == f) {
                candidates.push((*f).to_string());
            }
        }
        for cand in &candidates {
            if group.link_exists(cand) {
                return read_string_column(&group, cand, source, limits);
            }
        }
        Err(parse_err(
            format!("missing index column under /{group_name}; tried {candidates:?}"),
            source,
        ))
    }

    /// Reads the first present `var` string column among `candidates`. A
    /// column that exists but cannot be read or has the wrong length is an
    /// error in strict mode and is skipped with a warning otherwise.
    fn read_var_column(
        file: &File,
        var_path: &str,
        candidates: &[&str],
        n_genes: usize,
        strict: bool,
        source: &Path,
        limits: ReadLimits,
    ) -> ScioResult<Option<Vec<String>>> {
        let Ok(var) = file.group(var_path) else {
            return Ok(None);
        };
        for col in candidates {
            if !var.link_exists(col) {
                continue;
            }
            let outcome = read_string_column(&var, col, source, limits).and_then(|values| {
                if values.len() == n_genes {
                    Ok(values)
                } else {
                    Err(parse_err(
                        format!("var/{col} has {} entries, expected {n_genes}", values.len()),
                        source,
                    ))
                }
            });
            match outcome {
                Ok(values) => return Ok(Some(values)),
                Err(err) if strict || err.code == ErrorCode::ResourceLimit => return Err(err),
                Err(err) => {
                    warn!(path = %source.display(), column = col, "ignoring var column: {err}");
                }
            }
        }
        Ok(None)
    }

    // ---------------------------------------------------------------- matrix

    fn sparse_layout(group: &Group, source: &Path) -> ScioResult<MajorAxis> {
        if let Some(enc) = read_attr_string(group, "encoding-type", source)? {
            return match enc.as_str() {
                "csr_matrix" => Ok(MajorAxis::Cells),
                "csc_matrix" => Ok(MajorAxis::Genes),
                other => Err(ScioError::new(
                    ErrorCode::UnsupportedFormat,
                    format!("unsupported H5AD matrix encoding: {other}"),
                )
                .with_path(source.to_path_buf())),
            };
        }
        // anndata < 0.7 wrote `h5sparse_format` instead of `encoding-type`.
        if let Some(fmt) = read_attr_string(group, "h5sparse_format", source)? {
            return match fmt.as_str() {
                "csr" => Ok(MajorAxis::Cells),
                "csc" => Ok(MajorAxis::Genes),
                other => Err(ScioError::new(
                    ErrorCode::UnsupportedFormat,
                    format!("unsupported h5sparse_format: {other}"),
                )
                .with_path(source.to_path_buf())),
            };
        }
        Ok(MajorAxis::Cells)
    }

    fn read_shape_attr(
        group: &Group,
        source: &Path,
        limits: ReadLimits,
    ) -> ScioResult<(usize, usize)> {
        let attr = group
            .attr("shape")
            .or_else(|_| group.attr("h5sparse_shape"))
            .map_err(|_| parse_err("missing sparse matrix shape attribute", source))?;
        if attr.space().map_err(|e| hdf5_err(e, source))?.shape() != [2] {
            return Err(parse_err(
                "sparse matrix shape must contain two dimensions",
                source,
            ));
        }
        check_read_buffer(2, size_of::<i64>(), limits, source)?;
        let shape: Vec<i64> = attr.read_raw().map_err(|e| hdf5_err(e, source))?;
        matrix_dimensions(&shape, true, limits, source)
    }

    fn read_dense_x(
        dataset: &Dataset,
        shape: (usize, usize),
        strict: bool,
        source: &Path,
        report: &mut IngestReport,
        limits: ReadLimits,
    ) -> ScioResult<SoaCscMatrix> {
        // The checked shape is (cells, genes), stored row-major.
        let (n_cells, n_genes) = shape;
        let count = n_cells * n_genes;
        check_read_buffer(count, size_of::<f32>(), limits, source)?;
        let array: Vec<f32> = dataset.read_raw().map_err(|e| hdf5_err(e, source))?;
        if array.len() != count {
            return Err(parse_err(
                "dense matrix element count does not match its shape",
                source,
            ));
        }

        let mut triplets: Vec<(u32, u32, f32)> = Vec::new();
        for cell in 0..n_cells {
            for gene in 0..n_genes {
                let v = array[cell * n_genes + gene];
                if v == 0.0 {
                    continue;
                }
                if !v.is_finite() {
                    if strict {
                        return Err(ScioError::new(
                            ErrorCode::ValidationError,
                            format!("non-finite value in dense /X at ({cell}, {gene}) (use strict=false to drop)"),
                        )
                        .with_path(source.to_path_buf()));
                    }
                    report.dropped_non_finite += 1;
                    continue;
                }
                triplets.push((cell as u32, gene as u32, v));
            }
        }
        let matrix = SoaCscMatrix::from_triplets(n_cells, n_genes, triplets, strict, report)
            .map_err(|e| e.with_path(source))?;
        matrix.validate()?;
        Ok(matrix)
    }
}
