//! 10x Genomics Cell Ranger HDF5 matrix reader
//! (`filtered_feature_bc_matrix.h5`, `raw_feature_bc_matrix.h5`).
//!
//! Cell Ranger >= 3 stores a single `/matrix` group: `barcodes`, `data`,
//! `indices`, `indptr`, `shape` (`[n_features, n_barcodes]`) and a
//! `features` subgroup with `id`, `name`, `feature_type` and per-tag columns.
//! Cell Ranger 2 stores one group per reference genome with `genes` and
//! `gene_names` instead of `features`. The matrix is CSC over barcodes,
//! i.e. already in the crate's canonical orientation.
//!
//! Requires the `tenx-h5` feature.

use std::path::Path;

use crate::error::ScioResult;
#[cfg(not(feature = "tenx-h5"))]
use crate::error::{ErrorCode, ScioError};
use crate::limits::ReadLimits;
#[cfg(not(feature = "tenx-h5"))]
use crate::model::ShapeProbe;
use crate::model::{InputMetadata, SoaCscMatrix};

pub fn read_metadata(path: &Path, strict: bool) -> ScioResult<InputMetadata> {
    super::reader(path, strict, crate::DetectedFormat::TenxH5).read_metadata()
}
pub fn read_matrix(path: &Path, strict: bool) -> ScioResult<SoaCscMatrix> {
    super::reader(path, strict, crate::DetectedFormat::TenxH5).read_matrix()
}

#[cfg(not(feature = "tenx-h5"))]
pub(crate) fn read_all<T: crate::Scalar>(
    path: &Path,
    _strict: bool,
    _limits: ReadLimits,
) -> ScioResult<(InputMetadata, SoaCscMatrix<T>)> {
    Err(ScioError::new(
        ErrorCode::FeatureDisabled,
        "tenx-h5 feature is disabled for this build",
    )
    .with_path(path.to_path_buf()))
}

#[cfg(not(feature = "tenx-h5"))]
pub(crate) fn read_shape(
    path: &Path,
    _strict: bool,
    _limits: ReadLimits,
) -> ScioResult<ShapeProbe> {
    Err(ScioError::new(
        ErrorCode::FeatureDisabled,
        "tenx-h5 feature is disabled for this build",
    )
    .with_path(path.to_path_buf()))
}

#[cfg(feature = "tenx-h5")]
pub(crate) use imp::{read_all, read_shape};

#[cfg(feature = "tenx-h5")]
mod imp {
    use std::path::Path;

    use hdf5::{File, Group};

    use super::ReadLimits;
    use crate::error::{ErrorCode, ScioError, ScioResult};
    use crate::formats::checked_feature_types;
    use crate::formats::hdf5_util::{
        MajorAxis, check_read_buffer, compressed_to_csc, hdf5_err, matrix_dimensions, parse_err,
        read_string_dataset, vector_len,
    };
    use crate::formats::{fix_length, log_report};
    use crate::model::{
        IngestReport, InputMetadata, MatrixKind, Provenance, ShapeProbe, SoaCscMatrix,
    };
    use crate::normalize::{
        normalize_barcode, normalize_gene_id, normalize_gene_symbol, synth_barcode,
    };

    fn open(path: &Path) -> ScioResult<File> {
        File::open(path)
            .map_err(|e| ScioError::new(ErrorCode::Io, e.to_string()).with_path(path.to_path_buf()))
    }

    fn read_dims(
        group: &Group,
        label: &str,
        path: &Path,
        limits: ReadLimits,
    ) -> ScioResult<(usize, usize)> {
        let dataset = group
            .dataset("shape")
            .map_err(|_| parse_err(format!("missing {label}/shape"), path))?;
        if vector_len(&dataset, path)? != 2 {
            return Err(parse_err(
                format!("{label}/shape must contain two dimensions"),
                path,
            ));
        }
        check_read_buffer(2, size_of::<i64>(), limits, path)?;
        let shape: Vec<i64> = dataset.read_raw().map_err(|e| hdf5_err(e, path))?;
        matrix_dimensions(&shape, false, limits, path)
    }

    fn read_feature_types(
        features: &Group,
        path: &Path,
        limits: ReadLimits,
    ) -> ScioResult<Option<Vec<String>>> {
        if !features.link_exists("feature_type") {
            return Ok(None);
        }
        let ds = features.dataset("feature_type").map_err(|_| {
            parse_err(
                format!("{}/feature_type is not a dataset", features.name()),
                path,
            )
        })?;
        read_string_dataset(&ds, path, limits).map(Some)
    }

    /// Shape from the `shape` dataset plus feature types; no entries read.
    pub(crate) fn read_shape(
        path: &Path,
        strict: bool,
        limits: ReadLimits,
    ) -> ScioResult<ShapeProbe> {
        let file = open(path)?;
        let (group, label) = locate_matrix_group(&file, path)?;
        let (n_cells, n_genes) = read_dims(&group, &label, path, limits)?;
        let column = match group.group("features") {
            Ok(features) => read_feature_types(&features, path, limits),
            Err(_) => Ok(None),
        };
        let feature_types =
            checked_feature_types(column, n_genes, strict, path, &mut IngestReport::default())?;
        Ok(ShapeProbe {
            n_cells,
            n_genes,
            feature_types,
        })
    }

    pub(crate) fn read_all<T: crate::Scalar>(
        path: &Path,
        strict: bool,
        limits: ReadLimits,
    ) -> ScioResult<(InputMetadata, SoaCscMatrix<T>)> {
        let file = open(path)?;
        let mut report = IngestReport::default();

        let (group, label) = locate_matrix_group(&file, path)?;
        let strings = |name: &str| -> ScioResult<Vec<String>> {
            let ds = group
                .dataset(name)
                .map_err(|_| parse_err(format!("missing {label}/{name}"), path))?;
            read_string_dataset(&ds, path, limits)
        };

        let (n_cells, n_genes) = read_dims(&group, &label, path, limits)?;

        let mut barcodes: Vec<String> = strings("barcodes")?
            .into_iter()
            .enumerate()
            .map(|(i, b)| {
                report.synthesized_barcodes += usize::from(b.trim().is_empty());
                normalize_barcode(&b, i)
            })
            .collect();

        let (raw_ids, raw_names, feature_types) = if group.link_exists("features") {
            let features = group
                .group("features")
                .map_err(|_| parse_err(format!("{label}/features is not a group"), path))?;
            let read = |name: &str| -> ScioResult<Vec<String>> {
                let ds = features
                    .dataset(name)
                    .map_err(|_| parse_err(format!("missing {label}/features/{name}"), path))?;
                read_string_dataset(&ds, path, limits)
            };
            let ids = read("id")?;
            let names = if features.link_exists("name") {
                read("name")?
            } else {
                ids.clone()
            };
            (ids, names, read_feature_types(&features, path, limits))
        } else {
            // Cell Ranger 2 layout.
            let ids = strings("genes")?;
            let names = if group.link_exists("gene_names") {
                strings("gene_names")?
            } else {
                ids.clone()
            };
            (ids, names, Ok(None))
        };
        if raw_names.len() != raw_ids.len() {
            return Err(parse_err(
                format!(
                    "{label}: {} feature ids but {} feature names",
                    raw_ids.len(),
                    raw_names.len()
                ),
                path,
            ));
        }
        report.synthesized_gene_ids = raw_ids.iter().filter(|v| v.trim().is_empty()).count();
        report.substituted_symbols = raw_names.iter().filter(|v| v.trim().is_empty()).count();
        let mut gene_ids: Vec<String> = raw_ids
            .iter()
            .zip(&raw_names)
            .enumerate()
            .map(|(i, (id, name))| normalize_gene_id(id, Some(name), i))
            .collect();
        let mut gene_symbols: Vec<String> = raw_ids
            .iter()
            .zip(&raw_names)
            .enumerate()
            .map(|(i, (id, name))| normalize_gene_symbol(id, Some(name), i))
            .collect();

        report.relabeled_genes = fix_length(&mut gene_ids, n_genes, strict, "gene", path, |i| {
            normalize_gene_id("", None, i)
        })?;
        report.relabeled_gene_symbols = fix_length(
            &mut gene_symbols,
            n_genes,
            strict,
            "gene_symbol",
            path,
            |i| normalize_gene_symbol("", None, i),
        )?;
        report.relabeled_barcodes = fix_length(
            &mut barcodes,
            n_cells,
            strict,
            "barcode",
            path,
            synth_barcode,
        )?;

        let feature_types =
            checked_feature_types(feature_types, n_genes, strict, path, &mut report)?;

        let matrix = compressed_to_csc(
            &group,
            &label,
            MajorAxis::Cells,
            n_cells,
            n_genes,
            strict,
            path,
            &mut report,
            limits,
        )?;
        log_report(path, &report);

        let metadata = InputMetadata {
            var_index: None,
            format: "tenx_h5".to_string(),
            n_cells,
            n_genes,
            gene_ids,
            gene_symbols,
            barcodes,
            stats: Default::default(),
            feature_types,
            marginals: Default::default(),
            report,
            provenance: Provenance {
                expression_scale: Default::default(),
                scale_evidence: Default::default(),
                source_path: path.to_path_buf(),
                dialect: if label == "/matrix" {
                    "cellranger-h5-v3"
                } else {
                    "cellranger-h5-v2"
                }
                .to_string(),
                dataset_prefix: None,
                feature_path: None,
                barcode_path: None,
                matrix_kind: MatrixKind::from_path(path),
                matrix_source: None,
                gene_id_column: None,
                gene_symbol_column: None,
            },
        };
        Ok((metadata, matrix))
    }

    /// `/matrix` for Cell Ranger >= 3; otherwise the single per-genome group
    /// of the Cell Ranger 2 layout.
    fn locate_matrix_group(file: &File, source: &Path) -> ScioResult<(Group, String)> {
        if file.link_exists("matrix") {
            let g = file
                .group("matrix")
                .map_err(|_| parse_err("/matrix is not a group", source))?;
            return Ok((g, "/matrix".to_string()));
        }
        let mut genome_groups: Vec<String> = file
            .member_names()
            .map_err(|e| hdf5_err(e, source))?
            .into_iter()
            .filter(|name| {
                file.group(name)
                    .map(|g| g.link_exists("indptr") && g.link_exists("barcodes"))
                    .unwrap_or(false)
            })
            .collect();
        genome_groups.sort();
        match genome_groups.len() {
            1 => {
                let name = genome_groups.remove(0);
                let g = file.group(&name).map_err(|e| hdf5_err(e, source))?;
                Ok((g, format!("/{name}")))
            }
            0 => Err(parse_err(
                "no /matrix group and no Cell Ranger 2 genome group found",
                source,
            )),
            _ => Err(ScioError::new(
                ErrorCode::UnsupportedFormat,
                format!(
                    "multi-genome Cell Ranger 2 matrix ({}) is not supported; \
                     re-run with a single reference or export MEX",
                    genome_groups.join(", ")
                ),
            )
            .with_path(source.to_path_buf())),
        }
    }
}
