//! Reads matrix layers and feature and cell annotations from Loom HDF5 files.
//! The file layout is described at <https://linnarssonlab.org/loompy/format/>.

use std::path::Path;

use crate::api::H5adSource;
use crate::error::ScioResult;
use crate::limits::ReadLimits;
use crate::model::{InputMetadata, ShapeProbe, SoaCscMatrix};
use crate::numeric::Scalar;

pub fn read_metadata(path: &Path, strict: bool) -> ScioResult<InputMetadata> {
    super::reader(path, strict, crate::DetectedFormat::Loom).read_metadata()
}

pub fn read_matrix(path: &Path, strict: bool) -> ScioResult<SoaCscMatrix> {
    super::reader(path, strict, crate::DetectedFormat::Loom).read_matrix()
}

#[cfg(feature = "hdf5")]
pub(crate) use imp::{read_all, read_shape};

#[cfg(not(feature = "hdf5"))]
pub(crate) fn read_shape(
    path: &Path,
    _: &H5adSource,
    _: bool,
    _: ReadLimits,
) -> ScioResult<ShapeProbe> {
    Err(feature_disabled(path))
}

#[cfg(not(feature = "hdf5"))]
pub(crate) fn read_all<T: Scalar>(
    path: &Path,
    _: bool,
    _: &H5adSource,
    _: ReadLimits,
) -> ScioResult<(InputMetadata, SoaCscMatrix<T>)> {
    Err(feature_disabled(path))
}

#[cfg(not(feature = "hdf5"))]
fn feature_disabled(path: &Path) -> crate::ScioError {
    crate::ScioError::new(
        crate::ErrorCode::FeatureDisabled,
        "hdf5 feature is disabled for this build",
    )
    .with_path(path)
}

#[cfg(feature = "hdf5")]
mod imp {
    use std::path::Path;

    use hdf5::types::{FixedAscii, FixedUnicode, TypeDescriptor, VarLenAscii, VarLenUnicode};
    use hdf5::{Dataset, File, Group};

    use super::{
        H5adSource, InputMetadata, ReadLimits, Scalar, ScioResult, ShapeProbe, SoaCscMatrix,
    };
    use crate::error::{ErrorCode, ScioError};
    use crate::formats::checked_feature_types;
    use crate::formats::hdf5_util::{
        check_read_buffer, hdf5_err, parse_err, read_attr_string, read_string_dataset,
    };
    use crate::formats::{fix_length, log_report};
    use crate::limits::check_limit;
    use crate::model::{CountMismatch, IngestReport, MatrixKind, Provenance};
    use crate::normalize::{synth_barcode, synth_gene};
    use crate::numeric::read_dense;

    const FEATURE_IDS: &[&str] = &["Accession", "GeneID", "gene_ids", "gene_id", "feature_id"];
    const FEATURE_NAMES: &[&str] = &["Gene", "Name", "gene_symbols", "gene_name", "var_names"];
    const CELL_IDS: &[&str] = &["CellID", "Barcode", "barcode", "barcodes", "obs_names"];
    const FEATURE_TYPES: &[&str] = &["FeatureType", "feature_type", "feature_types"];

    struct LoomInput {
        file: File,
        matrix: Dataset,
        row_attrs: Group,
        col_attrs: Group,
        n_genes: usize,
        n_cells: usize,
    }

    impl LoomInput {
        fn open(path: &Path, which: &H5adSource, limits: ReadLimits) -> ScioResult<Self> {
            let file = File::open(path).map_err(|error| {
                ScioError::new(ErrorCode::Io, error.to_string()).with_path(path)
            })?;
            let dataset = |name: &str| -> ScioResult<Dataset> {
                if !file.link_exists(name) {
                    return Err(ScioError::new(
                        ErrorCode::MissingFile,
                        format!("Loom matrix /{name} is missing"),
                    )
                    .with_path(path));
                }
                file.dataset(name)
                    .map_err(|_| parse_err(format!("Loom /{name} must be a dataset"), path))
            };
            let main = dataset("matrix")?;
            let [n_genes, n_cells] = dims(&main, path)?;
            limits.check_shape(n_cells, n_genes, path)?;
            limits.check_dense_entries(n_cells, n_genes, path)?;
            let matrix = match which {
                H5adSource::X => main,
                H5adSource::Layer(name) if !name.is_empty() && !name.contains('/') => {
                    let matrix = dataset(&format!("layers/{name}"))?;
                    if dims(&matrix, path)? != [n_genes, n_cells] {
                        return Err(ScioError::new(
                            ErrorCode::DimensionMismatch,
                            format!(
                                "Loom layer {name} must match /matrix shape {n_genes}x{n_cells}"
                            ),
                        )
                        .with_path(path));
                    }
                    matrix
                }
                _ => {
                    return Err(ScioError::new(
                        ErrorCode::UnsupportedFormat,
                        "Loom supports the main matrix and named layers",
                    )
                    .with_path(path));
                }
            };
            let group = |name| {
                file.group(name)
                    .map_err(|_| parse_err(format!("Loom /{name} must be a group"), path))
            };
            let row_attrs = group("row_attrs")?;
            let col_attrs = group("col_attrs")?;
            Ok(Self {
                file,
                matrix,
                row_attrs,
                col_attrs,
                n_genes,
                n_cells,
            })
        }

        fn feature_types(
            &self,
            strict: bool,
            path: &Path,
            limits: ReadLimits,
            report: &mut IngestReport,
        ) -> ScioResult<Option<Vec<String>>> {
            checked_feature_types(
                read_column(&self.row_attrs, FEATURE_TYPES, path, limits)
                    .map(|column| column.map(|(_, values)| values)),
                self.n_genes,
                strict,
                path,
                report,
            )
        }
    }

    fn dims(dataset: &Dataset, path: &Path) -> ScioResult<[usize; 2]> {
        let shape = dataset.space().map_err(|e| hdf5_err(e, path))?.shape();
        <[usize; 2]>::try_from(shape).map_err(|_| {
            parse_err(
                format!("Loom {} must be two-dimensional", dataset.name()),
                path,
            )
        })
    }

    pub(crate) fn read_shape(
        path: &Path,
        which: &H5adSource,
        strict: bool,
        limits: ReadLimits,
    ) -> ScioResult<ShapeProbe> {
        let input = LoomInput::open(path, which, limits)?;
        Ok(ShapeProbe {
            n_cells: input.n_cells,
            n_genes: input.n_genes,
            feature_types: input.feature_types(
                strict,
                path,
                limits,
                &mut IngestReport::default(),
            )?,
        })
    }

    pub(crate) fn read_all<T: Scalar>(
        path: &Path,
        strict: bool,
        which: &H5adSource,
        limits: ReadLimits,
    ) -> ScioResult<(InputMetadata, SoaCscMatrix<T>)> {
        let input = LoomInput::open(path, which, limits)?;
        let mut report = IngestReport::default();
        let ids = read_column(&input.row_attrs, FEATURE_IDS, path, limits)?;
        let names = read_column(&input.row_attrs, FEATURE_NAMES, path, limits)?;
        let ids = resolve_labels(
            ids.or_else(|| names.clone()),
            input.n_genes,
            strict,
            "feature ID",
            path,
            synth_gene,
        )?;
        let names = if names.is_none() {
            Labels {
                values: ids.values.clone(),
                source: ids.source,
                ..Labels::default()
            }
        } else {
            resolve_labels(names, input.n_genes, strict, "feature name", path, |idx| {
                ids.values[idx].clone()
            })?
        };
        let cells = resolve_labels(
            read_column(&input.col_attrs, CELL_IDS, path, limits)?,
            input.n_cells,
            strict,
            "cell ID",
            path,
            synth_barcode,
        )?;
        report.relabeled_genes = ids.repaired_length;
        report.relabeled_gene_symbols = names.repaired_length;
        report.relabeled_barcodes = cells.repaired_length;
        report.synthesized_gene_ids = ids.filled - missing_labels(ids.repaired_length);
        report.substituted_symbols = names.filled;
        report.synthesized_barcodes = cells.filled - missing_labels(cells.repaired_length);
        let feature_types = input.feature_types(strict, path, limits, &mut report)?;
        let dialect = version(&input.file, path, limits)?.map_or_else(
            || "loom-legacy".to_string(),
            |version| format!("loom-{version}"),
        );
        let matrix = read_csc(&input, strict, &mut report, path, limits)?;
        log_report(path, &report);
        Ok((
            InputMetadata {
                format: "loom".to_string(),
                n_genes: input.n_genes,
                n_cells: input.n_cells,
                gene_ids: ids.values,
                gene_symbols: names.values,
                barcodes: cells.values,
                feature_types,
                report,
                provenance: Provenance {
                    source_path: path.to_path_buf(),
                    dialect,
                    matrix_kind: MatrixKind::from_path(path),
                    matrix_source: Some(input.matrix.name().trim_start_matches('/').to_owned()),
                    gene_id_column: ids.source.map(str::to_owned),
                    gene_symbol_column: names.source.map(str::to_owned),
                    ..Provenance::default()
                },
                ..InputMetadata::default()
            },
            matrix,
        ))
    }

    // Reader accounts for labels added when extending a whole axis.
    fn missing_labels(mismatch: Option<CountMismatch>) -> usize {
        mismatch.map_or(0, |m| m.expected.saturating_sub(m.found))
    }

    type LabelColumn = (&'static str, Vec<String>);

    fn read_column(
        group: &Group,
        names: &[&'static str],
        path: &Path,
        limits: ReadLimits,
    ) -> ScioResult<Option<LabelColumn>> {
        names
            .iter()
            .copied()
            .find(|name| group.link_exists(name))
            .map(|name| {
                let dataset = group.dataset(name).map_err(|_| {
                    parse_err(
                        format!("Loom {}/{name} must be a dataset", group.name()),
                        path,
                    )
                })?;
                Ok((name, read_string_dataset(&dataset, path, limits)?))
            })
            .transpose()
    }

    #[derive(Default)]
    struct Labels {
        values: Vec<String>,
        source: Option<&'static str>,
        repaired_length: Option<CountMismatch>,
        filled: usize,
    }

    fn resolve_labels(
        column: Option<LabelColumn>,
        len: usize,
        strict: bool,
        label: &'static str,
        path: &Path,
        fallback: impl Fn(usize) -> String,
    ) -> ScioResult<Labels> {
        let Some((source, mut values)) = column else {
            return Ok(Labels {
                values: (0..len).map(fallback).collect(),
                filled: len,
                ..Labels::default()
            });
        };
        let repaired_length = fix_length(&mut values, len, strict, label, path, |_| String::new())?;
        let mut filled = 0;
        for (index, value) in values.iter_mut().enumerate() {
            if value.trim().is_empty() {
                if strict {
                    return Err(ScioError::new(
                        ErrorCode::ValidationError,
                        format!("empty Loom {label} at position {}", index + 1),
                    )
                    .with_path(path));
                }
                *value = fallback(index);
                filled += 1;
            }
        }
        Ok(Labels {
            values,
            source: Some(source),
            repaired_length,
            filled,
        })
    }

    fn version(file: &File, path: &Path, limits: ReadLimits) -> ScioResult<Option<String>> {
        const NAME: &str = "LOOM_SPEC_VERSION";
        if !file.link_exists("attrs") {
            return read_attr_string(file, NAME, path);
        }
        let group = file.group("attrs").map_err(|e| hdf5_err(e, path))?;
        if !group.link_exists(NAME) {
            return read_attr_string(file, NAME, path);
        }
        let dataset = group.dataset(NAME).map_err(|e| hdf5_err(e, path))?;
        let descriptor = dataset
            .dtype()
            .and_then(|dtype| dtype.to_descriptor())
            .map_err(|e| hdf5_err(e, path))?;
        fn scalar<T: hdf5::H5Type>(
            dataset: &Dataset,
            path: &Path,
            limits: ReadLimits,
            as_str: impl FnOnce(&T) -> &str,
        ) -> ScioResult<String> {
            check_read_buffer(1, size_of::<T>(), limits, path)?;
            let value = dataset.read_scalar::<T>().map_err(|e| hdf5_err(e, path))?;
            let value = as_str(&value);
            check_limit(
                value.len(),
                limits.max_hdf5_dataset_bytes,
                "Loom version bytes",
                path,
            )?;
            Ok(value.to_owned())
        }
        let value = match descriptor {
            TypeDescriptor::VarLenUnicode => scalar(&dataset, path, limits, VarLenUnicode::as_str),
            TypeDescriptor::VarLenAscii => scalar(&dataset, path, limits, VarLenAscii::as_str),
            TypeDescriptor::FixedUnicode(n) if n <= 32 => {
                scalar(&dataset, path, limits, FixedUnicode::<32>::as_str)
            }
            TypeDescriptor::FixedAscii(n) if n <= 32 => {
                scalar(&dataset, path, limits, FixedAscii::<32>::as_str)
            }
            _ => return Err(parse_err("Loom version must be a scalar string", path)),
        }?;
        Ok(Some(value))
    }

    fn read_csc<T: Scalar>(
        input: &LoomInput,
        strict: bool,
        report: &mut IngestReport,
        path: &Path,
        limits: ReadLimits,
    ) -> ScioResult<SoaCscMatrix<T>> {
        const TARGET_BLOCK_BYTES: usize = 8 * 1024 * 1024;

        let dataset = &input.matrix;
        let (n_genes, n_cells) = (input.n_genes, input.n_cells);
        let mut col_ptr = Vec::with_capacity(n_cells + 1);
        let mut row_idx = Vec::new();
        let mut values = Vec::new();
        col_ptr.push(0);
        if n_cells == 0 || n_genes == 0 {
            col_ptr.resize(n_cells + 1, 0);
            return SoaCscMatrix::try_from_csc(n_cells, n_genes, col_ptr, row_idx, values)
                .map_err(|e| e.with_path(path));
        }

        let source_bytes = dataset.dtype().map_err(|e| hdf5_err(e, path))?.size();
        let item_bytes = source_bytes.max(size_of::<T>()).max(size_of::<u64>());
        check_read_buffer(1, item_bytes, limits, path)?;
        let budget = TARGET_BLOCK_BYTES.min(limits.max_hdf5_dataset_bytes) / item_bytes;
        let gene_block = budget.min(n_genes);
        let mut cell_block = (budget / gene_block).min(n_cells);
        if let Some(chunk) = dataset.chunk().and_then(|shape| shape.get(1).copied())
            && (1..=cell_block).contains(&chunk)
        {
            cell_block -= cell_block % chunk;
        }
        let matrix_name = dataset.name();
        let append = |gene: usize,
                      cell: usize,
                      value: T,
                      report: &mut IngestReport,
                      row_idx: &mut Vec<u32>,
                      values: &mut Vec<T>|
         -> ScioResult<()> {
            if !value.is_finite() {
                if strict {
                    return Err(ScioError::new(
                        ErrorCode::ValidationError,
                        format!("non-finite value in Loom {matrix_name} at ({gene}, {cell})"),
                    )
                    .with_path(path));
                }
                report.dropped_non_finite += 1;
            } else if value != T::default() {
                row_idx.push(gene as u32);
                values.push(value);
            }
            Ok(())
        };

        for cell in (0..n_cells).step_by(cell_block) {
            let end = cell + cell_block.min(n_cells - cell);
            if gene_block == n_genes {
                let block = read_dense::<T>(dataset, 0..n_genes, cell..end, strict, report, path)?;
                for offset in 0..(end - cell) {
                    for (gene, &value) in block.iter().skip(offset).step_by(end - cell).enumerate()
                    {
                        append(
                            gene,
                            cell + offset,
                            value,
                            report,
                            &mut row_idx,
                            &mut values,
                        )?;
                    }
                    col_ptr.push(row_idx.len() as u64);
                }
            } else {
                // A column larger than the input budget is read in row slices.
                debug_assert_eq!(end, cell + 1);
                for gene in (0..n_genes).step_by(gene_block) {
                    let last = gene + gene_block.min(n_genes - gene);
                    let block =
                        read_dense::<T>(dataset, gene..last, cell..end, strict, report, path)?;
                    for (offset, value) in block.into_iter().enumerate() {
                        append(
                            gene + offset,
                            cell,
                            value,
                            report,
                            &mut row_idx,
                            &mut values,
                        )?;
                    }
                }
                col_ptr.push(row_idx.len() as u64);
            }
        }
        SoaCscMatrix::try_from_csc(n_cells, n_genes, col_ptr, row_idx, values)
            .map_err(|e| e.with_path(path))
    }
}
