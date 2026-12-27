//! Dense TSV/CSV reader (BD Rhapsody WTA and similar).
//!
//! Auto-detects row-major vs cell-major orientation. Duplicates are kept in
//! insertion order; a `tracing::warn!` is emitted regardless of strict mode.

use std::path::Path;

use crate::error::{ErrorCode, ScioError, ScioResult};
use crate::limits::ReadLimits;
use crate::model::{IngestReport, InputMetadata, MatrixKind, Provenance, ShapeProbe, SoaCscMatrix};
use crate::normalize::{normalize_barcode, normalize_gene_id, normalize_gene_symbol};

mod records;
use records::{Record, Records};

/// How to handle absent or empty measurement fields in dense tables.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
#[non_exhaustive]
pub enum MissingValuePolicy {
    /// Reject missing measurements in both strict and lenient mode.
    #[default]
    Reject,
    /// Treat missing measurements as zero and count them in the ingest report.
    /// Use only for sources that document this convention.
    TreatAsZero,
}

/// Orientation of the input table.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
#[non_exhaustive]
pub enum DenseOrientation {
    /// Infer cell-major layout from a known cell header. Otherwise use gene-major layout.
    #[default]
    Auto,
    /// Rows are genes and the numeric columns are cells.
    GenesByCells,
    /// Rows are cells and the numeric columns are genes.
    CellsByGenes,
}

/// Whether the header has a field for the row labels.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
#[non_exhaustive]
pub enum DenseRowLabelHeader {
    /// Recognize known row label headers or require a complete first data row
    /// with one additional field for an omitted corner.
    #[default]
    Auto,
    /// The first header field names the row label column.
    Present,
    /// The header contains only the numeric column labels.
    Omitted,
}

/// Parsing options specific to dense CSV and TSV inputs.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct DenseOptions {
    pub missing_values: MissingValuePolicy,
    pub orientation: DenseOrientation,
    pub row_label_header: DenseRowLabelHeader,
}

pub fn read_metadata(path: &Path, strict: bool) -> ScioResult<InputMetadata> {
    super::reader(path, strict, crate::DetectedFormat::DenseTsvCsv).read_metadata()
}
pub fn read_matrix(path: &Path, strict: bool) -> ScioResult<SoaCscMatrix> {
    super::reader(path, strict, crate::DetectedFormat::DenseTsvCsv).read_matrix()
}

/// Single-pass entry point used by [`Reader::read_all`].
pub(crate) fn parse_dense_full<T: crate::Scalar>(
    path: &Path,
    strict: bool,
    limits: ReadLimits,
    options: DenseOptions,
) -> ScioResult<(InputMetadata, SoaCscMatrix<T>)> {
    let parsed = parse_dense(path, strict, limits, options)?;
    let metadata = InputMetadata {
        var_index: None,
        format: "dense_tsv_csv".to_string(),
        n_cells: parsed.barcodes.len(),
        n_genes: parsed.gene_ids.len(),
        gene_ids: parsed.gene_ids,
        gene_symbols: parsed.gene_symbols,
        barcodes: parsed.barcodes,
        stats: Default::default(),
        feature_types: None,
        marginals: Default::default(),
        report: parsed.report,
        provenance: Provenance {
            expression_scale: Default::default(),
            scale_evidence: Default::default(),
            source_path: path.to_path_buf(),
            dialect: if parsed.cell_major {
                "dense-cell-major"
            } else {
                "dense-gene-major"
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
    Ok((metadata, parsed.matrix))
}

pub(crate) fn read_shape(
    path: &Path,
    limits: ReadLimits,
    options: DenseOptions,
) -> ScioResult<ShapeProbe> {
    let mut records = Records::open(path, limits)?;
    let (header, _) = read_header(&mut records, options, path, limits)?;
    let mut data_lines = 0;
    while let Some(row) = records.next()? {
        data_lines += 1;
        limits.check_shape(data_lines, header.width, path)?;
        limits.check_dense_entries(data_lines, header.width, path)?;
        check_dense_row(&row, &header, data_lines, path, options)?;
        if options.missing_values == MissingValuePolicy::Reject
            && let Some(offset) = row
                .fields()
                .skip(1)
                .position(|field| field.trim().is_empty())
        {
            return Err(missing_value_error(path, row.line, offset + 2));
        }
    }
    check_nonempty(data_lines, path)?;
    let (n_cells, n_genes) = if header.cell_major {
        (data_lines, header.width)
    } else {
        (header.width, data_lines)
    };
    Ok(ShapeProbe {
        n_cells,
        n_genes,
        feature_types: None,
    })
}

#[derive(Debug)]
struct ParsedDense<T> {
    gene_ids: Vec<String>,
    gene_symbols: Vec<String>,
    barcodes: Vec<String>,
    matrix: SoaCscMatrix<T>,
    report: IngestReport,
    cell_major: bool,
}

fn parse_dense<T: crate::Scalar>(
    path: &Path,
    strict: bool,
    limits: ReadLimits,
    options: DenseOptions,
) -> ScioResult<ParsedDense<T>> {
    let mut records = Records::open(path, limits)?;
    let (header, header_record) = read_header(&mut records, options, path, limits)?;
    let cell_major = header.cell_major;
    let mut gene_ids = Vec::<String>::new();
    let mut gene_symbols = Vec::<String>::new();
    let mut barcodes = Vec::<String>::new();
    let mut report = IngestReport::default();
    let labels = header_record.fields().skip(usize::from(header.skip_corner));
    if cell_major {
        for (index, label) in labels.enumerate() {
            report.synthesized_gene_ids += usize::from(label.trim().is_empty());
            gene_ids.push(normalize_gene_id(label, None, index));
            gene_symbols.push(normalize_gene_symbol(label, None, index));
        }
    } else {
        for (index, label) in labels.enumerate() {
            report.synthesized_barcodes += usize::from(label.trim().is_empty());
            barcodes.push(normalize_barcode(label, index));
        }
    }
    // (cell, gene, value) triplets, sorted into CSC at the end.
    let mut triplets: Vec<(u32, u32, T)> = Vec::new();

    let width = header.width;

    while let Some(row) = records.next()? {
        let row_index = if cell_major {
            barcodes.len()
        } else {
            gene_ids.len()
        };
        limits.check_shape(row_index + 1, width, path)?;
        limits.check_dense_entries(row_index + 1, width, path)?;
        check_dense_row(&row, &header, row_index + 1, path, options)?;
        let mut tokens = row.fields().map(str::trim);
        let row_label = tokens.next().unwrap_or_default();
        if cell_major {
            report.synthesized_barcodes += usize::from(row_label.trim().is_empty());
            barcodes.push(normalize_barcode(row_label, row_index));
        } else {
            report.synthesized_gene_ids += usize::from(row_label.trim().is_empty());
            gene_ids.push(normalize_gene_id(row_label, None, row_index));
            gene_symbols.push(normalize_gene_symbol(row_label, None, row_index));
        }
        for column_index in 0..width {
            let token = tokens.next().unwrap_or_default();
            match parse_value(
                token,
                path,
                row.line,
                column_index + 2,
                strict,
                options,
                &mut report,
            )? {
                ValueOutcome::Zero => {}
                ValueOutcome::Missing => report.missing_values += 1,
                ValueOutcome::NonFinite => report.dropped_non_finite += 1,
                ValueOutcome::Finite(value) => {
                    let (cell, gene) = if cell_major {
                        (row_index, column_index)
                    } else {
                        (column_index, row_index)
                    };
                    triplets.push((cell as u32, gene as u32, value));
                }
            }
        }
    }

    check_nonempty(gene_ids.len().min(barcodes.len()), path)?;
    report.bom_stripped = records.bom_stripped();

    // Coordinates are unique by construction (each gene/cell label maps to
    // its own index even when labels repeat), so no merging happens here.
    let matrix = SoaCscMatrix::from_triplets(
        barcodes.len(),
        gene_ids.len(),
        triplets,
        strict,
        &mut report,
    )
    .map_err(|e| e.with_path(path))?;
    crate::formats::log_report(path, &report);

    Ok(ParsedDense {
        gene_ids,
        gene_symbols,
        barcodes,
        matrix,
        report,
        cell_major,
    })
}

enum ValueOutcome<T> {
    Zero,
    Missing,
    NonFinite,
    Finite(T),
}

fn parse_value<T: crate::Scalar>(
    token: &str,
    path: &Path,
    line: usize,
    col: usize,
    strict: bool,
    options: DenseOptions,
    report: &mut IngestReport,
) -> ScioResult<ValueOutcome<T>> {
    if token.is_empty() {
        return match options.missing_values {
            MissingValuePolicy::Reject => Err(missing_value_error(path, line, col)),
            MissingValuePolicy::TreatAsZero => Ok(ValueOutcome::Missing),
        };
    }
    let val = crate::numeric::token::<T>(token, false, strict, report).map_err(|e| {
        ScioError::new(e.code, format!("line {line} col {col}: {}", e.message)).with_path(path)
    })?;
    if !val.is_finite() {
        if strict {
            return Err(ScioError::new(
                ErrorCode::ValidationError,
                format!(
                    "line {} col {}: non-finite value `{}` (use strict=false to ignore)",
                    line, col, token
                ),
            )
            .with_path(path.to_path_buf()));
        }
        return Ok(ValueOutcome::NonFinite);
    }
    if val == T::default() {
        Ok(ValueOutcome::Zero)
    } else {
        Ok(ValueOutcome::Finite(val))
    }
}

struct DenseHeader {
    width: usize,
    cell_major: bool,
    skip_corner: bool,
    check_omitted_corner: bool,
}

fn read_header<'a>(
    records: &'a mut Records<'_>,
    options: DenseOptions,
    path: &Path,
    limits: ReadLimits,
) -> ScioResult<(DenseHeader, Record<'a>)> {
    let header = records.next()?.ok_or_else(|| {
        ScioError::new(ErrorCode::ParseError, "dense input has no header").with_path(path)
    })?;
    let first = header.fields().next().map(str::trim).unwrap_or_default();
    let cell_header = first_col_looks_like_cell_header(Some(first));
    let known_corner = cell_header
        || first_col_looks_like_gene_header(Some(first))
        || first.eq_ignore_ascii_case("id")
        || first.is_empty();
    let cell_major = match options.orientation {
        DenseOrientation::Auto => {
            cell_header && options.row_label_header != DenseRowLabelHeader::Omitted
        }
        DenseOrientation::GenesByCells => false,
        DenseOrientation::CellsByGenes => true,
    };
    let skip_corner = match options.row_label_header {
        DenseRowLabelHeader::Auto => known_corner,
        DenseRowLabelHeader::Present => true,
        DenseRowLabelHeader::Omitted => false,
    };
    let width = header.len() - usize::from(skip_corner);
    limits.check_shape(0, width, path)?;
    if width == 0 {
        let missing = if cell_major { "genes" } else { "barcodes" };
        return Err(ScioError::new(
            ErrorCode::ParseError,
            format!("dense header has no {missing}"),
        )
        .with_path(path));
    }
    Ok((
        DenseHeader {
            width,
            cell_major,
            skip_corner,
            check_omitted_corner: options.row_label_header == DenseRowLabelHeader::Auto
                && !known_corner,
        },
        header,
    ))
}

fn check_dense_row(
    row: &Record<'_>,
    header: &DenseHeader,
    row_number: usize,
    path: &Path,
    options: DenseOptions,
) -> ScioResult<()> {
    if row_number == 1 && header.check_omitted_corner && row.len() <= header.width {
        return Err(ScioError::new(
            ErrorCode::ParseError,
            format!(
                "line {}: ambiguous row label header; set DenseOptions::row_label_header to Present or Omitted",
                row.line,
            ),
        )
        .with_path(path));
    }
    check_row_width(row.len(), header.width, path, row.line, options)
}

fn check_nonempty(axis_length: usize, path: &Path) -> ScioResult<()> {
    if axis_length == 0 {
        return Err(
            ScioError::new(ErrorCode::ValidationError, "empty dense matrix").with_path(path),
        );
    }
    Ok(())
}

fn check_row_width(
    actual: usize,
    width: usize,
    path: &Path,
    line: usize,
    options: DenseOptions,
) -> ScioResult<()> {
    let expected = width + 1;
    if actual > expected
        || (actual < expected && options.missing_values == MissingValuePolicy::Reject)
    {
        return Err(ScioError::new(
            ErrorCode::ParseError,
            format!("line {line}: expected {expected} columns, got {actual}"),
        )
        .with_path(path));
    }
    Ok(())
}

fn missing_value_error(path: &Path, line: usize, col: usize) -> ScioError {
    ScioError::new(
        ErrorCode::ParseError,
        format!("line {line} col {col}: missing measurement"),
    )
    .with_path(path)
}

/// Header labels that mark a gene-major (genes-as-rows) table. The first
/// header cell names the row-label column; the remaining cells are barcodes.
fn first_col_looks_like_gene_header(v: Option<&str>) -> bool {
    let Some(v) = v else { return false };
    matches!(
        v.trim().to_ascii_lowercase().as_str(),
        "gene"
            | "genes"
            | "gene_id"
            | "geneid"
            | "gene_name"
            | "genename"
            | "gene_symbol"
            | "genesymbol"
            | "symbol"
            | "feature"
            | "features"
            | "feature_id"
            | "feature_name"
            | "ensembl_id"
            | "var_names"
    )
}

/// Header labels that mark a cell-major (cells-as-rows) table. `cell_index`
/// is the first column of BD Rhapsody `*_MolsPerCell.csv` output.
fn first_col_looks_like_cell_header(v: Option<&str>) -> bool {
    let Some(v) = v else { return false };
    matches!(
        v.trim().to_ascii_lowercase().as_str(),
        "barcode"
            | "barcodes"
            | "cell"
            | "cells"
            | "cell_id"
            | "cellid"
            | "cell_index"
            | "cellindex"
            | "cell_barcode"
            | "cellbarcode"
            | "obs_names"
    )
}
