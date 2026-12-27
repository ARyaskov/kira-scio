//! Dense TSV/CSV reader (BD Rhapsody WTA and similar).
//!
//! Auto-detects row-major vs cell-major orientation. Duplicates are kept in
//! insertion order; a `tracing::warn!` is emitted regardless of strict mode.

use std::path::Path;

use super::metadata_with_stats;
use crate::error::{ErrorCode, ScioError, ScioResult};
use crate::limits::ReadLimits;
use crate::model::{IngestReport, InputMetadata, MatrixKind, Provenance, ShapeProbe, SoaCscMatrix};
use crate::normalize::{normalize_barcode, normalize_gene_id, normalize_gene_symbol, strip_bom};
use crate::text_input::TextInput;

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

/// Parsing options specific to dense CSV and TSV inputs.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct DenseOptions {
    pub missing_values: MissingValuePolicy,
}

pub fn read_metadata(path: &Path, strict: bool) -> ScioResult<InputMetadata> {
    parse_dense_full(path, strict, ReadLimits::default(), DenseOptions::default())
        .map(metadata_with_stats)
}

pub fn read_matrix(path: &Path, strict: bool) -> ScioResult<SoaCscMatrix> {
    Ok(parse_dense(path, strict, ReadLimits::default(), DenseOptions::default())?.matrix)
}

/// Single-pass entry point used by [`Reader::read_all`].
pub(crate) fn parse_dense_full(
    path: &Path,
    strict: bool,
    limits: ReadLimits,
    options: DenseOptions,
) -> ScioResult<(InputMetadata, SoaCscMatrix)> {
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

/// Dimensions from the header and the number of data lines, without
/// parsing values.
pub(crate) fn read_shape(
    path: &Path,
    limits: ReadLimits,
    options: DenseOptions,
) -> ScioResult<ShapeProbe> {
    let mut input = TextInput::open(path, limits)?;
    let mut buffer = Vec::new();
    let mut header_fields: Option<DenseHeader> = None;
    let mut data_lines = 0usize;
    let mut line_no = 0;
    while let Some(line) = input.next_str(&mut buffer)? {
        line_no += 1;
        let line = if line_no == 1 { strip_bom(line) } else { line };
        let trimmed = line.trim_end_matches(['\r', '\n']);
        if is_ignored_line(trimmed) {
            continue;
        }
        match header_fields {
            None => {
                let header = DenseHeader::parse(trimmed);
                limits.check_shape(0, header.width, path)?;
                check_header_width(&header, path)?;
                header_fields = Some(header);
            }
            Some(ref header) => {
                data_lines += 1;
                limits.check_shape(data_lines, header.width, path)?;
                limits.check_dense_entries(data_lines, header.width, path)?;
                check_row_width(
                    trimmed.split(header.delimiter).count(),
                    header.width,
                    path,
                    line_no,
                    options,
                )?;
                if options.missing_values == MissingValuePolicy::Reject
                    && let Some(offset) = trimmed
                        .split(header.delimiter)
                        .skip(1)
                        .position(|field| field.trim().is_empty())
                {
                    return Err(missing_value_error(path, line_no, offset + 2));
                }
            }
        }
    }
    let Some(header) = header_fields else {
        return Err(
            ScioError::new(ErrorCode::ParseError, "dense input has no header")
                .with_path(path.to_path_buf()),
        );
    };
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
struct ParsedDense {
    gene_ids: Vec<String>,
    gene_symbols: Vec<String>,
    barcodes: Vec<String>,
    matrix: SoaCscMatrix,
    report: IngestReport,
    cell_major: bool,
}

fn parse_dense(
    path: &Path,
    strict: bool,
    limits: ReadLimits,
    options: DenseOptions,
) -> ScioResult<ParsedDense> {
    let mut gene_ids = Vec::<String>::new();
    let mut gene_symbols = Vec::<String>::new();
    let mut barcodes = Vec::<String>::new();
    // (col, row, value) triplets, sorted into CSC at the end.
    let mut triplets: Vec<(u32, u32, f32)> = Vec::new();

    let mut report = IngestReport::default();

    let mut input = TextInput::open(path, limits)?;
    let mut buffer = Vec::new();
    let mut header_parsed = false;
    let mut cell_major = false;
    let mut delim = '\t';

    let mut line_no = 0;
    while let Some(line) = input.next_str(&mut buffer)? {
        line_no += 1;
        let line = if line_no == 1 {
            let stripped = strip_bom(line);
            report.bom_stripped |= stripped.len() != line.len();
            stripped
        } else {
            line
        };
        let trimmed = line.trim_end_matches(['\r', '\n']);
        if is_ignored_line(trimmed) {
            continue;
        }

        if !header_parsed {
            let header = DenseHeader::parse(trimmed);
            delim = header.delimiter;
            cell_major = header.cell_major;
            limits.check_shape(0, header.width, path)?;
            check_header_width(&header, path)?;
            let labels = trimmed
                .split(delim)
                .map(str::trim)
                .skip(usize::from(header.labelled));
            if cell_major {
                gene_ids.reserve(header.width);
                gene_symbols.reserve(header.width);
                for (i, label) in labels.enumerate() {
                    gene_ids.push(normalize_gene_id(label, None, i));
                    gene_symbols.push(normalize_gene_symbol(label, None, i));
                }
            } else {
                barcodes.reserve(header.width);
                for (i, label) in labels.enumerate() {
                    barcodes.push(normalize_barcode(label, i));
                }
            }
            header_parsed = true;
            continue;
        }

        let (row_index, width) = if cell_major {
            (barcodes.len(), gene_ids.len())
        } else {
            (gene_ids.len(), barcodes.len())
        };
        limits.check_shape(row_index + 1, width, path)?;
        limits.check_dense_entries(row_index + 1, width, path)?;
        let mut tokens = trimmed.split(delim).map(str::trim);
        check_row_width(tokens.clone().count(), width, path, line_no, options)?;
        let row_label = tokens.next().unwrap_or_default();
        if cell_major {
            barcodes.push(normalize_barcode(row_label, row_index));
        } else {
            gene_ids.push(normalize_gene_id(row_label, None, row_index));
            gene_symbols.push(normalize_gene_symbol(row_label, None, row_index));
        }
        for column_index in 0..width {
            let token = tokens.next().unwrap_or_default();
            match parse_value(token, path, line_no, column_index + 2, strict, options)? {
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
    crate::formats::mtx10x::log_report(path, &report);

    Ok(ParsedDense {
        gene_ids,
        gene_symbols,
        barcodes,
        matrix,
        report,
        cell_major,
    })
}

enum ValueOutcome {
    Zero,
    Missing,
    NonFinite,
    Finite(f32),
}

fn parse_value(
    token: &str,
    path: &Path,
    line: usize,
    col: usize,
    strict: bool,
    options: DenseOptions,
) -> ScioResult<ValueOutcome> {
    if token.is_empty() {
        return match options.missing_values {
            MissingValuePolicy::Reject => Err(missing_value_error(path, line, col)),
            MissingValuePolicy::TreatAsZero => Ok(ValueOutcome::Missing),
        };
    }
    let val: f32 = token.parse().map_err(|_| {
        ScioError::new(
            ErrorCode::ParseError,
            format!(
                "line {} col {}: invalid numeric token `{}`",
                line, col, token
            ),
        )
        .with_path(path.to_path_buf())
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
    if val == 0.0 {
        Ok(ValueOutcome::Zero)
    } else {
        Ok(ValueOutcome::Finite(val))
    }
}

fn detect_delimiter(line: &str) -> char {
    let commas = line.bytes().filter(|c| *c == b',').count();
    let tabs = line.bytes().filter(|c| *c == b'\t').count();
    if commas > tabs { ',' } else { '\t' }
}

struct DenseHeader {
    delimiter: char,
    cell_major: bool,
    labelled: bool,
    width: usize,
}

impl DenseHeader {
    fn parse(line: &str) -> Self {
        // These input formats use unquoted fields.
        let delimiter = detect_delimiter(line);
        let mut fields = line.split(delimiter);
        let first = fields.next().map(str::trim);
        let cell_major = first_col_looks_like_cell_header(first);
        let labelled = cell_major
            || first_col_looks_like_gene_header(first)
            || first.is_some_and(str::is_empty);
        let width = fields.count() + usize::from(!labelled);
        Self {
            delimiter,
            cell_major,
            labelled,
            width,
        }
    }
}

fn is_ignored_line(line: &str) -> bool {
    (line.trim().is_empty() && !line.contains('\t')) || line.trim_start().starts_with('#')
}

fn check_header_width(header: &DenseHeader, path: &Path) -> ScioResult<()> {
    if header.width == 0 {
        let missing = if header.cell_major {
            "genes"
        } else {
            "barcodes"
        };
        return Err(ScioError::new(
            ErrorCode::ParseError,
            format!("dense header has no {missing}"),
        )
        .with_path(path));
    }
    Ok(())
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
