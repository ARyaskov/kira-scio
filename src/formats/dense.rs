//! Dense TSV/CSV reader (BD Rhapsody WTA and similar).
//!
//! Auto-detects row-major vs cell-major orientation. Duplicates are kept in
//! insertion order; a `tracing::warn!` is emitted regardless of strict mode.

use std::fs::File;
use std::io::{BufRead, BufReader, Read};
use std::path::Path;

use flate2::read::GzDecoder;

use crate::error::{ErrorCode, ScioError, ScioResult};
use crate::model::{
    IngestReport, InputMetadata, MatrixKind, MatrixStats, Provenance, ShapeProbe, SoaCscMatrix,
};
use crate::normalize::{normalize_barcode, normalize_gene_id, normalize_gene_symbol, strip_bom};

pub fn read_metadata(path: &Path, strict: bool) -> ScioResult<InputMetadata> {
    let parsed = parse_dense(path, strict)?;
    Ok(InputMetadata {
        format: "dense_tsv_csv".to_string(),
        n_cells: parsed.barcodes.len(),
        n_genes: parsed.gene_ids.len(),
        gene_ids: parsed.gene_ids,
        gene_symbols: parsed.gene_symbols,
        barcodes: parsed.barcodes,
        stats: parsed.stats,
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
            matrix_kind: MatrixKind::from_path(path),
            matrix_source: None,
        },
    })
}

pub fn read_matrix(path: &Path, strict: bool) -> ScioResult<SoaCscMatrix> {
    Ok(parse_dense(path, strict)?.matrix)
}

/// Single-pass entry point used by [`Reader::read_all`].
pub(crate) fn parse_dense_full(
    path: &Path,
    strict: bool,
) -> ScioResult<(InputMetadata, SoaCscMatrix)> {
    let parsed = parse_dense(path, strict)?;
    let metadata = InputMetadata {
        format: "dense_tsv_csv".to_string(),
        n_cells: parsed.barcodes.len(),
        n_genes: parsed.gene_ids.len(),
        gene_ids: parsed.gene_ids,
        gene_symbols: parsed.gene_symbols,
        barcodes: parsed.barcodes,
        stats: parsed.stats,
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
            matrix_kind: MatrixKind::from_path(path),
            matrix_source: None,
        },
    };
    Ok((metadata, parsed.matrix))
}

/// Dimensions from the header and the number of data lines, without
/// parsing values.
pub(crate) fn read_shape(path: &Path) -> ScioResult<ShapeProbe> {
    let reader = open_maybe_gz(path)?;
    let mut header_fields: Option<(bool, usize)> = None;
    let mut data_lines = 0usize;
    for (line_no, line) in reader.lines().enumerate() {
        let line = line?;
        let line = if line_no == 0 {
            strip_bom(&line)
        } else {
            &line
        };
        let trimmed = line.trim_end_matches(['\r', '\n']);
        if trimmed.trim().is_empty() || trimmed.trim_start().starts_with('#') {
            continue;
        }
        match header_fields {
            None => {
                let delim = detect_delimiter(trimmed);
                let header = split_line(trimmed, delim);
                let first = header.first().map(|s| s.as_str());
                let cell_major = first_col_looks_like_cell_header(first);
                let labelled = cell_major
                    || first_col_looks_like_gene_header(first)
                    || first.is_some_and(|s| s.is_empty());
                let n = header.len().saturating_sub(usize::from(labelled));
                header_fields = Some((cell_major, n));
            }
            Some(_) => data_lines += 1,
        }
    }
    let Some((cell_major, n)) = header_fields else {
        return Err(
            ScioError::new(ErrorCode::ParseError, "dense input has no header")
                .with_path(path.to_path_buf()),
        );
    };
    let (n_cells, n_genes) = if cell_major {
        (data_lines, n)
    } else {
        (n, data_lines)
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
    stats: MatrixStats,
    report: IngestReport,
    cell_major: bool,
}

fn parse_dense(path: &Path, strict: bool) -> ScioResult<ParsedDense> {
    let mut gene_ids = Vec::<String>::new();
    let mut gene_symbols = Vec::<String>::new();
    let mut barcodes = Vec::<String>::new();
    // (col, row, value) triplets, sorted into CSC at the end.
    let mut triplets: Vec<(u32, u32, f32)> = Vec::new();

    let mut report = IngestReport::default();

    let reader = open_maybe_gz(path)?;
    let mut header_parsed = false;
    let mut cell_major = false;
    let mut delim = '\t';

    for (line_no, line) in reader.lines().enumerate() {
        let line = line?;
        let line = if line_no == 0 {
            let stripped = strip_bom(&line);
            report.bom_stripped |= stripped.len() != line.len();
            stripped
        } else {
            &line
        };
        let trimmed = line.trim_end_matches(['\r', '\n']);
        if trimmed.trim().is_empty() || trimmed.trim_start().starts_with('#') {
            continue;
        }

        if !header_parsed {
            delim = detect_delimiter(trimmed);
            let header = split_line(trimmed, delim);
            cell_major = first_col_looks_like_cell_header(header.first().map(|s| s.as_str()));

            if cell_major {
                gene_ids.reserve(header.len().saturating_sub(1));
                gene_symbols.reserve(header.len().saturating_sub(1));
                for (i, s) in header.iter().enumerate().skip(1) {
                    let id = normalize_gene_id(s, None, gene_ids.len());
                    let sym = normalize_gene_symbol(s, None, gene_symbols.len());
                    gene_ids.push(id);
                    gene_symbols.push(sym);
                    let _ = i;
                }
                if gene_ids.is_empty() {
                    return Err(
                        ScioError::new(ErrorCode::ParseError, "dense header has no genes")
                            .with_path(path.to_path_buf()),
                    );
                }
            } else {
                // Row-major. First cell: label ("gene"/"feature"), empty
                // (BD Rhapsody `\tC1\tC2`), or already a barcode.
                let starts_with_label =
                    first_col_looks_like_gene_header(header.first().map(|s| s.as_str()));
                let starts_with_empty = header.first().map(|s| s.is_empty()).unwrap_or(false);
                let mut raw = if starts_with_label || starts_with_empty {
                    header.into_iter().skip(1).collect::<Vec<_>>()
                } else {
                    header
                };
                if raw.is_empty() {
                    return Err(ScioError::new(
                        ErrorCode::ParseError,
                        "dense header has no barcodes",
                    )
                    .with_path(path.to_path_buf()));
                }
                barcodes.reserve(raw.len());
                for (i, s) in raw.drain(..).enumerate() {
                    barcodes.push(normalize_barcode(&s, i));
                }
            }
            header_parsed = true;
            continue;
        }

        if cell_major {
            let expected = gene_ids.len() + 1;
            let raw_parts = count_fields(trimmed, delim);
            // Tolerate a missing trailing column (common BD writer quirk).
            if raw_parts + 1 != expected && raw_parts != expected {
                return Err(ScioError::new(
                    ErrorCode::ParseError,
                    format!(
                        "line {}: expected {} columns, got {}",
                        line_no + 1,
                        expected,
                        raw_parts
                    ),
                )
                .with_path(path.to_path_buf()));
            }
            let mut tokens = trimmed.split(delim);
            let barcode_raw = tokens.next().unwrap_or("");
            let barcode = normalize_barcode(barcode_raw.trim(), barcodes.len());
            let col_idx = barcodes.len() as u32;
            barcodes.push(barcode);

            for g_idx in 0..gene_ids.len() {
                let token = tokens.next().unwrap_or("");
                let value = parse_value(token.trim(), path, line_no + 1, g_idx + 2, strict)?;
                match value {
                    ValueOutcome::Zero => {}
                    ValueOutcome::NonFinite => report.dropped_non_finite += 1,
                    ValueOutcome::Finite(v) => triplets.push((col_idx, g_idx as u32, v)),
                }
            }
        } else {
            let expected = barcodes.len() + 1;
            let raw_parts = count_fields(trimmed, delim);
            if raw_parts + 1 == expected || raw_parts == expected {
                // ok
            } else {
                return Err(ScioError::new(
                    ErrorCode::ParseError,
                    format!(
                        "line {}: expected {} columns, got {}",
                        line_no + 1,
                        expected,
                        raw_parts
                    ),
                )
                .with_path(path.to_path_buf()));
            }

            let mut tokens = trimmed.split(delim);
            let gene_raw = tokens.next().unwrap_or("");
            let gene_id = normalize_gene_id(gene_raw.trim(), None, gene_ids.len());
            let gene_symbol = normalize_gene_symbol(gene_raw.trim(), None, gene_symbols.len());
            let row_idx_value = gene_ids.len() as u32;
            gene_ids.push(gene_id);
            gene_symbols.push(gene_symbol);

            for c_idx in 0..barcodes.len() {
                let token = tokens.next().unwrap_or("");
                let value = parse_value(token.trim(), path, line_no + 1, c_idx + 2, strict)?;
                match value {
                    ValueOutcome::Zero => {}
                    ValueOutcome::NonFinite => report.dropped_non_finite += 1,
                    ValueOutcome::Finite(v) => triplets.push((c_idx as u32, row_idx_value, v)),
                }
            }
        }
    }

    if gene_ids.is_empty() || barcodes.is_empty() {
        return Err(ScioError::new(
            ErrorCode::ValidationError,
            format!("empty dense matrix in {}", path.display()),
        )
        .with_path(path.to_path_buf()));
    }

    // Coordinates are unique by construction (each gene/cell label maps to
    // its own index even when labels repeat), so no merging happens here.
    SoaCscMatrix::check_dims(barcodes.len(), gene_ids.len())
        .map_err(|e| e.with_path(path.to_path_buf()))?;
    let matrix = SoaCscMatrix::from_triplets(
        barcodes.len(),
        gene_ids.len(),
        triplets,
        strict,
        &mut report,
    )
    .map_err(|e| e.with_path(path))?;
    matrix.validate()?;
    let stats = MatrixStats::from_matrix(&matrix);
    crate::formats::mtx10x::log_report(path, &report);

    Ok(ParsedDense {
        gene_ids,
        gene_symbols,
        barcodes,
        matrix,
        stats,
        report,
        cell_major,
    })
}

enum ValueOutcome {
    Zero,
    NonFinite,
    Finite(f32),
}

fn parse_value(
    token: &str,
    path: &Path,
    line: usize,
    col: usize,
    strict: bool,
) -> ScioResult<ValueOutcome> {
    if token.is_empty() {
        return Ok(ValueOutcome::Zero);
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

fn open_maybe_gz(path: &Path) -> ScioResult<BufReader<Box<dyn Read>>> {
    let file = File::open(path).map_err(|e| {
        ScioError::new(ErrorCode::Io, e.to_string())
            .with_path(path.to_path_buf())
            .with_source(e)
    })?;
    if path
        .extension()
        .and_then(|v| v.to_str())
        .map(|v| v.eq_ignore_ascii_case("gz"))
        .unwrap_or(false)
    {
        let buffered = BufReader::with_capacity(64 * 1024, file);
        Ok(BufReader::new(Box::new(GzDecoder::new(buffered))))
    } else {
        Ok(BufReader::new(Box::new(file)))
    }
}

fn detect_delimiter(line: &str) -> char {
    let commas = line.bytes().filter(|c| *c == b',').count();
    let tabs = line.bytes().filter(|c| *c == b'\t').count();
    if commas > tabs { ',' } else { '\t' }
}

// NOTE: quoted CSV (`"foo,bar",1,2`) is not handled; in-scope formats never quote.
fn split_line(line: &str, delim: char) -> Vec<String> {
    line.split(delim).map(|s| s.trim().to_string()).collect()
}

fn count_fields(line: &str, delim: char) -> usize {
    if line.is_empty() {
        0
    } else {
        line.split(delim).count()
    }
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
