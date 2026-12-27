//! 10x Matrix Market reader (`matrix.mtx[.gz]` + features/genes + barcodes).

use std::collections::BTreeSet;
use std::path::{Path, PathBuf};

use rustc_hash::FxHashSet;
use tracing::warn;

use super::{checked_feature_types, metadata_with_stats};
use crate::error::{ErrorCode, ScioError, ScioResult};
use crate::limits::{ReadLimits, check_limit};
use crate::model::{
    CountMismatch, IngestReport, InputMetadata, MatrixKind, Provenance, ShapeProbe, SoaCscMatrix,
};
use crate::normalize::{normalize_barcode, normalize_gene_id, normalize_gene_symbol, strip_bom};
use crate::text_input::TextInput;

#[derive(Debug, Clone)]
pub struct MtxDatasetPaths {
    pub input_dir: PathBuf,
    pub prefix: Option<String>,
    pub matrix: PathBuf,
    pub features: Option<PathBuf>,
    pub genes: Option<PathBuf>,
    pub barcodes: Option<PathBuf>,
}

pub fn contains_mtx_dataset(path: &Path) -> ScioResult<bool> {
    if !path.is_dir() {
        return Ok(false);
    }
    for entry in std::fs::read_dir(path)? {
        let entry = entry?;
        let name = entry.file_name();
        let Some(name) = name.to_str() else { continue };
        if name.contains("matrix.mtx")
            || name.contains("features.tsv")
            || name.contains("barcodes.tsv")
        {
            return Ok(true);
        }
    }
    Ok(false)
}

pub fn read_metadata(path: &Path, strict: bool) -> ScioResult<InputMetadata> {
    read_mtx(&discover(path)?, strict, ReadLimits::default()).map(metadata_with_stats)
}

pub fn read_matrix(path: &Path, strict: bool) -> ScioResult<SoaCscMatrix> {
    let (_, matrix) = read_mtx(&discover(path)?, strict, ReadLimits::default())?;
    Ok(matrix)
}

/// Single-pass entry point used by [`Reader::read_all`].
pub(crate) fn read_mtx(
    ds: &MtxDatasetPaths,
    strict: bool,
    limits: ReadLimits,
) -> ScioResult<(InputMetadata, SoaCscMatrix)> {
    let mut parsed = parse_matrix_market(&ds.matrix, strict, limits)?;
    let mut report = std::mem::take(&mut parsed.report);

    let features_path = ds.features.as_deref().or(ds.genes.as_deref());
    let (mut gene_ids, mut gene_symbols, feature_types) = if let Some(path) = features_path {
        parse_features(path, strict, &mut report, limits)?
    } else {
        let synth: Vec<String> = (0..parsed.n_genes)
            .map(|i| normalize_gene_id("", None, i))
            .collect();
        (synth.clone(), synth, None)
    };
    let mut barcodes = if let Some(path) = ds.barcodes.as_ref() {
        parse_barcodes(path, &mut report, limits)?
    } else {
        (0..parsed.n_cells).map(normalize_barcode_idx).collect()
    };

    // Some exporters write the matrix as cells x genes. When both label
    // files are present and their lengths match the swapped dimensions but
    // not the declared ones, the orientation is unambiguous: transpose.
    let both_label_files = (ds.features.is_some() || ds.genes.is_some()) && ds.barcodes.is_some();
    let declared_fit = gene_ids.len() == parsed.n_genes && barcodes.len() == parsed.n_cells;
    let swapped_fit = gene_ids.len() == parsed.n_cells
        && barcodes.len() == parsed.n_genes
        && parsed.n_genes != parsed.n_cells;
    if both_label_files && !declared_fit && swapped_fit {
        parsed.transpose();
        report.transposed = true;
    }

    report.relabeled_genes = fix_length(
        &mut gene_ids,
        parsed.n_genes,
        strict,
        "gene",
        &ds.matrix,
        |i| normalize_gene_id("", None, i),
    )?;
    // Symbols come from the same file as ids, so they share the mismatch.
    report.relabeled_gene_symbols = fix_length(
        &mut gene_symbols,
        parsed.n_genes,
        strict,
        "gene_symbol",
        &ds.matrix,
        |i| normalize_gene_symbol("", None, i),
    )?;
    report.relabeled_barcodes = fix_length(
        &mut barcodes,
        parsed.n_cells,
        strict,
        "barcode",
        &ds.matrix,
        normalize_barcode_idx,
    )?;

    let feature_types = checked_feature_types(
        Ok(feature_types),
        parsed.n_genes,
        strict,
        features_path.unwrap_or(&ds.matrix),
        &mut report,
    )?;

    let matrix = SoaCscMatrix::from_triplets(
        parsed.n_cells,
        parsed.n_genes,
        parsed.triplets,
        strict,
        &mut report,
    )
    .map_err(|e| e.with_path(&ds.matrix))?;
    log_report(&ds.matrix, &report);

    let metadata = InputMetadata {
        var_index: None,
        format: "mtx10x".to_string(),
        n_cells: matrix.n_cells(),
        n_genes: matrix.n_genes(),
        gene_ids,
        gene_symbols,
        barcodes,
        stats: Default::default(),
        feature_types,
        marginals: Default::default(),
        report,
        provenance: Provenance {
            dialect: if ds.features.is_some() {
                "mtx-v3"
            } else if ds.genes.is_some() {
                "mtx-v2"
            } else {
                "mtx"
            }
            .to_string(),
            dataset_prefix: ds.prefix.clone(),
            feature_path: features_path.map(Path::to_owned),
            barcode_path: ds.barcodes.clone(),
            matrix_kind: MatrixKind::from_path(&ds.matrix),
            source_path: ds.matrix.clone(),
            matrix_source: None,
            gene_id_column: None,
            gene_symbol_column: None,
        },
    };

    Ok((metadata, matrix))
}

/// Dimensions from the Matrix Market header plus the label files, applying
/// the same transposition rule as [`read_mtx`], without reading entries.
pub(crate) fn read_shape(
    path: &Path,
    strict: bool,
    limits: ReadLimits,
    shared: bool,
) -> ScioResult<ShapeProbe> {
    let ds = resolve_dataset(path, shared)?;
    let mut input = TextInput::open(&ds.matrix, limits)?;
    let mut buffer = Vec::new();
    let mut n_rows = None::<usize>;
    let mut n_cols = None::<usize>;
    let mut line_no = 0;
    while let Some(line) = input.next_str(&mut buffer)? {
        line_no += 1;
        let line = if line_no == 1 { strip_bom(line) } else { line };
        let t = line.trim();
        if t.is_empty() || t.starts_with('%') {
            continue;
        }
        let mut header = t.split_whitespace();
        let parse = |tok: Option<&str>, what: &str| -> ScioResult<usize> {
            tok.and_then(|s| s.parse::<usize>().ok()).ok_or_else(|| {
                ScioError::new(ErrorCode::ParseError, format!("invalid {what}"))
                    .with_path(ds.matrix.clone())
            })
        };
        n_rows = Some(parse(header.next(), "n_rows")?);
        n_cols = Some(parse(header.next(), "n_cols")?);
        if let Some(nnz) = header.next() {
            limits.check_entries(parse(Some(nnz), "nnz")?, &ds.matrix)?;
        }
        break;
    }
    let (Some(mut n_genes), Some(mut n_cells)) = (n_rows, n_cols) else {
        return Err(ScioError::new(ErrorCode::ParseError, "missing MTX header")
            .with_path(ds.matrix.clone()));
    };

    limits.check_shape(n_cells, n_genes, &ds.matrix)?;
    let mut scratch = IngestReport::default();
    let features_path = ds.features.as_ref().or(ds.genes.as_ref());
    let (n_feature_labels, feature_types) = match features_path {
        Some(p) => {
            let (ids, _, types) = parse_features(p, false, &mut scratch, limits)?;
            (Some(ids.len()), types)
        }
        None => (None, None),
    };
    let n_barcode_labels = match ds.barcodes.as_ref() {
        Some(p) => Some(parse_barcodes(p, &mut scratch, limits)?.len()),
        None => None,
    };
    if let (Some(nf), Some(nb)) = (n_feature_labels, n_barcode_labels) {
        let declared_fit = nf == n_genes && nb == n_cells;
        let swapped_fit = nf == n_cells && nb == n_genes && n_genes != n_cells;
        if !declared_fit && swapped_fit {
            std::mem::swap(&mut n_genes, &mut n_cells);
        }
    }
    let feature_types = checked_feature_types(
        Ok(feature_types),
        n_genes,
        strict,
        features_path.map(PathBuf::as_path).unwrap_or(&ds.matrix),
        &mut scratch,
    )?;
    Ok(ShapeProbe {
        n_cells,
        n_genes,
        feature_types,
    })
}

fn normalize_barcode_idx(idx: usize) -> String {
    crate::normalize::synth_barcode(idx)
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

/// Intermediate triplet form before canonicalization.
struct ParsedMtx {
    n_genes: usize,
    n_cells: usize,
    /// `(col, row, value)` triplets in file order.
    triplets: Vec<(u32, u32, f32)>,
    /// Repairs recorded while scanning the matrix file.
    report: IngestReport,
}

impl ParsedMtx {
    /// Swaps the gene and cell axes in place.
    fn transpose(&mut self) {
        std::mem::swap(&mut self.n_genes, &mut self.n_cells);
        for t in &mut self.triplets {
            std::mem::swap(&mut t.0, &mut t.1);
        }
    }
}

/// Value field declared by the Matrix Market banner.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum MtxField {
    Integer,
    Real,
    /// Presence-only entries: two tokens per line, value taken as 1.
    Pattern,
}

/// Parses `%%MatrixMarket matrix coordinate <field> <symmetry>`.
fn parse_banner(line: &str, source: &Path) -> ScioResult<MtxField> {
    let unsupported = |msg: String| {
        ScioError::new(ErrorCode::UnsupportedFormat, msg).with_path(source.to_path_buf())
    };
    let mut it = line.split_whitespace().skip(1).map(str::to_ascii_lowercase);
    let object = it.next().unwrap_or_default();
    let format = it.next().unwrap_or_default();
    let field = it.next().unwrap_or_default();
    let symmetry = it.next().unwrap_or_else(|| "general".to_string());
    if object != "matrix" {
        return Err(unsupported(format!(
            "Matrix Market object `{object}` is not supported (expected `matrix`)"
        )));
    }
    if format != "coordinate" {
        return Err(unsupported(format!(
            "Matrix Market format `{format}` is not supported (expected `coordinate`; \
             dense `array` files must be converted first)"
        )));
    }
    if symmetry != "general" {
        return Err(unsupported(format!(
            "Matrix Market symmetry `{symmetry}` is not supported (expected `general`)"
        )));
    }
    match field.as_str() {
        "integer" => Ok(MtxField::Integer),
        "real" | "double" => Ok(MtxField::Real),
        "pattern" => Ok(MtxField::Pattern),
        other => Err(unsupported(format!(
            "Matrix Market field `{other}` is not supported (expected integer, real or pattern)"
        ))),
    }
}

/// Advances past ASCII whitespace and returns the next token, if any.
fn take_token<'a>(cur: &mut &'a [u8]) -> Option<&'a [u8]> {
    let start = cur.iter().position(|b| !b.is_ascii_whitespace())?;
    let rest = &cur[start..];
    let end = rest
        .iter()
        .position(|b| b.is_ascii_whitespace())
        .unwrap_or(rest.len());
    *cur = &rest[end..];
    Some(&rest[..end])
}

/// Decimal unsigned integer with overflow checking.
fn parse_uint(tok: &[u8]) -> Option<usize> {
    if tok.is_empty() {
        return None;
    }
    let mut v: usize = 0;
    for &b in tok {
        if !b.is_ascii_digit() {
            return None;
        }
        v = v.checked_mul(10)?.checked_add((b - b'0') as usize)?;
    }
    Some(v)
}

/// Optionally signed decimal integer as `f32`; `None` when the token is not
/// a plain integer (caller falls back to float parsing).
fn parse_int_value(tok: &[u8]) -> Option<f32> {
    let (neg, digits) = match tok.first()? {
        b'-' => (true, &tok[1..]),
        b'+' => (false, &tok[1..]),
        _ => (false, tok),
    };
    let magnitude = parse_uint(digits)? as f32;
    Some(if neg { -magnitude } else { magnitude })
}

fn parse_value(tok: &[u8], field: MtxField) -> Option<f32> {
    if field == MtxField::Integer
        && let Some(v) = parse_int_value(tok)
    {
        return Some(v);
    }
    std::str::from_utf8(tok).ok()?.parse::<f32>().ok()
}

fn parse_matrix_market(source: &Path, strict: bool, limits: ReadLimits) -> ScioResult<ParsedMtx> {
    let mut n_rows = None::<usize>;
    let mut n_cols = None::<usize>;
    let mut nnz_hint = None::<usize>;
    let mut entries_seen = 0usize;
    let mut triplets: Vec<(u32, u32, f32)> = Vec::new();
    let mut report = IngestReport::default();
    let mut field: Option<MtxField> = None;

    let malformed = |what: &str, line_no: usize| {
        ScioError::new(
            ErrorCode::ParseError,
            format!("malformed {what} at line {line_no}"),
        )
        .with_path(source.to_path_buf())
    };

    // One reusable buffer instead of a String per line.
    let mut buf: Vec<u8> = Vec::with_capacity(256);
    let mut line_no = 0usize;
    let mut input = TextInput::open(source, limits)?;
    while input.next(&mut buf)? {
        line_no += 1;
        let mut line: &[u8] = &buf;
        if line_no == 1 && line.starts_with(UTF8_BOM_BYTES) {
            report.bom_stripped = true;
            line = &line[UTF8_BOM_BYTES.len()..];
        }
        let line = line.trim_ascii();
        if line.is_empty() {
            continue;
        }
        if line[0] == b'%' {
            if field.is_none() && n_rows.is_none() {
                let text = String::from_utf8_lossy(line);
                if text
                    .get(..14)
                    .is_some_and(|p| p.eq_ignore_ascii_case("%%MatrixMarket"))
                {
                    field = Some(parse_banner(&text, source)?);
                }
            }
            continue;
        }

        if n_rows.is_none() {
            if field.is_none() {
                if strict {
                    return Err(ScioError::new(
                        ErrorCode::ParseError,
                        "missing %%MatrixMarket banner (use strict=false to assume `real general`)",
                    )
                    .with_path(source.to_path_buf()));
                }
                field = Some(MtxField::Real);
            }
            let mut cur = line;
            let r = take_token(&mut cur)
                .and_then(parse_uint)
                .ok_or_else(|| header_err(source, line_no - 1))?;
            let c = take_token(&mut cur)
                .and_then(parse_uint)
                .ok_or_else(|| header_err(source, line_no - 1))?;
            limits.check_shape(c, r, source)?;
            // Bound and validate the entry count before reserving from the hint.
            match take_token(&mut cur) {
                Some(tok) => {
                    let hint = parse_uint(tok).ok_or_else(|| {
                        ScioError::new(ErrorCode::ParseError, "invalid nnz in MTX header")
                            .with_path(source.to_path_buf())
                    })?;
                    limits.check_entries(hint, source)?;
                    nnz_hint = Some(hint);
                    triplets.reserve(hint.min(MAX_RESERVED_ENTRIES));
                }
                None if strict => return Err(header_err(source, line_no - 1)),
                None => {}
            }
            n_rows = Some(r);
            n_cols = Some(c);
            continue;
        }
        let field = field.unwrap_or(MtxField::Real);

        entries_seen += 1;
        limits.check_entries(entries_seen, source)?;
        let mut cur = line;
        let row_1 = take_token(&mut cur)
            .and_then(parse_uint)
            .ok_or_else(|| malformed("coordinate", line_no))?;
        let col_1 = take_token(&mut cur)
            .and_then(parse_uint)
            .ok_or_else(|| malformed("coordinate", line_no))?;
        let val = match field {
            MtxField::Pattern => 1.0,
            f => take_token(&mut cur)
                .and_then(|tok| parse_value(tok, f))
                .ok_or_else(|| malformed("value", line_no))?,
        };

        if row_1 == 0 || col_1 == 0 {
            return Err(ScioError::new(
                ErrorCode::ValidationError,
                format!("MTX is 1-based; found zero index at line {line_no}"),
            )
            .with_path(source.to_path_buf()));
        }

        let row = row_1 - 1;
        let col = col_1 - 1;
        if row >= n_rows.unwrap_or(0) || col >= n_cols.unwrap_or(0) {
            if strict {
                return Err(ScioError::new(
                    ErrorCode::ValidationError,
                    format!("index out of range at line {line_no} (use strict=false to drop)"),
                )
                .with_path(source.to_path_buf()));
            }
            report.dropped_out_of_range += 1;
            continue;
        }

        if !val.is_finite() {
            if strict {
                return Err(ScioError::new(
                    ErrorCode::ValidationError,
                    format!("non-finite value at line {line_no} (use strict=false to ignore)"),
                )
                .with_path(source.to_path_buf()));
            }
            report.dropped_non_finite += 1;
            continue;
        }

        if val == 0.0 {
            report.explicit_zeros += 1;
        } else {
            triplets.push((col as u32, row as u32, val));
        }
    }

    if let Some(expected) = nnz_hint
        && expected != entries_seen
    {
        if strict {
            return Err(ScioError::new(
                ErrorCode::ParseError,
                format!(
                    "MTX header declares {expected} entries but {entries_seen} were found \
                     (truncated or corrupt file; use strict=false to accept)"
                ),
            )
            .with_path(source.to_path_buf()));
        }
        report.entry_count_mismatch = Some(CountMismatch {
            expected,
            found: entries_seen,
        });
    }

    let rows = n_rows.ok_or_else(|| {
        ScioError::new(ErrorCode::ParseError, "missing MTX header").with_path(source.to_path_buf())
    })?;
    let cols = n_cols.ok_or_else(|| {
        ScioError::new(ErrorCode::ParseError, "missing MTX header").with_path(source.to_path_buf())
    })?;

    Ok(ParsedMtx {
        n_genes: rows,
        n_cells: cols,
        triplets,
        report,
    })
}

const UTF8_BOM_BYTES: &[u8] = "\u{feff}".as_bytes();

/// Upper bound on entries pre-allocated from the header hint so a bogus
/// header cannot trigger a multi-gigabyte allocation up front.
const MAX_RESERVED_ENTRIES: usize = 1 << 16;

fn header_err(source: &Path, line_no: usize) -> ScioError {
    ScioError::new(
        ErrorCode::ParseError,
        format!("invalid MTX header line {}", line_no + 1),
    )
    .with_path(source.to_path_buf())
}

/// Returns `(gene_ids, gene_symbols, feature_types)`; single-column rows
/// reuse the id. `feature_types` is `Some` when at least one row carries the
/// third (`feature_type`) column of 10x v3 `features.tsv`; rows without it
/// get an empty string.
#[allow(clippy::type_complexity)]
fn parse_features(
    path: &Path,
    strict: bool,
    report: &mut IngestReport,
    limits: ReadLimits,
) -> ScioResult<(Vec<String>, Vec<String>, Option<Vec<String>>)> {
    let mut input = TextInput::open(path, limits)?;
    let mut buffer = Vec::new();
    let mut ids = Vec::<String>::new();
    let mut symbols = Vec::<String>::new();
    let mut types = Vec::<String>::new();
    let mut saw_type_column = false;
    let mut single_column_row: Option<usize> = None;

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
        let t = line.trim_end_matches(['\r', '\n']);
        if t.trim().is_empty() {
            continue;
        }
        check_limit(
            ids.len() + 1,
            limits.max_axis_len,
            "feature label count",
            path,
        )?;
        let mut it = t.splitn(4, '\t');
        let id = it.next().unwrap_or("").trim();
        let sym = it.next().map(|s| s.trim());
        let ty = it.next().map(str::trim);
        if sym.is_none() {
            single_column_row.get_or_insert(line_no);
        }
        saw_type_column |= ty.is_some();
        ids.push(normalize_gene_id(id, sym, ids.len()));
        symbols.push(normalize_gene_symbol(id, sym, symbols.len()));
        types.push(ty.unwrap_or_default().to_string());
    }

    // Strict-mode: a single-column genes.tsv row is treated as malformed.
    if strict
        && path
            .file_name()
            .and_then(|f| f.to_str())
            .map(|name| name.starts_with("genes.tsv"))
            .unwrap_or(false)
        && let Some(line_no) = single_column_row
    {
        return Err(ScioError::new(
            ErrorCode::ValidationError,
            format!(
                "legacy genes.tsv must have <id>\\t<symbol> per row (line {} has 1 column)",
                line_no
            ),
        )
        .with_path(path.to_path_buf()));
    }

    Ok((ids, symbols, saw_type_column.then_some(types)))
}

fn parse_barcodes(
    path: &Path,
    report: &mut IngestReport,
    limits: ReadLimits,
) -> ScioResult<Vec<String>> {
    let mut input = TextInput::open(path, limits)?;
    let mut buffer = Vec::new();
    let mut out = Vec::new();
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
        if line.trim().is_empty() {
            continue;
        }
        check_limit(
            out.len() + 1,
            limits.max_axis_len,
            "barcode label count",
            path,
        )?;
        out.push(normalize_barcode(line, line_no - 1));
    }
    Ok(out)
}

/// Locates the MTX triplet for `path`.
///
/// `path` may be the dataset directory or the `matrix.mtx[.gz]` file itself.
/// Given a file, its own name fixes the dataset prefix, so a directory that
/// holds several prefixed datasets is not ambiguous. Given a directory, the
/// files must agree on a single prefix.
pub fn discover(path: &Path) -> ScioResult<MtxDatasetPaths> {
    resolve_dataset(path, false)
}
pub(crate) fn resolve_dataset(path: &Path, shared: bool) -> ScioResult<MtxDatasetPaths> {
    let (input_dir, explicit_prefix) = if path.is_dir() {
        (path.to_path_buf(), None)
    } else {
        let dir = path
            .parent()
            .ok_or_else(|| ScioError::new(ErrorCode::InvalidInputPath, "input has no parent"))?
            .to_path_buf();
        let dir = if dir.as_os_str().is_empty() {
            PathBuf::from(".")
        } else {
            dir
        };
        if !path.is_file() {
            return Err(ScioError::new(
                ErrorCode::MissingFile,
                "matrix file is missing or is not a regular file",
            )
            .with_path(path));
        }
        let file_name = path.file_name().and_then(|n| n.to_str()).unwrap_or("");
        // `Some(Some(p))` prefixed, `Some(None)` unprefixed file.
        (dir, Some(extract_prefix(file_name).map(str::to_string)))
    };

    // Single read_dir + in-memory lookup, instead of ≤8 stat() probes per file.
    use rustc_hash::FxHashMap;
    let mut entries: FxHashMap<String, PathBuf> = FxHashMap::default();
    let mut prefixes: std::collections::BTreeSet<String> = std::collections::BTreeSet::new();
    for entry in std::fs::read_dir(&input_dir)? {
        let entry = entry?;
        let name = entry.file_name();
        let Some(name) = name.to_str() else { continue };
        entries.insert(name.to_string(), entry.path());
        if let Some(p) = extract_prefix(name) {
            prefixes.insert(p.to_string());
        }
    }
    let has =
        |name: &str| entries.contains_key(name) || entries.contains_key(&format!("{name}.gz"));
    if explicit_prefix.is_none() && !prefixes.is_empty() && has("matrix.mtx") {
        return Err(ScioError::new(
            ErrorCode::ValidationError,
            "mixed dataset prefixes; specify a matrix file",
        )
        .with_path(path));
    }
    let prefix = match &explicit_prefix {
        Some(p) => p.clone(),
        None if prefixes.len() > 1 => {
            return Err(ScioError::new(
                ErrorCode::ValidationError,
                format!(
                    "multiple dataset prefixes in {} ({}); pass the matrix file explicitly",
                    input_dir.display(),
                    prefixes.iter().cloned().collect::<Vec<_>>().join(", ")
                ),
            )
            .with_path(input_dir));
        }
        None => prefixes.into_iter().next(),
    };

    let lookup = |base: &str| -> Option<PathBuf> {
        let mut candidates: Vec<String> = Vec::with_capacity(6);
        if let Some(p) = prefix.as_deref() {
            candidates.push(format!("{p}_{base}"));
            candidates.push(format!("{p}_{base}.gz"));
            candidates.push(format!("{p}.{base}"));
            candidates.push(format!("{p}.{base}.gz"));
        }
        if prefix.is_none() || (shared && base != "matrix.mtx") {
            candidates.push(base.to_string());
            candidates.push(format!("{base}.gz"));
        }
        for c in candidates {
            if let Some(p) = entries.get(&c) {
                return Some(p.clone());
            }
        }
        None
    };

    let matrix = if explicit_prefix.is_some() {
        path.to_path_buf()
    } else {
        lookup("matrix.mtx").ok_or_else(|| {
            ScioError::new(
                ErrorCode::MissingFile,
                format!("missing matrix.mtx(.gz) in {}", input_dir.display()),
            )
            .with_path(input_dir.clone())
        })?
    };

    let features = lookup("features.tsv");
    let genes = lookup("genes.tsv");
    let barcodes = lookup("barcodes.tsv");

    if prefix.is_some()
        && !shared
        && ((barcodes.is_none() && has("barcodes.tsv"))
            || (genes.is_none() && features.is_none() && (has("features.tsv") || has("genes.tsv"))))
    {
        return Err(ScioError::new(
            ErrorCode::ValidationError,
            "unprefixed annotations require explicit shared labels",
        )
        .with_path(&matrix));
    }
    if barcodes.is_none() && has("samples.tsv") {
        return Err(ScioError::new(
            ErrorCode::UnsupportedFormat,
            "sample columns are not cell barcodes",
        )
        .with_path(&matrix));
    }
    Ok(MtxDatasetPaths {
        input_dir,
        prefix,
        matrix,
        features,
        genes,
        barcodes,
    })
}

pub fn detect_prefix(input_dir: &Path) -> ScioResult<Option<String>> {
    let mut prefixes: BTreeSet<String> = BTreeSet::new();
    let mut seen = FxHashSet::default();
    for entry in std::fs::read_dir(input_dir)? {
        let entry = entry?;
        let name = entry.file_name();
        let Some(name) = name.to_str() else { continue };
        if !seen.insert(name.to_string()) {
            continue;
        }
        if let Some(p) = extract_prefix(name) {
            prefixes.insert(p.to_string());
        }
    }
    if prefixes.len() > 1 {
        return Err(ScioError::new(
            ErrorCode::ValidationError,
            format!("multiple dataset prefixes in {}", input_dir.display()),
        )
        .with_path(input_dir.to_path_buf()));
    }
    Ok(prefixes.into_iter().next())
}

fn extract_prefix(name: &str) -> Option<&str> {
    // Longest-suffix-first so ".matrix.mtx.gz" beats ".matrix.mtx".
    const SUFFIXES: &[&str] = &[
        "_matrix.mtx.gz",
        ".matrix.mtx.gz",
        "_features.tsv.gz",
        ".features.tsv.gz",
        "_barcodes.tsv.gz",
        ".barcodes.tsv.gz",
        "_genes.tsv.gz",
        ".genes.tsv.gz",
        "_matrix.mtx",
        ".matrix.mtx",
        "_features.tsv",
        ".features.tsv",
        "_barcodes.tsv",
        ".barcodes.tsv",
        "_genes.tsv",
        ".genes.tsv",
    ];
    for suffix in SUFFIXES {
        if let Some(prefix) = name.strip_suffix(suffix)
            && !prefix.is_empty()
        {
            return Some(prefix);
        }
    }
    None
}
