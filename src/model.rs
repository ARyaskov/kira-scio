//! Canonical in-memory representation.
//!
//! `col_ptr: Vec<u64>` and `row_idx: Vec<u32>` match the on-disk
//! `kira-shared-sc-cache` layout. Cast to `usize` for `sprs::CsMat`.
//!
//! Canonical form: within every column the row indices are strictly
//! increasing (sorted, no duplicate coordinates) and stored values are
//! finite and nonzero.

use crate::Scalar;
use crate::error::{ErrorCode, ScioError, ScioResult};

/// Canonical CSC storage with one column per cell and one row per gene.
///
/// The arrays are shared as immutable slices. To import owned arrays, use
/// [`Self::try_from_csc`].
///
/// ```compile_fail,E0616
/// use kira_scio::SoaCscMatrix;
///
/// let mut matrix = SoaCscMatrix::<f32>::try_from_csc(1, 1, vec![0, 1], vec![0], vec![2.0]).unwrap();
/// matrix.col_ptr[0] = 1;
/// ```
#[derive(Debug, Clone)]
pub struct SoaCscMatrix<T = f32> {
    n_cells: usize,
    n_genes: usize,
    col_ptr: Vec<u64>,
    row_idx: Vec<u32>,
    values: Vec<T>,
}

impl<T: Scalar> SoaCscMatrix<T> {
    /// Imports owned CSC arrays without copying or changing their contents.
    ///
    /// The offsets must start at zero, be nondecreasing, and contain exactly
    /// one entry per cell plus a final offset equal to the number of values.
    /// Row indices must be in range and strictly increasing in each column.
    /// Every row index must have one finite, nonzero value.
    pub fn try_from_csc(
        n_cells: usize,
        n_genes: usize,
        col_ptr: Vec<u64>,
        row_idx: Vec<u32>,
        values: Vec<T>,
    ) -> ScioResult<Self> {
        let matrix = Self {
            n_cells,
            n_genes,
            col_ptr,
            row_idx,
            values,
        };
        matrix.validate()?;
        Ok(matrix)
    }

    /// Number of cell columns, including empty columns.
    pub fn n_cells(&self) -> usize {
        self.n_cells
    }

    /// Number of gene rows, including empty rows.
    pub fn n_genes(&self) -> usize {
        self.n_genes
    }

    /// Offsets into the row and value arrays, including one final offset.
    pub fn col_ptr(&self) -> &[u64] {
        &self.col_ptr
    }

    /// Zero-based gene indices in CSC storage order.
    pub fn row_idx(&self) -> &[u32] {
        &self.row_idx
    }

    /// Stored values in the same order as the row indices.
    pub fn values(&self) -> &[T] {
        &self.values
    }

    /// Move the validated CSC buffers into a consumer without allocating.
    /// Read the shape first. Offsets delimit cells and indices denote features.
    pub fn into_parts(self) -> (Vec<u64>, Vec<u32>, Vec<T>) {
        (self.col_ptr, self.row_idx, self.values)
    }

    /// Checks the dimensions, column offsets, row ordering and stored values.
    pub fn validate(&self) -> ScioResult<()> {
        Self::check_dims(self.n_cells, self.n_genes)?;
        if self.col_ptr.len() != self.n_cells + 1 {
            return Err(ScioError::new(
                ErrorCode::ValidationError,
                "col_ptr length must be n_cells + 1",
            ));
        }
        if self.row_idx.len() != self.values.len() {
            return Err(ScioError::new(
                ErrorCode::ValidationError,
                "row_idx and values length mismatch",
            ));
        }
        if self.col_ptr.first().copied() != Some(0) {
            return Err(ScioError::new(
                ErrorCode::ValidationError,
                "col_ptr must start at 0",
            ));
        }
        if usize::try_from(self.col_ptr[self.n_cells]).ok() != Some(self.row_idx.len()) {
            return Err(ScioError::new(
                ErrorCode::ValidationError,
                "col_ptr tail does not match nnz",
            ));
        }
        if self.col_ptr.windows(2).any(|w| w[0] > w[1]) {
            return Err(ScioError::new(
                ErrorCode::ValidationError,
                "col_ptr must be non-decreasing",
            ));
        }
        if self
            .values
            .iter()
            .any(|&v| !v.is_finite() || v == T::default())
        {
            return Err(ScioError::new(
                ErrorCode::ValidationError,
                "CSC values must be finite and nonzero",
            ));
        }
        if self.row_idx.iter().any(|&r| r as usize >= self.n_genes) {
            return Err(ScioError::new(
                ErrorCode::ValidationError,
                "row_idx contains an out-of-range gene index",
            ));
        }
        for (col, w) in self.col_ptr.windows(2).enumerate() {
            let rows = &self.row_idx[w[0] as usize..w[1] as usize];
            if rows.windows(2).any(|r| r[0] >= r[1]) {
                return Err(ScioError::new(
                    ErrorCode::ValidationError,
                    format!("column {col}: row indices must be strictly increasing"),
                ));
            }
        }
        Ok(())
    }

    /// Rejects shapes whose indices cannot be represented by the `u32`
    /// triplet/row-index layout.
    pub fn check_dims(n_cells: usize, n_genes: usize) -> ScioResult<()> {
        if n_cells.checked_add(1).is_none()
            || n_cells > u32::MAX as usize
            || n_genes > u32::MAX as usize
        {
            return Err(ScioError::new(
                ErrorCode::ValidationError,
                format!("shape {n_cells}x{n_genes} exceeds the u32 index range"),
            ));
        }
        Ok(())
    }

    /// Returns a copy that keeps only the genes (rows) flagged in `keep`,
    /// renumbering the surviving rows in order. `keep.len()` must equal
    /// `n_genes`. Canonical form is preserved.
    pub fn retain_genes(&self, keep: &[bool]) -> ScioResult<Self> {
        if keep.len() != self.n_genes {
            return Err(ScioError::new(
                ErrorCode::ValidationError,
                format!(
                    "retain_genes mask has {} entries, expected {}",
                    keep.len(),
                    self.n_genes
                ),
            ));
        }
        let mut new_index: Vec<u32> = vec![u32::MAX; self.n_genes];
        let mut next = 0u32;
        for (i, &k) in keep.iter().enumerate() {
            if k {
                new_index[i] = next;
                next += 1;
            }
        }
        let mut col_ptr: Vec<u64> = Vec::with_capacity(self.n_cells + 1);
        let mut row_idx = Vec::new();
        let mut values = Vec::new();
        col_ptr.push(0);
        for w in self.col_ptr.windows(2) {
            for k in w[0] as usize..w[1] as usize {
                let mapped = new_index[self.row_idx[k] as usize];
                if mapped != u32::MAX {
                    row_idx.push(mapped);
                    values.push(self.values[k]);
                }
            }
            col_ptr.push(row_idx.len() as u64);
        }
        Ok(Self {
            n_cells: self.n_cells,
            n_genes: next as usize,
            col_ptr,
            row_idx,
            values,
        })
    }

    pub(crate) fn compact_rows(&mut self, keep: &[bool]) -> ScioResult<()> {
        if keep.len() != self.n_genes {
            return Err(ScioError::new(
                ErrorCode::DimensionMismatch,
                "feature mask length mismatch",
            ));
        }
        let mut n = 0;
        let map: Vec<_> = keep
            .iter()
            .map(|&k| {
                if k {
                    n += 1;
                    n - 1
                } else {
                    u32::MAX
                }
            })
            .collect();
        let mut write = 0;
        let mut start = 0;
        for end in &mut self.col_ptr[1..] {
            for i in start..*end as usize {
                let gene = map[self.row_idx[i] as usize];
                if gene != u32::MAX {
                    self.row_idx[write] = gene;
                    self.values[write] = self.values[i];
                    write += 1;
                }
            }
            start = *end as usize;
            *end = write as u64;
        }
        self.row_idx.truncate(write);
        self.values.truncate(write);
        self.n_genes = n as usize;
        Ok(())
    }

    /// Builds a canonical CSC matrix from `(cell, gene, value)` triplets,
    /// checking every coordinate against the shape first.
    ///
    /// Duplicate coordinates are summed (Matrix Market / SciPy convention)
    /// and entries whose value is exactly zero after merging are dropped.
    /// Returns the matrix and the number of merged duplicate entries.
    pub fn try_from_triplets(
        n_cells: usize,
        n_genes: usize,
        triplets: Vec<(u32, u32, T)>,
    ) -> ScioResult<(Self, usize)> {
        let mut report = IngestReport::default();
        let matrix = Self::from_triplets(n_cells, n_genes, triplets, true, &mut report)?;
        Ok((matrix, report.merged_duplicates))
    }

    /// Builds a canonical CSC matrix from `(col, row, value)` triplets.
    ///
    /// Duplicate coordinates are summed (Matrix Market / SciPy convention) and
    /// entries whose value is exactly zero after merging are dropped.
    pub(crate) fn from_triplets(
        n_cells: usize,
        n_genes: usize,
        mut triplets: Vec<(u32, u32, T)>,
        strict: bool,
        report: &mut IngestReport,
    ) -> ScioResult<Self> {
        Self::check_dims(n_cells, n_genes)?;
        if let Some((c, g, _)) = triplets
            .iter()
            .find(|(c, g, _)| *c as usize >= n_cells || *g as usize >= n_genes)
        {
            return Err(ScioError::new(
                ErrorCode::ValidationError,
                format!("triplet ({c}, {g}) is outside the {n_cells}x{n_genes} shape"),
            ));
        }
        // Cell Ranger and SciPy write entries column-major already; skip the
        // sort when the input is in order. Otherwise a stable sort keeps
        // file order for equal coordinates, so summing duplicates is
        // deterministic bit-for-bit.
        if !triplets.is_sorted_by_key(|t| (t.0, t.1)) {
            triplets.sort_by_key(|t| (t.0, t.1));
        }

        let mut col_ptr: Vec<u64> = Vec::with_capacity(n_cells + 1);
        let mut row_idx: Vec<u32> = Vec::with_capacity(triplets.len());
        let mut values: Vec<T> = Vec::with_capacity(triplets.len());

        col_ptr.push(0);
        let mut cur_col: u32 = 0;
        let mut i = 0;
        let mut group = Vec::new();
        while i < triplets.len() {
            let (col, row, first) = triplets[i];
            let mut j = i + 1;
            while j < triplets.len() && triplets[j].0 == col && triplets[j].1 == row {
                j += 1;
            }
            report.merged_duplicates += j - i - 1;
            let val = if j == i + 1 {
                first
            } else {
                group.clear();
                group.extend(triplets[i..j].iter().map(|v| v.2));
                T::sum(&group, col as usize, row, strict, report)?
            };
            if !val.is_finite() {
                return Err(ScioError::new(
                    ErrorCode::ValidationError,
                    "non-finite coordinate",
                ));
            }
            i = j;
            if val == T::default() {
                continue;
            }
            while cur_col < col {
                col_ptr.push(row_idx.len() as u64);
                cur_col += 1;
            }
            row_idx.push(row);
            values.push(val);
        }
        while col_ptr.len() <= n_cells {
            col_ptr.push(row_idx.len() as u64);
        }

        Ok(Self {
            n_cells,
            n_genes,
            col_ptr,
            row_idx,
            values,
        })
    }
}

/// Whole-matrix summary computed over stored (non-zero) entries.
#[derive(Debug, Clone, Default)]
pub struct MatrixStats {
    /// Exact sum for unsigned input, including totals beyond the precision of f64.
    pub exact_total: Option<u128>,
    pub nnz: usize,
    pub total_counts: f64,
    /// Minimum over stored entries; 0 when the matrix is empty.
    pub min_count: f64,
    /// Maximum over stored entries; 0 when the matrix is empty.
    pub max_count: f64,
    /// `1 - nnz / (n_cells * n_genes)`; 1 for an empty shape.
    pub sparsity: f64,
    /// True for integral stored values, regardless of measurement units.
    pub is_integer: bool,
    /// At least one stored value is negative (scaled/centered data).
    pub has_negative: bool,
}

impl MatrixStats {
    pub fn from_matrix<T: Scalar>(matrix: &SoaCscMatrix<T>) -> Self {
        let mut acc = Summary::new::<T>();
        for &v in matrix.values() {
            acc.observe(v);
        }
        acc.finish(matrix)
    }
}

struct Summary {
    sum: f64,
    exact: Option<u128>,
    min: f64,
    max: f64,
    integral: bool,
}

impl Summary {
    fn new<T: Scalar>() -> Self {
        #[cfg(test)]
        qc_calls::STATS.with(|calls| calls.set(calls.get() + 1));
        Self {
            sum: 0.,
            exact: T::INTEGER.then_some(0),
            min: f64::MAX,
            max: f64::MIN,
            integral: true,
        }
    }
    fn observe<T: Scalar>(&mut self, value: T) {
        if let (Some(sum), Some(v)) = (&mut self.exact, value.as_count()) {
            *sum += u128::from(v);
        }
        let x = value.as_f64();
        self.sum += x;
        self.min = self.min.min(x);
        self.max = self.max.max(x);
        self.integral &= T::INTEGER || x.fract() == 0.;
    }
    fn finish<T: Scalar>(self, matrix: &SoaCscMatrix<T>) -> MatrixStats {
        let nnz = matrix.values.len();
        let size = matrix.n_cells as u64 * matrix.n_genes as u64;
        MatrixStats {
            nnz,
            exact_total: self.exact,
            total_counts: self.exact.map_or(self.sum, |s| s as f64),
            min_count: if nnz == 0 { 0. } else { self.min },
            max_count: if nnz == 0 { 0. } else { self.max },
            sparsity: if size == 0 {
                1.
            } else {
                1. - nnz as f64 / size as f64
            },
            is_integer: self.integral,
            has_negative: self.min < 0.,
        }
    }
}

/// Additional top-N requests share one scratch column. An empty list skips ranking.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct QcOptions {
    pub top_n: Vec<usize>,
    pub detection: bool,
}
impl Default for QcOptions {
    fn default() -> Self {
        Self {
            top_n: vec![TOP_FEATURES],
            detection: true,
        }
    }
}
impl QcOptions {
    pub fn sums_only() -> Self {
        Self {
            top_n: vec![],
            detection: false,
        }
    }
    pub fn scanpy() -> Self {
        Self {
            top_n: vec![50, 100, 200, 500],
            detection: true,
        }
    }
}

pub const TOP_FEATURES: usize = 50;
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Marginals {
    pub cell_total_counts: Vec<f64>,
    pub cell_n_features: Vec<u32>,
    /// Empty for signed data or when top-50 was not requested.
    pub cell_top_fraction: Vec<f32>,
    pub gene_total_counts: Vec<f64>,
    pub gene_n_cells: Vec<u32>,
    pub exact_cell_totals: Option<Vec<u128>>,
    pub exact_gene_totals: Option<Vec<u128>>,
    other_top: std::collections::BTreeMap<usize, Vec<f32>>,
}
impl Marginals {
    pub fn from_matrix<T: Scalar>(matrix: &SoaCscMatrix<T>) -> Self {
        Self::summarize(matrix, &QcOptions::default()).1
    }
    pub fn top_fraction(&self, n: usize) -> Option<&[f32]> {
        if n == TOP_FEATURES {
            (!self.cell_top_fraction.is_empty()).then_some(&self.cell_top_fraction)
        } else {
            self.other_top.get(&n).map(Vec::as_slice)
        }
    }
    pub(crate) fn summarize<T: Scalar>(
        matrix: &SoaCscMatrix<T>,
        options: &QcOptions,
    ) -> (MatrixStats, Self) {
        #[cfg(test)]
        qc_calls::MARGINALS.with(|calls| calls.set(calls.get() + 1));
        let (cells, genes) = (matrix.n_cells, matrix.n_genes);
        let mut summary = Summary::new::<T>();
        let mut out = Self {
            cell_total_counts: Vec::with_capacity(cells),
            cell_n_features: Vec::with_capacity(if options.detection { cells } else { 0 }),
            gene_total_counts: vec![0.; genes],
            gene_n_cells: if options.detection {
                vec![0; genes]
            } else {
                vec![]
            },
            exact_cell_totals: T::INTEGER.then(|| Vec::with_capacity(cells)),
            exact_gene_totals: T::INTEGER.then(|| vec![0; genes]),
            ..Self::default()
        };
        let mut ranks = options.top_n.clone();
        ranks.sort_unstable();
        ranks.dedup();
        ranks.retain(|n| *n > 0);
        for &n in &ranks {
            if n == TOP_FEATURES {
                out.cell_top_fraction.reserve(cells);
            } else {
                out.other_top.insert(n, Vec::with_capacity(cells));
            }
        }
        let mut scratch = Vec::<T>::new();
        for w in matrix.col_ptr.windows(2) {
            let span = w[0] as usize..w[1] as usize;
            let values = &matrix.values[span.clone()];
            let mut total = 0.;
            let mut exact = 0u128;
            for (&row, &value) in matrix.row_idx[span].iter().zip(values) {
                let gene = row as usize;
                summary.observe(value);
                if let (Some(totals), Some(x)) = (&mut out.exact_gene_totals, value.as_count()) {
                    totals[gene] += u128::from(x);
                    exact += u128::from(x);
                } else {
                    total += value.as_f64();
                    out.gene_total_counts[gene] += value.as_f64();
                }
                if options.detection {
                    out.gene_n_cells[gene] += 1;
                }
            }
            if let Some(totals) = &mut out.exact_cell_totals {
                totals.push(exact);
                total = exact as f64;
            }
            out.cell_total_counts.push(total);
            if options.detection {
                out.cell_n_features.push(values.len() as u32);
            }
            if ranks.is_empty() || summary.min < 0.0 {
                continue;
            }
            if values.len() > ranks[0] {
                scratch.clear();
                scratch.extend_from_slice(values);
            }
            let mut selected = 0;
            let mut sum = 0.;
            for &n in &ranks {
                let fraction = if total == 0. {
                    0.
                } else if n >= values.len() {
                    1.
                } else {
                    let remaining = values.len() - selected;
                    let pivot = values.len() - n;
                    scratch[..remaining]
                        .select_nth_unstable_by(pivot, |a, b| a.as_f64().total_cmp(&b.as_f64()));
                    sum += scratch[pivot..remaining]
                        .iter()
                        .map(|v| v.as_f64())
                        .sum::<f64>();
                    selected = n;
                    (sum / total) as f32
                };
                if n == TOP_FEATURES {
                    out.cell_top_fraction.push(fraction);
                } else if let Some(column) = out.other_top.get_mut(&n) {
                    column.push(fraction);
                }
            }
        }
        if let Some(totals) = &out.exact_gene_totals {
            for (sum, &exact) in out.gene_total_counts.iter_mut().zip(totals) {
                *sum = exact as f64;
            }
        }
        if summary.min < 0.0 || !summary.sum.is_finite() {
            out.cell_top_fraction.clear();
            out.other_top.clear();
        }
        (summary.finish(matrix), out)
    }

    pub fn fraction_in_gene_set<T: Scalar>(
        matrix: &SoaCscMatrix<T>,
        mask: &[bool],
    ) -> ScioResult<Vec<f32>> {
        Ok(Self::fractions_in_gene_sets(matrix, &[mask])?.remove(0))
    }
    /// Compute all requested gene-set fractions in a single pass over stored entries.
    pub fn fractions_in_gene_sets<T: Scalar>(
        matrix: &SoaCscMatrix<T>,
        masks: &[&[bool]],
    ) -> ScioResult<Vec<Vec<f32>>> {
        if masks.iter().any(|m| m.len() != matrix.n_genes) {
            return Err(ScioError::new(
                ErrorCode::ValidationError,
                "gene mask length does not match feature axis",
            ));
        }
        let mut out = vec![Vec::with_capacity(matrix.n_cells); masks.len()];
        let mut sums = vec![0.; masks.len()];
        for w in matrix.col_ptr.windows(2) {
            sums.fill(0.);
            let mut total = 0.;
            for i in w[0] as usize..w[1] as usize {
                let x = matrix.values[i].as_f64();
                total += x;
                if x < 0. || !total.is_finite() {
                    return Err(ScioError::new(
                        ErrorCode::ValidationError,
                        "fractions require nonnegative finite totals",
                    ));
                }
                for (sum, mask) in sums.iter_mut().zip(masks) {
                    if mask[matrix.row_idx[i] as usize] {
                        *sum += x;
                    }
                }
            }
            for (dest, &sum) in out.iter_mut().zip(&sums) {
                dest.push(if total == 0. {
                    0.
                } else {
                    (sum / total) as f32
                });
            }
        }
        Ok(out)
    }
}

/// A declared-versus-observed count.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CountMismatch {
    pub expected: usize,
    pub found: usize,
}

/// Everything a reader had to drop, merge or synthesize to produce the
/// canonical matrix.
///
/// The rules are the same for every format:
///
/// * **Lossy repairs** (`dropped_*`, `entry_count_mismatch`, `relabeled_*`,
///   `invalid_feature_types`) are errors in strict mode and are recorded in lenient mode.
/// * **Lossless normalizations** (`merged_duplicates`, `explicit_zeros`,
///   `duplicate_*` labels, `bom_stripped`) are recorded in both modes.
/// * Structural corruption (inconsistent index arrays, unreadable headers)
///   is always an error.
///
/// In strict mode every `dropped_*` counter and every mismatch is therefore
/// zero / `None`; the report is still worth persisting alongside the data
/// for provenance.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct IngestReport {
    /// Properties observed before coordinate reduction.
    pub negative_inputs: usize,
    pub fractional_inputs: usize,

    pub synthesized_gene_ids: usize,
    pub synthesized_barcodes: usize,
    pub substituted_symbols: usize,
    pub stripped_ensembl_versions: usize,
    pub renamed_gene_ids: usize,
    pub renamed_symbols: usize,
    pub normalized_id_collisions: usize,
    /// Original values for changed labels, indexed on the returned feature axis.
    pub original_gene_ids: Vec<(usize, String)>,
    pub original_gene_symbols: Vec<(usize, String)>,
    pub precision_loss_count: usize,
    pub underflow_count: usize,

    /// Entries whose coordinate lies outside the declared shape.
    pub dropped_out_of_range: usize,
    /// Entries whose value is NaN or infinite.
    pub dropped_non_finite: usize,
    /// Coordinates dropped after their duplicate sum could not fit in a finite f32.
    pub dropped_non_finite_sums: usize,
    /// Missing dense measurements interpreted as zero by an explicit policy.
    pub missing_values: usize,
    /// Explicitly stored zeros in a sparse input; never stored in the
    /// canonical matrix. Always 0 for dense inputs.
    pub explicit_zeros: usize,
    /// Duplicate coordinates that were summed into one entry.
    pub merged_duplicates: usize,
    /// Gene ids seen more than once; each occurrence keeps its own row.
    pub duplicate_gene_ids: Vec<String>,
    /// Barcodes seen more than once; each occurrence keeps its own column.
    pub duplicate_barcodes: Vec<String>,
    /// Gene label vector length disagreed with the matrix and was resized
    /// with synthesized labels.
    pub relabeled_genes: Option<CountMismatch>,
    /// The gene symbol vector was resized to the matrix's gene axis.
    pub relabeled_gene_symbols: Option<CountMismatch>,
    /// Barcode vector length disagreed with the matrix and was resized with
    /// synthesized labels.
    pub relabeled_barcodes: Option<CountMismatch>,
    /// Matrix Market header entry count disagreed with the entries found.
    pub entry_count_mismatch: Option<CountMismatch>,
    /// A UTF-8 byte order mark was removed from at least one text input.
    pub bom_stripped: bool,
    /// The matrix was stored cells x genes and was transposed to the
    /// canonical genes x cells orientation because the feature and barcode
    /// label counts matched the swapped dimensions.
    pub transposed: bool,
    /// Features removed by the caller's [`crate::FeatureTypeFilter`]. This is
    /// a requested selection, not a repair, so it affects neither
    /// [`Self::is_lossless`] nor [`Self::is_clean`].
    pub excluded_features: usize,
    /// Why a declared feature type column was discarded in lenient mode.
    pub invalid_feature_types: Option<String>,
    /// A feature type filter was requested but no usable column was available.
    /// When set, `invalid_feature_types` is `None` for an undeclared column.
    pub feature_type_filter_skipped: bool,
}

impl IngestReport {
    pub fn values_preserved(&self) -> bool {
        self.dropped_out_of_range == 0
            && self.dropped_non_finite == 0
            && self.dropped_non_finite_sums == 0
            && self.missing_values == 0
            && self.precision_loss_count == 0
            && self.underflow_count == 0
    }
    pub fn labels_preserved(&self) -> bool {
        self.relabeled_genes.is_none()
            && self.relabeled_gene_symbols.is_none()
            && self.relabeled_barcodes.is_none()
            && self.invalid_feature_types.is_none()
            && self.synthesized_gene_ids == 0
            && self.synthesized_barcodes == 0
            && self.substituted_symbols == 0
            && self.stripped_ensembl_versions == 0
            && self.renamed_gene_ids == 0
            && self.renamed_symbols == 0
    }
    pub fn is_complete(&self) -> bool {
        self.entry_count_mismatch.is_none()
            && self.dropped_out_of_range == 0
            && self.dropped_non_finite == 0
            && self.dropped_non_finite_sums == 0
            && self.missing_values == 0
    }
    /// Requested feature selection and exact duplicate reductions are intentional.
    pub fn is_lossless(&self) -> bool {
        self.values_preserved() && self.labels_preserved() && self.is_complete()
    }

    /// True when the report has nothing to say at all.
    pub fn is_clean(&self) -> bool {
        self.is_lossless()
            && self.explicit_zeros == 0
            && self.merged_duplicates == 0
            && self.duplicate_gene_ids.is_empty()
            && self.duplicate_barcodes.is_empty()
            && !self.bom_stripped
            && !self.transposed
            && !self.feature_type_filter_skipped
    }
}

/// Whether a matrix holds every droplet/bead or only called cells.
///
/// Empty-droplet detection and ambient-RNA correction need the raw matrix;
/// most downstream steps expect the filtered one. Inferred from Cell Ranger
/// and BD Rhapsody naming (`raw_feature_bc_matrix`, `filtered_…`,
/// `_Unfiltered_`), `Unknown` otherwise.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
#[non_exhaustive]
pub enum MatrixKind {
    #[default]
    Unknown,
    /// All barcodes, before cell calling.
    Raw,
    /// Barcodes that passed cell calling.
    Filtered,
}

impl MatrixKind {
    /// Infers the kind from any path component (directory or file name).
    pub fn from_path(path: &std::path::Path) -> Self {
        for comp in path.components().rev() {
            let name = comp.as_os_str().to_string_lossy().to_ascii_lowercase();
            if name.contains("unfiltered")
                || name.contains("raw_feature_bc_matrix")
                || name.contains("raw_gene_bc_matrices")
            {
                return Self::Raw;
            }
            if name.contains("filtered_feature_bc_matrix")
                || name.contains("filtered_gene_bc_matrices")
                || name.contains("filtered")
            {
                return Self::Filtered;
            }
        }
        Self::Unknown
    }
}

/// Meaning declared by the producer or caller. A layer name, filename
/// or integer-looking values alone never establish the measurement unit.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
#[non_exhaustive]
pub enum ExpressionScale {
    #[default]
    Unknown,
    RawUmi,
    RawReadCounts,
    WeightedCounts,
    Normalized,
    LogNormalized,
    Scaled,
    Binary,
}

#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum ScaleEvidence {
    #[default]
    Unspecified,
    Caller,
}

/// Where the data came from and which dialect of the format it used;
/// meant to be persisted next to the canonical matrix.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Provenance {
    pub expression_scale: ExpressionScale,
    pub scale_evidence: ScaleEvidence,

    /// The file the matrix was actually read from (after directory
    /// resolution), e.g. `…/matrix.mtx.gz` or `…/Sample_DBEC_MolsPerCell.csv`.
    pub source_path: std::path::PathBuf,
    /// Format dialect: `mtx-v3` / `mtx-v2` / `mtx`, `bd-molspercell-dbec` /
    /// `bd-molspercell-rsec` / `bd-molspercell` / `bd-raw-counts`,
    /// `dense-gene-major` / `dense-cell-major`, `anndata-<encoding-version>`
    /// / `anndata-legacy`, `cellranger-h5-v3` / `cellranger-h5-v2`.
    pub dialect: String,
    /// Prefix of a prefixed MEX triplet (`<prefix>_matrix.mtx`).
    pub dataset_prefix: Option<String>,
    pub feature_path: Option<std::path::PathBuf>,
    pub barcode_path: Option<std::path::PathBuf>,
    /// Raw (all droplets) or filtered (called cells), when the naming says.
    pub matrix_kind: MatrixKind,
    /// Matrix read from an AnnData file: `X`, `raw/X` or `layers/<name>`.
    pub matrix_source: Option<String>,
    pub gene_id_column: Option<String>,
    pub gene_symbol_column: Option<String>,
}

#[derive(Debug, Clone, Default)]
pub struct InputMetadata {
    pub format: String,
    pub n_cells: usize,
    pub n_genes: usize,
    pub var_index: Option<Vec<String>>,
    pub gene_ids: Vec<String>,
    pub gene_symbols: Vec<String>,
    pub barcodes: Vec<String>,
    pub stats: MatrixStats,
    /// Per-cell and per-gene marginals of the canonical matrix.
    pub marginals: Marginals,
    /// Per-feature modality as declared by the source (10x `features.tsv`
    /// third column, anndata `var/feature_types`), e.g. `Gene Expression`,
    /// `Antibody Capture`. `None` when the source carries no such column.
    pub feature_types: Option<Vec<String>>,
    /// What the reader tolerated or repaired; see [`IngestReport`].
    pub report: IngestReport,
    /// Source file, dialect and raw/filtered kind; see [`Provenance`].
    pub provenance: Provenance,
}

/// Cheap probe of an input's dimensions, read from headers and label files
/// without parsing matrix entries. Feature types are carried so the
/// modality filter can be applied to the gene count.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub(crate) struct ShapeProbe {
    pub n_cells: usize,
    pub n_genes: usize,
    pub feature_types: Option<Vec<String>>,
}

#[derive(Debug, Clone)]
pub struct CanonicalData<T = f32> {
    pub metadata: InputMetadata,
    pub matrix: SoaCscMatrix<T>,
}

#[cfg(test)]
pub(crate) mod qc_calls {
    use std::cell::Cell;

    thread_local! {
        pub(crate) static STATS: Cell<usize> = const { Cell::new(0) };
        pub(crate) static MARGINALS: Cell<usize> = const { Cell::new(0) };
    }

    pub(crate) fn counts() -> (usize, usize) {
        (STATS.with(Cell::get), MARGINALS.with(Cell::get))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn matrix(cells: usize, genes: usize, triplets: Vec<(u32, u32, f32)>) -> (SoaCscMatrix, usize) {
        SoaCscMatrix::<f32>::try_from_triplets(cells, genes, triplets).unwrap()
    }

    #[test]
    fn from_triplets_sums_duplicates_and_sorts_rows() {
        let (m, merged) = matrix(
            2,
            3,
            vec![(1, 2, 1.0), (0, 1, 2.0), (0, 1, 3.0), (0, 0, 4.0)],
        );
        assert_eq!(merged, 1);
        assert_eq!(m.col_ptr, vec![0, 2, 3]);
        assert_eq!(m.row_idx, vec![0, 1, 2]);
        assert_eq!(m.values, vec![4.0, 5.0, 1.0]);
        m.validate().unwrap();
    }

    #[test]
    fn from_triplets_drops_entries_that_cancel_to_zero() {
        let (m, merged) = matrix(1, 1, vec![(0, 0, 2.0), (0, 0, -2.0)]);
        assert_eq!(merged, 1);
        assert!(m.values.is_empty());
        assert_eq!(m.col_ptr, vec![0, 0]);
        m.validate().unwrap();
    }

    #[test]
    fn from_triplets_handles_empty_and_trailing_empty_columns() {
        let (m, _) = matrix(3, 2, vec![(0, 1, 1.0)]);
        assert_eq!(m.col_ptr, vec![0, 1, 1, 1]);
        m.validate().unwrap();
        let (e, _) = matrix(0, 0, vec![]);
        assert_eq!(e.col_ptr, vec![0]);
        e.validate().unwrap();
    }

    #[test]
    fn validate_rejects_non_canonical_layouts() {
        let base = SoaCscMatrix {
            n_cells: 1,
            n_genes: 3,
            col_ptr: vec![0, 2],
            row_idx: vec![0, 1],
            values: vec![1.0, 1.0],
        };
        base.validate().unwrap();

        let dup = SoaCscMatrix {
            row_idx: vec![1, 1],
            ..base.clone()
        };
        assert_eq!(dup.validate().unwrap_err().code, ErrorCode::ValidationError);

        let unsorted = SoaCscMatrix {
            row_idx: vec![2, 0],
            ..base.clone()
        };
        assert!(unsorted.validate().is_err());

        let bad_ptr = SoaCscMatrix {
            n_cells: 2,
            col_ptr: vec![0, 2, 1],
            row_idx: vec![0, 1],
            values: vec![1.0, 1.0],
            ..base.clone()
        };
        assert!(bad_ptr.validate().is_err());

        let bad_start = SoaCscMatrix {
            col_ptr: vec![1, 2],
            ..base.clone()
        };
        assert!(bad_start.validate().is_err());
    }

    #[test]
    fn retain_genes_renumbers_rows_and_keeps_canonical_form() {
        // 2 cells x 4 genes; keep genes 1 and 3.
        let (m, _) = matrix(
            2,
            4,
            vec![
                (0, 0, 1.0),
                (0, 1, 2.0),
                (0, 3, 3.0),
                (1, 2, 4.0),
                (1, 3, 5.0),
            ],
        );
        let r = m.retain_genes(&[false, true, false, true]).unwrap();
        assert_eq!(r.n_genes, 2);
        assert_eq!(r.n_cells, 2);
        assert_eq!(r.col_ptr, vec![0, 2, 3]);
        assert_eq!(r.row_idx, vec![0, 1, 1]);
        assert_eq!(r.values, vec![2.0, 3.0, 5.0]);
        r.validate().unwrap();

        let none = m.retain_genes(&[false; 4]).unwrap();
        assert_eq!(none.n_genes, 0);
        assert_eq!(none.col_ptr, vec![0, 0, 0]);
        none.validate().unwrap();

        assert!(m.retain_genes(&[true; 3]).is_err());
    }

    #[test]
    fn matrix_kind_from_path_components() {
        use std::path::Path;
        assert_eq!(
            MatrixKind::from_path(Path::new("/run/outs/raw_feature_bc_matrix/matrix.mtx.gz")),
            MatrixKind::Raw
        );
        assert_eq!(
            MatrixKind::from_path(Path::new("/run/outs/filtered_feature_bc_matrix.h5")),
            MatrixKind::Filtered
        );
        assert_eq!(
            MatrixKind::from_path(Path::new(
                "/bd/S_RSEC_MolsPerCell_Unfiltered_MEX/matrix.mtx"
            )),
            MatrixKind::Raw
        );
        assert_eq!(
            MatrixKind::from_path(Path::new("/data/sample.h5ad")),
            MatrixKind::Unknown
        );
    }

    #[test]
    fn report_classification() {
        let clean = IngestReport::default();
        assert!(clean.is_clean() && clean.is_lossless());
        let merged = IngestReport {
            merged_duplicates: 2,
            ..Default::default()
        };
        assert!(merged.is_lossless() && !merged.is_clean());
        let lossy = IngestReport {
            dropped_non_finite: 1,
            ..Default::default()
        };
        assert!(!lossy.is_lossless());
    }

    #[test]
    fn try_from_triplets_rejects_out_of_shape_coordinates() {
        assert!(SoaCscMatrix::<f32>::try_from_triplets(2, 2, vec![(2, 0, 1.0)]).is_err());
        assert!(SoaCscMatrix::<f32>::try_from_triplets(2, 2, vec![(0, 2, 1.0)]).is_err());
        let (m, merged) =
            SoaCscMatrix::<f32>::try_from_triplets(2, 2, vec![(1, 1, 1.0), (1, 1, 2.0)]).unwrap();
        assert_eq!(merged, 1);
        assert_eq!(m.values, vec![3.0]);
    }

    #[test]
    fn check_dims_rejects_u32_overflow() {
        SoaCscMatrix::<f32>::check_dims(10, 10).unwrap();
        assert!(SoaCscMatrix::<f32>::check_dims(usize::MAX, 1).is_err());
    }

    #[test]
    fn stats_from_matrix() {
        let (m, _) = matrix(2, 2, vec![(0, 0, 3.0), (1, 1, 1.0)]);
        let s = MatrixStats::from_matrix(&m);
        assert_eq!(s.nnz, 2);
        assert_eq!(s.total_counts, 4.0);
        assert_eq!(s.min_count, 1.0);
        assert_eq!(s.max_count, 3.0);
        assert_eq!(s.sparsity, 0.5);
        assert!(s.is_integer);
        assert!(!s.has_negative);
        let empty = MatrixStats::from_matrix(&matrix(0, 5, vec![]).0);
        assert_eq!(empty.sparsity, 1.0);
        assert_eq!(empty.min_count, 0.0);
        assert!(empty.is_integer);
        assert!(!empty.has_negative);
    }

    #[test]
    fn stats_flag_non_integer_and_negative_values() {
        let (m, _) = matrix(1, 2, vec![(0, 0, 1.5), (0, 1, 2.0)]);
        let s = MatrixStats::from_matrix(&m);
        assert!(!s.is_integer);
        assert!(!s.has_negative);
        let (m, _) = matrix(1, 2, vec![(0, 0, -1.0), (0, 1, 2.0)]);
        let s = MatrixStats::from_matrix(&m);
        assert!(s.is_integer);
        assert!(s.has_negative);
    }

    #[test]
    fn marginals_on_a_small_matrix() {
        // 3 cells x 3 genes; cell 2 is empty.
        let (m, _) = matrix(
            3,
            3,
            vec![(0, 0, 5.0), (0, 2, 1.0), (1, 1, 3.0), (1, 2, 2.0)],
        );
        let mg = Marginals::from_matrix(&m);
        assert_eq!(mg.cell_total_counts, vec![6.0, 5.0, 0.0]);
        assert_eq!(mg.cell_n_features, vec![2, 2, 0]);
        assert_eq!(mg.cell_top_fraction, vec![1.0, 1.0, 0.0]);
        assert_eq!(mg.gene_total_counts, vec![5.0, 3.0, 3.0]);
        assert_eq!(mg.gene_n_cells, vec![1, 1, 2]);

        let mito = Marginals::fraction_in_gene_set(&m, &[false, false, true]).unwrap();
        assert!((mito[0] - 1.0 / 6.0).abs() < 1e-6);
        assert!((mito[1] - 0.4).abs() < 1e-6);
        assert_eq!(mito[2], 0.0);
        assert!(Marginals::fraction_in_gene_set(&m, &[true; 2]).is_err());
    }

    #[test]
    fn top_fraction_uses_the_largest_entries() {
        // One cell with 60 genes: 59 ones and a single 41 -> top 50 = 41 + 49.
        let mut triplets: Vec<(u32, u32, f32)> = (0..59).map(|g| (0, g, 1.0)).collect();
        triplets.push((0, 59, 41.0));
        let (m, _) = matrix(1, 60, triplets);
        let mg = Marginals::from_matrix(&m);
        assert_eq!(mg.cell_total_counts, vec![100.0]);
        assert_eq!(mg.cell_n_features, vec![60]);
        assert!((mg.cell_top_fraction[0] - 0.90).abs() < 1e-6);
    }
}
