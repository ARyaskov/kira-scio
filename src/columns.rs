use crate::{IngestReport, Scalar, ScioResult};
// Scratch arrays may contain unordered or repeated indices until finalized.
#[derive(Default)]
pub(crate) struct CscBuffers<T> {
    pub(crate) col_ptr: Vec<u64>,
    pub(crate) row_idx: Vec<u32>,
    pub(crate) values: Vec<T>,
}

/// Finish the CSC in place: only unsorted cell-major columns need a stable
/// sort, and only repeated rows need the duplicate reduction.
pub(crate) fn canonicalize_columns<T: Scalar>(
    columns: &mut CscBuffers<T>,
    strict: bool,
    report: &mut IngestReport,
) -> ScioResult<()> {
    let mut scratch = Vec::new();
    let mut start = 0;
    let mut write = 0;
    let n_cells = columns.col_ptr.len() - 1;
    for cell in 0..n_cells {
        let end = columns.col_ptr[cell + 1] as usize;
        columns.col_ptr[cell] = write as u64;
        let rows = &mut columns.row_idx[start..end];
        if rows.is_sorted_by(|a, b| a < b)
            && (report.explicit_zeros == 0 || !columns.values[start..end].contains(&T::default()))
        {
            if write != start {
                columns.row_idx.copy_within(start..end, write);
                columns.values.copy_within(start..end, write);
            }
            write += end - start;
        } else {
            if !rows.is_sorted() {
                let values = &mut columns.values[start..end];
                scratch.clear();
                scratch.extend(rows.iter().copied().zip(values.iter().copied()));
                scratch.sort_by_key(|&(row, _)| row);
                for ((row, value), &(sorted_row, sorted_value)) in
                    rows.iter_mut().zip(values).zip(&scratch)
                {
                    *row = sorted_row;
                    *value = sorted_value;
                }
            }

            let mut read = start;
            while read < end {
                let gene = columns.row_idx[read];
                let first = read;
                read += 1;
                while read < end && columns.row_idx[read] == gene {
                    read += 1;
                }
                report.merged_duplicates += read - first - 1;
                let value = if read == first + 1 {
                    columns.values[first]
                } else {
                    T::sum(&columns.values[first..read], cell, gene, strict, report)?
                };
                if value != T::default() {
                    columns.row_idx[write] = gene;
                    columns.values[write] = value;
                    write += 1;
                }
            }
        }
        start = end;
    }
    columns.col_ptr[n_cells] = write as u64;
    columns.row_idx.truncate(write);
    columns.values.truncate(write);
    Ok(())
}
