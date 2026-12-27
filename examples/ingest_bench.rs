//! Generate equivalent fixtures and measure one public read in a fresh process.
//! See the README for the command line and measurement protocol.

use std::error::Error;
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::Path;
use std::time::Instant;

use flate2::{Compression, write::GzEncoder};
use kira_scio::{ReadLimits, Reader};

type BenchResult<T> = Result<T, Box<dyn Error>>;

#[derive(Clone, Copy)]
struct Workload {
    cells: usize,
    genes: usize,
    per_cell: usize,
}

impl Workload {
    fn parse(args: &[String]) -> BenchResult<Self> {
        let workload = match args {
            [] => Self {
                cells: 2_000,
                genes: 4_000,
                per_cell: 256,
            },
            [cells, genes, per_cell] => Self {
                cells: cells.parse()?,
                genes: genes.parse()?,
                per_cell: per_cell.parse()?,
            },
            _ => return Err("provide all three dimensions or use the defaults".into()),
        };
        let limits = ReadLimits::default();
        if workload.cells == 0
            || workload.cells > limits.max_axis_len
            || workload.genes > limits.max_axis_len
            || !(1..=workload.genes).contains(&workload.per_cell)
            || workload
                .cells
                .checked_mul(workload.per_cell)
                .is_none_or(|count| count > limits.max_entries)
        {
            return Err("shape and entries per cell must fit the default reader limits".into());
        }
        Ok(workload)
    }

    fn nnz(self) -> usize {
        self.cells * self.per_cell
    }

    #[cfg(feature = "h5ad")]
    fn dense_len(self) -> Option<usize> {
        self.cells.checked_mul(self.genes)
    }

    fn gene(self, cell: usize, slot: usize) -> usize {
        let stride = self.genes / self.per_cell;
        let jitter = (cell.wrapping_mul(17).wrapping_add(slot.wrapping_mul(13))) % stride;
        slot * stride + jitter
    }
}

fn count(cell: usize, gene: usize) -> u32 {
    1 + (cell.wrapping_mul(3).wrapping_add(gene.wrapping_mul(5)) % 31) as u32
}

fn write_mtx(
    mut output: impl Write,
    workload: Workload,
    order: impl Iterator<Item = usize>,
) -> std::io::Result<()> {
    writeln!(output, "%%MatrixMarket matrix coordinate integer general")?;
    writeln!(
        output,
        "{} {} {}",
        workload.genes,
        workload.cells,
        workload.nnz()
    )?;
    for entry in order {
        let cell = entry / workload.per_cell;
        let gene = workload.gene(cell, entry % workload.per_cell);
        writeln!(output, "{} {} {}", gene + 1, cell + 1, count(cell, gene))?;
    }
    Ok(())
}

fn shuffled_entries(nnz: usize) -> Vec<usize> {
    let mut entries: Vec<_> = (0..nnz).collect();
    let mut state = 0x9e37_79b9_7f4a_7c15_u64;
    for i in (1..nnz).rev() {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        entries.swap(i, (state % (i as u64 + 1)) as usize);
    }
    entries
}

fn generate(root: &Path, workload: Workload) -> BenchResult<()> {
    #[cfg(feature = "h5ad")]
    if workload
        .dense_len()
        .is_none_or(|count| count > ReadLimits::default().max_entries)
    {
        return Err("dense H5AD shape exceeds the default entry limit".into());
    }

    fs::create_dir(root)?;
    for name in ["mtx-sorted", "mtx-unsorted", "mtx-gzip"] {
        let dir = root.join(name);
        fs::create_dir(&dir)?;
        let mut features = BufWriter::new(File::create(dir.join("genes.tsv"))?);
        for gene in 0..workload.genes {
            writeln!(features, "G{gene}\tG{gene}")?;
        }
        features.flush()?;
        let mut barcodes = BufWriter::new(File::create(dir.join("barcodes.tsv"))?);
        for cell in 0..workload.cells {
            writeln!(barcodes, "C{cell}")?;
        }
        barcodes.flush()?;

        if name == "mtx-gzip" {
            let file = BufWriter::new(File::create(dir.join("matrix.mtx.gz"))?);
            let mut encoder = GzEncoder::new(file, Compression::default());
            write_mtx(&mut encoder, workload, 0..workload.nnz())?;
            encoder.finish()?.flush()?;
        } else {
            let mut file = BufWriter::new(File::create(dir.join("matrix.mtx"))?);
            if name == "mtx-unsorted" {
                write_mtx(
                    &mut file,
                    workload,
                    shuffled_entries(workload.nnz()).into_iter(),
                )?;
            } else {
                write_mtx(&mut file, workload, 0..workload.nnz())?;
            }
            file.flush()?;
        }
    }
    #[cfg(any(feature = "h5ad", feature = "tenx-h5"))]
    hdf5_fixtures::generate(root, workload)?;
    Ok(())
}

#[cfg(any(feature = "h5ad", feature = "tenx-h5"))]
mod hdf5_fixtures {
    use super::{BenchResult, Path, Workload, count};
    use hdf5::{File, Group, H5Type, types::FixedAscii};

    fn write<T: H5Type>(group: &Group, name: &str, values: &[T]) -> hdf5::Result<()> {
        group.new_dataset_builder().with_data(values).create(name)?;
        Ok(())
    }

    #[cfg(feature = "h5ad")]
    fn create_anndata(
        path: &Path,
        barcodes: &[FixedAscii<16>],
        genes: &[FixedAscii<16>],
    ) -> hdf5::Result<File> {
        let file = File::create(path)?;
        write(&file.create_group("obs")?, "_index", barcodes)?;
        write(&file.create_group("var")?, "_index", genes)?;
        Ok(file)
    }

    pub(super) fn generate(root: &Path, workload: Workload) -> BenchResult<()> {
        let barcodes: Vec<_> = (0..workload.cells)
            .map(|i| FixedAscii::<16>::from_ascii(&format!("C{i}")))
            .collect::<Result<_, _>>()?;
        let genes: Vec<_> = (0..workload.genes)
            .map(|i| FixedAscii::<16>::from_ascii(&format!("G{i}")))
            .collect::<Result<_, _>>()?;
        let indptr: Vec<_> = (0..=workload.cells)
            .map(|i| (i * workload.per_cell) as u64)
            .collect();
        let mut row_idx = Vec::with_capacity(workload.nnz());
        let mut values = Vec::with_capacity(workload.nnz());
        for cell in 0..workload.cells {
            for slot in 0..workload.per_cell {
                let gene = workload.gene(cell, slot);
                row_idx.push(gene as u32);
                values.push(count(cell, gene));
            }
        }

        #[cfg(feature = "tenx-h5")]
        {
            let file = File::create(root.join("tenx.h5"))?;
            let group = file.create_group("matrix")?;
            write(&group, "barcodes", &barcodes)?;
            write(&group.create_group("features")?, "id", &genes)?;
            write(
                &group,
                "shape",
                &[workload.genes as u64, workload.cells as u64],
            )?;
            write(&group, "indptr", &indptr)?;
            write(&group, "indices", &row_idx)?;
            write(&group, "data", &values)?;
        }

        #[cfg(feature = "h5ad")]
        {
            use hdf5::types::VarLenUnicode;

            let file = create_anndata(&root.join("csr.h5ad"), &barcodes, &genes)?;
            let group = file.create_group("X")?;
            group
                .new_attr::<VarLenUnicode>()
                .shape(())
                .create("encoding-type")?
                .write_scalar(&"csr_matrix".parse::<VarLenUnicode>()?)?;
            group
                .new_attr_builder()
                .with_data(&[workload.cells as i64, workload.genes as i64])
                .create("shape")?;
            write(&group, "indptr", &indptr)?;
            write(&group, "indices", &row_idx)?;
            write(&group, "data", &values)?;

            let csc = create_anndata(&root.join("csc.h5ad"), &barcodes, &genes)?;
            let x = csc.create_group("X")?;
            x.new_attr::<VarLenUnicode>()
                .shape(())
                .create("encoding-type")?
                .write_scalar(&"csc_matrix".parse::<VarLenUnicode>()?)?;
            x.new_attr_builder()
                .with_data(&[workload.cells as i64, workload.genes as i64])
                .create("shape")?;
            let mut columns = vec![Vec::new(); workload.genes];
            for (cell, offsets) in indptr.windows(2).enumerate() {
                for i in offsets[0] as usize..offsets[1] as usize {
                    columns[row_idx[i] as usize].push((cell as u32, values[i]));
                }
            }
            let mut ptr = vec![0u64];
            let mut cells = Vec::with_capacity(workload.nnz());
            let mut counts = Vec::with_capacity(workload.nnz());
            for column in columns {
                for (cell, count) in column {
                    cells.push(cell);
                    counts.push(count);
                }
                ptr.push(cells.len() as u64);
            }
            write(&x, "indptr", &ptr)?;
            write(&x, "indices", &cells)?;
            write(&x, "data", &counts)?;

            let mut dense = vec![0u32; workload.dense_len().unwrap()];
            for (cell, offsets) in indptr.windows(2).enumerate() {
                for i in offsets[0] as usize..offsets[1] as usize {
                    dense[cell * workload.genes + row_idx[i] as usize] = values[i];
                }
            }
            let file = create_anndata(&root.join("dense.h5ad"), &barcodes, &genes)?;
            file.new_dataset::<u32>()
                .shape((workload.cells, workload.genes))
                .create("X")?
                .write_raw(&dense)?;
        }
        Ok(())
    }
}

fn measure(path: &Path, workload: Workload, probe: bool) -> BenchResult<()> {
    if probe {
        let reader = Reader::new(path);
        let start = Instant::now();
        let shape = reader.read_shape()?;
        let shape_time = start.elapsed();
        assert_eq!(shape, (workload.cells, workload.genes));
        let start = Instant::now();
        let matrix = reader.read_matrix()?;
        let read_time = start.elapsed();
        let start = Instant::now();
        let first = reader.read_metadata_shared()?;
        let fresh = start.elapsed();
        let start = Instant::now();
        let next = reader.read_metadata_shared()?;
        let repeat = start.elapsed();
        assert_eq!(first.marginals, next.marginals);
        verify(workload, &matrix, &first)?;
        println!(
            "shape_us={} matrix_us={} metadata_us={} repeat_us={} shared={} oracle=pass",
            shape_time.as_micros(),
            read_time.as_micros(),
            fresh.as_micros(),
            repeat.as_micros(),
            std::sync::Arc::ptr_eq(&first, &next)
        );
        return Ok(());
    }
    let started = Instant::now();
    let data = Reader::new(path).read_all()?;
    let elapsed = started.elapsed().as_secs_f64();

    verify(workload, &data.matrix, &data.metadata)?;
    println!(
        "{} read_all_seconds={elapsed:.6} nnz={} entries_per_second={:.0} oracle=pass",
        path.display(),
        workload.nnz(),
        workload.nnz() as f64 / elapsed
    );
    #[cfg(target_os = "linux")]
    if let Ok(status) = fs::read_to_string("/proc/self/status")
        && let Some(kib) = status
            .lines()
            .find_map(|line| line.strip_prefix("VmHWM:"))
            .and_then(|field| field.split_whitespace().next())
    {
        println!("peak_rss_kib={kib}");
    }
    Ok(())
}

fn verify(
    workload: Workload,
    matrix: &kira_scio::SoaCscMatrix,
    metadata: &kira_scio::InputMetadata,
) -> BenchResult<()> {
    assert_eq!(
        (matrix.n_cells(), matrix.n_genes()),
        (workload.cells, workload.genes)
    );
    assert_eq!(matrix.values().len(), workload.nnz());
    assert!(metadata.report.is_clean());
    let totals = &metadata.marginals.cell_total_counts;
    assert_eq!(totals.len(), workload.cells);
    for (cell, &observed_total) in totals.iter().enumerate() {
        let start = cell * workload.per_cell;
        assert_eq!(matrix.col_ptr()[cell] as usize, start);
        let mut total = 0.0;
        for slot in 0..workload.per_cell {
            let gene = workload.gene(cell, slot);
            let value = count(cell, gene);
            assert_eq!(matrix.row_idx()[start + slot] as usize, gene);
            assert_eq!(matrix.values()[start + slot], value as f32);
            total += f64::from(value);
        }
        assert_eq!(observed_total, total);
    }
    assert_eq!(matrix.col_ptr()[workload.cells] as usize, workload.nnz());
    Ok(())
}

fn main() -> BenchResult<()> {
    let args: Vec<_> = std::env::args().skip(1).collect();
    let [command, path, dimensions @ ..] = args.as_slice() else {
        return Err(
            "usage: ingest_bench <generate|measure|probe> <path> [cells genes entries_per_cell]"
                .into(),
        );
    };
    let workload = Workload::parse(dimensions)?;
    let path = Path::new(path);
    match command.as_str() {
        "generate" => generate(path, workload),
        "measure" | "probe" => measure(path, workload, command == "probe"),
        _ => Err("expected generate, measure or probe".into()),
    }
}
