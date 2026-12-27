//! Emit a matrix and its QC in a tabular format for independent validation.

use std::fmt::Display;
use std::io::{self, BufWriter, Write};
use std::path::Path;

use kira_scio::{FeatureTypeFilter, H5adSource, InputMetadata, Marginals, Reader};

fn hex_label(out: &mut impl Write, label: &str) -> io::Result<()> {
    for byte in label.bytes() {
        write!(out, "{byte:02x}")?;
    }
    Ok(())
}

fn write_snapshot<T: Display>(
    out: &mut impl Write,
    metadata: &InputMetadata,
    pointers: &[u64],
    rows: &[u32],
    values: &[T],
    fractions: &[f32],
) -> io::Result<()> {
    let marginals = &metadata.marginals;
    writeln!(
        out,
        "matrix\t{}\t{}\t{}\t{}",
        metadata.n_cells, metadata.n_genes, metadata.stats.nnz, metadata.stats.total_counts,
    )?;
    for (gene, (id, symbol)) in metadata
        .gene_ids
        .iter()
        .zip(&metadata.gene_symbols)
        .enumerate()
    {
        write!(out, "gene\t{gene}\t")?;
        hex_label(out, id)?;
        write!(out, "\t")?;
        hex_label(out, symbol)?;
        writeln!(
            out,
            "\t{}\t{}",
            marginals.gene_total_counts[gene], marginals.gene_n_cells[gene],
        )?;
    }
    for (cell, barcode) in metadata.barcodes.iter().enumerate() {
        write!(out, "cell\t{cell}\t")?;
        hex_label(out, barcode)?;
        writeln!(
            out,
            "\t{}\t{}\t{}\t{}",
            marginals.cell_total_counts[cell],
            marginals.cell_n_features[cell],
            marginals.cell_top_fraction[cell],
            fractions[cell],
        )?;
    }
    for (cell, offsets) in pointers.windows(2).enumerate() {
        for i in offsets[0] as usize..offsets[1] as usize {
            writeln!(out, "entry\t{cell}\t{}\t{}", rows[i], values[i])?;
        }
    }
    Ok(())
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args = std::env::args().skip(1).collect::<Vec<_>>();
    let [path, numeric, source, modalities] = args.as_slice() else {
        return Err("usage: verify_matrix INPUT u64|f64 X|raw/X|LAYER all|rna".into());
    };
    let source = match source.as_str() {
        "X" => H5adSource::X,
        "raw/X" => H5adSource::RawX,
        layer => H5adSource::Layer(layer.to_owned()),
    };
    let modalities = match modalities.as_str() {
        "all" => FeatureTypeFilter::All,
        "rna" => FeatureTypeFilter::GeneExpression,
        _ => return Err("expected all or rna for modality selection".into()),
    };
    let reader = Reader::new(Path::new(path))
        .with_feature_types(modalities)
        .with_h5ad_source(source)
        .with_ensembl_stripping(false);
    let mut out = BufWriter::new(io::stdout().lock());
    macro_rules! snapshot {
        ($ty:ty) => {{
            let data = reader.read_typed::<$ty>()?;
            let mask = data
                .metadata
                .gene_symbols
                .iter()
                .map(|name| name.starts_with("MT-"))
                .collect::<Vec<_>>();
            let fractions = Marginals::fraction_in_gene_set(&data.matrix, &mask)?;
            write_snapshot(
                &mut out,
                &data.metadata,
                data.matrix.col_ptr(),
                data.matrix.row_idx(),
                data.matrix.values(),
                &fractions,
            )?;
        }};
    }
    match numeric.as_str() {
        "u64" => snapshot!(u64),
        "f64" => snapshot!(f64),
        _ => return Err("expected u64 or f64 for numeric type".into()),
    }
    out.flush()?;
    Ok(())
}
