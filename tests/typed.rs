mod common;
use kira_scio::{ErrorCode, Reader};
#[test]
fn exact_unsigned_and_checked_narrowing() {
    let d = common::temp_dir("typed");
    let p=d.file("matrix.mtx","%%MatrixMarket matrix coordinate integer general\n2 1 3\n1 1 16777217\n2 1 9007199254740992\n2 1 1\n");
    let reader = Reader::new(&p);
    assert!(reader.read_matrix().is_err());
    let exact = reader.read_typed::<u64>().unwrap();
    assert_eq!(exact.matrix.values(), [16777217, 9007199254740993]);
    assert_eq!(exact.metadata.stats.exact_total, Some(9007199271518210));
    assert_eq!(
        reader.read_mtx_counts().unwrap().values(),
        exact.matrix.values()
    );
    assert!(reader.read_typed::<u32>().is_err());
    assert!(reader.read_typed::<f64>().is_err());
    let md = reader.with_strict(false).read_metadata().unwrap();
    assert!(md.report.precision_loss_count > 0);
    assert!(!md.report.values_preserved());
}
#[test]
fn exact_counts_never_wrap_or_cast_fractional_data() {
    let d = common::temp_dir("overflow");
    for (i, value) in ["18446744073709551615", "-1", "2.5"].iter().enumerate() {
        let p = d.file(
            &format!("case{i}.mtx"),
            &format!(
                "%%MatrixMarket matrix coordinate integer general\n1 1 2\n1 1 {value}\n1 1 1\n"
            ),
        );
        assert!(Reader::new(p).read_typed::<u64>().is_err());
    }
    let p = d.file("integer.tsv", "gene\tC1\nG\t4294967295\n");
    assert_eq!(
        Reader::new(p).read_typed::<u32>().unwrap().matrix.values(),
        [u32::MAX]
    );
    let p = d.file(
        "real.tsv",
        "gene\tC1\nG\t0.00000000000000000000000000000000000000000000000001\n",
    );
    assert_eq!(
        Reader::new(&p).read_all().unwrap_err().code,
        ErrorCode::ValidationError
    );
    assert_eq!(
        Reader::new(p).read_typed::<f64>().unwrap().matrix.values(),
        [1e-50]
    );
}
#[test]
fn cancellation_is_reduced_before_narrowing() {
    let d = common::temp_dir("cancel");
    let p=d.file("matrix.mtx","%%MatrixMarket matrix coordinate integer general\n1 1 3\n1 1 16777216\n1 1 1\n1 1 -16777216\n");
    assert_eq!(Reader::new(p).read_matrix().unwrap().values(), [1.0]);
}
#[cfg(feature = "h5ad")]
#[test]
fn hdf5_integer_data_never_travels_through_float() {
    let d = common::temp_dir("exact_h5ad");
    for name in ["dense", "csr"] {
        let path = d.join(format!("{name}.h5ad"));
        std::fs::copy(format!("tests/fixtures/h5ad/{name}.h5ad"), &path).unwrap();
        let n = 9007199254740993_u64;
        {
            let f = hdf5::File::open_rw(&path).unwrap();
            if name == "dense" {
                f.unlink("X").unwrap();
                f.new_dataset::<u64>()
                    .shape((2, 3))
                    .create("X")
                    .unwrap()
                    .write_raw(&[n, 0, 1, 0, 3, 0])
                    .unwrap();
            } else {
                f.unlink("X/data").unwrap();
                f.new_dataset_builder()
                    .with_data(&[n, 1, 3])
                    .create("X/data")
                    .unwrap();
            }
        }
        let r = Reader::new(&path);
        assert_eq!(r.read_typed::<u64>().unwrap().matrix.values(), [n, 1, 3]);
        assert!(r.read_typed::<f64>().is_err());
    }
}

#[test]
fn legacy_real_banner_allows_only_exact_integer_tokens_for_counts() {
    let d = common::temp_dir("legacy_real");
    for (value, expected) in [
        ("9007199254740993", Some(9007199254740993)),
        ("1.5", None),
        ("1.00000000000000001", None),
    ] {
        let p = d.file(
            "matrix.mtx",
            &format!("%%MatrixMarket matrix coordinate real general\n1 1 1\n1 1 {value}\n"),
        );
        assert_eq!(
            Reader::new(p).read_mtx_counts().ok().map(|m| m.values()[0]),
            expected
        );
    }
}
