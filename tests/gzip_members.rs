mod common;
use flate2::{Compression, write::GzEncoder};
use kira_scio::{ErrorCode, ReadLimits, Reader};
use std::io::Write;
#[test]
fn logical_records_and_limits_cross_member_boundaries() {
    let dir = common::temp_dir("members");
    let path = dir.join("dense.tsv.gz");
    let mut buf = vec![];
    for part in ["gene\tA\nG1\t1", "2\nG2\t3\n"] {
        let mut enc = GzEncoder::new(&mut buf, Compression::default());
        enc.write_all(part.as_bytes()).unwrap();
        enc.finish().unwrap();
    }
    std::fs::write(&path, &buf).unwrap();
    let reader = Reader::new(&path);
    assert_eq!(reader.read_shape().unwrap(), (1, 2));
    assert_eq!(reader.read_matrix().unwrap().values(), [12., 3.]);
    assert_eq!(
        reader
            .clone()
            .with_limits(ReadLimits {
                max_text_bytes: 12,
                ..Default::default()
            })
            .read_all()
            .unwrap_err()
            .code,
        ErrorCode::ResourceLimit
    );
    buf.pop();
    std::fs::write(&path, buf).unwrap();
    assert!(reader.read_all().is_err());
}
