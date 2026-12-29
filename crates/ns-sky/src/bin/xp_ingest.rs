//! Reduce one bulk XP_CONTINUOUS file to 456-byte records. usage: xp_ingest <in.csv.gz> <out.xp>
use std::io::{BufReader, BufWriter, Write};
fn main() {
    let a: Vec<String> = std::env::args().collect();
    assert_eq!(a.len(), 3, "usage: xp_ingest <in.csv.gz> <out.xp>");
    let f = std::fs::File::open(&a[1]).unwrap_or_else(|e| panic!("{}: {e}", a[1]));
    let gz = flate2::read::MultiGzDecoder::new(BufReader::with_capacity(1 << 20, f));
    let part = format!("{}.part", a[2]);
    let mut out = BufWriter::with_capacity(1 << 20, std::fs::File::create(&part).unwrap());
    let (kept, skipped) = ns_sky::xp::read_csv(BufReader::with_capacity(1 << 20, gz), |r| out.write_all(bytemuck::bytes_of(r)).unwrap())
        .unwrap_or_else(|e| panic!("{}: {e}", a[1]));
    out.flush().unwrap();
    std::fs::rename(&part, &a[2]).unwrap();
    println!("{{\"rows\":{kept},\"without_both\":{skipped}}}");
}
