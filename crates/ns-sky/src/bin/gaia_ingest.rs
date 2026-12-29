//! Reduce one bulk `gaia_source` CSV (gzip or plain) to 72-byte records.
//! usage: gaia_ingest <in.csv[.gz]> <out.raw>
use ns_sky::raw::read_csv;
use std::io::{BufReader, BufWriter, Read, Write};

fn main() {
    let a: Vec<String> = std::env::args().collect();
    assert_eq!(a.len(), 3, "usage: gaia_ingest <in.csv[.gz]> <out.raw>");
    let file = std::fs::File::open(&a[1]).unwrap_or_else(|e| panic!("{}: {e}", a[1]));
    let raw: Box<dyn Read> = if a[1].ends_with(".gz") {
        Box::new(flate2::read::MultiGzDecoder::new(BufReader::with_capacity(1 << 20, file)))
    } else {
        Box::new(file)
    };
    let part = format!("{}.part", a[2]);
    let mut out = BufWriter::with_capacity(1 << 20, std::fs::File::create(&part).expect("create output"));
    let t = read_csv(BufReader::with_capacity(1 << 20, raw), |r| out.write_all(bytemuck::bytes_of(r)))
        .unwrap_or_else(|e| panic!("{}: {e}", a[1]));
    out.flush().expect("flush");
    drop(out);
    std::fs::rename(&part, &a[2]).expect("rename");
    println!(
        "{{\"rows\":{},\"p2\":{},\"p5\":{},\"p6\":{},\"g\":{},\"bp\":{},\"rp\":{},\"rv\":{},\"xpc\":{},\"xps\":{}}}",
        t.rows, t.two_param, t.five_param, t.six_param, t.with_g, t.with_bp, t.with_rp, t.with_rv,
        t.xp_continuous, t.xp_sampled
    );
}
