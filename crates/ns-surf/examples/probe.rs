use ns_phot::passband::*;
use std::path::Path;
fn main() {
    let refs = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../refs");
    let b = Passband::load(&refs, BandId::Wfpc2F606w).unwrap();
    println!("support {:?}", b.support());
    let w = |l: f64| b.throughput(l) * l * l.powi(-4);
    let int = |a: f64, z: f64| { let n = 20000; (0..n).map(|i| w(a + (z - a) * (i as f64 + 0.5) / n as f64)).sum::<f64>() * (z - a) / n as f64 };
    let (a, z) = b.support();
    let all = int(a, z);
    for l in [6500.0, 6700.0, 6870.0, 7000.0, 7200.0, 7400.0, 7630.0, 8000.0, 9000.0] { println!("beyond {l} A ({:.3e} keV): {:.2e}", 12.398 / l, int(l, z) / all); }
}
