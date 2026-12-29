use ns_atm::medium::Medium;
use ns_surf::consts::*;
use ns_surf::partial::PartialMicro;
use std::path::Path;
use std::time::Instant;
fn main() {
    let t = Instant::now();
    let m = PartialMicro::new(4e12, true, Path::new("target/atoms"));
    println!("medium {:.2} s", t.elapsed().as_secs_f64());
    for e in [0.003, 0.03, 0.1, 0.3, 0.6, 1.0, 1.7] {
        let t = Instant::now();
        let r = m.response(kev_to_hz(e), 1.0, 5e5);
        let first = t.elapsed().as_secs_f64();
        let t = Instant::now();
        for i in 0..1000 { m.response(kev_to_hz(e), 1.0 + 1e-3 * i as f64, 5e5); }
        let a = t.elapsed().as_secs_f64() / 1000.0;
        let t = Instant::now();
        for i in 0..1000 { m.response(kev_to_hz(e), 1.0 + 1e-3 * i as f64, 5e5); }
        println!("{e} keV: first {first:.3} s, new state {:.2e} s, cached state {:.2e} s; abs {:.3e} {:.3e} {:.3e}", a, t.elapsed().as_secs_f64() / 1000.0, r.abs[0], r.abs[1], r.abs[2]);
    }
}
