//! Time of a full 4k frame through the glare model, and how it scales with threads.
use std::path::Path;
use std::time::Instant;

use ns_display::{Camera, Glare, Projector, SpectralFrame, XyzFrame};

fn main() {
    let load = || std::fs::read_to_string("/proc/loadavg").unwrap_or_default();
    let proj = Projector::standard(Path::new(concat!(env!("CARGO_MANIFEST_DIR"), "/../../refs"))).unwrap();
    let (w, h) = (3840, 2160);
    let t = Instant::now();
    let g = Glare::build(&Camera::standard(w), &proj, w, h).unwrap();
    println!("build {:.1} s, fit residual {:?}", t.elapsed().as_secs_f64(), g.fit_residual());
    let mut f = SpectralFrame::new(w, h, proj.nodes_hz()).unwrap();
    for p in 0..proj.nodes_hz().len() {
        for (i, v) in f.plane_mut(p).iter_mut().enumerate() {
            *v = 1e-18 + if i % 9973 == 0 { 1e-9 } else { 0.0 };
        }
    }
    let mut ws = g.workspace();
    let mut out = XyzFrame::new(w, h);
    for threads in [1usize, 2, 4, 8, 12] {
        let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build().unwrap();
        let n = if threads == 1 { 3 } else { 15 };
        let mut t: Vec<f64> = (0..n)
            .map(|_| {
                let t = Instant::now();
                pool.install(|| g.apply_into(&f, &mut ws, &mut out)).unwrap();
                t.elapsed().as_secs_f64() * 1e3
            })
            .collect();
        t.sort_by(f64::total_cmp);
        println!("{threads:2} threads: best {:6.1} ms, median {:6.1} ms; load {}", t[0], t[n / 2], load().trim());
    }
}
