//! Time of the full 3840x2160 geometry. `frame_time [threads...]`
use ns_gr::{camera::*, frame::*, orbit::Orbit, star::Star};
use std::hint::black_box;
use std::sync::atomic::{AtomicU32, AtomicUsize, Ordering};
use std::time::Instant;

fn main() {
    let threads: Vec<usize> = std::env::args().skip(1).map(|s| s.parse().unwrap()).collect();
    let threads = if threads.is_empty() { vec![1] } else { threads };
    let rs = 1.2e6;
    let star = Star::new(1.3271244e26 * 1.33, rs).with_spin([0.3, 0.2, 1.0], [1.0, 0.0, 0.0], std::f64::consts::TAU / 7.05520288);
    let orbit = Orbit::new(&star, 0.01, 1e7, [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
    let (w, h) = (3840u32, 2160u32);
    // default: vertical field fits the lensed disc; full: the disc covers every pixel
    for (name, f_px) in [("star 45% of frame", 7400.0), ("star fills the frame", 18000.0), ("sky only (behind)", 1500.0)] {
        let mut cam = Camera::new(&star, &orbit, 1e-4, Pointing::TrackStar { roll: 0.0 }, Projection::Pinhole { f_px }, w, h);
        if name.starts_with("sky") {
            let ev = *cam.event();
            cam = Camera::from_event(&star, ev, [0.0, 0.0, 1.0], [0.0, 1.0, 0.0], Projection::Pinhole { f_px }, w, h);
        }
        let t = Instant::now();
        let mut fr = Frame::new(&star, &cam);
        for _ in 0..19 {
            fr = black_box(Frame::new(&star, &cam));
        }
        let setup = t.elapsed().as_secs_f64() / 20.0;
        println!("{name}: setup {:.3} ms, pieces {:?}", setup * 1e3, fr.pieces());
        for &n in &threads {
            let mut best = f64::INFINITY;
            let mut all = vec![];
            let hits = AtomicUsize::new(0);
            for _ in 0..(if n == 1 { 5 } else { 15 }) {
                hits.store(0, Ordering::Relaxed);
                let next = AtomicU32::new(0);
                let t = Instant::now();
                std::thread::scope(|sc| {
                    for _ in 0..n {
                        sc.spawn(|| {
                            let mut run = Run::new();
                            let mut mine = 0;
                            loop {
                                let j = next.fetch_add(8, Ordering::Relaxed);
                                if j >= h {
                                    break;
                                }
                                for j in j..(j + 8).min(h) {
                                    for i in (0..w).step_by(RUN) {
                                        fr.trace_run(i, j, RUN.min((w - i) as usize), &mut run);
                                        mine += black_box(&run).hits;
                                    }
                                }
                            }
                            hits.fetch_add(mine, Ordering::Relaxed);
                        });
                    }
                });
                let e = t.elapsed().as_secs_f64();
                all.push(e);
                best = best.min(e);
            }
            all.sort_by(f64::total_cmp);
            let px = (w * h) as f64;
            println!(
                "  {n:2} threads: best {:.2} ms, median {:.2} ms, {:.2} ns/px (best), star pixels {:.1}%",
                best * 1e3, all[all.len() / 2] * 1e3, best / px * 1e9, 100.0 * hits.load(Ordering::Relaxed) as f64 / px
            );
        }
    }
    println!("loadavg {}", std::fs::read_to_string("/proc/loadavg").unwrap().trim());
}
