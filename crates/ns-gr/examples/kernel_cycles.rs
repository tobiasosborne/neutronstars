//! Cost of the pixel kernel in the thread's own CPU time, for `perf stat`:
//! `kernel_cycles <star|sky|limb> <millions of pixels>`.
use ns_gr::{camera::*, frame::*, orbit::Orbit, star::Star};
use std::hint::black_box;

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let n: usize = (a[2].parse::<f64>().unwrap() * 1e6 / RUN as f64) as usize;
    let star = Star::new(1.3271244e26 * 1.33, 1.2e6).with_spin([0.3, 0.2, 1.0], [1.0, 0.0, 0.0], 0.89);
    let orbit = Orbit::new(&star, 0.01, 1e7, [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
    let f_px = match a[1].as_str() {
        "star" => 18000.0,
        "sky" => 1000.0,
        _ => 7400.0,
    };
    let mut cam = Camera::new(&star, &orbit, 1e-4, Pointing::TrackStar { roll: 0.0 }, Projection::Pinhole { f_px }, 3840, 2160);
    if a[1] == "sky" {
        let ev = *cam.event();
        cam = Camera::from_event(&star, ev, [0.0, 0.0, 1.0], [0.0, 1.0, 0.0], Projection::Pinhole { f_px }, 3840, 2160);
    }
    let fr = Frame::new(&star, &cam);
    let mut run = Run::new();
    let mut hits = 0;
    for k in 0..n {
        let j = (k / 60 * 7 % 2160) as u32;
        fr.trace_run((k % 60 * 64) as u32, j, RUN, &mut run);
        hits += black_box(&run).hits;
    }
    println!("{} star fraction {:.3}", a[1], hits as f64 / (n * RUN) as f64);
}
