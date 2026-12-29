//! Cost of the pixel kernel in the thread's own CPU time, for `perf stat`:
//! `kernel_cycles <star|sky|limb> <millions of pixels> [f32] [vectors]`.
use ns_gr::{camera::*, frame::*, orbit::Orbit, star::Star};
use std::hint::black_box;

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let single = a[3..].contains(&"f32".to_string());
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
    let mut fr = Frame::new(&star, &cam);
    if !a[3..].contains(&"vectors".to_string()) {
        fr = fr.without_vectors();
    }
    fr.warm_up(single);
    let (mut run, mut run32) = (Run::new(), Run32::new());
    let mut hits = 0;
    for k in 0..n {
        let (i, j) = ((k % (3840 / RUN) * RUN) as u32, (k / (3840 / RUN) * 7 % 2160) as u32);
        hits += if single {
            fr.trace_run32(i, j, RUN, &mut run32);
            black_box(&run32).hits
        } else {
            fr.trace_run(i, j, RUN, &mut run);
            black_box(&run).hits
        };
    }
    println!("{} star fraction {:.3}", a[1..].join(" "), hits as f64 / (n * RUN) as f64);
}
