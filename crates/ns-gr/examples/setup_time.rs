//! Time to compile the maps of one frame: `setup_time <f32|f64> <repeats>`
use ns_gr::{camera::*, frame::*, orbit::Orbit, star::Star};
use std::hint::black_box;
fn main() {
    let single = std::env::args().nth(1).expect("f32 or f64") == "f32";
    let n: usize = std::env::args().nth(2).expect("repeats").parse().unwrap();
    let star = Star::new(1.3271244e26 * 1.33, 1.2e6).with_spin([0.3, 0.2, 1.0], [1.0, 0.0, 0.0], std::f64::consts::TAU / 7.05520288);
    for r in [1.3e6, 2e6, 1e7, 1e8, 1e10] {
        let orbit = Orbit::new(&star, 0.01, r, [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
        let cam = Camera::new(&star, &orbit, 1e-4, Pointing::TrackStar { roll: 0.0 }, Projection::Pinhole { f_px: 7400.0 }, 3840, 2160);
        let t = std::time::Instant::now();
        for _ in 0..n {
            black_box(Frame::new(&star, black_box(&cam)));
        }
        let empty = t.elapsed().as_secs_f64() / n as f64;
        let t = std::time::Instant::now();
        for _ in 0..n {
            black_box(Frame::new(&star, black_box(&cam))).warm_up(single);
        }
        let all = t.elapsed().as_secs_f64() / n as f64;
        let fr = Frame::new(&star, &cam);
        println!("r = {r:e} cm: constants {:.1} us, with maps {:.0} us, pieces {:?}", empty * 1e6, all * 1e6, fr.pieces()[single as usize]);
    }
}
