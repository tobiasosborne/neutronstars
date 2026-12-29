//! The certificate of the standard 4k glare operator. Arguments: width height.
use std::path::Path;
use std::time::Instant;

use ns_display::{Camera, Glare, Projector};

fn main() {
    let arg = |i, d| std::env::args().nth(i).map_or(d, |s| s.parse().unwrap());
    let (w, h) = (arg(1, 3840usize), arg(2, 2160usize));
    let proj = Projector::standard(Path::new(concat!(env!("CARGO_MANIFEST_DIR"), "/../../refs"))).unwrap();
    let t = Instant::now();
    let g = Glare::build(&Camera::standard(w), &proj, w, h).unwrap();
    println!("{w} x {h}, {:?}", g.shape());
    println!("built in {:.1} s, largest residual of the fit (X, Y, Z) {:?}", t.elapsed().as_secs_f64(), g.fit_residual());
    let t = Instant::now();
    let c = g.certify();
    println!(
        "certified in {:.1} s: {} elements x 3 components x 5 spectra; sampled {:.2e}, between samples {:.2e}, f32 {:.2e}; total {:.2e}",
        t.elapsed().as_secs_f64(), c.elements, c.sampled, c.between, c.rounding, c.total()
    );
}
