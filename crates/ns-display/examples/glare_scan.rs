//! Which pyramid shape reproduces the kernel best? Prints the fit residual per shape.
use ns_display::{Camera, Projector, design::design, pyramid::Shape};
fn main() {
    let refs = std::path::Path::new(concat!(env!("CARGO_MANIFEST_DIR"), "/../../refs"));
    let proj = Projector::standard(refs).unwrap();
    let cam = Camera::standard(3840);
    let s = |f: &[f64], c: &[f64], radius, near, levels| Shape { fine: f.to_vec(), coarse: c.to_vec(), radius, levels, near };
    let list: Vec<Shape> = match std::env::args().nth(1).as_deref() {
        Some("a") => vec![s(&[1.4], &[0.8, 1.1, 1.5], 6, 2, 12)],
        Some("b") => vec![s(&[1.2], &[0.8, 1.1, 1.5], 6, 2, 12)],
        Some("c") => vec![s(&[1.4], &[0.8, 1.1, 1.5], 5, 3, 12)],
        _ => vec![s(&[1.6], &[0.8, 1.1, 1.5], 5, 2, 12)],
    };
    for sh in list {
        let t = std::time::Instant::now();
        let w = design(&cam, &proj, &sh, 4406.0, 2500, std::env::args().nth(2).map_or(25, |s| s.parse().unwrap()));
        println!("{sh:?}: residual {:.2e} {:.2e} {:.2e}  {:.1} s", w.fit_residual[0], w.fit_residual[1], w.fit_residual[2], t.elapsed().as_secs_f64());
    }
}
