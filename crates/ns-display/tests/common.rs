#![allow(dead_code)]
use std::path::{Path, PathBuf};
use ns_display::observer::{Observer, planck_over_t};
use ns_display::{Projector, XyzFrame};

pub fn refs() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../refs")
}
pub fn projector() -> Projector {
    Projector::standard(&refs()).unwrap()
}
/// A fresh directory for one test.
pub fn scratch(name: &str) -> PathBuf {
    let d = Path::new(env!("CARGO_TARGET_TMPDIR")).join(name);
    std::fs::create_dir_all(&d).unwrap();
    d
}
/// Columns of blackbodies from 2000 K to infinity, rows from `lo` to `hi` cd m^-2.
pub fn chart(w: usize, h: usize, lo: f64, hi: f64) -> XyzFrame {
    let obs = Observer::load(&refs()).unwrap();
    let mut f = XyzFrame::new(w, h);
    for x in 0..w {
        let c = obs.xyz(|nu| planck_over_t(nu, 5e-4 * (1.0 - x as f64 / (w - 1) as f64)));
        for y in 0..h {
            let l = lo * (hi / lo).powf(1.0 - y as f64 / (h - 1) as f64);
            (0..3).for_each(|k| f.planes[k][y * w + x] = (c[k] / c[1] * l) as f32);
        }
    }
    f
}
