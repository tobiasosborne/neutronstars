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

pub type Card = (&'static str, String);

/// One FITS HDU, put together byte by byte.
pub fn hdu(cards: &[Card], data: &[u8], fill: u8) -> Vec<u8> {
    let mut out = Vec::new();
    for (k, v) in cards {
        out.extend(format!("{:<80}", format!("{k:<8}= {v:>20} / a comment")).bytes());
    }
    out.extend(format!("{:<80}", "END").bytes());
    out.resize(out.len().next_multiple_of(2880), b' ');
    out.extend(data);
    out.resize(out.len().next_multiple_of(2880), fill);
    out
}

pub fn image(first: Card, bitpix: i32, axes: &[usize], more: &[Card]) -> Vec<Card> {
    let mut c = vec![first, ("BITPIX", bitpix.to_string()), ("NAXIS", axes.len().to_string())];
    c.extend(axes.iter().enumerate().map(|(i, n)| (["NAXIS1", "NAXIS2", "NAXIS3", "NAXIS4"][i], n.to_string())));
    c.extend(more.iter().cloned());
    c
}

pub const UNIT: &str = "'erg s-1 cm-2 Hz-1 sr-1'";
