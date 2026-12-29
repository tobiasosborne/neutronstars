//! Polarisation a reader can take off the frame with a colour picker.
//!
//! *Linear panel.* Hue is twice the position angle `chi` of the electric vector, saturation is
//! the degree of linear polarisation divided by `p_max`, value is always 1. White is unpolarised;
//! red is an electric vector pointing up, cyan one lying across. `chi` and `chi + 180 deg` are the same
//! state and have the same colour. *Circular panel.* White is `V = 0`, full red
//! `V/I = +v_max`, full blue `-v_max`. Pixels without light are black.
//!
//! `chi = atan2(U, Q)/2`, counter-clockwise from image up (`colour.stokes-hue-code`).

use rayon::prelude::*;

use crate::error::{Result, domain};
use crate::frame::{SpectralFrame, StokesFrame};
use crate::overlay::{paint, text, white};
use crate::projector::Projector;
use crate::tone::{Encoded, mask};

/// Luminance-weighted Stokes parameters, cd m^-2.
#[derive(Clone, Debug)]
pub struct StokesImage {
    pub width: usize,
    pub height: usize,
    /// `[I, Q, U, V]` per pixel.
    pub s: Vec<[f32; 4]>,
}

impl StokesImage {
    /// Projects the planes on the luminous response. Raises where the polarised part exceeds the intensity.
    pub fn luminous(proj: &Projector, i: &SpectralFrame, pol: &StokesFrame) -> Result<Self> {
        let (w, h) = (i.width(), i.height());
        for (n, f) in [("I", i), ("Q", &pol.q), ("U", &pol.u), ("V", &pol.v)] {
            if (f.width(), f.height()) != (w, h) || f.nu() != proj.nodes_hz() {
                return domain(format!("{n}: {} x {} with nodes {:?} does not match", f.width(), f.height(), f.nu()));
            }
        }
        let row = proj.row(1);
        let s: Vec<[f32; 4]> = (0..w * h)
            .into_par_iter()
            .map(|k| [i, &pol.q, &pol.u, &pol.v].map(|f| row.iter().enumerate().map(|(p, m)| m * f.plane(p)[k] as f64).sum::<f64>() as f32))
            .collect();
        for (k, s) in s.iter().enumerate() {
            let p = (s[1] as f64).hypot(s[2] as f64).hypot(s[3] as f64);
            if !(s[0] >= 0.0 && p <= s[0] as f64 * (1.0 + 1e-5)) {
                return domain(format!("pixel ({}, {}): Stokes {s:?} has more polarised light than light", k % w, k / w));
            }
        }
        Ok(StokesImage { width: w, height: h, s })
    }
}

/// An RGB panel with its mask.
#[derive(Clone, Debug)]
pub struct Panel {
    pub width: usize,
    pub height: usize,
    pub code: Vec<[u16; 3]>,
    pub mask: Vec<u8>,
}

fn quantise(c: [f64; 3]) -> [u16; 3] {
    c.map(|c| (c * 65535.0).round() as u16)
}

/// Colour of `q = Q/I`, `u = U/I`; true when `p > p_max` had to be cut.
pub fn linear_colour(q: f64, u: f64, p_max: f64) -> ([u16; 3], bool) {
    let p = q.hypot(u) / p_max;
    let s = p.min(1.0);
    let h = u.atan2(q).rem_euclid(2.0 * std::f64::consts::PI) * 3.0 / std::f64::consts::PI; // 0..6
    let ramp = |shift: f64| {
        let k = (shift + h).rem_euclid(6.0);
        1.0 - s * k.min(4.0 - k).clamp(0.0, 1.0)
    };
    (quantise([ramp(5.0), ramp(3.0), ramp(1.0)]), p > 1.0)
}

/// `(Q/I, U/I)` from a colour of the linear panel.
pub fn linear_value(code: [u16; 3], p_max: f64) -> [f64; 2] {
    let c = code.map(|c| c as f64 / 65535.0);
    let (hi, lo) = (c[0].max(c[1]).max(c[2]), c[0].min(c[1]).min(c[2]));
    if hi == lo {
        return [0.0; 2];
    }
    let d = hi - lo;
    let h = if hi == c[0] {
        (c[1] - c[2]) / d
    } else if hi == c[1] {
        2.0 + (c[2] - c[0]) / d
    } else {
        4.0 + (c[0] - c[1]) / d
    };
    let a = h * std::f64::consts::PI / 3.0;
    // The brightest channel of the code is always full.
    let p = d * p_max;
    [p * a.cos(), p * a.sin()]
}

pub fn circular_colour(v: f64, v_max: f64) -> ([u16; 3], bool) {
    let t = v / v_max;
    let pale = 1.0 - t.abs().min(1.0);
    (quantise(if t >= 0.0 { [1.0, pale, pale] } else { [pale, pale, 1.0] }), t.abs() > 1.0)
}

/// `V/I` from a colour of the circular panel.
pub fn circular_value(code: [u16; 3], v_max: f64) -> f64 {
    (code[0] as f64 - code[2] as f64) / 65535.0 * v_max
}

fn panel(img: &StokesImage, floor: f64, f: impl Fn(f64, f64, f64) -> ([u16; 3], bool) + Sync) -> Panel {
    let (code, mask) = img
        .s
        .par_iter()
        .map(|s| {
            let i = s[0] as f64;
            if i <= floor {
                return ([0; 3], mask::CLIPPED_LOW);
            }
            let (c, cut) = f(s[1] as f64 / i, s[2] as f64 / i, s[3] as f64 / i);
            (c, if cut { mask::CLIPPED_HIGH } else { 0 })
        })
        .unzip();
    Panel { width: img.width, height: img.height, code, mask }
}

fn full_scale(name: &str, v: f64) -> Result<()> {
    if v > 0.0 && v <= 1.0 { Ok(()) } else { domain(format!("{name} = {v} must lie in (0, 1]")) }
}

/// The linear panel. Pixels with luminance `<= floor` cd m^-2 are black and marked.
pub fn linear_panel(img: &StokesImage, p_max: f64, floor: f64) -> Result<Panel> {
    full_scale("p_max", p_max)?;
    Ok(panel(img, floor, |q, u, _| linear_colour(q, u, p_max)))
}

/// The circular panel.
pub fn circular_panel(img: &StokesImage, v_max: f64, floor: f64) -> Result<Panel> {
    full_scale("v_max", v_max)?;
    Ok(panel(img, floor, |_, _, v| circular_colour(v, v_max)))
}

impl Panel {
    /// The panel as a picture that text and legends can be drawn on.
    pub fn into_image(self) -> Encoded {
        let n = self.code.len();
        Encoded {
            width: self.width,
            height: self.height,
            // The exposure of a panel means nothing; its colours are codes, not light.
            transform: crate::tone::DisplayTransform::srgb(crate::tone::ExposurePolicy { toe: 1.0, peak: 10.0 }),
            code: self.code,
            residual: vec![[32768; 3]; n],
            shortening: vec![0; n],
            mask: self.mask,
        }
    }
}

/// Draws the wheel of the linear code: the colour at an angle from up is that of an electric
/// vector pointing there, the rim is `p_max`.
pub fn linear_legend(img: &mut Encoded, cx: usize, cy: usize, radius: usize, scale: usize, p_max: f64) {
    let r = radius as i64;
    for y in -r..=r {
        for x in -r..=r {
            let d = (x as f64).hypot(y as f64) / radius as f64;
            if d <= 1.0 {
                // Up is -y; counter-clockwise is towards -x.
                let chi = (-x as f64).atan2(-y as f64);
                let p = d * p_max;
                let c = linear_colour(p * (2.0 * chi).cos(), p * (2.0 * chi).sin(), p_max).0;
                paint(img, (cx as i64 + x) as usize, (cy as i64 + y) as usize, c);
            }
        }
    }
    let s = format!("E-vector, rim {:.0}%", 100.0 * p_max);
    text(img, cx - radius, cy + radius + 4 * scale, scale, 1.0, &s);
}

/// Draws the scale of the circular code with its end values.
pub fn circular_legend(img: &mut Encoded, x: usize, y: usize, w: usize, scale: usize, v_max: f64) {
    for k in 0..w {
        let c = circular_colour((2.0 * k as f64 / (w - 1) as f64 - 1.0) * v_max, v_max).0;
        (0..8 * scale).for_each(|j| paint(img, x + k, y + j, c));
    }
    text(img, x, y + 12 * scale, scale, 1.0, &format!("V/I \u{2212}{:.0}% to +{:.0}%", 100.0 * v_max, 100.0 * v_max));
}

/// Draws the electric vector on a picture: one tick per `cell` x `cell` block, along `chi`, with a
/// length of `0.9 cell` at `p_max`. Blocks average `I`, `Q`, `U`; blocks at or below `floor` stay empty.
pub fn ticks(img: &mut Encoded, s: &StokesImage, cell: usize, p_max: f64, floor: f64) -> Result<()> {
    full_scale("p_max", p_max)?;
    if (img.width, img.height) != (s.width, s.height) || cell < 4 {
        return domain(format!("ticks of {} x {} on {} x {}, cell {cell}", s.width, s.height, img.width, img.height));
    }
    let bright = white(img.transform.screen, 1.0);
    for by in 0..s.height / cell {
        for bx in 0..s.width / cell {
            let mut m = [0.0f64; 3];
            for y in by * cell..(by + 1) * cell {
                for v in &s.s[y * s.width + bx * cell..][..cell] {
                    (0..3).for_each(|k| m[k] += v[k] as f64);
                }
            }
            let mean = m[0] / (cell * cell) as f64;
            let p = m[1].hypot(m[2]) / m[0];
            if mean <= floor || !(p > 0.0) {
                continue;
            }
            let chi = 0.5 * m[2].atan2(m[1]);
            let half = 0.45 * cell as f64 * (p / p_max).min(1.0);
            let (dx, dy) = (-chi.sin(), -chi.cos()); // on the screen, y down
            let (cx, cy) = ((bx as f64 + 0.5) * cell as f64, (by as f64 + 0.5) * cell as f64);
            for (wide, code) in [(1.6, [0u16; 3]), (0.7, [bright; 3])] {
                for y in by * cell..(by + 1) * cell {
                    for x in bx * cell..(bx + 1) * cell {
                        let (rx, ry) = (x as f64 + 0.5 - cx, y as f64 + 0.5 - cy);
                        let along = rx * dx + ry * dy;
                        let across = (rx * dy - ry * dx).abs();
                        if along.abs() <= half + wide - 0.7 && across <= wide {
                            paint(img, x, y, code);
                        }
                    }
                }
            }
        }
    }
    Ok(())
}
