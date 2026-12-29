//! HEALPix nested scheme (Gorski et al. 2005), the pixelisation Gaia uses in
//! `source_id`. Level k has nside = 2^k and 12 * 4^k equal-area pixels.

use crate::vec3::*;
use std::f64::consts::PI;

#[inline]
fn spread(v: u64) -> u64 {
    let mut x = v & 0xffff_ffff;
    x = (x | x << 16) & 0x0000_ffff_0000_ffff;
    x = (x | x << 8) & 0x00ff_00ff_00ff_00ff;
    x = (x | x << 4) & 0x0f0f_0f0f_0f0f_0f0f;
    x = (x | x << 2) & 0x3333_3333_3333_3333;
    (x | x << 1) & 0x5555_5555_5555_5555
}
#[inline]
fn compact(v: u64) -> u64 {
    let mut x = v & 0x5555_5555_5555_5555;
    x = (x | x >> 1) & 0x3333_3333_3333_3333;
    x = (x | x >> 2) & 0x0f0f_0f0f_0f0f_0f0f;
    x = (x | x >> 4) & 0x00ff_00ff_00ff_00ff;
    x = (x | x >> 8) & 0x0000_ffff_0000_ffff;
    (x | x >> 16) & 0xffff_ffff
}

pub const fn npix(level: u32) -> usize {
    12 << (2 * level)
}
/// Solid angle of one pixel, sr.
pub fn pixel_area(level: u32) -> f64 {
    4.0 * PI / npix(level) as f64
}

/// Base face and the continuous pixel coordinates (x, y) in [0, nside) of `u`.
#[inline]
fn face_xy(level: u32, u: V3) -> (i64, f64, f64) {
    let nside = 1i64 << level;
    let ns = nside as f64;
    let z = u[2];
    let za = z.abs();
    let mut tt = u[1].atan2(u[0]) * (2.0 / PI);
    if tt < 0.0 {
        tt += 4.0;
    }
    if tt >= 4.0 {
        tt -= 4.0;
    }
    if za <= 2.0 / 3.0 {
        let t1 = ns * (0.5 + tt);
        let t2 = ns * z * 0.75;
        let (p, m) = (t1 - t2, t1 + t2);
        let (ifp, ifm) = (p as i64 >> level, m as i64 >> level);
        let face = if ifp == ifm { (ifp & 3) + 4 } else if ifp < ifm { ifp & 3 } else { (ifm & 3) + 8 };
        // y runs against p; keep the pixel of `p as i64` at exact borders
        let (fp, fm) = (p - (ifp << level) as f64, m - (ifm << level) as f64);
        (face, fm, (ns - fp).min(ns - fp.floor() - f64::EPSILON * ns))
    } else {
        let ntt = (tt as i64).min(3);
        let tp = tt - ntt as f64;
        // sqrt(3(1-|z|)) without cancellation near the pole
        let rho2 = u[0] * u[0] + u[1] * u[1];
        let tmp = ns * (3.0 * rho2 / (1.0 + za)).sqrt();
        let top = ns * (1.0 - f64::EPSILON);
        let (p, m) = ((tp * tmp).min(top), ((1.0 - tp) * tmp).min(top));
        if z >= 0.0 {
            (ntt, (ns - m).min(top), (ns - p).min(top))
        } else {
            (ntt + 8, p, m)
        }
    }
}

/// Nested pixel containing unit vector `u`.
#[inline]
pub fn vec2pix(level: u32, u: V3) -> u64 {
    let (face, x, y) = face_xy(level, u);
    ((face as u64) << (2 * level)) | spread(x as u64) | (spread(y as u64) << 1)
}

/// Point at fractional position (`fx`, `fy`) in [0,1]^2 inside nested pixel `pix`.
pub fn pix2vec_at(level: u32, pix: u64, fx: f64, fy: f64) -> V3 {
    assert!((pix as usize) < npix(level), "pixel {pix} at level {level}");
    let ns = (1u64 << level) as f64;
    let face = pix >> (2 * level);
    let ipf = pix & ((1u64 << (2 * level)) - 1);
    let x = (compact(ipf) as f64 + fx) / ns;
    let y = (compact(ipf >> 1) as f64 + fy) / ns;
    let jrll = [2.0, 2.0, 2.0, 2.0, 3.0, 3.0, 3.0, 3.0, 4.0, 4.0, 4.0, 4.0][face as usize];
    let jpll = [1.0, 3.0, 5.0, 7.0, 0.0, 2.0, 4.0, 6.0, 1.0, 3.0, 5.0, 7.0][face as usize];
    let jr = jrll - x - y; // ring coordinate in units of nside, (0, 4)
    let (nr, z, s);
    if jr < 1.0 {
        nr = jr;
        let t = nr * nr / 3.0;
        z = 1.0 - t;
        s = (t * (2.0 - t)).sqrt();
    } else if jr > 3.0 {
        nr = 4.0 - jr;
        let t = nr * nr / 3.0;
        z = t - 1.0;
        s = (t * (2.0 - t)).sqrt();
    } else {
        nr = 1.0;
        z = (2.0 - jr) * 2.0 / 3.0;
        s = ((1.0 - z) * (1.0 + z)).sqrt();
    }
    let phi = if nr > 0.0 { PI / 4.0 * (jpll + (x - y) / nr) } else { 0.0 };
    [s * phi.cos(), s * phi.sin(), z]
}

pub fn pix2vec(level: u32, pix: u64) -> V3 {
    pix2vec_at(level, pix, 0.5, 0.5)
}

/// The four pixels whose centres surround `u`, with bilinear weights in the
/// pixel coordinates (x, y) of the base face that holds `u`. Beyond a face edge
/// the neighbour is the pixel that shares the edge (or corner).
#[inline]
pub fn interp4(level: u32, u: V3) -> [(u64, f64); 4] {
    let n = 1i64 << level;
    let (face, x, y) = face_xy(level, u);
    let (px, py) = (x - 0.5, y - 0.5);
    let (i, j) = (px.floor(), py.floor());
    let (fx, fy) = (px - i, py - j);
    let (i, j) = (i as i64, j as i64);
    let w = [(1.0 - fx) * (1.0 - fy), fx * (1.0 - fy), (1.0 - fx) * fy, fx * fy];
    let nest = |i: i64, j: i64| ((face as u64) << (2 * level)) | spread(i as u64) | (spread(j as u64) << 1);
    let inside = |k: i64| (0..n).contains(&k);
    if inside(i) && inside(i + 1) && inside(j) && inside(j + 1) {
        return [(nest(i, j), w[0]), (nest(i + 1, j), w[1]), (nest(i, j + 1), w[2]), (nest(i + 1, j + 1), w[3])];
    }
    let at = |i: i64, j: i64| -> u64 {
        if inside(i) && inside(j) {
            return nest(i, j);
        }
        let (ci, cj) = (i.clamp(0, n - 1), j.clamp(0, n - 1));
        // step from the centre of the last pixel inside through its edge midpoint, 2 % beyond:
        // pixel rows kink at the polar face edges, so a full step could miss the neighbour
        let to = |k: i64, c: i64| if k == c { 0.5 } else if k < 0 { 0.0 } else { 1.0 };
        let edge = pix2vec_at(level, nest(ci, cj), to(i, ci), to(j, cj));
        let c = pix2vec(level, nest(ci, cj));
        let step = |k: usize| edge[k] + 0.02 * (edge[k] - c[k]);
        vec2pix(level, unit([step(0), step(1), step(2)]))
    };
    [(at(i, j), w[0]), (at(i + 1, j), w[1]), (at(i, j + 1), w[2]), (at(i + 1, j + 1), w[3])]
}
