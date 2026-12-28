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

/// Nested pixel containing unit vector `u`.
#[inline]
pub fn vec2pix(level: u32, u: V3) -> u64 {
    let nside = 1u64 << level;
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
    let (face, ix, iy);
    if za <= 2.0 / 3.0 {
        let t1 = ns * (0.5 + tt);
        let t2 = ns * z * 0.75;
        let jp = (t1 - t2) as i64;
        let jm = (t1 + t2) as i64;
        let (ifp, ifm) = (jp >> level, jm >> level);
        face = if ifp == ifm { (ifp & 3) + 4 } else if ifp < ifm { ifp & 3 } else { (ifm & 3) + 8 };
        ix = jm & (nside as i64 - 1);
        iy = nside as i64 - 1 - (jp & (nside as i64 - 1));
    } else {
        let ntt = (tt as i64).min(3);
        let tp = tt - ntt as f64;
        // sqrt(3(1-|z|)) without cancellation near the pole
        let rho2 = u[0] * u[0] + u[1] * u[1];
        let tmp = ns * (3.0 * rho2 / (1.0 + za)).sqrt();
        let jp = ((tp * tmp) as i64).min(nside as i64 - 1);
        let jm = (((1.0 - tp) * tmp) as i64).min(nside as i64 - 1);
        if z >= 0.0 {
            face = ntt;
            ix = nside as i64 - 1 - jm;
            iy = nside as i64 - 1 - jp;
        } else {
            face = ntt + 8;
            ix = jp;
            iy = jm;
        }
    }
    ((face as u64) << (2 * level)) | spread(ix as u64) | (spread(iy as u64) << 1)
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
