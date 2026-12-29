//! From absolute XYZ to display code values and back.
//!
//! One rule for everything: find the largest linear channel `m` of a pixel, send it through one
//! curve, and scale all three channels by the same factor. The chromaticity on the screen is
//! the chromaticity of the light. No channel is ever clipped on its own.
//!
//! The curve acts on the display *signal* `v` (0 to 1) of the largest channel:
//!
//! `v = asinh(m / toe) / asinh(peak / toe)`
//!
//! Linear below `toe`, logarithmic above, so equal ratios of light are equal steps of signal
//! (`colour.display-tone-curve`). `toe` and `peak` are luminances in cd m^-2: the exposure policy.

use rayon::prelude::*;

use crate::error::{Result, domain};
use crate::frame::XyzFrame;
use crate::gamut::{BT2020, Matrix, Primaries, SRGB, apply};
use crate::transfer::{PQ_PEAK, pq_eotf, pq_inverse, srgb_decode, srgb_encode};

/// Mask bits.
pub mod mask {
    /// Brighter than `peak`: shown at the top of the scale with the right hue. Not invertible.
    pub const CLIPPED_HIGH: u8 = 1;
    /// Fainter than a quarter of `toe`: shown, but the code no longer carries 1e-6.
    pub const CLIPPED_LOW: u8 = 2;
    /// Outside the display's gamut: moved towards the white of equal luminance. Invertible.
    pub const DESATURATED: u8 = 4;
    /// Covered by text or a legend. Not invertible.
    pub const OVERLAY: u8 = 8;
}

/// Shown but below the certified part of the scale: `m < LOW * toe`.
pub const LOW: f64 = 0.25;

/// What maps to black and to full signal. One pair per shot: a pair that changes from frame
/// to frame would make the star flicker, and brightness could not be compared across time.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ExposurePolicy {
    /// Where the scale turns from linear to logarithmic, cd m^-2.
    pub toe: f64,
    /// What reaches full signal, cd m^-2.
    pub peak: f64,
}

impl ExposurePolicy {
    pub fn new(toe: f64, peak: f64) -> Result<Self> {
        if !(toe > 0.0 && peak.is_finite() && peak > 2.0 * toe) {
            return domain(format!("exposure needs 0 < 2 toe < peak, got toe = {toe:e}, peak = {peak:e} cd/m^2"));
        }
        Ok(ExposurePolicy { toe, peak })
    }

    /// Peak from the brightest pixel of a set of frames, toe a number of decades lower.
    pub fn metered(meter: &Meter, decades: f64) -> Result<Self> {
        if !(meter.brightest > 0.0 && decades > 0.4) {
            return domain(format!("cannot expose for brightest = {:e} cd/m^2 over {decades} decades", meter.brightest));
        }
        Self::new(meter.brightest * 10f64.powf(-decades), meter.brightest)
    }

    pub fn decades(&self) -> f64 {
        (self.peak / self.toe).log10()
    }

    fn span(&self) -> f64 {
        (self.peak / self.toe).asinh()
    }

    /// Signal of the largest channel, before the end of the scale is enforced.
    pub fn signal(&self, m: f64) -> f64 {
        (m / self.toe).asinh() / self.span()
    }

    /// Light of the largest channel for a signal.
    pub fn light(&self, v: f64) -> f64 {
        self.toe * (v * self.span()).sinh()
    }
}

/// Largest linear channel over any number of frames.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Meter {
    pub brightest: f64,
}

impl Meter {
    pub fn add(&mut self, xyz: &XyzFrame, primaries: &Primaries) {
        let m = primaries.from_xyz();
        let [x, y, z] = &xyz.planes;
        let b = x
            .par_iter()
            .zip(y)
            .zip(z)
            .map(|((x, y), z)| {
                let c = apply(&m, [*x as f64, *y as f64, *z as f64]);
                c[0].max(c[1]).max(c[2])
            })
            .reduce(|| 0.0, f64::max);
        self.brightest = self.brightest.max(b);
    }
}

/// The screen.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Screen {
    /// sRGB: signal 1 is the screen's white.
    Srgb,
    /// BT.2020 primaries with the PQ curve; signal is scaled so that the largest value is `peak_nits`.
    Hdr10 { peak_nits: f64 },
}

/// Exposure policy and screen: everything needed to encode and to decode.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct DisplayTransform {
    pub exposure: ExposurePolicy,
    pub screen: Screen,
}

/// A display image with what it takes to undo it.
#[derive(Clone, Debug, PartialEq)]
pub struct Encoded {
    pub width: usize,
    pub height: usize,
    pub transform: DisplayTransform,
    /// The image: 16-bit R'G'B', full range.
    pub code: Vec<[u16; 3]>,
    /// The next 16 bits of each code value, offset by half: `signal * 65535 = code + residual/65535 - 1/2`.
    pub residual: Vec<[u16; 3]>,
    /// 0 for colours inside the gamut; otherwise the factor, times 2^32, by which the distance to
    /// the white of equal luminance was shortened.
    pub shortening: Vec<u32>,
    pub mask: Vec<u8>,
}

impl DisplayTransform {
    pub fn srgb(exposure: ExposurePolicy) -> Self {
        DisplayTransform { exposure, screen: Screen::Srgb }
    }

    pub fn hdr10(exposure: ExposurePolicy, peak_nits: f64) -> Result<Self> {
        if !(50.0..=PQ_PEAK).contains(&peak_nits) {
            return domain(format!("HDR10 peak {peak_nits} cd/m^2 outside 50 to {PQ_PEAK}"));
        }
        Ok(DisplayTransform { exposure, screen: Screen::Hdr10 { peak_nits } })
    }

    pub fn primaries(&self) -> Primaries {
        match self.screen {
            Screen::Srgb => SRGB,
            Screen::Hdr10 { .. } => BT2020,
        }
    }

    fn scale(&self) -> Scale {
        let p = self.primaries();
        Scale {
            exposure: self.exposure,
            to: p.from_xyz(),
            from: p.to_xyz(),
            luma: p.luma(),
            peak: match self.screen {
                Screen::Srgb => None,
                Screen::Hdr10 { peak_nits } => Some(pq_inverse(peak_nits)),
            },
        }
    }

    pub fn encode(&self, xyz: &XyzFrame) -> Result<Encoded> {
        xyz.check()?;
        let s = self.scale();
        let n = xyz.width * xyz.height;
        let mut out = Encoded {
            width: xyz.width,
            height: xyz.height,
            transform: *self,
            code: vec![[0; 3]; n],
            residual: vec![[0; 3]; n],
            shortening: vec![0; n],
            mask: vec![0; n],
        };
        let [x, y, z] = &xyz.planes;
        out.code
            .par_iter_mut()
            .zip(&mut out.residual)
            .zip(&mut out.shortening)
            .zip(&mut out.mask)
            .enumerate()
            .with_min_len(4096)
            .try_for_each(|(i, (((code, residual), short), mask))| -> Result<()> {
                let p = s.encode([x[i] as f64, y[i] as f64, z[i] as f64]).or_else(|e| {
                    domain(format!("pixel ({}, {}): {e}", i % xyz.width, i / xyz.width))
                })?;
                for c in 0..3 {
                    (code[c], residual[c]) = split(p.signal[c]);
                }
                (*short, *mask) = (p.shortening, p.mask);
                Ok(())
            })?;
        Ok(out)
    }

    /// Absolute XYZ on the sensor plane. Pixels whose mask carries [`mask::CLIPPED_HIGH`] or
    /// [`mask::OVERLAY`] come back as what the screen shows, not as what the scene was; the caller must read the mask.
    pub fn decode(&self, img: &Encoded) -> Result<XyzFrame> {
        if img.transform != *self {
            return domain(format!("image was made with {:?}, asked to decode with {self:?}", img.transform));
        }
        let n = img.width * img.height;
        if img.code.len() != n || img.residual.len() != n || img.shortening.len() != n || img.mask.len() != n {
            return domain(format!("planes of an image of {} x {} have the wrong length", img.width, img.height));
        }
        let s = self.scale();
        let mut out = XyzFrame::new(img.width, img.height);
        let [x, y, z] = &mut out.planes;
        x.par_iter_mut().zip(y).zip(z).enumerate().with_min_len(4096).for_each(|(i, ((x, y), z))| {
            let v = std::array::from_fn(|c| join(img.code[i][c], img.residual[i][c]));
            let c = s.decode(v, img.shortening[i]);
            (*x, *y, *z) = (c[0] as f32, c[1] as f32, c[2] as f32);
        });
        Ok(out)
    }

    /// One pixel: signals in `[0, 1]` and mask, without rounding to codes.
    pub fn pixel(&self, xyz: [f64; 3]) -> Result<([f64; 3], u8)> {
        let p = self.scale().encode(xyz)?;
        Ok((p.signal, p.mask))
    }
}

struct Scale {
    exposure: ExposurePolicy,
    to: Matrix,
    from: Matrix,
    luma: [f64; 3],
    /// PQ signal of the brightest light, or `None` for sRGB.
    peak: Option<f64>,
}

struct Pixel {
    signal: [f64; 3],
    shortening: u32,
    mask: u8,
}

const TWO32: f64 = 4_294_967_296.0;

impl Scale {
    /// Light on the screen for a signal of the curve. Relative for sRGB, cd m^-2 for PQ.
    fn emit(&self, v: f64) -> f64 {
        match self.peak {
            None => srgb_decode(v),
            Some(p) => pq_eotf(v * p),
        }
    }
    fn code(&self, l: f64) -> f64 {
        match self.peak {
            None => srgb_encode(l),
            Some(_) => pq_inverse(l),
        }
    }
    fn light(&self, signal: f64) -> f64 {
        match self.peak {
            None => srgb_decode(signal),
            Some(_) => pq_eotf(signal),
        }
    }
    /// Curve signal for light on the screen.
    fn curve_signal(&self, l: f64) -> f64 {
        match self.peak {
            None => srgb_encode(l.min(1.0)),
            Some(p) => (pq_inverse(l) / p).min(1.0),
        }
    }

    fn encode(&self, xyz: [f64; 3]) -> Result<Pixel> {
        let mut c = apply(&self.to, xyz);
        let y = xyz[1];
        let mut flags = 0u8;
        let mut shortening = 0u32;
        if y <= 0.0 {
            if xyz != [0.0; 3] {
                return domain(format!("XYZ = {xyz:?} has colour without luminance"));
            }
            let black = self.code(0.0);
            return Ok(Pixel { signal: [black; 3], shortening, mask: mask::CLIPPED_LOW });
        }
        // Distance to the white of equal luminance, in units of the distance to the gamut's edge.
        let d = c.iter().map(|c| (y - c) / y).fold(0.0, f64::max);
        if d > 1.0 {
            // Rounded down, so the result stays inside.
            shortening = (TWO32 / d).floor() as u32;
            let s = shortening as f64 / TWO32;
            c = c.map(|c| (y + (c - y) * s).max(0.0));
            flags |= mask::DESATURATED;
        }
        let m = c[0].max(c[1]).max(c[2]);
        let mut v = self.exposure.signal(m);
        if v > 1.0 {
            // f32 rounding of the metered peak itself is not a clipped pixel.
            if v > 1.0 + 1e-8 {
                flags |= mask::CLIPPED_HIGH;
            }
            v = 1.0;
        }
        if m < LOW * self.exposure.toe {
            flags |= mask::CLIPPED_LOW;
        }
        let shown = self.emit(v);
        let signal = c.map(|c| self.code((c / m * shown).min(shown)));
        Ok(Pixel { signal, shortening, mask: flags })
    }

    fn decode(&self, signal: [f64; 3], shortening: u32) -> [f64; 3] {
        let l = signal.map(|s| self.light(s));
        let shown = l[0].max(l[1]).max(l[2]);
        if shown <= 0.0 {
            return [0.0; 3];
        }
        let m = self.exposure.light(self.curve_signal(shown));
        let mut c = l.map(|l| l / shown * m);
        if shortening != 0 {
            let y: f64 = c.iter().zip(&self.luma).map(|(c, w)| c * w).sum();
            let s = shortening as f64 / TWO32;
            c = c.map(|c| y + (c - y) / s);
        }
        apply(&self.from, c)
    }
}

/// Signal in `[0, 1]` to a 16-bit code (nearest) and the following 16 bits.
pub fn split(v: f64) -> (u16, u16) {
    assert!((0.0..=1.0).contains(&v), "signal {v} outside [0, 1]");
    let s = v * 65535.0;
    let code = s.round();
    let r = ((s - code + 0.5) * 65535.0).round();
    (code as u16, r as u16)
}

pub fn join(code: u16, residual: u16) -> f64 {
    ((code as f64 + residual as f64 / 65535.0 - 0.5) / 65535.0).clamp(0.0, 1.0)
}
