//! Signal and light: the sRGB and PQ transfer functions and their inverses.

/// sRGB signal from linear light, both in `[0, 1]`
/// (`colour.srgb-stokes-encode-linear`, `colour.srgb-stokes-encode-power`, `colour.srgb-encode-threshold`).
pub fn srgb_encode(l: f64) -> f64 {
    assert!((0.0..=1.0).contains(&l), "sRGB light {l} outside [0, 1]");
    if l <= 0.00304 { 12.92 * l } else { 1.055 * l.powf(1.0 / 2.4) - 0.055 }
}

/// Linear light from sRGB signal (`colour.srgb-inverse-linear`, `colour.srgb-inverse-power`).
///
/// The printed threshold 0.03928 rounds `12.92 * 0.00304`. The unrounded product is used, so that
/// this inverts [`srgb_encode`] exactly. The two segments miss each other by 1e-5 there: signals in
/// that gap are never produced by the encoder.
pub fn srgb_decode(v: f64) -> f64 {
    assert!((0.0..=1.0).contains(&v), "sRGB signal {v} outside [0, 1]");
    if v <= 12.92 * 0.00304 { v / 12.92 } else { ((v + 0.055) / 1.055).powf(2.4) }
}

/// Top of the PQ scale, cd m^-2 (`colour.pq-eotf`).
pub const PQ_PEAK: f64 = 10_000.0;
const M1: f64 = 2610.0 / 16384.0;
const M2: f64 = 2523.0 / 4096.0 * 128.0;
const C1: f64 = 3424.0 / 4096.0;
const C2: f64 = 2413.0 / 4096.0 * 32.0;
const C3: f64 = 2392.0 / 4096.0 * 32.0;

/// Light in cd m^-2 from a PQ signal in `[0, 1]` (`colour.pq-eotf`). A signal below
/// `c1^m2 = 7.3e-7` is no light: the standard's `max` gives 0 there.
pub fn pq_eotf(e: f64) -> f64 {
    assert!((0.0..=1.0).contains(&e), "PQ signal {e} outside [0, 1]");
    let p = e.powf(1.0 / M2);
    PQ_PEAK * ((p - C1).max(0.0) / (C2 - C3 * p)).powf(1.0 / M1)
}

/// PQ signal for light in cd m^-2 (`colour.pq-inverse-eotf`).
pub fn pq_inverse(f: f64) -> f64 {
    assert!((0.0..=PQ_PEAK).contains(&f), "{f} cd/m^2 is outside the PQ scale");
    let y = (f / PQ_PEAK).powf(M1);
    ((C1 + C2 * y) / (1.0 + C3 * y)).powf(M2)
}
