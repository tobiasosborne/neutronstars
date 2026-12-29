//! Display transforms: published matrices and curves, hue, and the way back (R6).

use std::path::Path;

use ns_display::gamut::{BT2020, SRGB, apply, invert};
use ns_display::observer::{Observer, chromaticity, planck_over_t};
use ns_display::tone::{DisplayTransform, ExposurePolicy, LOW, Meter, join, mask, split};
use ns_display::transfer::*;
use ns_display::XyzFrame;
use proptest::prelude::*;

fn observer() -> Observer {
    Observer::load(Path::new(concat!(env!("CARGO_MANIFEST_DIR"), "/../../refs"))).unwrap()
}

fn check(what: &str, got: f64, want: f64, tol: f64) {
    println!("{what}: computed {got:.9} expected {want:.9} error {:+.1e} tolerance {tol:.0e}", got - want);
    assert!((got - want).abs() <= tol, "{what}");
}

/// `colour.srgb-stokes-xyz-to-linear-matrix` (eq. 1.1), `colour.srgb-stokes-linear-to-xyz-matrix` (eq. 1.8).
#[test]
fn srgb_matrices_follow_from_the_primaries() {
    let to = [[3.2410, -1.5374, -0.4986], [-0.9692, 1.8760, 0.0416], [0.0556, -0.2040, 1.0570]];
    let from = [[0.4124, 0.3576, 0.1805], [0.2126, 0.7152, 0.0722], [0.0193, 0.1192, 0.9505]];
    let (a, b) = (SRGB.from_xyz(), SRGB.to_xyz());
    for i in 0..3 {
        for j in 0..3 {
            check(&format!("eq. 1.8 [{i}][{j}]"), b[i][j], from[i][j], 5e-5);
            check(&format!("eq. 1.1 [{i}][{j}]"), a[i][j], to[i][j], 5e-5);
        }
    }
}

/// BT.2020 Table 4 (`colour.bt2020-luma`): Y' = 0.2627R' + 0.6780G' + 0.0593B'.
#[test]
fn bt2020_luma_follows_from_the_primaries() {
    for (got, want) in BT2020.luma().iter().zip([0.2627, 0.6780, 0.0593]) {
        check("BT.2020 luma", *got, want, 5.1e-5);
    }
    let id = apply(&BT2020.from_xyz(), apply(&BT2020.to_xyz(), [0.3, 0.5, 0.7]));
    check("inverse", id[1], 0.5, 1e-14);
    assert!(std::panic::catch_unwind(|| invert(&[[1.0, 2.0, 3.0], [2.0, 4.0, 6.0], [0.0, 1.0, 1.0]])).is_err());
}

#[test]
fn transfer_functions_at_printed_points() {
    check("sRGB join", srgb_encode(0.00304), 0.03928, 5e-6);
    check("sRGB join from above", srgb_encode(0.00304 + 1e-12), 0.03928, 2e-5);
    check("sRGB white", srgb_encode(1.0), 1.0, 1e-15);
    check("sRGB mid", srgb_encode(0.5), 1.055 * 0.5f64.powf(1.0 / 2.4) - 0.055, 1e-15);
    check("PQ peak", pq_eotf(1.0), 10_000.0, 1e-8);
    check("PQ black", pq_eotf(0.0), 0.0, 0.0);
    // BT.2100 Table 4 defines the inverse in closed form; at full signal c1 + c2 = 1 + c3.
    check("PQ inverse at peak", pq_inverse(10_000.0), 1.0, 1e-14);
    // Independent evaluation with mpmath, tests/oracle.py.
    for l in include_str!("oracle.txt").lines().filter_map(|l| l.strip_prefix("pq ")) {
        let v: Vec<f64> = l.split_whitespace().map(|s| s.parse().unwrap()).collect();
        check(&format!("PQ signal of {} cd/m^2", v[0]), pq_inverse(v[0]), v[1], 1e-13);
        check("  and back", pq_eotf(v[1]) / v[0], 1.0, 1e-10);
    }
    for f in [srgb_encode, srgb_decode, pq_eotf, pq_inverse] {
        assert!(std::panic::catch_unwind(|| f(-1e-9)).is_err() && std::panic::catch_unwind(|| f(f64::NAN)).is_err());
    }
}

fn planck_frame(obs: &Observer, list: &[(f64, f64)]) -> XyzFrame {
    let mut f = XyzFrame::new(list.len(), 1);
    for (i, (u, y)) in list.iter().enumerate() {
        let c = obs.xyz(|nu| planck_over_t(nu, *u));
        for k in 0..3 {
            f.planes[k][i] = (c[k] / c[1] * y) as f32;
        }
    }
    f
}

/// The predecessor's bug: a 500 000 K star came out beige because channels were clipped one by one.
/// The colour on the screen must be the colour of the light at every brightness, clipped ones included.
#[test]
fn hot_star_stays_blue_white_at_every_exposure() {
    let obs = observer();
    let expo = ExposurePolicy::new(1e-5, 1e10).unwrap();
    for (name, t) in [("sRGB", DisplayTransform::srgb(expo)), ("HDR10", DisplayTransform::hdr10(expo, 1000.0).unwrap())] {
        let want = obs.planck_xy(1.0 / 5e5);
        let lum: Vec<(f64, f64)> = (-4..14).map(|k| (1.0 / 5e5, 10f64.powi(k))).collect();
        let img = t.encode(&planck_frame(&obs, &lum)).unwrap();
        let p = t.primaries().to_xyz();
        for (i, (_, y)) in lum.iter().enumerate() {
            let light = img.code[i].map(|c| {
                let v = c as f64 / 65535.0;
                if name == "sRGB" { srgb_decode(v) } else { pq_eotf(v) }
            });
            let xy = chromaticity(apply(&p, light));
            let d = (xy[0] - want[0]).hypot(xy[1] - want[1]);
            println!("{name} Y = {y:7.0e}: code {:?} mask {} shown (x, y) = {:.4}, {:.4}, off by {d:.1e}", img.code[i], img.mask[i], xy[0], xy[1]);
            assert!(d < if *y < 1e-3 { 3e-3 } else { 4e-4 });
            assert_eq!(img.mask[i] & mask::CLIPPED_HIGH != 0, *y > 7e9);
            assert!(img.code[i][2] > img.code[i][1] && img.code[i][1] > img.code[i][0]);
        }
        // Every decade is a visible step: no plateau, no band.
        for w in img.code.windows(2).take(13) {
            assert!(w[1][2] - w[0][2] > 1500, "{w:?}");
        }
    }
}

/// Requirement R6: image + sidecar -> absolute light to 1e-6 wherever the mask says nothing.
#[test]
fn round_trip_over_fifteen_decades() {
    let obs = observer();
    let expo = ExposurePolicy::new(1e-6, 1e9).unwrap();
    let mut list = Vec::new();
    for k in 0..3000 {
        list.push((5e-4 * (k % 50) as f64 / 49.0, 10f64.powf(-6.5 + 15.4 * k as f64 / 2999.0)));
    }
    let f = planck_frame(&obs, &list);
    for t in [DisplayTransform::srgb(expo), DisplayTransform::hdr10(expo, 1000.0).unwrap()] {
        let img = t.encode(&f).unwrap();
        let back = t.decode(&img).unwrap();
        let (mut worst, mut n, mut gamut) = (0.0f64, 0, 0);
        for i in 0..list.len() {
            gamut += u32::from(img.mask[i] & mask::DESATURATED != 0);
            if img.mask[i] & (mask::CLIPPED_HIGH | mask::CLIPPED_LOW) == 0 {
                n += 1;
                for c in 0..3 {
                    worst = worst.max((back.planes[c][i] as f64 / f.planes[c][i] as f64 - 1.0).abs());
                }
            }
        }
        println!("{:?}: {n} of {} pixels unclipped, {gamut} brought into gamut, worst relative error of X, Y, Z: {worst:.1e} (limit 1e-6)", t.screen, list.len());
        assert!(worst < 1e-6 && n > 2700);
    }
}

/// Colours outside the gamut keep their dominant wavelength and their luminance.
#[test]
fn out_of_gamut_moves_straight_to_white() {
    let t = DisplayTransform::srgb(ExposurePolicy::new(1e-3, 1e3).unwrap());
    // Monochromatic light at 470, 520 and 600 nm.
    for (i, x) in [[0.1954, 0.0910, 1.2876], [0.0633, 0.7100, 0.0782], [1.0622, 0.6310, 0.0008]].into_iter().enumerate() {
        let (s, m) = t.pixel(x).unwrap();
        let light = apply(&SRGB.to_xyz(), s.map(srgb_decode));
        let (a, b) = (chromaticity(x), chromaticity(light));
        let w = SRGB.white;
        let cross = (a[0] - w[0]) * (b[1] - w[1]) - (a[1] - w[1]) * (b[0] - w[0]);
        println!("case {i}: {a:?} shown as {b:?}, mask {m}, cross product with the white point {cross:+.1e}");
        assert!(m & mask::DESATURATED != 0 && cross.abs() < 1e-9);
        assert!(s.iter().any(|s| *s < 1e-3), "must land on the edge of the gamut");
        let mut f = XyzFrame::new(1, 1);
        (0..3).for_each(|c| f.planes[c][0] = x[c] as f32);
        let back = t.decode(&t.encode(&f).unwrap()).unwrap();
        for c in 0..3 {
            check("back", back.planes[c][0] as f64, x[c], 1e-6 * x[1].max(x[c]));
        }
    }
    // The Planckian locus above 2000 K: only its cool end leaves sRGB.
    let obs = observer();
    for tk in [1900.0, 2000.0, 3000.0, 1e4, 1e9] {
        let (_, m) = t.pixel(obs.xyz(|nu| planck_over_t(nu, 1.0 / tk)).map(|v| v / 1e4)).unwrap();
        println!("{tk} K: out of the sRGB gamut: {}", m & mask::DESATURATED != 0);
        assert_eq!(m & mask::DESATURATED != 0, tk < 1950.0);
    }
}

#[test]
fn limits_are_in_the_mask() {
    let e = ExposurePolicy::new(0.1, 100.0).unwrap();
    let t = DisplayTransform::srgb(e);
    let grey = |l: f64| t.pixel(apply(&SRGB.to_xyz(), [l; 3])).unwrap();
    assert_eq!(grey(100.0 * (1.0 + 1e-6)).1, mask::CLIPPED_HIGH);
    assert_eq!(grey(100.0 * (1.0 - 1e-6)).1, 0);
    assert_eq!(grey(0.1 * LOW * 1.001).1, 0);
    assert_eq!(grey(0.1 * LOW * 0.999).1, mask::CLIPPED_LOW);
    assert_eq!(grey(0.0).1, mask::CLIPPED_LOW);
    assert!(t.pixel([1.0, 0.0, 1.0]).is_err());
    check("signal of the peak", e.signal(100.0), 1.0, 1e-15);
    check("decades", e.decades(), 3.0, 1e-14);
    check("signal at the toe", e.signal(0.1), 1f64.asinh() / 1000f64.asinh(), 1e-15);
    assert!(ExposurePolicy::new(1.0, 1.5).is_err() && ExposurePolicy::new(0.0, 1.0).is_err());
    assert!(DisplayTransform::hdr10(e, 20_000.0).is_err());
    let mut f = XyzFrame::new(2, 1);
    f.planes = [vec![0.95, 1.9], vec![1.0, 2.0], vec![1.09, 2.18]];
    let mut m = Meter::default();
    m.add(&f, &SRGB);
    assert!((m.brightest - 2.0).abs() < 0.02);
    let p = ExposurePolicy::metered(&m, 6.0).unwrap();
    check("metered decades", p.decades(), 6.0, 1e-12);
    let img = DisplayTransform::srgb(p).encode(&f).unwrap();
    assert_eq!(img.mask, vec![0, 0]);
    assert!(DisplayTransform::srgb(e).decode(&img).is_err(), "a different transform must be refused");
    f.planes[1][1] = f32::NAN;
    assert!(t.encode(&f).unwrap_err().to_string().contains("(1, 0)"));
}

proptest! {
    #[test]
    fn codes_carry_32_bits(v in 0.0f64..=1.0) {
        let (c, r) = split(v);
        prop_assert!((join(c, r) - v).abs() < 1.2e-10);
    }

    #[test]
    fn transfer_functions_invert(v in 0.0f64..=1.0) {
        prop_assert!((srgb_decode(srgb_encode(v)) - v).abs() < 1e-14);
        let f = v.powi(6) * 1e4;
        prop_assert!((pq_eotf(pq_inverse(f)) - f).abs() < 1e-9 * f.max(1e-6));
    }

    /// Any physical colour at any level returns, or says why not.
    #[test]
    fn any_colour_returns(x in 0.02f64..0.7, y in 0.02f64..0.8, e in -5.9f64..8.9, hdr in any::<bool>()) {
        prop_assume!(x + y < 0.98);
        let lum = 10f64.powf(e);
        let mut f = XyzFrame::new(1, 1);
        f.planes = [vec![(x / y * lum) as f32], vec![lum as f32], vec![((1.0 - x - y) / y * lum) as f32]];
        let expo = ExposurePolicy::new(1e-6, 1e9).unwrap();
        let t = if hdr { DisplayTransform::hdr10(expo, 1000.0).unwrap() } else { DisplayTransform::srgb(expo) };
        let img = t.encode(&f).unwrap();
        prop_assume!(img.mask[0] & (mask::CLIPPED_HIGH | mask::CLIPPED_LOW) == 0);
        let b = t.decode(&img).unwrap();
        let size = f.planes.iter().map(|p| p[0]).fold(0.0, f32::max) as f64;
        for c in 0..3 {
            let d = (b.planes[c][0] as f64 - f.planes[c][0] as f64).abs();
            prop_assert!(d < 1e-6 * size, "{:?} -> {:?}", f, b);
        }
    }
}

#[test]
fn exposure_needs_light_and_range() {
    let dark = Meter::default();
    let mut lit = Meter::default();
    lit.add(&planck_frame(&observer(), &[(1e-4, 100.0)]), &SRGB);
    for (m, decades) in [(&dark, 6.0), (&lit, 0.4), (&lit, -1.0), (&lit, f64::NAN)] {
        let e = ExposurePolicy::metered(m, decades).unwrap_err().to_string();
        assert!(e.contains("cannot expose"), "{e}");
    }
    let e = ExposurePolicy::metered(&lit, 0.5).unwrap();
    check("decades", (e.peak / e.toe).log10(), 0.5, 1e-12);
}

/// The metered peak may round up by 1e-8 in f32 without counting as clipped; more is clipping.
#[test]
fn clipping_starts_at_the_peak() {
    let t = DisplayTransform::srgb(ExposurePolicy::new(1.0, 1e6).unwrap());
    let white = apply(&SRGB.to_xyz(), [1.0; 3]);
    for (over, want) in [(0.999, false), (1.0, false), (1.0 + 5e-8, false), (1.0 + 1e-5, true), (2.0, true)] {
        let (signal, m) = t.pixel(white.map(|w| w * 1e6 * over)).unwrap();
        println!("{over} x peak: signal {:.9}, mask {m}", signal[1]);
        assert_eq!(m & mask::CLIPPED_HIGH != 0, want);
        assert!(signal.iter().all(|s| *s <= 1.0));
    }
}

#[test]
fn damaged_images_are_refused() {
    let t = DisplayTransform::srgb(ExposurePolicy::new(1.0, 1e6).unwrap());
    let img = t.encode(&planck_frame(&observer(), &[(1e-4, 100.0), (2e-4, 10.0)])).unwrap();
    t.decode(&img).unwrap();
    let mut bad = [img.clone(), img.clone(), img.clone(), img.clone()];
    bad[0].code.pop();
    bad[1].residual.pop();
    bad[2].shortening.pop();
    bad[3].mask.pop();
    for b in &bad {
        assert!(t.decode(b).unwrap_err().to_string().contains("wrong length"));
    }
}
