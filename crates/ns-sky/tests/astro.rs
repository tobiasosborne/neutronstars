use ns_sky::{astro::*, vec3::*};
use proptest::prelude::*;

/// Output of oracle/vantage_oracle.py (mpmath, 50 digits).
#[allow(clippy::type_complexity, clippy::excessive_precision)]
const ORACLE: [(&str, [f64; 6], [f64; 3], f64, f64, f64); 4] = [
    ("Barnard", [269.44850252543836, 4.739420051112412, 546.975939730948, -801.5509783684709, 10362.394206546573, -110.46822],
     [-0.19456491174650698735, 0.75836346211794898619, 0.62211683343368237484], 121.595550939470147, 0.999996556189119498, -791.801087271),
    ("Sirius-like", [101.28715533, -16.71611586, 379.21, -546.01, -1223.07, -5.5],
     [-0.19384757748517504932, 0.77567072184644323565, 0.60063137444970916523], 124.555721750373033, 1.00000280554406644, -798.817831411),
    ("near RX J1856", [284.2, -37.5, 8.2, 40.0, -60.0, 35.0],
     [0.01189409698412380219, 0.22610002526249848769, 0.97403147230119304947], 1.36806930124573881, 0.999968919545926175, -7.88270972682),
    ("far", [10.0, 80.0, 0.1, 1.0, -2.0, 100.0],
     [0.16799320972488977269, 0.039493311842283074645, 0.98499673086059396513], 10073.6240654596945, 1.00001944614458405, -641.301929623),
];

fn motion(p: &[f64; 6]) -> Motion {
    Motion::new(p[0] * DEG, p[1] * DEG, 1000.0 / p[2], p[3] * MAS, p[4] * MAS, p[5])
}

#[test]
fn camera_at_rxj1856_agrees_with_the_high_precision_oracle() {
    let cam = Rxj1856::default().vantage();
    for (name, p, dir, dist, g, s) in ORACLE {
        let m = motion(&p);
        let seen = cam.see(&m);
        let e = angle(seen.dir, dir) / MAS * 1e3;
        let off = cam.emission_offset(&m, norm(m.b0));
        // Rounding of b0 - X is amplified by b0/d: allow 1e-3 uas plus 8 eps b0/d.
        let tol = 1e-3 + 8.0 * f64::EPSILON * (norm(m.b0).max(123.0) / dist) / MAS * 1e3;
        println!("{name}: direction error {e:.2e} uas (tol {tol:.1e}), distance {:.12} vs {dist:.12} pc, g-1 {:.6e} vs {:.6e}, emission offset {off:.6} vs {s:.6} yr",
            seen.dist, seen.doppler - 1.0, g - 1.0);
        assert!(e < tol, "{name}: {e} uas");
        assert!((seen.dist / dist - 1.0).abs() < 1e-12);
        assert!((seen.doppler - g).abs() < 1e-14);
        assert!((off - s).abs() < 1e-6);
    }
}

#[test]
fn the_sun_is_at_the_antipode_apart_from_aberration() {
    let cam = Rxj1856::default().vantage();
    let sun = cam.see(&Motion { b0: [0.0; 3], v: [0.0; 3] });
    let want = [-0.19223148235238525669, 0.76529027827662260048, 0.61431087176436503132];
    assert!(angle(sun.dir, want) / MAS * 1e3 < 1e-2);
    let anti = scale(unit(cam.pos), -1.0);
    let ab = angle(sun.dir, anti) / MAS / 1000.0;
    // v_t/c with v_t = 4.740470446 * 331.2 * 0.123 km/s
    let expect = (4.740470446 * 331.2 * 0.123 / 299792.458f64) / MAS / 1000.0;
    println!("Sun: {ab:.4} arcsec from the antipode, first-order aberration {expect:.4} arcsec");
    assert!((ab - expect).abs() < 1e-3);
    assert!((sun.dist - 123.0).abs() < 1e-12);
}

#[test]
fn an_observer_at_the_sun_sees_the_catalogue() {
    let mut worst = 0.0f64;
    for (_, p, ..) in ORACLE {
        let s = Vantage::sun().see(&motion(&p));
        let (_, _, r) = triad(p[0] * DEG, p[1] * DEG);
        worst = worst.max(angle(s.dir, r) / MAS * 1e3);
        assert!((s.dist * p[2] / 1000.0 - 1.0).abs() < 1e-14);
    }
    println!("identity: worst direction error {worst:.2e} uas, tolerance 1e-3 uas");
    assert!(worst < 1e-3);
}

proptest! {
    /// The emission event lies on the camera's past light cone.
    #[test]
    fn light_time_equation_is_satisfied(ra in 0.0f64..360.0, dec in -90.0f64..90.0, ld in -0.5f64..5.0,
        a in -3000.0f64..3000.0, d in -3000.0f64..3000.0, vr in -500.0f64..500.0) {
        let dist = 10f64.powf(ld);
        // keep the space velocity below 1000 km/s
        let k = (1000.0 / (4.74 * dist)).min(1.0);
        let m = Motion::new(ra * DEG, dec * DEG, dist, a * k * MAS, d * k * MAS, vr);
        let cam = Rxj1856::default().vantage();
        let s = cam.emission_offset(&m, dist);
        let w = norm(sub(add(m.b0, scale(m.v, s)), cam.pos));
        let resid = C_PC_YR * (cam.time + dist / C_PC_YR - s) - w;
        prop_assert!(resid.abs() < 1e-9 * (1.0 + dist), "residual {resid} pc");
        // the triangle inequality: never later than Gaia saw it (static limit)
        prop_assert!(s < 1.0 && s > -810.0, "{s}");
        let (n, g) = cam.boost(unit(m.b0));
        let back = Vantage { beta: scale(cam.beta, -1.0), ..cam };
        let (n2, g2) = back.boost(n);
        prop_assert!(angle(n2, unit(m.b0)) < 1e-14 && (g * g2 - 1.0).abs() < 1e-14);
    }
}

#[test]
fn right_ascension_and_declination_round_trip() {
    for (ra, dec) in [(0.0, 0.0), (10.5, 45.0), (179.0, -89.0), (181.0, 3.0), (284.146, -37.908), (359.999, 12.0)] {
        let (a, d) = radec(triad(ra * DEG, dec * DEG).2);
        assert!((a / DEG - ra).abs() < 1e-11 && (d / DEG - dec).abs() < 1e-12, "{ra} {dec} -> {} {}", a / DEG, d / DEG);
    }
}

/// Flux at the camera / flux at the Sun = (d_sun / d_cam)^2 * g, from the oracle's
/// distances and Doppler factors, and one case by hand.
#[test]
fn brightness_scales_with_the_distance_ratio_squared() {
    let cam = Rxj1856::default().vantage();
    for (name, p, _, dist, g, _) in ORACLE {
        let m = motion(&p);
        let got = Vantage::flux_factor(norm(m.b0), &cam.see(&m));
        let want = (1000.0 / p[2]) * (1000.0 / p[2]) / (dist * dist) * g;
        println!("{name}: flux ratio {got:.12e}, oracle {want:.12e}, error {:+.1e}, tolerance 1e-11", got / want - 1.0);
        assert!((got / want - 1.0).abs() < 1e-11);
    }
    // three times closer to the camera, receding with g = 0.5: 9 * 0.5
    let s = Seen { dir: [0.0, 0.0, 1.0], dist: 10.0, doppler: 0.5 };
    assert_eq!(Vantage::flux_factor(30.0, &s), 4.5);
}
