//! Exact null kernels against the independent geodesic integrator
//! (oracle/geodesic_oracle.py, 50+ digits) and the published numbers of PRD R1.
use ns_gr::exact::*;
use ns_gr::real::{Dd, Real};

fn hex(s: &str) -> f64 {
    if s == "inf" {
        return f64::INFINITY;
    }
    let (neg, t) = s.strip_prefix('-').map_or((false, s), |t| (true, t));
    let t = t.strip_prefix("0x").unwrap();
    let (m, e) = t.split_once('p').unwrap();
    let (i, f) = m.split_once('.').unwrap_or((m, ""));
    let mant = u64::from_str_radix(&format!("{i}{f}"), 16).unwrap() as f64;
    let v = mant * 2f64.powi(-(4 * f.len() as i32)) * 2f64.powi(e.parse().unwrap());
    if neg { -v } else { v }
}

#[test]
fn null_kernels_match_the_ode_oracle() {
    let mut worst = std::collections::BTreeMap::<String, (f64, String)>::new();
    let mut n = 0;
    for l in include_str!("fixtures/null_exact.txt").lines() {
        let (lhs, rhs) = l.split_once('=').unwrap();
        let want: f64 = rhs.trim().parse().unwrap();
        let t: Vec<&str> = lhs.split_whitespace().collect();
        let a: Vec<f64> = t[1..].iter().map(|s| hex(s)).collect();
        // radii in units of r_g = v * R: pass R = 1/v exactly through Ends
        let got = match t[0] {
            "psi" => psi_v(a[0], a[1], a[2]),
            "time" => time_v(a[0], a[1], a[2]),
            "sweep" => sweep_v(a[0], a[1]),
            k => panic!("{k}"),
        };
        let e = (got / want - 1.0).abs();
        n += 1;
        if n % 37 == 0 {
            println!("{} expected {want:.17e} (oracle) computed {got:.17e} rel err {e:.1e} tol 1e-14", t[0]);
        }
        let w = worst.entry(t[0].to_string()).or_insert((0.0, String::new()));
        if e > w.0 || e.is_nan() {
            *w = (e, format!("{l} got {got:e}"));
        }
    }
    for (k, (e, l)) in &worst {
        println!("{k}: max rel err {e:.3e} tol 1e-14 over {n} cases; worst {l}");
        assert!(*e <= 1e-14, "{k}: {e:e} at {l}");
    }
}

#[test]
fn flat_space_limit_is_exact() {
    // M -> 0: psi = alpha - arcsin((R/r) sin alpha), t = (r cos xi - R cos alpha)/c
    // (gr.flat-space-half-visible is the case r = inf, alpha = 90 deg).
    let rg = 1e-290;
    for (r, rc) in [(1.0, 3.0), (1.0, 1.0001), (2.0, f64::INFINITY)] {
        for al in [1e-3, 0.5, 1.3, std::f64::consts::FRAC_PI_2] {
            // reference in double-double: xi = arcsin((R/r) sin alpha)
            let (sa, ca) = Dd::new(al).sin_cos();
            let k = if rc.is_infinite() { Dd::new(0.0) } else { Dd::new(r) / Dd::new(rc) };
            let sx = k * sa;
            let cx = (ca * ca + Dd::diff(rc.min(1e300), r) / Dd::new(rc.min(1e300)) * (Dd::new(1.0) + k) * sa * sa).sqrt();
            let want = (sa * cx - ca * sx).atan2(ca * cx + sa * sx).hi;
            let got = deflection(rg, r, al, rc);
            let e = (got / want - 1.0).abs();
            println!("flat psi: expected {want:.16} computed {got:.16} rel err {e:.2e} tol 2.3e-16");
            assert!(e <= 2.3e-16);
        }
    }
    let half = deflection(rg, 1.0, std::f64::consts::FRAC_PI_2, f64::INFINITY);
    println!("visible half: expected pi/2 (gr.flat-space-half-visible), error {:.2e}", half - std::f64::consts::FRAC_PI_2);
    assert_eq!(half, std::f64::consts::FRAC_PI_2);
}

#[test]
fn pechenick_1983_numbers() {
    let deg = |x: f64| x.to_degrees();
    let hp = std::f64::consts::FRAC_PI_2;
    // gr.dphi-max-r16: 227 deg for R/2M = 1.6 (227.18 by the harvester's quadrature)
    let d = deg(deflection(1.0, 1.6, hp, f64::INFINITY));
    println!("dphi_max(1.6): expected 227 (227.18) computed {d:.4} err {:.4} tol 0.005", d - 227.18);
    assert!((d - 227.18).abs() < 0.005);
    // gr.circle180-radius-r16: b(180 deg) = 1.621 R, rim 1.633 R
    let a = emission_angle(1.0, 1.6, std::f64::consts::PI, f64::INFINITY);
    let f = (1.0f64 - 1.0 / 1.6).sqrt();
    println!("circle180(1.6): expected 1.621 computed {:.5} tol 0.0005; rim expected 1.633 computed {:.5}", a.sin() / f, 1.0 / f);
    assert!((a.sin() / f - 1.621).abs() < 5e-4 && (1.0 / f - 1.633).abs() < 5e-4);
    // gr.full-visibility-radius: dphi_max = 180 deg at R/2M ~ 1.76, rim 1.52 R
    let (mut lo, mut hi) = (1.6, 2.0);
    for _ in 0..60 {
        let m = 0.5 * (lo + hi);
        if deflection(1.0, m, hp, f64::INFINITY) > std::f64::consts::PI { lo = m } else { hi = m }
    }
    println!("full visibility: expected 1.76 computed {lo:.5} tol 0.005; rim expected 1.52 computed {:.5}", 1.0 / (1.0 - 1.0 / lo).sqrt());
    assert!((lo - 1.76).abs() < 5e-3 && (1.0 / (1.0 - 1.0 / lo).sqrt() - 1.52).abs() < 5e-3);
}

#[test]
fn beloborodov_2002_error_of_the_cosine_relation() {
    // gr.beloborodov-cosine-error-bound: 3% in beta = psi - alpha for R = 3 r_g
    let rg = 1.0;
    let r = 3.0;
    let mut worst = 0f64;
    for i in 1..=900 {
        let al = std::f64::consts::FRAC_PI_2 * i as f64 / 900.0;
        let psi = deflection(rg, r, al, f64::INFINITY);
        let approx = (1.0 - (1.0 - al.cos()) / (1.0 - rg / r)).acos();
        worst = worst.max(((approx - al) / (psi - al) - 1.0).abs());
    }
    println!("cosine relation max error in beta at R = 3 r_g: expected 0.03 computed {worst:.4} tol 0.005");
    assert!((worst - 0.03).abs() < 5e-3);
}

#[test]
fn inverse_and_jacobian() {
    for (r, rc) in [(1.51, 1.6), (1.6, f64::INFINITY), (3.0, 3.0001), (3.0, 40.0), (20.0, 1e9)] {
        for i in 0..=40 {
            let al = (std::f64::consts::FRAC_PI_2 * i as f64 / 40.0).min(std::f64::consts::FRAC_PI_2);
            let p = deflection(1.0, r, al, rc);
            let back = emission_angle(1.0, r, p, rc);
            let j = deflection_jacobian(1.0, r, al, rc);
            // p carries half an ulp: the round trip cannot beat eps * psi / (alpha j)
            let tol = 3e-16 * (1.0 + if al > 0.0 { p / (al * j) } else { 0.0 });
            assert!((back - al).abs() <= tol * al, "R {r} rc {rc} alpha {al} back {back} tol {tol:e}");
        }
    }
    // the slope against a fourth-order difference
    let mut worst = 0f64;
    for (r, rc) in [(1.51, 1.6), (1.6, f64::INFINITY), (3.0, 40.0), (20.0, 1e9)] {
        for al in [0.1, 0.5, 1.0, 1.4] {
            let (h, p) = (1e-3, |a: f64| deflection(1.0, r, a, rc));
            let d = (8.0 * (p(al + h) - p(al - h)) - p(al + 2.0 * h) + p(al - 2.0 * h)) / (12.0 * h);
            worst = worst.max((deflection_jacobian(1.0, r, al, rc) / d - 1.0).abs());
        }
    }
    println!("dpsi/dalpha against differences: {worst:.1e}, tol 1e-8");
    assert!(worst < 1e-8);
    // the grazing value rounds up as often as down; the angle never passes pi/2
    for i in 0..200 {
        let r = 1.51 + 0.05 * i as f64;
        let back = emission_angle(1.0, r, deflection(1.0, r, std::f64::consts::FRAC_PI_2, f64::INFINITY), f64::INFINITY);
        assert!(back <= std::f64::consts::FRAC_PI_2 && back > std::f64::consts::FRAC_PI_2 - 1e-15, "R {r}: {back}");
    }
}

#[test]
fn delay_after_the_radial_ray_keeps_its_digits_for_a_distant_camera() {
    use ns_gr::exact::{ends_v, late_rg, light_time_rg};
    use ns_gr::real::{Dd, Real};
    let mut worst = 0f64;
    for (vr, rc) in [(0.62, 1.7), (0.33, 3.031), (0.33, 40.0), (0.33, 3e4), (0.33, 1e9), (0.05, 1e13)] {
        let e = ends_v(vr, rc);
        for i in 0..=50 {
            let (s, c) = Dd::pi().scale(0.01 * i as f64).sin_cos();
            // the difference of the two long times, 32 digits
            let want = (light_time_rg(&e, s, c) - light_time_rg(&e, Dd::new(0.0), Dd::new(1.0))).hi;
            // in units of b_max/c
            worst = worst.max((late_rg(&e, s, c).hi - want).abs() * vr * (1.0 - vr).sqrt());
        }
    }
    println!("delay after the radial ray: max error {worst:.1e} b_max/c, tol 1e-16");
    assert!(worst < 1e-16);
}
