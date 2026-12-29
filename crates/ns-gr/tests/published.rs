//! Published relations and numbers of `truth/` that the other tests do not
//! touch, recomputed from the exact kernels.
use ns_gr::{disc::disc_at_infinity, exact::*, star::Star};
use std::f64::consts::{FRAC_PI_2, PI};

/// gr.visible-fraction-cosine: critical `mu_v = -r_g/(R - r_g)` and visible
/// fraction `1/(2 (1 - r_g/R))`, 0.75 at 3 r_g; exact by gr.max-deflection-integral.
/// The approximation must become exact like `(r_g/R)^2`.
#[test]
fn visible_fraction_of_the_cosine_relation() {
    let fraction = |r: f64| 0.5 * (1.0 - deflection(1.0, r, FRAC_PI_2, f64::INFINITY).cos());
    let model = |r: f64| 0.5 / (1.0 - 1.0 / r);
    println!("visible fraction at 3 r_g: cosine relation {} (expected 0.75), exact {:.4}", model(3.0), fraction(3.0));
    assert!((model(3.0) - 0.75).abs() < 1e-15);
    let e = [3.0, 30.0, 300.0, 3000.0].map(|r| (model(r) / fraction(r) - 1.0).abs() * r * r);
    println!("(R/r_g)^2 x relative error at R/r_g = 3, 30, 300, 3000: {e:.3?}; must stay bounded, tol 1");
    assert!(e.iter().all(|e| *e < 1.0));
    // the limit itself: psi = pi/2 + r_g/R + O(2), so the fraction is 1/2 + r_g/2R
    let slope = (fraction(1e6) - 0.5) * 2e6;
    assert!((slope - 1.0).abs() < 1e-5, "slope {slope}");
}

/// gr.bending-linear-in-u: `psi = alpha + u (1 - cos alpha)/sin alpha + O(u^2)`.
#[test]
fn bending_is_linear_in_compactness_to_first_order() {
    let mut worst = [0f64; 3];
    for (k, r) in [1e2, 1e4, 1e6].into_iter().enumerate() {
        for i in 1..=30 {
            let a = FRAC_PI_2 * i as f64 / 30.0;
            let first = a + (1.0 - a.cos()) / a.sin() / r;
            worst[k] = worst[k].max((deflection(1.0, r, a, f64::INFINITY) - first).abs() * r * r);
        }
    }
    println!("(R/r_g)^2 x distance to the first order at R/r_g = 1e2, 1e4, 1e6: {worst:.3?}; must stay bounded, tol 1.5");
    assert!(worst.iter().all(|w| *w < 1.5) && worst[0] > 0.1);
}

/// gr.disk-uniform-brightness, gr.disk-angular-radius, gr.apparent-quantities and
/// gr.intensity-transformation: a uniform isotropic star has bolometric intensity
/// `(1 - r_g/R)^2 I_0` over a disc of radius `R/sqrt(1 - r_g/R)`, so its
/// luminosity at infinity is `4 pi R^2 pi I_0 (1 - r_g/R)`.
#[test]
fn apparent_disc_of_a_uniform_star() {
    for comp in [1.62, 2.5, 5.0, 100.0] {
        let r = 1.2e6;
        let star = Star::new(0.5 * C_CGS * C_CGS * r / comp, r);
        let nodes = disc_at_infinity(&star, [0.0, 0.0, 1.0], 0.0, 24, 16);
        let u = 1.0 / comp;
        let (mut flux, mut area, mut spread) = (0.0, 0.0, 0f64);
        for n in &nodes {
            flux += n.weight * n.g.powi(4);
            area += n.weight;
            spread = spread.max((n.g.powi(4) / (1.0 - u).powi(2) - 1.0).abs());
        }
        let radius = (area / PI).sqrt();
        let e = [
            spread,
            (radius / (r / (1.0 - u).sqrt()) - 1.0).abs(),
            (flux * 4.0 * PI / (4.0 * PI * r * r * PI * (1.0 - u)) - 1.0).abs(),
            (star.b_max() / radius - 1.0).abs(),
        ];
        println!("R = {comp} r_g: intensity over the disc, R_inf, L_inf, b_max: rel err {}, tol 1e-13", e.map(|e| format!("{e:.1e}")).join(" "));
        assert!(e.iter().all(|e| *e < 1e-13));
    }
}
/// gr.visible-mu-exact-values: Beloborodov (2002) quotes a table for the critical
/// `mu_v` at `R/r_g = 2, 2.5, 3`. The exact values, from quadrature with 40 digits
/// (`oracle/derivation_check.py`), differ from the quoted ones by 1.6e-3 to 2.3e-3,
/// so this test holds us to the quadrature and only bounds the distance to the table.
#[test]
fn critical_mu_of_the_limb() {
    let table = [(2.0, -0.886, -0.887573189003), (2.5, -0.633, -0.635279430961), (3.0, -0.484, -0.485939427623)];
    for (r, quoted, want) in table {
        let mu = deflection(1.0, r, FRAC_PI_2, f64::INFINITY).cos();
        println!("mu_v at {r} r_g: quadrature {want}, computed {mu:.12} (tol 1e-12); quoted {quoted}, off by {:.1e}", mu - quoted);
        assert!((mu - want).abs() < 1e-12, "{r}: {mu}");
        assert!((mu - quoted).abs() < 2.5e-3, "{r}: {mu}");
    }
}
