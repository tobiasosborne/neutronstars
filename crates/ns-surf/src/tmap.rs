//! Surface temperature maps (`pipeline.surface-maps-temperature`).
//!
//! What is owned here is the *shape* T_s(theta_B)/T_p, from our own
//! heat-transport argument. The absolute T_p(T_b) relation is not needed: T_p
//! is fitted to the data.
//!
//! **Flux-tube map (derived here).** Heat in the envelope flows along the
//! field, kappa_par >> kappa_perp. Take a layer of depth L << R above an
//! isothermal interior and a dipole with B_theta/B_r = a tan(theta). Along a
//! field line dz/(R dtheta) = cos/(a sin), so a line that leaves the surface at
//! colatitude theta_0 reaches depth L at sin(theta_1) = sin(theta_0) exp(-aL/R).
//! Flux conservation along the tube (area ~ 1/B) gives
//! F_par,0 = kappa dT / int (B/B_0) ds, and with F_n = F_par,0 cos(Theta_Bn):
//!
//!   F_n / F_pole = f = (aL/R) cos t0 / [ln tan(t/2) + (1 - a^2) cos t]_{t1}^{t0}
//!
//! Limits: L -> 0 gives f = cos^2(Theta_Bn), the Greenstein-Hartke law
//! (surface.gh83-temperature-distribution). At the equator the one-dimensional
//! law gives f ~ latitude^2; the tube gives f ~ latitude, because the lines
//! closer than sqrt(2aL/R) to the equator close inside the layer. That is the
//! band of PPP15 in which "heat then flows along field lines from hotter
//! surface regions" (surface.ppp15-approx-1d-envelope).
//!
//! The residual isotropic channel (radiation and kappa_perp) adds
//! chi sin^2(Theta_Bn), chi = kappa_perp/kappa_par, as in GH83.

/// cos^2 and sin^2 of the field-normal angle of the dipole at |cos theta_B| = c.
#[inline]
fn incl2(c: f64, a: f64) -> (f64, f64) {
    let (r2, t2) = (c * c, a * a * (1.0 - c * c));
    (r2 / (r2 + t2), t2 / (r2 + t2))
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum MapKind {
    Uniform,
    /// One-dimensional conduction: T^4 = cos^2 + chi sin^2 of theta_Bn.
    Slab { chi: f64 },
    /// Two-dimensional flux-tube conduction, `depth` = L_eff/R.
    FluxTube { depth: f64, chi: f64 },
    /// Phenomenological: two polar caps with |cos theta_B| > edge at T_pole, the
    /// rest at `cold` T_pole, smoothed over 0.05 in the cosine. Not derived
    /// from heat transport; it asks what the data want.
    Caps { edge: f64, cold: f64 },
}

/// f(theta_B) of the flux-tube map; `c` = |cos theta_B|.
pub fn flux_tube(c: f64, a: f64, depth: f64) -> f64 {
    assert!((0.0..=1.0).contains(&c) && depth > 0.0 && depth < 0.3 && a > 0.0, "flux_tube: cos = {c}, a = {a}, L/R = {depth}");
    let s0 = (1.0 - c * c).sqrt();
    if s0 < 1e-7 {
        return 1.0;
    }
    let q = a * depth;
    let s1 = s0 * (-q).exp();
    // cos t1 - cos t0 = (s0^2 - s1^2)/(c0 + c1), no cancellation
    let c1 = (1.0 - s1 * s1).sqrt();
    let dc = s0 * s0 * -(-2.0 * q).exp_m1() / (c + c1); // c1 - c0
    // ln tan(t/2) = ln(s/(1+c)); difference t0 - t1:
    let dln = q + (dc / (1.0 + c)).ln_1p();
    q * c / (dln - (1.0 - a * a) * dc)
}

impl MapKind {
    /// T_s / T_pole at |cos theta_B| = `c`.
    pub fn t_rel(&self, c: f64, a_dip: f64) -> f64 {
        let c = c.abs();
        match *self {
            MapKind::Uniform => 1.0,
            MapKind::Caps { edge, cold } => {
                let step = |x: f64| 1.0 / (1.0 + (-(x - edge) / 0.05).exp());
                cold + (1.0 - cold) * step(c) / step(1.0)
            }
            MapKind::Slab { chi } => {
                let (cos2, sin2) = incl2(c, a_dip);
                (cos2 + chi * sin2).sqrt().sqrt()
            }
            MapKind::FluxTube { depth, chi } => {
                (flux_tube(c, a_dip, depth) + chi * incl2(c, a_dip).1).sqrt().sqrt()
            }
        }
    }
}

/// PPP15 Appendix B profile (surface.ppp15-fit-b5-pole-equator-ratio, -b6): a published fit, used
/// only as a verification target. Returns T_s/T_p.
pub fn ppp15_t_rel(c: f64, t9: f64, b12: f64) -> f64 {
    let ratio = 1.0
        + (1230.0 * t9).powf(3.35) * b12 * (1.0 + 2.0 * b12 * b12).sqrt() / (b12 + 450.0 * t9 + 119.0 * b12 * t9).powi(4)
        + 0.0066 * b12.powf(2.5) / (t9.sqrt() + 0.00258 * b12.powf(2.5));
    let teq = 1.0 / ratio;
    let a2 = 10.0 * b12 / (t9.sqrt() + 0.1 * b12 * t9.powf(-0.25));
    let a1 = a2 * t9.sqrt() / 3.0;
    let c = c.abs();
    teq + (1.0 - teq) * (1.0 + a1 + a2) * c * c / (1.0 + a1 * c + a2 * c * c)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::lens::dipole_field;

    #[test]
    fn flux_tube_limits() {
        let a = 0.55;
        for c in [0.2, 0.5, 0.9, 0.999999] {
            let (_, th) = dipole_field(1.0, a, c);
            let got = flux_tube(c, a, 1e-7);
            let want = th.cos().powi(2);
            println!("L->0, cos {c}: expected cos^2 Theta = {want:.9} [GH83] computed {got:.9} tol 1e-5");
            assert!((got - want).abs() < 1e-5);
        }
        // equator: f -> c sqrt(aL/2R)·..., linear in latitude
        let d = 0.004;
        let (f1, f2) = (flux_tube(1e-4, a, d), flux_tube(2e-4, a, d));
        println!("equator: f(2 lat)/f(lat) = {:.4}, expected 2 (tube), 4 (slab)", f2 / f1);
        assert!((f2 / f1 - 2.0).abs() < 0.01);
    }

    #[test]
    fn flux_tube_matches_direct_line_integration() {
        // Integrate (B/B0) ds along the line numerically and compare.
        let (a, d) = (0.56f64, 0.01f64);
        for c0 in [0.03f64, 0.3, 0.8] {
            let t0 = c0.acos();
            let t1 = (t0.sin() * (-a * d).exp()).asin();
            let b = |t: f64| (t.cos().powi(2) + (a * t.sin()).powi(2)).sqrt();
            let n = 200000;
            let h = (t0 - t1) / n as f64;
            let int: f64 = (0..n).map(|i| { let t = t1 + (i as f64 + 0.5) * h; b(t) / b(t0) * b(t) / (a * t.sin()) * h }).sum();
            let want = d / int * t0.cos() / b(t0);
            let got = flux_tube(c0, a, d);
            println!("cos {c0}: line integral {want:.10} closed form {got:.10}");
            assert!((got / want - 1.0).abs() < 1e-8);
        }
    }

    #[test]
    fn compare_with_the_ppp15_fit() {
        // Verification target, printed, not a pass criterion beyond sanity.
        let (t9, b12, a) = (0.05, 10.0, 0.55);
        println!("PPP15 B.5-B.6 at T9 = {t9}, B12 = {b12} against flux tube (L/R = 0.003, chi = 0.003)");
        let m = MapKind::FluxTube { depth: 0.003, chi: 0.003 };
        for k in 0..=9 {
            let th = 10.0 * k as f64;
            let c = th.to_radians().cos().clamp(0.0, 1.0);
            println!("  theta_B {th:3.0}: PPP15 {:.3}  tube {:.3}  slab {:.3}", ppp15_t_rel(c, t9, b12), m.t_rel(c, a), MapKind::Slab { chi: 0.003 }.t_rel(c, a));
        }
        assert!((ppp15_t_rel(1.0, t9, b12) - 1.0).abs() < 1e-12);
    }
}
