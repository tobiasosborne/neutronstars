//! The fast path against the slow path: every error must lie under its certificate.
mod common;
use common::{refs, xray_blackbody};
use ns_phot::*;

fn bands() -> Vec<Passband> {
    ns_phot::harness::OBSERVATIONS.iter().map(|o| Passband::load(&refs(), o.band).unwrap()).collect()
}

/// A cheap deterministic generator in [0, 1).
fn uniform(state: &mut u64) -> f64 {
    *state ^= *state << 13;
    *state ^= *state >> 7;
    *state ^= *state << 17;
    (*state >> 11) as f64 / (1u64 << 53) as f64
}

#[test]
fn planck_spectra_stay_under_the_certificate() {
    let (vega, ext, b) = (Vega::load(&refs()).unwrap(), Extinction::ccm89(3.1).unwrap(), bands());
    let fast = FastPhot::smooth(&b, &ext, MagSystem::St, &vega).unwrap();
    let mut s = 0x9e3779b97f4a7c15;
    for t_min in [3e4, 1e5, 3e5] {
        let cert = fast.certify_planck(t_min).unwrap();
        let mut worst: f64 = 0.0;
        for i in 0..12 {
            let t = if i == 0 { t_min } else { t_min * 10f64.powf(2.0 * uniform(&mut s)) };
            let a_v = match i { 0 | 1 => 0.5, 2 => 0.0, _ => 0.5 * uniform(&mut s) };
            let f: Vec<f64> = fast.nodes_hz().iter().map(|&n| blackbody_f_nu(t, 1e-13, n)).collect();
            for (got, b) in fast.f_lambda(&f, a_v).unwrap().iter().zip(&b) {
                let want = b.mean_f_lambda(&|n| blackbody_f_nu(t, 1e-13, n), &ext, a_v).unwrap().value;
                worst = worst.max((got / want - 1.0).abs());
            }
        }
        println!("T >= {t_min:.0e} K: worst error {worst:.2e}, certificate {:.2e} = {cert:?}, target 1e-6", cert.total());
        assert!(worst <= cert.total());
        if t_min >= 1e5 {
            assert!(cert.total() < 1e-6);
        }
    }
}

#[test]
fn magnitudes_equal_the_harness() {
    let h = R5Harness::load(&refs()).unwrap();
    let fast = h.fast_smooth().unwrap();
    let f: Vec<f64> = fast.nodes_hz().iter().map(|&n| xray_blackbody(n)).collect();
    let mut m = [0.0; MAX_BANDS];
    for a_v in [0.0, 0.05, 0.12, 0.5] {
        fast.mags_into(&f, a_v, &mut m).unwrap();
        let r = h.evaluate(&xray_blackbody, a_v).unwrap();
        for (row, m) in r.rows.iter().zip(m) {
            let e = m - row.model.value;
            println!("A_V {a_v}: {} slow {:.9} fast {m:.9} error {e:+.1e} mag", row.obs.band.name(), row.model.value);
            assert!(e.abs() < 1.1e-6);
        }
        let c = h.chi2(&fast, &f, a_v).unwrap();
        assert!((c / r.chi2 - 1.0).abs() < 1e-6, "chi^2 {c} against {}", r.chi2);
    }
}

#[test]
fn grid_spectra_are_exact_for_their_interpolant() {
    let (vega, ext, b) = (Vega::load(&refs()).unwrap(), Extinction::ccm89(3.1).unwrap(), bands());
    let (lo, hi) = FastPhot::range(&b);
    // A jagged spectrum: 120 points, alternating by a factor of 2.
    let n = 120;
    let nu: Vec<f64> = (0..n).map(|i| lo * (1.0 - 1e-9) * (hi / lo * (1.0 + 2e-9)).powf(i as f64 / (n - 1) as f64)).collect();
    let f: Vec<f64> = nu.iter().enumerate().map(|(i, n)| 1e-60 * n * n * if i % 2 == 0 { 1.0 } else { 2.0 }).collect();
    let fast = FastPhot::on_grid(&b, &ext, MagSystem::St, &vega, &nu).unwrap();
    let cert = fast.certify_grid().unwrap();
    let interp = |x: f64| {
        let i = nu.partition_point(|&g| g <= x).clamp(1, n - 1);
        let t = (x / nu[i - 1]).ln() / (nu[i] / nu[i - 1]).ln();
        let h = |i: usize| f[i] / (nu[i] * nu[i]);
        x * x * (h(i - 1) + t * (h(i) - h(i - 1)))
    };
    let kinks: Vec<f64> = nu.iter().rev().map(|n| ns_core::cgs::C * 1e8 / n).collect();
    for a_v in [0.0, 0.31] {
        for (got, b) in fast.f_lambda(&f, a_v).unwrap().iter().zip(&b) {
            let want = b.mean_f_lambda_with_knots(&interp, &ext, a_v, &kinks).unwrap().value;
            let e = (got / want - 1.0).abs();
            println!("{} A_V {a_v}: error {e:.1e}, certificate {:.1e}", b.id().name(), cert.total());
            assert!(e <= cert.total() && cert.total() < 1e-6);
        }
    }
    assert!(FastPhot::on_grid(&b, &ext, MagSystem::St, &vega, &nu[1..]).is_err());
}

#[test]
fn moments_are_linear() {
    let h = R5Harness::load(&refs()).unwrap();
    let fast = h.fast_smooth().unwrap();
    let s = |t: f64| fast.nodes_hz().iter().map(|&n| blackbody_f_nu(t, 1e-13, n)).collect::<Vec<_>>();
    let (a, b) = (s(3e5), s(9e5));
    let mix: Vec<f64> = a.iter().zip(&b).map(|(a, b)| 0.3 * a + 2.0 * b).collect();
    let mut m = Moments::zero(fast.bands());
    m.add_scaled(0.3, &fast.moments(&a).unwrap());
    m.add_scaled(2.0, &fast.moments(&b).unwrap());
    let (mut x, mut y) = ([0.0; MAX_BANDS], [0.0; MAX_BANDS]);
    fast.mags_from_moments(&m, 0.07, &mut x).unwrap();
    fast.mags_into(&mix, 0.07, &mut y).unwrap();
    for (x, y) in x.iter().zip(&y).take(fast.bands()) {
        assert!((x - y).abs() < 1e-12, "{x} {y}");
    }
}

#[test]
fn the_tail_estimate_sees_a_rough_spectrum() {
    let h = R5Harness::load(&refs()).unwrap();
    let fast = h.fast_smooth().unwrap();
    let f = |g: &dyn Fn(f64) -> f64| fast.nodes_hz().iter().map(|&n| g(n)).collect::<Vec<_>>();
    let ok = fast.error_bound_smooth(&f(&xray_blackbody)).unwrap().value;
    let rough = fast.error_bound_smooth(&f(&|n| n * n * (2.0 + (n / 5e13).sin()))).unwrap().value;
    println!("estimate for the blackbody {ok:.1e}, for a rippled spectrum {rough:.1e}");
    assert!(ok < 1e-6 && rough > 1e-3);
}

#[test]
fn frequency_grids_are_checked() {
    let h = R5Harness::load(&refs()).unwrap();
    let nu: Vec<f64> = h.fast_smooth().unwrap().nodes_hz().to_vec();
    let (lo, hi) = (nu[0] * 0.98, nu[nu.len() - 1] * 1.02);
    let says = |g: &[f64], what: &str| {
        let e = h.fast_on_grid(g).map(|_| ()).unwrap_err().to_string();
        println!("{g:?}: {e}");
        assert!(e.contains(what), "{e}");
    };
    says(&[], "needs 2 points");
    says(&[lo], "needs 2 points");
    says(&[lo, lo, hi], "not ascending at 0");
    says(&[lo, 1e15, 0.9e15, hi], "not ascending at 1");
    says(&[0.0, lo, hi], "not ascending at 0");
    says(&[lo, hi, f64::INFINITY], "not ascending at 1");
    says(&[lo, f64::NAN, hi], "not ascending at 0");
    says(&[lo * 1.1, hi], "the bands need");
    says(&[lo, hi / 1.1], "the bands need");
    // Two points are a spectrum: a power law with F_nu/nu^2 linear in ln nu.
    assert!(h.fast_on_grid(&[lo, hi]).is_ok());
}

#[test]
fn certificate_adds_up() {
    let c = ns_phot::fast::Certificate { spectrum: 0.5, extinction: 0.25, quadrature: 0.125, rounding: 0.0625 };
    assert_eq!(c.total(), 1.5 * 1.25 - 1.0 + 0.125 + 0.0625);
}

#[test]
fn domain_errors() {
    let h = R5Harness::load(&refs()).unwrap();
    let fast = h.fast_smooth().unwrap();
    let mut f: Vec<f64> = fast.nodes_hz().iter().map(|&n| xray_blackbody(n)).collect();
    let mut m = [0.0; MAX_BANDS];
    assert!(fast.mags_into(&f[1..], 0.1, &mut m).is_err());
    for a in [-1e-9, 0.500001, f64::NAN] {
        assert!(fast.mags_into(&f, a, &mut m).is_err(), "A_V = {a}");
    }
    assert!(fast.mags_into(&f, 0.1, &mut m[..2]).is_err());
    for bad in [f64::NAN, -1.0, f64::INFINITY] {
        f[5] = bad;
        let e = fast.mags_into(&f, 0.1, &mut m).unwrap_err().to_string();
        assert!(e.contains("node 5"), "{e}");
    }
    assert!(fast.certify_grid().is_err());
    assert!(fast.certify_planck(0.0).is_err());
}
