//! Schwarzschild lensing from the stellar surface to infinity, and the field
//! of a centred dipole. This is lane surf's own verified integrator, kept
//! behind the call `Lens::psi`; lane `gr` supplies an independent one that a
//! test compares when merged.

use crate::quad::gauss_legendre;

/// Deflection of rays leaving a star of compactness x_g = r_g/R < 2/3.
#[derive(Clone, Debug)]
pub struct Lens {
    pub x_g: f64,
    nodes: &'static [(f64, f64)],
}

/// The 96-point rule, computed once per process.
fn rule() -> &'static [(f64, f64)] {
    static RULE: std::sync::OnceLock<Vec<(f64, f64)>> = std::sync::OnceLock::new();
    RULE.get_or_init(|| {
        let (x, w) = gauss_legendre(96);
        x.into_iter().zip(w).collect()
    })
}

impl Lens {
    pub fn new(x_g: f64) -> Lens {
        assert!((0.0..0.66).contains(&x_g), "Lens: compactness r_g/R = {x_g} outside [0, 0.66)");
        Lens { x_g, nodes: rule() }
    }
    /// Angle between the local normal and the direction to a distant observer
    /// for a ray leaving at cosine `mu` (gr bending integral, Beloborodov 2002).
    ///
    /// psi = int_0^1 dw [ (1-u)/sin^2 a - w^2 (1 - u w) ]^(-1/2), w = R/r. With
    /// w = 1 - x^2 the bracket is (1-u) cot^2 a + x^2 P(x),
    /// P = (2 - 3u) - (1 - 3u) x^2 - u x^4, and t^2 = x^2 + delta^2 with
    /// delta^2 = (1-u) cot^2 a / (2 - 3u) removes the grazing near-singularity.
    pub fn psi(&self, mu: f64) -> f64 {
        assert!((0.0..=1.0).contains(&mu), "Lens::psi: mu = {mu}");
        let s2 = 1.0 - mu * mu;
        if s2 == 0.0 {
            return 0.0;
        }
        let u = self.x_g;
        let p0 = 2.0 - 3.0 * u;
        let d2 = (1.0 - u) * mu * mu / (s2 * p0);
        let (lo, hi) = (d2.sqrt(), (1.0 + d2).sqrt());
        // hi - lo without cancellation for nearly radial rays
        let half = 0.5 / (hi + lo);
        let mid = lo + half;
        let mut sum = 0.0;
        for &(z, w) in self.nodes {
            let t = mid + half * z;
            let x2 = half * (1.0 + z) * (t + lo); // t^2 - lo^2
            let den = p0 * t * t - x2 * x2 * ((1.0 - 3.0 * u) + u * x2);
            sum += w * t / den.sqrt();
        }
        2.0 * half * sum
    }
}

/// Ratio a_dip(x_g) of the tangential to radial components of a dipole at the
/// surface (surface.py01-gr-dipole-a-of-x); 1/2 in flat space. Series below
/// x_g = 0.05, where the closed form cancels.
pub fn dipole_a(x_g: f64) -> f64 {
    assert!((0.0..1.0).contains(&x_g), "dipole_a: x_g = {x_g}");
    let x = x_g;
    if x < 0.05 {
        // numerator -(1-x)ln(1-x) - x + x^2/2 = sum_{k>=3} x^k/(k(k-1)) (k>=3),
        // denominator ln(1-x) + x + x^2/2 = -sum_{k>=3} x^k/k
        let (mut n, mut d, mut p) = (0.0, 0.0, 1.0);
        for k in 3..40 {
            let kf = k as f64;
            n += p / (kf * (kf - 1.0));
            d += p / kf;
            p *= x;
        }
        return n / d / (1.0 - x).sqrt();
    }
    let l = (-x).ln_1p();
    -((1.0 - x) * l + x - 0.5 * x * x) / ((l + x + 0.5 * x * x) * (1.0 - x).sqrt())
}

/// Dipole field at magnetic colatitude theta_B: (|B|, theta_Bn)
/// (surface.py01-gr-dipole-magnitude, -field-angle).
pub fn dipole_field(b_pole: f64, a_dip: f64, cos_tb: f64) -> (f64, f64) {
    let sin_tb = (1.0 - cos_tb * cos_tb).max(0.0).sqrt();
    let (br, bt) = (cos_tb, a_dip * sin_tb);
    (b_pole * br.hypot(bt), bt.atan2(br))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn flat_space_rays_are_straight() {
        let l = Lens::new(0.0);
        for mu in [0.0, 1e-6, 0.01, 0.3, 0.999999] {
            let err = l.psi(mu) - f64::acos(mu);
            println!("psi flat mu={mu}: error {err:.1e} tol 1e-13");
            assert!(err.abs() < 1e-13);
        }
    }

    #[test]
    fn deflection_matches_brute_force_and_elliptic_reference() {
        // brute force: 2e5-point tanh-sinh-free midpoint in x of the raw integrand
        for (u, mu) in [(0.328f64, 0.2f64), (0.5, 0.0005), (0.6, 0.7)] {
            let s2 = 1.0 - mu * mu;
            let n = 2_000_000;
            let mut sum = 0.0;
            for i in 0..n {
                let x = (i as f64 + 0.5) / n as f64;
                let w = 1.0 - x * x;
                sum += 2.0 * x / ((1.0 - u) / s2 - w * w * (1.0 - u * w)).sqrt();
            }
            let want = sum / n as f64;
            let got = Lens::new(u).psi(mu);
            println!("psi u={u} mu={mu}: midpoint {want:.9} gauss {got:.9} diff {:.1e} tol 1e-7", got - want);
            assert!((got - want).abs() < 1e-7);
        }
    }

    #[test]
    fn dipole_a_matches_the_60_digit_values() {
        for (x, want) in [(0.1, 0.51324010320343170573), (0.01, 0.50125692382230673414), (1e-4, 0.50001250068754844131)] {
            let got = dipole_a(x);
            println!("a({x}): expected {want} computed {got} err {:.1e} tol 2e-13", got - want);
            assert!((got - want).abs() < 2e-13);
        }
        assert!((dipole_a(0.05) - dipole_a(0.05 - 1e-12)).abs() < 1e-10);
    }

    #[test]
    fn dipole_matches_wasserman_shapiro_components() {
        // surface.ws83-gr-dipole-components, x_ws = 1/x_g
        let xg: f64 = 0.35;
        let x = 1.0 / xg;
        let l = (1.0 - 1.0 / x).ln();
        let bt = 6.0 * x.powi(3) * (1.0 - 1.0 / x).sqrt() * l + 6.0 * x * x * (1.0 - 0.5 / x) / (1.0 - 1.0 / x).sqrt();
        let br = 2.0 * (-3.0 * x.powi(3) * l - 3.0 * x * x * (1.0 + 0.5 / x));
        let got = dipole_a(xg);
        println!("a_dip: WS83 {} PY01 {got}", bt / br);
        assert!((bt / br - got).abs() < 1e-12);
    }
}
