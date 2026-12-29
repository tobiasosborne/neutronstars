//! The CIE 1931 2-degree observer: spectral radiance to absolute CIE XYZ.

use std::path::Path;

use ns_core::cgs;
use ns_phot::quad::gauss_legendre;

use crate::error::{DisplayError, Result, domain};

/// Luminous efficacy scale, lm W^-1 (`colour.k-cd-luminous-efficacy`).
pub const K_CD: f64 = 683.0;

/// 1 erg s^-1 cm^-2 = 1e-3 W m^-2 (exact: 1e-7 W per erg/s, 1e4 cm^2 per m^2).
const W_M2_PER_ERG_S_CM2: f64 = 1e-3;

/// Wavelength of the first and last table row, nm (`colour.cie1931-2deg-cmf-file`).
pub const LAMBDA_NM: (usize, usize) = (360, 830);

/// Points per 1 nm cell. The colour matching functions are linear inside a cell,
/// so the rule is exact for a spectrum that is a polynomial of degree 6 there.
const CELL_POINTS: usize = 4;

/// Colour matching functions (`colour.cie1931-2deg-cmf-file`), joined by straight
/// lines between the 1 nm rows, and the quadrature on them.
#[derive(Clone, Debug)]
pub struct Observer {
    cmf: Vec<[f64; 3]>,
    /// (nu [Hz], weights): XYZ = sum w I_nu, in cd m^-2 for I_nu in CGS.
    rule: Vec<(f64, [f64; 3])>,
}

impl Observer {
    /// Reads `data/cie1931_2deg_cvrl.csv` below the `refs` directory.
    pub fn load(refs: &Path) -> Result<Self> {
        let path = refs.join("data/cie1931_2deg_cvrl.csv");
        let text = std::fs::read_to_string(&path)
            .map_err(|e| DisplayError::File(format!("{}: {e}", path.display())))?;
        Self::parse(&text).map_err(|e| DisplayError::File(format!("{}: {e}", path.display())))
    }

    /// Parses the CVRL text: rows `nm, xbar, ybar, zbar`, 360 to 830 nm in steps of 1.
    pub fn parse(text: &str) -> Result<Self> {
        let mut cmf = Vec::new();
        for (i, line) in text.lines().enumerate() {
            let v: Vec<f64> = line
                .split(',')
                .map(|s| s.trim().parse::<f64>())
                .collect::<std::result::Result<_, _>>()
                .map_err(|e| DisplayError::Domain(format!("row {}: {e}: {line:?}", i + 1)))?;
            if v.len() != 4 || v[0] != (LAMBDA_NM.0 + i) as f64 {
                return domain(format!("row {}: want {} nm and 3 values, got {line:?}", i + 1, LAMBDA_NM.0 + i));
            }
            if !v[1..].iter().all(|x| x.is_finite() && *x >= 0.0) {
                return domain(format!("row {}: negative or non-finite value in {line:?}", i + 1));
            }
            cmf.push([v[1], v[2], v[3]]);
        }
        if cmf.len() != LAMBDA_NM.1 - LAMBDA_NM.0 + 1 {
            return domain(format!("{} rows, want 471", cmf.len()));
        }
        let rule = Self::rule(&cmf, CELL_POINTS);
        Ok(Observer { cmf, rule })
    }

    fn rule(cmf: &[[f64; 3]], n: usize) -> Vec<(f64, [f64; 3])> {
        let (x, w) = gauss_legendre(n);
        let mut out = Vec::with_capacity(n * (cmf.len() - 1));
        for (i, pair) in cmf.windows(2).enumerate() {
            for (x, w) in x.iter().zip(&w) {
                let t = 0.5 * (1.0 + x);
                let lambda = ((LAMBDA_NM.0 + i) as f64 + t) * 1e-7; // cm
                let nu = cgs::C / lambda;
                // I_lambda dlambda = I_nu (c/lambda^2) dlambda; the cell is 1e-7 cm wide.
                let s = K_CD * W_M2_PER_ERG_S_CM2 * 0.5 * w * 1e-7 * nu / lambda;
                out.push((nu, std::array::from_fn(|c| s * (pair[0][c] * (1.0 - t) + pair[1][c] * t))));
            }
        }
        out
    }

    /// The table rows, 360 to 830 nm.
    pub fn table(&self) -> &[[f64; 3]] {
        &self.cmf
    }

    /// Quadrature points: `nu` in Hz and the three weights, cd m^-2 per unit `I_nu`.
    pub fn points(&self) -> &[(f64, [f64; 3])] {
        &self.rule
    }

    /// `X, Y, Z = 683 lm/W * integral I_lambda (xbar, ybar, zbar) dlambda`
    /// (`colour.xyz-absolute`), with `Y` in cd m^-2, for `I_nu` in
    /// erg s^-1 cm^-2 Hz^-1 sr^-1.
    pub fn xyz(&self, i_nu: impl Fn(f64) -> f64) -> [f64; 3] {
        let mut s = [0.0; 3];
        for (nu, w) in &self.rule {
            let i = i_nu(*nu);
            assert!(i.is_finite() && i >= 0.0, "I_nu({nu:e} Hz) = {i:e} must be finite and >= 0");
            for c in 0..3 {
                s[c] += w[c] * i;
            }
        }
        s
    }

    /// Difference to the rule with one point less, per component: the quadrature error
    /// for a spectrum that is smooth on 1 nm.
    pub fn quadrature_error(&self, i_nu: impl Fn(f64) -> f64) -> [f64; 3] {
        let hi = self.xyz(&i_nu);
        let mut lo = [0.0; 3];
        for (nu, w) in Self::rule(&self.cmf, CELL_POINTS - 1) {
            let i = i_nu(nu);
            for c in 0..3 {
                lo[c] += w[c] * i;
            }
        }
        std::array::from_fn(|c| (hi[c] - lo[c]).abs())
    }

    /// Chromaticity of a blackbody. `u = 1/T` in K^-1; `u = 0` is the
    /// infinite-temperature limit, where `B_nu / T -> 2 k nu^2 / c^2`.
    pub fn planck_xy(&self, u: f64) -> [f64; 2] {
        chromaticity(self.xyz(|nu| planck_over_t(nu, u)))
    }
}

/// `B_nu(T) / T` as a function of `u = 1/T`, regular at `u = 0`
/// (`rt.planck-function-bnu`; the limit is Rayleigh-Jeans).
pub fn planck_over_t(nu: f64, u: f64) -> f64 {
    assert!(u >= 0.0 && u.is_finite(), "1/T = {u:e} K^-1 must be finite and >= 0");
    let a = cgs::H * nu / cgs::K_B;
    let x = a * u;
    let g = if x == 0.0 { 1.0 } else { x / x.exp_m1() };
    2.0 * cgs::K_B * (nu / cgs::C) * (nu / cgs::C) * g
}

/// `(x, y) = (X, Y)/(X + Y + Z)`.
pub fn chromaticity(xyz: [f64; 3]) -> [f64; 2] {
    let s = xyz[0] + xyz[1] + xyz[2];
    assert!(s > 0.0 && s.is_finite(), "chromaticity of XYZ = {xyz:?} is undefined");
    [xyz[0] / s, xyz[1] / s]
}
