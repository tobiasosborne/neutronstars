//! Gaia DR3 passbands and synthetic photometry.
//!
//! Wavelengths nm, F_lambda in erg s^-1 cm^-2 nm^-1, F_nu in erg s^-1 cm^-2 Hz^-1.

use crate::astro::C_M_S;

/// nm Hz: lambda[nm] * nu[Hz].
pub const C_NM_S: f64 = C_M_S * 1e9;

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Band {
    G = 0,
    Bp = 1,
    Rp = 2,
}
pub const BANDS: [Band; 3] = [Band::G, Band::Bp, Band::Rp];

/// Telescope pupil area P, m^2: "$1.45\times 0.50$~m$^2$ telescope pupil of Gaia"
/// (refs/lindegren_2012_agis.tex:1136), good to the printed digits (0.7 %).
pub const PUPIL_M2: f64 = 1.45 * 0.50;

/// The published passband table on its 1 nm grid, missing values as zero.
pub struct Passbands {
    pub lambda: Vec<f64>,
    /// S_X(lambda) for G, BP, RP
    pub s: [Vec<f64>; 3],
    /// Vega-system zero points and AB zero points (`obs.gaia-zero-points-*`)
    pub zp_vega: [f64; 3],
    pub zp_ab: [f64; 3],
}

impl Passbands {
    pub fn parse(passband_dat: &str, zeropt_dat: &str) -> Result<Self, String> {
        let mut lambda = vec![];
        let mut s = [vec![], vec![], vec![]];
        for (i, l) in passband_dat.lines().filter(|l| !l.trim().is_empty()).enumerate() {
            let v: Vec<f64> = l.split_whitespace().map(|x| x.parse().map_err(|e| format!("line {i}: {x}: {e}"))).collect::<Result<_, _>>()?;
            if v.len() != 7 {
                return Err(format!("line {i}: {} fields", v.len()));
            }
            lambda.push(v[0]);
            for k in 0..3 {
                // 99.99 marks "passband not defined here" (ReadMe note 1)
                let t = v[1 + 2 * k];
                s[k].push(if t == 99.99 { 0.0 } else { t });
                if t != 99.99 && !(-1e-6..=1.0).contains(&t) {
                    return Err(format!("line {i}: transmissivity {t}"));
                }
            }
        }
        if lambda.len() != 781 || lambda.windows(2).any(|w| (w[1] - w[0] - 1.0).abs() > 1e-9) {
            return Err(format!("expected 781 rows at 1 nm, got {}", lambda.len()));
        }
        let mut zp = [[f64::NAN; 3]; 2];
        for l in zeropt_dat.lines().filter(|l| !l.trim().is_empty()) {
            let f: Vec<&str> = l.split_whitespace().collect();
            let row = match *f.last().unwrap() {
                "VEGAMAG" => 0,
                "AB" => 1,
                o => return Err(format!("zero-point system {o}")),
            };
            for k in 0..3 {
                zp[row][k] = f[2 * k].parse().map_err(|e| format!("{}: {e}", f[2 * k]))?;
            }
        }
        if zp.iter().flatten().any(|v| !v.is_finite()) {
            return Err("missing zero point".into());
        }
        Ok(Self { lambda, s, zp_vega: zp[0], zp_ab: zp[1] })
    }

    pub fn load(calib_dir: &std::path::Path) -> Result<Self, String> {
        let rd = |n: &str| std::fs::read_to_string(calib_dir.join(n)).map_err(|e| format!("{}/{n}: {e}", calib_dir.display()));
        Self::parse(&rd("gaia_edr3_passband.dat")?, &rd("gaia_edr3_zeropt.dat")?)
    }

    /// Trapezoid on the 1 nm grid (the table's own sampling).
    fn integral(&self, f: impl Fn(usize) -> f64) -> f64 {
        let n = self.lambda.len();
        (0..n).map(|i| f(i) * if i == 0 || i == n - 1 { 0.5 } else { 1.0 }).sum()
    }

    /// `obs.gaia-synthetic-mean-fluxes`, AB form: <F_nu> of a spectrum sampled
    /// on `self.lambda`, erg s^-1 cm^-2 Hz^-1.
    pub fn mean_f_nu(&self, band: Band, f_lambda: &[f64]) -> f64 {
        assert_eq!(f_lambda.len(), self.lambda.len());
        let s = &self.s[band as usize];
        self.integral(|i| f_lambda[i] * s[i] * self.lambda[i]) / self.integral(|i| s[i] * C_NM_S / self.lambda[i])
    }

    /// `obs.gaia-ab-definition`: 56.10 is for W m^-2 Hz^-1 = 1e3 erg s^-1 cm^-2 Hz^-1.
    pub fn ab_mag(f_nu_cgs: f64) -> f64 {
        -2.5 * (f_nu_cgs * 1e-3).log10() - 56.10
    }

    /// Catalogue electron flux (e-/s) to <F_nu>, through the AB zero point.
    pub fn catalogue_f_nu(&self, band: Band, flux_e: f64) -> f64 {
        1e3 * 10f64.powf(-0.4 * (self.zp_ab[band as usize] + 56.10)) * flux_e
    }
    pub fn vega_mag(&self, band: Band, flux_e: f64) -> f64 {
        -2.5 * flux_e.log10() + self.zp_vega[band as usize]
    }
    /// Inverse of `catalogue_f_nu`.
    pub fn electron_flux(&self, band: Band, f_nu_cgs: f64) -> f64 {
        f_nu_cgs / self.catalogue_f_nu(band, 1.0)
    }
    /// `obs.gaia-band-flux-integral`: n = P * integral n_p(lambda) S dlambda.
    pub fn electrons(&self, band: Band, f_lambda: &[f64]) -> f64 {
        const H_ERG_S: f64 = 6.626_070_15e-27; // const.planck
        let s = &self.s[band as usize];
        let photons = self.integral(|i| f_lambda[i] * s[i] * self.lambda[i]) / (H_ERG_S * C_NM_S);
        photons * 1e4 * PUPIL_M2
    }
}

/// Photon- and energy-conserving resampling: mean of the piecewise-linear
/// spectrum (`x`, `y`) over each output bin [g - 1/2, g + 1/2] of a 1 nm grid.
pub fn rebin_1nm(x: &[f64], y: &[f64], grid: &[f64]) -> Vec<f64> {
    assert!(x.len() == y.len() && x.windows(2).all(|w| w[1] > w[0]), "abscissae must ascend");
    let cum: Vec<f64> = std::iter::once(0.0)
        .chain(x.windows(2).zip(y.windows(2)).scan(0.0, |a, (x, y)| {
            *a += 0.5 * (y[0] + y[1]) * (x[1] - x[0]);
            Some(*a)
        }))
        .collect();
    let at = |t: f64| -> f64 {
        assert!(t >= x[0] && t <= x[x.len() - 1], "{t} nm outside spectrum {}..{}", x[0], x[x.len() - 1]);
        let i = x.partition_point(|v| *v <= t).clamp(1, x.len() - 1) - 1;
        let d = t - x[i];
        let slope = (y[i + 1] - y[i]) / (x[i + 1] - x[i]);
        cum[i] + d * (y[i] + 0.5 * slope * d)
    };
    grid.iter().map(|g| at(g + 0.5) - at(g - 0.5)).collect()
}

/// CALSPEC FITS spectrum: (wavelength nm, F_lambda erg s^-1 cm^-2 nm^-1).
pub fn read_calspec(path: &std::path::Path) -> Result<(Vec<f64>, Vec<f64>), String> {
    let t = crate::fits::read_table(&std::fs::read(path).map_err(|e| format!("{}: {e}", path.display()))?)?;
    Ok((t.col("WAVELENGTH").iter().map(|a| a / 10.0).collect(), t.col("FLUX").iter().map(|f| f * 10.0).collect()))
}
