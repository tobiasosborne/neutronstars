//! The R5 harness: a spectrum at Earth in, a table and a verdict out.

use crate::error::{domain, Result};
use crate::extinction::{transmission, Extinction};
use crate::fast::FastPhot;
use crate::passband::{BandId, MagSystem, Passband, Vega};
use crate::stats::chi2_survival;
use crate::Bounded;
use std::fmt;
use std::path::Path;

/// One published magnitude of RX J1856.5-3754.
#[derive(Clone, Copy, Debug)]
pub struct Observation {
    /// `truth/` entry that quotes it.
    pub truth: &'static str,
    pub band: BandId,
    /// As printed.
    pub mag: f64,
    /// Printed measurement error, mag.
    pub sigma_stat: f64,
    /// Printed zero-point error, mag.
    pub sigma_zero: f64,
    /// Printed offset from the printed system to STMAG.
    pub to_st: f64,
    /// Whether it decides R5.
    pub votes: bool,
}

impl Observation {
    pub fn st(&self) -> f64 {
        self.mag + self.to_st
    }

    /// Measurement and zero-point errors in quadrature, as van Kerkwijk & Kulkarni fit them.
    pub fn sigma(&self) -> f64 {
        self.sigma_stat.hypot(self.sigma_zero)
    }
}

/// WFPC2 photometry of van Kerkwijk & Kulkarni (2001), Vega system with the printed
/// offsets to ST. Truth: `obs.rxj1856-hst-photometry-vkk2001`.
pub const OBSERVATIONS: [Observation; 4] = {
    const fn o(band: BandId, mag: f64, sigma_stat: f64, sigma_zero: f64, to_st: f64) -> Observation {
        Observation { truth: "obs.rxj1856-hst-photometry-vkk2001", band, mag, sigma_stat, sigma_zero, to_st, votes: true }
    }
    [
        o(BandId::Wfpc2F170w, 21.37, 0.10, 0.05, -0.412),
        o(BandId::Wfpc2F300w, 23.00, 0.07, 0.02, -0.024),
        o(BandId::Wfpc2F450w, 25.21, 0.06, 0.02, -0.475),
        o(BandId::Wfpc2F606w, 25.64, 0.02, 0.02, 0.316),
    ]
};

/// ACS/HRC F475W of Walter et al. (2010), magnitude system not stated.
/// Truth: `obs.rxj1856-f475w-magnitude-walter2010`.
pub const F475W_WALTER: (f64, f64) = (25.36, 0.15);

/// chi^2 of model STMAGs in the order of [`OBSERVATIONS`].
#[inline]
pub fn chi2_of(mags: &[f64]) -> f64 {
    assert_eq!(mags.len(), OBSERVATIONS.len(), "one magnitude per observation");
    mags.iter().zip(&OBSERVATIONS).map(|(m, o)| ((m - o.st()) / o.sigma()).powi(2)).sum()
}

/// Largest pull a passing model may have in any voting band.
pub const MAX_PULL: f64 = 2.0;
/// Smallest chi^2 probability a passing model may have.
pub const MIN_PROBABILITY: f64 = 0.05;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum R5Verdict {
    Pass,
    Fail,
}

/// One row of the R5 table.
#[derive(Clone, Copy, Debug)]
pub struct Row {
    pub obs: Observation,
    /// Model STMAG with its numerical error bound.
    pub model: Bounded,
    /// `(model - observed) / sigma`: positive when the model is too faint.
    pub pull: f64,
    /// Observed over model band flux.
    pub excess: f64,
    /// The same pull in the Vega system with our own zero points: the difference is the
    /// drift of the WFPC2 calibration since 1997.
    pub pull_vega: f64,
}

/// The R5 table for one spectrum at one extinction.
#[derive(Clone, Debug)]
pub struct R5Report {
    pub a_v: f64,
    pub rows: Vec<Row>,
    pub chi2: f64,
    pub probability: f64,
    /// Weighted grey factor by which the model must be multiplied.
    pub excess_factor: f64,
    pub excess_error: f64,
    /// Every band within one published sigma.
    pub strict: bool,
    pub verdict: R5Verdict,
    /// Model F475W (HRC) in ST, AB and Vega magnitudes.
    pub f475w: [f64; 3],
}

/// Passbands, extinction, Vega and observations, loaded once.
pub struct R5Harness {
    bands: Vec<Passband>,
    f475w: Passband,
    ext: Extinction,
    vega: Vega,
}

/// A power law `F_lambda = f_ref (lambda/lambda_ref)^-alpha`, extinguished at fixed `A_V`.
#[derive(Clone, Copy, Debug)]
pub struct PowerLaw {
    /// Extinguished flux density at `lambda_ref`, erg s^-1 cm^-2 A^-1.
    pub f_ref: f64,
    pub alpha: f64,
    pub alpha_error: f64,
    pub f_error: f64,
    pub chi2: f64,
}

impl R5Harness {
    pub fn load(refs: &Path) -> Result<R5Harness> {
        R5Harness::with_extinction(refs, Extinction::ccm89(3.1)?)
    }

    pub fn with_extinction(refs: &Path, ext: Extinction) -> Result<R5Harness> {
        let bands = OBSERVATIONS.iter().map(|o| Passband::load(refs, o.band)).collect::<Result<_>>()?;
        Ok(R5Harness { bands, f475w: Passband::load(refs, BandId::AcsHrcF475w)?, ext, vega: Vega::load(refs)? })
    }

    pub fn extinction(&self) -> &Extinction {
        &self.ext
    }

    /// The compiled STMAG evaluator of the voting bands for smooth spectra.
    pub fn fast_smooth(&self) -> Result<FastPhot> {
        FastPhot::smooth(&self.bands, &self.ext, MagSystem::St, &self.vega)
    }

    /// The compiled STMAG evaluator for spectra on a fixed frequency grid.
    pub fn fast_on_grid(&self, nu: &[f64]) -> Result<FastPhot> {
        FastPhot::on_grid(&self.bands, &self.ext, MagSystem::St, &self.vega, nu)
    }

    /// chi^2 of the voting bands from the fast path. `fast` must come from this harness.
    #[inline]
    pub fn chi2(&self, fast: &FastPhot, f_nu: &[f64], a_v: f64) -> Result<f64> {
        let mut m = [0.0; crate::MAX_BANDS];
        fast.mags_into(f_nu, a_v, &mut m)?;
        Ok(chi2_of(&m[..fast.bands()]))
    }

    /// Table and verdict for a spectrum `F_nu(nu)` at Earth before extinction.
    pub fn evaluate(&self, f_nu: &dyn Fn(f64) -> f64, a_v: f64) -> Result<R5Report> {
        let mut rows = Vec::new();
        for (obs, band) in OBSERVATIONS.iter().zip(&self.bands) {
            let model = band.magnitude(f_nu, &self.ext, a_v, MagSystem::St, &self.vega)?;
            let vega = band.magnitude(f_nu, &self.ext, a_v, MagSystem::Vega, &self.vega)?;
            rows.push(Row {
                obs: *obs,
                model,
                pull: (model.value - obs.st()) / obs.sigma(),
                excess: 10f64.powf(0.4 * (model.value - obs.st())),
                pull_vega: (vega.value - obs.mag) / obs.sigma(),
            });
        }
        let mut f475w = [0.0; 3];
        for (o, s) in f475w.iter_mut().zip([MagSystem::St, MagSystem::Ab, MagSystem::Vega]) {
            *o = self.f475w.magnitude(f_nu, &self.ext, a_v, s, &self.vega)?.value;
        }
        let voting: Vec<&Row> = rows.iter().filter(|r| r.obs.votes).collect();
        let chi2: f64 = voting.iter().map(|r| r.pull * r.pull).sum();
        let probability = chi2_survival(chi2, voting.len());
        let w: f64 = voting.iter().map(|r| r.obs.sigma().powi(-2)).sum();
        let d: f64 = voting.iter().map(|r| r.pull / r.obs.sigma()).sum::<f64>() / w;
        let excess_factor = 10f64.powf(0.4 * d);
        let max_pull = voting.iter().map(|r| r.pull.abs()).fold(0.0, f64::max);
        let pass = max_pull <= MAX_PULL && probability >= MIN_PROBABILITY;
        Ok(R5Report {
            a_v,
            chi2,
            probability,
            excess_factor,
            excess_error: excess_factor * 0.4 * std::f64::consts::LN_10 / w.sqrt(),
            strict: max_pull <= 1.0,
            verdict: if pass { R5Verdict::Pass } else { R5Verdict::Fail },
            f475w,
            rows,
        })
    }

    /// The same spectrum over an ensemble of extinctions.
    pub fn scan_a_v(&self, f_nu: &dyn Fn(f64) -> f64, a_v: &[f64]) -> Result<Vec<R5Report>> {
        a_v.iter().map(|&a| self.evaluate(f_nu, a)).collect()
    }

    /// Fit a power law to the observed band fluxes at fixed extinction, as Kaplan et al.
    /// (2011) Sec. 3.1 do (`obs.approx-kaplan2011-powerlaw-excess`).
    pub fn fit_power_law(&self, a_v: f64, lambda_ref_a: f64) -> Result<PowerLaw> {
        // Extinguished magnitudes of the unit law at index alpha.
        let mags = |alpha: f64| -> Result<Vec<f64>> {
            let nu_ref = crate::nu_from_angstrom(lambda_ref_a);
            // F_lambda ~ lambda^-alpha is F_nu ~ nu^(alpha - 2).
            let f = |nu: f64| (nu / nu_ref).powf(alpha - 2.0);
            self.bands
                .iter()
                .map(|b| Ok(b.magnitude(&f, &self.ext, a_v, MagSystem::St, &self.vega)?.value))
                .collect()
        };
        // Best normalisation at fixed alpha, and the chi^2 it leaves.
        let profile = |alpha: f64| -> Result<(f64, f64)> {
            let (mut sw, mut swd, mut swdd) = (0.0, 0.0, 0.0);
            for (o, m) in OBSERVATIONS.iter().zip(mags(alpha)?) {
                let (w, d) = (o.sigma().powi(-2), o.st() - m);
                sw += w;
                swd += w * d;
                swdd += w * d * d;
            }
            Ok((swd / sw, swdd - swd * swd / sw))
        };
        // chi^2(alpha) is nearly a parabola: iterate the three-point vertex.
        let (mut alpha, mut curvature) = (4.0, 0.0);
        for _ in 0..20 {
            let h = 0.05;
            let (m, c, p) = (profile(alpha - h)?.1, profile(alpha)?.1, profile(alpha + h)?.1);
            curvature = (p - 2.0 * c + m) / (h * h);
            if curvature <= 0.0 || curvature.is_nan() {
                return domain(format!("power-law fit has no minimum near alpha = {alpha}"));
            }
            let step = -(p - m) / (2.0 * h) / curvature;
            alpha += step;
            if step.abs() < 1e-9 {
                break;
            }
        }
        let (dm, chi2) = profile(alpha)?;
        let sw: f64 = OBSERVATIONS.iter().map(|o| o.sigma().powi(-2)).sum();
        let nu = crate::nu_from_angstrom(lambda_ref_a);
        let k = transmission(a_v * self.ext.a_lambda_over_a_v(lambda_ref_a)?);
        // F_lambda = F_nu nu / lambda with F_nu = 10^(-0.4 dm) at the reference.
        let f_ref = 10f64.powf(-0.4 * dm) * nu / lambda_ref_a * k;
        Ok(PowerLaw {
            f_ref,
            alpha,
            alpha_error: (2.0 / curvature).sqrt(),
            f_error: f_ref * 0.4 * std::f64::consts::LN_10 / sw.sqrt(),
            chi2,
        })
    }

    /// Ratio of the power-law fit to an extinguished model at a wavelength: the quantity
    /// Kaplan's Table 5 calls the optical excess.
    pub fn excess_at(&self, f_nu: &dyn Fn(f64) -> f64, a_v: f64, lambda_a: f64) -> Result<f64> {
        let fit = self.fit_power_law(a_v, lambda_a)?;
        let nu = crate::nu_from_angstrom(lambda_a);
        let model = f_nu(nu) * nu / lambda_a * transmission(a_v * self.ext.a_lambda_over_a_v(lambda_a)?);
        Ok(fit.f_ref / model)
    }
}

impl fmt::Display for R5Report {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        writeln!(f, "R5 at A_V = {:.3} mag (STMAG; van Kerkwijk & Kulkarni 2001)", self.a_v)?;
        writeln!(f, "band            observed  sigma    model   num.err    pull  obs/model  pull(Vega)")?;
        for r in &self.rows {
            writeln!(
                f,
                "{:<14} {:>9.3} {:>6.3} {:>8.3} {:>9.1e} {:>7.2} {:>10.3} {:>11.2}",
                r.obs.band.name(),
                r.obs.st(),
                r.obs.sigma(),
                r.model.value,
                r.model.error,
                r.pull,
                r.excess,
                r.pull_vega
            )?;
        }
        writeln!(
            f,
            "ACS/HRC F475W {:.2} +- {:.2} (system not stated, no vote): model ST {:.2}, AB {:.2}, Vega {:.2}",
            F475W_WALTER.0, F475W_WALTER.1, self.f475w[0], self.f475w[1], self.f475w[2]
        )?;
        writeln!(
            f,
            "chi^2 = {:.2} for {} bands, P = {:.2e}; grey factor {:.3} +- {:.3}; within 1 sigma everywhere: {}",
            self.chi2,
            self.rows.len(),
            self.probability,
            self.excess_factor,
            self.excess_error,
            self.strict
        )?;
        write!(f, "verdict: {:?}", self.verdict)
    }
}
