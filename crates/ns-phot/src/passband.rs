//! Measured HST passbands and synthetic photometry on them: the slow path.
//!
//! A passband is the product of the throughput tables of every element in the light
//! path (`obs.hst-throughput-tables`), each linear in wavelength between
//! its tabulated points. The product is therefore a polynomial on every panel between
//! consecutive points of the union of all tables, and Gauss-Legendre on those panels has
//! no interpolation error. Outside its tabulated range an element is opaque.
//!
//! CCDs and MAMAs count photons, so the band mean of a flux density is
//! `<F_lambda> = int F_lambda T lambda dlambda / int T lambda dlambda`
//! (`obs.photon-weighted-band-mean`).

use crate::error::{domain, PhotError, Result};
use crate::extinction::{transmission, Extinction};
use crate::fits::Table;
use crate::quad::{Integral, Pair};
use crate::Bounded;
use ns_core::cgs;
use std::path::Path;

/// `c` in angstrom per second.
const C_A: f64 = cgs::C * 1e8;
/// Relative panel tolerance of the slow path.
const RTOL: f64 = 1e-12;

/// Every HST mode used in this lane.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum BandId {
    StisFuv,
    StisFuvF25Srf2,
    AcsSbcF140lp,
    Wfpc2F170w,
    StisNuvF25Qtz,
    Wfpc2F300w,
    Wfpc2F450w,
    AcsWfcF475w,
    Stis50Ccd,
    AcsWfcF606w,
    Wfpc2F606w,
    StisF28x50lp,
    AcsHrcF475w,
}

impl BandId {
    /// The twelve modes of Kaplan et al. (2011) Tables 3 and 4 in their printed order,
    /// then ACS/HRC F475W of Walter et al. (2010).
    pub const ALL: [BandId; 13] = [
        BandId::StisFuv,
        BandId::StisFuvF25Srf2,
        BandId::AcsSbcF140lp,
        BandId::Wfpc2F170w,
        BandId::StisNuvF25Qtz,
        BandId::Wfpc2F300w,
        BandId::Wfpc2F450w,
        BandId::AcsWfcF475w,
        BandId::Stis50Ccd,
        BandId::AcsWfcF606w,
        BandId::Wfpc2F606w,
        BandId::StisF28x50lp,
        BandId::AcsHrcF475w,
    ];

    pub fn name(self) -> &'static str {
        match self {
            BandId::StisFuv => "STIS/FUV",
            BandId::StisFuvF25Srf2 => "STIS/FUV F25SrF2",
            BandId::AcsSbcF140lp => "ACS/SBC F140LP",
            BandId::Wfpc2F170w => "WFPC2 F170W",
            BandId::StisNuvF25Qtz => "STIS/NUV F25Qtz",
            BandId::Wfpc2F300w => "WFPC2 F300W",
            BandId::Wfpc2F450w => "WFPC2 F450W",
            BandId::AcsWfcF475w => "ACS/WFC F475W",
            BandId::Stis50Ccd => "STIS/CCD 50CCD",
            BandId::AcsWfcF606w => "ACS/WFC F606W",
            BandId::Wfpc2F606w => "WFPC2 F606W",
            BandId::StisF28x50lp => "STIS/CCD F28x50LP",
            BandId::AcsHrcF475w => "ACS/HRC F475W",
        }
    }

    /// Component tables along the light path, from the STScI graph table
    /// (`refs/data/hst/99c1930om_tmg.fits`). `tests/graph.rs` retraces every path.
    pub fn components(self) -> &'static [&'static str] {
        match self {
            BandId::Wfpc2F170w => &["hst_ota_007", "wfpc2_optics_006", "wfpc2_f170w_006", "wfpc2_dqepc1_005", "wfpc2_a2d7pc1_004"],
            BandId::Wfpc2F300w => &["hst_ota_007", "wfpc2_optics_006", "wfpc2_f300w_006", "wfpc2_dqepc1_005", "wfpc2_a2d7pc1_004"],
            BandId::Wfpc2F450w => &["hst_ota_007", "wfpc2_optics_006", "wfpc2_f450w_006", "wfpc2_dqepc1_005", "wfpc2_a2d7pc1_004"],
            BandId::Wfpc2F606w => &["hst_ota_007", "wfpc2_optics_006", "wfpc2_f606w_006", "wfpc2_dqepc1_005", "wfpc2_a2d7pc1_004"],
            BandId::AcsWfcF475w => &["hst_ota_007", "acs_wfc_im123_004", "acs_f475w_wfc_007", "acs_wfc_ebe_win12f_005", "acs_wfc_ccd1_031"],
            BandId::AcsWfcF606w => &["hst_ota_007", "acs_wfc_im123_004", "acs_f606w_wfc_008", "acs_wfc_ebe_win12f_005", "acs_wfc_ccd1_031"],
            BandId::AcsHrcF475w => &["hst_ota_007", "acs_hrc_m12_006", "acs_hrc_m3_005", "acs_f475w_hrc_007", "acs_hrc_win_005", "acs_hrc_ccd_018"],
            BandId::AcsSbcF140lp => &["hst_ota_007", "acs_hrc_m12_006", "acs_f140lp_008", "acs_f140lp_tds_def_010", "acs_sbc_mama_013"],
            BandId::StisFuv => &["hst_ota_007", "stis_cm1_003", "stis_cm2_003", "stis_247_006", "stis_clm_004", "stis_mirfuv_007", "stis_nm16_028", "stis_dw1_004", "stis_mama1_005"],
            BandId::StisFuvF25Srf2 => &["hst_ota_007", "stis_cm1_003", "stis_cm2_003", "stis_f25srf2_008", "stis_clm_004", "stis_mirfuv_007", "stis_nm16_028", "stis_dw1_004", "stis_mama1_005"],
            BandId::StisNuvF25Qtz => &["hst_ota_007", "stis_cm1_003", "stis_cm2_003", "stis_f25qtz_008", "stis_clm_004", "stis_mirnuv_009", "stis_nm26_033", "stis_dw2_004", "stis_mama2_005"],
            BandId::Stis50Ccd => &["hst_ota_007", "stis_cm1_003", "stis_cm2_003", "stis_50_007", "stis_clm_004", "stis_mirvis_008", "stis_nm36_029", "stis_m3_004", "stis_k3_004", "stis_dw3_004", "stis_ccd_005"],
            BandId::StisF28x50lp => &["hst_ota_007", "stis_cm1_003", "stis_cm2_003", "stis_f28x50lp_006", "stis_clm_004", "stis_mirvis_008", "stis_nm36_029", "stis_m3_004", "stis_k3_004", "stis_dw3_004", "stis_ccd_005"],
        }
    }

    /// The same path in the keywords of the graph table.
    pub fn obsmode(self) -> &'static str {
        match self {
            BandId::Wfpc2F170w => "wfpc2,1,a2d7,f170w",
            BandId::Wfpc2F300w => "wfpc2,1,a2d7,f300w",
            BandId::Wfpc2F450w => "wfpc2,1,a2d7,f450w",
            BandId::Wfpc2F606w => "wfpc2,1,a2d7,f606w",
            BandId::AcsWfcF475w => "acs,wfc1,f475w",
            BandId::AcsWfcF606w => "acs,wfc1,f606w",
            BandId::AcsHrcF475w => "acs,hrc,f475w",
            BandId::AcsSbcF140lp => "acs,sbc,f140lp",
            BandId::StisFuv => "stis,fuvmama,25mama",
            BandId::StisFuvF25Srf2 => "stis,fuvmama,f25srf2",
            BandId::StisNuvF25Qtz => "stis,nuvmama,f25qtz",
            BandId::Stis50Ccd => "stis,ccd,50ccd",
            BandId::StisF28x50lp => "stis,ccd,f28x50lp",
        }
    }
}

/// Photometric systems.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MagSystem {
    /// `-2.5 log10 <F_lambda> - 21.1`, `F_lambda` in erg s^-1 cm^-2 A^-1
    /// (`obs.stmag-definition`).
    St,
    /// `-2.5 log10 <f_nu> - 56.10`, `f_nu` in W m^-2 Hz^-1 (`obs.abmag-definition`).
    Ab,
    /// Magnitude relative to the CALSPEC spectrum of Vega, which is 0 by definition
    /// (`obs.vegamag-definition`).
    Vega,
}

/// A piecewise-linear table in wavelength (angstrom).
#[derive(Clone, Debug)]
pub struct Linear {
    x: Vec<f64>,
    y: Vec<f64>,
}

impl Linear {
    pub fn new(x: Vec<f64>, y: Vec<f64>, what: &str) -> Result<Linear> {
        if x.len() < 2 || x.len() != y.len() {
            return Err(PhotError::File(format!("{what}: {} abscissae, {} ordinates", x.len(), y.len())));
        }
        if let Some(i) = x.windows(2).position(|w| w[0] >= w[1]) {
            return Err(PhotError::File(format!("{what}: wavelengths not ascending at row {i}: {}, {}", x[i], x[i + 1])));
        }
        if let Some(i) = y.iter().position(|v| !v.is_finite() || *v < 0.0) {
            return Err(PhotError::File(format!("{what}: value {} at {} A", y[i], x[i])));
        }
        Ok(Linear { x, y })
    }

    /// Value at `x`, zero outside the table.
    pub fn at(&self, x: f64) -> f64 {
        let (first, last) = (self.x[0], self.x[self.x.len() - 1]);
        if !(first..=last).contains(&x) {
            return 0.0;
        }
        let i = self.x.partition_point(|&k| k <= x).clamp(1, self.x.len() - 1);
        let t = (x - self.x[i - 1]) / (self.x[i] - self.x[i - 1]);
        self.y[i - 1] + t * (self.y[i] - self.y[i - 1])
    }

    pub fn knots(&self) -> &[f64] {
        &self.x
    }

    /// Outermost knots between which the table is not identically zero.
    fn support(&self) -> (f64, f64) {
        let first = self.y.iter().position(|v| *v > 0.0).unwrap_or(0);
        let last = self.y.iter().rposition(|v| *v > 0.0).unwrap_or(0);
        (self.x[first.saturating_sub(1)], self.x[(last + 1).min(self.x.len() - 1)])
    }
}

/// The CALSPEC spectrum of Vega (`obs.vega-calspec`), `F_lambda` in erg s^-1 cm^-2 A^-1.
#[derive(Clone, Debug)]
pub struct Vega(Linear);

impl Vega {
    pub const FILE: &str = "alpha_lyr_stis_012.fits";

    pub fn load(refs: &Path) -> Result<Vega> {
        Vega::load_file(refs, Vega::FILE)
    }

    pub fn load_file(refs: &Path, file: &str) -> Result<Vega> {
        let t = Table::open(&refs.join("data/calspec").join(file))?;
        for (col, want) in [("WAVELENGTH", "ANGSTROMS"), ("FLUX", "FLAM")] {
            if t.unit(col)? != want {
                return Err(PhotError::File(format!("{file}: {col} in {:?}, expected {want}", t.unit(col)?)));
            }
        }
        Ok(Vega(Linear::new(t.numbers("WAVELENGTH")?, t.numbers("FLUX")?, file)?))
    }

    pub fn f_lambda(&self, lambda_a: f64) -> f64 {
        self.0.at(lambda_a)
    }

    pub fn f_nu(&self, nu: f64) -> f64 {
        let l = C_A / nu;
        self.0.at(l) * l * l / C_A
    }

    pub fn knots(&self) -> &[f64] {
        self.0.knots()
    }
}

/// One instrument mode.
#[derive(Clone, Debug)]
pub struct Passband {
    id: BandId,
    parts: Vec<Linear>,
    knots: Vec<f64>,
    pair: Pair,
    /// `int T lambda dlambda`, angstrom^2.
    norm: Integral,
    /// `int T dlambda / lambda`.
    norm_ab: Integral,
}

/// Merge sorted knot lists, keep `lo..=hi`, drop duplicates.
pub(crate) fn merge_knots(lists: &[&[f64]], lo: f64, hi: f64) -> Vec<f64> {
    let mut k: Vec<f64> = lists.iter().flat_map(|l| l.iter().copied()).filter(|x| (lo..=hi).contains(x)).collect();
    k.extend([lo, hi]);
    k.sort_by(f64::total_cmp);
    k.dedup();
    k
}

impl Passband {
    pub fn load(refs: &Path, id: BandId) -> Result<Passband> {
        let mut parts = Vec::new();
        for c in id.components() {
            let file = format!("{c}_syn.fits");
            let t = Table::open(&refs.join("data/hst").join(&file))?;
            if !t.unit("WAVELENGTH")?.starts_with("ANGSTROM") {
                return Err(PhotError::File(format!("{file}: wavelength in {:?}", t.unit("WAVELENGTH")?)));
            }
            parts.push(Linear::new(t.numbers("WAVELENGTH")?, t.numbers("THROUGHPUT")?, &file)?);
        }
        Passband::from_parts(id, parts)
    }

    /// Build from explicit throughput tables; used by analytic tests.
    pub fn from_parts(id: BandId, parts: Vec<Linear>) -> Result<Passband> {
        let lo = parts.iter().map(|p| p.support().0).fold(f64::MIN, f64::max);
        let hi = parts.iter().map(|p| p.support().1).fold(f64::MAX, f64::min);
        if lo >= hi {
            return domain(format!("{}: components do not overlap ({lo} A to {hi} A)", id.name()));
        }
        let ext = Extinction::knots_angstrom();
        let mut lists: Vec<&[f64]> = parts.iter().map(|p| p.knots()).collect();
        lists.push(&ext);
        let knots = merge_knots(&lists, lo, hi);
        let mut band =
            Passband { id, parts, knots, pair: Pair::default(), norm: Integral::default(), norm_ab: Integral::default() };
        band.norm = band.integrate(&|l| band.throughput(l) * l, &band.knots);
        band.norm_ab = band.integrate(&|l| band.throughput(l) / l, &band.knots);
        if band.norm.value <= 0.0 || band.norm.value.is_nan() {
            return domain(format!("{}: zero throughput", id.name()));
        }
        Ok(band)
    }

    pub fn id(&self) -> BandId {
        self.id
    }

    /// End-to-end throughput (dimensionless) at a wavelength in angstrom.
    pub fn throughput(&self, lambda_a: f64) -> f64 {
        self.parts.iter().map(|p| p.at(lambda_a)).product()
    }

    /// Panel boundaries in angstrom, ascending.
    pub fn knots(&self) -> &[f64] {
        &self.knots
    }

    /// Wavelength support in angstrom.
    pub fn support(&self) -> (f64, f64) {
        (self.knots[0], self.knots[self.knots.len() - 1])
    }

    /// `int T lambda dlambda` in angstrom^2.
    pub fn norm(&self) -> Integral {
        self.norm
    }

    fn integrate(&self, f: &dyn Fn(f64) -> f64, knots: &[f64]) -> Integral {
        self.pair.integrate(f, knots, RTOL)
    }

    /// Pivot wavelength `sqrt(int T lambda dlambda / int T dlambda/lambda)`, angstrom:
    /// the wavelength that ties the ST and AB systems.
    pub fn pivot(&self) -> f64 {
        (self.norm.value / self.norm_ab.value).sqrt()
    }

    /// `int F_lambda T lambda dlambda` with extinction applied, over `extra` knots too.
    fn signal(&self, f_nu: &dyn Fn(f64) -> f64, ext: &Extinction, a_v: f64, extra: &[f64]) -> Result<Integral> {
        check_a_v(a_v)?;
        let merged;
        let knots = if extra.is_empty() {
            &self.knots
        } else {
            merged = merge_knots(&[&self.knots, extra], self.knots[0], self.knots[self.knots.len() - 1]);
            &merged
        };
        let bad = std::cell::Cell::new(None);
        // F_lambda T lambda = F_nu (c/lambda^2) T lambda = F_nu c T / lambda.
        let r = self.integrate(
            &|l| {
                let t = self.throughput(l);
                if t == 0.0 {
                    return 0.0;
                }
                let f = f_nu(C_A / l);
                if !(f.is_finite() && f >= 0.0) {
                    bad.set(Some((l, f)));
                    return 0.0;
                }
                let k = ext.a_lambda_over_a_v(l).expect("band inside the CCM89 domain");
                f * C_A / l * t * transmission(a_v * k)
            },
            knots,
        );
        match bad.get() {
            Some((l, f)) => domain(format!("{}: model flux F_nu = {f:e} at {l} A", self.id.name())),
            None => Ok(r),
        }
    }

    fn mean(&self, s: Integral, norm: Integral) -> Bounded {
        let value = s.value / norm.value;
        let error = (s.error + value * norm.error) / norm.value;
        Bounded { value, error }
    }

    /// Photon-weighted band mean of `F_lambda`, erg s^-1 cm^-2 A^-1. `f_nu(nu)` is the
    /// flux density at Earth before extinction, erg s^-1 cm^-2 Hz^-1.
    pub fn mean_f_lambda(&self, f_nu: &dyn Fn(f64) -> f64, ext: &Extinction, a_v: f64) -> Result<Bounded> {
        self.mean_f_lambda_with_knots(f_nu, ext, a_v, &[])
    }

    /// As [`Passband::mean_f_lambda`] for a spectrum with kinks at `knots` (angstrom).
    pub fn mean_f_lambda_with_knots(
        &self,
        f_nu: &dyn Fn(f64) -> f64,
        ext: &Extinction,
        a_v: f64,
        knots: &[f64],
    ) -> Result<Bounded> {
        Ok(self.mean(self.signal(f_nu, ext, a_v, knots)?, self.norm))
    }

    /// Band mean of Vega's `F_lambda`.
    pub fn vega_mean(&self, vega: &Vega) -> Bounded {
        let (lo, hi) = self.support();
        let knots = merge_knots(&[&self.knots, vega.knots()], lo, hi);
        self.mean(self.integrate(&|l| vega.f_lambda(l) * self.throughput(l) * l, &knots), self.norm)
    }

    /// Zero point of a system: the magnitude is `-2.5 log10 <F_lambda> + zero_point`.
    pub fn zero_point(&self, system: MagSystem, vega: &Vega) -> Bounded {
        let k = 2.5 / std::f64::consts::LN_10;
        match system {
            MagSystem::St => Bounded { value: -21.1, error: 0.0 },
            MagSystem::Ab => {
                // <f_nu> = <F_lambda> pivot^2 / c, and 1 erg s^-1 cm^-2 Hz^-1 = 1e-3 W m^-2 Hz^-1.
                let s = self.pivot().powi(2) / C_A * 1e-3;
                let rel = self.norm.error / self.norm.value + self.norm_ab.error / self.norm_ab.value;
                Bounded { value: -2.5 * s.log10() - 56.10, error: k * rel }
            }
            MagSystem::Vega => {
                let v = self.vega_mean(vega);
                Bounded { value: 2.5 * v.value.log10(), error: k * v.error / v.value }
            }
        }
    }

    /// Synthetic magnitude; the error bounds the numerics, in mag.
    pub fn magnitude(
        &self,
        f_nu: &dyn Fn(f64) -> f64,
        ext: &Extinction,
        a_v: f64,
        system: MagSystem,
        vega: &Vega,
    ) -> Result<Bounded> {
        let m = self.mean_f_lambda(f_nu, ext, a_v)?;
        if m.value <= 0.0 || m.value.is_nan() {
            return domain(format!("{}: band flux {:e} has no magnitude", self.id.name(), m.value));
        }
        let z = self.zero_point(system, vega);
        let k = 2.5 / std::f64::consts::LN_10;
        Ok(Bounded { value: -2.5 * m.value.log10() + z.value, error: k * m.error / m.value + z.error })
    }
}

pub(crate) fn check_a_v(a_v: f64) -> Result<()> {
    if !(0.0..=10.0).contains(&a_v) {
        return domain(format!("A_V must be in [0, 10] mag, got {a_v}"));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// 2.5/ln 10: magnitudes per relative error.
    const K: f64 = 1.085_736_204_758_129_4;

    fn close(what: &str, want: f64, got: f64) {
        println!("{what}: expected {want:.12e}, computed {got:.12e}, tolerance 1e-9 relative");
        assert!((got / want - 1.0).abs() < 1e-9, "{what}");
    }

    /// Errors far above rounding, put in by hand, must come out as the sum of the relative errors.
    #[test]
    fn error_bounds_propagate() {
        let refs = std::path::Path::new(concat!(env!("CARGO_MANIFEST_DIR"), "/../../refs"));
        let vega = Vega::load(refs).unwrap();
        let ext = Extinction::ccm89(3.1).unwrap();
        let mut b = Passband::load(refs, BandId::Wfpc2F606w).unwrap();
        let clean = b.clone();
        b.norm.error = 0.010 * b.norm.value;
        b.norm_ab.error = 0.003 * b.norm_ab.value;
        // F_nu = 2e-28: a signal error of 2 % on top of the norm.
        let s = Integral { value: 50.0, error: 1.0, abs: 50.0 };
        let m = b.mean(s, b.norm);
        close("mean", 50.0 / b.norm.value, m.value);
        close("its relative error", 0.02 + 0.010, m.error / m.value);
        close("AB zero point", K * 0.013, b.zero_point(MagSystem::Ab, &vega).error);
        close("Vega zero point", K * 0.010, b.zero_point(MagSystem::Vega, &vega).error);
        assert_eq!(b.zero_point(MagSystem::St, &vega).error, 0.0);
        let mag = |b: &Passband, s| b.magnitude(&|_| 2e-28, &ext, 0.0, s, &vega).unwrap();
        close("ST magnitude", K * 0.010, mag(&b, MagSystem::St).error);
        close("AB magnitude", K * (0.010 + 0.013), mag(&b, MagSystem::Ab).error);
        close("Vega magnitude", K * (0.010 + 0.010), mag(&b, MagSystem::Vega).error);
        // The bound covers what a norm wrong by that much does, and values do not depend on it.
        let mut moved = clean.clone();
        moved.norm.value *= 1.0 - 0.0099;
        moved.norm_ab.value *= 1.0 + 0.0029;
        for s in [MagSystem::St, MagSystem::Ab, MagSystem::Vega] {
            assert_eq!(mag(&clean, s).value, mag(&b, s).value);
            let shift = (mag(&moved, s).value - mag(&clean, s).value).abs();
            println!("{s:?}: a moved norm shifts the magnitude by {shift:.5}, bound {:.5}", mag(&b, s).error);
            assert!(shift <= mag(&b, s).error);
        }
    }

    #[test]
    fn vega_brings_its_own_rows() {
        let refs = std::path::Path::new(concat!(env!("CARGO_MANIFEST_DIR"), "/../../refs"));
        let v = Vega::load(refs).unwrap();
        let k = v.knots();
        println!("Vega: {} rows from {} A to {} A", k.len(), k[0], k[k.len() - 1]);
        assert!(k.len() > 1000 && k[0] < 1200.0 && k[k.len() - 1] > 10_000.0);
        assert!(k.windows(2).all(|w| w[0] < w[1]));
        // Between two rows the flux is a straight line, so its middle is the mean of the rows.
        let i = k.partition_point(|x| *x < 5500.0);
        let mid = v.f_lambda(0.5 * (k[i] + k[i + 1]));
        close("middle of a row", 0.5 * (v.f_lambda(k[i]) + v.f_lambda(k[i + 1])), mid);
    }

    #[test]
    fn a_band_without_light_is_refused() {
        let dark = Linear::new(vec![4000.0, 5000.0, 6000.0], vec![0.0; 3], "dark").unwrap();
        let e = Passband::from_parts(BandId::Wfpc2F606w, vec![dark]).unwrap_err().to_string();
        println!("{e}");
        assert!(e.contains("zero throughput"));
    }
}
