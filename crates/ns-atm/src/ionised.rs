//! Opacity source `ns-micro`, fully ionised chain: exact quantising-field free-free rates with the
//! zero-field non-Born ratio, two-fluid response, ideal gas.
//!
//! The solver needs three things the finished `ns_micro::Line` does not give: the interference terms
//! of the scattering (azimuthal dependence), temperatures below 5e4 K in the outermost layers, and
//! densities above 1e3 g/cm^3 at the base. All three follow from the public exact kernels and
//! `ns_micro::modes::channel`; `tests/micro.rs` holds the two assemblies against each other.
//! Below 5e4 K the matter is still taken as fully ionised. That is an extension of the
//! *composition* assumption, not of the kernels.
use crate::consts::*;
use crate::medium::{Medium, Response, Vacuum};
use ns_micro::gaunt::gaunt_thermal;
use ns_micro::special::Cheb;
use ns_micro::{Config, Matter, Micro, NonBorn};
use std::collections::HashMap;
use std::f64::consts::PI;
use std::sync::{Arc, OnceLock, RwLock};

/// ln T panels of the collision-rate table: [T_LO, T_LO e^(PANELS*WIDTH)] = [2.0e3, 5.4e7] K.
const T_LO: f64 = 2e3;
const WIDTH: f64 = 0.85;
const PANELS: usize = 12;
const NC: usize = 7;

const MAGIC: u64 = u64::from_le_bytes(*b"NSATMR01");
/// FNV-1a over words
fn fnv(w: &[u64]) -> u64 {
    w.iter().fold(0xcbf29ce484222325, |h, w| (h ^ w).wrapping_mul(0x100000001b3).rotate_left(29))
}

/// ln(nu_ei/n_e) for alpha = 0 and |alpha| = 1 at one frequency, panels built when first touched.
#[derive(Default)]
struct RateLine {
    panels: [OnceLock<[[f64; 2]; NC]>; PANELS],
}

/// Coulomb logarithm of the collision rates.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Rates {
    /// both particles in Landau levels, times the zero-field non-Born ratio (production)
    Exact,
    /// VERIFICATION ONLY: fixed ion, Born, electron levels only (opacity.coulomb-log-born-magnetic), the
    /// opacity of the published models of Ho & Lai, van Adelsberg & Lai and Suleimanov et al.
    FixedIonBorn,
}

pub struct IonisedMicro {
    b: f64,
    rates: Rates,
    /// `None` without a field: the thermally averaged non-relativistic Gaunt factor itself
    micro: Option<Micro>,
    vac: Vacuum,
    lines: RwLock<HashMap<u64, Arc<RateLine>>>,
}

impl IonisedMicro {
    pub fn new(b: f64, vacuum: bool) -> Self {
        Self::with_rates(b, vacuum, Rates::Exact)
    }
    pub fn with_rates(b: f64, vacuum: bool, rates: Rates) -> Self {
        let micro = (b != 0.0).then(|| Micro::new(Config { b, matter: Matter::Ionised, non_born: NonBorn::default() }).unwrap_or_else(|e| panic!("IonisedMicro: {e}")));
        IonisedMicro { b, rates, micro, vac: if vacuum { Vacuum::one_loop(b) } else { Vacuum::default() }, lines: Default::default() }
    }

    fn exact(&self, nu: f64, t: f64, hot: f64) -> [f64; 2] {
        match &self.micro {
            Some(m) if self.rates == Rates::Exact => m.collision_rate_exact(nu, t, hot),
            Some(_) => {
                let u = H * nu / (KB * t);
                let (l0, l1) = ns_micro::ffmag::coulomb_logs_fixed_ion(u, HBAR * E * self.b / (ME * C * KB * t));
                let pre = 4.0 / 3.0 * (2.0 * PI / (ME * KB * t)).sqrt() * E.powi(4) / (H * nu) * -(-u).exp_m1();
                [pre * l0, pre * l1]
            }
            None => {
                // opacity.ff-effective-frequency with the field-free Lambda = (pi/sqrt 3) g_ff
                let u = H * nu / (KB * t);
                let g = gaunt_thermal(u, ns_micro::constants::RY / (KB * t));
                [4.0 / 3.0 * (2.0 * PI / (ME * KB * t)).sqrt() * E.powi(4) / (H * nu) * -(-u).exp_m1() * PI / 3f64.sqrt() * g; 2]
            }
        }
    }
    /// nu_ei/n_e for alpha = 0 and |alpha| = 1, cm^3/s (opacity.ff-effective-frequency).
    pub fn collision_rate(&self, nu: f64, t: f64) -> [f64; 2] {
        let y = (t / T_LO).ln() / WIDTH;
        assert!((0.0..PANELS as f64).contains(&y), "IonisedMicro: T = {t} K outside [{T_LO}, {}]", T_LO * (WIDTH * PANELS as f64).exp());
        let k = nu.to_bits();
        let found = self.lines.read().unwrap().get(&k).cloned();
        let line = found.unwrap_or_else(|| self.lines.write().unwrap().entry(k).or_default().clone());
        let i = y as usize;
        let p = line.panels[i].get_or_init(|| {
            let a = T_LO.ln() + i as f64 * WIDTH;
            let hot = (a + WIDTH).exp();
            let v: Vec<[f64; 2]> = Cheb::nodes(a, a + WIDTH, NC).iter().map(|&x| self.exact(nu, x.exp(), hot).map(f64::ln)).collect();
            let c = [0, 1].map(|j| Cheb::from_nodes(a, a + WIDTH, &v.iter().map(|v| v[j]).collect::<Vec<_>>()).to_monomial());
            std::array::from_fn(|n| [c[0][n], c[1][n]])
        });
        let x = 2.0 * (y - i as f64) - 1.0;
        let mut v = p[NC - 1];
        for c in p[..NC - 1].iter().rev() {
            v = [v[0] * x + c[0], v[1] * x + c[1]];
        }
        v.map(f64::exp)
    }
    /// Write every panel tabulated so far: header (magic, field, count), records (nu, panel, 2 NC numbers), checksum.
    pub fn save(&self, path: &std::path::Path) -> std::io::Result<()> {
        let mut out = vec![];
        let lines = self.lines.read().unwrap();
        let mut n = 0u64;
        let mut keys: Vec<_> = lines.keys().copied().collect();
        keys.sort_unstable();
        for k in keys {
            for (i, p) in lines[&k].panels.iter().enumerate() {
                if let Some(p) = p.get() {
                    out.push(k);
                    out.push(i as u64);
                    out.extend(p.iter().flatten().map(|x| x.to_bits()));
                    n += 1;
                }
            }
        }
        let mut all = vec![MAGIC ^ self.rates as u64, self.b.to_bits(), n];
        all.extend(out);
        all.push(fnv(&all));
        // a reader never sees a half-written table
        let tmp = path.with_extension(format!("tmp{}", std::process::id()));
        std::fs::write(&tmp, all.iter().flat_map(|w| w.to_le_bytes()).collect::<Vec<u8>>())?;
        std::fs::rename(tmp, path)
    }
    /// Read a table written by `save`; returns the number of panels. The table must belong to this field, be
    /// undamaged, and agree with the exact kernels of the current code at three sampled panels.
    pub fn load(&self, path: &std::path::Path) -> std::io::Result<usize> {
        let bad = |s: String| std::io::Error::other(format!("rate table {}: {s}", path.display()));
        let raw = std::fs::read(path)?;
        let w: Vec<u64> = raw.chunks_exact(8).map(|c| u64::from_le_bytes(c.try_into().unwrap())).collect();
        if raw.len() % 8 != 0 || w.len() < 4 || w[0] != MAGIC ^ self.rates as u64 {
            return Err(bad("wrong format".into()));
        }
        if fnv(&w[..w.len() - 1]) != w[w.len() - 1] {
            return Err(bad("checksum mismatch".into()));
        }
        if w[1] != self.b.to_bits() {
            return Err(bad(format!("field {:e} G, expected {:e} G", f64::from_bits(w[1]), self.b)));
        }
        let n = w[2] as usize;
        const REC: usize = 2 + 2 * NC;
        let recs = &w[3..w.len() - 1];
        if recs.len() != n * REC {
            return Err(bad(format!("{} words for {n} panels", recs.len())));
        }
        let mut lines = self.lines.write().unwrap();
        for (j, r) in recs.chunks_exact(REC).enumerate() {
            let (k, i) = (r[0], r[1] as usize);
            if i >= PANELS {
                return Err(bad(format!("panel {i}")));
            }
            let p: [[f64; 2]; NC] = std::array::from_fn(|m| [f64::from_bits(r[2 + 2 * m]), f64::from_bits(r[3 + 2 * m])]);
            if [0, n / 2, n - 1].contains(&j) {
                let (nu, a) = (f64::from_bits(k), T_LO.ln() + i as f64 * WIDTH);
                let e = self.exact(nu, (a + 0.5 * WIDTH).exp(), (a + WIDTH).exp());
                for c in 0..2 {
                    if (p[0][c].exp() / e[c] - 1.0).abs() > 1e-6 {
                        return Err(bad(format!("nu = {nu:e} Hz: {:e}, the kernels give {:e}: written by other code", p[0][c].exp(), e[c])));
                    }
                }
            }
            let _ = lines.entry(k).or_default().panels[i].set(p);
        }
        Ok(n)
    }
    /// Frequencies tabulated so far.
    pub fn tabulated(&self) -> usize {
        self.lines.read().unwrap().len()
    }
}

impl Medium for IonisedMicro {
    fn label(&self) -> String {
        format!(
            "ns-micro: fully ionised H, {}, ideal gas, B = {:.4e} G, vacuum {}",
            if self.rates == Rates::FixedIonBorn { "VERIFICATION ONLY fixed-ion Born free-free" } else if self.b == 0.0 { "exact non-relativistic Gaunt factor" } else { "exact magnetic free-free x zero-field non-Born ratio" },
            self.b,
            if self.vac == Vacuum::default() { "off" } else { "one-loop" }
        )
    }
    fn field(&self) -> f64 {
        self.b
    }
    fn vacuum(&self) -> Vacuum {
        self.vac
    }
    fn density(&self, p: f64, t: f64) -> f64 {
        p * (MP + ME) / (2.0 * KB * t)
    }
    fn response(&self, nu: f64, rho: f64, t: f64) -> Response {
        let w = 2.0 * PI * nu;
        let ne = rho / (MP + ME);
        let rate = self.collision_rate(nu, t);
        let mu = ME / MP;
        let wce = E * self.b / (ME * C);
        let nu_e = 2.0 / 3.0 * E * E * w * w / (ME * C * C * C); // opacity.damping-frequencies
        let nu_p = nu_e * mu;
        let wpe2 = 4.0 * PI * E * E * ne / ME;
        let mut r = Response::default();
        let mut chi = [0.0; 3];
        // velocity amplitudes of electron and proton relative to a free electron, [re, im]:
        // f_e = w a_p/D, f_p = mu w a_e/D (opacity.two-fluid-response); friction drops out of both numerators
        let (mut fe, mut fp) = ([[0.0; 2]; 3], [[0.0; 2]; 3]);
        for (k, al) in [1.0, -1.0, 0.0].into_iter().enumerate() {
            let (re, rp) = (w + al * wce, w - al * wce * mu);
            let nei = ne * rate[usize::from(al != 0.0)];
            let ch = ns_micro::modes::channel(w, re, rp, nu_e, nu_p, mu, nei);
            r.abs[k] = wpe2 / (rho * C) * ch.ff;
            chi[k] = -wpe2 * ch.h;
            if k == 2 {
                r.eta_im = wpe2 / w * (ch.ff + ch.se + ch.sp);
            }
            let dr = re * rp - nu_e * nu_p - nei * (nu_p + mu * nu_e);
            let di = re * nu_p + rp * nu_e + nei * w * (1.0 + mu);
            let q = w / (dr * dr + di * di);
            fe[k] = [(rp * dr + nu_p * di) * q, (nu_p * dr - rp * di) * q];
            fp[k] = [(re * dr + nu_e * di) * q * mu, (nu_e * dr - re * di) * q * mu];
        }
        r.eps_m1 = 0.5 * (chi[0] + chi[1]);
        r.g = 0.5 * (chi[0] - chi[1]);
        r.eta_m1 = chi[2];
        let kt = SIGMA_T * ne / rho;
        for (k, (a, b)) in [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)].into_iter().enumerate() {
            r.scat[k] = kt * (fe[a][0] * fe[b][0] + fe[a][1] * fe[b][1] + fp[a][0] * fp[b][0] + fp[a][1] * fp[b][1]);
        }
        r
    }
}
