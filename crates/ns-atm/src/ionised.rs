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
use ns_micro::ffmag::{coulomb_logs, coulomb_logs_fixed_ion, time_domain, HARMONIC_WIDTH, ZETA_E_GROUND};
use ns_micro::gaunt::{gaunt_thermal, gaunt_thermal_born};
use ns_micro::special::{bessel_k01_scaled, Cheb};
use std::collections::HashMap;
use std::f64::consts::PI;
use std::sync::{Arc, OnceLock, RwLock};

/// Temperatures of the collision rates, K.
const T_LO: f64 = 2e3;
const T_HI: f64 = 5.4e7;
/// Width of the panels of ln zeta_e and number of Chebyshev points per panel (of any variable).
const WIDTH: f64 = 0.85;
const NC: usize = 7;

const MAGIC: u64 = u64::from_le_bytes(*b"NSATMR05");
/// FNV-1a over words
fn fnv(w: &[u64]) -> u64 {
    w.iter().fold(0xcbf29ce484222325, |h, w| (h ^ w).wrapping_mul(0x100000001b3).rotate_left(29))
}

/// ln of a pair of rates or logarithms over panels of ln T or ln zeta_e, built when first touched.
struct RateLine<const N: usize> {
    panels: [OnceLock<[[f64; 2]; NC]>; N],
}
impl<const N: usize> Default for RateLine<N> {
    fn default() -> Self {
        RateLine { panels: [const { OnceLock::new() }; N] }
    }
}
/// Panel `i` of `WIDTH` starting at ln `a`: interpolate `f` at Chebyshev points.
fn fit(a: f64, f: impl FnMut(f64) -> [f64; 2]) -> [[f64; 2]; NC] {
    let v: Vec<[f64; 2]> = Cheb::nodes(a, a + WIDTH, NC).into_iter().map(f).collect();
    let c = [0, 1].map(|j| Cheb::from_nodes(a, a + WIDTH, &v.iter().map(|v| v[j]).collect::<Vec<_>>()).to_monomial());
    std::array::from_fn(|n| [c[0][n], c[1][n]])
}
/// The polynomials at x in [-1, 1].
fn horner(p: &[[f64; 2]; NC], x: f64) -> [f64; 2] {
    p[..NC - 1].iter().rev().fold(p[NC - 1], |v, c| [v[0] * x + c[0], v[1] * x + c[1]])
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

/// ln zeta_e panels of the Coulomb logarithms, zeta_e = hbar omega_ce/(k T): `Z_WARM` of them below the edge
/// `ZETA_E_GROUND`, where ns-micro changes its representation, 14 above it, up to 8.8e6.
const Z_WARM: usize = 10;
const Z_PANELS: usize = Z_WARM + 14;
/// From this panel on (zeta_e = 6.9e5, zeta_p = 376) protons start in their lowest level: `coulomb_logs_cold`.
const Z_COLD: usize = Z_WARM + 11;
/// ln zeta_e at the lower edge of panel i
fn z_edge(i: usize) -> f64 {
    ZETA_E_GROUND.ln() + (i as f64 - Z_WARM as f64) * WIDTH
}
/// `ns_micro::ffmag::coulomb_logs` in the limit exp(-zeta_p) -> 0, for the coldest layers: ns-micro computes
/// z = 1/(zeta_e sinh(zeta_p/2)), which underflows at zeta_p = 1420 and takes the proton harmonics with it. With
/// rho = z/(P + R) -> exp(-zeta_p/2)/(zeta_e (y + gap)) and P = R = y + gap its sums become, for m >= 0,
/// L_0 = 3/(4 sqrt r) Int dy y x K_1(x) A_m/((y + r/4)(y + gap)), L_1 = 3/(4 sqrt r) Int dy y K_0(x) A_m (1 + m)/(y + gap)^2,
/// A_m = exp((u - m zeta_p)/2) (zeta_e (y + gap))^-m.
fn coulomb_logs_cold(u: f64, ze: f64) -> (f64, f64) {
    let (r, zp) = (1.0 + ME / MP, ME / MP * ze);
    let gap = 2.0 / ze;
    const DV: f64 = 0.5;
    // distance to the harmonic, with the width that ns-micro gives it
    let dist = |m: i64| if m == 0 { u } else { (u - m as f64 * zp).hypot(HARMONIC_WIDTH * zp) };
    let lo = (gap * 1e-9).ln();
    let hi = (r * (45.0 / dist((u / zp).round() as i64)).powi(2) + 1.0).ln();
    let n = ((hi - lo) / DV).ceil() as usize;
    let mut s = (0.0, 0.0);
    for i in 0..=n {
        let y = (lo + i as f64 * DV).exp();
        let (q, l) = (((y + 0.25 * r) / r).sqrt(), (ze * (y + gap)).ln());
        let mut t = (0.0, 0.0);
        // the exponent falls on both sides of its largest value, which lies in 0 ..= floor(u/zeta_p) + 1
        let top = (u / zp).floor() as i64;
        for m in 0..=top + 1 {
            let x = q * dist(m);
            let e = 0.5 * (u - m as f64 * zp) - m as f64 * l - x;
            if e > -44.0 {
                let (k0, k1) = bessel_k01_scaled(x);
                t.0 += e.exp() * x * k1;
                t.1 += e.exp() * k0 * (1 + m) as f64;
            }
        }
        s.0 += y * y * t.0 / ((y + 0.25 * r) * (y + gap));
        s.1 += y * y * t.1 / (y + gap).powi(2);
    }
    let c = 0.75 / r.sqrt() * DV;
    (c * s.0, c * s.1)
}
/// Panels of the non-Born ratio, `WIDE` in ln nu and in ln T: from NU_LO to 7.2e20 Hz and from T_LO to 5.4e7 K.
const WIDE: f64 = 1.7;
const NU_LO: f64 = 1e12;
const NU_PANELS: usize = 12;
const PANELS: usize = 6;

/// The two costly factors of the collision rates, computed when first needed and shared by all fields:
/// * the magnetic Coulomb logarithms, functions of omega/omega_ce and zeta_e alone. They have a peak at every
///   cyclotron harmonic, so they are kept at the frequency ratios asked for and never interpolated between them;
///   the solver's frequencies are fixed multiples of the cyclotron frequency;
/// * the zero-field non-Born ratio, a smooth function of nu and T alone, interpolated in both.
pub struct CoulombTable {
    rates: Rates,
    logs: RwLock<HashMap<i64, Arc<(f64, RateLine<Z_PANELS>)>>>,
    /// [nu panel * PANELS + T panel][power of x_nu][power of x_T]
    ratio: Vec<OnceLock<[[f64; NC]; NC]>>,
}

impl CoulombTable {
    pub fn new(rates: Rates) -> CoulombTable {
        CoulombTable { rates, logs: Default::default(), ratio: (0..NU_PANELS * PANELS).map(|_| OnceLock::new()).collect() }
    }
    /// The table of this process.
    pub fn shared(rates: Rates) -> Arc<CoulombTable> {
        static T: [OnceLock<Arc<CoulombTable>>; 2] = [OnceLock::new(), OnceLock::new()];
        T[rates as usize].get_or_init(|| Arc::new(CoulombTable::new(rates))).clone()
    }
    /// The kernels at omega/omega_ce = w and zeta_e = z, in the representation of panel i.
    fn ln_logs_exact(&self, w: f64, z: f64, i: usize) -> [f64; 2] {
        let u = w * z;
        let l = match self.rates {
            Rates::FixedIonBorn => coulomb_logs_fixed_ion(u, z),
            Rates::Exact if i < Z_WARM => time_domain(u, z, true),
            Rates::Exact if i < Z_COLD => coulomb_logs(u, z),
            Rates::Exact => coulomb_logs_cold(u, z),
        };
        [l.0.ln(), l.1.ln()]
    }
    /// ln Lambda for alpha = 0 and |alpha| = 1 at w = omega/omega_ce, z = zeta_e.
    fn ln_logs(&self, w: f64, z: f64) -> [f64; 2] {
        let y = (z.ln() - z_edge(0)) / WIDTH;
        assert!((0.0..Z_PANELS as f64).contains(&y) && w > 0.0, "CoulombTable: zeta_e = {z:e}, omega/omega_ce = {w:e} outside the table");
        // the same multiple of the cyclotron frequency at two fields differs by rounding
        let k = (w.ln() * (1u64 << 36) as f64).round() as i64;
        let found = self.logs.read().unwrap().get(&k).cloned();
        let line = found.unwrap_or_else(|| self.logs.write().unwrap().entry(k).or_insert_with(|| Arc::new((w, RateLine::default()))).clone());
        let i = y as usize;
        horner(line.1.panels[i].get_or_init(|| fit(z_edge(i), |x| self.ln_logs_exact(line.0, x.exp(), i))), 2.0 * (y - i as f64) - 1.0)
    }
    fn ln_ratio_exact(nu: f64, t: f64) -> f64 {
        let u = H * nu / (KB * t);
        (gaunt_thermal(u, ns_micro::constants::RY / (KB * t)) / gaunt_thermal_born(u)).ln()
    }
    fn ratio_panel(i: usize, j: usize) -> [[f64; NC]; NC] {
        let (a, b) = (NU_LO.ln() + i as f64 * WIDE, T_LO.ln() + j as f64 * WIDE);
        // rows of polynomials in x_T at the nodes in nu, then polynomials in x_nu of their coefficients
        let rows: Vec<Vec<f64>> = Cheb::nodes(a, a + WIDE, NC)
            .into_iter()
            .map(|x| Cheb::fit(b, b + WIDE, NC, |y| Self::ln_ratio_exact(x.exp(), y.exp())).to_monomial())
            .collect();
        let c: Vec<Vec<f64>> = (0..NC).map(|n| Cheb::from_nodes(a, a + WIDE, &rows.iter().map(|r| r[n]).collect::<Vec<_>>()).to_monomial()).collect();
        std::array::from_fn(|m| std::array::from_fn(|n| c[n][m]))
    }
    /// Whether the non-Born ratio is interpolated at this frequency and temperature (outside, it is computed exactly).
    pub fn tabulates(nu: f64, t: f64) -> bool {
        let (x, y) = ((nu / NU_LO).ln() / WIDE, (t / T_LO).ln() / WIDE);
        (0.0..NU_PANELS as f64).contains(&x) && (0.0..PANELS as f64).contains(&y)
    }
    /// ln of the non-Born ratio (exact outside the tabulated photon energies).
    fn ln_ratio(&self, nu: f64, t: f64) -> f64 {
        let (x, y) = ((nu / NU_LO).ln() / WIDE, (t / T_LO).ln() / WIDE);
        if !Self::tabulates(nu, t) {
            return Self::ln_ratio_exact(nu, t);
        }
        let (i, j) = (x as usize, y as usize);
        let c = self.ratio[i * PANELS + j].get_or_init(|| Self::ratio_panel(i, j));
        let (x, y) = (2.0 * (x - i as f64) - 1.0, 2.0 * (y - j as f64) - 1.0);
        c.iter().rev().fold(0.0, |s, r| s * x + r.iter().rev().fold(0.0, |s, c| s * y + c))
    }
    /// Frequencies, in units of the cyclotron frequency, and panels of the logarithms tabulated so far.
    pub fn frequencies(&self) -> usize {
        self.logs.read().unwrap().len()
    }
    pub fn logarithms(&self) -> usize {
        self.logs.read().unwrap().values().map(|l| l.1.panels.iter().filter(|p| p.get().is_some()).count()).sum()
    }
    /// Write everything tabulated so far: magic, two counts, records of the logarithms (key, ratio, panel, 2 NC
    /// numbers) and of the non-Born ratio (panel, NC^2 numbers), checksum.
    pub fn save(&self, path: &std::path::Path) -> std::io::Result<()> {
        let (mut a, mut b) = (vec![], vec![]);
        let logs = self.logs.read().unwrap();
        let mut keys: Vec<_> = logs.keys().copied().collect();
        keys.sort_unstable();
        let mut n = [0u64; 2];
        for k in keys {
            for (i, p) in logs[&k].1.panels.iter().enumerate() {
                if let Some(p) = p.get() {
                    a.extend([k as u64, logs[&k].0.to_bits(), i as u64]);
                    a.extend(p.iter().flatten().map(|x| x.to_bits()));
                    n[0] += 1;
                }
            }
        }
        for (i, p) in self.ratio.iter().enumerate() {
            if let Some(p) = p.get() {
                b.push(i as u64);
                b.extend(p.iter().flatten().map(|x| x.to_bits()));
                n[1] += 1;
            }
        }
        let mut all = vec![MAGIC ^ self.rates as u64, n[0], n[1]];
        all.extend(a);
        all.extend(b);
        all.push(fnv(&all));
        // a reader never sees a half-written table
        let tmp = path.with_extension(format!("tmp{}", std::process::id()));
        std::fs::write(&tmp, all.iter().flat_map(|w| w.to_le_bytes()).collect::<Vec<u8>>())?;
        std::fs::rename(tmp, path)
    }
    /// Add a table written by `save`. It must be of the same kind, undamaged, and agree with the kernels of the
    /// current code at sampled panels.
    pub fn load(&self, path: &std::path::Path) -> std::io::Result<()> {
        let bad = |s: String| std::io::Error::other(format!("rate table {}: {s}", path.display()));
        let raw = std::fs::read(path)?;
        let w: Vec<u64> = raw.chunks_exact(8).map(|c| u64::from_le_bytes(c.try_into().unwrap())).collect();
        if raw.len() % 8 != 0 || w.len() < 4 || w[0] != MAGIC ^ self.rates as u64 {
            return Err(bad("wrong format or other kernels".into()));
        }
        if fnv(&w[..w.len() - 1]) != w[w.len() - 1] {
            return Err(bad("checksum mismatch".into()));
        }
        const REC: usize = 3 + 2 * NC;
        const RAT: usize = 1 + NC * NC;
        let (n, m) = (w[1] as usize, w[2] as usize);
        let recs = &w[3..w.len() - 1];
        if recs.len() != n * REC + m * RAT {
            return Err(bad(format!("{} words for {n} and {m} panels", recs.len())));
        }
        let (recs, rats) = recs.split_at(n * REC);
        let differs = |what: String, a: f64, b: f64| if (a - b).abs() > 1e-6 { Err(bad(format!("{what}: ln {a}, the kernels give {b}: written by other code"))) } else { Ok(()) };
        let mut logs = self.logs.write().unwrap();
        for (j, r) in recs.chunks_exact(REC).enumerate() {
            let (k, v, i) = (r[0] as i64, f64::from_bits(r[1]), r[2] as usize);
            if i >= Z_PANELS || !(v > 0.0) {
                return Err(bad(format!("panel {i} at ratio {v}")));
            }
            let p: [[f64; 2]; NC] = std::array::from_fn(|m| [f64::from_bits(r[3 + 2 * m]), f64::from_bits(r[4 + 2 * m])]);
            // the constant term is the value at the centre of the panel
            if [0, n / 2, n - 1].contains(&j) {
                let q = self.ln_logs_exact(v, (z_edge(i) + 0.5 * WIDTH).exp(), i);
                (0..2).try_for_each(|c| differs(format!("omega/omega_ce = {v:e}, panel {i}"), p[0][c], q[c]))?;
            }
            let _ = logs.entry(k).or_insert_with(|| Arc::new((v, RateLine::default()))).1.panels[i].set(p);
        }
        for (j, r) in rats.chunks_exact(RAT).enumerate() {
            let i = r[0] as usize;
            if i >= self.ratio.len() {
                return Err(bad(format!("non-Born panel {i}")));
            }
            let p: [[f64; NC]; NC] = std::array::from_fn(|a| std::array::from_fn(|b| f64::from_bits(r[1 + NC * a + b])));
            if j == m / 2 {
                let at = |lo: f64, k: usize| lo * ((k as f64 + 0.5) * WIDE).exp();
                differs(format!("non-Born panel {i}"), p[0][0], Self::ln_ratio_exact(at(NU_LO, i / PANELS), at(T_LO, i % PANELS)))?;
            }
            let _ = self.ratio[i].set(p);
        }
        Ok(())
    }
}

pub struct IonisedMicro {
    b: f64,
    table: Arc<CoulombTable>,
    vac: Vacuum,
    /// hbar omega_ce/k, the temperature with zeta_e = 1 (any fixed value without a field), K
    t_unit: f64,
    /// ln(nu_ei/n_e) for alpha = 0 and |alpha| = 1 over the panels of the shared table
    lines: RwLock<HashMap<u64, Arc<RateLine<Z_PANELS>>>>,
}

impl IonisedMicro {
    pub fn new(b: f64, vacuum: bool) -> Self {
        Self::with_rates(b, vacuum, Rates::Exact)
    }
    /// With the Coulomb logarithms that this process has already tabulated.
    pub fn with_rates(b: f64, vacuum: bool, rates: Rates) -> Self {
        Self::with_table(b, vacuum, CoulombTable::shared(rates))
    }
    pub fn with_table(b: f64, vacuum: bool, table: Arc<CoulombTable>) -> Self {
        assert!(b == 0.0 || (1e11..=1e14).contains(&b), "IonisedMicro: B = {b:e} G is neither 0 nor inside 1e11 .. 1e14");
        IonisedMicro { b, table, vac: if vacuum { Vacuum::one_loop(b) } else { Vacuum::default() }, t_unit: if b == 0.0 { 1e9 } else { HBAR * E * b / (ME * C * KB) }, lines: Default::default() }
    }
    /// ln(nu_ei/n_e) from the shared factors (opacity.ff-effective-frequency).
    fn ln_rate(&self, nu: f64, t: f64) -> [f64; 2] {
        let u = H * nu / (KB * t);
        let pre = (4.0 / 3.0 * (2.0 * PI / (ME * KB * t)).sqrt() * E.powi(4) / (H * nu) * -(-u).exp_m1()).ln();
        if self.b == 0.0 {
            // the field-free Lambda = (pi/sqrt 3) g_ff
            return [pre + (PI / 3f64.sqrt() * gaunt_thermal_born(u)).ln() + self.table.ln_ratio(nu, t); 2];
        }
        let wce = E * self.b / (ME * C);
        let l = self.table.ln_logs(2.0 * PI * nu / wce, HBAR * wce / (KB * t));
        let r = if self.table.rates == Rates::Exact { self.table.ln_ratio(nu, t) } else { 0.0 };
        l.map(|l| pre + l + r)
    }
    /// nu_ei/n_e for alpha = 0 and |alpha| = 1, cm^3/s (opacity.ff-effective-frequency).
    pub fn collision_rate(&self, nu: f64, t: f64) -> [f64; 2] {
        assert!((T_LO..T_HI).contains(&t), "IonisedMicro: T = {t} K outside [{T_LO}, {T_HI}]");
        let k = nu.to_bits();
        let found = self.lines.read().unwrap().get(&k).cloned();
        let line = found.unwrap_or_else(|| self.lines.write().unwrap().entry(k).or_default().clone());
        let y = ((self.t_unit / t).ln() - z_edge(0)) / WIDTH;
        assert!((0.0..Z_PANELS as f64).contains(&y), "IonisedMicro: T = {t} K at B = {:e} G is outside the table", self.b);
        let i = y as usize;
        let p = line.panels[i].get_or_init(|| fit(z_edge(i), |x| self.ln_rate(nu, self.t_unit * (-x).exp())));
        horner(p, 2.0 * (y - i as f64) - 1.0).map(f64::exp)
    }
}

impl Medium for IonisedMicro {
    fn label(&self) -> String {
        format!(
            "ns-micro: fully ionised H, {}, ideal gas, B = {:.4e} G, vacuum {}",
            if self.table.rates == Rates::FixedIonBorn { "VERIFICATION ONLY fixed-ion Born free-free" } else if self.b == 0.0 { "exact non-relativistic Gaunt factor" } else { "exact magnetic free-free x zero-field non-Born ratio" },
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

#[cfg(test)]
mod tests {
    use super::*;
    /// Same numbers as ns-micro where both hold; beyond, continuous across the point where ns-micro loses the
    /// proton harmonics.
    #[test]
    fn cold_logarithms_continue_ns_micro() {
        let r = ME / MP;
        let mut worst = 0.0f64;
        for w in [1e-5, 0.3 * r, 0.9 * r, 1.0001 * r, 2.5 * r, 4.0 * r + 1e-5, 0.0173, 0.3] {
            for z in [7e5, 1.1e6, 2.4e6] {
                let (a, b) = (coulomb_logs_cold(w * z, z), coulomb_logs(w * z, z));
                worst = worst.max((a.0 / b.0 - 1.0).abs()).max((a.1 / b.1 - 1.0).abs());
            }
            // far from a harmonic Lambda sqrt(zeta) approaches a constant; second difference in ln zeta around 2.6e6
            let l = [2.2e6f64, 2.6e6, 2.6e6 * 2.6 / 2.2].map(|z| (coulomb_logs_cold(w * z, z).1 * z.sqrt()).ln());
            let d = l[0] - 2.0 * l[1] + l[2];
            assert!(d.abs() < 2e-3, "omega/omega_ce {w:e}: ln Lambda_1 bends by {d:.1e} (tol 2e-3)");
        }
        println!("cold limit against ns-micro at zeta_e 7e5 .. 2.4e6: worst relative difference {worst:.1e} (tol 1e-10)");
        assert!(worst < 1e-10);
    }
}
