//! The compiled frame: certified maps plus constant matrices, and the pixel
//! kernel. See DERIVATION.md, "The pixel kernel".
//!
//! Per pixel the static-frame sight vector `K` and energy `E` are linear in the
//! pixel (one Lorentz projection). All transcendental content sits in two maps:
//! star pixels need `cos psi`, `sin psi / sin xi` and the delay as functions of
//! `w = cos alpha`; sky pixels need `cos Phi`, `sin Phi / sin xi` as functions
//! of `Y = 1 - cos xi`. The rest is algebra.
use crate::bound::{self, MapParams, PieceBound};
use crate::camera::{Camera, Projection};
use crate::exact::{self, C_CGS, Ends};
use crate::maps::{Fitter, LogMap, DEG, next_down};
use crate::real::Dd;
use crate::simd::{Portable, Vector};
use crate::vec3::*;
use std::sync::LazyLock;

pub const RUN: usize = 64;
const _: () = assert!(RUN % 8 == 0);

/// Truncation target of the certified maps (unit-vector error).
pub const TRUNCATION_TARGET: f64 = 1e-14;

static FITTER: LazyLock<Fitter> = LazyLock::new(Fitter::new);
/// `atan(sqrt z)/sqrt z` on `[0, tan^2(pi/8)]`, degree 11, highest first.
static ATAN: LazyLock<[f64; ATAN_N]> = LazyLock::new(atan_coefficients);
const ATAN_N: usize = 12;

/// Results of one run of pixels, structure of arrays. See API.md.
#[repr(C, align(64))]
#[derive(Clone, Debug)]
pub struct Run {
    pub hit: [u64; RUN],
    pub dir: [[f64; RUN]; 3],
    pub g: [f64; RUN],
    pub colat: [f64; RUN],
    pub lon: [f64; RUN],
    pub cos_em: [f64; RUN],
    pub k_body: [[f64; RUN]; 3],
    pub delay: [f64; RUN],
    pub pol: [[f64; RUN]; 2],
    pub len: usize,
    pub hits: usize,
}
impl Default for Run {
    fn default() -> Self {
        Run::new()
    }
}
impl Run {
    pub fn new() -> Run {
        Run {
            hit: [0; RUN],
            dir: [[0.0; RUN]; 3],
            g: [0.0; RUN],
            colat: [0.0; RUN],
            lon: [0.0; RUN],
            cos_em: [0.0; RUN],
            k_body: [[0.0; RUN]; 3],
            delay: [0.0; RUN],
            pol: [[0.0; RUN]; 2],
            len: 0,
            hits: 0,
        }
    }
}

/// Constants of the kernel, all `f64`.
pub(crate) struct Consts {
    /// local axes (inward, phi_hat, normal): linear forms of `(n_r, n_u, n_f, |n|)`
    pub k: [[f64; 4]; 3],
    pub e: [f64; 4],
    /// `cos^2 alpha = w2[0] + w2[1] q`, `q = cos^2 xi` when `near`, else `sin^2 xi`
    pub w2: [f64; 2],
    pub near: bool,
    /// `nu_cam/nu_inf = |n| / (E sqrt(1 - v_c))`
    pub irt_fc: f64,
    /// sky axes: r_hat, phi_hat, normal in W
    pub sky: [V3; 3],
    /// body axes at the reference emission time: components of r_hat, phi_hat, normal
    pub body: [V3; 3],
    /// `l = r_cam x p / R`, on (phi_hat, normal): l = lk (K_n phi_hat - K_phi n_hat)
    pub lk: f64,
    /// `E_R = er E` static energy at the surface
    pub er: f64,
    /// `s = omega R / (c sqrt(1 - x_g))`, so `beta_s = s sin(theta)`
    pub s: f64,
    /// phase per unit of map delay (omega r_g / c)
    pub phase: f64,
    pub delay0: f64,
    pub delay1: f64,
    /// camera legs on (phi_hat, normal)
    pub legs: [[f64; 2]; 3],
    pub u_star0: f64,
    pub u_star_max: f64,
    pub y_sky0: f64,
    pub u_sky_max: f64,
    /// pixel to `n`: scale and centre
    pub invf: f64,
    pub cx: f64,
    pub cy: f64,
    pub fast_spin: bool,
    pub equidistant: bool,
}

pub struct Frame {
    pub(crate) cam: Camera,
    pub(crate) star: crate::star::Star,
    pub(crate) ends: Ends<f64>,
    pub(crate) par: MapParams,
    pub(crate) star_map: LogMap<3>,
    pub(crate) sky_map: LogMap<2>,
    pub(crate) c: Consts,
    /// azimuth swept by the sight line along the limb
    pub(crate) phi_limb: f64,
    /// `1 + cos xi` at the limb
    pub(crate) y_span: f64,
    /// angle of the limb from the outward radial
    pub(crate) a_limb: f64,
    avx: bool,
}

/// `(cos psi, sin psi/sin xi, delay)` at `w = cos alpha`; delay in `r_g/c`
/// relative to the radial ray.
fn star_functions(e: &Ends<f64>, kappa: f64, t0: f64, w: f64) -> [f64; 3] {
    let sa = ((1.0 - w) * (1.0 + w)).sqrt();
    if sa < 1e-9 {
        // radial limit: psi = beta dv, sin psi/sin xi = dv/x_c
        return [1.0, e.dv / Ends::rtq(e.vc), 0.0];
    }
    let (s, c) = exact::psi(e, sa, w).sin_cos();
    [c, s / (kappa * sa), exact::light_time_rg(e, sa, w) - t0]
}

fn sky_functions(vc: f64, y: f64) -> [f64; 2] {
    let sx = (y * (2.0 - y)).sqrt();
    if sx < 1e-9 && y > 1.0 {
        // looking away from the star: Phi = beta v_c
        return [1.0, vc / Ends::rtq(vc)];
    }
    let (s, c) = exact::sweep(vc, sx, 1.0 - y).sin_cos();
    [c, s / sx]
}

/// Largest power of two not above `x`.
fn grade(x: f64) -> f64 {
    2f64.powi(x.log2().floor() as i32)
}

/// Smallest number of pieces per octave that meets the truncation target on
/// the pieces next to the singularity; [`Frame::certificate`] checks them all.
fn refine(lo: f64, hi: f64, what: &str, f: impl Fn(f64, f64) -> PieceBound) -> u32 {
    for m in 1..=8 {
        let cuts = LogMap::<1>::cuts(lo, hi, m);
        let near = cuts.len().min(2);
        if cuts[..near].iter().chain(&cuts[cuts.len() - 1..]).all(|&(a, b)| f(a, b).direction <= TRUNCATION_TARGET) {
            return m;
        }
    }
    panic!("{what} map on [{lo}, {hi}] cannot be certified to {TRUNCATION_TARGET:e}");
}

impl Frame {
    pub fn new(star: &crate::star::Star, cam: &Camera) -> Frame {
        let ev = &cam.ev;
        let rg = star.rg;
        let ends_dd = Ends::new(rg, star.radius, ev.r);
        let ends = ends_dd.map(|x| x.hi);
        let (vr, vc) = (ends.vr, ends.vc);
        let par = MapParams { x_r: Ends::rtq(vr), x_c: Ends::rtq(vc), delta2: ends_dd.one_minus_kappa2().hi };
        let kappa = par.x_c / par.x_r;
        let kappa2 = kappa * kappa;
        let near = kappa2 > 0.5;

        // star map in u = w + u0: pieces graded toward the nearest singularity,
        // the critical ray at w = -w_crit or the branch points of cos xi at
        // w = +-i delta/kappa (camera close to the surface)
        let u0 = grade((par.delta2.sqrt() / kappa).min(bound::w_crit(&par)).min(1.0));
        let star_piece = |a: f64, b: f64| bound::star_piece(&par, a - u0, b - u0, DEG, TRUNCATION_TARGET);
        let ms = refine(u0, 1.0 + u0, "star", star_piece);
        let t0 = exact::light_time_rg(&ends, 0.0, 1.0);
        let star_map =
            LogMap::<3>::compile(u0, 1.0 + u0, ms, &FITTER, |u| star_functions(&ends, kappa, t0, u - u0));

        // sky map in u = Y - Y_limb + g0, Y = 1 - cos xi, from the limb to the
        // antipode; the critical ray sits at u <= 0
        let (_, y_limb, gap) = bound::y_crit_limb(&par);
        let g0 = grade(gap);
        let y0 = y_limb - g0;
        let u_top = 2.0 - y0;
        let sky_piece = |a: f64, b: f64| bound::sky_piece(&par, a + y0, b + y0, DEG, TRUNCATION_TARGET);
        let mk = refine(g0, u_top, "sky", sky_piece);
        let sky_map = LogMap::<2>::compile(g0, u_top, mk, &FITTER, |u| sky_functions(vc, (u + y0).min(2.0)));

        let r_hat = ev.position;
        let normal = ev.normal;
        let phi_hat = cross(normal, r_hat);
        let m = cam.static_matrix();
        let form = |a: V3, s: f64| -> [f64; 4] { std::array::from_fn(|j| s * (a[0] * m[0][j] + a[1] * m[1][j] + a[2] * m[2][j])) };
        let unit_t = rg / C_CGS;
        let delay0 = t0 * unit_t;
        // body axes at the emission time of the radial ray
        let (sn, cs) = (star.omega * (ev.t - delay0)).sin_cos();
        let q = cross(star.axis, star.meridian);
        let bx = combine(cs, star.meridian, sn, q, 0.0, q);
        let by = combine(-sn, star.meridian, cs, q, 0.0, q);
        let basis = [r_hat, phi_hat, normal];
        let s = star.omega * star.radius / C_CGS / (1.0 - vr).sqrt();
        let (invf, equidistant) = match cam.projection {
            Projection::Pinhole { f_px } => (1.0 / f_px, false),
            Projection::Equidistant { f_px } => (1.0 / f_px, true),
        };
        // slow rotation: the series of sqrt(1-q), sin, cos below are exact to rounding
        // the delay grows with alpha (dT = beta dpsi), so the grazing ray has the most
        let span = exact::light_time_rg(&ends, 1.0, 0.0) - t0;
        assert!(
            (star.omega * unit_t).abs() * span < 0.8,
            "the star turns by {} rad during the light-time spread of its disc", (star.omega * unit_t).abs() * span
        );
        let fast_spin = s.abs() > 5e-3 || (star.omega * unit_t).abs() * span > 5e-3;
        let c = Consts {
            k: [form(r_hat, -1.0), form(phi_hat, 1.0), form(normal, 1.0)],
            e: m[3],
            w2: if near { [-par.delta2 / kappa2, 1.0 / kappa2] } else { [1.0, -1.0 / kappa2] },
            near,
            irt_fc: 1.0 / (1.0 - vc).sqrt(),
            sky: basis,
            body: basis.map(|b| [dot(b, bx), dot(b, by), dot(b, star.axis)]),
            lk: ev.r / star.radius,
            er: ((1.0 - vc) / (1.0 - vr)).sqrt(),
            s,
            phase: star.omega * unit_t,
            delay0,
            delay1: unit_t,
            legs: cam.legs.map(|l| {
                // spatial static components of the leg b(l) on phi_hat, normal
                let u = scale(ev.velocity, ev.gamma);
                let b = add(l, scale(u, dot(l, u) / (1.0 + ev.gamma)));
                [dot(b, phi_hat), dot(b, normal)]
            }),
            u_star0: u0,
            u_star_max: next_down(1.0 + u0),
            y_sky0: y0,
            u_sky_max: next_down(u_top),
            invf,
            cx: cam.cx,
            cy: cam.cy,
            fast_spin,
            equidistant,
        };
        #[cfg(target_arch = "x86_64")]
        let avx = is_x86_feature_detected!("avx2") && is_x86_feature_detected!("fma");
        #[cfg(not(target_arch = "x86_64"))]
        let avx = false;
        let cos_limb = par.delta2.sqrt();
        let phi_limb = exact::sweep(vc, kappa, cos_limb);
        Frame { cam: *cam, star: *star, ends, par, star_map, sky_map, c, phi_limb, y_span: 1.0 + cos_limb, a_limb: kappa.atan2(-cos_limb), avx }
    }

    /// Force the portable kernel (tests).
    #[doc(hidden)]
    pub fn portable(mut self) -> Frame {
        self.avx = false;
        self
    }
    pub fn camera(&self) -> &Camera {
        &self.cam
    }
    pub fn star(&self) -> &crate::star::Star {
        &self.star
    }
    /// Number of polynomial pieces `(star, sky)`.
    pub fn pieces(&self) -> (usize, usize) {
        (self.star_map.len(), self.sky_map.len())
    }

    /// Trace `len` pixels of row `j` from column `i0`, at pixel centres.
    pub fn trace_run(&self, i0: u32, j: u32, len: usize, out: &mut Run) {
        assert!(
            len <= RUN && i0 as usize + len <= self.cam.width as usize && j < self.cam.height,
            "run of {len} pixels at column {i0}, row {j} leaves the {}x{} image", self.cam.width, self.cam.height
        );
        let x0 = (i0 as f64 + 0.5 - self.c.cx) * self.c.invf;
        let y = (self.c.cy - (j as f64 + 0.5)) * self.c.invf;
        let src = RowSource { x0, dx: self.c.invf, y };
        self.dispatch(&src, len, out);
    }

    /// Trace arbitrary continuous pixel positions (at most RUN).
    pub fn trace_points(&self, xs: &[f64], ys: &[f64], out: &mut Run) {
        assert!(xs.len() == ys.len() && xs.len() <= RUN, "{} x and {} y positions, RUN = {RUN}", xs.len(), ys.len());
        let mut src = PointSource { x: [0.0; RUN], y: [0.0; RUN] };
        for (i, (x, y)) in xs.iter().zip(ys).enumerate() {
            assert!(x.is_finite() && y.is_finite(), "pixel position ({x}, {y})");
            src.x[i] = (x - self.c.cx) * self.c.invf;
            src.y[i] = (self.c.cy - y) * self.c.invf;
            assert!(
                !self.c.equidistant || src.x[i].hypot(src.y[i]) <= std::f64::consts::PI,
                "equidistant position ({x}, {y}) is beyond a field angle of pi"
            );
        }
        self.dispatch(&src, xs.len(), out);
    }

    /// Trace unit sight directions in camera axes (at most RUN).
    pub fn trace_sights(&self, n: &[V3], out: &mut Run) {
        assert!(n.len() <= RUN, "{} sight directions, RUN = {RUN}", n.len());
        let mut src = SightSource([[0.0; RUN]; 3]);
        for (i, v) in n.iter().enumerate() {
            assert!((norm(*v) - 1.0).abs() < 1e-12, "sight direction {v:?} is not a unit vector");
            for k in 0..3 {
                src.0[k][i] = v[k];
            }
        }
        self.dispatch(&src, n.len(), out);
    }

    #[inline(always)]
    fn dispatch<S: Source>(&self, src: &S, len: usize, out: &mut Run) {
        #[cfg(target_arch = "x86_64")]
        if self.avx {
            // SAFETY: self.avx is set only when avx2 and fma were detected.
            unsafe { self.run_avx(src, len, out) };
            return;
        }
        self.run_kernel::<Portable, S>(src, len, out);
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2,fma")]
    unsafe fn run_avx<S: Source>(&self, src: &S, len: usize, out: &mut Run) {
        self.run_kernel::<crate::simd::avx::Avx, S>(src, len, out);
    }

    #[inline(always)]
    fn run_kernel<V: Vector, S: Source>(&self, src: &S, len: usize, out: &mut Run) {
        match (self.c.equidistant, self.c.fast_spin) {
            (false, false) => self.kernel::<V, S, false, false>(src, len, out),
            (false, true) => self.kernel::<V, S, false, true>(src, len, out),
            (true, false) => self.kernel::<V, S, true, false>(src, len, out),
            (true, true) => self.kernel::<V, S, true, true>(src, len, out),
        }
    }

    #[inline(always)]
    fn kernel<V: Vector, S: Source, const EQUI: bool, const FAST: bool>(&self, src: &S, len: usize, out: &mut Run) {
        let c = &self.c;
        let s = V::splat;
        let one = s(1.0);
        let zero = s(0.0);
        out.len = len;
        out.hits = 0;
        let atan = &*ATAN;
        let mut at = 0;
        while at < len {
            // --- sight vector and static-frame momentum -------------------
            let mut n = [[zero; 2]; 4];
            let (mut kin, mut kp, mut kn, mut en) = ([zero; 2], [zero; 2], [zero; 2], [zero; 2]);
            let (mut inv_e, mut y, mut w2) = ([zero; 2], [zero; 2], [zero; 2]);
            let mut k2 = [zero; 2];
            let mut star = [zero; 2];
            for h in 0..2 {
                let [nx, ny, nf, nl] = src.sight::<V, EQUI>(at + 4 * h);
                let form = |m: &[f64; 4]| {
                    let a = nx.fma(s(m[0]), ny.mul(s(m[1])));
                    let a = nf.fma(s(m[2]), a);
                    nl.fma(s(m[3]), a)
                };
                kin[h] = form(&c.k[0]);
                kp[h] = form(&c.k[1]);
                kn[h] = form(&c.k[2]);
                en[h] = form(&c.e);
                k2[h] = kp[h].fma(kp[h], kn[h].mul(kn[h]));
                // one division gives 1/E and Y = 1 - cos xi without cancellation
                let kpos = kin[h].max(zero);
                let sum = en[h].add(kpos);
                let inv = one.div(en[h].mul(sum));
                inv_e[h] = inv.mul(sum);
                let y_in = k2[h].mul(inv);
                let y_out = en[h].sub(kin[h]).mul(inv_e[h]);
                let inward = kin[h].gt(zero);
                y[h] = y_in.select(inward, y_out);
                // cos^2 alpha = 1 - sin^2 xi/kappa^2 = (cos^2 xi - delta^2)/kappa^2:
                // the form that does not cancel for this camera
                let q = if c.near { kin[h].mul(kin[h]) } else { k2[h] };
                w2[h] = q.mul(inv_e[h]).mul(inv_e[h]).fma(s(c.w2[1]), s(c.w2[0]));
                star[h] = w2[h].ge(zero).and(inward);
                n[0][h] = nx;
                n[1][h] = ny;
                n[2][h] = nf;
                n[3][h] = nl;
            }
            let bits = star[0].bits() | star[1].bits() << 4;
            let live = if len - at >= 8 { 0xff } else { (1u32 << (len - at)) - 1 };
            out.hits += (bits & live).count_ones() as usize;

            // --- sky ------------------------------------------------------
            let mut sky = [[zero; 2]; 4];
            if bits & live != live {
                let lo = s(self.sky_map.lo);
                let u = [0, 1].map(|h: usize| y[h].sub(s(c.y_sky0)).max(lo).min(s(c.u_sky_max)));
                let [cc, ss] = self.sky_map.eval8(u);
                for h in 0..2 {
                    let se = ss[h].mul(inv_e[h]);
                    let (a, b) = (se.mul(kp[h]), se.mul(kn[h]));
                    for i in 0..3 {
                        sky[i][h] = cc[h].fma(s(c.sky[0][i]), a.fma(s(c.sky[1][i]), b.mul(s(c.sky[2][i]))));
                    }
                    sky[3][h] = n[3][h].mul(inv_e[h]).mul(s(c.irt_fc));
                }
            }

            // --- star -----------------------------------------------------
            if bits & live == 0 {
                for h in 0..2 {
                    let o = at + 4 * h;
                    for i in 0..3 {
                        put(&mut out.dir[i], o, sky[i][h]);
                        put(&mut out.k_body[i], o, zero);
                    }
                    put(&mut out.g, o, sky[3][h]);
                    for a in [&mut out.colat, &mut out.lon, &mut out.cos_em, &mut out.delay] {
                        put(a, o, zero);
                    }
                    put(&mut out.pol[0], o, zero);
                    put(&mut out.pol[1], o, zero);
                }
                out.hit[at..at + 8].fill(0);
                at += 8;
                continue;
            }
            let w = [0, 1].map(|h: usize| w2[h].max(zero).sqrt());
            let u = [0, 1].map(|h: usize| w[h].add(s(c.u_star0)).min(s(c.u_star_max)));
            let [cc, ss, tt] = self.star_map.eval8(u);
            for h in 0..2 {
                let o = at + 4 * h;
                let m = star[h];
                // emitting point, body axes at the reference phase
                let se = ss[h].mul(inv_e[h]);
                // a ray through the centre has no plane: use the camera orbit's
                let tiny = zero.ge(k2[h]);
                let kpp = s(1e-30).select(tiny, kp[h]);
                let knn = kn[h];
                let (a, b) = (se.mul(kpp), se.mul(knn));
                let lin = |i: usize, r: V, p: V, q: V| r.fma(s(c.body[0][i]), p.fma(s(c.body[1][i]), q.mul(s(c.body[2][i]))));
                let (x0, y0, z) = (lin(0, cc[h], a, b), lin(1, cc[h], a, b), lin(2, cc[h], a, b));
                // l = (r_cam x p)/R = lk (K_n phi_hat - K_phi normal), p = -K
                let (lp, ln) = (knn.mul(s(c.lk)), zero.sub(kpp.mul(s(c.lk))));
                let lin2 = |i: usize| lp.fma(s(c.body[1][i]), ln.mul(s(c.body[2][i])));
                let (lx0, ly0, lz) = (lin2(0), lin2(1), lin2(2));
                // rotate back by the phase between emission and reference
                let d = tt[h].mul(s(c.phase));
                let (sd, cd) = sin_cos_small::<V, FAST>(d);
                let rot = |x: V, y: V| (x.fma(cd, zero.sub(y.mul(sd))), y.fma(cd, x.mul(sd)));
                let (xb, yb) = rot(x0, y0);
                let (lx, ly) = rot(lx0, ly0);

                // frequency ratio and emission direction, co-rotating frame
                let e_r = en[h].mul(s(c.er));
                let big_g = lz.fnma(s(c.s), e_r); // E_em = gamma_s G
                let ig = one.div(big_g);
                let rho2 = xb.fma(xb, yb.mul(yb));
                let sq = c.s * c.s;
                let bs2 = rho2.mul(s(sq));
                let rt = if FAST {
                    one.sub(bs2).sqrt()
                } else {
                    // sqrt(1-q) = 1 - q/2 - q^2/8 - q^3/16 - 5 q^4/128..., q <= 2.5e-5
                    bs2.mul(bs2.fma(s(-0.0625), s(-0.125)).fma(bs2, s(-0.5))).add(one)
                };
                let g = n[3][h].mul(rt).mul(ig);
                let cem = e_r.mul(w[h]).mul(rt).mul(ig);
                // k' = p + phi_hat ((gamma-1) p_phi - gamma beta E_R), over E_em
                let f1 = if FAST {
                    s(sq).div(one.add(rt))
                } else {
                    // 1/(1 + sqrt(1-q)) = 1/2 + q/8 + ...; multiplied by s^2 <= 2.5e-5
                    bs2.fma(s(0.125), s(0.5)).mul(s(sq))
                };
                let es = e_r.mul(s(c.s));
                let f2 = lz.mul(f1).sub(es).mul(ig);
                // k'/E_em = [w E_R n + l x n] rt/G + (-y, x, 0) f2
                let rg = rt.mul(ig);
                let wn = e_r.mul(w[h]);
                let kx = wn.fma(xb, ly.mul(z).sub(lz.mul(yb))).mul(rg).sub(yb.mul(f2));
                let ky = wn.fma(yb, lz.mul(xb).sub(lx.mul(z))).mul(rg).add(xb.mul(f2));
                let kz = wn.fma(z, lx.mul(yb).sub(ly.mul(xb))).mul(rg);

                // polarisation: e_perp = ce L + se L x p (surface), carried to
                // the camera where L appears at angle zeta; chi = zeta - eta
                let l2 = k2[h].select(k2[h].gt(zero), s(1e-60)).mul(s(c.lk * c.lk));
                let ce = l2.sub(es.mul(lz));
                let sn = w[h].mul(es).mul(xb.fma(ly, zero.sub(yb.mul(lx))));
                let leg = |i: usize| lp.fma(s(c.legs[i][0]), ln.mul(s(c.legs[i][1])));
                let (l_r, l_u, l_f) = (leg(0), leg(1), leg(2));
                let nl2 = n[3][h].mul(n[3][h]);
                let ldn = l_r.fma(n[0][h], l_u.fma(n[1][h], l_f.mul(n[2][h])));
                let az = nl2.fma(l_r, zero.sub(n[0][h].mul(ldn)));
                let bz = n[3][h].mul(n[2][h].fma(l_u, zero.sub(n[1][h].mul(l_f))));
                let pa = az.fma(ce, bz.mul(sn));
                let pb = bz.fma(ce, zero.sub(az.mul(sn)));
                let (pa2, pb2) = (pa.mul(pa), pb.mul(pb));
                let pn = pa2.add(pb2);

                // colatitude and longitude; the three quotients share one division
                let (n1, d1, f_1) = atan_reduce(rho2.sqrt(), z);
                let (n2, d2, f_2) = atan_reduce(yb, xb);
                let d12 = d1.mul(d2);
                let inv = one.div(d12.mul(pn));
                let ip = inv.mul(d12);
                let id = inv.mul(pn);
                let colat = atan_finish(n1.mul(id.mul(d2)), f_1, atan);
                let lon = atan_finish(n2.mul(id.mul(d1)), f_2, atan);

                put(&mut out.dir[0], o, xb.select(m, sky[0][h]));
                put(&mut out.dir[1], o, yb.select(m, sky[1][h]));
                put(&mut out.dir[2], o, z.select(m, sky[2][h]));
                put(&mut out.g, o, g.select(m, sky[3][h]));
                put(&mut out.colat, o, colat.and(m));
                put(&mut out.lon, o, lon.and(m));
                put(&mut out.cos_em, o, cem.and(m));
                put(&mut out.k_body[0], o, kx.and(m));
                put(&mut out.k_body[1], o, ky.and(m));
                put(&mut out.k_body[2], o, kz.and(m));
                put(&mut out.delay, o, tt[h].fma(s(c.delay1), s(c.delay0)).and(m));
                put(&mut out.pol[0], o, pa2.sub(pb2).mul(ip).and(m));
                put(&mut out.pol[1], o, pa.mul(pb).mul(s(2.0)).mul(ip).and(m));
            }
            for i in 0..8 {
                out.hit[at + i] = if bits >> i & 1 == 1 { !0 } else { 0 };
            }
            at += 8;
        }
    }
}

/// Sight vectors `(right, up, forward, length)` of four pixels, any length.
trait Source {
    fn sight<V: Vector, const EQUI: bool>(&self, i: usize) -> [V; 4];
}
/// Image-plane position in focal lengths to sight vector.
#[inline(always)]
fn project<V: Vector, const EQUI: bool>(x: V, y: V) -> [V; 4] {
    let one = V::splat(1.0);
    let q = x.fma(x, y.mul(y));
    if EQUI {
        let (co, si) = cos_sinc_sqrt(q);
        [x.mul(si), y.mul(si), co, one]
    } else {
        [x, y, one, q.add(one).sqrt()]
    }
}
struct RowSource {
    x0: f64,
    dx: f64,
    y: f64,
}
impl Source for RowSource {
    #[inline(always)]
    fn sight<V: Vector, const EQUI: bool>(&self, i: usize) -> [V; 4] {
        let i = V::splat(i as f64).add(V::load(&[0.0, 1.0, 2.0, 3.0]));
        project::<V, EQUI>(i.fma(V::splat(self.dx), V::splat(self.x0)), V::splat(self.y))
    }
}
#[inline(always)]
fn get<V: Vector>(a: &[f64; RUN], i: usize) -> V {
    V::load(a[i..i + 4].try_into().unwrap())
}
struct PointSource {
    x: [f64; RUN],
    y: [f64; RUN],
}
impl Source for PointSource {
    #[inline(always)]
    fn sight<V: Vector, const EQUI: bool>(&self, i: usize) -> [V; 4] {
        project::<V, EQUI>(get(&self.x, i), get(&self.y, i))
    }
}
struct SightSource([[f64; RUN]; 3]);
impl Source for SightSource {
    #[inline(always)]
    fn sight<V: Vector, const EQUI: bool>(&self, i: usize) -> [V; 4] {
        [get(&self.0[0], i), get(&self.0[1], i), get(&self.0[2], i), V::splat(1.0)]
    }
}

#[inline(always)]
fn put<V: Vector>(a: &mut [f64; RUN], o: usize, v: V) {
    v.store((&mut a[o..o + 4]).try_into().unwrap());
}

/// `(sin d, cos d)`: Taylor, remainder below 1e-17 for |d| <= 5e-3 (slow) and
/// |d| <= 0.8 (fast).
#[inline(always)]
fn sin_cos_small<V: Vector, const FAST: bool>(d: V) -> (V, V) {
    let s = V::splat;
    let q = d.mul(d);
    let (mut a, mut b) = (s(1.0), s(1.0));
    let top = if FAST { 18 } else { 4 };
    let mut n = top;
    while n >= 2 {
        let nf = n as f64;
        b = b.fma(q.mul(s(-1.0 / (nf * (nf - 1.0)))), s(1.0));
        a = a.fma(q.mul(s(-1.0 / (nf * (nf + 1.0)))), s(1.0));
        n -= 2;
    }
    (a.mul(d), b)
}

/// `(cos sqrt q, sin(sqrt q)/sqrt q)` for `0 <= q <= pi^2`, Taylor to q^14.
#[inline(always)]
fn cos_sinc_sqrt<V: Vector>(q: V) -> (V, V) {
    let s = V::splat;
    let (mut a, mut b) = (s(1.0), s(1.0));
    let mut n = 28;
    while n >= 2 {
        let nf = n as f64;
        b = b.fma(q.mul(s(-1.0 / (nf * (nf - 1.0)))), s(1.0));
        a = a.fma(q.mul(s(-1.0 / (nf * (nf + 1.0)))), s(1.0));
        n -= 2;
    }
    (b, a)
}

const TAN_PI_8: f64 = 0.414_213_562_373_095_05;

struct AtanFlags<V> {
    big: V,
    swap: V,
    neg_x: V,
    sign: V,
}
/// `atan2(y, x)` reduced to `atan(num/den) + constants`, `|num/den| <= tan(pi/8)`.
#[inline(always)]
fn atan_reduce<V: Vector>(y: V, x: V) -> (V, V, AtanFlags<V>) {
    let s = V::splat;
    let sgn = s(-0.0);
    let (ax, ay) = (x.and_not(sgn), y.and_not(sgn));
    let swap = ay.gt(ax);
    // the pole of the body axes has no longitude: 1e-60 makes it 0
    let (mx, mn) = (ax.max(ay).max(s(1e-60)), ax.min(ay));
    let big = mn.gt(mx.mul(s(TAN_PI_8)));
    let num = mn.sub(mx.and(big));
    let den = mx.add(mn.and(big));
    (num, den, AtanFlags { big, swap, neg_x: x.and(sgn), sign: y.and(sgn) })
}
#[inline(always)]
fn atan_finish<V: Vector>(t: V, f: AtanFlags<V>, c: &[f64; ATAN_N]) -> V {
    let s = V::splat;
    let z = t.mul(t);
    let mut p = s(c[0]);
    for k in &c[1..] {
        p = p.fma(z, s(*k));
    }
    let a = t.fma(p, s(std::f64::consts::FRAC_PI_4).and(f.big));
    let a = s(std::f64::consts::FRAC_PI_2).sub(a).select(f.swap, a);
    let a = s(std::f64::consts::PI).sub(a).select(f.neg_x, a);
    a.xor(f.sign)
}

fn atan_coefficients() -> [f64; ATAN_N] {
    // interpolate atan(sqrt z)/sqrt z at Chebyshev points of [0, tan^2(pi/8)]
    // in double-double; DERIVATION.md bounds the error by 2.4e-15
    let top = TAN_PI_8 * TAN_PI_8;
    let n = ATAN_N;
    let x: Vec<Dd> = (0..n)
        .map(|j| Dd::new(0.5 * top * (1.0 + (std::f64::consts::PI * (j as f64 + 0.5) / n as f64).cos())))
        .collect();
    use crate::real::Real;
    // divided differences, then expansion to monomials
    let mut d: Vec<Dd> = x.iter().map(|&z| z.sqrt().atan2(Dd::new(1.0)) / z.sqrt()).collect();
    for k in 1..n {
        for j in (k..n).rev() {
            d[j] = (d[j] - d[j - 1]) / (x[j] - x[j - k]);
        }
    }
    let mut p = vec![Dd::new(0.0); n];
    for k in (0..n).rev() {
        for i in (0..n).rev() {
            let lower = if i > 0 { p[i - 1] } else { Dd::new(0.0) };
            p[i] = lower - p[i] * x[k];
        }
        p[0] = p[0] + d[k];
    }
    std::array::from_fn(|i| p[n - 1 - i].hi)
}
