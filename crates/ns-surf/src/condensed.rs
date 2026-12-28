//! Reflection and emission of a smooth condensed magnetised surface under
//! vacuum (`pipeline.surface-radiance-condensed`), from the cold-plasma
//! dielectric tensor (rt.cond-dielectric-tensor-condensed) and the full
//! Maxwell boundary problem. No published fit enters.
//!
//! Frame of the kernel: incidence plane xz, vacuum z > 0, matter z < 0, fields
//! ~ exp[i(k.x - omega t)], n = ck/omega. The outgoing photon is (s, 0, c),
//! the incoming one (s, 0, -c). Polarisation basis: s = y, p_in = (c, 0, s),
//! p_out = (c, 0, -s). r[a][b]: a outgoing, b incoming.

use crate::Stokes;
use crate::consts::*;
use crate::cplx::*;

/// Ion response: the explicit ensemble axis (rt.cond-approx-free-ions,
/// rt.cond-approx-fixed-ions).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Ions {
    Free,
    Fixed,
}

/// Dielectric tensor in field-aligned axes: circular eigenvalues eps +- g and
/// the longitudinal element (rt.cond-dielectric-tensor-condensed).
#[derive(Clone, Copy, Debug)]
pub struct Dielectric {
    pub plus: C,
    pub minus: C,
    pub par: C,
}

/// State of the condensed layer. Frequencies in rad/s.
#[derive(Clone, Copy, Debug)]
pub struct CondensedSurface {
    pub omega_ce: f64,
    pub omega_ci: f64,
    pub omega_pe: f64,
    pub nu_par: f64,
    pub nu_perp: f64,
    pub ions: Ions,
}

/// Condensed-surface density rho_s = 8.9e3 eta A Z^-0.6 B13^1.2 g/cm^3
/// (rt.cond-surface-density): the ion-sphere scaling with an explicit
/// uncertainty factor `eta_rho`. The factor is an ensemble parameter.
pub fn surface_density(b: f64, z: f64, a: f64, eta_rho: f64) -> f64 {
    assert!(b > 0.0 && z >= 1.0 && a >= 1.0 && eta_rho > 0.0, "surface_density: B = {b}, Z = {z}, A = {a}, eta = {eta_rho}");
    ion_sphere_density(b, z, a) * eta_rho
}

/// Uniform-electron-gas ion-sphere (Salpeter) zero-pressure density in a
/// strongly quantising field, computed rather than quoted: minimise
/// E/N_e = (pi^4/ ... ) kinetic + Coulomb of a uniformly charged ion sphere.
///
/// Ground Landau level: n_e = 2 p_F /(h 2 pi l^2) with l^2 = hbar c/(eB);
/// kinetic energy per electron p_F^2/(6 m_e); Coulomb energy per ion
/// -(9/10) Z^2 e^2 / a_i with (4 pi/3) a_i^3 = Z / n_e.
/// dE/dn = 0: p_F^2/(3 m_e) = (3/10) Z e^2 / a_i.
pub fn ion_sphere_density(b: f64, z: f64, a: f64) -> f64 {
    let l2 = HBAR * C_LIGHT / (e_esu() * b);
    // p_F = K n_e, K = pi h l^2 = 2 pi^2 hbar l^2; a_i = (3 Z / 4 pi n_e)^(1/3)
    let k = 2.0 * std::f64::consts::PI.powi(2) * HBAR * l2;
    // K^2 n^2 / (3 m) = (3/10) Z e^2 (4 pi n / 3 Z)^(1/3)
    let rhs = 0.3 * z * E2 * (4.0 * std::f64::consts::PI / (3.0 * z)).cbrt();
    let n_e = (rhs * 3.0 * M_E / (k * k)).powf(3.0 / 5.0);
    n_e / z * a * M_U
}

impl CondensedSurface {
    /// Material state from field, composition, density and damping rates.
    pub fn new(b: f64, z: f64, a: f64, rho: f64, nu_par: f64, nu_perp: f64, ions: Ions) -> Self {
        assert!(b > 0.0 && rho > 0.0, "CondensedSurface: B = {b}, rho = {rho}");
        assert!(nu_par > 0.0 && nu_perp > 0.0, "CondensedSurface: damping must be positive, got {nu_par}, {nu_perp}");
        let n_e = z * rho / (a * M_U);
        CondensedSurface {
            omega_ce: omega_ce(b),
            omega_ci: omega_ce(b) * z * M_E / (a * M_U),
            omega_pe: (4.0 * std::f64::consts::PI * n_e * E2 / M_E).sqrt(),
            nu_par,
            nu_perp,
            ions,
        }
    }

    pub fn dielectric(&self, nu: f64) -> Dielectric {
        assert!(nu > 0.0 && nu.is_finite(), "dielectric: nu = {nu}");
        let w = 2.0 * std::f64::consts::PI * nu;
        let wp2 = self.omega_pe * self.omega_pe;
        let (we, wi) = (self.omega_ce, self.omega_ci);
        let circ = |sign: f64| {
            let d = match self.ions {
                Ions::Free => c((w + sign * we) * (w - sign * wi), w * self.nu_perp),
                Ions::Fixed => c(w * (w + sign * we), w * self.nu_perp),
            };
            ONE - d.inv().scale(wp2)
        };
        Dielectric {
            plus: circ(1.0),
            minus: circ(-1.0),
            par: ONE - c(w * w, w * self.nu_par).inv().scale(wp2),
        }
    }

    /// Complex reflection matrix r[out][in] in the (s, p) basis for the photon
    /// leaving at cosine `mu` and azimuth `phi_k` from the (B, n) plane, with B
    /// at `theta_bn` from the outward normal.
    pub fn reflect(&self, nu: f64, mu: f64, theta_bn: f64, phi_k: f64) -> M2 {
        reflect_tensor(&self.dielectric(nu), mu, field_in_wave_frame(theta_bn, phi_k))
    }

    /// Emitted Stokes radiance of matter at temperature `t`.
    pub fn emission(&self, nu: f64, t: f64, mu: f64, theta_bn: f64, phi_k: f64) -> Stokes {
        emissivity_stokes(&self.reflect(nu, mu, theta_bn, phi_k)).scale(planck_nu(nu, t))
    }
}

/// Intensity reflectivities between the linear vacuum modes, `R[j][j']` =
/// incident j' to reflected j, order [X, O]: X has its electric vector along
/// k x B, O lies in the k-B plane. The reflected ray is (mu, phi_k), the
/// incident one its specular partner (-mu, phi_k). This is the lower boundary
/// of a hydrogen layer; the emissivity of mode j is 1 - sum_j' R[j][j'].
///
/// With r in the (s, p) basis and e_j the mode vectors of either ray,
/// R[j][j'] = |e_j^T r e_j'|^2: the modes far below the cyclotron line are
/// linear, so no phase enters.
pub fn mode_reflectivity(r: &M2, mu: f64, theta_bn: f64, phi_k: f64) -> [[f64; 2]; 2] {
    let b = field_in_wave_frame(theta_bn, phi_k);
    let s = (1.0 - mu * mu).max(0.0).sqrt();
    // (s, p) components of the unit X vector, from the projection of B
    let x_mode = |p: [f64; 3]| {
        let (bs, bp) = (b[1], b[0] * p[0] + b[1] * p[1] + b[2] * p[2]);
        let n = bs.hypot(bp);
        // k parallel to B: the modes are degenerate and any basis is a basis
        if n < 1e-14 { [1.0, 0.0] } else { [bp / n, -bs / n] }
    };
    let (out, inc) = (x_mode([mu, 0.0, -s]), x_mode([mu, 0.0, s]));
    let e = |x: [f64; 2], j: usize| if j == 0 { x } else { [-x[1], x[0]] };
    let mut m = [[0.0; 2]; 2];
    for (j, row) in m.iter_mut().enumerate() {
        for (jj, v) in row.iter_mut().enumerate() {
            let (a, b) = (e(out, j), e(inc, jj));
            let amp = (r[0][0].scale(b[0]) + r[0][1].scale(b[1])).scale(a[0]) + (r[1][0].scale(b[0]) + r[1][1].scale(b[1])).scale(a[1]);
            *v = amp.norm2();
        }
    }
    m
}

/// Field direction in the wave frame (x along the photon azimuth).
pub fn field_in_wave_frame(theta_bn: f64, phi_k: f64) -> [f64; 3] {
    let (st, ct) = theta_bn.sin_cos();
    let (sp, cp) = phi_k.sin_cos();
    [st * cp, -st * sp, ct]
}

/// Tangential fields (E_x, E_y, H_x, H_y) obey q f = M f with q = n_z.
///
/// The surface-frame tensor is eps = P + D b b^T with
/// P = eps_perp 1 - i g [b]_x and D = eps_par - eps_perp. Eliminating E_z needs
/// eps_ab - eps_az eps_zb / eps_zz, in which the D^2 terms cancel exactly;
/// they are removed here by algebra, because |D| reaches 1e8 in the optical and
/// the subtraction would swamp the damping that selects the modes.
fn maxwell_matrix(t: &Dielectric, b: [f64; 3], s: f64) -> M4 {
    let perp = (t.plus + t.minus).scale(0.5);
    let g = (t.plus - t.minus).scale(0.5);
    let dd = t.par - perp;
    let mig = c(g.im, -g.re); // -i g
    let cross = [[0.0, -b[2], b[1]], [b[2], 0.0, -b[0]], [-b[1], b[0], 0.0]];
    let p = |i: usize, j: usize| mig.scale(cross[i][j]) + if i == j { perp } else { ZERO };
    let e = |i: usize, j: usize| p(i, j) + dd.scale(b[i] * b[j]);
    let d = e(2, 2).inv();
    let bar = |i: usize, j: usize| {
        let quad = p(i, j) * p(2, 2) - p(i, 2) * p(2, j);
        let lin = p(i, j).scale(b[2] * b[2]) + p(2, 2).scale(b[i] * b[j])
            - p(i, 2).scale(b[2] * b[j])
            - p(2, j).scale(b[i] * b[2]);
        (quad + dd * lin) * d
    };
    [
        [-(e(2, 0) * d).scale(s), -(e(2, 1) * d).scale(s), ZERO, ONE - d.scale(s * s)],
        [ZERO, ZERO, -ONE, ZERO],
        [-bar(1, 0), c(s * s, 0.0) - bar(1, 1), ZERO, (e(1, 2) * d).scale(s)],
        [bar(0, 0), bar(0, 1), ZERO, -(e(0, 2) * d).scale(s)],
    ]
}

/// Solve the boundary problem for an arbitrary passive gyrotropic half-space.
pub fn reflect_tensor(d: &Dielectric, mu: f64, b: [f64; 3]) -> M2 {
    assert!(mu > 0.0 && mu <= 1.0, "reflect: mu = {mu} outside (0, 1]");
    assert!(
        d.plus.im > 0.0 && d.minus.im > 0.0 && d.par.im > 0.0,
        "reflect: dielectric tensor is not dissipative: {d:?}"
    );
    let s = (1.0 - mu * mu).max(0.0).sqrt();
    let m = maxwell_matrix(d, b, s);
    // Fields decay into z < 0: Im q < 0.
    let (w, _q) = invariant_pair(&m, |q, _, _| q.im < 0.0);
    // W_i a + W_r r a = W_t t a, with rows (E_x, E_y, H_x, H_y), columns (s, p).
    let co = c(mu, 0.0);
    let mut lhs = [[ZERO; 4]; 4];
    lhs[0] = [ZERO, co, -w[0][0], -w[0][1]];
    lhs[1] = [ONE, ZERO, -w[1][0], -w[1][1]];
    lhs[2] = [-co, ZERO, -w[2][0], -w[2][1]];
    lhs[3] = [ZERO, ONE, -w[3][0], -w[3][1]];
    let rhs = [[ZERO, -co], [-ONE, ZERO], [-co, ZERO], [ZERO, ONE]];
    let x = solve4x2(&lhs, &rhs);
    [x[0], x[1]]
}

/// Kirchhoff: emitted coherency (1 - r r^+)/2 per unit B_nu
/// (rt.cond-kirchhoff-law), as dimensionless Stokes parameters. Row sums, not
/// column sums. I = Css + Cpp, Q = Css - Cpp, U = 2 Re Csp, V = -2 Im Csp.
pub fn emissivity_stokes(r: &M2) -> Stokes {
    let css = 0.5 * (1.0 - r[0][0].norm2() - r[0][1].norm2());
    let cpp = 0.5 * (1.0 - r[1][0].norm2() - r[1][1].norm2());
    let csp = -(r[0][0] * r[1][0].conj() + r[0][1] * r[1][1].conj()).scale(0.5);
    Stokes { i: css + cpp, q: css - cpp, u: 2.0 * csp.re, v: -2.0 * csp.im }
}
