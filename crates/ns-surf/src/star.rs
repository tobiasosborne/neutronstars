//! The star: geometry, field map, temperature map, and the disc integral that
//! turns local radiance into the flux at Earth
//! (`pipeline.surface-maps-field`, `pipeline.earth-photometry`).

use crate::consts::*;
use crate::lens::{Lens, dipole_a, dipole_field};
use crate::quad::gauss_on;

/// Spacetime of the star. `x_g = r_g / R`.
#[derive(Clone, Copy, Debug)]
pub struct Body {
    pub mass_g: f64,
    pub radius_cm: f64,
    pub x_g: f64,
    /// 1 + z_g
    pub one_plus_z: f64,
    /// surface gravity, cm s^-2
    pub g_s: f64,
}

impl Body {
    pub fn new(mass_g: f64, radius_cm: f64) -> Body {
        assert!(mass_g > 0.0 && radius_cm > 0.0, "Body: M = {mass_g}, R = {radius_cm}");
        let gm = G_NEWTON * mass_g;
        let x_g = 2.0 * gm / (C_LIGHT * C_LIGHT * radius_cm);
        assert!(x_g < 0.66, "Body: compactness r_g/R = {x_g} is not below 0.66 (photon sphere)");
        let one_plus_z = 1.0 / (1.0 - x_g).sqrt();
        Body { mass_g, radius_cm, x_g, one_plus_z, g_s: gm * one_plus_z / (radius_cm * radius_cm) }
    }
    /// From the apparent radius and redshift, the parameters the data see.
    pub fn from_apparent(r_inf_cm: f64, one_plus_z: f64) -> Body {
        assert!(one_plus_z > 1.0, "Body: 1+z = {one_plus_z}");
        let r = r_inf_cm / one_plus_z;
        let x_g = 1.0 - one_plus_z.powi(-2);
        Body::new(0.5 * x_g * C_LIGHT * C_LIGHT * r / G_NEWTON, r)
    }
    pub fn r_inf(&self) -> f64 {
        self.radius_cm * self.one_plus_z
    }
}

/// One quadrature node of the visible surface for a pole at angle zeta from
/// the line of sight. Weights sum to the flux of unit surface intensity.
#[derive(Clone, Copy, Debug)]
pub struct DiscNode {
    /// local emission cosine
    pub mu: f64,
    /// cosine of the magnetic colatitude
    pub cos_tb: f64,
    /// field-normal angle and photon azimuth from the (B, n) plane
    pub theta_bn: f64,
    pub phi_k: f64,
    /// |B| / B_pole
    pub b_rel: f64,
    /// weight, in units of (R_inf / d)^2; sums to pi
    pub w: f64,
}

/// Visible surface seen by a distant observer whose direction makes the angle
/// zeta with the magnetic axis. In image coordinates b db = R^2/(1-u) mu dmu,
/// so F_nu = (R_inf/d)^2 int mu dmu dphi g^3 I_{nu/g}: no Jacobian is lost.
///
/// The configuration is symmetric under reflection in the plane of the line of
/// sight and the magnetic axis, so only half the azimuths are visited. That
/// reflection maps phi_k -> -phi_k, under which I and Q are even.
pub fn disc_nodes(lens: &Lens, a_dip: f64, cos_zeta: f64, n_mu: usize, n_phi: usize) -> Vec<DiscNode> {
    let cz = cos_zeta;
    assert!((-1.0..=1.0).contains(&cz), "disc_nodes: cos zeta = {cz}");
    let sz = (1.0 - cz * cz).sqrt();
    let mut out = Vec::with_capacity(n_mu * n_phi);
    let dphi = std::f64::consts::PI / n_phi as f64;
    for (mu, wm) in gauss_on(n_mu, 0.0, 1.0) {
        let (sp, cp) = lens.psi(mu).sin_cos();
        for j in 0..n_phi {
            let (sf, cf) = (dphi * (j as f64 + 0.5)).sin_cos();
            // z = line of sight; magnetic axis m = (sz, 0, cz); point n.
            let n = [sp * cf, sp * sf, cp];
            let cos_tb = (n[0] * sz + n[2] * cz).clamp(-1.0, 1.0);
            let (b_rel, theta_bn) = dipole_field(1.0, a_dip, cos_tb);
            // Tangential field points along theta-hat, away from the pole.
            let sin_tb = (1.0 - cos_tb * cos_tb).sqrt();
            // The photon's tangential direction is (z - n cos psi)/sin psi: in
            // the plane of n and the line of sight, towards the observer.
            let phi_k = if sin_tb < 1e-12 || sp < 1e-12 {
                0.0
            } else {
                let ek = [-n[0] * cp / sp, -n[1] * cp / sp, (1.0 - n[2] * cp) / sp];
                let et = [
                    (n[0] * cos_tb - sz) / sin_tb,
                    n[1] * cos_tb / sin_tb,
                    (n[2] * cos_tb - cz) / sin_tb,
                ];
                let cosf = ek[0] * et[0] + ek[1] * et[1] + ek[2] * et[2];
                // sin from n . (et x ek)
                let cr = [
                    et[1] * ek[2] - et[2] * ek[1],
                    et[2] * ek[0] - et[0] * ek[2],
                    et[0] * ek[1] - et[1] * ek[0],
                ];
                (n[0] * cr[0] + n[1] * cr[1] + n[2] * cr[2]).atan2(cosf)
            };
            out.push(DiscNode { mu, cos_tb, theta_bn, phi_k, b_rel, w: 2.0 * dphi * mu * wm });
        }
    }
    out
}

/// The part of the disc quadrature that does not depend on the pole direction:
/// lensing at the mu nodes and the azimuth nodes.
#[derive(Clone, Debug)]
pub struct DiscRule {
    /// (mu, w_mu, sin psi, cos psi)
    ring: Vec<(f64, f64, f64, f64)>,
    cos_phi: Vec<f64>,
}

impl DiscRule {
    pub fn new(lens: &Lens, n_mu: usize, n_phi: usize) -> DiscRule {
        let dphi = std::f64::consts::PI / n_phi as f64;
        DiscRule {
            ring: gauss_on(n_mu, 0.0, 1.0)
                .into_iter()
                .map(|(mu, w)| {
                    let (s, c) = lens.psi(mu).sin_cos();
                    (mu, 2.0 * dphi * mu * w, s, c)
                })
                .collect(),
            cos_phi: (0..n_phi).map(|j| (dphi * (j as f64 + 0.5)).cos()).collect(),
        }
    }
    /// Visit (weight, cos theta_B) of every node: all an isotropic emitter needs.
    #[inline]
    pub fn colatitudes(&self, cz: f64, mut f: impl FnMut(f64, f64)) {
        let sz = (1.0 - cz * cz).sqrt();
        for &(_, w, sp, cp) in &self.ring {
            for cf in &self.cos_phi {
                f(w, (sp * cf * sz + cp * cz).clamp(-1.0, 1.0));
            }
        }
    }
}

/// Geometry of a star with its dipole.
#[derive(Clone, Debug)]
pub struct Geometry {
    pub body: Body,
    pub lens: Lens,
    pub a_dip: f64,
}

impl Geometry {
    pub fn new(body: Body) -> Geometry {
        Geometry { body, lens: Lens::new(body.x_g), a_dip: dipole_a(body.x_g) }
    }
    pub fn disc(&self, cos_zeta: f64, n_mu: usize, n_phi: usize) -> Vec<DiscNode> {
        disc_nodes(&self.lens, self.a_dip, cos_zeta, n_mu, n_phi)
    }
}

/// cos of the angle between the line of sight and the magnetic axis
/// (surface.field-colatitude-from-geometry, sub-observer point).
pub fn cos_zeta(inclination: f64, obliquity: f64, phi_rot: f64) -> f64 {
    let (si, ci) = inclination.sin_cos();
    let (sa, ca) = obliquity.sin_cos();
    (ci * ca + si * sa * phi_rot.cos()).clamp(-1.0, 1.0)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn uniform_blackbody_star_gives_the_textbook_redshifted_flux() {
        let body = Body::new(1.4 * GM_SUN / G_NEWTON, 1.3e6);
        let g = Geometry::new(body);
        let (t, d, nu) = (8.0e5, 123.0 * PARSEC, kev_to_hz(0.3));
        let gz = 1.0 / body.one_plus_z;
        let mut worst: f64 = 0.0;
        for cz in [-0.7, 0.0, 0.31, 1.0] {
            let f: f64 = g.disc(cz, 12, 12).iter().map(|n| n.w * gz.powi(3) * planck_nu(nu / gz, t)).sum::<f64>()
                * (body.r_inf() / d).powi(2);
            let want = std::f64::consts::PI * (body.r_inf() / d).powi(2) * planck_nu(nu, t * gz);
            println!("uniform blackbody, cos zeta {cz}: expected pi (R_inf/d)^2 B_nu(T_inf) = {want:.12e} computed {f:.12e} rel err {:.1e} tol 1e-13", f / want - 1.0);
            worst = worst.max((f / want - 1.0).abs());
        }
        assert!(worst < 1e-13);
    }

    #[test]
    fn redshift_and_gravity_are_consistent() {
        // Ho 2007: g = (1+z) GM/R^2 is 1.1e14 for 1.4 Msun, 14 km, z = 0.2
        let b = Body::new(1.4 * GM_SUN / G_NEWTON, 1.4e6);
        println!("g_s: expected 1.1e14 [Ho 2007 sect. 3] computed {:.4e}; 1+z = {:.4}", b.g_s, b.one_plus_z);
        assert!((b.g_s / 1.1e14 - 1.0).abs() < 0.05);
        let c = Body::from_apparent(b.r_inf(), b.one_plus_z);
        assert!((c.mass_g / b.mass_g - 1.0).abs() < 1e-12 && (c.radius_cm / b.radius_cm - 1.0).abs() < 1e-12);
    }

    #[test]
    fn photon_azimuth_matches_the_vector_definition_in_flat_space() {
        // In flat space k = z everywhere. cos(k, B) must equal
        // cos(theta) cos(theta_Bn) + sin(theta) sin(theta_Bn) cos(phi_k).
        let l = Lens::new(0.0);
        let cz: f64 = 0.4;
        let sz = (1.0 - cz * cz).sqrt();
        for n in disc_nodes(&l, 0.5, cz, 9, 11) {
            // dipole field direction from the vector formula 3 (m.n) n - m
            let s = (1.0 - n.mu * n.mu).sqrt();
            let want = {
                let mn = n.cos_tb;
                let bz = 3.0 * mn * n.mu - cz;
                let norm = (1.0 + 3.0 * mn * mn).sqrt();
                bz / norm
            };
            let got = n.mu * n.theta_bn.cos() + s * n.theta_bn.sin() * n.phi_k.cos();
            assert!((got - want).abs() < 1e-12, "k.B {got} vs {want} at {n:?}");
        }
        let _ = sz;
    }

    #[test]
    fn beloborodov_visible_fraction() {
        // Exact visible fraction (1 - cos psi_max)/2; Beloborodov's
        // approximation gives 1/(2(1-u)).
        for u in [0.1, 0.33] {
            let psi = Lens::new(u).psi(0.0);
            let vis = 0.5 * (1.0 - psi.cos());
            let bel = 0.5 / (1.0 - u);
            println!("visible fraction u={u}: exact {vis:.5}, Beloborodov approximation {bel:.5}, rel diff {:.2e}", bel / vis - 1.0);
            assert!((bel / vis - 1.0).abs() < 0.02);
        }
    }
}
