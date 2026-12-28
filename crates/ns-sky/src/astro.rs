//! From Gaia's astrometric parameters to the direction, distance and Doppler
//! factor seen by a camera at RX J1856.5-3754.
//!
//! Lengths pc, times Julian years, angles rad inside this module.
//!
//! The catalogue gives the *apparent* source position: where the source was when
//! the light received at the Sun at J2016.0 left it (`obs.bl-uniform-rectilinear-model`,
//! `obs.agis-standard-model-neglects-lighttime`). A camera 123 pc away receives
//! light that left the source at another time, up to 2d/c = 802 yr earlier, so
//! the light-time equation is solved for the camera (`obs.sky-vantage-light-time`).

use crate::vec3::*;
use std::f64::consts::PI;

/// `const.au`, exact, m.
pub const AU_M: f64 = 149_597_870_700.0;
/// `const.parsec`: 648000/pi au, m.
pub const PC_M: f64 = AU_M * 648_000.0 / PI;
/// `const.speed-of-light`, exact, m/s.
pub const C_M_S: f64 = 299_792_458.0;
/// Julian year, s (`obs.gaia-reference-epoch-j2016` uses 0.5 yr = 182.625 d).
pub const YEAR_S: f64 = 365.25 * 86400.0;
/// Speed of light in pc/yr.
pub const C_PC_YR: f64 = C_M_S * YEAR_S / PC_M;
/// km/s to pc/yr.
pub const KMS_PC_YR: f64 = 1000.0 * YEAR_S / PC_M;
pub const DEG: f64 = PI / 180.0;
pub const MAS: f64 = DEG / 3_600_000.0;

/// `obs.agis-normal-triad`: p (increasing RA), q (increasing Dec), r (towards the source).
pub fn triad(ra: f64, dec: f64) -> (V3, V3, V3) {
    let (sa, ca) = ra.sin_cos();
    let (sd, cd) = dec.sin_cos();
    ([-sa, ca, 0.0], [-sd * ca, -sd * sa, cd], [cd * ca, cd * sa, sd])
}

/// ICRS right ascension in [0, 2 pi) and declination of a unit vector, rad.
pub fn radec(u: V3) -> (f64, f64) {
    let ra = u[1].atan2(u[0]);
    (if ra < 0.0 { ra + 2.0 * PI } else { ra }, u[2].atan2(u[0].hypot(u[1])))
}

/// Uniform rectilinear motion: apparent position at the reference epoch and velocity.
#[derive(Clone, Copy, Debug)]
pub struct Motion {
    /// pc, barycentric, ICRS axes, at emission of the light received at J2016.0
    pub b0: V3,
    /// pc/yr
    pub v: V3,
}

impl Motion {
    /// `ra`, `dec` rad; `dist` pc; proper motions rad/yr per unit *reception*
    /// time (`obs.bl-proper-motion-components`), radial velocity km/s.
    pub fn new(ra: f64, dec: f64, dist: f64, pm_ra: f64, pm_dec: f64, vr_kms: f64) -> Self {
        assert!(dist > 0.0 && dist.is_finite(), "distance {dist} pc");
        assert!(ra.is_finite() && dec.abs() <= PI / 2.0 + 1e-12, "ra {ra} dec {dec} rad");
        assert!(pm_ra.is_finite() && pm_dec.is_finite() && vr_kms.is_finite(), "pm {pm_ra} {pm_dec} vr {vr_kms}");
        let (p, q, r) = triad(ra, dec);
        let vr = vr_kms * KMS_PC_YR;
        let k = dist * (1.0 + vr / C_PC_YR);
        let t = add(scale(p, pm_ra * k), scale(q, pm_dec * k));
        Self { b0: scale(r, dist), v: add(t, scale(r, vr)) }
    }

    /// The same star moved to another reception epoch at the Sun, `dt` yr after
    /// the reference one, light time neglected (`obs.bl-propagation-direction-nolt`).
    /// Used to bring Hipparcos J1991.25 to J2016.0.
    pub fn at_epoch(&self, dt: f64) -> Self {
        Self { b0: add(self.b0, scale(self.v, dt)), v: self.v }
    }
}

/// Who is looking: an inertial observer.
#[derive(Clone, Copy, Debug)]
pub struct Vantage {
    /// Barycentric position, pc.
    pub pos: V3,
    /// Coordinate time of the observation, yr after J2016.0.
    pub time: f64,
    /// Velocity relative to the barycentre in units of c.
    pub beta: V3,
}

/// Where and when RX J1856.5-3754 is.
#[derive(Clone, Copy, Debug)]
pub struct Rxj1856 {
    /// `obs.rxj1856-distance`, pc (123 +11 -15).
    pub distance: f64,
    /// Radial velocity, km/s. Not measured; 0 is an assumption (see API.md).
    pub vr: f64,
}

impl Default for Rxj1856 {
    fn default() -> Self {
        Self { distance: 123.0, vr: 0.0 }
    }
}

impl Rxj1856 {
    /// `obs.rxj1856-position-walter2010`: 18h56m35.11s, -37d54'30.5", rad.
    pub fn radec() -> (f64, f64) {
        (
            (18.0 + 56.0 / 60.0 + 35.11 / 3600.0) * 15.0 * DEG,
            -(37.0 + 54.0 / 60.0 + 30.5 / 3600.0) * DEG,
        )
    }

    /// `obs.rxj1856-proper-motion-total`: 331.2 mas/yr at position angle 100.3 deg.
    pub fn motion(&self) -> Motion {
        let (ra, dec) = Self::radec();
        let (mu, pa) = (331.2 * MAS, 100.3 * DEG);
        Motion::new(ra, dec, self.distance, mu * pa.sin(), mu * pa.cos(), self.vr)
    }

    /// Camera at rest with respect to the star, on Earth's past light cone at J2016.0.
    pub fn vantage(&self) -> Vantage {
        let m = self.motion();
        Vantage { pos: m.b0, time: -self.distance / C_PC_YR, beta: scale(m.v, 1.0 / C_PC_YR) }
    }
}

/// What the camera sees of one source.
#[derive(Clone, Copy, Debug)]
pub struct Seen {
    /// Unit vector towards the source in the observer's rest frame.
    pub dir: V3,
    /// Distance at emission, pc, in the barycentric frame.
    pub dist: f64,
    /// nu_observer / nu_barycentric-static for light from this direction.
    pub doppler: f64,
}

impl Vantage {
    /// An observer at the solar-system barycentre at J2016.0: the identity.
    pub fn sun() -> Self {
        Self { pos: [0.0; 3], time: 0.0, beta: [0.0; 3] }
    }

    /// Emission time (yr) relative to the emission of the light Gaia recorded.
    /// Retarded root of |b0 + v s - X| = c (T + b0/c - s).
    #[inline]
    pub fn emission_offset(&self, m: &Motion, b0: f64) -> f64 {
        let c = C_PC_YR;
        let w = sub(m.b0, self.pos);
        let ca = c * self.time + b0;
        let b = c * ca + dot(w, m.v);
        let a = c * c - dot(m.v, m.v);
        let q = (ca - norm(w)) * (ca + norm(w));
        let root = (b * b - a * q).sqrt();
        if b > 0.0 { q / (b + root) } else { (b - root) / a }
    }

    #[inline]
    pub fn see(&self, m: &Motion) -> Seen {
        let b0 = norm(m.b0);
        let s = self.emission_offset(m, b0);
        let w = sub(add(m.b0, scale(m.v, s)), self.pos);
        let dist = norm(w);
        let (dir, doppler) = self.boost(scale(w, 1.0 / dist));
        Seen { dir, dist, doppler }
    }

    /// Aberration and Doppler factor of light arriving from unit vector `n`.
    #[inline]
    pub fn boost(&self, n: V3) -> (V3, f64) {
        let b2 = dot(self.beta, self.beta);
        if b2 == 0.0 {
            return (n, 1.0);
        }
        let gamma = 1.0 / (1.0 - b2).sqrt();
        let bn = dot(self.beta, n);
        let k = gamma + gamma * gamma / (gamma + 1.0) * bn;
        let d = gamma * (1.0 + bn);
        (unit(add(n, scale(self.beta, k))), d)
    }

    /// Factor on `F_nu` (shape change neglected): inverse square times the
    /// point-source boost factor g (I_nu/nu^3 and photon count invariance).
    #[inline]
    pub fn flux_factor(b0: f64, s: &Seen) -> f64 {
        (b0 / s.dist).powi(2) * s.doppler
    }
}
