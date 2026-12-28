//! Small vector algebra and the Lorentz boost of light directions.

pub type V3 = [f64; 3];

#[inline(always)]
pub fn dot(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
#[inline(always)]
pub fn cross(a: V3, b: V3) -> V3 {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}
#[inline(always)]
pub fn scale(a: V3, s: f64) -> V3 {
    [a[0] * s, a[1] * s, a[2] * s]
}
#[inline(always)]
pub fn add(a: V3, b: V3) -> V3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}
#[inline(always)]
pub fn norm(a: V3) -> f64 {
    dot(a, a).sqrt()
}
/// a s + b t
#[inline(always)]
pub fn comb(a: V3, s: f64, b: V3, t: f64) -> V3 {
    [a[0] * s + b[0] * t, a[1] * s + b[1] * t, a[2] * s + b[2] * t]
}
#[track_caller]
pub fn unit(a: V3) -> V3 {
    let n = norm(a);
    assert!(n > 0.0 && n.is_finite(), "cannot normalise {a:?}");
    scale(a, 1.0 / n)
}
/// Two unit vectors completing `a` to a right-handed triad (b1 x b2 = a).
pub fn perp_basis(a: V3) -> (V3, V3) {
    let t = if a[2].abs() < 0.9 { [0.0, 0.0, 1.0] } else { [1.0, 0.0, 0.0] };
    let b1 = unit(cross(t, a));
    (b1, cross(a, b1))
}
#[track_caller]
pub fn assert_unit(name: &str, a: V3) {
    assert!((norm(a) - 1.0).abs() < 1e-9, "{name} must be a unit vector, got {a:?} with norm {}", norm(a));
}

/// The boost from the local static frame to the camera frame, acting on
/// `K = (1, N)` with `N` the direction TOWARDS the apparent source, so the
/// photon propagates along `-N` (`gr.camera-aberration`,
/// `gr.tetrad-lorentz-transformation`, `gr.doppler-factor-sr`).
#[derive(Clone, Copy, Debug)]
pub struct Boost {
    pub beta: V3,
    pub gamma: f64,
    /// (gamma - 1)/beta^2 = gamma^2/(gamma + 1), finite at beta = 0.
    kappa: f64,
}

impl Boost {
    #[track_caller]
    pub fn new(beta: V3) -> Self {
        let b2 = dot(beta, beta);
        assert!(b2 < 1.0, "camera speed must be below c, got beta = {beta:?}");
        let gamma = 1.0 / (1.0 - b2).sqrt();
        Boost { beta, gamma, kappa: gamma * gamma / (gamma + 1.0) }
    }
    /// K' = Lambda K for K = (k0, k): static to camera. K'0/K0 is nu_cam/nu_st.
    #[inline(always)]
    pub fn forward(&self, k0: f64, k: V3) -> (f64, V3) {
        let bk = dot(self.beta, k);
        (self.gamma * (k0 + bk), add(k, scale(self.beta, self.kappa * bk + self.gamma * k0)))
    }
    /// Camera to static.
    #[inline(always)]
    pub fn inverse(&self, k0: f64, k: V3) -> (f64, V3) {
        let bk = dot(self.beta, k);
        (self.gamma * (k0 - bk), add(k, scale(self.beta, self.kappa * bk - self.gamma * k0)))
    }
}
