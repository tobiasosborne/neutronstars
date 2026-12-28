//! Core PSF: a unit-sum, pixel-integrated Gaussian on 6 x 6 pixels.
//!
//! This is the band limit of the pixel grid, a stated camera parameter. The
//! optics (diffraction, glare) are applied by `ns-display` to the HDR frame.

/// Number of pixels per axis.
pub const TAPS: usize = 6;
/// Sub-pixel phases tabulated; the position error is at most 1/(2 PHASES) pixel.
pub const PHASES: usize = 512;

/// erf from the Gaussian integral itself, 2/sqrt(pi)
/// int_0^x e^{-t^2} dt with composite Gauss-Legendre (3 nodes, h = 1/16).
fn erf(x: f64) -> f64 {
    let n = ((x.abs() * 16.0).ceil() as usize).max(1);
    let h = x / n as f64;
    let g = 0.6_f64.sqrt();
    let mut s = 0.0;
    for i in 0..n {
        let c = (i as f64 + 0.5) * h;
        let f = |u: f64| (-(c + 0.5 * h * u).powi(2)).exp();
        s += 5.0 / 9.0 * (f(-g) + f(g)) + 8.0 / 9.0 * f(0.0);
    }
    s * 0.5 * h * 2.0 / std::f64::consts::PI.sqrt()
}

#[derive(Clone)]
pub struct Psf {
    pub sigma_px: f64,
    /// Fraction of the Gaussian outside the support, before normalisation, on
    /// one axis at the worst phase. Logged in the manifest.
    pub truncated: f64,
    /// weights[phase][tap], unit sum per phase; two lanes of padding.
    pub table: Box<[[f32; 8]; PHASES + 1]>,
    /// Symmetric kernel for whole-pixel offsets -3..=3, for convolving images.
    pub kernel: [f32; 7],
}

impl Psf {
    #[track_caller]
    pub fn new(sigma_px: f64) -> Psf {
        assert!((0.3..=0.8).contains(&sigma_px), "sigma must be in [0.3, 0.8] px, got {sigma_px}");
        let q = 1.0 / (sigma_px * 2f64.sqrt());
        let mut table = Box::new([[0f32; 8]; PHASES + 1]);
        let mut truncated: f64 = 0.0;
        for (p, row) in table.iter_mut().enumerate() {
            // The source sits at tap coordinate 2.5 + frac, in pixels from the
            // left edge of tap 0, frac in [0, 1].
            let x = 2.5 + p as f64 / PHASES as f64;
            let edge: Vec<f64> = (0..=TAPS).map(|i| 0.5 * erf((i as f64 - x) * q)).collect();
            let sum = edge[TAPS] - edge[0];
            truncated = truncated.max(1.0 - sum);
            for i in 0..TAPS {
                row[i] = ((edge[i + 1] - edge[i]) / sum) as f32;
            }
        }
        // Sampled Gaussian for the pixel-mean image of the resolved disc.
        let mut kernel = [0f64; 7];
        for (i, k) in kernel.iter_mut().enumerate() {
            let d = i as f64 - 3.0;
            *k = (-0.5 * (d / sigma_px).powi(2)).exp();
        }
        let s: f64 = kernel.iter().sum();
        let mut kernel = kernel.map(|k| (k / s) as f32);
        // The rounded taps must still add up to one: the centre absorbs the rest.
        kernel[3] = 1.0 - 2.0 * (kernel[0] + kernel[1] + kernel[2]);
        Psf { sigma_px, truncated, table, kernel }
    }

    /// First tap (pixel index) and phase row for a source at coordinate `x`
    /// (pixel centres at integers + 0.5).
    #[inline(always)]
    pub fn locate(x: f32) -> (i32, usize) {
        // x - 0.5 = pixel-centre coordinate; the 6 taps are centred on it.
        let u = x - 2.5;
        let fl = u.floor();
        let ph = ((u - fl) * PHASES as f32 + 0.5) as usize;
        (fl as i32, ph)
    }
}
