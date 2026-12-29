//! Distances from parallaxes.
//!
//! Prior: exponentially decreasing space density, p(r|L) = r^2 exp(-r/L) / (2 L^3)
//! (`obs.sky-distance-prior`). L is not assumed: for each sky cell and
//! magnitude bin it is the maximum-likelihood value given all the parallaxes in the
//! bin, negative ones included, found by EM: L <- mean(E[r | plx, L]) / 3.
//! Likelihood: parallax ~ N(1/r + zero point, sigma).

/// Number of quadrature nodes, uniform in ln r.
pub const NODES: usize = 64;

/// Discretised posterior of one star. r in kpc, parallax in mas.
pub struct Posterior {
    ln_r0: f64,
    h: f64,
    /// cumulative probability at the nodes' right edges, last = 1
    cdf: [f64; NODES],
    pub mean: f64,
    /// ln of the marginal likelihood up to a constant that depends only on sigma
    pub ln_evidence: f64,
}

/// Posterior for (zero-point corrected) parallax `plx` +- `sig`, scale length `l` kpc.
pub fn posterior(plx: f64, sig: f64, l: f64) -> Posterior {
    assert!(plx.is_finite() && sig > 0.0 && l > 0.0, "parallax {plx} +- {sig}, L {l}");
    let hi_plx = plx + 7.0 * sig;
    let r_cap = 30.0 * l;
    let mut lo = if hi_plx > 0.0 { 1.0 / hi_plx } else { f64::INFINITY };
    let mut hi = if plx - 7.0 * sig > 1.0 / r_cap { 1.0 / (plx - 7.0 * sig) } else { r_cap };
    // Parallax so negative (or prior so tight) that the likelihood window lies
    // beyond the prior's reach: the prior tail decides, keep a wide window.
    lo = lo.min(1e-3 * r_cap);
    if hi <= lo * 1.0001 {
        hi = lo * 1.0001;
    }
    if plx - 7.0 * sig > 1.0 / r_cap {
        lo = 1.0 / hi_plx;
    }
    let ln_r0 = lo.ln();
    let h = (hi.ln() - ln_r0) / (NODES - 1) as f64;
    // r^3 exp(-r/L) * likelihood is the density in ln r. The nodes are a
    // geometric sequence, built in 4 interleaved strands so that it vectorises.
    let q = h.exp();
    let q4 = (q * q) * (q * q);
    let mut r = [0.0; NODES];
    r[0] = lo;
    for i in 1..4 {
        r[i] = r[i - 1] * q;
    }
    for i in 4..NODES {
        r[i] = r[i - 4] * q4;
    }
    let (w, k0) = (1.0 / sig, 3.0 * (ln_r0 - l.ln()));
    let mut lp = [0.0; NODES];
    for i in 0..NODES {
        let z = (plx - 1.0 / r[i]) * w;
        lp[i] = k0 + 3.0 * h * i as f64 - r[i] / l - 0.5 * z * z;
    }
    let best = lp.iter().fold(f64::NEG_INFINITY, |a, b| if *b > a { *b } else { a });
    let mut p = [0.0; NODES];
    for i in 0..NODES {
        p[i] = exp_neg(lp[i] - best);
    }
    let (mut tot, mut m) = (0.0, 0.0);
    let mut cdf = [0.0; NODES];
    for i in 0..NODES {
        tot += p[i];
        m += p[i] * r[i];
        cdf[i] = tot;
    }
    let inv = 1.0 / tot;
    cdf.iter_mut().for_each(|c| *c *= inv);
    Posterior { ln_r0, h, cdf, mean: m * inv, ln_evidence: best + (tot * h).ln() }
}

/// exp(x) for x <= 0, relative error below 1e-11, zero below -700. Branch-free
/// so that the node loop vectorises: x = (k + f) ln 2 with |f| <= 1/2, Taylor
/// series of exp(f ln 2), exponent assembled in the bits.
#[inline(always)]
pub fn exp_neg(x: f64) -> f64 {
    const MAGIC: f64 = 6_755_399_441_055_744.0; // 1.5 * 2^52
    let x = if x < -700.0 { -700.0 } else { x };
    let t = x * std::f64::consts::LOG2_E + MAGIC;
    let k = t - MAGIC;
    let f = (x - k * std::f64::consts::LN_2) * 0.5; // |f| <= 0.174
    let e = 1.0 + f * (1.0 + f * (0.5 + f * (1.0 / 6.0 + f * (1.0 / 24.0 + f * (1.0 / 120.0 + f * (1.0 / 720.0 + f * (1.0 / 5040.0 + f / 40320.0)))))));
    let bits = (t.to_bits().wrapping_add(1023)) << 52;
    let v = e * e * f64::from_bits(bits);
    if x <= -700.0 { 0.0 } else { v }
}

impl Posterior {
    /// Quantile, kpc: linear interpolation of the cumulative sum in ln r.
    pub fn quantile(&self, q: f64) -> f64 {
        assert!((0.0..=1.0).contains(&q), "quantile {q}");
        let i = self.cdf.partition_point(|c| *c < q).min(NODES - 1);
        let below = if i == 0 { 0.0 } else { self.cdf[i - 1] };
        let f = if self.cdf[i] > below { (q - below) / (self.cdf[i] - below) } else { 0.5 };
        (self.ln_r0 + self.h * (i as f64 - 0.5 + f)).exp()
    }
}

/// Quantile of the prior alone (no parallax): r/L solves the Gamma(3) CDF.
pub fn prior_quantile(q: f64, l: f64) -> f64 {
    assert!((0.0..1.0).contains(&q) && l > 0.0, "q {q} L {l}");
    let cdf = |x: f64| 1.0 - (-x).exp() * (1.0 + x + 0.5 * x * x);
    // Newton's method, kept inside a shrinking bracket
    let (mut a, mut b, mut x) = (0.0, 60.0, 2.5f64);
    for _ in 0..100 {
        let f = cdf(x) - q;
        if f < 0.0 { a = x } else { b = x }
        let n = x - f / (0.5 * x * x * (-x).exp());
        let next = if n > a && n < b { n } else { 0.5 * (a + b) };
        let done = (next - x).abs() <= 1e-14 * x;
        x = next;
        if done || a == b { break }
    }
    x * l
}

/// Maximum-likelihood L (kpc) for a sample of (parallax, sigma) in mas, by EM
/// with Aitken acceleration on ln L. The sample must not be empty.
pub fn fit_scale(sample: &[(f64, f64)], start: f64) -> f64 {
    assert!(!sample.is_empty());
    let step = |l: f64| sample.iter().map(|(p, s)| posterior(*p, *s, l).mean).sum::<f64>() / (3.0 * sample.len() as f64);
    let mut x = start.ln();
    for _ in 0..60 {
        let x1 = step(x.exp()).ln();
        let x2 = step(x1.exp()).ln();
        let (d1, d2) = (x1 - x, x2 - x1);
        if d2.abs() < 1e-5 {
            return x2.exp();
        }
        let acc = x - d1 * d1 / (d2 - d1);
        x = if (d2 - d1).abs() > 1e-12 && (acc - x2).abs() < 3.0 { acc } else { x2 };
        x = x.clamp((1e-3f64).ln(), (1e3f64).ln());
    }
    x.exp()
}
