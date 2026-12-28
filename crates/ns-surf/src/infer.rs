//! Optimiser and sampler. Own code: Nelder-Mead simplex and the
//! affine-invariant stretch-move ensemble sampler.

/// xoshiro256++ generator, seeded by splitmix64.
#[derive(Clone, Debug)]
pub struct Rng([u64; 4]);

impl Rng {
    pub fn new(seed: u64) -> Rng {
        let mut s = seed;
        Rng(std::array::from_fn(|_| {
            s = s.wrapping_add(0x9e3779b97f4a7c15);
            let mut z = s;
            z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
            z ^ (z >> 31)
        }))
    }
    pub fn next(&mut self) -> u64 {
        let s = &mut self.0;
        let r = s[0].wrapping_add(s[3]).rotate_left(23).wrapping_add(s[0]);
        let t = s[1] << 17;
        s[2] ^= s[0];
        s[3] ^= s[1];
        s[1] ^= s[2];
        s[0] ^= s[3];
        s[2] ^= t;
        s[3] = s[3].rotate_left(45);
        r
    }
    /// Uniform in [0, 1).
    pub fn uniform(&mut self) -> f64 {
        (self.next() >> 11) as f64 / (1u64 << 53) as f64
    }
    pub fn normal(&mut self) -> f64 {
        let u = 1.0 - self.uniform();
        (-2.0 * u.ln()).sqrt() * (2.0 * std::f64::consts::PI * self.uniform()).cos()
    }
    /// Poisson deviate: multiplication below 30, halving above (exact: the sum
    /// of independent Poisson deviates is Poisson).
    pub fn poisson(&mut self, m: f64) -> f64 {
        assert!(m >= 0.0 && m.is_finite(), "poisson: mean {m}");
        if m > 1e4 {
            // Gaussian with continuity; relative error of the moments < 1e-4 here
            return (m + m.sqrt() * self.normal()).round().max(0.0);
        }
        if m > 30.0 {
            return self.poisson(0.5 * m) + self.poisson(0.5 * m);
        }
        let l = (-m).exp();
        let (mut k, mut p) = (0.0, self.uniform());
        while p > l {
            k += 1.0;
            p *= self.uniform();
        }
        k
    }
}

/// Minimise f from x0 with initial steps dx. f may return infinity outside its
/// domain. Restarts the simplex until a restart gains less than `tol`.
pub fn nelder_mead(f: &mut dyn FnMut(&[f64]) -> f64, x0: &[f64], dx: &[f64], tol: f64, max_eval: usize) -> (Vec<f64>, f64) {
    let n = x0.len();
    let mut evals = 0;
    let mut best = (x0.to_vec(), f(x0));
    assert!(best.1.is_finite(), "nelder_mead: objective is not finite at the start {x0:?}");
    let mut scale = 1.0;
    loop {
        let start = best.1;
        let mut s: Vec<(Vec<f64>, f64)> = vec![best.clone()];
        for i in 0..n {
            let mut x = best.0.clone();
            x[i] += dx[i] * scale;
            let v = f(&x);
            s.push((x, v));
        }
        evals += n;
        while evals < max_eval {
            s.sort_by(|a, b| a.1.total_cmp(&b.1));
            let spread = s[n].1 - s[0].1;
            if spread < 0.1 * tol {
                break;
            }
            let c: Vec<f64> = (0..n).map(|j| s[..n].iter().map(|p| p.0[j]).sum::<f64>() / n as f64).collect();
            let at = |t: f64| -> Vec<f64> { (0..n).map(|j| c[j] + t * (s[n].0[j] - c[j])).collect() };
            let xr = at(-1.0);
            let fr = f(&xr);
            evals += 1;
            if fr < s[0].1 {
                let xe = at(-2.0);
                let fe = f(&xe);
                evals += 1;
                s[n] = if fe < fr { (xe, fe) } else { (xr, fr) };
            } else if fr < s[n - 1].1 {
                s[n] = (xr, fr);
            } else {
                let xc = if fr < s[n].1 { at(-0.5) } else { at(0.5) };
                let fc = f(&xc);
                evals += 1;
                if fc < s[n].1.min(fr) {
                    s[n] = (xc, fc);
                } else {
                    let x0 = s[0].0.clone();
                    for p in s.iter_mut().skip(1) {
                        for j in 0..n {
                            p.0[j] = 0.5 * (p.0[j] + x0[j]);
                        }
                        p.1 = f(&p.0);
                    }
                    evals += n;
                }
            }
        }
        s.sort_by(|a, b| a.1.total_cmp(&b.1));
        best = s[0].clone();
        scale *= 0.3;
        if start - best.1 < tol && scale < 0.2 || evals >= max_eval {
            return best;
        }
    }
}

/// Affine-invariant ensemble sampler (Goodman & Weare stretch move, a = 2).
/// `walkers` are updated in two halves, in parallel. Returns all states after
/// burn-in, thinned, with their log densities, and the acceptance fraction.
pub fn stretch_sampler<F>(logp: &F, mut walkers: Vec<Vec<f64>>, steps: usize, burn: usize, thin: usize, seed: u64) -> (Vec<(Vec<f64>, f64)>, f64)
where
    F: Fn(&[f64]) -> f64 + Sync,
{
    use rayon::prelude::*;
    let nw = walkers.len();
    let dim = walkers[0].len();
    assert!(nw >= 2 * dim + 2 && nw % 2 == 0, "stretch_sampler: {nw} walkers for {dim} parameters");
    let mut lp: Vec<f64> = walkers.par_iter().map(|w| logp(w)).collect();
    assert!(lp.iter().all(|l| l.is_finite()), "stretch_sampler: a starting point has zero density");
    let mut rngs: Vec<Rng> = (0..nw).map(|i| Rng::new(seed.wrapping_mul(1_000_003).wrapping_add(i as u64))).collect();
    let (mut out, mut acc) = (Vec::new(), 0usize);
    for step in 0..steps {
        for half in 0..2 {
            let (lo, hi) = (half * nw / 2, (half + 1) * nw / 2);
            let other = if half == 0 { nw / 2 } else { 0 };
            let moves: Vec<Option<(Vec<f64>, f64)>> = rngs[lo..hi]
                .par_iter_mut()
                .enumerate()
                .map(|(k, r)| {
                    let i = lo + k;
                    let j = other + (r.uniform() * (nw / 2) as f64) as usize;
                    let z = (1.0 + r.uniform()).powi(2) / 2.0; // g(z) ~ 1/sqrt z on [1/2, 2]
                    let y: Vec<f64> = (0..dim).map(|d| walkers[j][d] + z * (walkers[i][d] - walkers[j][d])).collect();
                    let l = logp(&y);
                    let u = r.uniform().ln();
                    (l.is_finite() && u < (dim as f64 - 1.0) * z.ln() + l - lp[i]).then_some((y, l))
                })
                .collect();
            for (k, m) in moves.into_iter().enumerate() {
                if let Some((y, l)) = m {
                    walkers[lo + k] = y;
                    lp[lo + k] = l;
                    acc += 1;
                }
            }
        }
        if step >= burn && (step - burn) % thin == 0 {
            out.extend(walkers.iter().cloned().zip(lp.iter().cloned()));
        }
    }
    (out, acc as f64 / (steps * nw) as f64)
}

/// Weighted quantile of a sample.
pub fn quantile(v: &mut [f64], q: f64) -> f64 {
    v.sort_by(f64::total_cmp);
    v[((v.len() - 1) as f64 * q).round() as usize]
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn simplex_finds_the_rosenbrock_minimum() {
        let mut f = |x: &[f64]| 100.0 * (x[1] - x[0] * x[0]).powi(2) + (1.0 - x[0]).powi(2);
        let (x, v) = nelder_mead(&mut f, &[-1.2, 1.0], &[0.3, 0.3], 1e-10, 20000);
        println!("Rosenbrock: expected (1, 1), computed {x:?}, f = {v:.1e}");
        assert!((x[0] - 1.0).abs() < 1e-3 && (x[1] - 1.0).abs() < 1e-3);
    }
    #[test]
    fn sampler_recovers_a_correlated_gaussian() {
        // covariance [[4, 1.8], [1.8, 1]]
        let det = 4.0 - 1.8f64 * 1.8;
        let lp = |x: &[f64]| -0.5 * (x[0] * x[0] - 2.0 * 1.8 * x[0] * x[1] + 4.0 * x[1] * x[1]) / det;
        let mut r = Rng::new(3);
        let w = (0..40).map(|_| vec![r.normal(), r.normal()]).collect();
        let (s, acc) = stretch_sampler(&lp, w, 6000, 500, 5, 7);
        let n = s.len() as f64;
        let (a, b, c) = s.iter().fold((0.0, 0.0, 0.0), |t, (x, _)| (t.0 + x[0] * x[0] / n, t.1 + x[0] * x[1] / n, t.2 + x[1] * x[1] / n));
        println!("covariance: expected 4, 1.8, 1; computed {a:.3}, {b:.3}, {c:.3}; acceptance {acc:.2}; tol 6 %");
        assert!((a / 4.0 - 1.0).abs() < 0.06 && (b / 1.8 - 1.0).abs() < 0.06 && (c - 1.0).abs() < 0.06);
    }
    #[test]
    fn poisson_moments() {
        let mut r = Rng::new(11);
        for m in [0.3, 12.0, 400.0] {
            let n = 40000;
            let v: Vec<f64> = (0..n).map(|_| r.poisson(m)).collect();
            let mean = v.iter().sum::<f64>() / n as f64;
            let var = v.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / n as f64;
            println!("Poisson({m}): mean {mean:.4}, variance {var:.4}");
            assert!((mean / m - 1.0).abs() < 0.02 && (var / m - 1.0).abs() < 0.04);
        }
    }
}
