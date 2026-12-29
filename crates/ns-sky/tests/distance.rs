use ns_sky::distance::*;

/// Brute-force oracle: 200 000-node midpoint rule in r.
fn brute(plx: f64, sig: f64, l: f64, q: f64) -> (f64, f64) {
    let n = 200_000;
    let hi = 30.0 * l;
    let f = |r: f64| { let z = (plx - 1.0 / r) / sig; ((r / l).ln() * 2.0 - r / l - 0.5 * z * z).exp() };
    // refine around the likelihood peak when it is narrow
    let (a, b) = if plx > 7.5 * sig { (1.0 / (plx + 7.4 * sig), (1.0 / (plx - 7.4 * sig)).min(hi)) } else { (0.0, hi) };
    let h = (b - a) / n as f64;
    let (mut t, mut m) = (0.0, 0.0);
    let p: Vec<f64> = (0..n).map(|i| { let r = a + h * (i as f64 + 0.5); let v = f(r); t += v; m += v * r; v }).collect();
    let mut c = 0.0;
    for (i, v) in p.iter().enumerate() {
        c += v;
        if c >= q * t { return (m / t, a + h * (i as f64 + 1.0)); }
    }
    unreachable!()
}

#[test]
fn quadrature_agrees_with_brute_force() {
    let mut worst: f64 = 0.0;
    for (p, s, l) in [(100.0, 0.05, 1.0), (8.13, 0.1, 0.5), (1.0, 0.1, 1.0), (0.5, 0.07, 2.0), (0.2, 0.2, 1.5), (-0.3, 0.3, 1.5), (-1.5, 0.4, 0.8), (0.02, 0.02, 9.0), (3.0, 1.0, 0.3), (100.0, 20.0, 1.0)] {
        let post = posterior(p, s, l);
        let mut row = format!("plx {p} +- {s}, L {l}:");
        for q in [0.16, 0.5, 0.84] {
            let (m, x) = brute(p, s, l, q);
            let (e, em) = (post.quantile(q) / x - 1.0, post.mean / m - 1.0);
            worst = worst.max(e.abs()).max(em.abs());
            row += &format!(" q{q}: {:.5} vs {x:.5}", post.quantile(q));
        }
        println!("{row}");
    }
    println!("worst relative error {worst:.2e}, tolerance 1e-2");
    assert!(worst < 1e-2);
}

#[test]
fn em_recovers_the_scale_length_of_a_simulated_population() {
    // deterministic stratified draws: quantiles of the prior and of the noise
    let l = 1.3;
    let n = 4000;
    let mut u = 0.5f64;
    let sample: Vec<(f64, f64)> = (0..n).map(|i| {
        let r = prior_quantile((i as f64 + 0.5) / n as f64, l);
        u = (u + 0.618_033_988_749_894_9).fract();
        // logistic approximation is not needed: Box-Muller with a second Weyl sequence
        let v = (i as f64 * 0.754_877_666_246_692_7).fract();
        let g = (-2.0 * (1.0 - u).ln()).sqrt() * (2.0 * std::f64::consts::PI * v).cos();
        let s = 0.3;
        (1.0 / r + s * g, s)
    }).collect();
    let neg = sample.iter().filter(|p| p.0 < 0.0).count();
    let got = fit_scale(&sample, 0.3);
    println!("L true {l}, recovered {got:.4} from {n} stars with sigma 0.3 mas ({neg} negative parallaxes), tolerance 5%");
    assert!((got / l - 1.0).abs() < 0.05);
    assert!((fit_scale(&sample, 5.0) / got - 1.0).abs() < 1e-3, "depends on the start");
}

#[test]
fn prior_quantiles_invert_the_gamma_cdf() {
    // median of Gamma(3): 2.674060313723...
    assert!((prior_quantile(0.5, 1.0) - 2.674_060_313_7).abs() < 1e-9);
}

#[test]
fn fast_exponential_is_accurate() {
    let mut worst: f64 = 0.0;
    for i in 0..700_000 {
        let x = -(i as f64) * 0.000_999_7;
        worst = worst.max((exp_neg(x) / x.exp() - 1.0).abs());
    }
    println!("exp_neg: worst relative error {worst:.2e}, tolerance 1e-11");
    assert!(worst < 1e-11);
    assert_eq!((exp_neg(0.0), exp_neg(-800.0)), (1.0, 0.0));
}

/// The quantile without a parallax against plain bisection of the Gamma(3) CDF.
#[test]
fn prior_quantile_matches_bisection() {
    let mut worst = 0.0f64;
    for i in 1..2000 {
        let q = i as f64 / 2000.0;
        let (mut a, mut b) = (0.0f64, 60.0f64);
        for _ in 0..60 {
            let m = 0.5 * (a + b);
            if 1.0 - (-m).exp() * (1.0 + m + 0.5 * m * m) < q { a = m } else { b = m }
        }
        worst = worst.max((prior_quantile(q, 0.7) / (0.35 * (a + b)) - 1.0).abs());
    }
    println!("prior quantile: largest difference {worst:.1e}, tolerance 1e-12");
    assert!(worst < 1e-12);
    // the ends of the unit interval stay finite and ordered
    let e = [0.0, 1e-300, 1e-12, 1e-6, 1.0 - 1e-6, 1.0 - 1e-12, 1.0 - 1.2e-16].map(|q| prior_quantile(q, 1.0));
    assert!(e.windows(2).all(|w| w[0] <= w[1]) && e[0] >= 0.0 && e[6] < 60.0, "{e:?}");
}
