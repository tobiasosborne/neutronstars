//! Chi-square tail probability.

/// `P(chi^2 >= x)` for `k` degrees of freedom: the finite sums obtained by integrating
/// the density by parts, for even `k` from `e^{-x/2}`, for odd `k` from `erfc(sqrt(x/2))`.
pub fn chi2_survival(x: f64, k: usize) -> f64 {
    assert!(x >= 0.0 && k >= 1, "chi^2 = {x} with {k} degrees of freedom");
    let h = 0.5 * x;
    let (mut sum, mut term, mut a) = if k.is_multiple_of(2) {
        (0.0, 1.0, 1.0)
    } else {
        (erfc_exp(h.sqrt()), 2.0 * (h / std::f64::consts::PI).sqrt(), 1.5)
    };
    // Adds h^{a-1} / Gamma(a) while a <= k/2.
    while a <= 0.5 * k as f64 + 1e-9 {
        sum += term;
        term *= h / a;
        a += 1.0;
    }
    sum * (-h).exp()
}

/// `erfc(z) e^{z^2}` for `z >= 0`: Maclaurin series below 2, Lentz continued fraction above.
fn erfc_exp(z: f64) -> f64 {
    if z < 2.0 {
        // erf(z) e^{z^2} = 2/sqrt(pi) sum 2^n z^{2n+1} / (2n+1)!!
        let (mut term, mut sum, mut n) = (z, z, 0.0);
        while term > 1e-18 * sum {
            n += 1.0;
            term *= 2.0 * z * z / (2.0 * n + 1.0);
            sum += term;
        }
        (z * z).exp() - 2.0 / std::f64::consts::PI.sqrt() * sum
    } else {
        // sqrt(pi) erfc(z) e^{z^2} = 1/(z + (1/2)/(z + 1/(z + (3/2)/(z + ...))))
        let mut t = z;
        for n in (1..=120).rev() {
            t = z + 0.5 * n as f64 / t;
        }
        1.0 / (t * std::f64::consts::PI.sqrt())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn matches_scipy_chi2_sf() {
        // scipy.stats.chi2.sf, printed with repr().
        for (x, k, want) in [
            (0.0, 3, 1.0),
            (1.0, 1, 0.31731050786291115),
            (9.0, 1, 0.0026997960632601883),
            (3.5, 2, 0.1737739434504451),
            (2.6, 3, 0.45748954687818333),
            (12.2, 10, 0.27189426531895466),
            (9.487729036781154, 4, 0.05),
            (60.0, 5, 1.2154569777183007e-11),
        ] {
            let got = chi2_survival(x, k);
            let err = (got / want - 1.0).abs();
            println!("Q({x}, {k}): expected {want}, computed {got}, error {err:.1e}, tolerance 1e-12");
            assert!(err < 1e-12);
        }
    }
}
