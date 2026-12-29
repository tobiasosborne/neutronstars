//! Normal modes against a dense eigenproblem solved in 30 digits.
use ns_micro::modes::*;
use ns_micro::vacuum::Vacuum;

#[test]
fn modes_match_wave_equation() {
    let (mut worst_n, mut worst_e, mut n) = (0.0f64, 0.0f64, 0);
    for l in include_str!("../oracle/modes.txt").lines().filter(|l| !l.starts_with('#')) {
        let v: Vec<f64> = l.split_whitespace().map(|s| s.parse().unwrap()).collect();
        let m = modes([v[0], v[1], v[2]], &Vacuum { a_hat: v[3], q: v[4], m: v[5] }, v[6]);
        for j in 0..2 {
            worst_n = worst_n.max((m.n2[j] - v[7 + 4 * j]).abs());
            for a in 0..3 {
                worst_e = worst_e.max((m.e2[j][a] - v[8 + 4 * j + a]).abs());
            }
        }
        n += 1;
    }
    println!("{n} random tensors: worst |n^2 error| {worst_n:.1e} (tol 1e-14), worst | |e|^2 error| {worst_e:.1e} (tol 1e-9)");
    assert!(n == 40 && worst_n < 1e-14 && worst_e < 1e-9);
}

#[test]
fn channel_reduces_to_known_limits() {
    // Energy bookkeeping: ff + se + sp = -Im[(a_p + mu a_e)/D] exactly, computed here
    // with explicit complex arithmetic.
    let (w, wce, mu) = (1.7, 300.0, 1.0 / 1836.0);
    let wcp = mu * wce;
    for al in [-1.0, 0.0, 1.0] {
        let (ne, np, nei) = (0.01, 0.02, 0.05);
        let (re, rp) = (w + al * wce, w - al * wcp);
        let c = channel(w, re, rp, ne, np, mu, nei);
        let mul = |a: (f64, f64), b: (f64, f64)| (a.0 * b.0 - a.1 * b.1, a.0 * b.1 + a.1 * b.0);
        let (ae, ap) = ((re, ne), (rp, np));
        let s = (ap.0 + mu * ae.0, ap.1 + mu * ae.1);
        let p = mul(ae, ap);
        let gs = mul((0.0, nei), s);
        let d = (p.0 + gs.0, p.1 + gs.1);
        let n = d.0 * d.0 + d.1 * d.1;
        let z = mul(s, (d.0 / n, -d.1 / n));
        println!("alpha {al}: Im sum {:.15e} expected {:.15e}; Re {:.15e} expected {:.15e}", c.ff + c.se + c.sp, -z.1, c.h, z.0 / w);
        assert!(((c.ff + c.se + c.sp) / -z.1 - 1.0).abs() < 1e-12 && (c.h * w / z.0 - 1.0).abs() < 1e-12);
    }
}
