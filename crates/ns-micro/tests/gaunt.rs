//! Exact and thermal Gaunt factor against mpmath and van Hoof et al. (2014).
use ns_micro::gaunt::*;
use ns_micro::special::*;
use std::fs;

fn root() -> std::path::PathBuf {
    std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")
}

#[test]
fn exact_matches_mpmath_60_digits() {
    let txt = fs::read_to_string(root().join("crates/ns-micro/oracle/gaunt.txt")).unwrap();
    let (mut worst, mut at, mut n) = (0.0f64, (0.0, 0.0), 0);
    for l in txt.lines().filter(|l| !l.starts_with('#')) {
        let v: Vec<f64> = l.split_whitespace().map(|s| s.parse().unwrap()).collect();
        let e = (gaunt_ff(v[0], v[1]) / v[2] - 1.0).abs();
        n += 1;
        if e > worst {
            worst = e;
            at = (v[0], v[1]);
        }
    }
    println!("g_ff vs mpmath 2F1: {n} points, worst relative error {worst:.2e} at {at:?}, tolerance 1e-11");
    assert!(n == 64 && worst < 1e-11);
}

/// Parse the van Hoof LaTeX table with the given label into (row, col, value, ulp).
fn vanhoof(label: &str) -> Vec<(f64, f64, f64, f64)> {
    let tex = fs::read_to_string(root().join("refs/vanhoof_2014_gaunt.tex")).unwrap();
    let from = tex.find(&format!("\\label{{{label}}}")).unwrap();
    let body = &tex[from..from + tex[from..].find("\\end{tabular}").unwrap()];
    let num = |s: &str| s.replace(['$', '\\', ' '], "").parse::<f64>().ok();
    let (mut cols, mut out) = (vec![], vec![]);
    for line in body.lines() {
        let line = line.split("\\\\").next().unwrap();
        let cells: Vec<&str> = line.split('&').collect();
        if cells.len() < 5 {
            continue;
        }
        if cells[0].contains("log") {
            cols = cells[1..].iter().filter_map(|c| num(c)).collect();
            continue;
        }
        let Some(row) = num(cells[0]) else { continue };
        for (j, c) in cells[1..].iter().enumerate() {
            let c = c.trim().trim_end_matches('$');
            let Some((m, e)) = c.split_once('$') else { continue };
            let (m, e): (f64, i32) = (m.parse().unwrap(), e.parse().unwrap());
            out.push((row, cols[j], m * 10f64.powi(e), 10f64.powi(e - 4)));
        }
    }
    out
}

#[test]
fn exact_matches_vanhoof_table() {
    let t = vanhoof("nonav");
    let (mut worst, mut bad) = (0.0f64, 0);
    for &(lw, le, g, ulp) in &t {
        let mine = gaunt_ff(10f64.powf(le), 10f64.powf(lw));
        let d = (mine - g).abs() / ulp;
        if d > 0.501 {
            bad += 1;
            println!("  log w {lw} log eps {le}: table {g} computed {mine:.7}");
        }
        worst = worst.max(d);
    }
    println!("g_ff vs van Hoof Table 2: {} entries, worst {worst:.3} units of the last printed digit (rounding allows 0.5), {bad} outside", t.len());
    assert!(t.len() == 18 * 18 && bad == 0);
}

#[test]
fn thermal_matches_vanhoof_table() {
    let t = vanhoof("av");
    let (mut worst, mut bad) = (0.0f64, 0);
    for &(lu, lg, g, ulp) in &t {
        let mine = gaunt_thermal(10f64.powf(lu), 10f64.powf(lg));
        let d = (mine - g).abs() / ulp;
        if d > 0.501 {
            bad += 1;
            println!("  log u {lu} log g2 {lg}: table {g} computed {mine:.7}");
        }
        worst = worst.max(d);
    }
    println!("<g_ff> vs van Hoof Table 3: {} entries, worst {worst:.3} last-digit units, {bad} outside rounding", t.len());
    assert!(t.len() == 17 * 9 && bad == 0);
}

#[test]
fn limits_born_and_kramers() {
    // Born: g -> (sqrt3/pi) ln((kf+ki)/(kf-ki)) with corrections O(pi eta).
    let (e, w) = (1e10, 3e10);
    let born = 3f64.sqrt() / std::f64::consts::PI * 3f64.ln();
    let g = gaunt_ff(e, w);
    println!("Born limit: expected {born:.10}, computed {g:.10}, tolerance 2e-4 relative");
    assert!((g / born - 1.0).abs() < 2e-4);
    // Kramers: g -> 1 for q_C = w/(eps+w)^{3/2} >> 1, leading term c1 (1+r)/q^{2/3}.
    let (e, w) = (1e-7f64, 1e-6f64);
    let r = e / (e + w);
    let q = w / (e + w).powf(1.5);
    let expect = 1.0 + 0.172_826_036_935_992_7 * (1.0 + r) / q.powf(2.0 / 3.0);
    let g = gaunt_ff(e, w);
    println!("Kramers limit: expected {expect:.9}, computed {g:.9}, tolerance 1e-4");
    assert!((g - expect).abs() < 1e-4);
    // Thermal Born limit at small gamma^2, all u.
    for u in [1e-3, 0.07, 1.0, 10.0] {
        let (a, b) = (gaunt_thermal(u, 1e-10), gaunt_thermal_born(u));
        println!("thermal Born u = {u}: expected {b:.9}, computed {a:.9}, tolerance 1e-4");
        assert!((a / b - 1.0).abs() < 1e-4);
    }
}

#[test]
fn special_functions() {
    // Reference digits come from mpmath at 30 digits: oracle/special.py > special.txt.
    let txt = fs::read_to_string(root().join("crates/ns-micro/oracle/special.txt")).unwrap();
    let (mut wk, mut wg, mut n) = (0.0f64, 0.0f64, 0);
    for l in txt.lines().filter(|l| !l.starts_with('#')) {
        let v: Vec<&str> = l.split_whitespace().collect();
        let f: Vec<f64> = v[1..].iter().map(|s| s.parse().unwrap()).collect();
        n += 1;
        if v[0] == "K" {
            let (a, b) = bessel_k01_scaled(f[0]);
            wk = wk.max((a / f[1] - 1.0).abs()).max((b / f[2] - 1.0).abs());
        } else {
            let scale = f[1].abs().max(1.0);
            wg = wg.max((ln_gamma(f[0]) - f[1]).abs() / scale).max((digamma(f[0]) - f[2]).abs() / f[2].abs().max(1.0));
        }
    }
    println!("{n} points vs mpmath: K0,K1 worst relative {wk:.1e} (tol 5e-15), lnGamma/psi worst {wg:.1e} (tol 2e-14)");
    assert!(n >= 40 && wk < 5e-15 && wg < 2e-14);
    let (x, w) = gauss_legendre(20);
    let s: f64 = x.iter().zip(&w).map(|(x, w)| w * x.powi(38)).sum();
    println!("Gauss-Legendre 20, int x^38: {s:.17} expected {:.17}", 2.0 / 39.0);
    assert!((s - 2.0 / 39.0).abs() < 1e-15);
}

#[test]
fn collocation_and_taylor_branches_agree() {
    // The branch switch sits at 2 eta_i eta_f = 60. Cross it from both sides.
    let (mut worst, mut prev) = (0.0f64, None::<f64>);
    for k in -20..=20 {
        let e = (1.0 / 30.0) * (1.0 + 1e-9 * k as f64);
        let g = gaunt_ff(e, 1e-9 * e);
        if let Some(p) = prev {
            worst = worst.max((g / p - 1.0f64).abs());
        }
        prev = Some(g);
    }
    println!("jump across the branch switch: {worst:.2e}, tolerance 2e-9 (the argument itself moves by 1e-9)");
    assert!(worst < 2e-9);
}

#[test]
fn total_gaunt_matches_vanhoof_table() {
    // Their Table 4: <g>(gamma^2) = int_0^inf e^{-u} <g>(gamma^2, u) du, relative error 1e-5.
    let tex = fs::read_to_string(root().join("refs/vanhoof_2014_gaunt.tex")).unwrap();
    let from = tex.find("\\label{fravgff:tab}").unwrap();
    let body = &tex[from..from + tex[from..].find("\\end{tabular}").unwrap()];
    let mut t = vec![];
    for l in body.lines().filter(|l| l.trim_start().starts_with('$') && l.contains('.')) {
        let c: Vec<f64> = l.trim().trim_end_matches("\\\\").split('&').filter_map(|c| c.replace(['$', ' '], "").parse().ok()).collect();
        t.extend(c.chunks(2).filter(|p| p.len() == 2).map(|p| (p[0], p[1])));
    }
    let total = |g2: f64| {
        trapezoid_line(|x| {
            let u = (x - (-x).exp()).exp();
            (-u).exp() * u * (1.0 + (-x).exp()) * gaunt_thermal(u, g2)
        }, -3.4, 3.75, 1e-9)
    };
    // Exact anchor: Born limit int e^{-u/2} K_0(u/2) du (sqrt3/pi) = 2 sqrt3/pi.
    let born = 2.0 * 3f64.sqrt() / std::f64::consts::PI;
    let mine = total(1e-14);
    println!("total <g>, gamma^2 -> 0: exact 2 sqrt3/pi = {born:.8}, computed {mine:.8}, tolerance 1e-6");
    assert!((mine / born - 1.0).abs() < 1e-6);
    let (mut lo, mut hi) = (f64::MAX, f64::MIN);
    for &(lg, g) in t.iter().filter(|p| [-6.0, -3.0, -1.0, 0.0, 1.0, 4.0, 9.0].contains(&p.0)) {
        let mine = total(10f64.powf(lg));
        println!("  log g2 {lg}: table {g} computed {mine:.7}");
        lo = lo.min(mine / g - 1.0);
        hi = hi.max(mine / g - 1.0);
    }
    println!("total <g> vs van Hoof Table 4 ({} rows parsed): relative difference in [{lo:.1e}, {hi:.1e}], tolerance 3e-5", t.len());
    // Their stated error is "approximately 1e-5". We sit a constant 2.4e-5 above them, while
    // the exact Born anchor holds to 1e-7: recorded as a disagreement, not tuned away.
    assert!(t.len() >= 80 && lo > -3e-5 && hi < 3e-5);
}
