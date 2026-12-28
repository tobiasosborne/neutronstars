//! Hydrogen in a magnetic field: energies, dipole response, photoionisation.
use ns_micro::constants::ALPHA_F;
use ns_micro::hydrogen::*;
use std::f64::consts::PI;

/// Ruder et al. 1994, Table A1.2: rows `beta value/bound ...`, energies in -Ry.
fn ruder(first: usize, last: usize) -> Vec<(f64, Vec<(f64, f64)>)> {
    let txt = std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/../../refs/ruder_1994_atoms_strong_B.txt")).unwrap();
    let mut out = vec![];
    for l in txt.lines().skip(first - 1).take(last - first + 1) {
        // OCR variants: "1x10 1", "1.5x101", "5x10 2", "1x103"
        let t = l.trim();
        let Some((beta, rest)) = t.split_once("   ") else { continue };
        let b = beta.replace(' ', "");
        let beta = if let Some((m, e)) = b.split_once("x10") {
            match (m.parse::<f64>(), e.parse::<i32>()) { (Ok(m), Ok(e)) => m * 10f64.powi(e), _ => continue }
        } else if let Ok(v) = b.parse() { v } else { continue };
        let mut e = vec![];
        for tok in rest.split_whitespace().filter(|t| t.contains('.')) {
            let (a, hi) = tok.split_once('/').unwrap_or((tok, ""));
            let Ok(v) = a.parse::<f64>() else { continue };
            let ulp = 10f64.powi(-(a.split_once('.').unwrap().1.len() as i32));
            // "9.4531/50": bounds share the leading digits.
            let v2 = if hi.is_empty() { v } else { format!("{}{hi}", &a[..a.len().saturating_sub(hi.len())]).parse().unwrap_or(v) };
            e.push((v.min(v2) - 0.51 * ulp, v.max(v2) + 0.51 * ulp));
        }
        if !e.is_empty() { out.push((beta, e)) }
    }
    out
}

/// Rows of one Ruder table against the solver. Returns (compared, misses).
fn compare(name: &str, lines: (usize, usize), am: usize, odd: bool, want: usize) -> (usize, Vec<String>) {
    let (mut n, mut bad, mut worst) = (0, vec![], 0.0f64);
    for (beta, e) in ruder(lines.0, lines.1).iter().filter(|r| r.0 >= 1.0 && r.0 <= 1000.0) {
        let mine = Space::new(2.0 * beta, am, odd, Mesh { k: 9, p: 8, ..Default::default() }).bound(want).0;
        for (j, &(lo, hi)) in e.iter().enumerate().take(want) {
            let v = -2.0 * mine[j];
            n += 1;
            // Their entries are variational, so a miss can only be on the bound side.
            assert!(v > lo - 1e-7, "Table {name}, beta {beta}, state {j}: {v:.8} less bound than printed {lo:.8}");
            if v > hi {
                worst = worst.max(v - hi);
                bad.push(format!("Table {name}, beta {beta}, state {j}: printed [{lo:.7}, {hi:.7}], computed {v:.7}"));
            }
        }
    }
    assert!(worst < 3e-6, "Table {name}: {worst:.1e} Ry above the printed upper bound");
    (n, bad)
}

#[test]
fn energies_match_ruder_a_even() {
    let (n, bad) = compare("A1.2a (m = 0, +)", (9440, 9482), 0, false, 3);
    println!("{n} energies, {} outside the printed interval\n{}", bad.len(), bad.join("\n"));
    // 2s0 at beta = 1: they print 0.3478880 from 24 coupled channels. Their number is
    // a variational bound and ours lies 1.4e-6 Ry lower, stable to 1e-10 under mesh changes.
    assert!(n >= 50 && bad.len() == 1 && bad[0].contains("beta 1, state 1"));
}

#[test]
fn energies_match_ruder_other_tables() {
    let (mut n, mut bad) = (0, vec![]);
    for (name, lines, am, odd) in [("A1.2b (m = 0, -)", (9597, 9646), 0, true), ("A1.2c (m = -1, +)", (9707, 9757), 1, false), ("A1.2e (m = -2, +)", (9925, 9975), 2, false)] {
        let (k, b) = compare(name, lines, am, odd, 1);
        println!("Table {name}: {k} energies, {} outside", b.len());
        n += k;
        bad.extend(b);
    }
    println!("{n} energies\n{}", bad.join("\n"));
    assert!(n >= 45 && bad.len() <= 4);
}

#[test]
fn energies_match_the_gaussian_oracle() {
    let txt = include_str!("../oracle/hydrogen.txt");
    let (mut n, mut worst) = (0, 0.0f64);
    for l in txt.lines().filter(|l| !l.starts_with('#')) {
        let v: Vec<f64> = l.split_whitespace().map(|x| x.parse().unwrap()).collect();
        let e = Space::new(v[0], v[1] as usize, v[2] == 1.0, Mesh { k: 14, ..Default::default() }).bound(1).0[0];
        println!("gamma {} |m| {} odd {}: oracle {:.12}, computed {e:.12} Ha, difference {:.1e} Ry", v[0], v[1], v[2], v[4], 2.0 * (e - v[4]));
        worst = worst.max(2.0 * (e - v[4]).abs());
        n += 1;
    }
    println!("worst {worst:.1e} Ry, tolerance 1e-9 Ry");
    assert!(n == 7 && worst < 1e-9);
}

#[test]
fn energies_converge_to_1e_8_ry() {
    // Two unrelated discretisations at B = 1e11, 1e13, 1e14 G; tightly bound s = 0, 1, 3.
    let mut worst = 0.0f64;
    for gamma in [42.54, 4254.4, 42544.0] {
        for am in [0, 1, 3] {
            let a = Space::new(gamma, am, false, Mesh { k: 11, p: 8, r_max: 40.0, w: 46.0, ..Default::default() }).bound(1).0[0];
            let b = Space::new(gamma, am, false, Mesh { k: 14, p: 10, ratio: 2.4, r_first: 0.7, w: 50.0, r_max: 50.0, ..Default::default() }).bound(1).0[0];
            println!("gamma {gamma} s = {am}: {:.10} and {:.10} Ry, difference {:.1e}", -2.0 * a, -2.0 * b, 2.0 * (a - b));
            worst = worst.max(2.0 * (a - b).abs());
        }
    }
    println!("worst {worst:.1e} Ry, target 1e-8 Ry");
    assert!(worst < 1e-9);
}

fn ecs(gamma: f64) -> Mesh {
    let w = 42.0;
    let r_star = (2.0 * w / gamma).sqrt();
    Mesh { k: 10, p: 8, r_max: 70.0, w, ecs: Some((r_star.max(2.0), 0.35)), ..Default::default() }
}

#[test]
fn oscillator_strength_sum_rules() {
    // Thomas-Reiche-Kuhn for each cyclic component: <[d^+, [H, d]]> = 1, so
    // w^2 [P_a(w) + P_-a(-w)] -> -1 at high frequency, lines and continuum together.
    // Averaging over the sign of w removes the O(gamma/w) correction.
    let gamma = 50.0;
    let mesh = ecs(gamma);
    let e = Space::new(gamma, 1, false, Mesh { ecs: None, ..mesh }).bound(1).0[0];
    let i = Space::new(gamma, 1, false, mesh);
    let z = Response::new(&i, -1, &Space::new(gamma, 1, true, mesh), -1, Pol::Zero, e);
    let up = Response::new(&i, -1, &Space::new(gamma, 0, false, mesh), 0, Pol::Minus, e);
    let dn = Response::new(&i, -1, &Space::new(gamma, 2, false, mesh), -2, Pol::Plus, e);
    let w = 3e4;
    for (name, a, b) in [("0", &z, &z), ("-1", &up, &dn), ("+1", &dn, &up)] {
        let s = -0.5 * w * w * (a.polarisability(w) + b.polarisability(-w) + a.polarisability(-w) + b.polarisability(w)).re;
        println!("alpha = {name}: sum of oscillator strengths {s:.6}, expected 1, tolerance 1e-4");
        assert!((s - 1.0).abs() < 1e-4);
    }
}

#[test]
fn photoionisation_does_not_depend_on_the_contour() {
    let gamma = 500.0;
    let e = Space::new(gamma, 0, false, Mesh { ecs: None, ..ecs(gamma) }).bound(1).0[0];
    let sig = |mesh: Mesh, w: f64| {
        let i = Space::new(gamma, 0, false, mesh);
        let z = Response::new(&i, 0, &Space::new(gamma, 0, true, mesh), 0, Pol::Zero, e);
        let p = Response::new(&i, 0, &Space::new(gamma, 1, false, mesh), -1, Pol::Plus, e);
        [z.polarisability(w).im, p.polarisability(w).im]
    };
    let mut worst = 0.0f64;
    // Elements must follow the wavelength of the ejected electron.
    for (over, h, r_max) in [(1.0, 1.5, 25.0), (30.0, 0.7, 11.0)] {
        let w = -e + over;
        let a = sig(Mesh { h_max: h, r_max, k: 8, ..ecs(gamma) }, w);
        let b = sig(Mesh { ecs: Some((3.0, 0.5)), p: 10, h_max: 1.1 * h, r_max, ..ecs(gamma) }, w);
        for (x, y) in a.iter().zip(&b) {
            worst = worst.max((x / y - 1.0).abs());
        }
        println!("w = {w:.3} Ha: Im P = {:.8e}, {:.8e} and {:.8e}, {:.8e}", a[0], a[1], b[0], b[1]);
    }
    println!("worst relative difference {worst:.1e}, tolerance 1e-6");
    assert!(worst < 1e-6);
}

#[test]
fn photoionisation_reaches_the_field_free_cross_section() {
    // gamma -> 0: 1s cross section at threshold and above. Karzas & Latter / Stobbe:
    // sigma = (2^9 pi^2/3) alpha a0^2 (I/w)^4 exp(-4 eta acot eta)/(1 - exp(-2 pi eta)), eta = 1/k.
    let gamma = 0.02;
    let mesh = Mesh { k: 14, p: 9, w: 30.0, r_first: 0.03, ratio: 2.2, h_max: 8.0, r_max: 140.0, ecs: Some((55.0, 0.3)) };
    let i = Space::new(gamma, 0, false, mesh);
    let z = Response::new(&i, 0, &Space::new(gamma, 0, true, mesh), 0, Pol::Zero, -0.5);
    for w in [0.8, 1.2, 2.0] {
        let k = f64::sqrt(2.0 * w - 1.0);
        let eta = 1.0 / k;
        let exact = 512.0 * PI * PI / 3.0 * ALPHA_F * (0.5 / w).powi(4) * (-4.0 * eta * (1.0 / eta).atan()).exp() / (1.0 - (-2.0 * PI * eta).exp());
        // Smooth over the quasi-Landau structure of spacing gamma with a complex frequency-free mean.
        let n = 5;
        let mine = (0..n).map(|j| { let x = w + gamma * (j as f64 / n as f64 - 0.4); 4.0 * PI * ALPHA_F * x * z.polarisability(x).im }).sum::<f64>() / n as f64;
        println!("w = {w} Ha: field-free {exact:.6e} a0^2, computed at gamma = 0.02 {mine:.6e}, ratio {:.4}", mine / exact);
        assert!((mine / exact - 1.0).abs() < 0.03);
    }
}
