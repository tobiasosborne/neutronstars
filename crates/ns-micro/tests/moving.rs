//! Hydrogen moving across the field.
use ns_micro::constants::{ALPHA_F, ME_MP};
use ns_micro::hydrogen::{Mesh, Pol, Response, Space, at_rest};
use ns_micro::linalg::{C64, c64};
use ns_micro::moving::*;
use ns_micro::special::gauss_legendre;
use std::f64::consts::PI;

fn lll(ns: usize) -> Vec<Chan> {
    (0..ns).map(|s| Chan { n: 0, s }).collect()
}
const BOX: ZMesh = ZMesh { p: 8, first: 1.5, ratio: 3.0, h_max: 2.0, z_max: 5.0, ecs: None };

#[test]
fn bessel_and_potentials_match_direct_integrals() {
    // J_l(x) = (1/pi) Int_0^pi cos(l t - x sin t) dt, trapezoid converges exponentially.
    let mut worst = 0.0f64;
    for x in [1e-3, 0.7, 9.0, 60.0, 250.0] {
        let j = bessel_j(30, x);
        for (l, j) in j.iter().enumerate() {
            let n = 600;
            let d = (0..n).map(|i| { let t = 2.0 * PI * i as f64 / n as f64; (l as f64 * t - x * t.sin()).cos() }).sum::<f64>() / n as f64;
            worst = worst.max((j - d).abs());
        }
    }
    println!("J_l, l <= 30, x <= 250: worst absolute error {worst:.1e}, tolerance 1e-13");
    assert!(worst < 1e-13);
    // <s'|-1/|r_0 + R||s> in real space with psi_s = ((x - i y)/sqrt2)^s e^{-rho^2/4}/sqrt(2 pi s!), a_m = 1.
    let (g, r0) = (1.0, 1.7);
    let z = [0.4, 1.3, 6.0];
    let v = potentials(g, &lll(4), r0, &z.map(|z| c64(z, 0.0)));
    let (gx, gw) = gauss_legendre(200);
    let mut k = 0;
    let mut worst = 0.0f64;
    for a in 0..4i32 {
        for b in a..4 {
            for (iz, z) in z.iter().enumerate() {
                let mut s = 0.0;
                for (x, w) in gx.iter().zip(&gw) {
                    let rho = 6.0 * (1.0 + x);
                    let nt = 256;
                    let ang = (0..nt).map(|i| { let t = 2.0 * PI * i as f64 / nt as f64; ((b - a) as f64 * t).cos() / (rho * rho + r0 * r0 + 2.0 * rho * r0 * t.cos() + z * z).sqrt() }).sum::<f64>() * 2.0 * PI / nt as f64;
                    let f = |s: i32| (1..=s).map(f64::from).product::<f64>();
                    s -= 6.0 * w * rho * (0.5 * rho * rho).powf(0.5 * f64::from(a + b)) * (-0.5 * rho * rho).exp() / (2.0 * PI * (f(a) * f(b)).sqrt()) * ang;
                }
                worst = worst.max((v[k][iz].re - s).abs());
            }
            k += 1;
        }
    }
    println!("effective potentials against real-space integrals: worst {worst:.1e}, tolerance 1e-10");
    assert!(worst < 1e-10);
}

#[test]
fn two_shifts_are_one_operator() {
    // The basis centred on the proton and the one centred on the guiding centre share
    // no matrix element, but describe the same atom.
    let g = 4254.4;
    let run = |r0: f64, ns: usize, k: f64| {
        let s = Channels::new(g, &lll(ns), &BOX, r0 * k / g, 1e5).at(k).solve().states(0.0, 1e-9);
        [&s[0], &s[1]].map(|s| [s.e.re, s.chi, s.lperp])
    };
    let mut worst = 0.0f64;
    for k in [60.0, 160.0] {
        let (a, b) = std::thread::scope(|t| { let h = t.spawn(|| run(0.0, 15, k)); (run(1.0, 9, k), h.join().unwrap()) });
        for i in 0..2 {
            println!("K = {k}, state {i}: E = {:.5} and {:.5} Ha, chi {:.4} and {:.4}, l_perp {:.5} and {:.5}", a[i][0], b[i][0], a[i][1], b[i][1], a[i][2], b[i][2]);
            worst = worst.max((a[i][0] - b[i][0]).abs()).max((a[i][2] / b[i][2] - 1.0).abs());
        }
    }
    println!("worst difference {worst:.1e}, tolerance 1e-3");
    assert!(worst < 1e-3);
}

#[test]
fn anticrossings_of_potekhin_1994() {
    // Sect. 3.2, gamma = 1000: |0 0 2>/|0 -1 0> at K = 950 with E = 0.31 Ryd;
    // |0 0 2>/|0 -2 0> at K = 452.8 with E = 0.3807 Ryd.
    let gap = |k: f64, ns: usize, i: usize| {
        let s = Channels::new(1000.0, &lll(ns), &ZMesh::default(), k / 1000.0, 60.0).at(k).solve().states(0.0, 0.05);
        let e: Vec<f64> = s.iter().filter(|s| s.odd == 0 && s.chi > 0.1).map(|s| s.e.re).collect();
        (e[i + 1] - e[i], -(e[i + 1] + e[i])) // Hartree, mean binding in Ry
    };
    let scan = |ks: &[f64], ns: usize, i: usize| {
        let r: Vec<(f64, f64, f64)> = std::thread::scope(|t| {
            let h: Vec<_> = ks.iter().map(|&k| t.spawn(move || { let g = gap(k, ns, i); (k, g.0, g.1) })).collect();
            h.into_iter().map(|h| h.join().unwrap()).collect()
        });
        r.into_iter().min_by(|a, b| a.1.total_cmp(&b.1)).unwrap()
    };
    let a = scan(&[940.0, 945.0, 950.0, 955.0, 960.0], 4, 1);
    let b = scan(&[452.4, 452.8, 453.2, 453.6], 5, 2);
    println!("|002>/|0-10>: closest at K = {} (his 950), E = {:.4} Ry (his 0.31), gap {:.4} Ry (his 0.005)", a.0, a.2, 2.0 * a.1);
    println!("|002>/|0-20>: closest at K = {} (his 452.8), E = {:.4} Ry (his 0.3807), gap {:.1e} Ry (his 1e-4)", b.0, b.2, 2.0 * b.1);
    assert!((a.0 - 950.0).abs() < 6.0 && (a.2 - 0.31).abs() < 0.005);
    assert!((b.0 - 452.8).abs() < 1.0 && (b.2 - 0.3807).abs() < 0.001 && b.1 < 1e-3);
}

#[test]
fn atom_at_rest_agrees_with_the_two_dimensional_solver() {
    // Ground Landau channel only: the deficit is what excited electron levels add.
    let mesh = Mesh { k: 9, p: 8, ..Default::default() };
    for (g, tol) in [(425.44, 6e-3), (4254.4, 1.5e-3), (42544.0, 4e-4)] {
        let m = Channels::new(g, &lll(2), &ZMesh::default(), 0.0, 80.0).at(0.0);
        let s = m.solve().states(20.0, 1e-3);
        for (i, sq) in [0, 1].into_iter().enumerate() {
            let exact = at_rest(g, sq, false, 1, mesh)[0];
            let e = s.iter().filter(|s| s.odd == 0 && s.chi > 1.0).nth(i).unwrap().e.re;
            let bind = exact - sq as f64 * g * ME_MP;
            println!("gamma {g}, s = {sq}: exact {exact:.6}, ground channel {e:.6}, deficit {:.1e} of the binding energy, bound {tol:.0e}", (e - exact) / -bind);
            assert!(e > exact && (e - exact) / -bind < tol);
        }
    }
}

#[test]
fn photoionisation_at_rest_agrees_with_the_two_dimensional_solver() {
    let g = 4254.4;
    let s = Channels::new(g, &lll(3), &ZMesh::default(), 0.0, 80.0).at(0.0).solve();
    let st = s.states(0.0, 1e-3);
    let i = &st[0];
    // The other solver works in units of the reduced mass at the rescaled field.
    let lam = 1.0 / (1.0 + ME_MP);
    let gg = g / (lam * lam);
    let mesh = Mesh { k: 8, p: 9, h_max: 0.7, r_max: 14.0, ecs: Some((1.5, 0.35)), ..Default::default() };
    let sp = Space::new(gg, 0, false, mesh);
    let e = Space::new(gg, 0, false, Mesh { ecs: None, ..mesh }).bound(1).0[0];
    let z = Response::new(&sp, 0, &Space::new(gg, 0, true, mesh), 0, Pol::Zero, e);
    let p = Response::new(&sp, 0, &Space::new(gg, 1, false, mesh), -1, Pol::Plus, e);
    for over in [1.0, 8.0] {
        // Same energy above threshold.
        let a = s.polarisability(i, 0, c64(-i.e.re + over, 0.0)).im;
        let b = z.polarisability(-e + over / lam).im / lam.powi(3);
        // alpha = +1 ends in s = 1, one proton cyclotron quantum higher.
        let wc = g * ME_MP;
        let c = s.polarisability(i, 1, c64(-i.e.re + wc + over, 0.0)).im;
        let d = p.polarisability(-e + over / lam).im / lam.powi(3);
        println!("{over} Ha above threshold: alpha 0 {a:.5e} against {b:.5e} ({:+.2} %), alpha +1 {c:.5e} against {d:.5e} ({:+.2} %)", 100.0 * (a / b - 1.0), 100.0 * (c / d - 1.0));
        assert!((a / b - 1.0).abs() < 0.01 && (c / d - 1.0).abs() < 0.02);
    }
}

#[test]
fn sum_rule_and_decentred_limit() {
    // alpha = 0: sum f = m_e/mu_red at any K, lines plus continuum.
    let g = 4254.4;
    let s = Channels::new(g, &lll(8), &ZMesh { z_max: 10.0, ..Default::default() }, 0.0, 3e4).at(60.0).solve();
    let i = s.states(0.0, 1e-3).remove(0);
    let w = c64(2e4, 0.0);
    let p: C64 = s.polarisability(&i, 0, w) + s.polarisability(&i, 0, -w);
    let f = -4e8 * p.re;
    println!("sum of longitudinal oscillator strengths at K = 60: {f:.5}, expected {:.5}, tolerance 5e-3", 1.0 + ME_MP);
    assert!((f - 1.0).abs() < 5e-3);
    // Sect. 3.3: f -> 2 m_e/m_p for s -> s + 1, alpha = +1, at K >> K_c.
    let k = 3000.0;
    let s = Channels::new(1000.0, &lll(3), &ZMesh::default(), k / 1000.0, 60.0).at(k).solve();
    let i = s.states(0.0, 0.05).remove(0);
    let w0 = 1000.0 * ME_MP;
    // Residue of the pole by a small circle around the cyclotron line.
    let n = 24;
    let res: C64 = (0..n).map(|j| C64::expi(2.0 * PI * j as f64 / n as f64)).fold(C64::default(), |a, u| a + s.polarisability(&i, 1, c64(w0, 0.0) + u * c64(0.02, 0.0)) * u * c64(0.02 / n as f64, 0.0));
    let f = 2.0 * w0 * -res.re;
    println!("decentred atom, gamma 1000, K = {k}: f(+1, s 0 -> 1) = {f:.6e}, limit 2 m_e/m_p = {:.6e}", 2.0 * ME_MP);
    assert!((f / (2.0 * ME_MP) - 1.0).abs() < 0.01);
}

#[test]
fn circular_photoionisation_of_a_moving_atom() {
    // alpha = -1 is forbidden at rest and opened by the motion. The same operator in
    // two bases; the displaced one needs a much higher energy cut.
    let g = 1000.0;
    let run = |r0: f64, ns: usize, cut: f64, k: f64| {
        let s = Channels::new(g, &lll(ns), &ZMesh::default(), r0 * k / g, cut).at(k).solve();
        let i = s.states(0.0, 0.1).into_iter().min_by(|a, b| a.e.re.total_cmp(&b.e.re)).unwrap();
        let w = c64(-i.e.re + 20.0, 0.0);
        [-1, 0, 1].map(|p| 1e6 * s.polarisability(&i, p, w).im)
    };
    let (a, b) = (run(0.0, 8, 200.0, 30.0), run(1.0, 8, 2e3, 30.0));
    let worst = (0..3).map(|i| (a[i] / b[i] - 1.0).abs()).fold(0.0, f64::max);
    println!("K = 30: 10^6 Im P(-1, 0, +1) = {a:.4?} centred, {b:.4?} displaced: worst {worst:.1e}, tolerance 1e-2");
    assert!(worst < 1e-2);
}

/// Cross section in Thomson units of the ground state at `k`, photon energy `ry` (Ry).
fn sigma(s: &Solved, i: &State, pol: i32, ry: f64) -> f64 {
    let w = c64(0.5 * ry, 0.0);
    let p = s.polarisability(i, pol, w) * electron_drift(s.m.gamma, pol, w);
    1.5 * ry * 0.5 * p.im / ALPHA_F.powi(3)
}

#[test]
fn virtual_electron_excitation() {
    // The two-dimensional solver holds all electron Landau levels, the channels only
    // the lowest. The equation of motion supplies the difference to first order in V/w_ce.
    let mut worst = 0.0f64;
    for g in [1000.0, 4254.4] {
        let s = Channels::new(g, &lll(3), &ZMesh::default(), 0.0, 400.0).at(0.0).solve();
        let i = s.states(0.0, 1e-3).remove(0);
        let lam = 1.0 / (1.0 + ME_MP);
        let gg = g / (lam * lam);
        let mesh = Mesh { k: 8, p: 9, h_max: 0.35, r_max: 14.0, ecs: Some((1.5, 0.35)), ..Default::default() };
        let sp = Space::new(gg, 0, false, mesh);
        let e = Space::new(gg, 0, false, Mesh { ecs: None, ..mesh }).bound(1).0[0];
        let p = Response::new(&sp, 0, &Space::new(gg, 1, false, mesh), -1, Pol::Plus, e);
        let z = Response::new(&sp, 0, &Space::new(gg, 0, true, mesh), 0, Pol::Zero, e);
        for over in [1.0, 8.0, 20.0, 40.0, 60.0] {
            let w = c64(-i.e.re + g * ME_MP + over, 0.0);
            let bare = s.polarisability(&i, 1, w);
            let full = (bare * electron_drift(g, 1, w)).im;
            let d = p.polarisability(-e + over / lam).im / lam.powi(3);
            let z = s.polarisability(&i, 0, c64(-i.e.re + over, 0.0)).im / (z.polarisability(-e + over / lam).im / lam.powi(3)) - 1.0;
            println!("gamma {g}, {over} Ha above threshold: alpha +1 lowest electron level {:+.2} %, corrected {:+.2} % of the full solution (tol 2 %); alpha 0 {:+.2} %", 100.0 * (bare.im / d - 1.0), 100.0 * (full / d - 1.0), 100.0 * z);
            worst = worst.max((full / d - 1.0).abs());
        }
    }
    assert!(worst < 0.02);
}

#[test]
fn moving_atom_cross_sections_of_pp97() {
    // `potekhin_pavlov_1997_photoionization` Fig. 3, curves + and -, log10 of the cross
    // section in Thomson units at log10 of the photon energy in Ry, read from the
    // vector graphics by `oracle/figures.py`.
    let fig: Vec<(usize, i32, f64, f64)> = include_str!("../oracle/figures.txt")
        .lines()
        .filter_map(|l| {
            let w: Vec<&str> = l.split_whitespace().collect();
            (w[0] == "pp97" && w[2] != "dashed").then(|| (w[1].parse().unwrap(), if w[2] == "solid" { 1 } else { -1 }, w[4].parse().unwrap(), w[5].parse().unwrap()))
        })
        .collect();
    let c = Channels::new(1000.0, &lll(9), &ZMesh::default(), 0.0, 200.0);
    let (mut worst, mut n) = (0.0f64, 0);
    for (panel, k) in [(0, 20.0), (1, 50.0), (2, 100.0)] {
        let s = c.at(k).solve();
        let i = s.states(0.0, 1e-3).remove(0);
        for pol in [-1, 1] {
            // Above the resonances at threshold.
            let d: Vec<f64> = fig.iter().filter(|f| f.0 == panel && f.1 == pol && (1.4..2.3).contains(&f.2)).map(|f| sigma(&s, &i, pol, 10f64.powf(f.2)).log10() - f.3).collect();
            assert!(d.len() > 4, "K = {k}, alpha = {pol}: {} points", d.len());
            let (lo, hi) = d.iter().fold((9.0f64, -9.0f64), |a, x| (a.0.min(*x), a.1.max(*x)));
            // Their curve for K = 20, alpha = -1 lies 0.1 dex above the K^2 law of
            // perturbation theory drawn from their own K = 50; ours follows the law.
            let tol = if (k, pol) == (20.0, -1) { 0.15 } else if k == 100.0 { 0.08 } else { 0.04 };
            println!("K = {k}, alpha = {pol:+}: {} points, ours - PP97 between {lo:+.3} and {hi:+.3} dex (tol {tol})", d.len());
            worst = worst.max(-lo / tol).max(hi / tol);
            n += d.len();
        }
    }
    println!("{n} points, worst {worst:.2} of the tolerance");
    assert!(worst < 1.0);
}
