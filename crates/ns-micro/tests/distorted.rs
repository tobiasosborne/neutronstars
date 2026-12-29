//! Free-free absorption with the exact motion along the field in each channel.
use ns_micro::constants::ME_MP;
use ns_micro::distorted::*;
use ns_micro::ffmag::coulomb_logs;

#[test]
fn plane_waves_give_the_born_logarithms() {
    // The same code with the potential switched off in the waves is the Born
    // approximation, which `ffmag` evaluates in closed form.
    let g = 4254.4;
    let mut worst = 0.0f64;
    for (w, kt, n) in [(0.1, 0.3, 1), (0.5, 0.3, 2), (3.0, 0.3, 3), (0.07, 1.2, 3), (6.0, 1.2, 8)] {
        let t = std::time::Instant::now();
        let l = logarithms(g, w, &[kt], n, Waves::Plane)[0];
        let (l0, l1) = coulomb_logs(w / kt, g / kt);
        println!("w = {w} Ha, kT = {kt} Ha: L(-1, 0, +1) = {l:.5?}, closed form {l0:.5} and {l1:.5} (tol 5e-3), {:.1?}", t.elapsed());
        worst = worst.max((l[1] / l0 - 1.0).abs()).max((l[0] / l1 - 1.0).abs()).max((l[2] / l1 - 1.0).abs());
    }
    println!("worst relative difference {worst:.1e}; m_e/m_p = {ME_MP:.1e}");
    assert!(worst < 5e-3);
}

#[test]
fn distant_centre_matches_the_bessel_integrals() {
    use ns_micro::linalg::c64;
    use ns_micro::moving::{Chan, potentials};
    let g = 4254.4f64;
    let (rc, z) = (15.0 / g.sqrt(), [0.0, 0.1, 0.7, 30.0]);
    let ch: Vec<Chan> = (0..5).map(|s| Chan { n: 0, s }).collect();
    let a = potentials(g, &ch, rc, &z.map(|z| c64(z, 0.0)));
    let b = distant(g, rc, 5, &z.map(|z| c64(z, 0.0)));
    let mut worst = 0.0f64;
    for (a, b) in a.iter().zip(&b) {
        for i in 0..4 {
            worst = worst.max((a[i].re - b[i].re).abs() / a_scale(rc, z[i]));
        }
    }
    println!("V_NN'(15 a_m, z), N <= 4: worst difference {worst:.1e} of 1/r (tol 1e-9)");
    assert!(worst < 1e-9);
}
fn a_scale(r: f64, z: f64) -> f64 {
    1.0 / r.hypot(z)
}

#[test]
fn free_pairs_match_the_box() {
    // `oracle/distorted.py`: diagonalisation in a box of sines, sums over E > 0.
    // Columns: r_c, kT, w, Born S0 S1, free S0 S1, bound S0 S1.
    let g = 4254.4;
    let mut worst = [0.0f64; 2];
    for l in include_str!("../oracle/distorted.txt").lines().filter(|l| !l.starts_with('#')) {
        let v: Vec<f64> = l.split_whitespace().map(|x| x.parse().unwrap()).collect();
        let (b, f) = (born_pairs(g, v[0], v[2], &[v[1]])[0], free_pairs(g, v[0], v[2], &[v[1]], 1, Waves::Distorted, 0.0)[0]);
        let e = [b[0] / v[3] - 1.0, b[1] / v[4] - 1.0, f[1] / v[5] - 1.0, f[2] / v[6] - 1.0];
        println!("r_c {} kT {} w {}: Born {:.4e} {:.4e} ({:+.1e} {:+.1e}); free {:.4e} {:.4e} ({:+.1e} {:+.1e}); free/Born {:.3} {:.3}", v[0], v[1], v[2], b[0], b[1], e[0], e[1], f[1], f[2], e[2], e[3], f[1] / b[0], f[2] / b[1]);
        worst[0] = worst[0].max(e[0].abs()).max(e[1].abs());
        worst[1] = worst[1].max(e[2].abs()).max(e[3].abs());
    }
    println!("worst relative difference: Born {:.1e} (tol 5e-3), free pairs {:.1e} (tol 0.02)", worst[0], worst[1]);
    assert!(worst[0] < 5e-3 && worst[1] < 0.02);
}

/// `[a]`: `Int r_c dr_c S_a` over the bound states of `cells`, at `w`, `kt`.
fn bound_part(cells: Vec<Distant>, w: f64, kt: f64) -> [f64; 2] {
    // A table with ln = 0 everywhere returns 1 plus the distant states.
    let p = Pairs { seam: 1.0, w: [0.9 * w, 1.1 * w], kt: [0.9 * kt, 1.1 * kt], c: vec![0.0; 1280], far: cells };
    p.at(w).eval(kt).map(|x| x - 1.0)
}

#[test]
fn the_trace_over_distant_pairs_matches_the_box() {
    // `oracle/distorted.py far`: the box summed over all states and over the distances
    // 3 a0 < r_c < 5 w^(-2/3), relative to Born.
    let g = 4254.4;
    let mut worst = 0.0f64;
    let h = 0.025;
    let radius = |i: usize| 3.0 * (h * (2 * i + 1) as f64).exp();
    let cells: Vec<Vec<Distant>> = std::thread::scope(|s| {
        let n = 42;
        let jobs: Vec<_> = (0..3).map(|t| s.spawn(move || (t * n / 3..(t + 1) * n / 3).map(|i| distant_states(g, radius(i), h)).collect::<Vec<_>>())).collect();
        jobs.into_iter().flat_map(|j| j.join().unwrap()).collect()
    });
    for l in include_str!("../oracle/distorted_far.txt").lines().filter(|l| !l.starts_with('#')) {
        let v: Vec<f64> = l.split_whitespace().map(|x| x.parse().unwrap()).collect();
        let (kt, w) = (v[0], v[1]);
        let n = ((5.0 * w.powf(-2.0 / 3.0) / 3.0).ln() / (2.0 * h)).round() as usize;
        let (mut born, mut all) = ([0.0; 2], bound_part(cells[..n].concat(), w, kt));
        for i in 0..n {
            let rc = radius(i);
            let f = free_pairs(g, rc, w, &[kt], 1, Waves::Distorted, CHI_FAR)[0];
            let b = born_pairs(g, rc, w, &[kt])[0];
            for j in 0..2 {
                born[j] += 2.0 * h * rc * rc * b[j];
                all[j] += 2.0 * h * rc * rc * f[1 + j];
            }
        }
        for j in 0..2 {
            let r = all[j] / born[j];
            println!("kT {kt} w {w} |a| = {j}: all pairs/Born {r:.3}, box {:.3} ({:+.1} %)", v[2 + j], 100.0 * (r / v[2 + j] - 1.0));
            worst = worst.max((r / v[2 + j] - 1.0).abs());
        }
    }
    println!("worst {worst:.3} (tol 0.08; the box smears photon energies by 12 %)");
    assert!(worst < 0.08);
}

#[test]
fn classical_orbits_continue_the_quantum_ones() {
    // Around the distance where one replaces the other, 9 to 16 a0.
    let g = 4254.4;
    let mut worst = 0.0f64;
    for (w, kt) in [(0.02, 1.27), (0.04, 0.6), (0.1, 1.27), (0.3, 3.0)] {
        let (mut q, mut c) = ([0.0; 2], [0.0; 2]);
        let h = 0.5 * (16f64 / 9.0).ln() / 12.0;
        for i in 0..12 {
            let rc = 9.0 * (h * (2 * i + 1) as f64).exp();
            let bound = bound_part(distant_states(g, rc, h), w, kt);
            let (t, below) = trapped_pairs(g, rc, w, &[kt]);
            let f = |b: f64| free_pairs(g, rc, w, &[kt], 1, Waves::Distorted, b)[0];
            let (fq, fc) = (f(CHI_FAR), f(below));
            for j in 0..2 {
                q[j] += 2.0 * h * rc * rc * fq[1 + j] + bound[j];
                c[j] += 2.0 * h * rc * rc * (fc[1 + j] + t[0][j]);
            }
        }
        for j in 0..2 {
            println!("w {w} kT {kt} |a| = {j}: quantum {:.4e}, classical {:.4e} ({:+.1} %)", q[j], c[j], 100.0 * (c[j] / q[j] - 1.0));
            worst = worst.max((c[j] / q[j] - 1.0).abs());
        }
    }
    println!("worst {worst:.3} (tol 0.15)");
    assert!(worst < 0.15);
}

#[test]
fn distant_states_match_the_box() {
    // The bound columns of `oracle/distorted.txt`: initial states with E < 0, here those
    // above the cut in binding energy plus the continuation of the free pairs.
    let g = 4254.4;
    let mut worst = 0.0f64;
    for l in include_str!("../oracle/distorted.txt").lines().filter(|l| !l.starts_with('#')) {
        let v: Vec<f64> = l.split_whitespace().map(|x| x.parse().unwrap()).collect();
        if v[0] < 0.5 {
            continue; // belongs to the atomic table
        }
        let (rc, kt, w) = (v[0], v[1], v[2]);
        let f = |below: f64| free_pairs(g, rc, w, &[kt], 1, Waves::Distorted, below)[0];
        let (f0, f1) = (f(0.0), f(CHI_FAR));
        let mut s = [f1[1] - f0[1], f1[2] - f0[2]];
        for d in distant_states(g, rc, 1e-6) {
            for (a, s) in s.iter_mut().enumerate() {
                *s += (-d.e / kt).exp() / std::f64::consts::PI * d.poles[a].iter().map(|p| (p.d2 / (p.w - ns_micro::linalg::c64(w, 0.0))).im).sum::<f64>();
            }
        }
        // Relative to everything that absorbs at this distance.
        let e = [(s[0] - v[7]) / (v[5] + v[7]), (s[1] - v[8]) / (v[6] + v[8])];
        println!("r_c {rc} kT {kt} w {w}: S_0 {:.4e} box {:.4e} ({:+.2} % of all pairs), S_1 {:.4e} box {:.4e} ({:+.2} %)", s[0], v[7], 100.0 * e[0], s[1], v[8], 100.0 * e[1]);
        worst = worst.max(e[0].abs()).max(e[1].abs());
    }
    println!("worst difference {worst:.4} (tol 0.005)");
    assert!(worst < 0.005);
}

#[test]
fn pair_table_against_direct() {
    let g = 4254.4;
    // The full range 0.01 to 60 Ha was checked once (3.3e-4); photons of a few Hartree
    // reach less far and keep this test short.
    let (w, kt) = ([3.0, 40.0], [0.9, 6.0]);
    let mut p = Pairs::new(g, 1.0, w, kt);
    // The distant bound states are summed at every photon energy, not interpolated.
    let far = std::mem::take(&mut p.far);
    let mut worst = 0.0f64;
    for (x, y) in [(0.13, 0.7), (0.41, 0.2), (0.77, 0.55)] {
        let (w, t) = (w[0] * (w[1] / w[0]).powf(x), kt[0] * f64::powf(kt[1] / kt[0], y));
        let (r, [n, d]) = (p.at(w).eval(t), Pairs::smooth(g, 1.0, w, &[t]));
        let e = [0, 1].map(|a| r[a] * d[0][a] / n[0][a] - 1.0);
        println!("w {w:.3} kT {t:.3}: ratio to Born {r:.5?}, against direct {e:.1?}");
        worst = worst.max(e[0].abs()).max(e[1].abs());
    }
    println!("{} distant states; worst {worst:.1e} (tol 2e-3)", far.len());
    assert!(worst < 2e-3);
}
