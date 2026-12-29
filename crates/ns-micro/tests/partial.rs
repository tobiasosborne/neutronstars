//! Partially ionised hydrogen: the atomic table, the ionisation equilibrium and the
//! opacities built on them. All but the last test use a reduced table that takes
//! seconds; `full_table` runs with `--run-ignored all`.
use ns_micro::atoms::*;
use ns_micro::bound::*;
use ns_micro::constants::*;
use ns_micro::hydrogen::{Mesh, Pol, Response, Space, at_rest};
use ns_micro::saha::*;
use ns_micro::*;
use std::f64::consts::PI;
use std::path::Path;

const B: f64 = 1e13;

/// Few proton levels and a short reach: enough for every relation tested here.
fn small() -> Grid {
    Grid { dk: 0.12, e_cut: 45.0, levels: 6, extra: 2, rc_max: 0.8, ..Default::default() }
}
fn atoms(g: &Grid) -> Atoms {
    Atoms::cached(B, g, Path::new(env!("CARGO_TARGET_TMPDIR"))).unwrap()
}
fn micro() -> Micro {
    let c = Config { b: B, matter: Matter::Ionised, non_born: NonBorn::default() };
    Micro::new(c).unwrap().with_atoms(atoms(&small())).unwrap()
}
fn halton(i: usize) -> [f64; 3] {
    [2, 3, 5].map(|b| {
        let (mut f, mut r, mut k) = (1.0, 0.0, i + 1);
        while k > 0 {
            f /= b as f64;
            r += f * (k % b) as f64;
            k /= b;
        }
        r
    })
}

#[test]
fn table_against_the_atom_at_rest() {
    let a = atoms(&small());
    let c = &a.cells[0];
    let g = c.levels.iter().min_by(|x, y| x.e.total_cmp(&y.e)).unwrap();
    // First cell: E(K) = E(0) + K^2/(2 M_perp), so E - K dE/dK / 2 = E(0).
    let e0 = g.e - 0.5 * c.mid * g.de;
    println!("E(K -> 0) = {e0:.6} Ha, atom at rest {:.6}, difference {:+.1e} (tol 1e-4)", -a.e0, e0 + a.e0);
    assert!((e0 + a.e0).abs() < 1e-4);
    // Transverse mass: 1/M_perp <= 1/M, close to it at small K.
    let m = c.mid / g.de;
    println!("transverse mass / total mass = {:.4}", m * ME_MP / (1.0 + ME_MP));
    assert!((1.0..3.0).contains(&(m * ME_MP / (1.0 + ME_MP))));
    // Photoionisation of the slowest cell against the two-dimensional solver.
    let lam = 1.0 / (1.0 + ME_MP);
    let gg = a.gamma / (lam * lam);
    let mesh = Mesh { k: 8, p: 9, h_max: 0.7, r_max: 14.0, ecs: Some((1.5, 0.35)), ..Default::default() };
    let sp = Space::new(gg, 0, false, mesh);
    let e = Space::new(gg, 0, false, Mesh { ecs: None, ..mesh }).bound(1).0[0];
    let z = Response::new(&sp, 0, &Space::new(gg, 0, true, mesh), 0, Pol::Zero, e);
    let i = c.levels.iter().position(|l| l.e == g.e).unwrap();
    for (over, tol) in [(1.0, 0.01), (4.0, 0.01), (12.0, 0.01), (25.0, 0.02)] {
        let w = -g.e + over;
        let s = sections(&a, w)[i][1];
        let t = 4.0 * PI * ALPHA_F * w * z.polarisability(-e + over / lam).im / lam.powi(3) * A0 * A0;
        println!("{over} Ha above threshold: sigma_0 = {s:.4e} cm^2, at rest {t:.4e}, {:+.2} % (tol {} %)", 100.0 * (s / t - 1.0), 100.0 * tol);
        assert!((s / t - 1.0).abs() < tol);
    }
}

#[test]
fn slopes_are_derivatives() {
    // dE/dK of the table against neighbouring midpoints, ground state.
    let a = atoms(&small());
    let low = |c: &Cell| c.levels.iter().map(|l| (l.e, l.de)).min_by(|x, y| x.0.total_cmp(&y.0)).unwrap();
    let mut worst = 0.0f64;
    for w in a.cells.windows(2) {
        let ((e0, d0), (e1, d1)) = (low(&w[0]), low(&w[1]));
        let h = w[1].mid - w[0].mid;
        // Trapezoid rule of the slopes; its error is third order in h.
        worst = worst.max((e1 - e0 - 0.5 * h * (d0 + d1)).abs());
    }
    println!("E(K) against the integral of its slope: worst step {worst:.1e} Ha (tol 0.05)");
    assert!(worst < 0.05);
}

#[test]
fn sum_rules_of_moving_atoms() {
    let a = atoms(&small());
    for (n, c) in a.cells.iter().enumerate().step_by(5) {
        let g = c.levels.iter().min_by(|x, y| x.e.total_cmp(&y.e)).unwrap();
        // Lines and continuum below the end of the basis: a little less than 1.
        let f: f64 = 2.0 * g.poles[1].iter().map(|p| (p.w * p.d2).re).sum::<f64>();
        let d: C = g.poles[1].iter().fold((0.0, 0.0), |s, p| (s.0 + p.d2.re, s.1 + p.d2.im));
        println!("cell {n} K {:.0}: sum f_0 = {f:.4}, sum |z|^2 = {:.5} against <z^2> = {:.5}, Im {:.0e}", c.mid, d.0, g.lz * g.lz, d.1);
        assert!((0.95..1.01).contains(&f) && (d.0 / (g.lz * g.lz) - 1.0).abs() < 2e-3 && d.1.abs() < 1e-10);
    }
}
type C = (f64, f64);

#[test]
fn table_file_round_trip() {
    let g = small();
    let a = atoms(&g);
    let b = Atoms::cached(B, &g, Path::new(env!("CARGO_TARGET_TMPDIR"))).unwrap();
    assert_eq!(format!("{a:?}"), format!("{b:?}"));
}

#[test]
fn electron_gas_limits() {
    // Dilute: eta = ln x + x/sqrt 2, P/(n kT) = 1 + x/(2 sqrt 2) (second virial term).
    let g = electron_gas(1e-3);
    let (e, p) = (1e-3f64.ln() + 1e-3 / 2f64.sqrt(), 1.0 + 1e-3 / 8f64.sqrt());
    println!("dilute: eta {:.10} against {e:.10}, P {:.10} against {p:.10}", g.eta, g.p);
    assert!((g.eta - e).abs() < 1e-6 && (g.p - p).abs() < 1e-6);
    // Degenerate: x = 2 sqrt(eta/pi) (1 - pi^2/(24 eta^2)), P = (2/3) eta (1 + ...).
    let g = electron_gas(20.0);
    let x = 2.0 * (g.eta / PI).sqrt() * (1.0 - PI * PI / (24.0 * g.eta * g.eta));
    println!("degenerate: x = {x:.6} against 20, P/(2 eta/3) = {:.6}", g.p / (2.0 / 3.0 * g.eta));
    assert!((x / 20.0 - 1.0).abs() < 1e-4 && (g.p / (2.0 / 3.0 * g.eta) - 1.0).abs() < 1e-3);
    // deta and Gibbs-Duhem dP = n d mu.
    for x in [0.01, 0.5, 3.0, 12.0] {
        let (a, b, c) = (electron_gas(x * 0.9999), electron_gas(x), electron_gas(x * 1.0001));
        let d = (c.eta - a.eta) / 2e-4;
        let dp = (c.p * 1.0001 - a.p * 0.9999) / 2e-4;
        println!("x {x}: d eta/d ln n {:.7} against {d:.7}; dP {dp:.7} against n d mu {:.7}", b.deta, b.deta);
        assert!((d / b.deta - 1.0).abs() < 1e-7 && (dp / b.deta - 1.0).abs() < 1e-7);
    }
}

#[test]
fn thermodynamic_identities() {
    let s = Saha::new(&atoms(&small()), B);
    let mut worst = [0.0f64; 3];
    for i in 0..60 {
        let h = halton(i);
        let (rho, t) = (10f64.powf(-7.0 + 9.0 * h[0]), 2e5 * (s.t_max / 2e5).powf(h[1]));
        let Ok(b) = s.balance(rho, t) else { continue };
        let e = b.eos;
        // ds/dln rho = -(dP/dT)/rho and du = T ds at fixed volume.
        worst[0] = worst[0].max(((e.s.r * rho * t + e.p.t) / e.p.t).abs());
        worst[1] = worst[1].max(((e.u.t - t * e.s.t) / e.u.t).abs());
        // Carried derivatives against differences.
        let d = 1e-4;
        let v = |r: f64, t: f64| s.balance(r, t).map(|b| [b.eos.p, b.eos.x_ion, b.eos.u, b.eos.s, b.n_h]);
        let (Ok(a), Ok(b), Ok(c), Ok(d1)) = (v(rho * (1.0 + d), t), v(rho * (1.0 - d), t), v(rho, t * (1.0 + d)), v(rho, t * (1.0 - d))) else { continue };
        for (k, y) in v(rho, t).unwrap().iter().enumerate() {
            let scale = y.v.abs().max(y.r.abs()).max(y.t.abs());
            let e = ((a[k].v - b[k].v) / (2.0 * d) - y.r).abs().max(((c[k].v - d1[k].v) / (2.0 * d) - y.t).abs()) / scale;
            worst[2] = worst[2].max(e);
        }
    }
    println!("Maxwell ds/dV = dP/dT: {:.1e} (tol 1e-10); du = T ds: {:.1e} (tol 1e-10); derivatives against differences {:.1e} (tol 1e-5)", worst[0], worst[1], worst[2]);
    assert!(worst[0] < 1e-10 && worst[1] < 1e-10 && worst[2] < 1e-5);
}

#[test]
fn hot_dilute_gas_is_the_ionised_one() {
    let s = Saha::new(&atoms(&small()), B);
    let (rho, t) = (1e-7, s.t_max);
    let (a, b) = (s.balance(rho, t).unwrap().eos, Eos::ionised(rho, t, B));
    // Debye-Hueckel: f = -(2/3) kappa/kT per pair; P gains f/2, u 3f/2, s f/2 per pair.
    let (kt, n) = (KB * t / (2.0 * RY), rho / MH * A0.powi(3));
    let f = -2.0 / 3.0 * (8.0 * PI * n / kt).sqrt() / kt;
    let (kn, ku, ks) = (rho / MH * KB * t, KB * t / MH, KB / MH);
    for (n, x, y) in [("P", a.p.v, b.p.v + 0.5 * f * kn), ("n_e", a.n_e.v, b.n_e.v), ("u", a.u.v, b.u.v + 1.5 * f * ku), ("s", a.s.v, b.s.v + 0.5 * f * ks)] {
        println!("{n}: {x:.8e} against ionised with Debye-Hueckel {y:.8e}, {:+.1e} (tol 1e-6; excess free energy {f:.1e})", x / y - 1.0);
        assert!((x / y - 1.0).abs() < 1e-6);
    }
}

#[test]
fn fast_path_and_derivatives() {
    let m = micro();
    let p = m.partial().unwrap();
    let (mut worst, mut cert, mut dworst) = (0.0f64, 0.0f64, 0.0f64);
    for i in 0..8 {
        let ev = 3.0 * 250f64.powf(halton(i)[2]);
        let nu = ev * EV / H;
        let l = m.line(nu).unwrap();
        let sec = sections(&p.atoms, H * nu / (2.0 * RY));
        cert = cert.max(l.cert);
        for j in 0..12 {
            let h = halton(37 * i + j);
            let (rho, t) = (10f64.powf(-6.0 + 8.0 * h[0]), 2e5 * (p.t_max() / 2.01e5).powf(h[1]));
            let Ok(pt) = m.point(rho, t) else { continue };
            // Exact: every state summed, the same free electrons.
            let share = p.saha.shares(rho, t);
            let s = l.slab(&pt);
            let bal = p.saha.balance(rho, t).unwrap();
            for q in 0..3 {
                let sum: f64 = sec.iter().zip(&share).map(|(x, w)| x[q].max(0.0) * w).sum();
                let e = sum * bal.n_h.v / rho * -(-H * nu / (KB * t)).exp_m1();
                let fast = l.bound_abs(&pt)[q];
                worst = worst.max((fast - e).abs() / s.kappa_abs_a[q]);
            }
            // Carried derivatives against differences of the exact sum.
            let k = |rho: f64, t: f64| {
                let (w, b) = (p.saha.shares(rho, t), p.saha.balance(rho, t).ok()?);
                let f = b.n_h.v / rho * -(-H * nu / (KB * t)).exp_m1();
                Some(std::array::from_fn::<f64, 3, _>(|q| f * sec.iter().zip(&w).map(|(x, w)| x[q].max(0.0) * w).sum::<f64>()))
            };
            let d = 1e-4;
            let (Some(a), Some(b), Some(c), Some(e)) = (k(rho * (1.0 + d), t), k(rho * (1.0 - d), t), k(rho, t * (1.0 + d)), k(rho, t * (1.0 - d))) else { continue };
            // Bound part of the full derivative: subtract the free part.
            let bare = l.free_only();
            let (full, free) = (l.slab_d(&pt), bare.slab_d(&pt));
            for q in 0..3 {
                let y = full.kappa_abs_a[q] - free.kappa_abs_a[q];
                let e = ((a[q] - b[q]) / (2.0 * d) - y.r).abs().max(((c[q] - e[q]) / (2.0 * d) - y.t).abs());
                dworst = dworst.max(e / full.kappa_abs_a[q].v);
            }
        }
    }
    println!("bound absorption, fast against the sum over states: {worst:.1e} of the total (tol 2e-6); certificate {cert:.1e}");
    println!("carried derivatives against differences: {dworst:.1e} of the total (tol 2e-5)");
    assert!(worst < 2e-6 && dworst < 2e-5);
}

#[test]
fn outside_the_domain_is_an_error() {
    let m = micro();
    for (r, t, word) in [(1.0, 1e5, "outside"), (1.0, 5e6, "outside"), (1e-9, 4e5, "outside")] {
        let e = m.point(r, t).unwrap_err().0;
        println!("{e}");
        assert!(e.contains(word));
    }
    let e = m.line(1e18).unwrap_err().0;
    println!("{e}");
    assert!(e.contains("above"));
    let low = Micro::new(Config { b: 1e12, matter: Matter::Partial, non_born: NonBorn::None }).unwrap_err().0;
    println!("{low}");
    assert!(low.contains("needs B"));
}

/// Rows of the sample table of PC03, T = 1e6 K, B = 1e13 G:
/// log R, log P/bar, PV/NkT, U/NkT, S/Nk, ..., x_H, ground-state fraction.
fn pc03() -> Vec<Vec<f64>> {
    let txt = std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/../../refs/potekhin_chabrier_2003_ff_opacity.tex")).unwrap();
    txt.lines()
        .filter(|l| l.starts_with("$") && l.matches('&').count() == 13)
        .map(|l| {
            l.split('&').map(|c| {
                let c: String = c.replace("\\!", "").replace("\\\\", "").replace('$', "").replace("E", "e").split_whitespace().collect();
                c.parse::<f64>().unwrap_or_else(|_| panic!("PC03 table: {c:?}"))
            })
            .collect()
        })
        .collect()
}

#[test]
fn equation_of_state_against_pc03() {
    let s = Saha::new(&atoms(&small()), B);
    let rows = pc03();
    assert_eq!(rows.len(), 12);
    // The reduced table reaches 1e6 K within its stated truncation only.
    let t = 1e6f64.min(s.t_max);
    println!("T = {t:.3e} K");
    let z = HBAR * omega_cp(B) / (KB * t);
    // They count from the bottom of the Landau well with the spin at mid-level.
    let shift = 0.5 * z - 0.5 * z * 5.585_694_689_3 / 2.0;
    for r in rows.iter().filter(|r| r[0] < 2.9) {
        let rho = 10f64.powf(r[0]);
        let b = s.balance(rho, t).unwrap();
        let k = rho / MH * KB * t;
        let (p, u) = (b.eos.p.v / k, b.eos.u.v * rho / k + shift);
        println!("log R {:+.1}: PV/NkT {p:.3} (theirs {:.3}), U/NkT {u:.3} ({:.3}), S/Nk {:.3} ({:.3}), x_H {:.2e} ({:.2e})", r[0], r[2], r[3], b.eos.s.v * rho / k * t, r[4], 1.0 - b.eos.x_ion.v, r[8]);
        if t == 1e6 {
            assert!((p / r[2] - 1.0).abs() < 0.02 && (u - r[3]).abs() < 0.1);
        }
    }
}

#[test]
#[ignore = "computes the full table, minutes"]
fn full_table() {
    let c = Config { b: B, matter: Matter::Partial, non_born: NonBorn::default() };
    let m = Micro::cached(c, Path::new(env!("CARGO_TARGET_TMPDIR"))).unwrap();
    let (mut cert, mut removed) = (0.0f64, 0.0f64);
    for i in 0..40 {
        let ev = 1.0 * 1600f64.powf(i as f64 / 39.0);
        let l = m.line(ev * EV / H).unwrap();
        println!("{ev:.1} eV: cert {:.1e} removed {:.1e}", l.cert, l.removed);
        cert = cert.max(l.cert);
        removed = removed.max(l.removed);
    }
    println!("worst certificate {cert:.1e} (tol 1e-5), worst removed absorption {removed:.1e} (tol 0.05)");
    assert!(cert < 1e-5 && removed < 0.05);
    let _ = at_rest(m.partial().unwrap().atoms.gamma, 0, false, 1, Mesh::default());
}
