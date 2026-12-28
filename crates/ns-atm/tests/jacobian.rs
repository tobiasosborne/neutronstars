//! The analytic directional derivative of the energy balance against central differences.
use ns_atm::medium::IonisedStub;
use ns_atm::solver::*;
use ns_atm::transfer::*;

fn check(b: f64, vac: bool, theta_deg: f64, conv: Conversion, tol: f64) {
    let med = IonisedStub::new(b, vac);
    let spec = ModelSpec { teff: 4e5, gravity: 1.4e14, theta_bn: theta_deg.to_radians(), column: Extent::SemiInfinite };
    let cfg = SolverConfig { elements: 14, rings: 8, azimuths: 4, nu_order: 3, nu_panels: 0.5, conversion: conv, ..Default::default() };
    let p = Problem::new(&med, None, &spec, &cfg).unwrap();
    let th = p.grey_start();
    let sys = p.systems(&th, None, 1e-12, true);
    let bal = p.balance(&th, &sys);
    let n = th.len();
    for (name, d) in [
        ("smooth", (0..n).map(|i| (0.1 * i as f64).cos()).collect::<Vec<_>>()),
        ("surface node", (0..n).map(|i| if i == 3 { 1.0 } else { 0.0 }).collect()),
        ("mid node", (0..n).map(|i| if i == n / 2 + 1 { 1.0 } else { 0.0 }).collect()),
        ("base", (0..n).map(|i| if i + 2 >= n { 1.0 } else { 0.0 }).collect()),
    ] {
        let j = p.jvp(&th, &sys, &bal.totals.em, &d, 1e-11);
        // fourth-order difference; the mesh topology changes for much larger steps
        let h = 5e-4;
        let f = |s: f64| {
            let t: Vec<f64> = th.iter().zip(&d).map(|(t, d)| t + s * d).collect();
            let sy = p.systems(&t, None, 1e-12, false);
            let b = p.balance(&t, &sy);
            p.rows_at(&b.totals, &bal.totals.em)
        };
        let (a, b, a2, b2) = (f(h), f(-h), f(2.0 * h), f(-2.0 * h));
        let mut worst = (0.0, 0, 0.0, 0.0);
        let scale = j.iter().fold(0.0f64, |a, b| a.max(b.abs()));
        for i in 0..n {
            let fd = (8.0 * (a[i] - b[i]) - (a2[i] - b2[i])) / (12.0 * h);
            let e = (fd - j[i]).abs() / scale;
            if e > worst.0 {
                worst = (e, i, fd, j[i]);
            }
        }
        println!("B={b:?} {name}: scale {scale:.3e} worst row {} central difference {:.6e} jvp {:.6e} rel {:.1e} tol {tol:.0e}", worst.1, worst.2, worst.3, worst.0, b = med_b(b.len(), theta_deg));
        assert!(worst.0 < tol, "{name}");
    }
}
fn med_b(_: usize, t: f64) -> f64 {
    t
}

#[test]
fn jacobian_unmagnetised() {
    check(0.0, false, 0.0, Conversion::None, 1e-5);
}
#[test]
fn jacobian_magnetised_no_vacuum() {
    check(1.5e13, false, 0.0, Conversion::None, 1e-5);
}
#[test]
fn jacobian_magnetised_inclined() {
    check(1.5e13, false, 50.0, Conversion::None, 1e-5);
}
#[test]
fn jacobian_with_resonance() {
    check(1.5e13, true, 0.0, Conversion::Partial, 1e-5);
}

#[test]
#[ignore = "diagnostic: locates the frequencies responsible for a mismatch"]
fn jacobian_per_frequency() {
    for (b, vac) in [(1.5e13, false), (1.5e13, true)] {
        let med = IonisedStub::new(b, vac);
        let spec = ModelSpec { teff: 4e5, gravity: 1.4e14, theta_bn: 0.0, column: Extent::SemiInfinite };
        let cfg = SolverConfig { elements: 14, rings: 8, azimuths: 4, nu_order: 3, nu_panels: 0.5, ..Default::default() };
        let mut p = Problem::new(&med, None, &spec, &cfg).unwrap();
        let th = p.grey_start();
        let n = th.len();
        let full = p.balance(&th, &p.systems(&th, None, 1e-12, true)).totals.em;
        let d: Vec<f64> = (0..n).map(|i| (0.1 * i as f64).cos()).collect();
        for nu in p.nus.clone() {
            p.nus = vec![nu];
            let sys = p.systems(&th, None, 1e-12, true);
            let j = p.jvp(&th, &sys, &full, &d, 1e-11);
            let h = 1e-4;
            let f = |s: f64| {
                let t: Vec<f64> = th.iter().zip(&d).map(|(t, d)| t + s * d).collect();
                p.rows_at(&p.balance(&t, &p.systems(&t, None, 1e-12, false)).totals, &full)
            };
            let (a, c) = (f(h), f(-h));
            let (mut w, mut k) = (0.0, 0);
            for i in 0..n {
                let e = ((a[i] - c[i]) / (2.0 * h) - j[i]).abs();
                if e > w {
                    w = e;
                    k = i;
                }
            }
            let ekev = nu.0 * ns_atm::consts::H / ns_atm::consts::KEV;
            if w > 1e-4 {
                println!("vac {vac} E = {ekev:.6} keV row {k} error {w:.3e} jvp {:.3e}", j[k]);
            }
        }
    }
}

#[test]
#[ignore = "diagnostic: step-size study at single frequencies"]
fn jacobian_steps() {
    let med = IonisedStub::new(1.5e13, true);
    let spec = ModelSpec { teff: 4e5, gravity: 1.4e14, theta_bn: 0.0, column: Extent::SemiInfinite };
    for conv in [Conversion::None, Conversion::Partial] {
    let cfg = SolverConfig { elements: 14, rings: 8, azimuths: 4, nu_order: 3, nu_panels: 0.5, conversion: conv, ..Default::default() };
    let mut p = Problem::new(&med, None, &spec, &cfg).unwrap();
    let th = p.grey_start();
    let n = th.len();
    let full = p.balance(&th, &p.systems(&th, None, 1e-12, true)).totals.em;
    let d: Vec<f64> = (0..n).map(|i| (0.1 * i as f64).cos()).collect();
    for nu in p.nus.clone() {
        let e = nu.0 * ns_atm::consts::H / ns_atm::consts::KEV;
        if ![0.0106, 0.0284, 0.3008].iter().any(|x| (e / x - 1.0f64).abs() < 0.01) {
            continue;
        }
        p.nus = vec![nu];
        let j = p.jvp(&th, &p.systems(&th, None, 1e-12, true), &full, &d, 1e-11);
        for h in [1e-5, 1e-4, 5e-4, 2e-3] {
            let f = |s: f64| {
                let t: Vec<f64> = th.iter().zip(&d).map(|(t, d)| t + s * d).collect();
                p.rows_at(&p.balance(&t, &p.systems(&t, None, 1e-12, false)).totals, &full)
            };
            let (a, c) = (f(h), f(-h));
            let z = f(0.0);
            let e1: Vec<f64> = (0..n).map(|i| (a[i] - c[i]) / (2.0 * h) - j[i]).collect();
            let k = (0..n).max_by(|&i, &k| e1[i].abs().total_cmp(&e1[k].abs())).unwrap();
            println!("vac true {conv:?} E {e:.4} h {h:.0e} row {k} err {:.2e} forward {:.2e} backward {:.2e}", e1[k], (a[k] - z[k]) / h - j[k], (z[k] - c[k]) / h - j[k]);
        }
    }
    }
}
