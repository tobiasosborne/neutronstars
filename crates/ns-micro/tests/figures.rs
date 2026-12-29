//! Monochromatic opacities against the curves of PC03 Figs. 9 to 11.
//! `oracle/figures.py` reads them from the vector graphics of the paper.
//! Verification targets, never inputs. Slow: `--run-ignored all`.
use ns_micro::constants::*;
use ns_micro::*;
use std::path::Path;

fn curve(fig: &str, panel: usize, style: &str, n: usize) -> Vec<(f64, f64)> {
    let c: Vec<_> = include_str!("../oracle/figures.txt")
        .lines()
        .filter_map(|l| {
            let w: Vec<&str> = l.split_whitespace().collect();
            (w[0] == fig && w[1] == panel.to_string() && w[2] == style && w[3] == n.to_string()).then(|| (w[4].parse().unwrap(), w[5].parse().unwrap()))
        })
        .collect();
    assert!(!c.is_empty(), "{fig} {panel} {style} {n}: no such curve");
    c
}
/// Linear interpolation in the published polyline.
fn at(c: &[(f64, f64)], x: f64) -> f64 {
    c.windows(2).find(|w| w[0].0 <= x && x <= w[1].0).map_or(f64::NAN, |w| if w[1].0 == w[0].0 { w[0].1 } else { w[0].1 + (x - w[0].0) / (w[1].0 - w[0].0) * (w[1].1 - w[0].1) })
}
fn micro(b: f64) -> Micro {
    Micro::cached(Config { b, matter: Matter::Partial, non_born: NonBorn::default() }, Path::new(env!("CARGO_TARGET_TMPDIR"))).unwrap()
}

#[test]
#[ignore = "needs the full atomic table"]
fn figure_10() {
    let m = micro(1e13);
    let ev = [30.0, 45.0, 56.0, 75.0, 100.0, 130.0, 150.0, 200.0, 240.0, 300.0, 400.0, 600.0, 900.0, 1500.0];
    let lines: Vec<Line> = ev.iter().map(|e| m.line(e * EV / H).unwrap()).collect();
    for (n, rho) in [(0, 0.05), (1, 2.0), (2, 50.0)] {
        let p = m.point(rho, 5e5).unwrap();
        println!("rho {rho}, x_H {:.4}", 1.0 - p.eos.x_ion.v);
        for (panel, a, name) in [(0, 2, "+1"), (1, 0, "-1"), (2, 1, " 0")] {
            let c = curve("fig10", panel, "solid", n);
            print!("alpha {name}:");
            for (e, l) in ev.iter().zip(&lines) {
                let s = l.slab(&p);
                let k = (rho * (s.kappa_abs_a[a] + s.sigma_sca[a])).log10();
                print!(" {e:.0}:{k:.2}({:+.2})", k - at(&c, e.log10()));
            }
            println!();
        }
    }
}

/// Weights of all states with those outside the lowest level of each pseudomomentum
/// (the "ground state" of a moving atom) set to zero.
fn ground(m: &Micro, mut s: Vec<f64>) -> Vec<f64> {
    let part = m.partial().unwrap();
    let mut i = 0;
    for c in &part.atoms.cells {
        let low = c.levels.iter().map(|l| l.e).fold(f64::INFINITY, f64::min);
        for l in &c.levels {
            if l.e > low {
                s[i] = 0.0;
            }
            i += 1;
        }
    }
    s
}
/// Atoms in the ground state per nucleus, and all atoms.
fn neutral(m: &Micro, rho: f64, t: f64) -> [f64; 2] {
    let x = 1.0 - m.point(rho, t).unwrap().eos.x_ion.v;
    [x * ground(m, m.partial().unwrap().saha.shares(rho, t)).iter().sum::<f64>(), x]
}
/// Absorption opacity of the ground-state atoms alone, by polarisation.
fn ground_abs(m: &Micro, ev: f64, rho: f64, t: f64) -> [f64; 3] {
    let saha = &m.partial().unwrap().saha;
    let k = saha.balance(rho, t).unwrap().activity.v / rho * -(-ev * EV / (KB * t)).exp_m1();
    let (sec, sh) = (ns_micro::bound::sections(&m.partial().unwrap().atoms, ev * EV / (2.0 * RY)), ground(m, saha.boltzmann(t)));
    std::array::from_fn(|a| k * sec.abs.iter().zip(&sh).map(|(s, w)| s[a] * w).sum::<f64>())
}

#[test]
#[ignore = "needs the full atomic table"]
fn figure_1() {
    // "at $T=5\times 10^5$ K and $B=0$ (dashed lines), $10^{12}$ G (solid lines), and
    // $10^{13.5}$ G (dot-dashed lines)"; the plot says log T = 5.7.
    let m = micro(3.1622776601683795e13); // 10^13.5
    let (ground, all) = (curve("fig1", 0, "dotdash", 2), curve("fig1", 0, "dotdash", 3));
    for lg in [-4.0, -3.0, -2.0, -1.5, -1.0, -0.5, 0.0, 0.5, 1.0, 1.5, 2.0] {
        match std::panic::catch_unwind(|| neutral(&m, 10f64.powf(lg), 10f64.powf(5.7))) {
            Ok(x) => println!(
                "log rho {lg:+.1}: ground {:.4} PC03 {:.4} ({:+.2} dex), all {:.4} PC03 {:.4} ({:+.2} dex)",
                x[0], 10f64.powf(at(&ground, lg)), x[0].log10() - at(&ground, lg), x[1], 10f64.powf(at(&all, lg)), x[1].log10() - at(&all, lg)
            ),
            Err(_) => println!("log rho {lg:+.1}: outside the domain"),
        }
    }
}

#[test]
#[ignore = "needs the full atomic table"]
fn figure_9() {
    // "at $\rho=0.1$ \gcc, $T=10^{5.5}$ K, and $B=2.35\times10^{12}$ G,
    // 12\% of protons are bound in the ground-state H atoms."
    let (rho, t) = (0.1, 10f64.powf(5.5));
    let m = micro(2.35e12);
    let p = m.point(rho, t).unwrap();
    let x = neutral(&m, rho, t);
    println!("ground state {:.4} (PC03 0.12), all atoms {:.4}", x[0], x[1]);
    let ev = [8.0, 11.0, 20.0, 30.0, 45.0, 65.0, 80.0, 100.0, 130.0, 170.0, 210.0, 300.0, 500.0, 800.0, 1300.0];
    let lines: Vec<Line> = ev.iter().map(|e| m.line(e * EV / H).unwrap()).collect();
    for (panel, a, name) in [(0, 2, "+1"), (1, 0, "-1"), (2, 1, " 0")] {
        println!("log10 of the opacity, difference to PC03 in brackets");
        let (all, ion) = (curve("fig9", panel, "solid", 0), curve("fig9", panel, "dotdash", 1));
        for (e, l) in ev.iter().zip(&lines) {
            let s = l.slab(&p);
            let free = l.free_only();
            let f = free.slab(&p);
            let k = [s.kappa_abs_a[a] + s.sigma_sca[a], f.kappa_abs_a[a] + f.sigma_sca[a]].map(f64::log10);
            let r = [at(&all, e.log10()), at(&ion, e.log10())];
            let g = (ground_abs(&m, *e, rho, t)[a] + f.kappa_abs_a[a] + f.sigma_sca[a]).log10();
            println!("alpha {name}, {e:>5} eV: PC03 {:+.2}; all atoms {:+.2} ({:+.2}); ground state only {g:+.2} ({:+.2}); ionised part {:+.2} PC03 {:+.2} ({:+.2})", r[0], k[0], k[0] - r[0], g - r[0], k[1], r[1], k[1] - r[1]);
        }
    }
}

#[test]
#[ignore = "needs the full atomic table"]
fn figure_11() {
    let m = micro(1e13);
    let p = m.point(0.1, 5e5).unwrap();
    let ev = [12.0, 20.0, 30.0, 45.0, 75.0, 100.0, 130.0, 160.0, 200.0, 240.0, 300.0, 500.0, 900.0, 1500.0];
    let lines: Vec<Line> = ev.iter().map(|e| m.line(e * EV / H).unwrap()).collect();
    for (panel, th, x, o) in [(0, 1.0f64, vec![3], vec![4, 5]), (1, 10.0, vec![3], vec![4, 5]), (2, 60.0, vec![3, 4], vec![1, 5])] {
        let join = |style: &str, n: &[usize]| n.iter().flat_map(|&n| curve("fig11", panel, style, n)).collect::<Vec<_>>();
        let c = [join("solid", &x), join("dashed", &o)];
        for (e, l) in ev.iter().zip(&lines) {
            let o = l.eval(&p, th.to_radians().cos());
            let k: [f64; 2] = std::array::from_fn(|j| (o.kappa_abs[j] + o.kappa_sca[j]).log10());
            let r = [at(&c[0], e.log10()), at(&c[1], e.log10())];
            println!("theta {th:>2}, {e:>5} eV: X {:+.2} PC03 {:+.2} ({:+.2}), O {:+.2} PC03 {:+.2} ({:+.2})", k[0], r[0], k[0] - r[0], k[1], r[1], k[1] - r[1]);
        }
    }
}
