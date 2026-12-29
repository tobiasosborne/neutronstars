//! Solve the table of equilibrium hydrogen layers, one file per field node.
//! Usage: layer_table NAME DIR [NODE,NODE,...]   (existing files are kept;
//! default: every node, fields near the spin-down value first)
//! NAME: BASE-MATTER, free|fixed for the ions of the iron, partial|ionised for
//! the hydrogen.
//!        layer_table check NAME DIR   fluxes between the nodes against
//! direct solutions on a finer mesh
use ns_surf::atmos::*;
use ns_surf::surfaces::Condensed;
use ns_atm::ionised::IonisedMicro;
use ns_atm::medium::Medium;
use ns_atm::solver::*;
use ns_surf::consts::*;
use ns_surf::partial::*;
use ns_surf::quad::gauss_on;
use rayon::prelude::*;
use std::path::Path;

/// Flux errors of the table, in ln F, at conditions between its nodes.
fn held_out(t: &LayerTable, base: &Condensed, name: &str) {
    let e = [0.0026, 0.0045, 0.0088, 0.03, 0.2, 0.3, 0.45, 0.7, 1.0];
    let nu: Vec<f64> = e.iter().map(|e| kev_to_hz(*e)).collect();
    let (lo, r, n) = t.axis_b;
    // field in units of node steps from the bottom of the table
    let mut cases = vec![];
    for (x, th, te) in [(0.5, 0.2, 4.0e5), (0.5, 0.95, 3.2e5), (1.5, 0.55, 4.5e5), (n as f64 - 1.5, 1.3, 7.8e5)] {
        cases.extend((0..TABLE_Y.len()).map(|iy| (lo * r.powf(x), th, te, iy)));
    }
    let mut meds: Vec<(f64, Box<dyn Medium>)> = vec![];
    for (b, _, te, _) in &cases {
        if meds.iter().all(|m| m.0 != *b) {
            meds.push((*b, medium(name, *b, &[*te], &nu)));
        }
    }
    println!("ln(table/direct) of the flux, X+O, at {e:?} keV");
    let rows: Vec<(String, f64, f64)> = cases
        .par_iter()
        .map(|&(b, th, te, iy)| {
            let (med, iron) = (&*meds.iter().find(|m| m.0 == b).unwrap().1, CondensedBase::new(base, b));
            let spec = ModelSpec { teff: te, gravity: TABLE_G, theta_bn: th, column: Extent::Finite(TABLE_Y[iy]) };
            let cfg = SolverConfig { tol: 1e-4, elements: 28, rings: 8, parallel: false, ..Default::default() };
            let atm = solve(med, Some(&iron), &spec, &cfg).unwrap_or_else(|e| panic!("held_out: {spec:?}: {e}"));
            let mut f = vec![0.0; nu.len()];
            let mut m = vec![0.0; TABLE_Y.len() * nu.len() * 2];
            for (mu, w) in gauss_on(10, 0.0, 1.0) {
                for (phi, v) in gauss_on(8, 0.0, std::f64::consts::PI) {
                    t.modes(&nu, &[te], b, th, mu, phi, &mut m);
                    f.iter_mut().enumerate().for_each(|(i, f)| *f += 2.0 * w * v * mu * (m[(iy * nu.len() + i) * 2] + m[(iy * nu.len() + i) * 2 + 1]));
                }
            }
            let d: Vec<f64> = nu.iter().zip(&f).map(|(n, f)| (f * planck_nu(*n, HARD[iy] * te) / atm.flux(med, Some(&iron), *n)).ln()).collect();
            // directions, both modes together, against the exact rays of lane atm
            let dirs = [(0.95, 0.5), (0.7, 2.6), (0.45, 1.3), (0.2, 0.2), (0.08, 2.0)];
            let mut dir2 = 0.0;
            for (i, n) in nu.iter().enumerate() {
                let want = atm.emergent(med, Some(&iron), *n, &dirs).unwrap();
                for (d, w) in dirs.iter().zip(want) {
                    t.modes(&nu, &[te], b, th, d.0, d.1, &mut m);
                    let k = (iy * nu.len() + i) * 2;
                    dir2 += ((m[k] + m[k + 1]) * planck_nu(*n, HARD[iy] * te) / (w[0] + w[1])).ln().powi(2) / (nu.len() * dirs.len()) as f64;
                }
            }
            let row = format!("B {b:.3e} theta {th:.2} T_eff {te:.1e} y {:4}: {}", TABLE_Y[iy], d.iter().map(|x| format!("{x:+.4}")).collect::<Vec<_>>().join(" ")) + &format!(" | rays rms {:.4}", dir2.sqrt());
            (row, d.iter().fold(0.0f64, |s, x| s + x * x / d.len() as f64), d.iter().fold(0.0f64, |s, x| s.max(x.abs())))
        })
        .collect();
    rows.iter().for_each(|r| println!("{}", r.0));
    let rms = (rows.iter().map(|r| r.1).sum::<f64>() / rows.len() as f64).sqrt();
    println!("rms {rms:.4}, worst {:.4}", rows.iter().fold(0.0f64, |s, r| s.max(r.2)));
}

/// The hydrogen at field `b`, prepared for the solver at temperatures `teff` and for `nu`.
fn medium(name: &str, b: f64, teff: &[f64], nu: &[f64]) -> Box<dyn Medium> {
    if name.ends_with("-ionised") {
        return Box::new(IonisedMicro::new(b, true));
    }
    let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../target/atoms");
    let m = PartialMicro::new(b, true, &dir);
    let file = dir.join(format!("bound-{b:.4e}.bin"));
    m.load(&file);
    let y = TABLE_Y[TABLE_Y.len() - 1];
    let mut f: Vec<f64> = teff.iter().flat_map(|t| solver_frequencies(b, *t, y, &layer_config(), 1)).collect();
    f.extend_from_slice(nu);
    m.prepare(&f);
    m.save(&file);
    Box::new(m)
}

fn main() {
    let mut a: Vec<String> = std::env::args().skip(1).collect();
    let check = a[0] == "check";
    if check {
        a.remove(0);
    }
    let (ions, _) = LayerTable::parse(&a[0]);
    let dir = Path::new(&a[1]);
    let base = Condensed::iron(ions, 1.0);
    if check {
        return held_out(&LayerTable::load(dir, &a[0]), &base, &a[0]);
    }
    std::fs::create_dir_all(dir).unwrap();
    let order: Vec<usize> = match a.get(2) {
        Some(list) => list.split(',').map(|n| n.parse().unwrap_or_else(|_| panic!("layer_table: node {n}"))).collect(),
        None => {
            let mut o: Vec<usize> = (0..TABLE_B.2).collect();
            o.sort_by_key(|i| (*i as i64 - 7).abs());
            o
        }
    };
    assert!(order.iter().all(|i| *i < TABLE_B.2), "layer_table: nodes {order:?}, the table has {}", TABLE_B.2);
    for ib in order {
        let path = dir.join(format!("{}_{ib:02}.slab", a[0]));
        if LayerTable::load_slab(&path).is_some() {
            continue;
        }
        let t = std::time::Instant::now();
        let b = TABLE_B.0 * TABLE_B.1.powi(ib as i32);
        let temps: Vec<f64> = (0..TABLE_T.2).map(|i| TABLE_T.0 * TABLE_T.1.powi(i as i32)).collect();
        let med = medium(&a[0], b, &temps, &table_frequencies(b));
        println!("B node {ib}: medium ready after {:.0} s", t.elapsed().as_secs_f64());
        let v = LayerTable::solve_slab(ib, &base, &*med, &|s| println!("  {s}"));
        LayerTable::save_slab(&path, &v);
        println!("B node {ib} ({b:.3e} G) in {:.0} s", t.elapsed().as_secs_f64());
    }
}
