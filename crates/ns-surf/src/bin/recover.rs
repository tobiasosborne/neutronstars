//! Injection and recovery: synthetic LETG, pn, HST and pulse data drawn from a
//! known star with counting noise and calibration errors, then fitted blind.
//! Usage: recover SPEC MAP N
use ns_surf::consts::*;
use ns_surf::infer::Rng;
use ns_surf::joint::*;
use ns_surf::model::*;
use rayon::prelude::*;
use std::path::Path;

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let j = Joint::load(&root.join("data"), &root.join("../../refs"));
    let (grid, optical) = setup(&a[1], &j, &root.join("../../target/surf-cache"));
    let map = MapChoice::parse(&a[2]);
    let n: u64 = a[3].parse().unwrap();
    let pr = Problem { j: &j, grid: &grid, map, optical, xray_only: false, pins: vec![], timing: false };
    //           lnT   M    R     d      lnB12 lgchi lgL  NH   AV    i    alpha fopt
    let truth = [13.62, 1.4, 12.5, 123.0, 3.2, -2.2, -2.2, 1.4, 0.08, 0.9, 0.05, 1.0];
    let (m, v) = pr.star(&truth);
    let derived = |p: &[f64]| -> Vec<f64> {
        let opz = 1.0 / (1.0 - 2.0 * p[1] * GM_SUN / (p[2] * 1e5 * C_LIGHT * C_LIGHT)).sqrt();
        vec![p[0].exp() * K_B / EV / opz, p[2] * opz / p[3] * 123.0, p[7], p[8]]
    };
    let names = ["kT_pole,inf eV", "R_inf km at 123 pc", "N_H 1e20", "A_V"];
    let runs: Vec<(Vec<f64>, f64, f64)> = (0..n)
        .into_par_iter()
        .map(|s| {
            let syn = j.synthetic(&m, &v, &mut Rng::new(7000 + s));
            let q = Problem { j: &syn, grid: &grid, map, optical, xray_only: false, pins: vec![], timing: false };
            let at_truth = q.eval(&truth, &mut q.work(), false).unwrap().0;
            let (p, c) = q.best_from(5, &[]);
            (derived(&p), c, at_truth)
        })
        .collect();
    let bins = (j.letg.bins + j.pn.bins + 5) as f64;
    let mean = |f: &dyn Fn(&(Vec<f64>, f64, f64)) -> f64| runs.iter().map(f).sum::<f64>() / n as f64;
    println!("{} {map:?}, {n} realisations, {bins} data", grid.label);
    println!("chi^2 at the truth: mean {:.1}, expected {bins} +- {:.1}; at the blind best fit: {:.1}", mean(&|r| r.2), (2.0 * bins / n as f64).sqrt(), mean(&|r| r.1));
    println!("blind fit at least as good as the truth in {} of {n}", runs.iter().filter(|r| r.1 <= r.2 + 0.1).count());
    let t = derived(&truth);
    for (k, name) in names.iter().enumerate() {
        let mu = mean(&|r| r.0[k]);
        let sd = (runs.iter().map(|r| (r.0[k] - mu).powi(2)).sum::<f64>() / (n as f64 - 1.0)).sqrt();
        println!("{name}: injected {:.4}, recovered {mu:.4} +- {sd:.4} per run, bias {:+.2} sigma of the mean", t[k], (mu - t[k]) / (sd / (n as f64).sqrt()));
    }
}
