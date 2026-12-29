//! Posterior of each ensemble family and the committed ensemble table.
//! Usage: posterior STEPS DRAWS SPEC/MAP[@timing]... writes data/ensemble.tsv
use ns_surf::consts::*;
use ns_surf::infer::*;
use ns_surf::joint::*;
use ns_surf::model::*;
use ns_surf::tmap::MapKind;
use std::path::Path;

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let (steps, draws): (usize, usize) = (a[0].parse().unwrap(), a[1].parse().unwrap());
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let cache = root.join("../../target/surf-cache");
    let j = Joint::load(&root.join("data"), &root.join("../../refs"));
    for fam in &a[2..] {
        let (spec, map) = fam.split_once('/').expect("SPEC/MAP");
        let (grid, optical) = setup(spec, &j, &cache);
        let map = MapChoice::parse(map);
        let pr = Problem { j: &j, grid: &grid, map, optical, xray_only: false, pins: vec![], timing: true };
        let free = pr.free_parameters();
        let (best, c0) = pr.best(16);
        // walkers: a ball around the best fit, inside the domain
        let mut r = Rng::new(42);
        let width = [0.01, 0.05, 0.3, 3.0, 0.1, 0.1, 0.1, 0.03, 0.01, 0.1, 0.01, 0.1];
        let nw = 4 * free.len() + 4;
        let mut walkers = Vec::new();
        let mut w = pr.work();
        while walkers.len() < nw {
            let x: Vec<f64> = free.iter().map(|&i| best[i] + width[i] * r.normal()).collect();
            if pr.eval(&pr.expand(&best, &free, &x), &mut w, false).is_some_and(|v| v.0 < c0 + 60.0) {
                walkers.push(x);
            }
        }
        let logp = |x: &[f64]| {
            thread_local!(static W: std::cell::RefCell<Option<Work>> = const { std::cell::RefCell::new(None) });
            W.with(|w| {
                let mut w = w.borrow_mut();
                let w = w.get_or_insert_with(|| pr.work());
                pr.eval(&pr.expand(&best, &free, x), w, false).map_or(f64::NEG_INFINITY, |v| -0.5 * v.0)
            })
        };
        let t = std::time::Instant::now();
        let (chain, acc) = stretch_sampler(&logp, walkers, steps, steps / 3, 10, 7);
        let n = chain.len();
        println!("== {fam}: {} | best chi^2 {c0:.1}, mean {:.1}; {} likelihoods in {:.0} s, acceptance {acc:.2}", grid.label, -2.0 * chain.iter().map(|c| c.1).sum::<f64>() / n as f64, steps * nw, t.elapsed().as_secs_f64());
        println!("{}", pr.report(&best));
        // split-chain check: first against second half
        let show = |name: &str, f: &dyn Fn(&[f64]) -> f64| {
            let v: Vec<f64> = chain.iter().map(|c| f(&pr.expand(&best, &free, &c.0))).collect();
            let q = |s: &[f64], p: f64| quantile(&mut s.to_vec(), p);
            println!("   {name:14} {:9.4} [{:9.4}, {:9.4}] halves {:9.4} {:9.4}", q(&v, 0.5), q(&v, 0.16), q(&v, 0.84), q(&v[..n / 2], 0.5), q(&v[n / 2..], 0.5));
        };
        let opz = |p: &[f64]| (1.0 - 2.0 * p[1] * GM_SUN / (p[2] * 1e5 * C_LIGHT * C_LIGHT)).powf(-0.5);
        for &i in &free {
            show(NAMES[i], &|p| p[i]);
        }
        show("kT_pole,inf eV", &|p| p[0].exp() * K_B / EV / opz(p));
        show("R_inf km", &|p| p[2] * opz(p));
        show("B_pole 1e13", &|p| p[4].exp() / 10.0);
        // draws for the table
        for d in 0..draws {
            let c = &chain[(d * 2 + 1) * n / (2 * draws)];
            let p = pr.expand(&best, &free, &c.0);
            let (_, o) = pr.eval(&p, &mut w, false).unwrap();
            let (m, p1, p2) = match pr.map_kind(&p) {
                MapKind::Uniform => ("uniform", 0.0, 0.0),
                MapKind::Slab { chi } => ("slab", 0.0, chi),
                MapKind::FluxTube { depth, chi } => ("tube", depth, chi),
                MapKind::Caps { edge, cold } => ("caps", edge, cold),
            };
            let (surf, y) = spec.split_once('@').map_or((spec.to_string(), 0.0), |(b, k)| (format!("{b}+H"), COLUMNS[k.parse::<usize>().unwrap()]));
            println!(
                "ROW\t{spec}-{m}-{d:02}\t{c0:.2}\t{}\t{:.5}\t{:.4}\t{:.3}\t{:.5e}\t{:.6e}\t{m}\t{p1:.6}\t{p2:.6e}\t{:.5}\t{:.5}\t{surf}\t1\t{y:.3e}\t{:.4e}\t{:.4}\t{:.2}\t{:.2}",
                free.len(), p[1], p[2], p[3], p[4].exp() * 1e12, p[0].exp(), p[9], p[10], p[7] * 1e20, p[8], -2.0 * c.1, o.chi.hst
            );
        }
    }
}
