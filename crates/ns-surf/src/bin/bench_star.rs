//! Timing of the forward model and of the full likelihood, one thread and many.
use ns_surf::consts::*;
use ns_surf::engine::*;
use ns_surf::joint::*;
use ns_surf::model::*;
use ns_surf::star::*;
use ns_surf::tmap::MapKind;
use rayon::prelude::*;
use std::hint::black_box;
use std::path::Path;
use std::time::Instant;

fn time(name: &str, f: &mut dyn FnMut(usize)) {
    let mut best = f64::INFINITY;
    for _ in 0..7 {
        let t = Instant::now();
        for i in 0..50 {
            f(i);
        }
        best = best.min(t.elapsed().as_secs_f64() / 50.0);
    }
    println!("{name}: {:.1} us", best * 1e6);
}

fn main() {
    println!("load average: {}", std::fs::read_to_string("/proc/loadavg").unwrap_or_default().trim());
    let nu: Vec<f64> = (0..340).map(|i| kev_to_hz(0.001 * 2000f64.powf(i as f64 / 339.0))).collect();
    let map = MapKind::FluxTube { depth: 0.003, chi: 0.003 };
    let mut out = vec![0.0; L_EVEN * nu.len()];
    let geom = |i: usize| Geometry::new(Body::new((1.4 + 1e-4 * i as f64) * GM_SUN / G_NEWTON, 1.3e6));
    time("blackbody star from nothing (lens, maps, deposit, spectrum)", &mut |i| {
        let s = ThermalStar::new(&geom(i), map, 1e13, &nu, None, 12, 16);
        s.moments(9e5, &mut out);
        black_box(&out);
    });
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let j = Joint::load(&root.join("data"), &root.join("../../refs"));
    let (grid, optical) = setup("free", &j, &root.join("../../target/surf-cache"));
    let pr = Problem { j: &j, grid: &grid, map: MapChoice::Tube, optical, xray_only: false, pins: vec![], timing: false };
    let p0 = [13.6, 1.4, 12.5, 123.0, 3.0, -2.0, -2.1, 1.5, 0.07, 0.8, 0.06, 1.0];
    let at = |i: usize| { let mut p = p0; p[0] += 1e-4 * (i % 97) as f64; p[1] += 1e-3 * (i % 89) as f64; p[4] += 1e-3 * (i % 83) as f64; p };
    let mut k = grid.scratch();
    time("condensed star, any (M, R, B): kernel interpolation", &mut |i| {
        grid.at(1.2 + 1e-4 * i as f64, 2e13, &mut k);
        black_box(&k);
    });
    let mut m = vec![0.0; L_EVEN * j.nu.len()];
    time("condensed star: maps and spectrum, all phases", &mut |i| {
        k.moments(8e5 + i as f64, map, 0.56, &mut m);
        black_box(&m);
    });
    let v = View { dilution: 1e-27, n_h20: 1.0, a_v: 0.07, inclination: 0.5, obliquity: 0.1 };
    time("folding, photometry, pulse, chi^2", &mut |_| {
        black_box(j.chi2(&m, &v));
    });
    let mut w = pr.work();
    time("full likelihood, every parameter new", &mut |i| {
        black_box(pr.eval(&at(i), &mut w, false).unwrap().0);
    });
    let mut one = 0.0;
    for n in [1usize, 2, 4, 8, 12] {
        let pool = rayon::ThreadPoolBuilder::new().num_threads(n).build().unwrap();
        let calls = 400 * n;
        let t = Instant::now();
        pool.install(|| (0..calls).into_par_iter().for_each_init(|| pr.work(), |w, i| { black_box(pr.eval(&at(i), w, false).unwrap().0); }));
        let rate = calls as f64 / t.elapsed().as_secs_f64();
        if n == 1 { one = rate; }
        println!("{n:2} threads: {rate:.0} likelihoods/s, speed-up {:.2}, 1e7 in {:.2} h", rate / one, 1e7 / rate / 3600.0);
    }
}
