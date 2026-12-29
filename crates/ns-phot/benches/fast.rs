//! Cost of one full multi-band evaluation. Plain timing loop: medians of many batches,
//! robust against the other jobs on the machine.
use ns_phot::*;
use std::hint::black_box;
use std::path::Path;
use std::time::Instant;

fn median_ns(mut f: impl FnMut(usize)) -> f64 {
    let batch = 2000;
    let mut t: Vec<f64> = (0..201)
        .map(|b| {
            let s = Instant::now();
            for i in 0..batch {
                f(b * batch + i);
            }
            s.elapsed().as_secs_f64() * 1e9 / batch as f64
        })
        .collect();
    t.sort_by(f64::total_cmp);
    t[100]
}

fn main() {
    let refs = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../refs");
    let h = R5Harness::load(&refs).unwrap();
    let t0 = Instant::now();
    let fast = h.fast_smooth().unwrap();
    println!("compile {:.0} ms, {} nodes, {} bands, load {}", t0.elapsed().as_secs_f64() * 1e3,
        fast.nodes_hz().len(), fast.bands(), std::fs::read_to_string("/proc/loadavg").unwrap_or_default().trim());
    let spectra: Vec<Vec<f64>> = (0..64)
        .map(|i| fast.nodes_hz().iter().map(|&n| blackbody_f_nu(3e5 + 1e4 * i as f64, 1e-13, n)).collect())
        .collect();
    let a_v = |i: usize| (i % 97) as f64 * 0.005;
    println!("chi^2 from node fluxes          {:>8.1} ns", median_ns(|i| {
        black_box(h.chi2(&fast, black_box(&spectra[i % 64]), a_v(i)).unwrap());
    }));
    let mut f = vec![0.0; fast.nodes_hz().len()];
    println!("blackbody at nodes + chi^2      {:>8.1} ns", median_ns(|i| {
        let t = 3e5 + (i % 1000) as f64;
        for (f, &n) in f.iter_mut().zip(fast.nodes_hz()) {
            *f = blackbody_f_nu(t, 1e-13, n);
        }
        black_box(h.chi2(&fast, &f, a_v(i)).unwrap());
    }));
    let m: Vec<Moments> = spectra.iter().map(|s| fast.moments(s).unwrap()).collect();
    println!("four scaled moments + chi^2     {:>8.1} ns", median_ns(|i| {
        let mut s = Moments::zero(fast.bands());
        for k in 0..4 {
            s.add_scaled(0.2 + k as f64, &m[(i + k) % 64]);
        }
        let mut mags = [0.0; MAX_BANDS];
        fast.mags_from_moments(&s, a_v(i), &mut mags).unwrap();
        black_box(ns_phot::harness::chi2_of(&mags[..fast.bands()]));
    }));
    let (lo, hi) = (fast.nodes_hz()[0] * 0.98, fast.nodes_hz()[fast.nodes_hz().len() - 1] * 1.02);
    for n in [100, 400] {
        let nu: Vec<f64> = (0..n).map(|i| lo * (hi / lo).powf(i as f64 / (n - 1) as f64)).collect();
        let g = h.fast_on_grid(&nu).unwrap();
        let f: Vec<f64> = nu.iter().map(|&n| blackbody_f_nu(5e5, 1e-13, n)).collect();
        println!("chi^2 from a {n:>3} point grid      {:>8.1} ns", median_ns(|i| {
            black_box(h.chi2(&g, black_box(&f), a_v(i)).unwrap());
        }));
    }
    let bb = |nu: f64| blackbody_f_nu(5e5, 1e-13, nu);
    let s = Instant::now();
    black_box(h.evaluate(&bb, 0.1).unwrap());
    println!("slow path, one R5 table         {:>8.0} ns", s.elapsed().as_secs_f64() * 1e9);
}
