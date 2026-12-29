//! Reader throughput. usage: sky_bench <catalogue> [threads]
use ns_sky::Sky;
use rayon::prelude::*;
use std::time::Instant;
fn load() -> String {
    std::fs::read_to_string("/proc/loadavg").unwrap().split(' ').take(3).collect::<Vec<_>>().join(" ")
}
/// Nanoseconds this thread has spent on a CPU (excludes preemption on a busy box).
fn cpu() -> f64 {
    std::fs::read_to_string("/proc/thread-self/schedstat").unwrap().split(' ').next().unwrap().parse::<f64>().unwrap() * 1e-9
}
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let t = Instant::now();
    let sky = Sky::open(&a[1]).unwrap();
    println!("open {:.1} ms, {} stars, load average {}", t.elapsed().as_secs_f64() * 1e3, sky.len(), load());
    let reps = if sky.len() > 20_000_000 { 2 } else { 5 };
    let full = || { let mut s = [0.0f64; 4]; sky.for_each(0.0, |x| { for i in 0..3 { s[i] += x.flux_g * x.dir[i]; } s[3] += x.flux_g * x.distance_pc; }); s };
    let (mut best, mut best_cpu) = (f64::INFINITY, f64::INFINITY);
    let mut sum = [0.0; 4];
    for _ in 0..reps { let (t, c) = (Instant::now(), cpu()); sum = full(); best = best.min(t.elapsed().as_secs_f64()); best_cpu = best_cpu.min(cpu() - c); }
    let n = sky.len() as f64;
    let mut scan = f64::INFINITY;
    let mut acc = 0.0f64;
    for _ in 0..reps {
        let c = cpu();
        for cell in 0..sky.n_cells() { sky.for_each_batch(cell, 0.0, |b| { for i in 0..b.n { acc += b.recs[i].flux as f64 * (b.dx[i] + b.dy[i] + b.dz[i]); } }); }
        scan = scan.min(cpu() - c);
    }
    let dense: Vec<usize> = (0..sky.n_cells()).filter(|c| sky.cell(*c).len() > 200).collect();
    let nd: usize = dense.iter().map(|c| sky.cell(*c).len()).sum();
    let (mut bd, mut bs) = (f64::INFINITY, f64::INFINITY);
    for _ in 0..reps {
        let c = cpu();
        for cell in &dense { sky.for_each_batch(*cell, 0.0, |b| { for i in 0..b.n { acc += b.recs[i].flux as f64 * (b.dx[i] + b.dy[i] + b.dz[i]); } }); }
        bd = bd.min(cpu() - c);
        let c = cpu();
        for cell in &dense { sky.for_each_in_cell(*cell, 0.0, |s| acc += s.flux_g * s.dir[0] * s.distance_pc); }
        bs = bs.min(cpu() - c);
    }
    println!("cells with > 200 stars ({nd} stars): batch {:.2} ns = {:.2e}/s, Star by Star {:.2} ns = {:.2e}/s", bd * 1e9 / nd as f64, nd as f64 / bd, bs * 1e9 / nd as f64, nd as f64 / bs);
    println!("batch scan (direction * flux), 1 thread: {:.2} ns/star on CPU = {:.2e} stars/s [{acc:.3e}]", scan * 1e9 / n, n / scan);
    println!("full decode on CPU: {:.2} ns/star = {:.2e} stars/s", best_cpu * 1e9 / n, n / best_cpu);
    println!("full decode (direction, flux, distance, sed), 1 thread, best of {reps}: {:.2} ns/star = {:.2e} stars/s  [{:.3e} {:.3e}]", best * 1e9 / sky.len() as f64, sky.len() as f64 / best, sum[0], sum[3]);
    for thr in [1usize, 2, 4] {
        let pool = rayon::ThreadPoolBuilder::new().num_threads(thr).build().unwrap();
        let mut b = f64::INFINITY;
        for _ in 0..3 {
            let t = Instant::now();
            let s: f64 = pool.install(|| sky.par_cells().map(|c| { let mut s = 0.0; sky.for_each_in_cell(c, 0.0, |x| s += x.flux_g * x.dir[2]); s }).sum());
            b = b.min(t.elapsed().as_secs_f64());
            assert!(s.is_finite());
        }
        println!("  {thr} threads: {:.2e} stars/s", sky.len() as f64 / b);
    }
    // a 30 deg cone, everything, and only the brightest
    let c = [0.0, 0.6, 0.8];
    for min in [0.0, 1e-23, 1e-21] {
        let (mut n, t) = (0usize, Instant::now());
        for _ in 0..reps { sky.for_each_in_cone(c, 0.5, min, |_| n += 1); }
        println!("cone 0.5 rad, flux >= {min:e}: {} stars in {:.3} ms", n / reps, t.elapsed().as_secs_f64() * 1e3 / reps as f64);
    }
    if sky.has_diffuse() {
        let nu = 5.5e14;
        let t = Instant::now();
        let mut s = 0.0;
        for i in 0..1_000_000u64 { s += sky.diffuse_i_nu(ns_sky::healpix::pix2vec(10, i * 12), nu); }
        println!("diffuse_i_nu: {:.1} ns per call incl. direction ({:.2e})", t.elapsed().as_secs_f64() * 1e3, s);
        // rays of a picture: neighbouring directions, so that caches and not the page table are timed
        let dirs: Vec<[f64; 3]> = (0..1_000_000).map(|i| { let (x, y) = ((i % 1000) as f64 * 3e-4, (i / 1000) as f64 * 3e-4); ns_sky::vec3::unit([0.3 + x, 0.7 + y, -0.4]) }).collect();
        let mut b = f64::INFINITY;
        for _ in 0..3 { let t = cpu(); for d in &dirs { s += sky.diffuse_spectrum(*d)[0] as f64; } b = b.min(cpu() - t); }
        println!("diffuse_spectrum (bilinear, {} coefficients) on a 1000 x 1000 picture, 1 thread: {:.1} ns per ray [{s:.1e}]", ns_sky::catalogue::DIFFUSE_K, b * 1e3);
    }
}
