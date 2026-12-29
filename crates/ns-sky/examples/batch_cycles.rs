//! Batch decode only, in cells with more than 200 stars, for `perf stat`. usage: batch_cycles <catalogue> <passes>
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let sky = ns_sky::Sky::open(&a[1]).unwrap();
    // the first quarter of a full sky is enough: the cost is per star
    let cells: Vec<usize> = (0..sky.n_cells()).filter(|c| sky.cell(*c).len() > 200).take(sky.n_cells() / 4).collect();
    let stars: usize = cells.iter().map(|c| sky.cell(*c).len()).sum();
    let n: usize = a[2].parse().unwrap();
    let (mut s, mut best) = (0.0, f64::INFINITY);
    let cpu = || std::fs::read_to_string("/proc/thread-self/schedstat").unwrap().split(' ').next().unwrap().parse::<f64>().unwrap() * 1e-9;
    for _ in 0..n {
        let t = cpu();
        for c in &cells { sky.for_each_batch(*c, 0.0, |b| { for i in 0..b.n { s += b.recs[i].flux as f64 * (b.dx[i] + b.dy[i] + b.dz[i]); } }); }
        best = best.min(cpu() - t);
    }
    println!("{stars} stars x {n} passes, best {:.2} ns/star on CPU [{s:e}]", best * 1e9 / stars as f64);
}
