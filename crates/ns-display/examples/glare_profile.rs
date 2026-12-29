//! Stage timings of the glare engine, single thread, with arbitrary weights.
use std::time::Instant;
use ns_display::{engine::{Engine, LevelWeights}, glare::standard_shape, pyramid::Shape};
/// Seconds that the threads of this process have spent on a core.
fn cpu() -> f64 {
    std::fs::read_dir("/proc/self/task")
        .unwrap()
        .filter_map(|d| std::fs::read_to_string(d.ok()?.path().join("schedstat")).ok())
        .map(|s| s.split_whitespace().next().unwrap().parse::<f64>().unwrap() * 1e-9)
        .sum()
}

fn main() {
    let (w, h) = (3840usize, 2160usize);
    let full = standard_shape(w, h);
    let input: Vec<Vec<f32>> = (0..4).map(|p| (0..w * h).map(|i| 1e-9 * ((i * 7 + p) % 13) as f32).collect()).collect();
    let src: Vec<&[f32]> = input.iter().map(|v| v.as_slice()).collect();
    let mut out = vec![vec![0.0f32; w * h]; 3];
    let threads: usize = std::env::args().nth(1).map_or(1, |s| s.parse().unwrap());
    let rounds = std::env::args().nth(2).map_or(6, |s| s.parse().unwrap());
    let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build().unwrap();
    let only = std::env::args().nth(3);
    let mut run = |name: &str, shape: Shape| {
        if only.as_ref().is_some_and(|o| o != name) {
            return;
        }
        let g = shape.gaussians();
        let weights = (0..shape.levels)
            .map(|l| {
                let taps: Vec<Vec<f32>> = g.iter().filter(|g| g.0 == l).map(|g| g.1.iter().map(|t| *t as f32).collect()).collect();
                LevelWeights {
                    gauss: std::array::from_fn(|_| vec![0.1; 4 * taps.len()]),
                    near: std::array::from_fn(|_| if l == 0 && shape.near > 0 { vec![0.1; 4 * shape.orbits().len()] } else { vec![] }),
                    taps,
                }
            })
            .collect();
        let e = Engine::new(&shape, 4, weights);
        let mut ws = e.workspace(w, h);
        let mut best = f64::MAX;
        let mut busy = f64::MAX;
        for _ in 0..rounds {
            let [a, b, c] = &mut out[..] else { unreachable!() };
            let before = cpu();
            let t = Instant::now();
            pool.install(|| e.apply(&src, &mut ws, [a, b, c]));
            busy = busy.min((cpu() - before) * 1e3);
            best = best.min(t.elapsed().as_secs_f64() * 1e3);
        }
        println!("{name:28} {best:7.1} ms wall, {busy:7.1} ms on the core");
    };
    run("all", full.clone());
    if threads > 1 {
        return;
    }
    run("level 0 only", Shape { levels: 1, ..full.clone() });
    run("level 0, no near", Shape { levels: 1, near: 0, ..full.clone() });
    run("level 0, two Gaussians", Shape { levels: 1, fine: vec![1.0, 1.6], ..full.clone() });
    run("two levels", Shape { levels: 2, ..full.clone() });
}
