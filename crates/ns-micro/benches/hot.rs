//! Hot-path timing. `cargo bench -p ns-micro`. Prints ns per call and load.
use ns_micro::*;
use std::hint::black_box;
use std::time::Instant;

fn main() {
    let m = Micro::new(Config { b: 1e13, matter: Matter::Ionised, non_born: NonBorn::default() }).unwrap();
    let t0 = Instant::now();
    let lines: Vec<Line> = (0..32).map(|k| m.line(10f64.powf(14.0 + 0.125 * k as f64)).unwrap()).collect();
    println!("line(): {:.2} ms each, worst certificate {:.1e}", t0.elapsed().as_secs_f64() * 1e3 / 32.0, lines.iter().fold(0.0f64, |a, l| a.max(l.cert)));
    let pts: Vec<Point> = (0..64).map(|k| m.point(10f64.powf(-3.0 + 0.06 * k as f64), 2e5 * 1.025f64.powi(k)).unwrap()).collect();
    let mus: Vec<f64> = (0..16).map(|k| -0.97 + 0.13 * k as f64).collect();
    let t0 = Instant::now();
    for k in 0..20 {
        black_box(gaunt::gaunt_thermal(0.01 * 1.5f64.powi(k), 0.4));
    }
    println!("gaunt_thermal: {:.3} ms", t0.elapsed().as_secs_f64() * 1e3 / 20.0);
    for (z, name) in [(3000.0, "harmonic sum"), (30.0, "time integral")] {
        let t0 = Instant::now();
        for k in 0..20 {
            black_box(ffmag::coulomb_logs(0.01 * 1.5f64.powi(k), z));
        }
        println!("coulomb_logs, {name}: {:.3} ms", t0.elapsed().as_secs_f64() * 1e3 / 20.0);
    }
    let time = |name: &str, f: &mut dyn FnMut(usize) -> f64| {
        let n = 4_000_000;
        let mut best = f64::MAX;
        for _ in 0..5 {
            let t = Instant::now();
            let mut s = 0.0;
            for i in 0..n {
                s += f(i);
            }
            black_box(s);
            best = best.min(t.elapsed().as_secs_f64() / n as f64 * 1e9);
        }
        println!("{name}: {best:.1} ns");
    };
    time("eval   (values, both modes, all processes)", &mut |i| {
        let o = lines[i & 31].eval(black_box(&pts[(i >> 3) & 63]), black_box(mus[i & 15]));
        o.kappa_abs[0] + o.kappa_sca[1] + o.n2[0]
    });
    time("eval_d (values + d/dlnrho + d/dlnT)", &mut |i| {
        let o = lines[i & 31].eval_d(black_box(&pts[(i >> 3) & 63]), black_box(mus[i & 15]));
        o.kappa_abs[0].v + o.kappa_sca[1].t + o.n2[0].r
    });
    let s = lines[7].slab(&pts[20]);
    time("slab.at (one more angle)", &mut |i| {
        let o = black_box(&s).at(black_box(mus[i & 15]));
        o.kappa_abs[0] + o.kappa_sca[1]
    });
    time("point()", &mut |i| m.point(black_box(1e-3 + 1e-9 * i as f64), 4e5).unwrap().eos.p.v);
    println!("load average: {}", std::fs::read_to_string("/proc/loadavg").unwrap_or_default().trim());
}
