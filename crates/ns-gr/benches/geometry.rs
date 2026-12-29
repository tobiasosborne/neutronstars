//! Criterion benches, one thread. `cargo bench -p ns-gr`
use criterion::{Criterion, Throughput, black_box, criterion_group, criterion_main};
use ns_gr::{camera::*, disc::disc_at_infinity, exact, frame::*, orbit::Orbit, star::Star};
use std::time::Duration;

fn scene() -> (Star, Orbit) {
    let star = Star::new(1.3271244e26 * 1.33, 1.2e6).with_spin([0.3, 0.2, 1.0], [1.0, 0.0, 0.0], std::f64::consts::TAU / 7.05520288);
    (star, Orbit::new(&star, 0.01, 1e7, [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]))
}
fn camera(star: &Star, orbit: &Orbit, f_px: f64, behind: bool) -> Camera {
    let projection = Projection::Pinhole { f_px };
    let cam = Camera::new(star, orbit, 1e-4, Pointing::TrackStar { roll: 0.0 }, projection, 3840, 2160);
    if behind { cam.turned([0.0, 0.0, -1.0]) } else { cam }
}

fn pixels(c: &mut Criterion) {
    let (star, orbit) = scene();
    let mut g = c.benchmark_group("4K row");
    g.throughput(Throughput::Elements(3840));
    // f = 18000 px: star on every pixel; 7400 px: the default shot, 42% star
    for (name, f_px, behind) in [("star", 18000.0, false), ("sky", 1500.0, true), ("limb in the row", 7400.0, false)] {
        let f = Frame::new(&star, &camera(&star, &orbit, f_px, behind)).without_vectors();
        f.warm_up(true);
        f.warm_up(false);
        let (mut a, mut b) = (Run::new(), Run32::new());
        let mut j = 0;
        g.bench_function(format!("{name} f64"), |t| {
            t.iter(|| {
                j = (j + 7) % 2160;
                for i in (0..3840).step_by(RUN) {
                    f.trace_run(i, j, RUN, black_box(&mut a));
                }
            })
        });
        g.bench_function(format!("{name} f32"), |t| {
            t.iter(|| {
                j = (j + 7) % 2160;
                for i in (0..3840).step_by(RUN) {
                    f.trace_run32(i, j, RUN, black_box(&mut b));
                }
            })
        });
    }
    g.finish();
}

fn per_frame(c: &mut Criterion) {
    let (star, orbit) = scene();
    let cam = camera(&star, &orbit, 7400.0, false);
    for single in [true, false] {
        let name = format!("setup {}", if single { "f32" } else { "f64" });
        c.bench_function(&name, |t| t.iter(|| Frame::new(&star, black_box(&cam)).warm_up(single)));
    }
    let f = Frame::new(&star, &cam);
    c.bench_function("orbit event at proper time", |t| t.iter(|| orbit.at_proper_time(black_box(1e-4))));
    c.bench_function("disc 24 x 48", |t| t.iter(|| f.disc(black_box(24), 48)));
    c.bench_function("disc at infinity 24 x 48", |t| t.iter(|| disc_at_infinity(&star, [0.0, 0.6, 0.8], black_box(1.0), 24, 48)));
    let sources: Vec<[f64; 3]> = (0..1000)
        .map(|i| {
            let (z, p) = ((i as f64 + 0.5) / 500.0 - 1.0, i as f64 * 2.399963);
            let s = (1.0 - z * z).sqrt();
            [s * p.cos(), s * p.sin(), z]
        })
        .collect();
    let mut out = vec![];
    c.bench_function("images of 1000 stars, two each", |t| t.iter(|| f.images_batch(black_box(&sources), &mut out)));
}

fn exact_kernels(c: &mut Criterion) {
    let (rg, r1, r2) = (3.93e5, 1.2e6, 1e7);
    let mut g = c.benchmark_group("exact, double-double");
    g.bench_function("deflection", |t| t.iter(|| exact::deflection(rg, r1, black_box(1.1), r2)));
    g.bench_function("light time", |t| t.iter(|| exact::light_time(rg, r1, black_box(1.1), r2)));
    g.bench_function("sweep to infinity", |t| t.iter(|| exact::sweep_to_infinity(rg, r2, black_box(0.3))));
    g.bench_function("emission angle", |t| t.iter(|| exact::emission_angle(rg, r1, black_box(1.1), r2)));
    g.finish();
}

criterion_group! {
    name = benches;
    config = Criterion::default().sample_size(30).warm_up_time(Duration::from_millis(500)).measurement_time(Duration::from_secs(2));
    targets = pixels, per_frame, exact_kernels
}
criterion_main!(benches);
