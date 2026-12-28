//! Frame timing on mocks: `bench <n_stars> <w> <h> <threads,...> [r_km,...]`.
use ns_render::disc::{DiscGrid, StarPose};
use ns_render::math::*;
use ns_render::mock::*;
use ns_render::surface::BlackBody;
use ns_render::*;
use std::time::Instant;

/// CPU seconds used by all threads of this process: the machine is shared, so
/// wall time alone says little.
fn cpu() -> f64 {
    #[repr(C)]
    struct Ts(i64, i64);
    unsafe extern "C" {
        fn clock_gettime(id: i32, t: *mut Ts) -> i32;
    }
    let mut t = Ts(0, 0);
    assert_eq!(unsafe { clock_gettime(2, &mut t) }, 0);
    t.0 as f64 + 1e-9 * t.1 as f64
}

struct Toy(FlatOptics);
impl Optics for Toy {
    fn source(&self) -> Provenance { Provenance::new("MOCK toy lens", &[]) }
    fn star_radius_cm(&self) -> f64 { 1.2e6 }
    fn r_g_cm(&self) -> f64 { 4e5 }
    fn tau_range_s(&self) -> (f64, f64) { self.0.tau_range_s() }
    fn event(&self, t: f64) -> CameraEvent { let mut e = self.0.event(t); e.lapse = (1.0 - 4e5 / e.r_cm).sqrt(); e }
    fn lens(&self, r: f64) -> Box<dyn RadialLens + '_> { Box::new(ToyLens { theta_limb: (1.2e6 / r).asin() * 1.15, rg_over_r: 4e5 / r }) }
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let n: usize = a[1].parse().unwrap();
    let (w, h): (usize, usize) = (a[2].parse().unwrap(), a[3].parse().unwrap());
    let pole = unit([0.1, 0.4, 1.0]);
    let r = (1.0e14, 3.0e15);
    let t = Instant::now();
    let cat = catalogue(n, 5, pole, r);
    println!("catalogue {n} in {:.1} s, {} chunks", t.elapsed().as_secs_f64(), cat.chunks.len());
    let sky = BandSky::new(pole, r);
    let nu: Vec<f64> = (0..8).map(|k| 3.7e14 + 0.6e14 * k as f64).collect();
    let s = BlackBody { t_k: 4.3e5 };
    let cam = Camera::with_hfov(w, h, 60f64.to_radians(), Projection::Pinhole, Pointing::Track);
    let radii: Vec<f64> = a.get(5).map_or("100,1000,30000".into(), |s| s.clone()).split(',').map(|s| s.parse().unwrap()).collect();
    for km in radii {
        let o = Toy(FlatOptics { star_radius_cm: 1.2e6, r_peri_cm: km * 1e5, beta: 0.35, peri: unit([0.3, -0.5, 0.8]), normal: unit(cross([0.3, -0.5, 0.8], [0.2, 0.9, 0.1])), tau_end_s: 1.0 });
        for (name, stars, diff) in [("all", true, true), ("stars", true, false), ("diffuse", false, true), ("star disc", false, false)] {
            let sc = Scene { optics: &o, surface: &s, stars: stars.then_some(&cat), diffuse: diff.then_some(&sky as &dyn DiffuseSky), pose: StarPose { axes: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]], phi_rot: 0.0 }, disc_grid: DiscGrid::default(), lod_px: 0.25 };
            for th in a[4].split(',') {
                let pool = rayon::ThreadPoolBuilder::new().num_threads(th.parse().unwrap()).build().unwrap();
                let (mut best, mut bc) = (f64::MAX, f64::MAX);
                let mut rep = FrameReport::default();
                for _ in 0..3 {
                    let (t, c) = (Instant::now(), cpu());
                    rep = pool.install(|| render_tiles(&sc, &cam, 0.0, &nu, &|t| { std::hint::black_box(t.i[0]); }));
                    best = best.min(t.elapsed().as_secs_f64());
                    bc = bc.min(cpu() - c);
                }
                println!("r {km:7} km {name:9} {th:>2} threads: wall {:7.1} ms  cpu {:7.1} ms   drawn {} aggregated {} R {:.0} px", best * 1e3, bc * 1e3, rep.sources_drawn, rep.sources_aggregated, rep.star_radius_px);
            }
        }
    }
    println!("load {}", std::fs::read_to_string("/proc/loadavg").unwrap().trim());
}
