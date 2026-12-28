use ns_sky::{astro::MAS, catalogue::*, healpix::*, sed::*, vec3::*};
use std::collections::BTreeMap;

fn sphere(n: usize) -> impl Iterator<Item = V3> {
    let ga = std::f64::consts::PI * (3.0 - 5f64.sqrt());
    (0..n).map(move |i| {
        let z = 1.0 - (2 * i + 1) as f64 / n as f64;
        let (s, k) = ((1.0 - z * z).sqrt(), (ga * i as f64).sin_cos());
        unit([s * k.1, s * k.0, z])
    })
}

fn build(name: &str, n: usize) -> (std::path::PathBuf, Vec<Entry>) {
    let e: Vec<Entry> = sphere(n).enumerate().map(|(i, dir)| Entry {
        dir,
        flux_g: 1e-20 * 1.7f64.powi((i % 37) as i32),
        sed: (i % 3) as u16,
        distance_pc: 0.05 * 1.9f64.powi((i % 30) as i32),
        route: [Route::XpOwn, Route::Bands, Route::HipBV, Route::GOnly, Route::SunMeasured][i % 5],
    }).collect();
    let dir = std::env::temp_dir().join(format!("ns-sky-test-{name}-{}", std::process::id()));
    let shapes: Vec<f32> = (0..3 * N_NU).map(|i| 1.0 + (i / N_NU) as f32 * (i % N_NU) as f32 / N_NU as f32).collect();
    write(&dir, &e, &shapes, BTreeMap::new()).unwrap();
    (dir, e)
}

#[test]
fn every_star_comes_back_to_a_microarcsecond() {
    let (dir, e) = build("rt", 200_000);
    let sky = Sky::open(&dir).unwrap();
    assert_eq!(sky.len(), e.len());
    // The quantised position is within half a step, so a tiny cone finds each star.
    let (mut worst, mut worst_d) = (0.0f64, 0.0f64);
    for s in e.iter().step_by(200) {
        let mut hits = 0;
        sky.for_each_in_cone(s.dir, 1e-10, 0.0, |g| {
            hits += 1;
            worst = worst.max(angle(g.dir, s.dir) / MAS * 1e3);
            worst_d = worst_d.max((g.distance_pc / s.distance_pc).ln().abs());
            assert_eq!(g.flux_g, s.flux_g as f32 as f64);
            assert_eq!((g.sed, g.route), (s.sed as u32, s.route));
        });
        assert_eq!(hits, 1);
    }
    println!("direction round trip: worst {worst:.3} uas, tolerance 1; ln distance {worst_d:.2e}, step/2 = 1.41e-3");
    assert!(worst < 1.0 && worst > 0.0 && worst_d < 1.42e-3);
    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn cone_queries_agree_with_brute_force() {
    let (dir, e) = build("cone", 100_000);
    let sky = Sky::open(&dir).unwrap();
    for (i, axis) in sphere(23).enumerate() {
        for (r, min) in [(0.003, 0.0), (0.05, 1e-19), (0.7, 3e-14), (3.0, 1e-13), (std::f64::consts::PI, 0.0)] {
            let min32 = min as f32;
            let want = e.iter().filter(|s| angle(s.dir, axis) <= r && s.flux_g as f32 >= min32).count();
            let mut got = 0;
            sky.for_each_in_cone(axis, r, min, |_| got += 1);
            assert_eq!(got, want, "axis {i} radius {r} min {min}");
        }
    }
    let mut n = 0;
    sky.for_each(0.0, |_| n += 1);
    assert_eq!(n, e.len());
    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn corrupt_catalogues_do_not_open() {
    let (dir, _) = build("bad", 1000);
    let p = dir.join("stars.bin");
    let b = std::fs::read(&p).unwrap();
    std::fs::write(&p, &b[..b.len() - 16]).unwrap();
    assert!(Sky::open(&dir).err().unwrap().contains("disagree"));
    std::fs::write(&p, &b).unwrap();
    let m = std::fs::read_to_string(dir.join("meta.txt")).unwrap();
    std::fs::write(dir.join("meta.txt"), m.replace("ns-sky-", "ns-sly-")).unwrap();
    assert!(Sky::open(&dir).err().unwrap().contains("version"));
    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn cells_are_smaller_than_their_extent() {
    let e = cell_extent(LEVEL);
    println!("cell half-extent {:.4} deg, step {:.3} uas", e.to_degrees(), 2.0 * e / 4294967296.0 / MAS * 1e3);
    assert!(e < 0.0130 && npix(LEVEL) == 196_608);
}

/// A hand-made diffuse map: coefficient k is (k + 1) * (1 + z / 2), basis row k is
/// 1 + k * i / N_NU, so I_nu is known in closed form.
#[test]
fn diffuse_light_is_interpolated_in_direction_and_frequency() {
    let (dir, _) = build("dif", 100);
    let level = 7;
    let map: Vec<f32> = (0..npix(level) as u64).flat_map(|p| { let z = pix2vec(level, p)[2]; (0..DIFFUSE_K).map(move |k| ((k + 1) as f64 * (1.0 + 0.5 * z)) as f32) }).collect();
    let basis: Vec<f32> = (0..DIFFUSE_K * N_NU).map(|i| 1.0 + (i / N_NU) as f32 * (i % N_NU) as f32 / N_NU as f32).collect();
    std::fs::write(dir.join("diffuse.bin"), bytemuck::cast_slice(&map)).unwrap();
    std::fs::write(dir.join("basis.bin"), bytemuck::cast_slice(&basis)).unwrap();
    let mut meta: BTreeMap<String, String> = Sky::open(&dir).unwrap().meta().clone();
    meta.insert("diffuse_level".into(), level.to_string());
    write_meta(&dir, &meta).unwrap();
    let sky = Sky::open(&dir).unwrap();
    let mut worst = 0f64;
    for u in sphere(5000) {
        for i in [0usize, 57, N_NU - 2] {
            let (a, h) = ln_nu_axis();
            let nu = (a + h * (i as f64 + 0.25)).exp();
            let want: f64 = (0..DIFFUSE_K).map(|k| (k + 1) as f64 * (1.0 + k as f64 * (i as f64 + 0.25) / N_NU as f64)).sum::<f64>() * (1.0 + 0.5 * u[2]);
            worst = worst.max((sky.diffuse_i_nu(u, nu) / want - 1.0).abs());
        }
    }
    println!("diffuse I_nu against closed form: worst relative error {worst:.2e}, tolerance 4e-3 (pixel rows kink at polar face edges)");
    assert!(worst < 4e-3, "{worst}");
    std::fs::remove_dir_all(dir).unwrap();
}
