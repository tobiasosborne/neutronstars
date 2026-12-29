mod common;
use common::*;
use flyby::hash::FrameHash;
use flyby::{shot, surface};
use flyby::*;
use ns_render::math::*;
use ns_render::*;
use std::path::PathBuf;

fn tmp(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("flyby-{name}-{}", std::process::id()));
    std::fs::create_dir_all(&d).unwrap();
    d
}

/// A file on disk is enough to render the same bits again, and the streamed
/// hash equals the hash of the frame in memory.
#[test]
fn a_frame_is_reproduced_from_its_own_manifest() {
    let dir = tmp("repro");
    let mut s = Session::open(shot(400, 230)).unwrap();
    s.surface = Box::new(Patterned);
    let t = s.clock.frame(1700);
    let f = s.render(t.tau_s);
    let h = s.hash(&f);
    let st = FrameHash::default();
    render_tiles(&s.scene(t.tau_s), &s.camera, t.tau_s, &s.nu, &|t| st.tile(t));
    let streamed = st.finish();
    let m = s.manifest(t.tau_s, Some(t), &f.report, &h).unwrap();
    assert_eq!(m["mocks"][0], "MOCK patterned surface", "a mock must be named");
    fits::write(&dir.join("a.fits"), &f, &m.to_string()).unwrap();
    let (g, m) = fits::read(&dir.join("a.fits")).unwrap();
    std::fs::remove_dir_all(&dir).unwrap();
    let m: serde_json::Value = serde_json::from_str(&m).unwrap();
    let mut r = Session::open(serde_json::from_value(m["shot"].clone()).unwrap()).unwrap();
    r.surface = Box::new(Patterned);
    let again = r.hash(&r.render(m["frame"]["tau_s"].as_f64().unwrap()));
    println!("memory   {h}\nstreamed {streamed}\nfile     {}\nagain    {again}", s.hash(&g));
    assert!(h == streamed && h == s.hash(&g) && h == again && m["radiance_sha256"] == h.as_str());
}

/// Every equation in the manifest points to an entry with a source and quote.
#[test]
fn every_truth_id_resolves() {
    let s = Session::open(shot(32, 18)).unwrap();
    let m = s.manifest(0.0, None, &FrameReport::default(), "").unwrap();
    let t = m["truth"].as_object().unwrap();
    for id in s.trace(0.0, 16.0, 9.0).steps.iter().chain(&s.trace(0.0, 1.0, 1.0).steps).flat_map(|v| v["truth"].as_array().unwrap()) {
        assert!(t.contains_key(id.as_str().unwrap()), "{id} is used by a trace but absent from the manifest");
    }
    for (id, e) in t {
        assert!(!e["source"].as_str().unwrap().is_empty() && !e["quote"].as_str().unwrap().is_empty(), "{id}: {e}");
    }
    println!("{} entries cited, statuses: {:?}", t.len(), t.values().map(|e| e["status"].as_str().unwrap()).collect::<std::collections::BTreeSet<_>>());
    let mut bad = shot(32, 18);
    bad.basis.push("no.such-entry".into());
    assert!(Session::open(bad).unwrap().manifest(0.0, None, &FrameReport::default(), "").unwrap_err().contains("no.such-entry"));
}

/// z on the spin axis, the Sun at (sin i, 0, cos i), position angle from north
/// through east as the Sun sees it.
#[test]
fn star_axes_follow_inclination_and_position_angle() {
    // The Sun sees the star at right ascension 0, declination 0: from the
    // star, the Sun is towards (-1, 0, 0); east is +y (growing right ascension).
    let sun = [-1.0, 0.0, 0.0];
    let mut s = shot(32, 18);
    s.star.inclination_deg = 90.0;
    for (pa, want) in [(0.0, [0.0, 0.0, 1.0]), (90.0, [0.0, 1.0, 0.0])] {
        s.star.spin_position_angle_deg = pa;
        let a = s.star_axes(sun);
        println!("PA {pa}: spin axis {:?}, expected {want:?}", a[2]);
        assert!(norm(comb(a[2], 1.0, want, -1.0)) < 1e-15);
    }
    s.star.inclination_deg = 35.0;
    let sun = unit([0.3, -0.4, 0.8]);
    let a = s.star_axes(sun);
    let i = 35f64.to_radians();
    assert!((dot(sun, a[0]) - i.sin()).abs() < 1e-15 && dot(sun, a[1]).abs() < 1e-15 && (dot(sun, a[2]) - i.cos()).abs() < 1e-15);
    assert!(norm(comb(cross(a[0], a[1]), 1.0, a[2], -1.0)) < 1e-15, "axes must be right-handed");
}

/// Far out the video starts and ends with a star of the requested size, and
/// the emitted times are monotone and invertible.
#[test]
fn the_path_ends_where_the_star_is_unresolved() {
    let s = Session::open(shot(3840, 2160)).unwrap();
    let (a, z) = (s.clock.frame(0), s.clock.frame(3599));
    let r = |tau| render_tiles(&s.scene(tau), &s.camera, tau, &s.nu, &|_| {}).star_radius_px;
    let (ra, rz) = (r(a.tau_s), r(z.tau_s));
    println!("limb radius in the first and last frame: {ra:.5} and {rz:.5} px, requested 0.25 at the ends of the path");
    assert!((ra / 0.25 - 1.0).abs() < 0.01 && (rz / 0.25 - 1.0).abs() < 0.01);
    let mut last = (f64::NEG_INFINITY, f64::INFINITY);
    let mut worst = 0f64;
    for n in 0..3600 {
        let t = s.clock.frame(n);
        assert!(t.tau_s > last.0);
        worst = worst.max((s.clock.video(t.tau_s) - t.video_s).abs());
        // slow motion is d(video)/d(tau)
        let h = 1e-4;
        let d = 2.0 * h / (s.clock.tau(t.video_s + h) - s.clock.tau(t.video_s - h));
        assert!((d / t.slow_motion - 1.0).abs() < 1e-6, "frame {n}: {d} against {}", t.slow_motion);
        last = (t.tau_s, t.slow_motion);
    }
    println!("video time recovered from proper time to {worst:.1e} s (tol 1e-12 s)");
    assert!(worst < 1e-12);
}

#[test]
fn ensemble_members_replace_only_what_they_name() {
    let dir = manifest::repo().join("shots");
    let text = |w: f64| format!("shot = \"first_light.toml\"\n[[member]]\nlabel = \"a\"\nweight = 0.25\n[[member]]\nlabel = \"b\"\nweight = {w}\nstar = {{ radius_km = 11.0, surface = {{ model = \"black-body\", t_k = 4.0e5 }} }}\n");
    let m = ensemble_members(&text(0.75), &dir).unwrap();
    let base = Shot::read(&dir.join("first_light.toml")).unwrap();
    assert_eq!((m[0].0.as_str(), m[0].1, m[1].1), ("a", 0.25, 0.75));
    assert_eq!(m[0].2, Shot { label: "a".into(), ..base.clone() });
    assert_eq!(m[1].2.star.radius_km, 11.0);
    assert_eq!(m[1].2.star.m_star_n, base.star.m_star_n);
    assert_eq!(m[1].2.star.surface, flyby::shot::SurfaceSpec::BlackBody { t_k: 4.0e5 });
    assert!(ensemble_members(&text(0.5), &dir).unwrap_err().contains("add up"));
    assert!(ensemble_members(&text(0.75).replace("radius_km", "radius"), &dir).unwrap_err().contains("radius"));
    assert!(ensemble_members(&text(0.75).replace("\"b\"", "\"a\""), &dir).unwrap_err().contains("twice"));
}

/// Diffuse light through the cube: a smooth field is reproduced, wide
/// footprints average, negative light is noticed.
#[test]
fn cube_sky_reproduces_a_smooth_map() {
    use ns_sky::healpix::*;
    let dir = tmp("cube");
    const K: usize = ns_sky::catalogue::DIFFUSE_K;
    let level = 8;
    let field = |d: V3, k: usize| 1e-18 * (1.5 + dot(d, [0.5, -0.4, 0.7]) + 0.05 * d[0] * d[1] * (k + 1) as f64);
    let write = |f: &dyn Fn(V3, usize) -> f64| {
        ns_sky::catalogue::write(&dir, &[], &vec![1f32; 232], Default::default()).unwrap();
        let v: Vec<u8> = (0..npix(level) as u64).flat_map(|p| { let d = pix2vec(level, p); (0..K).map(|k| f(d, k) as f32).collect::<Vec<_>>() }).flat_map(f32::to_le_bytes).collect();
        std::fs::write(dir.join("diffuse.bin"), v).unwrap();
        std::fs::write(dir.join("basis.bin"), (0..232 * K).flat_map(|_| 1f32.to_le_bytes()).collect::<Vec<u8>>()).unwrap();
        let m = std::fs::read_to_string(dir.join("meta.txt")).unwrap();
        std::fs::write(dir.join("meta.txt"), format!("diffuse_level = {level}\n{m}")).unwrap();
        ns_sky::Sky::open(&dir).unwrap()
    };
    let c = sky::CubeSky::new(&write(&field), 128, Provenance::default()).unwrap();
    let mut worst = [0f64; 2];
    let mut w = [0f32; K];
    for i in 0..100_000u64 {
        let u = |k| mock::uniform(4, 2 * i + k);
        let z = 2.0 * u(0) - 1.0;
        let (s, cs) = (2.0 * std::f64::consts::PI * u(1)).sin_cos();
        let d = [(1.0 - z * z).sqrt() * cs, (1.0 - z * z).sqrt() * s, z];
        for (j, width) in [0.01, 0.05].into_iter().enumerate() {
            c.weights(d, width, &mut w);
            for k in 0..K {
                worst[j] = worst[j].max((w[k] as f64 / field(d, k) - 1.0).abs());
            }
        }
    }
    println!("cube against field, relative: {:.1e} at 0.01 rad, {:.1e} at 0.05 rad (tol 1e-2, 3e-2: one texel's gradient); sky integral off by {:.1e} (tol 1e-4)", worst[0], worst[1], c.resampling_error);
    assert!(worst[0] < 1e-2 && worst[1] < 3e-2 && c.resampling_error.abs() < 1e-4);
    let neg = |d: V3, _| if d[2] > 0.99 { -1e-18 } else { 1e-18 };
    let band = (3e14, 9e14);
    let (good, bad) = (c.deepest_dip(band), sky::CubeSky::new(&write(&neg), 128, Provenance::default()).unwrap().deepest_dip(band));
    std::fs::remove_dir_all(&dir).unwrap();
    println!("deepest dip: {good} for the positive field, {bad} for the one with negative light");
    assert!(good == 0.0 && bad > 0.0);
}

/// `ns-surf`'s members become shots and come back as the parameters they were.
#[test]
fn posterior_members_keep_their_parameters() {
    let text = "a\t0.25\t1.4\t12.5\t123\t2e13\t7e5\ttube\t0.004\t0.001\t0.7\t0.3\tfree\t1.0\t0\t1e20\t0.02\t10\t1\n\
                b\t0.75\t1.2\t11.0\t120\t1e13\t8e5\tcaps\t0.8\t0.5\t1.1\t0.2\tfixed+H\t1.1\t1.5\t1e20\t0.02\t10\t1\n";
    let stars = ns_surf::ensemble::parse(text);
    let v = shot::posterior(&shot(64, 36), &stars, None).unwrap();
    assert_eq!(v.iter().map(|m| (m.0.as_str(), m.1)).collect::<Vec<_>>(), [("a", 0.25), ("b", 0.75)]);
    for (p, (label, _, s)) in stars.iter().zip(&v) {
        let q = surface::params(&s.star).unwrap();
        println!("{label}: M {:.15e} -> {:.15e} g, R {} -> {} cm", p.mass_g, q.mass_g, p.radius_cm, q.radius_cm);
        for (a, b) in [(p.mass_g, q.mass_g), (p.radius_cm, q.radius_cm), (p.b_pole, q.b_pole), (p.t_pole, q.t_pole), (p.obliquity, q.obliquity), (p.inclination, q.inclination)] {
            assert!((a / b - 1.0).abs() < 1e-14, "{a} became {b}");
        }
        assert!(p.map == q.map && p.model == q.model);
        // And through the file format.
        let again: Shot = serde_json::from_str(&serde_json::to_string(s).unwrap()).unwrap();
        assert_eq!(*s, again);
    }
    assert!(shot::posterior(&shot(64, 36), &[], None).is_err());
}

#[test]
fn the_ensemble_of_ns_surf_leaves_out_rejected_models_unless_asked() {
    let dir = manifest::repo().join("shots");
    let text = std::fs::read_to_string(dir.join("posterior.toml")).unwrap();
    let table = ns_surf::ensemble::ensemble();
    let weighted = table.iter().filter(|p| p.weight > 0.0).count();
    for (extra, want) in [("", weighted), ("rejected = false\n", weighted), ("rejected = true\n", table.len())] {
        let v = shot::ensemble_members(&(text.clone() + extra), &dir).unwrap();
        let sum: f64 = v.iter().map(|m| m.1).sum();
        println!("{extra:?}: {} members, expected {want}; weights add up to 1 {:+.1e}", v.len(), sum - 1.0);
        assert!(v.len() == want && (sum - 1.0).abs() < 1e-12);
    }
}
