//! Audit of lane render, reviews/2026-12-29-render-audit.md.
//! `red_*`: tests that FAIL on 4d5fc11 and show a defect; ignored so that the
//! suite stays green, take the attribute away to work on one.
//! `probe_*`: print numbers for the independent scripts next to the review.
//! Run either with `--ignored --nocapture`.
mod common;
use common::*;
use flyby::*;
use ns_render::math::*;
use ns_render::*;
use serde_json::json;

struct Dark;
impl SurfaceRadiance for Dark {
    fn source(&self) -> Provenance {
        Provenance::new("MOCK dark star", &[])
    }
    fn radiance(&self, _n: V3, _k: V3, _p: f64, _nu: &[f64], out: &mut [[f64; 4]]) {
        out.fill([0.0; 4]);
    }
}

/// One black-body star at a time through the whole renderer: flux and centroid.
#[test]
#[ignore = "audit probe, prints numbers"]
fn probe_point_sources() {
    let t_src = 6000.0;
    let amp = 1e-10f32;
    for (hfov, proj) in [(60.0, Projection::Pinhole), (170.0, Projection::Equidistant)] {
        let mut sh = shot(1280, 720);
        sh.camera.hfov_deg = hfov;
        sh.camera.projection = proj;
        let mut s = Session::open(sh).unwrap();
        s.surface = Box::new(Dark);
        let lib = SpectralLibrary::tabulate(1e14, 3e15, 600, 1, |_, nu| ns_core::spectral::planck_nu(nu, t_src));
        for tau in [-7e-4, 0.0, 4e-4, 3e-2] {
            let ev = s.optics.event(tau);
            let mut found = 0;
            for i in 0..4000u64 {
                let u = |k| mock::uniform(77, 3 * i + k);
                let z = 2.0 * u(0) - 1.0;
                let (sn, cs) = (2.0 * std::f64::consts::PI * u(1)).sin_cos();
                let d = [(1.0 - z * z).sqrt() * cs, (1.0 - z * z).sqrt() * sn, z];
                // The catalogue stores f32: hand the script what is stored.
                let cat = PointCatalogue::build(&[d], &[amp], &[0], lib.clone(), Provenance::new("MOCK one star", &[]));
                let d = [cat.x[0], cat.y[0], cat.z[0]].map(|v| v as f64);
                let mut sc = s.scene(tau);
                sc.stars = Some(&cat);
                let mut spots: Vec<serde_json::Value> = vec![];
                if found >= 6 { break; }
                // cheap test first: does any image fall in the frame?
                let v = camera::View::new(&s.camera, &ev);
                let lt = lens::LensTable::new(&*s.optics.lens(ev.r_cm));
                let tb = stars::ImageTables::new(&lt);
                let sx = stars::StarXform::new(&cat, &lt, &tb, &v, &s.camera);
                let hit = [stars::Image::Primary, stars::Image::Secondary].iter().filter_map(|w| sx.exact(d, *w)).filter(|p| p.0 > 8.0 && p.0 < 1272.0 && p.1 > 8.0 && p.1 < 712.0).count();
                if hit == 0 { continue; }
                found += 1;
                let f = render_frame(&sc, &s.camera, tau, &s.nu);
                let nb = f.nu.len();
                // Connected groups: take the brightest pixel, sum 9 x 9 around it, blank, repeat.
                let mut w: Vec<f64> = (0..1280 * 720).map(|k| f.i[k * nb + 2] as f64 * s.camera.omega_pix((k % 1280) as f64 + 0.5, (k / 1280) as f64 + 0.5)).collect();
                for _ in 0..2 {
                    let (k, m) = w.iter().enumerate().fold((0, 0.0), |a, (k, v)| if *v > a.1 { (k, *v) } else { a });
                    if m <= 0.0 { break; }
                    let (x0, y0) = ((k % 1280) as i64, (k / 1280) as i64);
                    let mut c = [0.0; 3];
                    for y in (y0 - 4).max(0)..(y0 + 5).min(720) {
                        for x in (x0 - 4).max(0)..(x0 + 5).min(1280) {
                            let p = &mut w[(y * 1280 + x) as usize];
                            c = [c[0] + *p, c[1] + *p * (x as f64 + 0.5), c[2] + *p * (y as f64 + 0.5)];
                            *p = 0.0;
                        }
                    }
                    if x0 > 5 && x0 < 1274 && y0 > 5 && y0 < 714 {
                        spots.push(json!({"flux": c[0], "x": c[1] / c[0], "y": c[2] / c[0]}));
                    }
                }
                println!("PROBE {}", json!({"proj": format!("{proj:?}"), "f_px": s.camera.f_px, "tau": tau, "r": ev.r_cm, "beta": ev.beta, "r_hat": ev.r_hat, "normal": ev.orbit_normal, "dir": d, "amp": amp, "t": t_src, "nu": f.nu[2], "spots": spots}));
            }
        }
    }
}

/// Selected pixels of the hero shot without sky, and the trace of the same sight lines.
#[test]
#[ignore = "audit probe, prints numbers"]
fn probe_disc_pixels() {
    let mut sh = Shot::read(&manifest::repo().join("shots/hero.toml")).unwrap();
    sh.sky = None;
    (sh.camera.width, sh.camera.height) = (1920, 1080);
    sh.disc_grid = [257, 512];
    for (name, black, tau) in [("iron", false, 0.0), ("iron", false, 5e-4), ("black", true, -4e-4)] {
        let mut sh = sh.clone();
        if black { sh.star.surface = shot::SurfaceSpec::BlackBody { t_k: 5.3e5 }; }
        let s = Session::open(sh).unwrap();
        let ev = s.optics.event(tau);
        let f = s.render(tau);
        let nb = f.nu.len();
        let p = f.quv.as_ref();
        for i in 0..12u64 {
            let r = 0.95 * f.report.star_radius_px * mock::uniform(5, 2 * i).sqrt();
            let a = 6.283185 * mock::uniform(5, 2 * i + 1);
            let (x, y) = ((960.0 + r * a.cos()) as usize, (540.0 + r * a.sin()) as usize);
            let t = s.trace(tau, x as f64 + 0.5, y as f64 + 0.5);
            if !t.hit { continue; }
            let steps: std::collections::BTreeMap<String, serde_json::Value> = t.steps.iter().map(|s| (s["quantity"].as_str().unwrap().to_string(), s["value"].clone())).collect();
            let b = 5;
            let q = p.map_or([0.0; 3], |p| { let k = ((y - p.y0) * p.w + x - p.x0) * 3 * nb; [p.v[k + b], p.v[k + nb + b], p.v[k + 2 * nb + b]] });
            println!("DISC {}", json!({"name": name, "tau": tau, "f_px": s.camera.f_px, "r": ev.r_cm, "beta": ev.beta, "r_hat": ev.r_hat, "normal": ev.orbit_normal, "axes": s.star_axes, "x": x, "y": y, "w": 1920, "h": 1080, "nu": f.nu[b], "b": b,
                "frame": [f.i[(y * f.width + x) * nb + b], q[0], q[1], q[2]], "steps": steps}));
        }
    }
}

/// Diffuse light of a real, structured map: the frame against `ns-sky` itself
/// on the exact ray of each pixel.
#[test]
#[ignore = "audit probe, prints numbers"]
fn probe_diffuse_map() {
    let sh = Shot::read(&manifest::repo().join("shots/video.toml")).unwrap();
    let dir = sh.sky.as_ref().unwrap().catalogue.clone();
    let sky = ns_sky::Sky::open(&dir).unwrap();
    // Look at the brightest place of a coarse scan.
    let mut best = (0.0, [0.0; 3]);
    for i in 0..200_000u64 {
        let u = |k| mock::uniform(5, 2 * i + k);
        let z = 2.0 * u(0) - 1.0;
        let (sn, cs) = (6.283185307179586 * u(1)).sin_cos();
        let d = [(1.0 - z * z).sqrt() * cs, (1.0 - z * z).sqrt() * sn, z];
        let v = sky.diffuse_i_nu(d, 5.5e14);
        if v > best.0 { best = (v, d); }
    }
    let mut sh = sh;
    sh.star.surface = shot::SurfaceSpec::BlackBody { t_k: 5.3e5 };
    let (e1, _) = perp_basis(best.1);
    // Star 15 degrees off the bright place, far out, so that aberration and lensing are weak.
    let look = unit(comb(best.1, 15f64.to_radians().cos(), e1, 15f64.to_radians().sin()));
    sh.orbit.look = look;
    sh.orbit.up = unit(cross(look, best.1));
    let s = Session::open(sh).unwrap();
    for tau in [0.0] {
        let ev = s.optics.event(tau);
        let mut sc = s.scene(tau);
        sc.stars = None;
        let f = render_frame(&sc, &s.camera, tau, &s.nu);
        let nb = f.nu.len();
        let v = camera::View::new(&s.camera, &ev);
        let (rg, r) = (s.optics.r_g_cm(), ev.r_cm);
        // nu_inf direction and value at a point of the image, straight from ns-sky.
        let direct = |x: f64, y: f64| -> f64 {
            let (d, m) = v.to_static(s.camera.ray(x, y));
            let st = scale(ev.r_hat, -1.0);
            let th = norm(cross(m, st)).atan2(dot(m, st));
            let phi = std::f64::consts::PI - ns_gr::exact::sweep_to_infinity(rg, r, th);
            let p = unit(comb(m, 1.0, st, -dot(m, st)));
            let g = d / ev.lapse;
            g.powi(3) * sky.diffuse_i_nu(unit(comb(st, phi.cos(), p, phi.sin())), f.nu[1] / g)
        };
        // The same through the renderer's cube map, on the exact ray, for the footprint of one pixel.
        let cube = s.sky.as_ref().unwrap().diffuse.as_ref().unwrap();
        let by_cube = |x: f64, y: f64| -> f64 {
            let (d, m) = v.to_static(s.camera.ray(x, y));
            let st = scale(ev.r_hat, -1.0);
            let th = norm(cross(m, st)).atan2(dot(m, st));
            let phi = std::f64::consts::PI - ns_gr::exact::sweep_to_infinity(rg, r, th);
            let p = unit(comb(m, 1.0, st, -dot(m, st)));
            let g = d / ev.lapse;
            let mut w = vec![0f32; sky.diffuse_basis().0];
            cube.weights(unit(comb(st, phi.cos(), p, phi.sin())), 1.0 / s.camera.f_px, &mut w);
            let b = sky.diffuse_at_nu(f.nu[1] / g);
            g.powi(3) * (0..w.len()).map(|k| w[k] as f64 * b[k] as f64).sum::<f64>()
        };
        let mut split = [0.0; 2];
        let (mut sq, mut sw, mut n, mut errs, mut sums) = (0.0, 0.0, 0, vec![], [0.0; 2]);
        for i in 0..60_000u64 {
            let (x, y) = ((3840.0 * mock::uniform(31, 2 * i)) as usize, (2160.0 * mock::uniform(31, 2 * i + 1)) as usize);
            if (x as f64 - 1920.0).hypot(y as f64 - 1080.0) < 520.0 { continue; }
            // Mean over the pixel, 3 x 3.
            let want: f64 = (0..9).map(|k| direct(x as f64 + (k % 3) as f64 / 3.0 + 1.0 / 6.0, y as f64 + (k / 3) as f64 / 3.0 + 1.0 / 6.0)).sum::<f64>() / 9.0;
            let got = f.i[(y * f.width + x) * nb + 1] as f64;
            sums[0] += got;
            sums[1] += want;
            if want <= 0.0 { continue; }
            sq += (got - want).powi(2);
            sw += want * want;
            let c = by_cube(x as f64 + 0.5, y as f64 + 0.5);
            split = [split[0] + (c - want).powi(2), split[1] + (got - c).powi(2)];
            errs.push((got / want - 1.0).abs());
            n += 1;
        }
        errs.sort_by(|a, b| a.total_cmp(b));
        let q = |p: f64| errs[((errs.len() - 1) as f64 * p) as usize];
        println!("DIFFUSE tau {tau}: {n} lit pixels; rms error over rms signal {:.3}; relative error median {:.3}, 84 % {:.3}, 99 % {:.3}; summed light frame/direct {:.4}", (sq / sw as f64).sqrt(), q(0.5), q(0.84), q(0.99), sums[0] / sums[1]);
        println!("DIFFUSE split, rms over rms signal: cube map against ns-sky {:.3}, 8 px blocks against the cube map {:.3}", (split[0] / sw as f64).sqrt(), (split[1] / sw as f64).sqrt());
    }
}

/// The emissivity table behind both the frame and the trace, against `ns-surf`
/// itself, on the pixels of the hero.
#[test]
#[ignore = "audit probe, prints numbers"]
fn probe_emissivity_table() {
    use flyby::surface::*;
    let mut sh = Shot::read(&manifest::repo().join("shots/hero.toml")).unwrap();
    sh.sky = None;
    let s = Session::open(sh.clone()).unwrap();
    let m = Magnetised::new(&sh.star, (3.3e14, 1.3e15), Nodes::default()).unwrap();
    let pose = s.pose(0.0);
    let f = s.render(0.0);
    let nb = f.nu.len();
    for b in [0usize, 8, 15] {
        let i_max = (0..3840 * 2160).map(|k| f.i[k * nb + b]).fold(0f32, f32::max) as f64;
        let (mut worst, mut sq, mut n) = ([0f64; 4], [0f64; 4], 0);
        let mut at = [(0, 0); 4];
        for i in 0..400u64 {
            let r = f.report.star_radius_px * (0.995 * mock::uniform(41, 2 * i)).sqrt();
            let a = 6.283185307 * mock::uniform(41, 2 * i + 1);
            let (x, y) = ((1920.0 + r * a.cos()) as usize, (1080.0 + r * a.sin()) as usize);
            let t = s.trace(0.0, x as f64 + 0.5, y as f64 + 0.5);
            if !t.hit { continue; }
            let get = |q: &str| -> V3 { serde_json::from_value(t.steps.iter().find(|v| v["quantity"] == q).unwrap()["value"].clone()).unwrap() };
            let g = t.steps.iter().find(|v| v["quantity"] == "frequency ratio g = nu_cam/nu_em").unwrap()["value"].as_f64().unwrap();
            let (nn, k) = (unit(get("surface point, star axes")), unit(get("photon direction at the surface, star axes")));
            let (mut o, mut d) = ([[0.0; 4]; 1], [[0.0; 4]; 1]);
            m.radiance(nn, k, pose.phi_rot, &[f.nu[b] / g], &mut o);
            m.direct(nn, k, pose.phi_rot, &[f.nu[b] / g], &mut d);
            n += 1;
            for c in 0..4 {
                let e = g.powi(3) * (o[0][c] - d[0][c]).abs() / i_max;
                sq[c] += e * e;
                if e > worst[c] { (worst[c], at[c]) = (e, (x, y)); }
            }
        }
        println!("TABLE band {b}: {n} pixels, table - ns-surf over I_max for I, Q, U, V: rms {:.1e} {:.1e} {:.1e} {:.1e}, largest {:.1e} {:.1e} {:.1e} {:.1e} at {at:?}", (sq[0] / n as f64).sqrt(), (sq[1] / n as f64).sqrt(), (sq[2] / n as f64).sqrt(), (sq[3] / n as f64).sqrt(), worst[0], worst[1], worst[2], worst[3]);
    }
}

/// Image over quadrature - 1 for I, the band where it is largest.
fn worst_flux_error(r: &FrameReport, nb: usize) -> f64 {
    (0..nb).map(|b| r.star_flux_image[b] / r.star_flux[b] - 1.0).fold(0.0, |a: f64, e| if e.abs() > a.abs() { e } else { a })
}

/// Flux of the hero's own iron star through the switch, with the grid of the
/// video and the production quadrature.
#[test]
#[ignore = "audit probe, prints numbers"]
fn probe_iron_switch() {
    let mut sh = Shot::read(&manifest::repo().join("shots/video.toml")).unwrap();
    sh.sky = None;
    let s = Session::open(sh).unwrap();
    let r_px = |tau: f64| {
        let ev = s.optics.event(tau);
        disc::DiscGeom::new(&s.camera, &camera::View::new(&s.camera, &ev), &lens::LensTable::new(&*s.optics.lens(ev.r_cm))).radius_px
    };
    for want in [2.0, disc::CLOUD_RADIUS_HEAT_PX, 120.0, 478.0] {
        let (mut lo, mut hi) = (0.0, s.clock.tau_end_s);
        for _ in 0..60 {
            let m = 0.5 * (lo + hi);
            if r_px(m) > want { lo = m } else { hi = m }
        }
        for tau in [lo, hi] {
            let run = |nodes: usize, grid: [usize; 2]| {
                let mut sc = s.scene(tau);
                sc.disc_grid = disc::DiscGrid { n_q: grid[0], n_az: grid[1], flux_nodes: nodes };
                render_tiles(&sc, &s.camera, tau, &s.nu, &|_| ())
            };
            let (a, b, c) = (run(192, [65, 128]), run(768, [65, 128]), run(768, [513, 1024]));
            let e = |r: &FrameReport| worst_flux_error(r, s.nu.len());
            println!("SWITCH {:.3} px {}: image/quadrature - 1: production {:+.1e}, 768 nodes {:+.1e}; image with grid [65,128] over grid [513,1024] - 1 {:+.1e}; reported grid residual {:.1e} and {:.1e}; Q/I {:+.3e} against {:+.3e}", a.star_radius_px, a.star_mode, e(&a), e(&b), a.star_flux_image[0] / c.star_flux_image[0] - 1.0, a.disc_grid_residual, c.disc_grid_residual, a.star_flux_image[4] / a.star_flux_image[0], c.star_flux_image[4] / c.star_flux_image[0]);
        }
    }
}

/// Finding 2. The bar for the flux through the point/disc switch is 1e-6; the
/// lane's numbers are for black bodies with a heat map. This is the star of
/// `shots/video.toml` with the shot's own grid.
#[test]
#[ignore = "RED, audit finding: 5e-6 against a bar of 1e-6"]
fn red_iron_star_keeps_its_flux_through_the_switch() {
    let mut sh = Shot::read(&manifest::repo().join("shots/video.toml")).unwrap();
    sh.sky = None;
    let s = Session::open(sh).unwrap();
    let mut worst = 0f64;
    for n in [1250, 1260, 1270, 1280, 1290, 2340, 2350, 2360] {
        let tau = s.clock.frame(n).tau_s;
        let r = render_tiles(&s.scene(tau), &s.camera, tau, &s.nu, &|_| ());
        let e = worst_flux_error(&r, s.nu.len());
        println!("frame {n}: {:.3} px {}: image over quadrature - 1 = {e:+.1e} (bar 1e-6)", r.star_radius_px, r.star_mode);
        worst = worst.max(e.abs());
    }
    assert!(worst < 1e-6, "flux error {worst:.1e} at the switch, bar 1e-6");
}

struct Cavity(SpectralLibrary);
impl DiffuseSky for Cavity {
    fn source(&self) -> Provenance {
        Provenance::new("MOCK isotropic cavity", &[])
    }
    fn components(&self) -> &SpectralLibrary {
        &self.0
    }
    fn weights(&self, _d: V3, _w: f64, out: &mut [f32]) {
        out[0] = 1.0;
    }
}

/// A black star in thermal equilibrium with an isotropic sky (Tolman:
/// T_star lapse(R) = T_sky at infinity) cannot be seen: every pixel is
/// B_nu(T_sky D/lapse), on the disc, off it and across the limb.
#[test]
#[ignore = "RED, audit finding: the sky at the limb is cut by the pixel, the star by the core PSF"]
fn red_star_in_equilibrium_with_the_sky_is_invisible() {
    let t_star = 6000.0;
    for w in [640, 1280] {
        let mut sh = shot(w, w * 9 / 16);
        sh.star.surface = shot::SurfaceSpec::BlackBody { t_k: t_star };
        let s = Session::open(sh).unwrap();
        let t_sky = t_star * (1.0 - s.optics.r_g_cm() / s.optics.star_radius_cm()).sqrt();
        let sky = Cavity(SpectralLibrary::tabulate(1e14, 3e15, 600, 1, |_, nu| ns_core::spectral::planck_nu(nu, t_sky)));
        let ev = s.optics.event(0.0);
        let mut sc = s.scene(0.0);
        sc.diffuse = Some(&sky);
        let f = render_frame(&sc, &s.camera, 0.0, &s.nu);
        let (v, nb, rad) = (camera::View::new(&s.camera, &ev), f.nu.len(), f.report.star_radius_px);
        // Largest error on the disc, at the limb, off it; and the summed light of the limb.
        let (mut e, mut sum) = ([0f64; 3], [0f64; 2]);
        for y in 0..f.height {
            for x in 0..f.width {
                let c = s.camera.ray(x as f64 + 0.5, y as f64 + 0.5);
                let want = ns_core::spectral::planck_nu(f.nu[0], t_sky * v.to_static(c).0 / ev.lapse);
                let got = f.i[(y * f.width + x) * nb] as f64;
                let d = (x as f64 + 0.5 - 0.5 * f.width as f64).hypot(y as f64 + 0.5 - 0.5 * f.height as f64) - rad;
                let z = if d < -4.0 { 0 } else if d < 4.0 { 1 } else { 2 };
                e[z] = e[z].max((got / want - 1.0).abs());
                if z == 1 {
                    sum = [sum[0] + got, sum[1] + want];
                }
            }
        }
        println!("limb radius {rad:.1} px: largest |I/B_nu(T_sky D/lapse) - 1| on the disc {:.1e}, within 4 px of the limb {:.1e}, off the disc {:.1e}; summed light of the limb {:+.1e} (tol 1e-3)", e[0], e[1], e[2], sum[0] / sum[1] - 1.0);
        assert!(e[0] < 1e-3 && e[2] < 1e-3, "{e:?}");
        assert!(e[1] < 1e-3, "limb: {:.1e}", e[1]);
    }
}

/// What a reader of the file must be told about the sky and about V.
#[test]
#[ignore = "RED, audit finding: the manifest is silent on both"]
fn red_manifest_names_the_partial_sky_and_the_sign_of_v() {
    let s = Session::open(Shot::read(&manifest::repo().join("shots/hero.toml")).unwrap()).unwrap();
    let r = render_tiles(&s.scene(0.0), &s.camera, 0.0, &s.nu, &|_| ());
    let m = s.manifest(0.0, None, &r, "").unwrap();
    let text = format!("{} {}", m["mocks"], m["assumptions"]).to_lowercase();
    let find = |k: &str| -> String { fn walk(v: &serde_json::Value, k: &str) -> Option<String> { match v { serde_json::Value::Object(o) => o.get(k).and_then(|v| v.as_str()).map(String::from).or_else(|| o.values().find_map(|v| walk(v, k))), _ => None } } walk(&m, k).unwrap() };
    let (sky, sign) = (text.contains("patch") || text.contains("partial") || text.contains("part of the sky"), find("stokes").contains("V > 0"));
    println!("mocks {}; mocks or assumptions say the sky is a patch (60 of 3386 Gaia files): {sky}; stokes line states the sense of V > 0: {sign}\nstokes: {}", m["mocks"], find("stokes"));
    assert!(sky && sign, "sky {sky}, sign of V {sign}");
}

/// Absolute flux through `sky::load`, which no test of the lane looks at: the
/// Sun in the catalogue as the renderer holds it, against a black body of
/// 5772 K and 6.957e10 cm at the star's 123 pc (good to about 10 % in the red).
#[test]
#[ignore = "audit probe, prints numbers"]
fn probe_sun_flux() {
    let sh = Shot::read(&manifest::repo().join("shots/video.toml")).unwrap();
    let sky = sky::load(&sh.sky.as_ref().unwrap().catalogue).unwrap();
    let p = &sky.points;
    let i = (0..p.len()).max_by(|a, b| {
        let c = |i: usize| p.x[i] as f64 * sky.sun_dir[0] + p.y[i] as f64 * sky.sun_dir[1] + p.z[i] as f64 * sky.sun_dir[2];
        c(*a).total_cmp(&c(*b))
    }).unwrap();
    let omega = std::f64::consts::PI * (6.957e10f64 / (123.0 * 3.0856775814913673e18)).powi(2);
    for nu in [4.0e14, 4.6e14, 5.5e14] {
        let (got, want) = (p.amp[i] as f64 * p.library.eval(p.spec[i] as usize, nu), omega * ns_core::spectral::planck_nu(nu, 5772.0));
        println!("SUN nu {nu:e} Hz: catalogue in the renderer {got:.4e} erg/s/cm^2/Hz, black body {want:.4e}, ratio {:.3}", got / want);
    }
}
