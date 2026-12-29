mod common;
use common::*;
use ns_core::spectral::planck_nu;
use ns_render::math::*;
use ns_render::mock::*;
use ns_render::*;
use std::f64::consts::PI;

fn flux_in_image(f: &Frame, cam: &Camera, b: usize) -> f64 {
    let nb = f.nu.len();
    let mut s = 0.0;
    for y in 0..f.height {
        for x in 0..f.width {
            s += f.i[(y * f.width + x) * nb + b] as f64 * cam.omega_pix(x as f64 + 0.5, y as f64 + 0.5);
        }
    }
    s
}

/// A sphere of isotropic radiance B seen by a camera at rest in flat space has
/// integral I dOmega = 2 pi B (1 - cos theta_l), sin theta_l = R/r, exactly,
/// whatever its size on the image.
#[test]
fn static_star_flux_is_the_closed_form_through_the_transition() {
    let c = cam(256, 256, 10.0);
    let s = bb();
    println!("{:>12} {:>7} {:>22} {:>22} {:>9} {:>9}", "radius [px]", "mode", "2 pi B (1-cos th)", "image flux", "rel err", "ref err");
    for px in [0.02, 0.5, 1.0, 3.0, 8.0, 20.0, 19.9, 19.999, 20.001, 20.1, 45.0, 60.0, 100.0] {
        let r = 1.2e6 / (px / c.f_px as f64).sin();
        let o = flat(r, 0.0);
        let f = render_frame(&scene(&o, &s, None, None), &c, 0.0, &NU8);
        for b in [0, 7] {
            let half: f64 = 0.5 * (1.2e6 / r).asin();
            let e = 4.0 * PI * planck_nu(NU8[b], s.t_k) * half.sin().powi(2);
            let g = flux_in_image(&f, &c, b);
            let (d, q) = (g / e - 1.0, f.report.star_flux[b] / e - 1.0);
            println!("{:12.4} {:>7} {e:22.12e} {g:22.12e} {d:+9.1e} {q:+9.1e}", f.report.star_radius_px, f.report.star_mode);
            assert!(d.abs() < 1e-6, "radius {px} px band {b}: {d:e}");
            assert!(q.abs() < 1e-7); // f32 grid nodes
        }
    }
}

/// The two ways to draw the star agree pixel by pixel where they hand over.
#[test]
fn cloud_and_raster_give_the_same_picture_at_the_switch() {
    let c = cam(128, 128, 5.0);
    let at = |px: f64| {
        let o = flat(1.2e6 / (px / c.f_px as f64).sin(), 0.0);
        render_frame(&scene(&o, &Patterned, None, None), &c, 0.0, &NU8)
    };
    let (a, b) = (at(19.9999), at(20.0001));
    assert_eq!((a.report.star_mode.as_str(), b.report.star_mode.as_str()), ("cloud", "raster"));
    let top = a.i.iter().copied().fold(0f32, f32::max);
    let d = a.i.iter().zip(&b.i).map(|(x, y)| (x - y).abs() / top).fold(0f32, f32::max);
    let (p, q) = (a.quv.unwrap(), b.quv.unwrap());
    let dq = (0..128 * 128 * 24).map(|k| {
        let get = |p: &frame::Patch| { let (x, y) = (k / 24 % 128, k / 24 / 128); if x >= p.x0 && x < p.x0 + p.w && y >= p.y0 && y < p.y0 + p.h { p.v[((y - p.y0) * p.w + x - p.x0) * 24 + k % 24] } else { 0.0 } };
        (get(&p) - get(&q)).abs() / top
    }).fold(0f32, f32::max);
    // Pixels whose PSF stays 3 px clear of the limb.
    let inner = (0..128 * 128).filter(|k| ((k % 128) as f64 - 63.5).hypot((k / 128) as f64 - 63.5) < 15.0);
    let di = inner.flat_map(|k| (0..8).map(move |b| k * 8 + b)).map(|k| (a.i[k] - b.i[k]).abs() / top).fold(0f32, f32::max);
    println!("largest pixel difference cloud - raster over the peak: I {d:.1e}, QUV {dq:.1e} at the limb, I {di:.1e} inside");
    println!("(tol 6e-3 at the limb, where 256 samples per pixel scatter by up to 0.5/16 = 3e-2; 5e-5 inside)");
    assert!(d < 6e-3 && dq < 6e-3 && di < 5e-5);
}

/// A limb-darkened, position-dependent, polarised surface: the image must
/// reproduce the high-order quadrature flux on both sides of the switch.
struct Patterned;
impl SurfaceRadiance for Patterned {
    fn source(&self) -> Provenance {
        Provenance::new("MOCK patterned surface", &[])
    }
    fn radiance(&self, n: V3, k: V3, _p: f64, nu: &[f64], out: &mut [[f64; 4]]) {
        let mu = dot(n, k).clamp(0.0, 1.0);
        for (v, o) in nu.iter().zip(out) {
            let i = 1e-2 * (v / 5e14).powi(2) * (0.4 + 0.6 * mu) * (1.0 + 0.3 * n[2] + 0.2 * n[0] * n[1]);
            *o = [i, 0.3 * i * (1.0 - mu * mu), 0.1 * i * (1.0 - mu * mu) * n[0], 0.05 * i * n[1] * mu];
        }
    }
}

#[test]
fn patterned_star_flux_is_conserved_by_the_raster_and_the_cloud() {
    let c = cam(512, 256, 12.0);
    println!("{:>11} {:>7} {:>9} {:>9} {:>9} {:>9}", "radius [px]", "mode", "I", "Q", "U", "V");
    let mut bad = false;
    for px in [2.0, 10.0, 19.99, 20.01, 45.0, 110.0] {
        for beta in [0.0, 0.35] {
            let o = flat(1.2e6 / (px / c.f_px as f64).sin(), beta);
            let f = render_frame(&scene(&o, &Patterned, None, None), &c, 0.0, &NU8);
            let r = &f.report;
            let e: Vec<f64> = (0..4).map(|s| (r.star_flux_image[8 * s + 3] - r.star_flux[8 * s + 3]) / r.star_flux[3]).collect();
            println!("{:11.3} {:>7} {:+9.1e} {:+9.1e} {:+9.1e} {:+9.1e}  beta {beta}", r.star_radius_px, r.star_mode, e[0], e[1], e[2], e[3]);
            bad |= e.iter().any(|v| v.abs() >= 1e-6);
        }
    }
    assert!(!bad, "a flux error above 1e-6 in the table");
}

/// R2: a black-body cavity stays a black body at T D in every pixel, for any
/// lens and any motion (invariance of I_nu/nu^3).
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

#[test]
fn isotropic_sky_stays_planckian_at_the_shifted_temperature() {
    let t = 6000.0;
    let sky = Cavity(SpectralLibrary::tabulate(LIB_RANGE.0, LIB_RANGE.1, 200, 1, |_, nu| planck_nu(nu, t)));
    for p in [Projection::Pinhole, Projection::Equidistant] {
        let c = Camera::with_hfov(960, 540, 1.2, p, Pointing::Track);
        let o = ToyOptics { flat: flat(1e7, 0.5), rg_over_r: 0.04, r_g: 4e5 };
        let ev = o.event(3e-4);
        let f = render_frame(&scene(&o, &bb(), None, Some(&sky)), &c, 3e-4, &NU8);
        let g = 1.0 / (1.0f64 - 0.25).sqrt();
        let v = camera::View::new(&c, &ev);
        let mut worst = 0f64;
        let mut n = 0;
        for y in 0..540 {
            for x in 0..960 {
                let m = c.ray(x as f64 + 0.5, y as f64 + 0.5);
                if m[2].acos() < 0.25 {
                    continue; // the star and its limb pixels
                }
                // Doppler factor from the camera-frame angle, independent of View.
                let w = add(comb(v.triad[0], m[0], v.triad[1], m[1]), scale(v.triad[2], m[2]));
                let d = 1.0 / (g * (1.0 - dot(ev.beta, w))) / ev.lapse;
                for b in 0..8 {
                    let e = planck_nu(NU8[b], t * d);
                    worst = worst.max((f.i[(y * 960 + x) * 8 + b] as f64 / e - 1.0).abs());
                    n += 1;
                }
            }
        }
        println!("{p:?}: {n} pixel-bands against B_nu(T D/lapse), worst rel err {worst:.1e} (tol 3e-4: block interpolation, falls as 1/f_px^2, 22 times smaller at 4k)");
        assert!(worst < 3e-4);
    }
}

/// One star: position from the exact map, flux from mag D^3/D_b^2 F(nu/D).
#[test]
fn point_sources_carry_exact_flux_to_the_exact_place() {
    let lib = blackbody_library(4, (3000.0, 30000.0), LIB_RANGE, 200, 5e14);
    let t = |s: usize| 3000.0 * 10f64.powf(s as f64 / 3.0);
    let o = ToyOptics { flat: flat(1e7, 0.4), rg_over_r: 0.04, r_g: 4e5 };
    let c = cam(256, 144, 50.0);
    let ev = o.event(0.0);
    let v = camera::View::new(&c, &ev);
    let lt = lens::LensTable::new(&*o.lens(ev.r_cm));
    let mut worst = (0f64, 0f64);
    let mut n = 0;
    for k in 0..120u64 {
        // Pick an image position, find the source that lies behind it.
        let (px, py) = (8.0 + 240.0 * uniform(3, 4 * k), 8.0 + 128.0 * uniform(3, 4 * k + 1));
        let (d, m) = v.to_static(c.ray(px, py));
        let s = v.s_hat;
        let th = norm(cross(m, s)).atan2(dot(m, s));
        if th < lt.theta_limb * 1.02 {
            continue;
        }
        let phi = lt.sky_angle(th);
        let p = unit(comb(m, 1.0, s, -dot(m, s)));
        let dir = unit(comb(s, phi.cos(), p, phi.sin()));
        let sp = (k % 4) as usize;
        let cat = PointCatalogue::build(&[dir], &[1e-22], &[sp as u16], lib.clone(), Provenance::new("MOCK one star", &[]));
        let f = render_frame(&scene(&o, &Dark, Some(&cat), None), &c, 0.0, &NU8);
        // Magnification by differencing the supplied lens itself.
        let h = 1e-6;
        let l = o.lens(ev.r_cm);
        let dphi = (l.sky_angle(th + h) - l.sky_angle(th - h)) / (2.0 * h);
        let mag = (th.sin() / phi.sin() / dphi).abs();
        let dt = d / ev.lapse;
        let mut cx = [0.0; 3];
        for y in 0..144 {
            for x in 0..256 {
                let q = f.i[(y * 256 + x) * 8 + 4] as f64 * c.omega_pix(x as f64 + 0.5, y as f64 + 0.5);
                // The other image of the star is far away: gate to 5 pixels.
                if (x as f64 + 0.5 - px).abs() < 5.0 && (y as f64 + 0.5 - py).abs() < 5.0 {
                    cx = add(cx, [q, q * (x as f64 + 0.5), q * (y as f64 + 0.5)]);
                }
            }
        }
        let e = mag * dt.powi(3) / (d * d) * 1e-22 * planck_nu(NU8[4] / dt, t(sp)) / planck_nu(5e14, t(sp));
        if (cx[0] / e - 1.0).abs() > 2e-5 {
            println!("   flux err {:+.1e} at theta {th:.4}, Phi {phi:+.4}, mag {mag:.3}, spectrum {sp}", cx[0] / e - 1.0);
        }
        worst.0 = worst.0.max((cx[0] / e - 1.0).abs());
        worst.1 = worst.1.max((cx[1] / cx[0] - px).hypot(cx[2] / cx[0] - py));
        n += 1;
    }
    println!("{n} single-star frames: worst flux error {:.1e} (tol 5e-6), worst centroid error {:.1e} px (tol 4e-4: f32 directions, 6e-8 rad, at this focal length)", worst.0, worst.1);
    assert!(n > 90 && worst.0 < 5e-6 && worst.1 < 4e-4);
}

/// No emission from the star.
struct Dark;
impl SurfaceRadiance for Dark {
    fn source(&self) -> Provenance {
        Provenance::new("MOCK dark star", &[])
    }
    fn radiance(&self, _n: V3, _k: V3, _p: f64, _nu: &[f64], out: &mut [[f64; 4]]) {
        out.fill([0.0; 4]);
    }
}

/// Star spectra as `ns-sky` delivers them: piecewise linear, with lines.
fn lined_library() -> SpectralLibrary {
    let smooth = mock::star_library(LIB_RANGE);
    let n = smooth.n_nu;
    let v = smooth.spectra.iter().enumerate().map(|(i, v)| v * (1.0 - 0.8 * uniform(17, i as u64).powi(6) as f32)).collect();
    SpectralLibrary::new(LIB_RANGE.0, LIB_RANGE.1, n, v, spectra::Interp::Linear)
}

/// Whole frames of stars against a renderer without chunks, polynomials,
/// tables, merging, tiles or f32: every star exact, one by one, in f64.
/// Returns (total flux error, summed |difference| over the sum, largest
/// difference in units of the brightest pixel), and the frame's report.
fn against_reference(cat: &PointCatalogue, o: &ToyOptics, c: &Camera, nu: &[f64]) -> ((f64, f64, f64), FrameReport) {
    let ev = o.event(0.0);
    let v = camera::View::new(c, &ev);
    let lt = lens::LensTable::new(&*o.lens(ev.r_cm));
    let tb = stars::ImageTables::new(&lt);
    let sx = stars::StarXform::new(cat, &lt, &tb, &v, c);
    let f = render_frame(&scene(o, &Dark, Some(cat), None), c, 0.0, nu);
    let (w, h, nb) = (c.width, c.height, nu.len());
    let mut reference = vec![0f64; w * h * nb];
    let mut drawn = 0;
    for i in 0..cat.len() {
        let d = unit([cat.x[i] as f64, cat.y[i] as f64, cat.z[i] as f64]);
        for which in [stars::Image::Primary, stars::Image::Secondary] {
            let Some((x, y, db, wt)) = sx.exact(d, which) else { continue };
            if !(x > -2.0 && x < w as f64 + 2.0 && y > -2.0 && y < h as f64 + 2.0) {
                continue;
            }
            drawn += 1;
            let ((ix, wx), (iy, wy)) = (psf::weights_f64(x), psf::weights_f64(y));
            let flux: Vec<f64> = nu
                .iter()
                .map(|nu| {
                    // Linear in ln(nu) between the library's samples.
                    let u = ((nu * ev.lapse / db).ln() - cat.library.ln_nu0) / cat.library.dln_nu;
                    let k = u.floor() as usize;
                    let s = &cat.library.spectra[cat.spec[i] as usize * cat.library.n_nu + k..];
                    let (a, b, t) = (s[0] as f64, s[1] as f64, u - k as f64);
                    wt * cat.amp[i] as f64 * (a + (b - a) * t)
                })
                .collect();
            for r in 0..4 {
                for q in 0..4 {
                    let (px, py) = (ix as i64 + q as i64, iy as i64 + r as i64);
                    if px >= 0 && py >= 0 && px < w as i64 && py < h as i64 {
                        let om = c.omega_pix(px as f64 + 0.5, py as f64 + 0.5);
                        for b in 0..nb {
                            reference[(py as usize * w + px as usize) * nb + b] += flux[b] * wx[q] * wy[r] / om;
                        }
                    }
                }
            }
        }
    }
    assert_eq!(drawn, f.report.sources_drawn, "star images");
    let (sum, peak) = (reference.iter().sum::<f64>(), reference.iter().copied().fold(0.0, f64::max));
    let d: Vec<f64> = f.i.iter().zip(&reference).map(|(a, b)| *a as f64 - b).collect();
    let total = d.iter().sum::<f64>() / sum;
    ((total, d.iter().map(|v| v.abs()).sum::<f64>() / sum, d.iter().map(|v| v.abs()).fold(0.0, f64::max) / peak), f.report)
}

#[test]
fn star_fields_match_a_star_by_star_reference() {
    let cat = catalogue(200_000, 5, unit([0.1, 0.4, 1.0]), lined_library(), &mock::cool_pool(256));
    // Close by: lens axis, end of the secondary branch, fast camera.
    let near = ToyOptics { flat: flat(1e7, 0.4), rg_over_r: 0.04, r_g: 4e5 };
    let nu16: Vec<f64> = (0..11).map(|i| 3.7e14 + 4e13 * i as f64).collect();
    let views = [
        ("pinhole, 8 bands", cam(480, 270, 60.0), &NU8[..]),
        ("equidistant 200 deg, 4 bands", Camera::with_hfov(400, 300, 3.5, Projection::Equidistant, Pointing::Track), &NU8[..4]),
        ("pinhole, 11 bands", cam(200, 120, 90.0), &nu16[..]),
        ("pinhole, 2 bands", cam(320, 180, 40.0), &NU8[3..5]),
    ];
    for (name, c, nu) in views {
        let ((total, sum, peak), r) = against_reference(&cat, &near, &c, nu);
        println!("{name}: {} images; flux error {total:+.1e} (tol 1e-6), sum of |differences| {sum:.1e} (tol 6e-5: f32 positions), largest {peak:.1e} of the peak (tol 3e-5)", r.sources_drawn);
        assert!(total.abs() < 1e-6 && sum < 6e-5 && peak < 3e-5);
        assert!(r.sources_drawn > 1000);
    }
}

/// Far away the secondary images of the whole sky crowd around a star of less
/// than a pixel. Chunks of them are deposited once.
#[test]
fn merged_crowd_keeps_flux_and_place() {
    let cat = catalogue(200_000, 5, unit([0.1, 0.4, 1.0]), lined_library(), &mock::cool_pool(256));
    let far = ToyOptics { flat: flat(3e9, 0.02), rg_over_r: 2e-4, r_g: 4e5 };
    let c = cam(480, 270, 60.0);
    let ((total, sum, peak), r) = against_reference(&cat, &far, &c, &NU8);
    println!("{} images, {} merged; flux error {total:+.1e} (tol 1e-6), sum of |differences| {sum:.1e} (tol 6e-5), largest {peak:.1e} of the peak (tol 3e-5)", r.sources_drawn, r.sources_merged);
    assert!(r.sources_merged > 20_000, "too few merged for a test: {}", r.sources_merged);
    assert!(total.abs() < 1e-6 && sum < 6e-5 && peak < 3e-5);
    // The crowd alone: only stars beyond the corners of the image.
    let s = scale(far.event(0.0).r_hat, -1.0);
    let (mut d, mut a, mut p) = (vec![], vec![], vec![]);
    for i in 0..cat.len() {
        let n = unit([cat.x[i] as f64, cat.y[i] as f64, cat.z[i] as f64]);
        if dot(n, s) < 0.8 {
            (d.push(n), a.push(cat.amp[i]), p.push(cat.spec[i]));
        }
    }
    let crowd = PointCatalogue::build(&d, &a, &p, cat.library.clone(), Provenance::new("MOCK crowd", &[]));
    let ((total, sum, peak), r) = against_reference(&crowd, &far, &c, &NU8);
    println!("crowd: {} images, {} merged; flux error {total:+.1e} (tol 1e-6), sum of |differences| {sum:.1e} (tol 2e-4: 0.05 px merge radius), largest {peak:.1e} (tol 3e-4)", r.sources_drawn, r.sources_merged);
    assert!(r.sources_merged * 10 > r.sources_drawn * 9);
    assert!(total.abs() < 1e-6 && sum < 2e-4 && peak < 3e-4);
}

#[test]
fn frames_are_bit_identical_for_any_thread_count() {
    let pole = unit([0.1, 0.4, 1.0]);
    let cat = catalogue(50_000, 5, pole, mock::star_library(LIB_RANGE), &mock::cool_pool(256));
    let sky = BandSky::new(pole, LIB_RANGE);
    let o = ToyOptics { flat: flat(1e7, 0.4), rg_over_r: 0.04, r_g: 4e5 };
    let c = cam(640, 360, 60.0);
    let run = |n: usize| {
        let pool = rayon::ThreadPoolBuilder::new().num_threads(n).build().unwrap();
        pool.install(|| render_frame(&scene(&o, &Patterned, Some(&cat), Some(&sky)), &c, 2e-4, &NU8))
    };
    let a = run(1);
    for n in [2, 5, 12] {
        let b = run(n);
        let (si, sq, sr) = (a.i.iter().zip(&b.i).filter(|(x, y)| x.to_bits() != y.to_bits()).count(), a.quv == b.quv, a.report == b.report);
        println!("   differing I values {si}, quv equal {sq}, report equal {sr}, NaN {}", a.i.iter().filter(|v| v.is_nan()).count());
        let same = a.i.iter().zip(&b.i).all(|(x, y)| x.to_bits() == y.to_bits()) && a.quv == b.quv && a.report == b.report;
        println!("{n:2} threads against 1: {} values, bit-identical: {same}", a.i.len());
        assert!(same);
    }
}

/// A spectrum with a hard edge: linear interpolation keeps it non-negative and
/// inside its samples at every Doppler factor.
#[test]
fn linear_spectra_stay_between_their_samples() {
    let v: Vec<f32> = (0..232).map(|k| if k < 100 { 0.0 } else { 1.0 + (k % 7) as f32 }).collect();
    let lib = SpectralLibrary::new(1.5e14, 1.5e15, 232, v, spectra::Interp::Linear);
    let t = spectra::ShiftTable::<8>::new(&lib, &NU8, 0.98, (0.7, 1.4));
    let (mut lo, mut hi, mut worst) = (f32::MAX, f32::MIN, 0f64);
    for i in 0..=20_000 {
        let d = 0.7 + 0.7 * i as f64 / 20_000.0;
        for (b, s) in t.at(0, d as f32, d.ln() as f32).into_iter().enumerate() {
            (lo, hi) = (lo.min(s), hi.max(s));
            worst = worst.max((s as f64 - lib.eval(0, NU8[b] * 0.98 / d)).abs());
        }
    }
    println!("samples in [0, 7]; interpolated range [{lo}, {hi}]; largest distance to the direct interpolant {worst:.1e} (step between samples up to 7)");
    assert!(lo >= 0.0 && hi <= 7.0);
    // f32 places a point within 2e-5 of a sample step: 1.5e-4 of the largest step 7.
    assert!(worst < 5e-4);
}
