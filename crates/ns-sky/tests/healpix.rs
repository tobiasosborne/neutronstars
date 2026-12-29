use ns_sky::{healpix::*, vec3::*};
use proptest::prelude::*;

/// Gaia's source_id carries the level-12 nested pixel of the source
/// (source_id / 34359738368): positions and ids measured and computed by DPAC.
#[test]
fn gaia_source_ids_are_our_pixels() {
    for (id, ra, dec) in [
        (6914582336478705664u64, 310.95707253757945f64, -4.6247897820669985f64),
        (6914582336478706048, 310.9594538515811, -4.625302688650829),
        (235263503724564608, 51.64467155633236, 39.484657215669785),
        (415665118140313472, 9.63951695492825, 51.46623313406483),
    ] {
        let (_, _, u) = ns_sky::astro::triad(ra.to_radians(), dec.to_radians());
        assert_eq!(vec2pix(12, u), id >> 35, "source {id}");
    }
}

#[test]
fn centres_round_trip_at_every_pixel() {
    for level in 0..=6 {
        for p in 0..npix(level) as u64 {
            let u = pix2vec(level, p);
            assert!((norm(u) - 1.0).abs() < 1e-14);
            assert_eq!(vec2pix(level, u), p, "level {level}");
        }
    }
}

#[test]
fn pixels_have_equal_area() {
    // Monte-Carlo-free: a quasi-uniform fibonacci sphere, counts per base pixel.
    let n = 1_200_000usize;
    let mut c = [0u32; 48];
    let ga = std::f64::consts::PI * (3.0 - 5f64.sqrt());
    for i in 0..n {
        let z = 1.0 - (2 * i + 1) as f64 / n as f64;
        let (s, k) = ((1.0 - z * z).sqrt(), (ga * i as f64).sin_cos());
        c[vec2pix(1, [s * k.1, s * k.0, z]) as usize] += 1;
    }
    let want = n as f64 / 48.0;
    let worst = c.iter().map(|&v| (v as f64 / want - 1.0).abs()).fold(0.0, f64::max);
    println!("equal area: worst relative count error {worst:.2e}, tolerance 5e-3");
    assert!(worst < 5e-3, "{worst}");
}

proptest! {
    #[test]
    fn interior_points_belong_to_their_pixel(level in 0u32..13, r in any::<u64>(),
        fx in 0.001f64..0.999, fy in 0.001f64..0.999) {
        let p = r % npix(level) as u64;
        prop_assert_eq!(vec2pix(level, pix2vec_at(level, p, fx, fy)), p);
        // nesting: the parent pixel holds the same point
        if level > 0 {
            prop_assert_eq!(vec2pix(level - 1, pix2vec_at(level, p, fx, fy)), p >> 2);
        }
    }
}

/// Bilinear weights: positive, sum to one, reproduce a smooth field, and are
/// continuous across pixel and base-face edges.
#[test]
fn bilinear_interpolation_is_continuous_and_second_order() {
    let level = 6;
    let smooth = |u: V3| 1.0 + 0.7 * u[0] - 0.4 * u[1] * u[2] + 0.3 * u[2];
    let h = |p: u64| (p.wrapping_mul(0x9E37_79B9_7F4A_7C15) >> 40) as f64 / (1u64 << 24) as f64; // rough field in [0,1)
    let val = |u: V3, f: &dyn Fn(u64) -> f64| interp4(level, u).iter().map(|(p, w)| f(*p) * w).sum::<f64>();
    let (mut worst, mut edge_worst, mut nearest, mut jump, mut jumps) = (0f64, 0f64, 0f64, 0f64, 0usize);
    let ga = std::f64::consts::PI * (3.0 - 5f64.sqrt());
    let n = 200_000;
    let at = |t: f64| { let z = 1.0 - 2.0 * t / n as f64; let s = (1.0 - z * z).max(0.0).sqrt(); let (a, b) = (ga * t).sin_cos(); [s * b, s * a, z] };
    for i in 0..n {
        let u = at(i as f64 + 0.5);
        let w = interp4(level, u);
        assert!((w.iter().map(|x| x.1).sum::<f64>() - 1.0).abs() < 1e-12 && w.iter().all(|x| x.1 >= 0.0), "{w:?}");
        let e = (val(u, &|p| smooth(pix2vec(level, p))) - smooth(u)).abs();
        nearest = nearest.max((smooth(pix2vec(level, vec2pix(level, u))) - smooth(u)).abs());
        // rows of pixels kink where polar faces meet, so interpolation is first order there
        if w.iter().all(|x| x.0 >> (2 * level) == w[0].0 >> (2 * level)) { worst = worst.max(e) } else { edge_worst = edge_worst.max(e) }
    }
    // walk along the borders of the base faces, 1e-9 of a face either side
    for f in 0..12u64 {
        for k in 0..4096 {
            let t = (k as f64 + 0.37) / 4096.0;
            for (a, b) in [([t, 1e-9], [t, -1e-9]), ([1e-9, t], [-1e-9, t])] {
                let inside = pix2vec_at(0, f, a[0], a[1]);
                // mirror point through the edge
                let edge = pix2vec_at(0, f, a[0].max(b[0].max(0.0)) * if a[0] > 1e-8 { 1.0 } else { 0.0 }, if a[1] > 1e-8 { a[1] } else { 0.0 });
                let out = unit([2.0 * edge[0] - inside[0], 2.0 * edge[1] - inside[1], 2.0 * edge[2] - inside[2]]);
                let d = (val(inside, &h) - val(out, &h)).abs();
                if d > 1e-6 { jumps += 1; jump = jump.max(d); }
            }
        }
    }
    println!("smooth field: worst error inside faces {worst:.2e} (tolerance 2e-3), at face edges {edge_worst:.2e}, nearest pixel {nearest:.2e}; rough field across face edges: {jumps} of 98304 steps jump, largest {jump:.2e}");
    assert!(worst < 2e-3 && edge_worst < 0.6 * nearest, "{worst} {edge_worst} {nearest}");
    // only within half a pixel of the eight corners where three faces meet
    assert!(jumps < 98304 / 100, "{jumps}");
}

/// Equal areas that tile the sphere. By hand, a level-10 pixel is
/// 41253 deg^2 / 12 582 912 = 11.80 arcmin^2 (3.4' across).
#[test]
fn pixel_areas_tile_the_sphere() {
    for level in 0..13 {
        assert!((pixel_area(level) * npix(level) as f64 / (4.0 * std::f64::consts::PI) - 1.0).abs() < 1e-14);
    }
    let arcmin2 = pixel_area(10) * (60.0 * 180.0 / std::f64::consts::PI).powi(2);
    assert!((arcmin2 - 11.803).abs() < 1e-3, "{arcmin2}");
}

/// Points exactly on pixel and face borders must land in a pixel that touches them,
/// never in a neighbouring face through an overflowing coordinate.
#[test]
fn border_points_stay_next_to_their_pixel() {
    let mut worst = 0f64;
    for level in 0..=12 {
        let size = pixel_area(level).sqrt();
        for k in 0..64 {
            for z in [0.0, 1.0 / 3.0, -1.0 / 3.0, 2.0 / 3.0, -2.0 / 3.0, 0.5, -0.5, 0.9, -0.9, 1.0, -1.0] {
                let (s, c) = (k as f64 * std::f64::consts::PI / 32.0).sin_cos();
                let r = (1.0f64 - z * z).max(0.0).sqrt();
                let u = [r * c, r * s, z];
                let p = vec2pix(level, u);
                assert!((p as usize) < npix(level), "level {level} {u:?}: pixel {p}");
                worst = worst.max(angle(pix2vec(level, p), u) / size);
            }
            // phi a hair below 2 pi
            let u = unit([1.0, -1e-17, 0.1]);
            worst = worst.max(angle(pix2vec(level, vec2pix(level, u)), u) / size);
        }
    }
    println!("border points: centre at most {worst:.3} pixel sizes away, tolerance 1.3");
    assert!(worst < 1.3, "{worst}");
}

/// A longitude of minus a rounding error becomes 360 deg exactly when it is wrapped.
#[test]
fn longitude_just_below_zero_wraps() {
    for level in [0, 7, 10] {
        for z in [0.95f64, 0.8, 0.3, 0.0, -0.3, -0.8, -0.95] {
            let s = (1.0 - z * z).sqrt();
            let below = pix2vec(level, vec2pix(level, [s, -1e-300, z]));
            let above = pix2vec(level, vec2pix(level, [s, 1e-300, z]));
            let d = below.iter().zip(above).map(|(a, b)| (a - b).powi(2)).sum::<f64>().sqrt();
            let size = pixel_area(level).sqrt();
            assert!(d < 1.6 * size, "level {level} z {z}: neighbours across longitude 0 are {d} apart, pixel {size}");
        }
    }
}
