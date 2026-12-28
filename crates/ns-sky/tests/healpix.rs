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
