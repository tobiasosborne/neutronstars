mod common;
use common::*;
use ns_render::math::*;
use ns_render::mock::*;
use ns_render::*;

struct Pol;
impl SurfaceRadiance for Pol {
    fn source(&self) -> Provenance {
        Provenance::new("MOCK polarised surface", &[])
    }
    fn radiance(&self, n: V3, k: V3, _p: f64, nu: &[f64], out: &mut [[f64; 4]]) {
        let mu = dot(n, k);
        for (v, o) in nu.iter().zip(out) {
            let i = 1e-2 * v / 5e14 * (0.5 + 0.5 * mu);
            *o = [i, 0.2 * i * (1.0 - mu), -0.1 * i * n[0], 0.05 * i * n[1]];
        }
    }
}

/// Every stored bit comes back: intensity, the Stokes block and its place,
/// frequencies and manifest.
#[test]
fn fits_round_trip_is_bit_exact() {
    let c = cam(200, 120, 30.0);
    let o = flat(1.2e7, 0.1);
    let cat = catalogue(5000, 3, [0.0, 0.0, 1.0], mock::star_library(LIB_RANGE), &mock::cool_pool(256));
    let f = render_frame(&scene(&o, &Pol, Some(&cat), None), &c, 0.0, &NU8[..5]);
    let dir = std::env::temp_dir().join(format!("ns-render-fits-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("f.fits");
    let json = "{\"label\": \"round trip\"}";
    fits::write(&path, &f, json).unwrap();
    let (g, m) = fits::read(&path).unwrap();
    let raw = std::fs::read(&path).unwrap();
    std::fs::remove_dir_all(&dir).unwrap();
    let bits = |a: &[f32], b: &[f32]| a.len() == b.len() && a.iter().zip(b).all(|(a, b)| a.to_bits() == b.to_bits());
    let (p, q) = (f.quv.as_ref().unwrap(), g.quv.as_ref().unwrap());
    let i_max = f.i.iter().copied().fold(0.0, f32::max);
    println!("{} intensities up to {i_max:e} erg s-1 cm-2 Hz-1 sr-1, {} Stokes values at ({}, {}): differing bits 0 expected", f.i.len(), p.v.len(), p.x0, p.y0);
    assert_eq!((g.width, g.height, &g.nu), (f.width, f.height, &f.nu));
    assert!(bits(&f.i, &g.i));
    assert_eq!((p.x0, p.y0, p.w, p.h), (q.x0, q.y0, q.w, q.h));
    assert!(bits(&p.v, &q.v) && p.v.iter().any(|v| *v != 0.0));
    assert_eq!(m, json);
    // Layout per the FITS standard: 2880-byte blocks, big-endian, the first
    // stored value is the bottom left pixel in band 0.
    assert_eq!(raw.len() % 2880, 0);
    let first = f32::from_be_bytes(raw[2880..2884].try_into().unwrap());
    assert_eq!(first.to_bits(), f.i[(f.height - 1) * f.width * 5].to_bits());
}

#[test]
fn fits_reader_refuses_foreign_units() {
    let f = Frame { width: 2, height: 1, nu: vec![1e14], i: vec![1.0, 2.0], quv: None, report: Default::default() };
    let path = std::env::temp_dir().join(format!("ns-render-unit-{}.fits", std::process::id()));
    fits::write(&path, &f, "{}").unwrap();
    let mut raw = std::fs::read(&path).unwrap();
    let at = raw.windows(3).position(|w| w == b"erg").unwrap();
    raw[at] = b'k';
    std::fs::write(&path, raw).unwrap();
    let e = fits::read(&path);
    std::fs::remove_file(&path).unwrap();
    assert!(e.unwrap_err().to_string().contains("not an unscaled frame"));
}
