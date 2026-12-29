//! The reader for the renderer's frames, against files put together byte by byte here
//! from the description in `ns-render/src/fits.rs`, not with that crate's writer.
mod common;
use common::*;
use std::path::PathBuf;

use ns_display::fits::read_scene;
use ns_display::video::FrameInfo;

const NU: [f64; 2] = [7e14, 5e14];
const MANIFEST: &str = r#"{"frame":{"tau_s":-0.5,"r_cm":2.5e7,"speed_c":0.25,"slow_motion":12.5}}"#;

/// 5 x 4 pixels, 2 bands. The value names its place: band, column, row from the top.
fn value(b: usize, x: usize, y: usize) -> f32 {
    (100 * (b + 1) + 10 * x + y) as f32
}

/// Q, U, V in a block 3 wide and 2 high, 1 column from the left, 1 row from the bottom.
fn quv(s: usize, b: usize, x: usize, y: usize) -> f32 {
    if !(1..4).contains(&x) || !(1..3).contains(&y) { 0.0 } else { -(1000.0 * (s + 1) as f32) - value(b, x, y) }
}

fn file(primary: &[Card], polarised: bool, nu: &[f64]) -> Vec<u8> {
    let be = |v: Vec<f32>| v.iter().flat_map(|v| v.to_be_bytes()).collect::<Vec<u8>>();
    let ext = || ("XTENSION", "'IMAGE   '".to_string());
    let name = |n: &str| ("EXTNAME", format!("'{n:<8}'"));
    let mut i = Vec::new();
    for b in 0..2 {
        for y in (0..4).rev() {
            i.extend((0..5).map(|x| value(b, x, y)));
        }
    }
    let mut out = hdu(&image(("SIMPLE", "T".into()), -32, &[5, 4, 2], primary), &be(i), 0);
    if polarised {
        let mut p = Vec::new();
        for s in 0..3 {
            for b in 0..2 {
                for y in (1..3).rev() {
                    p.extend((1..4).map(|x| quv(s, b, x, y)));
                }
            }
        }
        let more = [name("STOKES_QUV"), ("BUNIT", UNIT.into()), ("XOFF", "1".into()), ("YOFF", "1".into())];
        out.extend(hdu(&image(ext(), -32, &[3, 2, 2, 3], &more), &be(p), 0));
    }
    let bytes: Vec<u8> = nu.iter().flat_map(|v| v.to_be_bytes()).collect();
    out.extend(hdu(&image(ext(), -64, &[nu.len()], &[name("NU"), ("BUNIT", "'Hz      '".into())]), &bytes, 0));
    out.extend(hdu(&image(ext(), 8, &[MANIFEST.len()], &[name("MANIFEST")]), MANIFEST.as_bytes(), 0));
    out
}

fn put(name: &str, bytes: &[u8]) -> PathBuf {
    let p = scratch("fits").join(name);
    std::fs::write(&p, bytes).unwrap();
    p
}

#[test]
fn every_sample_lands_on_its_pixel() {
    let good = [("BUNIT", UNIT.to_string())];
    let s = read_scene(&put("pol.fits", &file(&good, true, &NU))).unwrap();
    assert_eq!((s.frame.width(), s.frame.height(), s.frame.nu()), (5, 4, &NU[..]));
    let pol = s.stokes.as_ref().unwrap();
    let mut n = 0;
    for b in 0..2 {
        for y in 0..4 {
            for x in 0..5 {
                assert_eq!(s.frame.plane(b)[y * 5 + x], value(b, x, y), "I, band {b}, ({x}, {y})");
                for (k, f) in [&pol.q, &pol.u, &pol.v].iter().enumerate() {
                    assert_eq!(f.plane(b)[y * 5 + x], quv(k, b, x, y), "QUV[{k}], band {b}, ({x}, {y})");
                    n += 1;
                }
            }
        }
    }
    println!("{n} polarised and {} total samples in place, exact", n / 3);
    let info = FrameInfo::from_manifest(&s.manifest).unwrap();
    assert_eq!(info, FrameInfo { tau_s: -0.5, r_cm: 2.5e7, beta: 0.25, slowdown: 12.5 });
    assert!(read_scene(&put("plain.fits", &file(&good, false, &NU))).unwrap().stokes.is_none());
}

#[test]
fn false_files_are_refused_by_name() {
    let unit = ("BUNIT", UNIT.to_string());
    let good = file(&[unit.clone()], true, &NU);
    let cases: Vec<(&str, Vec<u8>, &str)> = vec![
        ("empty", vec![], "SIMPLE"),
        ("cut", good[..good.len() - 2880 * 3 - 100].to_vec(), "ends"),
        ("no_unit", file(&[], true, &NU), "BUNIT"),
        ("other_unit", file(&[("BUNIT", "'Jy/sr   '".into())], true, &NU), "Jy/sr"),
        ("scaled", file(&[unit.clone(), ("BSCALE", "2.0".into())], true, &NU), "BSCALE"),
        ("offset", file(&[unit.clone(), ("BZERO", "1.0".into())], true, &NU), "BZERO"),
        ("bands", file(&[unit.clone()], true, &[1e14, 2e14, 3e14]), "3 frequencies"),
        ("not_fits", b"\x89PNG".repeat(2000), "SIMPLE"),
    ];
    for (name, bytes, want) in cases {
        let e = read_scene(&put(name, &bytes)).err().unwrap_or_else(|| panic!("{name} was accepted")).to_string();
        println!("{name}: {e}");
        assert!(e.contains(want) && e.contains(name), "{name}: want {want:?} in {e:?}");
    }
    // A block that does not fit in the frame.
    let at = good.windows(4).position(|w| w == b"XOFF").unwrap();
    let mut off = good.clone();
    off[at + 29] = b'3';
    let e = read_scene(&put("off", &off)).unwrap_err().to_string();
    assert!(e.contains("3 x 2") && e.contains("5 x 4"), "{e}");
    let e = FrameInfo::from_manifest(&serde_json::json!({"frame": {"tau_s": 1.0}})).unwrap_err().to_string();
    assert!(e.contains("r_cm"), "{e}");
}
