//! What is written is what is read, bit for bit, and the way back works from files alone.
mod common;
use common::*;
use ns_display::files::*;
use ns_display::tone::{DisplayTransform, ExposurePolicy, mask};
use ns_display::{SpectralFrame, StokesFrame};
use serde_json::{Map, json};

#[test]
fn exr_keeps_every_bit() {
    let p = projector();
    let xyz = chart(33, 21, 1e-8, 1e9);
    let mut i = SpectralFrame::new(33, 21, p.nodes_hz()).unwrap();
    i.plane_mut(1)[40] = 3.25e-19;
    let s = StokesFrame { q: i.clone(), u: i.clone(), v: i.clone() };
    let path = scratch("exr").join("a.exr");
    // Characters outside ASCII are escaped as in JSON, so a manifest stays the same JSON.
    let manifest = json!({"quote": "10\u{2212}23 \u{d7} \u{1d6fe}"});
    write_exr(&path, &xyz, Some(&i), Some(&s), &[("note", "test".into()), ("manifest", manifest.to_string())]).unwrap();
    let back = read_exr_xyz(&path).unwrap();
    assert_eq!(back, xyz);
    let raw = std::fs::read(&path).unwrap();
    let has = |s: &str| raw.windows(s.len()).any(|w| w == s.as_bytes());
    for name in ["I.491.1nm", "Q.435.3nm", "V.625.1nm", "ns.units.XYZ", "cd m^-2"] {
        assert!(has(name), "{name} not in the header");
    }
    let escaped = r#"{"quote":"10\u221223 \u00d7 \ud835\udefe"}"#;
    assert!(has(escaped), "manifest not in the header");
    assert_eq!(serde_json::from_str::<serde_json::Value>(escaped).unwrap(), manifest);
    let small = SpectralFrame::new(3, 3, p.nodes_hz()).unwrap();
    assert!(write_exr(&path, &xyz, Some(&small), None, &[]).is_err());
}

/// Requirement R6 through the files: PNG and sidecar -> absolute light.
#[test]
fn png_and_sidecar_return_the_light() {
    // From above the peak to below the toe.
    let xyz = chart(240, 181, 1e-7, 3e9);
    let e = ExposurePolicy::new(1e-6, 1e9).unwrap();
    for (name, t) in [("sdr", DisplayTransform::srgb(e)), ("hdr", DisplayTransform::hdr10(e, 1000.0).unwrap())] {
        let path = scratch("png").join(format!("{name}.png"));
        let mut meta = Map::new();
        meta.insert("camera".into(), json!({"exposure_s": 0.1 + 0.2}));
        write_png_with_sidecar(&path, &t.encode(&xyz).unwrap(), &meta).unwrap();
        let (img, m) = read_png_with_sidecar(&path).unwrap();
        assert_eq!(m, meta);
        let back = img.transform.decode(&img).unwrap();
        let (mut worst, mut good, mut high, mut low) = (0.0f64, 0, 0, 0);
        for i in 0..img.mask.len() {
            if img.mask[i] & mask::CLIPPED_HIGH != 0 {
                high += 1;
            } else if img.mask[i] & mask::CLIPPED_LOW != 0 {
                low += 1;
            } else {
                good += 1;
                (0..3).for_each(|c| worst = worst.max((back.planes[c][i] as f64 / xyz.planes[c][i] as f64 - 1.0).abs()));
            }
        }
        println!("{name}: {good} pixels back with a worst error of {worst:.1e} (limit 1e-6); marked: {high} high, {low} low");
        assert!(worst < 1e-6 && high > 0 && low > 0 && good > 40_000);
        // A sidecar of the wrong size, or none, is an error.
        let side = path.with_extension("json");
        let text = std::fs::read_to_string(&side).unwrap();
        std::fs::write(&side, text.replace("\"width\": 240", "\"width\": 241")).unwrap();
        println!("{}", read_png_with_sidecar(&path).unwrap_err());
        std::fs::remove_file(&side).unwrap();
        assert!(read_png_with_sidecar(&path).is_err());
    }
}

#[test]
fn gamut_plane_survives_the_files() {
    let mut xyz = chart(4, 2, 1.0, 10.0);
    // 520 nm light, far outside sRGB.
    [0.0633, 0.71, 0.0782].iter().enumerate().for_each(|(k, v)| xyz.planes[k][5] = *v as f32);
    let t = DisplayTransform::srgb(ExposurePolicy::new(0.01, 100.0).unwrap());
    let img = t.encode(&xyz).unwrap();
    assert_eq!(img.mask[5], mask::DESATURATED);
    let path = scratch("gamut").join("g.png");
    write_png_with_sidecar(&path, &img, &Map::new()).unwrap();
    assert_eq!(read_png_with_sidecar(&path).unwrap().0, img);
    assert!(write_png_with_sidecar(&path.with_extension("jpg"), &img, &Map::new()).is_err());
}
