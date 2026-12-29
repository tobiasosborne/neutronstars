//! The `develop` command from end to end: three frames as the renderer writes them in,
//! EXR, stills, polarisation panels and both videos out.
mod common;
use common::*;
use ns_display::files::{read_exr_xyz, read_png_with_sidecar};
use ns_display::tone::mask;
use std::path::Path;
use std::process::Command;

const W: usize = 320;
const H: usize = 180;

/// A disc of radius 40 pixels at (110 + 20 n, 70), half polarised, on a dark sky.
fn frame(path: &Path, n: usize) {
    let p = projector();
    let nu = p.nodes_hz();
    let on = |x: usize, y: usize| (x as f64 + 0.5 - 110.0 - 20.0 * n as f64).hypot(y as f64 + 0.5 - 70.0) < 40.0;
    let i = |k: usize, x: usize, y: usize| {
        (ns_core::spectral::planck_nu(nu[k], 6e5) * if on(x, y) { 1.0 } else { 1e-9 }) as f32
    };
    let mut cube = Vec::new();
    let mut quv = Vec::new();
    for (s, part) in [0.0, 0.5, 0.0, 0.25].iter().enumerate() {
        for k in 0..nu.len() {
            for y in (0..H).rev() {
                for x in 0..W {
                    let v = if s == 0 { i(k, x, y) } else { part * i(k, x, y) };
                    if s == 0 { cube.extend(v.to_be_bytes()) } else { quv.extend(v.to_be_bytes()) }
                }
            }
        }
    }
    let manifest = format!(
        r#"{{"camera":{{"f_px":300.0}},"mocks":["a disc"],"frame":{{"tau_s":{},"r_cm":1e7,"speed_c":0.2,"slow_motion":1500}}}}"#,
        n as f64 * 1e-3
    );
    let ext = || ("XTENSION", "'IMAGE   '".to_string());
    let name = |n: &str| ("EXTNAME", format!("'{n:<8}'"));
    let unit = ("BUNIT", UNIT.to_string());
    let mut out = hdu(&image(("SIMPLE", "T".into()), -32, &[W, H, 4], &[unit.clone()]), &cube, 0);
    let block = [name("STOKES_QUV"), unit, ("XOFF", "0".into()), ("YOFF", "0".into())];
    out.extend(hdu(&image(ext(), -32, &[W, H, 4, 3], &block), &quv, 0));
    let bytes: Vec<u8> = nu.iter().flat_map(|v| v.to_be_bytes()).collect();
    out.extend(hdu(&image(ext(), -64, &[4], &[name("NU"), ("BUNIT", "'Hz'".into())]), &bytes, 0));
    out.extend(hdu(&image(ext(), 8, &[manifest.len()], &[name("MANIFEST")]), manifest.as_bytes(), 0));
    std::fs::write(path, out).unwrap();
}

fn develop(args: &[&str]) -> (bool, String) {
    let o = Command::new(env!("CARGO_BIN_EXE_develop")).args(args).output().unwrap();
    (o.status.success(), String::from_utf8_lossy(&[o.stdout, o.stderr].concat()).into_owned())
}

#[test]
fn a_shot_goes_from_frames_to_video() {
    let d = scratch("develop");
    let frames: Vec<String> = (0..3)
        .map(|n| {
            let p = d.join(format!("f{n}.fits"));
            frame(&p, n);
            p.to_str().unwrap().to_string()
        })
        .collect();
    let (refs, out) = (refs(), d.join("out"));
    let mut args = vec!["--refs", refs.to_str().unwrap(), "--out", out.to_str().unwrap(), "--decades", "12", "--fps", "24"];
    // Building the lens takes minutes without optimisation.
    if cfg!(debug_assertions) {
        args.push("--ideal");
    }
    args.extend(frames.iter().map(String::as_str));
    let (ok, log) = develop(&args);
    println!("{log}");
    assert!(ok);
    for n in 0..3 {
        let xyz = read_exr_xyz(&out.join(format!("f{n}.exr"))).unwrap();
        for screen in ["sdr", "hdr10"] {
            let (img, meta) = read_png_with_sidecar(&out.join(format!("f{n}_{screen}.png"))).unwrap();
            assert_eq!(meta["mocks"][0], "a disc");
            assert_eq!(meta["optics"].as_str().unwrap().starts_with("none"), cfg!(debug_assertions));
            let back = img.transform.decode(&img).unwrap();
            let clean = (0..W * H).filter(|i| img.mask[*i] & !mask::DESATURATED == 0);
            let (mut worst, mut count) = (0.0f64, 0);
            for i in clean {
                count += 1;
                (0..3).for_each(|c| worst = worst.max((back.planes[c][i] as f64 / xyz.planes[c][i] as f64 - 1.0).abs()));
            }
            println!("f{n} {screen}: {count} of {} pixels return the light of the EXR to {worst:.1e} (limit 1e-6)", W * H);
            assert!(worst < 1e-6 && count > W * H * 9 / 10);
        }
        assert!(out.join(format!("f{n}_linear.png")).exists() && out.join(format!("f{n}_circular.png")).exists());
    }
    for film in ["sdr.mp4", "hdr10.mp4"] {
        let o = Command::new("ffprobe")
            .args(["-v", "error", "-count_frames", "-show_entries", "stream=nb_read_frames,width,height,r_frame_rate", "-of", "csv=p=0"])
            .arg(out.join(film))
            .output()
            .unwrap();
        let s = String::from_utf8_lossy(&o.stdout).trim().to_string();
        println!("{film}: {s}");
        assert_eq!(s, format!("{W},{H},24/1,3"));
    }
    // Wrong calls say what is wrong.
    for (bad, want) in [(vec!["--out", "x", "a.fits"], "--refs"), (vec!["--fps", "x"], "--fps x"), (vec!["--foo", "1"], "unknown option --foo")] {
        let (ok, log) = develop(&bad);
        assert!(!ok && log.contains(want), "{bad:?}: {log}");
    }
}
