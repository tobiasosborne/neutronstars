//! SDR and HDR10 files, checked with ffprobe and by decoding them again.
mod common;
use std::path::Path;
use std::process::Command;

use common::*;
use ns_display::tone::{DisplayTransform, Encoded, ExposurePolicy, mask};
use ns_display::video::*;

fn probe(path: &Path, what: &[&str]) -> String {
    let o = Command::new("ffprobe")
        .args(["-v", "error", "-select_streams", "v", "-of", "default=nw=1", "-read_intervals", "%+#1"])
        .args(what)
        .arg(path)
        .output()
        .unwrap();
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    String::from_utf8(o.stdout).unwrap()
}

/// First frame, back as 16-bit R'G'B'.
fn first_frame(path: &Path, matrix: &str, w: usize, h: usize) -> Vec<[u16; 3]> {
    let o = Command::new("ffmpeg")
        .args(["-v", "error", "-i"])
        .arg(path)
        .args(["-frames:v", "1", "-vf", &format!("zscale=min={matrix}:rin=limited:m=gbr:r=full,format=gbrp16le,format=rgb48le"), "-f", "rawvideo", "-"])
        .output()
        .unwrap();
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    assert_eq!(o.stdout.len(), w * h * 6);
    o.stdout.chunks_exact(6).map(|c| std::array::from_fn(|k| u16::from_le_bytes([c[2 * k], c[2 * k + 1]]))).collect()
}

const W: usize = 640;
const H: usize = 360;

fn picture(t: DisplayTransform) -> Encoded {
    t.encode(&chart(W, H, 1e-6, 1e9)).unwrap()
}
fn info(k: usize) -> FrameInfo {
    FrameInfo { tau_s: (k as f64 - 1.5) * 1e-4, r_cm: 1.42e6 + 1e5 * k as f64, beta: 0.41, slowdown: 3200.0 }
}

/// Root-mean-square and largest difference of code values, away from the text, in units of full scale.
fn differ(a: &Encoded, b: &[[u16; 3]]) -> (f64, f64) {
    let (mut s, mut n, mut m) = (0.0, 0.0, 0.0f64);
    for y in 8..H * 6 / 10 {
        for x in 8..W - 8 {
            for c in 0..3 {
                let d = (a.code[y * W + x][c] as f64 - b[y * W + x][c] as f64) / 65535.0;
                s += d * d;
                n += 1.0;
                m = m.max(d.abs());
            }
        }
    }
    ((s / n as f64).sqrt(), m)
}

#[test]
fn hdr10_file_says_what_it_is_and_shows_what_it_got() {
    let t = DisplayTransform::hdr10(ExposurePolicy::new(1e-6, 1e9).unwrap(), 1000.0).unwrap();
    let img = picture(t);
    let mut level = LightLevel::default();
    (0..4).for_each(|k| level.add(&info(k).drawn(&img).unwrap()));
    println!("light level {level:?}");
    assert!((level.max_cll - 1000.0).abs() < 1.0 && level.max_fall < level.max_cll);
    let path = scratch("video").join("hdr10.mp4");
    let mut v = VideoWriter::hdr10(&path, W, H, (24, 1), 12, 1000.0, level).unwrap();
    for k in 0..4 {
        v.push(&img, &info(k)).unwrap();
    }
    let (n, seen) = v.finish().unwrap();
    println!("{n} frames, {seen:?}");
    let s = probe(&path, &["-show_streams", "-show_frames"]);
    s.lines().filter(|l| ["color_", "side_", "red", "green", "blue", "white", "max_", "min_"].iter().any(|k| l.starts_with(k))).for_each(|l| println!("{l}"));
    for want in [
        "codec_name=hevc", "profile=Main 10", "pix_fmt=yuv420p10le", "color_space=bt2020nc", "color_transfer=smpte2084",
        "color_primaries=bt2020", "color_range=tv", "nb_frames=4", "side_data_type=Mastering display metadata",
        "red_x=35400/50000", "green_y=39850/50000", "blue_x=6550/50000", "white_point_y=16450/50000",
        "max_luminance=10000000/10000", "min_luminance=1/10000", "max_content=1000", "max_average=156",
    ] {
        assert!(s.contains(want), "{want} missing");
    }
    let (rms, max) = differ(&img, &first_frame(&path, "2020_ncl", W, H));
    println!("decoded against sent: rms {rms:.2e}, largest {max:.2e} of full scale (10-bit step {:.2e})", 1.0 / 876.0);
    assert!(rms < 2.5e-3 && max < 0.03);
}

#[test]
fn sdr_file_shows_what_it_got_without_bands() {
    let img = picture(DisplayTransform::srgb(ExposurePolicy::new(1e-6, 1e9).unwrap()));
    let path = scratch("video").join("sdr.mp4");
    let mut v = VideoWriter::sdr(&path, W, H, (30, 1), 10).unwrap();
    for k in 0..3 {
        v.push(&img, &info(k)).unwrap();
    }
    v.finish().unwrap();
    let s = probe(&path, &["-show_entries", "stream=codec_name,pix_fmt,color_range,color_space,color_transfer,color_primaries,nb_frames"]);
    println!("{s}");
    for want in ["h264", "yuv420p", "color_space=bt709", "color_transfer=iec61966-2-1", "color_primaries=bt709", "nb_frames=3"] {
        assert!(s.contains(want), "{want} missing");
    }
    let back = first_frame(&path, "709", W, H);
    let (rms, max) = differ(&img, &back);
    println!("decoded against sent: rms {rms:.2e}, largest {max:.2e} (8-bit step {:.2e})", 1.0 / 219.0);
    assert!(rms < 6e-3 && max < 0.06);
    // The dither keeps the mean of a row at the value sent, far below one 8-bit step.
    let mut worst = 0.0f64;
    for y in 20..200 {
        let mean = |f: &dyn Fn(usize) -> u16| (20..W - 20).map(|x| f(y * W + x) as f64).sum::<f64>() / (W - 40) as f64 / 65535.0;
        worst = worst.max((mean(&|i| img.code[i][1]) - mean(&|i| back[i][1])).abs());
    }
    println!("largest error of a row mean: {worst:.2e}, {:.2} of an 8-bit step", worst * 219.0);
    assert!(worst < 0.4 / 219.0);
}

#[test]
fn the_clock_is_stated_and_marked() {
    let l = FrameInfo { tau_s: -1.234e-5, r_cm: 1.42e6, beta: 0.4123, slowdown: 81234.0 }.lines();
    println!("{l:?}");
    assert_eq!(l, ["\u{3c4} = \u{2212}12.340 us", "r = 14.20 km", "v = 0.4123 c", "time slowed 81,234\u{d7}"]);
    let l = FrameInfo { tau_s: 2.5, r_cm: 1.234567e10, beta: 0.01, slowdown: 0.1 }.lines();
    assert_eq!(l, ["\u{3c4} = +2.500 s", "r = 123,457 km", "v = 0.0100 c", "time sped up 10.00\u{d7}"]);
    let mut img = picture(DisplayTransform::srgb(ExposurePolicy::new(1e-6, 1e9).unwrap()));
    info(0).draw(&mut img).unwrap();
    let n = img.mask.iter().filter(|m| **m & mask::OVERLAY != 0).count();
    println!("{n} pixels marked as text");
    assert!(n > 500 && img.mask[..W * H / 2].iter().all(|m| m & mask::OVERLAY == 0));
    for bad in [
        FrameInfo { tau_s: f64::NAN, ..info(0) }, FrameInfo { r_cm: 0.0, ..info(0) },
        FrameInfo { beta: 1.0, ..info(0) }, FrameInfo { slowdown: 0.0, ..info(0) },
    ] {
        assert!(bad.draw(&mut img).is_err());
    }
}

#[test]
fn wrong_frames_and_false_metadata_are_refused() {
    let e = ExposurePolicy::new(1e-6, 1e9).unwrap();
    let (sdr, hdr) = (picture(DisplayTransform::srgb(e)), picture(DisplayTransform::hdr10(e, 1000.0).unwrap()));
    let path = scratch("video").join("bad.mp4");
    let low = LightLevel { max_cll: 400.0, max_fall: 10.0 };
    let mut v = VideoWriter::hdr10(&path, W, H, (24, 1), 30, 1000.0, low).unwrap();
    assert!(v.push_plain(&sdr).is_err());
    v.push_plain(&hdr).unwrap();
    println!("{}", v.finish().unwrap_err());
    assert!(VideoWriter::hdr10(&path, W, H, (24, 1), 30, 300.0, low).is_err());
    assert!(VideoWriter::sdr(&path, 641, 360, (24, 1), 20).is_err());
    let nowhere = scratch("video").join("no/such/dir/a.mp4");
    let mut v = VideoWriter::sdr(&nowhere, W, H, (24, 1), 20).unwrap();
    let r = (0..20).try_for_each(|_| v.push_plain(&sdr)).and_then(|()| v.finish().map(|_| ()));
    println!("{}", r.as_ref().unwrap_err());
    assert!(r.is_err());
}
