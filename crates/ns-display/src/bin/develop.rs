//! `develop`: turns frames of the renderer into pictures and video. See `USAGE`.

use std::path::{Path, PathBuf};
use std::time::Instant;

use ns_display::files::{read_exr_xyz, write_exr, write_png_with_sidecar};
use ns_display::fits::read_scene;
use ns_display::gamut::{BT2020, SRGB};
use ns_display::polar::{StokesImage, circular_legend, circular_panel, linear_legend, linear_panel};
use ns_display::tone::{DisplayTransform, ExposurePolicy, Meter};
use ns_display::video::{FrameInfo, LightLevel, VideoWriter};
use ns_display::{Camera, Glare, Observer, Projector};
use serde_json::{Map, Value, json};

const USAGE: &str = "\
develop --refs DIR --out DIR [options] FRAME.fits...
  One frame gives stills; several, in the order given, also give sdr.mp4 and hdr10.mp4.
  --decades D        light levels on the screen below the brightest one of the shot (6)
  --exposure TOE,PEAK  cd m^-2; fixed exposure instead of metering the shot
  --ideal            no diffraction and no scattered light; the pictures say so
  --peak-nits N      HDR10 peak (1000)
  --fps N            (60)
  --p-max P          full saturation of the linear polarisation panel (1)
  --v-max V          the same for circular polarisation (1)";

type Fail = Box<dyn std::error::Error>;

struct Args {
    refs: PathBuf,
    out: PathBuf,
    frames: Vec<PathBuf>,
    exposure: Option<ExposurePolicy>,
    decades: f64,
    ideal: bool,
    peak_nits: f64,
    fps: u32,
    p_max: f64,
    v_max: f64,
}

fn args() -> Result<Args, Fail> {
    let (mut refs, mut out) = (None, None);
    let mut a = Args {
        refs: PathBuf::new(), out: PathBuf::new(), frames: vec![], exposure: None, decades: 6.0,
        ideal: false, peak_nits: 1000.0, fps: 60, p_max: 1.0, v_max: 1.0,
    };
    let mut it = std::env::args().skip(1);
    while let Some(k) = it.next() {
        if !k.starts_with("--") {
            a.frames.push(k.into());
            continue;
        }
        if k == "--ideal" {
            a.ideal = true;
            continue;
        }
        let v = it.next().ok_or_else(|| format!("{k} needs a value\n{USAGE}"))?;
        let number = || v.parse::<f64>().map_err(|e| format!("{k} {v}: {e}"));
        match k.as_str() {
            "--refs" => refs = Some(v.into()),
            "--out" => out = Some(v.into()),
            "--decades" => a.decades = number()?,
            "--peak-nits" => a.peak_nits = number()?,
            "--p-max" => a.p_max = number()?,
            "--v-max" => a.v_max = number()?,
            "--fps" => a.fps = v.parse().map_err(|e| format!("{k} {v}: {e}"))?,
            "--exposure" => {
                let (toe, peak) = v.split_once(',').ok_or("--exposure wants TOE,PEAK")?;
                a.exposure = Some(ExposurePolicy::new(toe.parse()?, peak.parse()?)?);
            }
            _ => return Err(format!("unknown option {k}\n{USAGE}").into()),
        }
    }
    a.refs = refs.ok_or(USAGE)?;
    a.out = out.ok_or(USAGE)?;
    if a.frames.is_empty() {
        return Err(USAGE.into());
    }
    Ok(a)
}

fn main() -> std::process::ExitCode {
    match args().and_then(|a| run(&a)) {
        Ok(()) => std::process::ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("develop: {e}");
            std::process::ExitCode::FAILURE
        }
    }
}

struct Shot {
    exr: PathBuf,
    stem: String,
    info: FrameInfo,
    meta: Map<String, Value>,
}

fn run(a: &Args) -> Result<(), Fail> {
    std::fs::create_dir_all(&a.out)?;
    let mut set: Option<(Projector, Option<Glare>)> = None;
    let mut meters = [Meter::default(), Meter::default()];
    let mut shots: Vec<Shot> = Vec::new();
    // First pass: the light on the sensor, absolute, into one EXR per frame.
    for path in &a.frames {
        let clock = Instant::now();
        let scene = read_scene(path)?;
        let (w, h) = (scene.frame.width(), scene.frame.height());
        if set.is_none() {
            let proj = Projector::on_nodes(Observer::load(&a.refs)?, scene.frame.nu())?;
            println!("{} planes to XYZ: certified {:.2e} for blackbodies of 2000 K and hotter", scene.frame.nu().len(), proj.certified_error());
            for (c, n) in ["X", "Y", "Z"].iter().enumerate() {
                let row: Vec<String> = proj.row(c).iter().map(|v| format!("{v:.3e}")).collect();
                println!("  {n} = [{}] . I_nu", row.join(", "));
            }
            // The picture must have the scale of the rendered camera.
            let f_px = scene.manifest["camera"]["f_px"].as_f64().ok_or("camera.f_px is missing in the manifest")?;
            let mut cam = Camera::standard(w);
            cam.focal_cm = f_px * cam.pixel_cm;
            let glare = match a.ideal {
                true => None,
                false => {
                    let g = Glare::build(&cam, &proj, w, h)?;
                    println!("glare for {w} x {h}, {cam:?}: built in {:.1} s", clock.elapsed().as_secs_f64());
                    let c = g.certify();
                    println!("{c:?}, total {:.2e}", c.total());
                    Some(g)
                }
            };
            set = Some((proj, glare));
        }
        let (proj, glare) = set.as_ref().unwrap();
        let xyz = match glare {
            Some(g) => g.apply(&scene.frame)?,
            None => proj.image(&scene.frame)?,
        };
        meters[0].add(&xyz, &SRGB);
        meters[1].add(&xyz, &BT2020);
        let info = FrameInfo::from_manifest(&scene.manifest)?;
        let stem = path.file_stem().and_then(|s| s.to_str()).ok_or("a frame needs a name in UTF-8")?.to_string();
        if shots.iter().any(|s| s.stem == stem) {
            return Err(format!("two frames are called {stem}").into());
        }
        let optics = match glare {
            Some(g) => format!("diffraction and scattering, {:?}", g.camera()),
            None => "none: no diffraction, no scattered light".to_string(),
        };
        let exr = a.out.join(format!("{stem}.exr"));
        let text = [("optics", optics.clone()), ("source", path.display().to_string()), ("manifest", scene.manifest.to_string())];
        write_exr(&exr, &xyz, Some(&scene.frame), scene.stokes.as_ref(), &text)?;
        if let Some(pol) = &scene.stokes {
            polarisation(a, &stem, &StokesImage::luminous(proj, &scene.frame, pol)?)?;
        }
        let mut meta = Map::new();
        meta.insert("source".into(), json!(path.display().to_string()));
        meta.insert("optics".into(), json!(optics));
        meta.insert("mocks".into(), scene.manifest["mocks"].clone());
        shots.push(Shot { exr, stem, info, meta });
        println!("{}: {:.1} s", path.display(), clock.elapsed().as_secs_f64());
    }
    // One exposure for the shot and for both screens.
    let bright = if meters[0].brightest > meters[1].brightest { &meters[0] } else { &meters[1] };
    let e = match a.exposure {
        Some(e) => e,
        None => ExposurePolicy::metered(bright, a.decades)?,
    };
    println!("exposure {e:?}; brightest channel {:.4e} cd m^-2", bright.brightest);
    let (sdr, hdr) = (DisplayTransform::srgb(e), DisplayTransform::hdr10(e, a.peak_nits)?);
    let mut level = LightLevel::default();
    let film = shots.len() > 1;
    let fps = (a.fps, 1);
    let mut video = None;
    for s in &shots {
        let xyz = read_exr_xyz(&s.exr)?;
        for (name, t) in [("sdr", &sdr), ("hdr10", &hdr)] {
            let clean = t.encode(&xyz)?;
            let img = s.info.drawn(&clean)?;
            let count = |bit: u8| img.mask.iter().filter(|m| **m & bit != 0).count();
            println!("{} {name}: {} pixels clipped, {} below the toe, {} brought into gamut", s.stem, count(1), count(2), count(4));
            write_png_with_sidecar(&a.out.join(format!("{}_{name}.png", s.stem)), &img, &s.meta)?;
            if name == "hdr10" {
                level.add(&img);
            } else if film {
                if video.is_none() {
                    video = Some(VideoWriter::sdr(&a.out.join("sdr.mp4"), img.width, img.height, fps, 14)?);
                }
                video.as_mut().unwrap().push(&clean, &s.info)?;
            }
        }
    }
    if let Some(v) = video {
        println!("sdr.mp4: {} frames", v.finish()?.0);
        // Second pass over the shot: the light levels stand in the header of the HDR10 stream.
        let mut v: Option<VideoWriter> = None;
        for s in &shots {
            let img = hdr.encode(&read_exr_xyz(&s.exr)?)?;
            if v.is_none() {
                v = Some(VideoWriter::hdr10(&a.out.join("hdr10.mp4"), img.width, img.height, fps, 14, a.peak_nits, level)?);
            }
            v.as_mut().unwrap().push(&img, &s.info)?;
        }
        let (n, level) = v.expect("a film has frames").finish()?;
        println!("hdr10.mp4: {n} frames, {level:?}");
    }
    Ok(())
}

/// The two panels, with their legends in the upper right corner.
fn polarisation(a: &Args, stem: &str, s: &StokesImage) -> Result<(), Fail> {
    let (w, h) = (s.width, s.height);
    let floor = 1e-6 * s.s.iter().fold(0.0f32, |a, s| a.max(s[0])) as f64;
    let scale = (h / 360).max(1);
    // The longest legend is 137 pixels at scale 1.
    let (left, top, r) = (w.checked_sub(145 * scale).ok_or("the frame is too narrow for the legends")?, h / 20, h / 10);
    let put = |name: &str, img| write_png_with_sidecar(Path::new(&a.out.join(format!("{stem}_{name}.png"))), img, &Map::new());
    let mut p = linear_panel(s, a.p_max, floor)?.into_image();
    linear_legend(&mut p, left + r, top + r, r, scale, a.p_max);
    put("linear", &p)?;
    let mut p = circular_panel(s, a.v_max, floor)?.into_image();
    circular_legend(&mut p, left, top, 110 * scale, scale, a.v_max);
    put("circular", &p)?;
    Ok(())
}
