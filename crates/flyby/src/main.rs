//! `flyby`: see `usage`.

use flyby::hash::FrameHash;
use flyby::preview::Observer;
use flyby::*;
use ns_render::math::*;
use ns_render::*;
use serde_json::{Value, json};
use std::collections::BTreeMap;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::time::Instant;

const USAGE: &str = "\
flyby still    SHOT.toml --out DIR [--tau S | --frame N] [--white CD_M2]   FITS, manifest and preview of one frame
flyby video    SHOT.toml --out DIR [--from N] [--to N] [--step N] [--fits-every N] [--white CD_M2 --png-every N] [--overlap K]
                                                              timeline, and a manifest and hash per frame
flyby timeline SHOT.toml                                      proper time, radius, speed, slow motion per frame
flyby ensemble LIST.toml --out DIR [--tau S] [--white CD_M2]  one still per labelled parameter set
flyby trace    SHOT.toml --x X --y Y [--tau S]                every number behind one line of sight
flyby verify   FRAME.fits                                     render again from the manifest, compare bit by bit
flyby bench    SHOT.toml [--frames N,N,..] [--threads N,N,..] [--repeat N] [--mock-stars N] [--hash 0|1]
Every command accepts --jobs N (threads).";

struct Args {
    pos: Vec<String>,
    opt: BTreeMap<String, String>,
}

impl Args {
    fn parse(known: &[&str]) -> Result<(String, Args), String> {
        let mut it = std::env::args().skip(1);
        let cmd = it.next().ok_or(USAGE)?;
        let mut a = Args { pos: vec![], opt: BTreeMap::new() };
        while let Some(x) = it.next() {
            if let Some(k) = x.strip_prefix("--") {
                if !known.contains(&k) {
                    return Err(format!("unknown option --{k}\n{USAGE}"));
                }
                a.opt.insert(k.into(), it.next().ok_or(format!("--{k} needs a value"))?);
            } else {
                a.pos.push(x);
            }
        }
        Ok((cmd, a))
    }
    fn file(&self) -> Result<&Path, String> {
        match &self.pos[..] {
            [p] => Ok(Path::new(p)),
            p => Err(format!("expected one file, got {p:?}\n{USAGE}")),
        }
    }
    fn get<T: std::str::FromStr>(&self, k: &str) -> Result<Option<T>, String> {
        self.opt.get(k).map(|v| v.parse().map_err(|_| format!("--{k}: cannot read {v:?}"))).transpose()
    }
    fn list(&self, k: &str, default: &str) -> Result<Vec<usize>, String> {
        self.opt.get(k).map_or(default, |s| s).split(',').map(|v| v.parse().map_err(|_| format!("--{k}: cannot read {v:?}"))).collect()
    }
    fn out(&self) -> Result<PathBuf, String> {
        let d = PathBuf::from(self.opt.get("out").ok_or("--out DIR is needed")?);
        std::fs::create_dir_all(&d).map_err(|e| format!("{}: {e}", d.display()))?;
        Ok(d)
    }
}

/// CPU seconds of all threads of this process.
fn cpu() -> f64 {
    #[repr(C)]
    struct Ts(i64, i64);
    unsafe extern "C" {
        fn clock_gettime(id: i32, t: *mut Ts) -> i32;
    }
    let mut t = Ts(0, 0);
    assert_eq!(unsafe { clock_gettime(2, &mut t) }, 0);
    t.0 as f64 + 1e-9 * t.1 as f64
}

fn load() -> String {
    std::fs::read_to_string("/proc/loadavg").unwrap_or_default().split(' ').take(3).collect::<Vec<_>>().join(" ")
}

fn save(p: &Path, v: &Value) -> Result<(), String> {
    std::fs::write(p, serde_json::to_string_pretty(v).unwrap() + "\n").map_err(|e| format!("{}: {e}", p.display()))
}

fn observer(s: &Session) -> Result<Observer, String> {
    Observer::new(&s.nu, &manifest::repo().join("refs/data/cie1931_2deg_cvrl.csv"))
}

/// Render, write FITS with embedded manifest, the manifest alone, and a preview.
fn still(s: &Session, tau: f64, time: Option<FrameTime>, stem: &Path, white: Option<f64>) -> Result<Value, String> {
    let t = Instant::now();
    let f = s.render(tau);
    let ms = t.elapsed().as_secs_f64() * 1e3;
    let mut m = s.manifest(tau, time, &f.report, &s.hash(&f))?;
    if let Some(w) = white {
        let p = stem.with_extension("png");
        let clipped = observer(s)?.png(&f, w, &p)?;
        m["preview"] = json!({ "file": p.file_name().unwrap().to_string_lossy(), "white_cd_m2": w, "clipped_fraction": clipped,
            "transform": "XYZ (CIE 1931 2 deg), linear sRGB, one exposure, clip with constant hue, sRGB transfer; no glare, no diffraction, no tone curve",
            "truth": ["colour.cie1931-2deg-cmf-file", "colour.k-cd-luminous-efficacy", "colour.srgb-primaries-chromaticity", "colour.srgb-d65-white-chromaticity", "colour.srgb-transfer-linear", "colour.srgb-transfer-power"] });
    }
    fits::write(&stem.with_extension("fits"), &f, &serde_json::to_string(&m).unwrap()).map_err(|e| e.to_string())?;
    save(&stem.with_extension("json"), &m)?;
    println!("{}: rendered in {ms:.0} ms, star {} {:.2} px, {} star images, mocks {:?}, sha256 {}", stem.display(), f.report.star_mode, f.report.star_radius_px, f.report.sources_drawn, s.mocks(), m["radiance_sha256"].as_str().unwrap());
    Ok(m)
}

fn when(s: &Session, a: &Args) -> Result<(f64, Option<FrameTime>), String> {
    match (a.get::<f64>("tau")?, a.get::<usize>("frame")?) {
        (Some(_), Some(_)) => Err("give --tau or --frame, not both".into()),
        (None, Some(n)) if n >= s.clock.n_frames => Err(format!("frame {n} of {}", s.clock.n_frames)),
        (None, Some(n)) => Ok((s.clock.frame(n).tau_s, Some(s.clock.frame(n)))),
        (t, None) => Ok((t.unwrap_or(0.0), None)),
    }
}

/// What the display states on screen: one row per frame.
fn row(s: &Session, n: usize) -> Value {
    let t = s.clock.frame(n);
    let e = s.optics.event(t.tau_s);
    json!({ "index": n, "video_s": t.video_s, "tau_s": t.tau_s, "t_s": e.t_s, "r_cm": e.r_cm, "speed_c": norm(e.beta), "slow_motion": t.slow_motion })
}

fn video(s: &Session, a: &Args) -> Result<(), String> {
    let out = a.out()?;
    let (from, to) = (a.get("from")?.unwrap_or(0), a.get("to")?.unwrap_or(s.clock.n_frames));
    if from >= to || to > s.clock.n_frames {
        return Err(format!("frames {from}..{to} of {}", s.clock.n_frames));
    }
    let (fits_every, png_every, white) = (a.get::<usize>("fits-every")?.unwrap_or(0), a.get::<usize>("png-every")?.unwrap_or(1).max(1), a.get::<f64>("white")?);
    let step = a.get::<usize>("step")?.unwrap_or(1).max(1);
    let total = (to - from).div_ceil(step);
    let overlap = a.get::<usize>("overlap")?.unwrap_or(2).max(1);
    let obs = observer(s)?;
    save(&out.join("timeline.json"), &Value::Array((0..s.clock.n_frames).map(|n| row(s, n)).collect()))?;
    let frame = |n: usize| -> Result<(), String> {
        let t = s.clock.frame(n);
        let stem = out.join(format!("frame_{n:05}"));
        let keep = fits_every > 0 && n % fits_every == 0;
        let m = if keep || white.is_some() && n % png_every == 0 {
            let f = s.render(t.tau_s);
            let m = s.manifest(t.tau_s, Some(t), &f.report, &s.hash(&f))?;
            if keep {
                fits::write(&stem.with_extension("fits"), &f, &serde_json::to_string(&m).unwrap()).map_err(|e| e.to_string())?;
            }
            if let Some(w) = white {
                obs.png(&f, w, &stem.with_extension("png"))?;
            }
            m
        } else {
            let h = FrameHash::default();
            let r = render_tiles(&s.scene(t.tau_s), &s.camera, t.tau_s, &s.nu, &|t| h.tile(t));
            s.manifest(t.tau_s, Some(t), &r, &h.finish())?
        };
        save(&stem.with_extension("json"), &m)
    };
    let (start, cpu0) = (Instant::now(), cpu());
    // Several frames share the pool, so the serial parts of one overlap the
    // tiles of another. `install` runs each frame on the pool's own threads.
    let pool = rayon::ThreadPoolBuilder::new().num_threads(rayon::current_num_threads()).build().map_err(|e| e.to_string())?;
    let (next, done) = (AtomicUsize::new(from), AtomicUsize::new(0));
    std::thread::scope(|sc| {
        let drivers: Vec<_> = (0..overlap)
            .map(|_| {
                sc.spawn(|| -> Result<(), String> {
                    loop {
                        let n = next.fetch_add(step, Ordering::Relaxed);
                        if n >= to {
                            return Ok(());
                        }
                        if let Err(e) = pool.install(|| frame(n)) {
                            next.store(to, Ordering::Relaxed);
                            return Err(format!("frame {n}: {e}"));
                        }
                        let k = done.fetch_add(1, Ordering::Relaxed) + 1;
                        if k % 100 == 0 || k == total {
                            let (w, c) = (start.elapsed().as_secs_f64(), cpu() - cpu0);
                            println!("frame {n}: {k} done, wall {w:.1} s, {:.1} ms per frame; cpu {c:.1} s, {:.1} ms per frame; load {}", w * 1e3 / k as f64, c * 1e3 / k as f64, load());
                        }
                    }
                })
            })
            .collect();
        drivers.into_iter().try_for_each(|d| d.join().expect("a frame panicked"))
    })
}

/// An ensemble file: `shot = "base.toml"` and `[[member]]` tables with
/// `label`, `weight` and any keys of the shot to replace.
fn ensemble(a: &Args) -> Result<(), String> {
    let path = a.file()?;
    let text = std::fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
    let out = a.out()?;
    let members = ensemble_members(&text, path.parent().unwrap_or(Path::new(".")))?;
    let mut sky: Option<(PathBuf, Arc<sky::SkyModel>)> = None;
    let mut index = vec![];
    for (label, weight, shot) in members {
        let cat = shot.sky.as_ref().map(|s| s.catalogue.clone());
        if let Some(c) = &cat {
            if sky.as_ref().is_none_or(|(p, _)| p != c) {
                sky = Some((c.clone(), Arc::new(sky::load(c)?)));
            }
        }
        let s = Session::with_sky(shot, cat.and(sky.as_ref().map(|s| s.1.clone())))?;
        let (tau, time) = when(&s, a)?;
        let stem: String = label.chars().map(|c| if c.is_ascii_alphanumeric() || c == '-' || c == '.' { c } else { '_' }).collect();
        let m = still(&s, tau, time, &out.join(&stem), a.get("white")?)?;
        index.push(json!({ "label": label, "weight": weight, "file": format!("{stem}.fits"), "radiance_sha256": m["radiance_sha256"], "mocks": m["mocks"] }));
    }
    save(&out.join("ensemble.json"), &Value::Array(index))
}

fn verify(p: &Path) -> Result<(), String> {
    let (f, m) = fits::read(p).map_err(|e| e.to_string())?;
    let m: Value = serde_json::from_str(&m).map_err(|e| e.to_string())?;
    let shot: Shot = serde_json::from_value(m["shot"].clone()).map_err(|e| e.to_string())?;
    let s = Session::open(shot)?;
    let tau = m["frame"]["tau_s"].as_f64().ok_or("manifest lacks frame.tau_s")?;
    let stored = m["radiance_sha256"].as_str().ok_or("manifest lacks radiance_sha256")?;
    let in_file = s.hash(&f);
    let g = s.render(tau);
    let again = s.hash(&g);
    println!("manifest  {stored}\nin file   {in_file}\nrendered  {again}\nthis code {}\ncode then {}", env!("FLYBY_GIT_SHA"), m["code"]["git_sha"]);
    if stored == in_file && in_file == again {
        println!("bit-identical");
        Ok(())
    } else {
        let d = f.i.iter().zip(&g.i).filter(|(a, b)| a.to_bits() != b.to_bits()).count();
        Err(format!("differs: {d} of {} intensities", f.i.len()))
    }
}

/// Per frame and thread count: the fastest of `--repeat` renders, with the
/// cycles that run took on each kind of core. `--hash 1` adds frame hashing.
fn bench(s: &Session, a: &Args) -> Result<(), String> {
    let mid = s.clock.n_frames / 2;
    let frames = a.list("frames", &format!("0,{},{},{mid}", mid / 2, mid * 9 / 10))?;
    let threads = a.list("threads", "1,12")?;
    let rep = a.get("repeat")?.unwrap_or(3);
    let hashed = a.get::<u8>("hash")?.unwrap_or(0) == 1;
    // `perf ... -D -1 --control fifo:F` counts from here on, without the loading.
    if let Ok(f) = std::env::var("FLYBY_PERF_CTL") {
        std::fs::write(&f, "enable\n").map_err(|e| format!("{f}: {e}"))?;
        std::thread::sleep(std::time::Duration::from_millis(200));
    }
    println!("{}x{}, {} bands, {} stars, diffuse {}, frame hash {hashed}", s.camera.width, s.camera.height, s.nu.len(), s.sky.as_ref().map_or(0, |s| s.points.len()), s.sky.as_ref().is_some_and(|s| s.diffuse.is_some()));
    println!("{:>6} {:>11} {:>8} {:>8} {:>10} {:>10} {:>9} {:>9}  {:<38} load", "frame", "r [km]", "R [px]", "threads", "wall [ms]", "cpu [ms]", "images", "merged", "1e6 cycles (instructions per cycle)");
    for n in frames {
        let t = s.clock.frame(n);
        for th in &threads {
            let counters = flyby::counters::Counters::open();
            let pool = rayon::ThreadPoolBuilder::new().num_threads(*th).build().map_err(|e| e.to_string())?;
            let mut best = (f64::MAX, 0.0, String::new(), FrameReport::default());
            for _ in 0..rep {
                let (t0, c0, n0) = (Instant::now(), cpu(), counters.as_ref().map(|c| c.read()));
                let r = pool.install(|| {
                    if hashed {
                        let h = FrameHash::default();
                        let r = render_tiles(&s.scene(t.tau_s), &s.camera, t.tau_s, &s.nu, &|t| h.tile(t));
                        std::hint::black_box(h.finish());
                        return r;
                    }
                    render_tiles(&s.scene(t.tau_s), &s.camera, t.tau_s, &s.nu, &|t| { std::hint::black_box(t.i[0]); })
                });
                let (w, c) = (t0.elapsed().as_secs_f64(), cpu() - c0);
                if w < best.0 {
                    let d = counters.as_ref().zip(n0).map_or("no counters".into(), |(c, n0)| {
                        let f = |(a, b): (&(String, u64, u64), &(String, u64, u64))| format!("{} {:.0} ({:.2})", a.0, (a.1 - b.1) as f64 / 1e6, (a.2 - b.2) as f64 / (a.1 - b.1).max(1) as f64);
                        c.read().iter().zip(&n0).map(f).collect::<Vec<_>>().join(", ")
                    });
                    best = (w, c, d, r);
                }
            }
            let (w, c, d, r) = best;
            println!("{n:>6} {:>11.1} {:>8.2} {th:>8} {:>10.1} {:>10.1} {:>9} {:>9}  {d:<38} {}", s.optics.event(t.tau_s).r_cm / 1e5, r.star_radius_px, w * 1e3, c * 1e3, r.sources_drawn, r.sources_merged, load());
        }
    }
    Ok(())
}

fn run() -> Result<(), String> {
    let (cmd, a) = Args::parse(&["out", "tau", "frame", "white", "from", "to", "fits-every", "png-every", "x", "y", "frames", "threads", "repeat", "mock-stars", "hash", "jobs", "overlap", "step"])?;
    if let Some(n) = a.get("jobs")? {
        rayon::ThreadPoolBuilder::new().num_threads(n).build_global().map_err(|e| e.to_string())?;
    }
    let open = || Shot::read(a.file()?).and_then(Session::open);
    match cmd.as_str() {
        "still" => {
            let s = open()?;
            let (tau, time) = when(&s, &a)?;
            let name = a.file()?.file_stem().unwrap().to_string_lossy().to_string();
            let name = time.map_or(name.clone(), |t| format!("{name}_{:05}", t.index));
            still(&s, tau, time, &a.out()?.join(name), a.get("white")?).map(|_| ())
        }
        "video" => video(&open()?, &a),
        "timeline" => {
            let mut shot = Shot::read(a.file()?)?;
            shot.sky = None;
            let s = Session::open(shot)?;
            println!("{:>6} {:>9} {:>15} {:>15} {:>13} {:>10} {:>11}", "frame", "video [s]", "tau [s]", "t [s]", "r [km]", "v [c]", "slow motion");
            for n in 0..s.clock.n_frames {
                let r = row(&s, n);
                let g = |k: &str| r[k].as_f64().unwrap();
                println!("{n:>6} {:>9.3} {:>15.8e} {:>15.8e} {:>13.3} {:>10.6} {:>11.3}", g("video_s"), g("tau_s"), g("t_s"), g("r_cm") / 1e5, g("speed_c"), g("slow_motion"));
            }
            Ok(())
        }
        "ensemble" => ensemble(&a),
        "trace" => {
            let s = open()?;
            let need = |k: &str| a.get::<f64>(k)?.ok_or(format!("--{k} is needed"));
            let t = s.trace(when(&s, &a)?.0, need("x")?, need("y")?);
            for v in &t.steps {
                println!("{}", serde_json::to_string(v).unwrap());
            }
            Ok(())
        }
        "verify" => verify(a.file()?),
        "bench" => {
            let mut s = open()?;
            if let Some(n) = a.get::<usize>("mock-stars")? {
                let m = Arc::get_mut(s.sky.as_mut().ok_or("--mock-stars needs a [sky]")?).unwrap();
                m.points = mock::catalogue(n, 5, unit([-0.8676, -0.1981, 0.4560]), m.points.library.clone(), &m.points.spec);
                println!("{}", m.points.source.label);
            }
            bench(&s, &a)
        }
        _ => Err(format!("unknown command {cmd:?}\n{USAGE}")),
    }
}

fn main() {
    if let Err(e) = run() {
        eprintln!("flyby: {e}");
        std::process::exit(1);
    }
}
