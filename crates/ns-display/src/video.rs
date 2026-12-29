//! Frames to SDR and HDR10 video through ffmpeg.

use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::{Child, Command, Stdio};

use crate::error::{DisplayError, Result, domain};
use crate::gamut::BT2020;
use crate::overlay::text;
use crate::tone::{Encoded, Screen};
use crate::transfer::pq_eotf;

/// What the clock of one frame says. `slowdown` is video time per proper time.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FrameInfo {
    pub tau_s: f64,
    pub r_cm: f64,
    pub beta: f64,
    pub slowdown: f64,
}

/// Seconds with a unit that keeps three to four digits.
fn seconds(t: f64) -> String {
    let a = t.abs();
    let (v, unit) = if a >= 1.0 || a == 0.0 { (t, "s") } else if a >= 1e-3 { (t * 1e3, "ms") } else { (t * 1e6, "us") };
    let sign = if v < 0.0 { "\u{2212}" } else { "+" };
    format!("{sign}{:.3} {unit}", v.abs())
}

/// `12345.6 -> 12,346`; small numbers keep two decimals.
fn grouped(v: f64) -> String {
    if v < 100.0 {
        return format!("{v:.2}");
    }
    let s = format!("{v:.0}");
    let mut out = String::new();
    for (i, c) in s.chars().enumerate() {
        if i > 0 && (s.len() - i) % 3 == 0 {
            out.push(',');
        }
        out.push(c);
    }
    out
}

impl FrameInfo {
    /// From the `frame` table of the renderer's manifest.
    pub fn from_manifest(m: &serde_json::Value) -> Result<Self> {
        let get = |k: &str| match m["frame"][k].as_f64() {
            Some(v) => Ok(v),
            None => domain(format!("frame.{k} in the manifest is {}, want a number", m["frame"][k])),
        };
        let info = FrameInfo { tau_s: get("tau_s")?, r_cm: get("r_cm")?, beta: get("speed_c")?, slowdown: get("slow_motion")? };
        info.check()?;
        Ok(info)
    }

    pub fn check(&self) -> Result<()> {
        if self.tau_s.is_finite() && self.r_cm > 0.0 && self.r_cm.is_finite() && (0.0..1.0).contains(&self.beta) && self.slowdown > 0.0 && self.slowdown.is_finite() {
            return Ok(());
        }
        domain(format!("impossible frame information {self:?}"))
    }

    /// The lines drawn on the frame. The last one states the time remapping.
    pub fn lines(&self) -> [String; 4] {
        let km = self.r_cm / 1e5;
        let rate = if self.slowdown >= 1.0 {
            format!("time slowed {}\u{d7}", grouped(self.slowdown))
        } else {
            format!("time sped up {}\u{d7}", grouped(1.0 / self.slowdown))
        };
        [
            format!("\u{3c4} = {}", seconds(self.tau_s)),
            format!("r = {} km", if km < 1000.0 { format!("{km:.2}") } else { grouped(km) }),
            format!("v = {:.4} c", self.beta),
            rate,
        ]
    }

    /// A copy of the image with the clock on it.
    pub fn drawn(&self, img: &Encoded) -> Result<Encoded> {
        let mut img = img.clone();
        self.draw(&mut img)?;
        Ok(img)
    }

    /// Draws the lines into the lower left corner. The mask marks them.
    pub fn draw(&self, img: &mut Encoded) -> Result<()> {
        self.check()?;
        let scale = (img.height / 360).max(1);
        let (step, margin) = (11 * scale, 10 * scale);
        let lines = self.lines();
        let need = margin * 2 + step * lines.len();
        let widest = lines.iter().map(|l| crate::overlay::text_width(l, scale)).max().unwrap();
        if img.height < need || img.width < widest + 2 * margin {
            return domain(format!("{} x {} is too small for the clock", img.width, img.height));
        }
        for (i, l) in lines.iter().enumerate() {
            text(img, margin, img.height - margin - step * (lines.len() - i), scale, 0.9, l);
        }
        Ok(())
    }
}

/// Light levels that go into the HDR10 stream (`colour.hdr10-light-level`), cd m^-2.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct LightLevel {
    /// Largest `max(R, G, B)` of any pixel of any frame.
    pub max_cll: f64,
    /// Largest frame average of `max(R, G, B)`.
    pub max_fall: f64,
}

impl LightLevel {
    /// Adds one frame, as it will be sent: with its clock drawn.
    pub fn add(&mut self, img: &Encoded) {
        use rayon::prelude::*;
        let (max, sum) = img
            .code
            .par_iter()
            .map(|c| c[0].max(c[1]).max(c[2]))
            .fold(|| (0u16, 0.0), |(m, s), c| (m.max(c), s + pq_eotf(c as f64 / 65535.0)))
            .reduce(|| (0, 0.0), |a, b| (a.0.max(b.0), a.1 + b.1));
        self.max_cll = self.max_cll.max(pq_eotf(max as f64 / 65535.0));
        self.max_fall = self.max_fall.max(sum / img.code.len() as f64);
    }
}

/// Whole cd m^-2 at or above `v`, blind to the rounding of 16-bit codes.
fn whole(v: f64) -> u32 {
    (v * (1.0 - 1e-5)).ceil() as u32
}

/// The `master-display` string: chromaticities in units of 0.00002, luminances in units of
/// 0.0001 cd m^-2 (`colour.hdr10-mastering-display`). Primaries are those of the container.
pub fn master_display(peak_nits: f64) -> String {
    let p = |xy: [f64; 2]| format!("({},{})", (xy[0] / 0.00002).round(), (xy[1] / 0.00002).round());
    format!(
        "G{}B{}R{}WP{}L({},{})",
        p(BT2020.green), p(BT2020.blue), p(BT2020.red), p(BT2020.white), (peak_nits / 0.0001).round(), 1
    )
}

/// One video file in the making. Frames go to ffmpeg as 16-bit RGB.
pub struct VideoWriter {
    child: Option<Child>,
    path: PathBuf,
    size: (usize, usize),
    screen: Screen,
    declared: Option<LightLevel>,
    seen: LightLevel,
    frames: u64,
}

impl VideoWriter {
    /// 8-bit H.264, BT.709 primaries and matrix, sRGB transfer, error-diffusion dither.
    pub fn sdr(path: &Path, w: usize, h: usize, fps: (u32, u32), crf: u32) -> Result<Self> {
        let args = [
            "-vf", "zscale=pin=709:tin=iec61966-2-1:min=gbr:rin=full:p=709:t=iec61966-2-1:m=709:r=limited:d=error_diffusion,format=yuv420p",
            "-c:v", "libx264", "-preset", "medium", "-crf", &crf.to_string(),
            "-color_primaries", "bt709", "-color_trc", "iec61966-2-1", "-colorspace", "bt709", "-color_range", "tv",
        ]
        .map(String::from);
        Self::start(path, (w, h), fps, &args, Screen::Srgb, None)
    }

    /// 10-bit H.265 with PQ, BT.2020 and the static metadata of HDR10. `level` is what the
    /// stream declares; [`VideoWriter::finish`] refuses if a frame went above it.
    pub fn hdr10(path: &Path, w: usize, h: usize, fps: (u32, u32), crf: u32, peak_nits: f64, level: LightLevel) -> Result<Self> {
        if !(level.max_cll >= level.max_fall && level.max_cll <= peak_nits * 1.001 && level.max_cll > 0.0) {
            return domain(format!("light level {level:?} does not fit a peak of {peak_nits} cd/m^2"));
        }
        let x265 = format!(
            "log-level=error:hdr10=1:repeat-headers=1:colorprim=bt2020:transfer=smpte2084:colormatrix=bt2020nc:range=limited:master-display={}:max-cll={},{}",
            master_display(peak_nits), whole(level.max_cll), whole(level.max_fall)
        );
        let args = [
            "-vf", "zscale=pin=2020:tin=smpte2084:min=gbr:rin=full:p=2020:t=smpte2084:m=2020_ncl:r=limited:d=error_diffusion,format=yuv420p10le",
            "-c:v", "libx265", "-preset", "medium", "-crf", &crf.to_string(), "-tag:v", "hvc1", "-x265-params", &x265,
            "-color_primaries", "bt2020", "-color_trc", "smpte2084", "-colorspace", "bt2020nc", "-color_range", "tv",
        ]
        .map(String::from);
        Self::start(path, (w, h), fps, &args, Screen::Hdr10 { peak_nits }, Some(level))
    }

    fn start(path: &Path, size: (usize, usize), fps: (u32, u32), args: &[String], screen: Screen, declared: Option<LightLevel>) -> Result<Self> {
        if size.0 % 2 != 0 || size.1 % 2 != 0 || size.0 == 0 || size.1 == 0 || fps.0 == 0 || fps.1 == 0 {
            return domain(format!("video of {size:?} at {fps:?} frames per second: sides must be even, rate positive"));
        }
        let child = Command::new("ffmpeg")
            .args(["-hide_banner", "-loglevel", "error", "-y", "-f", "rawvideo", "-pix_fmt", "rgb48le"])
            .args(["-s", &format!("{}x{}", size.0, size.1), "-r", &format!("{}/{}", fps.0, fps.1), "-i", "-"])
            .args(args)
            .args(["-movflags", "+faststart"])
            .arg(path)
            .stdin(Stdio::piped())
            .stdout(Stdio::null())
            .stderr(Stdio::piped())
            .spawn()
            .map_err(|e| DisplayError::File(format!("cannot start ffmpeg: {e}")))?;
        Ok(VideoWriter { child: Some(child), path: path.into(), size, screen, declared, seen: LightLevel::default(), frames: 0 })
    }

    /// Draws the clock on a copy of the image and sends it.
    pub fn push(&mut self, img: &Encoded, info: &FrameInfo) -> Result<()> {
        self.push_plain(&info.drawn(img)?)
    }

    /// Sends an image as it is.
    pub fn push_plain(&mut self, img: &Encoded) -> Result<()> {
        if (img.width, img.height) != self.size || img.transform.screen != self.screen {
            return domain(format!(
                "frame {}: {} x {} for {:?} in a video of {:?} for {:?}",
                self.frames, img.width, img.height, img.transform.screen, self.size, self.screen
            ));
        }
        if self.declared.is_some() {
            self.seen.add(img);
        }
        let bytes: Vec<u8> = img.code.iter().flatten().flat_map(|v| v.to_le_bytes()).collect();
        let pipe = self.child.as_mut().and_then(|c| c.stdin.as_mut()).expect("the writer is open");
        if let Err(e) = pipe.write_all(&bytes) {
            let why = self.close().err().map_or(String::new(), |e| e.to_string());
            return Err(DisplayError::File(format!("ffmpeg stopped at frame {}: {e}; {why}", self.frames)));
        }
        self.frames += 1;
        Ok(())
    }

    fn close(&mut self) -> Result<()> {
        let Some(mut child) = self.child.take() else { return Ok(()) };
        drop(child.stdin.take());
        let out = child.wait_with_output().map_err(|e| DisplayError::File(format!("ffmpeg: {e}")))?;
        if out.status.success() {
            return Ok(());
        }
        Err(DisplayError::File(format!("{}: ffmpeg {}: {}", self.path.display(), out.status, String::from_utf8_lossy(&out.stderr))))
    }

    /// Waits for the encoder. Returns the number of frames and the light levels that were sent.
    pub fn finish(mut self) -> Result<(u64, LightLevel)> {
        self.close()?;
        if self.frames == 0 {
            return domain(format!("{}: no frame was sent", self.path.display()));
        }
        if let Some(d) = self.declared {
            if whole(self.seen.max_cll) > whole(d.max_cll) || whole(self.seen.max_fall) > whole(d.max_fall) {
                return domain(format!("{}: frames reached {:?}, the stream declares {d:?}", self.path.display(), self.seen));
            }
        }
        Ok((self.frames, self.seen))
    }
}

impl Drop for VideoWriter {
    fn drop(&mut self) {
        if let Some(mut c) = self.child.take() {
            let _ = c.kill();
            let _ = c.wait();
        }
    }
}
