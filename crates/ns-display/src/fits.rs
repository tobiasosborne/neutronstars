//! Reads the frames `ns-render` writes: a cube `I_nu(x, y, band)`, a block of Stokes Q, U, V,
//! the frequencies and the manifest, each in an HDU of its own.

use std::collections::HashMap;
use std::path::Path;

use rayon::prelude::*;
use serde_json::Value;

use crate::error::{DisplayError, Result};
use crate::frame::{SpectralFrame, StokesFrame};

const BLOCK: usize = 2880;
const UNIT: &str = "erg s-1 cm-2 Hz-1 sr-1";

/// One frame of the renderer, before any optics.
#[derive(Debug)]
pub struct Scene {
    pub frame: SpectralFrame,
    /// `None` when the file holds no polarisation.
    pub stokes: Option<StokesFrame>,
    pub manifest: Value,
}

struct Hdu<'a> {
    keys: HashMap<String, String>,
    axes: Vec<usize>,
    bits: i64,
    data: &'a [u8],
}

type Why<T> = std::result::Result<T, String>;

impl Hdu<'_> {
    fn text(&self, key: &str) -> &str {
        self.keys.get(key).map_or("", String::as_str)
    }

    fn int(&self, key: &str) -> Why<usize> {
        self.text(key).parse().map_err(|_| format!("{key} is {:?}, want a whole number", self.text(key)))
    }

    fn check(&self, bits: i64, axes: usize, unit: &str) -> Why<()> {
        if (self.bits, self.axes.len(), self.text("BUNIT")) != (bits, axes, unit) {
            return Err(format!(
                "{:?} has BITPIX {}, {} axes, BUNIT {:?}; want {bits}, {axes}, {unit:?}",
                self.text("EXTNAME"), self.bits, self.axes.len(), self.text("BUNIT")
            ));
        }
        match ["BSCALE", "BZERO"].iter().find(|k| self.keys.contains_key(**k)) {
            Some(k) => Err(format!("{k} is set; only unscaled frames are read")),
            None => Ok(()),
        }
    }

    /// Puts plane `p` of this HDU into a plane `w` wide; the block's upper left corner goes to
    /// `(x0, y0)`. The file counts rows from the bottom.
    fn plane(&self, p: usize, out: &mut [f32], w: usize, x0: usize, y0: usize) {
        let (bw, bh) = (self.axes[0], self.axes[1]);
        let bytes = &self.data[p * bw * bh * 4..][..bw * bh * 4];
        for (row, line) in bytes.chunks_exact(bw * 4).rev().enumerate() {
            let at = (y0 + row) * w + x0;
            for (v, b) in out[at..at + bw].iter_mut().zip(line.as_chunks::<4>().0) {
                *v = f32::from_be_bytes(*b);
            }
        }
    }
}

fn next<'a>(bytes: &mut &'a [u8]) -> Why<Hdu<'a>> {
    let mut keys = HashMap::new();
    let mut end = false;
    while !end {
        let (block, rest) = bytes.split_at_checked(BLOCK).ok_or("the file ends inside a header")?;
        *bytes = rest;
        for card in block.as_chunks::<80>().0 {
            let card = std::str::from_utf8(card).ok().filter(|c| c.is_ascii()).ok_or("a header card is not ASCII")?;
            let key = card[..8].trim_end();
            if key == "END" {
                end = true;
                break;
            }
            if let Some(v) = card[8..].strip_prefix("= ") {
                let v = v.trim_start();
                let v = match v.strip_prefix('\'') {
                    Some(s) => s.split('\'').next().unwrap_or("").trim_end(),
                    None => v.split('/').next().unwrap_or("").trim_end(),
                };
                keys.insert(key.to_string(), v.to_string());
            }
        }
    }
    let mut h = Hdu { keys, axes: vec![], bits: 0, data: &[] };
    h.bits = h.text("BITPIX").parse().map_err(|_| format!("BITPIX is {:?}", h.text("BITPIX")))?;
    h.axes = (1..=h.int("NAXIS")?).map(|i| h.int(&format!("NAXIS{i}"))).collect::<Why<_>>()?;
    let size = h.axes.iter().try_fold(h.bits.unsigned_abs() as usize / 8, |a, n| a.checked_mul(*n));
    let size = size.ok_or_else(|| format!("axes {:?} are too large", h.axes))?;
    let padded = size.checked_next_multiple_of(BLOCK).ok_or("axes are too large")?;
    let have = bytes.len();
    let (data, rest) = bytes
        .split_at_checked(padded)
        .ok_or_else(|| format!("the file ends inside the data of {:?}: want {padded} bytes, have {have}", h.text("EXTNAME")))?;
    *bytes = rest;
    h.data = &data[..size];
    Ok(h)
}

fn parse(mut bytes: &[u8]) -> Why<Scene> {
    if !bytes.starts_with(b"SIMPLE  =") {
        return Err("does not start with SIMPLE, so it is not FITS".into());
    }
    let cube = next(&mut bytes)?;
    cube.check(-32, 3, UNIT)?;
    let (w, h, bands) = (cube.axes[0], cube.axes[1], cube.axes[2]);
    let (mut nu, mut manifest, mut block) = (None, None, None);
    while !bytes.is_empty() {
        let e = next(&mut bytes)?;
        match e.text("EXTNAME") {
            "NU" => {
                e.check(-64, 1, "Hz")?;
                nu = Some(e.data.as_chunks::<8>().0.iter().map(|b| f64::from_be_bytes(*b)).collect::<Vec<f64>>());
            }
            "MANIFEST" => manifest = Some(serde_json::from_slice(e.data).map_err(|e| format!("manifest: {e}"))?),
            "STOKES_QUV" => {
                e.check(-32, 4, UNIT)?;
                block = Some(e);
            }
            n => return Err(format!("unknown extension {n:?}")),
        }
    }
    let nu = nu.ok_or("there is no NU extension")?;
    if nu.len() != bands {
        return Err(format!("{} frequencies for {bands} bands", nu.len()));
    }
    let new = || SpectralFrame::new(w, h, &nu).map_err(|e| e.to_string());
    let fill = |f: &mut SpectralFrame, e: &Hdu, first: usize, x0: usize, y0: usize| {
        f.planes_mut().par_iter_mut().enumerate().for_each(|(p, v)| e.plane(first + p, v, w, x0, y0));
    };
    let mut frame = new()?;
    fill(&mut frame, &cube, 0, 0, 0);
    let stokes = match &block {
        None => None,
        Some(e) => {
            let (bw, bh, x0, below) = (e.axes[0], e.axes[1], e.int("XOFF")?, e.int("YOFF")?);
            if x0.saturating_add(bw) > w || below.saturating_add(bh) > h || e.axes[2..] != [bands, 3] {
                return Err(format!("a polarised block {bw} x {bh} x {:?} at ({x0}, {below}) in a frame {w} x {h} x {bands}", &e.axes[2..]));
            }
            let y0 = h - below - bh;
            let mut s = StokesFrame { q: new()?, u: new()?, v: new()? };
            for (k, f) in [&mut s.q, &mut s.u, &mut s.v].into_iter().enumerate() {
                fill(f, e, k * bands, x0, y0);
            }
            Some(s)
        }
    };
    Ok(Scene { frame, stokes, manifest: manifest.ok_or("there is no MANIFEST extension")? })
}

/// Reads a frame. The samples are the renderer's bits; the first row is the top of the image.
pub fn read_scene(path: &Path) -> Result<Scene> {
    let name = |e: String| DisplayError::File(format!("{}: {e}", path.display()));
    let bytes = std::fs::read(path).map_err(|e| name(e.to_string()))?;
    parse(&bytes).map_err(name)
}
