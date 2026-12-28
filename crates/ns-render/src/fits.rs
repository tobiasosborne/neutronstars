//! HDR frames as FITS: absolute units, exact round trip, readable by any
//! astronomy tool.
//!
//! - Primary HDU: `f32` cube, axes x, y, band; `BUNIT = 'erg s-1 cm-2 Hz-1 sr-1'`.
//!   FITS counts rows upwards, so the bottom row of the image comes first and
//!   the picture stands upright in a viewer.
//! - `STOKES_QUV`: axes x, y, band, (Q, U, V); the block's corner is in
//!   `XOFF`, `YOFF` (pixels from the left and from the bottom). Zero outside.
//! - `NU`: `f64` frequencies, Hz.
//! - `MANIFEST`: the JSON manifest as bytes.
//!
//! No scaling keywords are written: the stored bits are the renderer's bits.

use crate::frame::{Frame, FrameReport, Patch};
use rayon::prelude::*;
use std::io::{Error, ErrorKind, Read, Result, Write};
use std::path::Path;

const BLOCK: usize = 2880;
pub const BUNIT: &str = "erg s-1 cm-2 Hz-1 sr-1";

struct Header(Vec<u8>);

impl Header {
    fn new() -> Self {
        Header(vec![])
    }
    fn card(&mut self, key: &str, val: &str, comment: &str) {
        let mut c = format!("{key:<8}= {val:>20}");
        if !comment.is_empty() {
            c.push_str(" / ");
            c.push_str(comment);
        }
        assert!(c.is_ascii(), "FITS card must be ASCII: {c}");
        c.truncate(80);
        self.0.extend(format!("{c:<80}").bytes());
    }
    fn text(&mut self, key: &str, val: &str, comment: &str) {
        assert!(val.len() <= 60, "FITS string too long: {val}");
        let q = format!("'{val:<8}'");
        self.card(key, &format!("{q:<20}"), comment);
    }
    fn image(&mut self, primary: bool, bitpix: i32, axes: &[usize], name: &str) {
        if primary {
            self.card("SIMPLE", "T", "conforms to the FITS standard");
        } else {
            self.card("XTENSION", &format!("{:<20}", "'IMAGE   '"), "");
        }
        self.card("BITPIX", &bitpix.to_string(), "");
        self.card("NAXIS", &axes.len().to_string(), "");
        for (i, n) in axes.iter().enumerate() {
            self.card(&format!("NAXIS{}", i + 1), &n.to_string(), "");
        }
        if primary {
            self.card("EXTEND", "T", "");
        } else {
            self.card("PCOUNT", "0", "");
            self.card("GCOUNT", "1", "");
        }
        self.text("EXTNAME", name, "");
    }
    fn finish(mut self) -> Vec<u8> {
        self.0.extend(format!("{:<80}", "END").bytes());
        self.0.resize(self.0.len().next_multiple_of(BLOCK), b' ');
        self.0
    }
}

fn put(w: &mut impl Write, header: Header, mut data: Vec<u8>) -> Result<()> {
    w.write_all(&header.finish())?;
    data.resize(data.len().next_multiple_of(BLOCK), 0);
    w.write_all(&data)
}

/// Big-endian planes [s][band][row from the bottom][x] of an interleaved
/// buffer whose pixel holds `ns` blocks of `nb` values.
fn planes(v: &[f32], w: usize, h: usize, ns: usize, nb: usize) -> Vec<u8> {
    let mut out = vec![0u8; v.len() * 4];
    out.par_chunks_mut((w * 4).max(1)).enumerate().for_each(|(k, row)| {
        let (p, y) = (k / h, h - 1 - k % h);
        let (s, b) = (p / nb, p % nb);
        for (x, o) in row.chunks_exact_mut(4).enumerate() {
            o.copy_from_slice(&v[(y * w + x) * ns * nb + s * nb + b].to_be_bytes());
        }
    });
    out
}

/// Write atomically: a temporary file is renamed into place.
pub fn write(path: &Path, f: &Frame, manifest_json: &str) -> Result<()> {
    let nb = f.nu.len();
    assert_eq!(f.i.len(), f.width * f.height * nb, "frame buffer size");
    let tmp = path.with_extension("fits.part");
    let mut w = std::io::BufWriter::new(std::fs::File::create(&tmp)?);
    let mut h = Header::new();
    h.image(true, -32, &[f.width, f.height, nb], "I_NU");
    h.text("BUNIT", BUNIT, "specific intensity in the camera frame");
    h.card("ORIGROW", &f.height.to_string(), "row 1 is the bottom of the image");
    put(&mut w, h, planes(&f.i, f.width, f.height, 1, nb))?;
    if let Some(p) = &f.quv {
        let mut h = Header::new();
        h.image(false, -32, &[p.w, p.h, nb, 3], "STOKES_QUV");
        h.text("BUNIT", BUNIT, "Q, U, V; zero outside this block");
        h.card("XOFF", &p.x0.to_string(), "columns left of the block");
        h.card("YOFF", &(f.height - p.y0 - p.h).to_string(), "rows below the block");
        put(&mut w, h, planes(&p.v, p.w, p.h, 3, nb))?;
    }
    let mut h = Header::new();
    h.image(false, -64, &[nb], "NU");
    h.text("BUNIT", "Hz", "band frequencies in the camera frame");
    put(&mut w, h, f.nu.iter().flat_map(|v| v.to_be_bytes()).collect())?;
    let mut h = Header::new();
    h.image(false, 8, &[manifest_json.len()], "MANIFEST");
    put(&mut w, h, manifest_json.as_bytes().to_vec())?;
    w.flush()?;
    drop(w);
    std::fs::rename(tmp, path)
}

fn bad(m: String) -> Error {
    Error::new(ErrorKind::InvalidData, m)
}

struct Hdu {
    keys: std::collections::HashMap<String, String>,
    data: Vec<u8>,
}

impl Hdu {
    fn int(&self, k: &str) -> Result<usize> {
        self.keys.get(k).and_then(|v| v.parse().ok()).ok_or_else(|| bad(format!("missing or bad FITS key {k}")))
    }
}

fn read_hdu(r: &mut impl Read) -> Result<Option<Hdu>> {
    let mut keys = std::collections::HashMap::new();
    let mut block = [0u8; BLOCK];
    let mut first = true;
    'h: loop {
        if first && r.read(&mut block[..1])? == 0 {
            return Ok(None);
        }
        r.read_exact(&mut block[first as usize..])?;
        first = false;
        for c in block.as_chunks::<80>().0 {
            let c = std::str::from_utf8(c).map_err(|e| bad(e.to_string()))?;
            let k = c[..8].trim();
            if k == "END" {
                break 'h;
            }
            if &c[8..10] == "= " {
                let v = c[10..].trim_start();
                let v = match v.strip_prefix('\'') {
                    Some(s) => s.split('\'').next().unwrap().trim_end(),
                    None => v.split('/').next().unwrap().trim(),
                };
                keys.insert(k.to_string(), v.to_string());
            }
        }
    }
    let mut h = Hdu { keys, data: vec![] };
    let n: usize = (1..=h.int("NAXIS")?).map(|i| h.int(&format!("NAXIS{i}"))).product::<Result<usize>>()?;
    let bytes = n * h.keys.get("BITPIX").and_then(|v| v.parse::<i64>().ok()).ok_or_else(|| bad("no BITPIX".into()))?.unsigned_abs() as usize / 8;
    h.data = vec![0; bytes.next_multiple_of(BLOCK)];
    r.read_exact(&mut h.data)?;
    h.data.truncate(bytes);
    Ok(Some(h))
}

fn unplanes(d: &[u8], w: usize, h: usize, ns: usize, nb: usize) -> Vec<f32> {
    let mut v = vec![0f32; w * h * ns * nb];
    v.par_chunks_mut((w * ns * nb).max(1)).enumerate().for_each(|(y, row)| {
        for p in 0..ns * nb {
            for x in 0..w {
                let k = ((p * h + h - 1 - y) * w + x) * 4;
                row[x * ns * nb + p] = f32::from_be_bytes(d[k..k + 4].try_into().unwrap());
            }
        }
    });
    v
}

/// Read a frame written by [`write`], with its manifest. The report is empty:
/// it lives in the manifest.
pub fn read(path: &Path) -> Result<(Frame, String)> {
    let mut r = std::io::BufReader::new(std::fs::File::open(path)?);
    let p = read_hdu(&mut r)?.ok_or_else(|| bad("empty file".into()))?;
    if p.keys.get("BUNIT").map(String::as_str) != Some(BUNIT) || p.keys.contains_key("BSCALE") || p.keys.contains_key("BZERO") {
        return Err(bad(format!("{}: not an unscaled frame in {BUNIT}", path.display())));
    }
    let (w, h, nb) = (p.int("NAXIS1")?, p.int("NAXIS2")?, p.int("NAXIS3")?);
    let mut f = Frame { width: w, height: h, nu: vec![], i: unplanes(&p.data, w, h, 1, nb), quv: None, report: FrameReport::default() };
    let mut manifest = String::new();
    while let Some(e) = read_hdu(&mut r)? {
        match e.keys.get("EXTNAME").map(String::as_str) {
            Some("STOKES_QUV") => {
                let (pw, ph) = (e.int("NAXIS1")?, e.int("NAXIS2")?);
                f.quv = Some(Patch { x0: e.int("XOFF")?, y0: h - ph - e.int("YOFF")?, w: pw, h: ph, v: unplanes(&e.data, pw, ph, 3, nb) });
            }
            Some("NU") => f.nu = e.data.as_chunks::<8>().0.iter().map(|b| f64::from_be_bytes(*b)).collect(),
            Some("MANIFEST") => manifest = String::from_utf8(e.data).map_err(|e| bad(e.to_string()))?,
            n => return Err(bad(format!("unexpected extension {n:?}"))),
        }
    }
    if f.nu.len() != nb {
        return Err(bad(format!("{} frequencies for {nb} bands", f.nu.len())));
    }
    Ok((f, manifest))
}
