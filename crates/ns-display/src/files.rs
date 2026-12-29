//! Files: the scene as linear EXR, the display image as PNG with its sidecar.

use std::fs::File;
use std::io::{BufReader, BufWriter};
use std::path::{Path, PathBuf};

use exr::prelude::{AnyChannel, AnyChannels, AttributeValue, Encoding, FlatSamples, Image, Layer, LayerAttributes, Text, Vec2, WritableImage};
use serde_json::{Map, Value, json};

use crate::error::{DisplayError, Result, domain};
use crate::frame::{SpectralFrame, StokesFrame, XyzFrame};
use crate::tone::{DisplayTransform, Encoded, ExposurePolicy, Screen};

fn io<E: std::fmt::Display>(path: &Path) -> impl Fn(E) -> DisplayError + '_ {
    move |e| DisplayError::File(format!("{}: {e}", path.display()))
}

/// Escapes everything outside ASCII as JSON does: EXR headers hold no other characters.
fn ascii(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for c in s.chars() {
        match c.is_ascii() {
            true => out.push(c),
            false => c.encode_utf16(&mut [0; 2]).iter().for_each(|u| out.push_str(&format!("\\u{u:04x}"))),
        }
    }
    out
}

/// Writes absolute, linear, scene-referred data as 32-bit float OpenEXR.
///
/// Channels `X`, `Y`, `Z`: CIE 1931, `Y` in cd m^-2. With `scene`, one channel per
/// spectral plane before the glare, `I.<nm>` in erg s^-1 cm^-2 Hz^-1 sr^-1, and with `stokes`
/// also `Q.<nm>`, `U.<nm>`, `V.<nm>`. `meta` goes into the header as text,
/// with characters outside ASCII escaped as in JSON.
pub fn write_exr(
    path: &Path,
    xyz: &XyzFrame,
    scene: Option<&SpectralFrame>,
    stokes: Option<&StokesFrame>,
    meta: &[(&str, String)],
) -> Result<()> {
    xyz.check()?;
    let size = (xyz.width, xyz.height);
    let mut list: Vec<AnyChannel<FlatSamples>> = Vec::new();
    let mut add = |name: String, v: &[f32]| list.push(AnyChannel::new(Text::from(name.as_str()), FlatSamples::F32(v.to_vec())));
    for (n, p) in ["X", "Y", "Z"].iter().zip(&xyz.planes) {
        add(n.to_string(), p);
    }
    let mut spectral = |prefix: &str, f: &SpectralFrame| -> Result<()> {
        if (f.width(), f.height()) != size {
            return domain(format!("{prefix} frame is {} x {}, XYZ is {size:?}", f.width(), f.height()));
        }
        for (p, nu) in f.nu().iter().enumerate() {
            add(format!("{prefix}.{:.1}nm", ns_core::cgs::C / nu * 1e7), f.plane(p));
        }
        Ok(())
    };
    if let Some(f) = scene {
        spectral("I", f)?;
    }
    if let Some(s) = stokes {
        spectral("Q", &s.q)?;
        spectral("U", &s.u)?;
        spectral("V", &s.v)?;
    }
    let mut attributes = LayerAttributes::named("scene");
    attributes.software_name = Some(Text::from("ns-display"));
    let mut text = |k: &str, v: &str| {
        attributes.other.insert(Text::from(k), AttributeValue::Text(Text::from(ascii(v).as_str())));
    };
    text("ns.units.XYZ", "CIE 1931 2 deg, absolute, Y in cd m^-2, linear, no exposure applied");
    text("ns.units.IQUV", "erg s^-1 cm^-2 Hz^-1 sr^-1; Q > 0: electric vector along image up; angle counter-clockwise on screen");
    for (k, v) in meta {
        text(&format!("ns.{k}"), v);
    }
    let layer = Layer::new(Vec2(size.0, size.1), attributes, Encoding::FAST_LOSSLESS, AnyChannels::sort(list.into()));
    Image::from_layer(layer).write().to_file(path).map_err(io(path))
}

/// Reads the `X`, `Y`, `Z` channels of [`write_exr`].
pub fn read_exr_xyz(path: &Path) -> Result<XyzFrame> {
    let image = exr::prelude::read_all_flat_layers_from_file(path).map_err(io(path))?;
    let layer = &image.layer_data[0];
    let mut out = XyzFrame::new(layer.size.0, layer.size.1);
    for (n, plane) in ["X", "Y", "Z"].iter().zip(&mut out.planes) {
        let c = layer
            .channel_data
            .list
            .iter()
            .find(|c| c.name == Text::from(*n))
            .ok_or_else(|| DisplayError::File(format!("{}: no channel {n}", path.display())))?;
        match &c.sample_data {
            FlatSamples::F32(v) => plane.copy_from_slice(v),
            _ => return Err(DisplayError::File(format!("{}: channel {n} is not f32", path.display()))),
        }
    }
    Ok(out)
}

fn beside(path: &Path, tail: &str) -> PathBuf {
    path.with_extension(tail)
}

fn write_png(path: &Path, w: usize, h: usize, color: png::ColorType, depth: png::BitDepth, tag: Tag, bytes: &[u8]) -> Result<()> {
    let mut info = png::Info::with_size(w as u32, h as u32);
    info.color_type = color;
    info.bit_depth = depth;
    if tag == Tag::Pq {
        // H.273 code points: BT.2020 primaries, PQ, RGB, full range.
        info.coding_independent_code_points = Some(png::CodingIndependentCodePoints {
            color_primaries: 9,
            transfer_function: 16,
            matrix_coefficients: 0,
            is_video_full_range_image: true,
        });
    }
    let file = BufWriter::new(File::create(path).map_err(io(path))?);
    let mut e = png::Encoder::with_info(file, info).map_err(io(path))?;
    if tag == Tag::Srgb {
        e.set_source_srgb(png::SrgbRenderingIntent::RelativeColorimetric);
    }
    e.set_compression(png::Compression::Fast);
    let mut w = e.write_header().map_err(io(path))?;
    w.write_image_data(bytes).map_err(io(path))?;
    w.finish().map_err(io(path))
}

#[derive(PartialEq, Clone, Copy)]
enum Tag {
    None,
    Srgb,
    Pq,
}

fn read_png(path: &Path, color: png::ColorType, depth: png::BitDepth, size: (usize, usize)) -> Result<Vec<u8>> {
    let d = png::Decoder::new(BufReader::new(File::open(path).map_err(io(path))?));
    let mut r = d.read_info().map_err(io(path))?;
    let i = r.info();
    if (i.width as usize, i.height as usize) != size || i.color_type != color || i.bit_depth != depth {
        return Err(DisplayError::File(format!(
            "{}: {} x {} {:?} {:?}, want {size:?} {color:?} {depth:?}",
            path.display(), i.width, i.height, i.color_type, i.bit_depth
        )));
    }
    let mut buf = vec![0; r.output_buffer_size().ok_or_else(|| DisplayError::File(format!("{}: too large", path.display())))?];
    r.next_frame(&mut buf).map_err(io(path))?;
    Ok(buf)
}

fn be16(v: &[[u16; 3]]) -> Vec<u8> {
    v.iter().flatten().flat_map(|v| v.to_be_bytes()).collect()
}
fn from_be16(b: &[u8]) -> Vec<[u16; 3]> {
    b.chunks_exact(6).map(|c| std::array::from_fn(|k| u16::from_be_bytes([c[2 * k], c[2 * k + 1]]))).collect()
}

/// Writes `<name>.png` (16-bit, tagged sRGB or BT.2100 PQ) and its sidecar: `<name>.json` with the
/// transform and `meta`, `<name>.residual.png` with the next 16 bits of every value,
/// `<name>.mask.png`, and `<name>.gamut.png` when any colour was brought into gamut.
pub fn write_png_with_sidecar(path: &Path, img: &Encoded, meta: &Map<String, Value>) -> Result<()> {
    if path.extension().and_then(|e| e.to_str()) != Some("png") {
        return domain(format!("{} must end in .png", path.display()));
    }
    use png::{BitDepth::*, ColorType::*};
    let (w, h) = (img.width, img.height);
    let (tag, screen) = match img.transform.screen {
        Screen::Srgb => (Tag::Srgb, json!({"kind": "srgb"})),
        Screen::Hdr10 { peak_nits } => (Tag::Pq, json!({"kind": "hdr10", "peak_nits": peak_nits})),
    };
    write_png(path, w, h, Rgb, Sixteen, tag, &be16(&img.code))?;
    write_png(&beside(path, "residual.png"), w, h, Rgb, Sixteen, Tag::None, &be16(&img.residual))?;
    write_png(&beside(path, "mask.png"), w, h, Grayscale, Eight, Tag::None, &img.mask)?;
    let gamut = img.shortening.iter().any(|s| *s != 0);
    let gamut_path = beside(path, "gamut.png");
    if gamut {
        let bytes: Vec<u8> = img.shortening.iter().flat_map(|v| v.to_be_bytes()).collect();
        write_png(&gamut_path, w, h, GrayscaleAlpha, Sixteen, Tag::None, &bytes)?;
    }
    let count = |bit: u8| img.mask.iter().filter(|m| **m & bit != 0).count();
    let side = json!({
        "format": "ns-display sidecar 1",
        "width": w, "height": h,
        "screen": screen,
        "exposure": {"toe_cd_m2": img.transform.exposure.toe, "peak_cd_m2": img.transform.exposure.peak},
        "curve": "m = max(R,G,B) in cd/m^2, linear, display primaries; signal of the largest channel v = asinh(m/toe)/asinh(peak/toe); all channels scaled alike",
        "gamut_file": gamut,
        "mask_bits": {"1": "clipped high", "2": "below the certified scale", "4": "brought into gamut (invertible)", "8": "overlay"},
        "mask_counts": {"1": count(1), "2": count(2), "4": count(4), "8": count(8)},
        "meta": meta,
    });
    let p = beside(path, "json");
    std::fs::write(&p, serde_json::to_string_pretty(&side).expect("plain JSON") + "\n").map_err(io(&p))
}

/// Reads an image written by [`write_png_with_sidecar`]. Everything missing or inconsistent is an error.
pub fn read_png_with_sidecar(path: &Path) -> Result<(Encoded, Map<String, Value>)> {
    use png::{BitDepth::*, ColorType::*};
    let p = beside(path, "json");
    let side: Value = serde_json::from_str(&std::fs::read_to_string(&p).map_err(io(&p))?).map_err(io(&p))?;
    let bad = |what: &str| DisplayError::File(format!("{}: {what} missing or wrong", p.display()));
    if side["format"] != "ns-display sidecar 1" {
        return Err(bad("format"));
    }
    let int = |k: &str| side[k].as_u64().map(|v| v as usize).ok_or_else(|| bad(k));
    let num = |a: &str, b: &str| side[a][b].as_f64().ok_or_else(|| bad(b));
    let size = (int("width")?, int("height")?);
    let exposure = ExposurePolicy::new(num("exposure", "toe_cd_m2")?, num("exposure", "peak_cd_m2")?)?;
    let transform = match side["screen"]["kind"].as_str() {
        Some("srgb") => DisplayTransform::srgb(exposure),
        Some("hdr10") => DisplayTransform::hdr10(exposure, num("screen", "peak_nits")?)?,
        _ => return Err(bad("screen")),
    };
    let shortening = if side["gamut_file"].as_bool().ok_or_else(|| bad("gamut_file"))? {
        read_png(&beside(path, "gamut.png"), GrayscaleAlpha, Sixteen, size)?
            .chunks_exact(4)
            .map(|c| u32::from_be_bytes(c.try_into().unwrap()))
            .collect()
    } else {
        vec![0; size.0 * size.1]
    };
    let img = Encoded {
        width: size.0,
        height: size.1,
        transform,
        code: from_be16(&read_png(path, Rgb, Sixteen, size)?),
        residual: from_be16(&read_png(&beside(path, "residual.png"), Rgb, Sixteen, size)?),
        shortening,
        mask: read_png(&beside(path, "mask.png"), Grayscale, Eight, size)?,
    };
    Ok((img, side["meta"].as_object().cloned().ok_or_else(|| bad("meta"))?))
}
