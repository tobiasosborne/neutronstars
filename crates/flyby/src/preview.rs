//! A plain colour preview: CIE XYZ, one exposure, clip, sRGB. It has no glare,
//! no diffraction and no tone curve; `ns-display` owns the instrument.

use ns_core::cgs;
use ns_render::Frame;
use rayon::prelude::*;
use std::path::Path;

/// lm/W, `colour.k-cd-luminous-efficacy`.
const K_CD: f64 = 683.0;

/// Weights W[c][b] with (X, Y, Z)[c] = sum_b W[c][b] I_nu[b], cd m^-2 for Y.
/// I_nu is taken linear in wavelength between the bands and constant beyond.
pub struct Observer {
    w: Vec<[f64; 3]>,
    /// XYZ to linear sRGB.
    m: [[f64; 3]; 3],
}

fn inverse(a: [[f64; 3]; 3]) -> [[f64; 3]; 3] {
    let c = |i: usize, j: usize| {
        let (p, q, r, s) = ((i + 1) % 3, (i + 2) % 3, (j + 1) % 3, (j + 2) % 3);
        a[p][r] * a[q][s] - a[p][s] * a[q][r]
    };
    let d: f64 = (0..3).map(|j| a[0][j] * c(0, j)).sum();
    std::array::from_fn(|i| std::array::from_fn(|j| c(j, i) / d))
}

impl Observer {
    pub fn new(nu: &[f64], cmf_csv: &Path) -> Result<Observer, String> {
        // colour.cie1931-2deg-cmf-file
        let text = std::fs::read_to_string(cmf_csv).map_err(|e| format!("{}: {e}", cmf_csv.display()))?;
        let lam: Vec<f64> = nu.iter().map(|n| cgs::C / n * 1e7).collect();
        assert!(lam.windows(2).all(|w| w[0] < w[1]), "bands must run from blue to red: {lam:?} nm");
        let mut w = vec![[0.0; 3]; nu.len()];
        for l in text.lines().filter(|l| !l.trim().is_empty()) {
            let v: Vec<f64> = l.split(',').map(|x| x.trim().parse().map_err(|e| format!("{l}: {e}"))).collect::<Result<_, _>>()?;
            // I_lambda dlambda = I_nu c/lambda^2 dlambda in erg s^-1 cm^-2 sr^-1
            // = 1e-3 W m^-2 sr^-1, rows 1 nm apart.
            let cm = v[0] * 1e-7;
            let k = cgs::C / (cm * cm) * 1e-7 * 1e-3 * K_CD;
            let j = lam.partition_point(|x| *x <= v[0]);
            let (a, b, t) = if j == 0 {
                (0, 0, 0.0)
            } else if j == lam.len() {
                (j - 1, j - 1, 0.0)
            } else {
                (j - 1, j, (v[0] - lam[j - 1]) / (lam[j] - lam[j - 1]))
            };
            for c in 0..3 {
                w[a][c] += (1.0 - t) * k * v[c + 1];
                w[b][c] += t * k * v[c + 1];
            }
        }
        // colour.srgb-primaries-chromaticity, colour.srgb-d65-white-chromaticity
        let xyz = |x: f64, y: f64| [x / y, 1.0, (1.0 - x - y) / y];
        let p = [xyz(0.64, 0.33), xyz(0.30, 0.60), xyz(0.15, 0.06)];
        let white = xyz(0.3127, 0.3290);
        let a: [[f64; 3]; 3] = std::array::from_fn(|i| std::array::from_fn(|j| p[j][i]));
        let inv = inverse(a);
        let s: [f64; 3] = std::array::from_fn(|i| (0..3).map(|j| inv[i][j] * white[j]).sum());
        Ok(Observer { w, m: inverse(std::array::from_fn(|i| std::array::from_fn(|j| a[i][j] * s[j]))) })
    }
    pub fn xyz(&self, i_nu: &[f32]) -> [f64; 3] {
        std::array::from_fn(|c| self.w.iter().zip(i_nu).map(|(w, i)| w[c] * *i as f64).sum())
    }
    /// Write a PNG in which `white_cd_m2` maps to display white. Pixels above
    /// it keep their hue: all channels are divided by the largest.
    pub fn png(&self, f: &Frame, white_cd_m2: f64, path: &Path) -> Result<f64, String> {
        let nb = f.nu.len();
        let rgb: Vec<([u8; 3], bool)> = f
            .i
            .par_chunks(nb)
            .map(|p| {
                let x = self.xyz(p);
                let mut c: [f64; 3] = std::array::from_fn(|i| (0..3).map(|j| self.m[i][j] * x[j]).sum::<f64>() / white_cd_m2);
                let top = c[0].max(c[1]).max(c[2]);
                if top > 1.0 {
                    c = c.map(|v| v / top);
                }
                // colour.srgb-transfer-linear, colour.srgb-transfer-power
                (c.map(|v| { let v = v.max(0.0); ((if v <= 0.00304 { 12.92 * v } else { 1.055 * v.powf(1.0 / 2.4) - 0.055 }) * 255.0).round() as u8 }), top > 1.0)
            })
            .collect();
        let clipped = rgb.iter().filter(|p| p.1).count() as f64 / rgb.len() as f64;
        let w = std::io::BufWriter::new(std::fs::File::create(path).map_err(|e| format!("{}: {e}", path.display()))?);
        let mut e = png::Encoder::new(w, f.width as u32, f.height as u32);
        e.set_color(png::ColorType::Rgb);
        e.set_depth(png::BitDepth::Eight);
        e.set_source_srgb(png::SrgbRenderingIntent::AbsoluteColorimetric);
        let mut w = e.write_header().map_err(|e| e.to_string())?;
        w.write_image_data(&rgb.iter().flat_map(|p| p.0).collect::<Vec<u8>>()).map_err(|e| e.to_string())?;
        Ok(clipped)
    }
}
