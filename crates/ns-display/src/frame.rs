//! Frames of physical quantities. No frame here has a display in it.

use crate::error::{DisplayError, Result, domain};

/// Specific intensity at `P` frequencies, erg s^-1 cm^-2 Hz^-1 sr^-1, one plane per frequency.
#[derive(Clone, Debug)]
pub struct SpectralFrame {
    width: usize,
    height: usize,
    nu: Vec<f64>,
    planes: Vec<Vec<f32>>,
}

impl SpectralFrame {
    pub fn new(width: usize, height: usize, nu: &[f64]) -> Result<Self> {
        if width == 0 || height == 0 || nu.is_empty() {
            return domain(format!("empty frame {width} x {height} x {}", nu.len()));
        }
        Ok(SpectralFrame { width, height, nu: nu.to_vec(), planes: vec![vec![0.0; width * height]; nu.len()] })
    }

    /// From samples ordered `[(y * width + x) * planes + plane]`, the layout of `ns-render`.
    pub fn from_interleaved(width: usize, height: usize, nu: &[f64], i: &[f32]) -> Result<Self> {
        let p = nu.len();
        if i.len() != width * height * p {
            return domain(format!("{} samples for a frame of {width} x {height} x {p}", i.len()));
        }
        let mut f = Self::new(width, height, nu)?;
        for (k, plane) in f.planes.iter_mut().enumerate() {
            for (v, s) in plane.iter_mut().zip(i[k..].iter().step_by(p)) {
                *v = *s;
            }
        }
        Ok(f)
    }

    pub fn width(&self) -> usize {
        self.width
    }
    pub fn height(&self) -> usize {
        self.height
    }
    pub fn nu(&self) -> &[f64] {
        &self.nu
    }
    pub fn plane(&self, p: usize) -> &[f32] {
        &self.planes[p]
    }
    pub fn plane_mut(&mut self, p: usize) -> &mut [f32] {
        &mut self.planes[p]
    }
    pub fn planes(&self) -> &[Vec<f32>] {
        &self.planes
    }
    pub(crate) fn planes_mut(&mut self) -> &mut [Vec<f32>] {
        &mut self.planes
    }

    /// Adds an unresolved source of flux density `f_nu` (erg s^-1 cm^-2 Hz^-1, one value per
    /// plane) at `(x, y)`; pixel centres lie at integers + 1/2, `omega_px` is the pixel's
    /// solid angle in sr. The flux is shared bilinearly by the four nearest pixels, which keeps the total
    /// and the centroid. Shares that fall off the frame are lost: that light misses the sensor.
    pub fn deposit_point(&mut self, x: f64, y: f64, f_nu: &[f64], omega_px: f64) -> Result<()> {
        if f_nu.len() != self.nu.len() {
            return domain(format!("{} flux values for {} planes", f_nu.len(), self.nu.len()));
        }
        if !(x.is_finite() && y.is_finite() && omega_px > 0.0 && omega_px.is_finite()) {
            return domain(format!("point source at ({x}, {y}) with pixel solid angle {omega_px}"));
        }
        if let Some(f) = f_nu.iter().find(|f| !(f.is_finite() && **f >= 0.0)) {
            return domain(format!("point source at ({x}, {y}) has flux density {f:e}"));
        }
        let (gx, gy) = (x - 0.5, y - 0.5);
        let (ix, iy) = (gx.floor(), gy.floor());
        for (dx, wx) in [(0.0, 1.0 - (gx - ix)), (1.0, gx - ix)] {
            for (dy, wy) in [(0.0, 1.0 - (gy - iy)), (1.0, gy - iy)] {
                let (px, py) = (ix + dx, iy + dy);
                let w = wx * wy;
                if w > 0.0 && px >= 0.0 && py >= 0.0 && px < self.width as f64 && py < self.height as f64 {
                    let i = py as usize * self.width + px as usize;
                    for (plane, f) in self.planes.iter_mut().zip(f_nu) {
                        plane[i] += (w * f / omega_px) as f32;
                    }
                }
            }
        }
        Ok(())
    }
}

/// Polarised part of a frame: same planes and units as [`SpectralFrame`].
///
/// `Q > 0` means the electric vector lies along the frame's `+y` (up) axis; the position
/// angle grows counter-clockwise on the screen.
#[derive(Clone, Debug)]
pub struct StokesFrame {
    pub q: SpectralFrame,
    pub u: SpectralFrame,
    pub v: SpectralFrame,
}

/// Absolute CIE 1931 XYZ, `Y` in cd m^-2.
#[derive(Clone, Debug, PartialEq)]
pub struct XyzFrame {
    pub width: usize,
    pub height: usize,
    /// `X`, `Y`, `Z`, row 0 at the top.
    pub planes: [Vec<f32>; 3],
}

impl XyzFrame {
    pub fn new(width: usize, height: usize) -> Self {
        XyzFrame { width, height, planes: std::array::from_fn(|_| vec![0.0; width * height]) }
    }

    pub fn at(&self, x: usize, y: usize) -> [f32; 3] {
        let i = y * self.width + x;
        std::array::from_fn(|c| self.planes[c][i])
    }

    /// Refuses NaN, infinity and negative values, naming the pixel.
    pub fn check(&self) -> Result<()> {
        for (c, plane) in self.planes.iter().enumerate() {
            if plane.len() != self.width * self.height {
                return domain(format!("plane {c} has {} samples for {} x {}", plane.len(), self.width, self.height));
            }
            check_plane(plane, self.width, ["X", "Y", "Z"][c])?;
        }
        Ok(())
    }
}

/// `Err` names the first value that is not finite and >= 0.
pub(crate) fn check_plane(plane: &[f32], width: usize, name: &str) -> Result<()> {
    for (y, row) in plane.chunks(width).enumerate() {
        let bad = row.iter().fold(false, |b, v| b | !(*v >= 0.0) | !(*v <= f32::MAX));
        if bad {
            let x = row.iter().position(|v| !(*v >= 0.0 && *v <= f32::MAX)).unwrap();
            return Err(DisplayError::Domain(format!("{name} at pixel ({x}, {y}) is {:e}", row[x])));
        }
    }
    Ok(())
}
