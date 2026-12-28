//! Diffraction and scattered light over the whole frame, with a certified error.
//!
//! Every pixel of the frame sends light to every other pixel through the point-spread
//! function of [`crate::psf`]. The operator that is applied is the pyramid of
//! [`crate::pyramid`]; its elements are compared with the exact kernel one by one.
//! Because every element is right to a relative error `e`, and light is not
//! negative, every output pixel is right to the same relative error, whatever the contrast.
//!
//! What the model leaves out: light from outside the frame, reflections between
//! lens surfaces (ghosts), and the change of the pattern across a wide field.

use rayon::prelude::*;

use crate::camera::Camera;
use crate::design::{Rng, Weights, design, fit_u};
use crate::engine::{Engine, LevelWeights, Workspace};
use crate::error::{Result, domain};
use crate::frame::{SpectralFrame, XyzFrame, check_plane};
use crate::kernel::Kernel;
use crate::observer::planck_over_t;
use crate::projector::{Projector, T_MIN};
use crate::pyramid::{Shape, factors, trace};

/// The shape that won the scan in `examples/glare_scan.rs`.
pub fn standard_shape(width: usize, height: usize) -> Shape {
    let reach = (width as f64).hypot(height as f64);
    // The coarsest cell is at least half the diagonal.
    let levels = (reach.log2().ceil() as usize).max(3);
    Shape { fine: vec![1.6], coarse: vec![0.8, 1.1, 1.5], radius: 6, levels, near: 3 }
}

/// Error bound of the operator, relative, for every pixel and component.
#[derive(Clone, Copy, Debug)]
pub struct Certificate {
    /// Largest error of any element looked at, colour projection included.
    pub sampled: f64,
    /// How many elements were looked at (each for 3 components and 5 spectra).
    pub elements: u64,
    /// Bound on what happens between samples of distance, phase and temperature.
    pub between: f64,
    /// Bound on the f32 arithmetic.
    pub rounding: f64,
}

impl Certificate {
    pub fn total(&self) -> f64 {
        self.sampled + self.between + self.rounding
    }
}

pub struct Glare {
    camera: Camera,
    projector: Projector,
    shape: Shape,
    gauss: Vec<(usize, Vec<f64>)>,
    /// The weights the f32 code uses, widened back to f64.
    weights: Weights,
    engine: Engine,
    size: (usize, usize),
}

impl Glare {
    /// Finds the weights for this camera and frame size. Takes seconds; do it once per shot.
    pub fn build(cam: &Camera, proj: &Projector, width: usize, height: usize) -> Result<Self> {
        Self::with_shape(cam, proj, width, height, standard_shape(width, height))
    }

    pub fn with_shape(cam: &Camera, proj: &Projector, width: usize, height: usize, shape: Shape) -> Result<Self> {
        cam.check()?;
        if width < 16 || height < 16 {
            return domain(format!("glare needs a frame of at least 16 x 16, got {width} x {height}"));
        }
        if shape.near > shape.radius {
            return domain(format!("near stencil {} wider than the Gaussians {}", shape.near, shape.radius));
        }
        let reach = (width as f64).hypot(height as f64);
        let mut weights = design(cam, proj, &shape, reach, 2500, 35);
        let mut gauss = shape.gaussians();
        let round = |v: &mut f64| *v = *v as f32 as f64;
        for c in 0..3 {
            weights.gauss[c].iter_mut().for_each(round);
            weights.near[c].iter_mut().for_each(round);
        }
        gauss.iter_mut().for_each(|(_, t)| t.iter_mut().for_each(round));
        let planes = weights.planes;
        let narrow = |v: &[f64]| v.iter().map(|v| *v as f32).collect::<Vec<f32>>();
        let mut first = 0;
        let levels = (0..shape.levels)
            .map(|l| {
                let n = gauss.iter().filter(|g| g.0 == l).count();
                let range = first * planes..(first + n) * planes;
                let taps = gauss[first..first + n].iter().map(|g| narrow(&g.1)).collect();
                first += n;
                LevelWeights {
                    taps,
                    gauss: std::array::from_fn(|c| narrow(&weights.gauss[c][range.clone()])),
                    near: std::array::from_fn(|c| if l == 0 { narrow(&weights.near[c]) } else { vec![] }),
                }
            })
            .collect();
        let engine = Engine::new(&shape, planes, levels);
        Ok(Glare { camera: cam.clone(), projector: proj.clone(), shape, gauss, weights, engine, size: (width, height) })
    }

    pub fn camera(&self) -> &Camera {
        &self.camera
    }
    pub fn shape(&self) -> &Shape {
        &self.shape
    }
    pub fn fit_residual(&self) -> [f64; 3] {
        self.weights.fit_residual
    }

    pub fn workspace(&self) -> Workspace {
        self.engine.workspace(self.size.0, self.size.1)
    }

    /// The image on the sensor, as absolute XYZ of the scene luminance that would give it.
    pub fn apply(&self, frame: &SpectralFrame) -> Result<XyzFrame> {
        let mut out = XyzFrame::new(self.size.0, self.size.1);
        self.apply_into(frame, &mut self.workspace(), &mut out)?;
        Ok(out)
    }

    /// As [`Glare::apply`], with buffers that survive from frame to frame.
    pub fn apply_into(&self, frame: &SpectralFrame, ws: &mut Workspace, out: &mut XyzFrame) -> Result<()> {
        if (frame.width(), frame.height()) != self.size || (out.width, out.height) != self.size {
            return domain(format!(
                "glare built for {:?}, frame is {} x {}, output {} x {}",
                self.size, frame.width(), frame.height(), out.width, out.height
            ));
        }
        if frame.nu() != self.projector.nodes_hz() {
            return domain(format!("frame planes at {:?} Hz, projector nodes at {:?} Hz", frame.nu(), self.projector.nodes_hz()));
        }
        let w = self.size.0;
        for (p, plane) in frame.planes().iter().enumerate() {
            let band = 64 * w;
            plane.par_chunks(band).enumerate().try_for_each(|(i, rows)| {
                check_plane(rows, w, &format!("I_nu, plane {p}, rows from {}", i * 64))
            })?;
        }
        let input: Vec<&[f32]> = frame.planes().iter().map(|p| p.as_slice()).collect();
        let [x, y, z] = &mut out.planes;
        self.engine.apply(&input, ws, [x, y, z]);
        Ok(())
    }

    /// Element of the operator, times the planes: `XYZ` at `(x + dx, y + dy)` per unit `I_nu` at
    /// `(x, y)`, for each plane. This is what [`Glare::apply`] computes, in f64.
    pub fn element(&self, x: i64, y: i64, dx: i64, dy: i64) -> [Vec<f64>; 3] {
        let n = self.gauss.len();
        let l = self.shape.levels;
        let (mut fx, mut fy) = (vec![0.0; n], vec![0.0; n]);
        factors(&self.gauss, &trace(x + dx, l), &trace(x, l), &mut fx);
        factors(&self.gauss, &trace(y + dy, l), &trace(y, l), &mut fy);
        let planes = self.weights.planes;
        let (a, b) = (dx.unsigned_abs() as usize, dy.unsigned_abs() as usize);
        let near = self.shape.orbits().iter().position(|o| *o == (a.max(b), a.min(b)));
        std::array::from_fn(|c| {
            (0..planes)
                .map(|p| {
                    let far: f64 = (0..n).map(|g| self.weights.gauss[c][g * planes + p] * fx[g] * fy[g]).sum();
                    far + near.map_or(0.0, |k| self.weights.near[c][k * planes + p])
                })
                .collect()
        })
    }

    /// Compares elements of the operator with the exact kernel.
    ///
    /// Up to 63 pixels: every offset, at all 64 x 64 positions of the source on the
    /// pyramid's grids. Beyond, an octave of distance looks like the one before it with
    /// cells twice as large, so offsets and positions are taken at twice the stride.
    pub fn certify(&self) -> Certificate {
        let u: Vec<f64> = [0.0, 0.31, 0.62, 0.85, 1.0].iter().map(|f| f / T_MIN).collect();
        let kernel = Kernel::new(&self.camera, self.projector.observer(), &u);
        let spectra = self.spectra(&u);
        let reach = (self.size.0 as f64).hypot(self.size.1 as f64);
        let mut out = Certificate { sampled: 0.0, elements: 0, between: 0.0, rounding: 0.0 };
        let mut amplification = 0.0f64;
        let mut stride = 1i64;
        let mut lo = 0.0f64;
        while lo < reach {
            let hi = 64.0 * stride as f64;
            let mut offsets = Vec::new();
            for i in 0..=64 {
                for j in 0..=i {
                    let (dx, dy) = (i * stride, j * stride);
                    let r = (dx as f64).hypot(dy as f64);
                    if r >= lo && r < hi && r <= reach && dx < self.size.0 as i64 && dy < self.size.1 as i64 {
                        offsets.push((dx, dy));
                    }
                }
            }
            let (e, a) = self.scan(&offsets, stride, &kernel, &spectra);
            out.sampled = out.sampled.max(e);
            amplification = amplification.max(a);
            out.elements += offsets.len() as u64 * 4096;
            lo = hi;
            stride *= 2;
        }
        out.between = self.between(reach);
        // Longest chain of roundings: down and up through all levels, one pair of blurs,
        // the mixing and the sums over Gaussians and levels.
        let chain = self.shape.levels * (12 + 10) + 2 * (2 * self.shape.radius + 1) + 4 + 4 * self.shape.orbits().len();
        out.rounding = chain as f64 * f64::from(f32::EPSILON) * 0.5 * amplification;
        out
    }

    /// (node intensities, XYZ) of blackbodies over T.
    fn spectra(&self, u: &[f64]) -> Vec<(Vec<f64>, [f64; 3])> {
        u.iter()
            .map(|&u| {
                let i = self.projector.nodes_hz().iter().map(|&n| planck_over_t(n, u)).collect();
                (i, self.projector.observer().xyz(|n| planck_over_t(n, u)))
            })
            .collect()
    }

    /// Largest error over the offsets at 64 x 64 source positions, and the largest ratio of
    /// the sum of absolute terms to the sum.
    fn scan(&self, offsets: &[(i64, i64)], stride: i64, kernel: &Kernel, spectra: &[(Vec<f64>, [f64; 3])]) -> (f64, f64) {
        let (n, levels, planes) = (self.gauss.len(), self.shape.levels, self.weights.planes);
        let max = offsets.iter().map(|o| o.0 / stride).max().unwrap_or(0) as usize;
        // A position with set bits above the scanned ones, so that no level sits on an edge.
        let phase = |i: usize| 0x2A5i64 * 64 * stride + i as i64 * stride + (stride > 1) as i64 * (i as i64 % stride);
        // One-dimensional factors: [offset][position][gaussian].
        let table: Vec<Vec<f64>> = (0..=max)
            .into_par_iter()
            .map(|d| {
                let mut t = vec![0.0; 64 * n];
                for (i, t) in t.chunks_exact_mut(n).enumerate() {
                    let x = phase(i);
                    factors(&self.gauss, &trace(x + d as i64 * stride, levels), &trace(x, levels), t);
                }
                t
            })
            .collect();
        // Weights contracted with the spectra: [component * spectra + j][gaussian].
        let k = 3 * spectra.len();
        let contract = |w: &[f64], c: usize, j: usize, g: usize| -> f64 {
            let (i, xyz) = &spectra[j];
            (0..planes).map(|p| w[g * planes + p] * i[p]).sum::<f64>() / xyz[c]
        };
        let far: Vec<f64> = (0..n)
            .flat_map(|g| (0..k).map(move |m| (g, m)))
            .map(|(g, m)| contract(&self.weights.gauss[m % 3], m % 3, m / 3, g))
            .collect();
        let orbits = self.shape.orbits();
        offsets
            .par_iter()
            .map(|&(dx, dy)| {
                let truth = kernel.at(dx, dy);
                let near: Vec<f64> = match orbits.iter().position(|o| (o.0 as i64, o.1 as i64) == (dx, dy)) {
                    Some(o) => (0..k).map(|m| contract(&self.weights.near[m % 3], m % 3, m / 3, o)).collect(),
                    None => vec![0.0; k],
                };
                let (fx, fy) = (&table[(dx / stride) as usize], &table[(dy / stride) as usize]);
                // Only Gaussians that reach this far.
                let live: Vec<usize> =
                    (0..n).filter(|g| (0..64).any(|i| fx[i * n + g] != 0.0) && (0..64).any(|i| fy[i * n + g] != 0.0)).collect();
                let mut worst = 0.0f64;
                let mut amp = 0.0f64;
                let mut row = vec![0.0; live.len() * k];
                for a in 0..64 {
                    for (r, &g) in row.chunks_exact_mut(k).zip(&live) {
                        for m in 0..k {
                            r[m] = far[g * k + m] * fx[a * n + g] / truth[m];
                        }
                    }
                    for b in 0..64 {
                        let mut s = [0.0f64; 32];
                        let s = &mut s[..k];
                        for m in 0..k {
                            s[m] = near[m] / truth[m] - 1.0;
                        }
                        for (r, &g) in row.chunks_exact(k).zip(&live) {
                            let f = fy[b * n + g];
                            for m in 0..k {
                                s[m] += r[m] * f;
                            }
                        }
                        for v in s.iter() {
                            worst = worst.max(v.abs());
                        }
                    }
                    if a % 16 == 0 {
                        for m in 0..k {
                            let t: f64 = row.chunks_exact(k).zip(&live).map(|(r, &g)| (r[m] * fy[(a + 5) % 64 * n + g]).abs()).sum();
                            amp = amp.max(t + (near[m] / truth[m]).abs());
                        }
                    }
                }
                (worst, amp)
            })
            .reduce(|| (0.0, 0.0), |a, b| (a.0.max(b.0), a.1.max(b.1)))
    }

    /// Largest departure from a straight line between neighbouring samples, summed over
    /// the four coordinates of an element and the temperature, on a random sample.
    fn between(&self, reach: f64) -> f64 {
        let mut rng = Rng(77);
        let u: Vec<f64> = (0..41).map(|i| i as f64 / 40.0 / T_MIN).collect();
        let kernel = Kernel::new(&self.camera, self.projector.observer(), &u);
        let spectra = self.spectra(&u);
        let error = |p: [i64; 4]| -> Vec<f64> {
            let e = self.element(p[0], p[1], p[2], p[3]);
            let t = kernel.at(p[2], p[3]);
            (0..3 * u.len())
                .map(|m| {
                    let (i, xyz) = &spectra[m / 3];
                    e[m % 3].iter().zip(i).map(|(e, i)| e * i).sum::<f64>() / xyz[m % 3] / t[m] - 1.0
                })
                .collect()
        };
        let points: Vec<[i64; 4]> = (0..400)
            .map(|_| {
                let r = 64.0 * (0.98 * reach / 64.0).max(1.0).powf(rng.unit());
                let phi = rng.unit() * std::f64::consts::FRAC_PI_4;
                let q = 1i64 << 20;
                let p = |r: &mut Rng| q + (r.next_u64() % 4096) as i64;
                [p(&mut rng), p(&mut rng), (r * phi.cos()) as i64, (r * phi.sin()) as i64]
            })
            .collect();
        points
            .par_iter()
            .map(|&p| {
                let r = (p[2] as f64).hypot(p[3] as f64);
                let stride = 1i64 << ((r / 32.0).log2().floor().max(0.0) as u32);
                let mid = error(p);
                // Temperatures of the scan are 6 to 12 steps of this grid apart.
                let bend = |e: &[f64], h: usize| {
                    (3 * h..e.len() - 3 * h).map(|m| (e[m] - 0.5 * (e[m - 3 * h] + e[m + 3 * h])).abs()).fold(0.0, f64::max)
                };
                let mut sum = bend(&mid, 6);
                if stride > 1 {
                    for axis in 0..4 {
                        let shift = |s: i64| {
                            let mut q = p;
                            q[axis] += s * stride / 2;
                            error(q)
                        };
                        let (a, b) = (shift(1), shift(-1));
                        sum += mid.iter().zip(a.iter().zip(&b)).map(|(m, (a, b))| (m - 0.5 * (a + b)).abs()).fold(0.0, f64::max);
                    }
                }
                sum
            })
            .reduce(|| 0.0, f64::max)
    }

    /// The exact answer by direct summation, for tests: `sources` are `(x, y, node intensities)` of blackbodies
    /// `amplitude * B_nu(1/u)/T`.
    pub fn exact(&self, sources: &[(i64, i64, f64, f64)], at: (i64, i64)) -> [f64; 3] {
        let mut out = [0.0; 3];
        for &(x, y, amplitude, u) in sources {
            let k = Kernel::new(&self.camera, self.projector.observer(), &[u]).at((at.0 - x).abs(), (at.1 - y).abs());
            let xyz = self.projector.observer().xyz(|n| planck_over_t(n, u));
            for c in 0..3 {
                out[c] += amplitude * xyz[c] * k[c];
            }
        }
        out
    }

    /// Temperatures the weights were fitted at.
    pub fn fitted_u() -> Vec<f64> {
        fit_u()
    }
}
