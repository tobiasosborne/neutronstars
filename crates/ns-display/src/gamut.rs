//! RGB colour spaces, derived from the chromaticities of their primaries.

/// Three primaries and a white, CIE 1931 `(x, y)`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Primaries {
    pub red: [f64; 2],
    pub green: [f64; 2],
    pub blue: [f64; 2],
    pub white: [f64; 2],
}

/// sRGB (`colour.srgb-primaries-chromaticity`, `colour.srgb-d65-white-chromaticity`).
pub const SRGB: Primaries =
    Primaries { red: [0.64, 0.33], green: [0.30, 0.60], blue: [0.15, 0.06], white: [0.3127, 0.3290] };

/// BT.2020 (`colour.bt2020-primaries`), the container of HDR10.
pub const BT2020: Primaries =
    Primaries { red: [0.708, 0.292], green: [0.170, 0.797], blue: [0.131, 0.046], white: [0.3127, 0.3290] };

pub type Matrix = [[f64; 3]; 3];

pub fn apply(m: &Matrix, v: [f64; 3]) -> [f64; 3] {
    std::array::from_fn(|i| m[i][0] * v[0] + m[i][1] * v[1] + m[i][2] * v[2])
}

/// Inverse by cofactors. Raises on a singular matrix.
pub fn invert(m: &Matrix) -> Matrix {
    let c = |i: usize, j: usize| {
        let (a, b, c, d) = ((i + 1) % 3, (i + 2) % 3, (j + 1) % 3, (j + 2) % 3);
        m[a][c] * m[b][d] - m[a][d] * m[b][c]
    };
    let det = m[0][0] * c(0, 0) + m[0][1] * c(0, 1) + m[0][2] * c(0, 2);
    let size: f64 = m.iter().flatten().map(|v| v.abs()).fold(0.0, f64::max);
    assert!(det.abs() > 1e-12 * size.powi(3), "singular colour matrix {m:?}");
    std::array::from_fn(|i| std::array::from_fn(|j| c(j, i) / det))
}

impl Primaries {
    /// Linear RGB to XYZ (`colour.rgb-from-primaries`): columns proportional to the primaries' XYZ, scaled so that
    /// `R = G = B = 1` is the white with `Y = 1`. With RGB in cd m^-2, grey of level `L` has
    /// luminance `L`.
    pub fn to_xyz(&self) -> Matrix {
        let col = |p: [f64; 2]| [p[0] / p[1], 1.0, (1.0 - p[0] - p[1]) / p[1]];
        let (r, g, b, w) = (col(self.red), col(self.green), col(self.blue), col(self.white));
        let m: Matrix = std::array::from_fn(|i| [r[i], g[i], b[i]]);
        let s = apply(&invert(&m), w);
        std::array::from_fn(|i| std::array::from_fn(|j| m[i][j] * s[j]))
    }

    pub fn from_xyz(&self) -> Matrix {
        invert(&self.to_xyz())
    }

    /// Luminance of linear RGB: the middle row of [`Primaries::to_xyz`].
    pub fn luma(&self) -> [f64; 3] {
        self.to_xyz()[1]
    }
}
