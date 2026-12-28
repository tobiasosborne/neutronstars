//! Hipparcos rows and their translation to the Gaia photometric system.

use std::collections::HashMap;
use std::path::Path;

/// Numeric CSV as the ESA TAP service writes it: header, commas, empty = null.
pub struct Csv {
    names: Vec<String>,
    rows: Vec<Vec<String>>,
}
impl Csv {
    pub fn read(p: &Path) -> Result<Self, String> {
        let t = std::fs::read_to_string(p).map_err(|e| format!("{}: {e}", p.display()))?;
        let mut l = t.lines();
        let names: Vec<String> = l.next().ok_or("empty file")?.split(',').map(str::to_string).collect();
        let rows: Vec<Vec<String>> = l.map(|r| r.split(',').map(str::to_string).collect()).collect();
        if let Some(b) = rows.iter().find(|r| r.len() != names.len()) {
            return Err(format!("{}: row with {} of {} fields: {b:?}", p.display(), b.len(), names.len()));
        }
        Ok(Self { names, rows })
    }
    pub fn iter<'a>(&'a self, cols: &'a [&str]) -> impl Iterator<Item = Vec<Option<f64>>> + 'a {
        let ix: Vec<usize> = cols.iter().map(|c| self.names.iter().position(|n| n == c).unwrap_or_else(|| panic!("no column {c} in {:?}", self.names))).collect();
        self.rows.iter().map(move |r| {
            ix.iter().map(|i| if r[*i].is_empty() { None } else { Some(r[*i].parse().unwrap_or_else(|e| panic!("{:?}: {e}", r[*i]))) }).collect()
        })
    }
}

/// One star of the new reduction (epoch J1991.25, ICRS; mas, mas/yr).
#[derive(Clone, Copy, Debug)]
pub struct Hip {
    pub hip: u32,
    pub ra: f64,
    pub dec: f64,
    pub plx: f64,
    pub e_plx: f64,
    pub pmra: f64,
    pub pmdec: f64,
    pub hp: f64,
    pub v_i: Option<f64>,
}

pub fn load(tier0: &Path) -> Result<Vec<Hip>, String> {
    let mut out = vec![];
    for k in 0..3 {
        let c = Csv::read(&tier0.join(format!("hip2_{k}.csv")))?;
        for r in c.iter(&["hip", "ra_rad", "de_rad", "plx", "e_plx", "pm_ra", "pm_de", "hp_mag", "v_i"]) {
            let need = |i: usize| r[i].ok_or(format!("hip2 row {r:?} lacks field {i}"));
            out.push(Hip { hip: need(0)? as u32, ra: need(1)?, dec: need(2)?, plx: need(3)?, e_plx: need(4)?, pmra: need(5)?, pmdec: need(6)?, hp: need(7)?, v_i: r[8] });
        }
    }
    Ok(out)
}

/// hip -> Gaia DR3 source_id from the archive cross-match. Ids need all 64 bits,
/// so they are parsed as integers.
pub fn load_xmatch(tier0: &Path) -> Result<HashMap<u32, u64>, String> {
    let mut m = HashMap::new();
    for k in 0..3 {
        let p = tier0.join(format!("hipx_{k}.csv"));
        let t = std::fs::read_to_string(&p).map_err(|e| format!("{}: {e}", p.display()))?;
        for l in t.lines().skip(1) {
            let mut f = l.split(',');
            let (h, s) = (f.next().unwrap_or(""), f.next().unwrap_or(""));
            m.insert(h.parse().map_err(|e| format!("{l}: {e}"))?, s.parse().map_err(|e| format!("{l}: {e}"))?);
        }
    }
    Ok(m)
}

/// Median transformation (Hp, V-I) -> (G, BP-RP, BP-G), measured on stars both
/// satellites observed.
pub struct ToGaia {
    v_i: Vec<f64>,
    y: [Vec<f64>; 3], // G-Hp, BP-RP, BP-G
    /// robust scatter (1.4826 MAD) of each around the relation
    pub scatter: [f64; 3],
    pub n: usize,
}

fn median(v: &mut [f64]) -> f64 {
    let m = v.len() / 2;
    *v.select_nth_unstable_by(m, f64::total_cmp).1
}

impl ToGaia {
    /// Rows: (V-I, G-Hp, BP-RP, BP-G).
    pub fn measure(rows: &[[f64; 4]]) -> Self {
        let (mut v_i, mut y) = (vec![], [vec![], vec![], vec![]]);
        let mut sorted = rows.to_vec();
        sorted.sort_by(|a, b| a[0].total_cmp(&b[0]));
        // Equal-count bins of 150 stars: fine where stars are many, wide at the red end.
        for ch in sorted.chunks(150).filter(|c| c.len() >= 40) {
            let x = median(&mut ch.iter().map(|r| r[0]).collect::<Vec<_>>());
            if v_i.last().is_some_and(|l| x - l < 0.01) {
                continue;
            }
            v_i.push(x);
            for k in 0..3 {
                y[k].push(median(&mut ch.iter().map(|r| r[k + 1]).collect::<Vec<_>>()));
            }
        }
        assert!(v_i.len() > 20, "Hipparcos-Gaia relation has {} bins", v_i.len());
        let mut t = Self { v_i, y, scatter: [0.0; 3], n: rows.len() };
        for k in 0..3 {
            t.scatter[k] = 1.4826 * median(&mut rows.iter().map(|r| (r[k + 1] - t.eval(r[0])[k]).abs()).collect::<Vec<_>>());
        }
        t
    }
    pub fn range(&self) -> (f64, f64) {
        (self.v_i[0], self.v_i[self.v_i.len() - 1])
    }
    /// (G-Hp, BP-RP, BP-G); linear, continued with the end slopes.
    pub fn eval(&self, v_i: f64) -> [f64; 3] {
        let i = self.v_i.partition_point(|v| *v <= v_i).clamp(1, self.v_i.len() - 1) - 1;
        let f = (v_i - self.v_i[i]) / (self.v_i[i + 1] - self.v_i[i]);
        std::array::from_fn(|k| self.y[k][i] + (self.y[k][i + 1] - self.y[k][i]) * f)
    }
}

/// Level-12 pixels touched by a circle of radius `r` (rad, a few arcsec) around `u`.
pub fn pixels_around(u: crate::vec3::V3, r: f64) -> impl Iterator<Item = u64> {
    use crate::vec3::*;
    // any tangent pair will do
    let a = if u[2].abs() < 0.9 { [0.0, 0.0, 1.0] } else { [1.0, 0.0, 0.0] };
    let e1 = unit(cross(a, u));
    let e2 = cross(u, e1);
    (0..9).map(move |k| {
        let d = add(scale(e1, ((k % 3) as f64 - 1.0) * r), scale(e2, ((k / 3) as f64 - 1.0) * r));
        crate::healpix::vec2pix(12, unit(add(u, d)))
    })
}
