//! The pyramid operator in f32, row by row.
//!
//! Same numbers as `pyramid`, arranged so that every inner loop runs over consecutive
//! memory. Light outside the frame is absent, so all grids are padded with zeros.

use rayon::prelude::*;

use crate::pyramid::{Shape, TAPS, coarse_range};
use crate::simd::Simd;

/// A stack of planes on one level. `x0, y0` is the cell index of the first sample.
#[derive(Default, Debug)]
pub struct Level {
    pub x0: i64,
    pub y0: i64,
    pub w: usize,
    pub h: usize,
    pub planes: Vec<Vec<f32>>,
}

impl Level {
    fn new(x0: i64, y0: i64, w: usize, h: usize, planes: usize) -> Self {
        Level { x0, y0, w, h, planes: vec![vec![0.0; w * h]; planes] }
    }
}

/// Weights of one level in f32. `gauss[c][g * planes + p]`, `near[c][orbit * planes + p]`.
#[derive(Clone, Debug)]
pub struct LevelWeights {
    pub taps: Vec<Vec<f32>>,
    pub gauss: [Vec<f32>; 3],
    pub near: [Vec<f32>; 3],
}

pub struct Engine {
    planes: usize,
    radius: usize,
    near: usize,
    weights: Vec<LevelWeights>,
    /// AVX2 and FMA are there.
    wide: bool,
}

fn has_wide() -> bool {
    #[cfg(target_arch = "x86_64")]
    {
        is_x86_feature_detected!("avx2") && is_x86_feature_detected!("fma")
    }
    #[cfg(not(target_arch = "x86_64"))]
    {
        false
    }
}

/// Buffers of one frame size, reused from frame to frame.
pub struct Workspace {
    down: Vec<Level>,
    up: Vec<Level>,
    size: (usize, usize),
}

const TILE: usize = 960;
/// Rows that several small loops leave for one task.
const MIN_BAND: usize = 24;

impl Engine {
    pub fn new(shape: &Shape, planes: usize, weights: Vec<LevelWeights>) -> Self {
        assert_eq!(weights.len(), shape.levels);
        Engine { planes, radius: shape.radius, near: shape.near, weights, wide: has_wide() }
    }

    pub fn workspace(&self, w: usize, h: usize) -> Workspace {
        let (mut down, mut up) = (Vec::new(), Vec::new());
        let (mut x, mut y) = ((0, w as i64), (0, h as i64));
        for _ in 1..self.weights.len() {
            x = coarse_range(x.0, x.1);
            y = coarse_range(y.0, y.1);
            let (cw, ch) = ((x.1 - x.0) as usize, (y.1 - y.0) as usize);
            down.push(Level::new(x.0, y.0, cw, ch, self.planes));
            up.push(Level::new(x.0, y.0, cw, ch, 3));
        }
        Workspace { down, up, size: (w, h) }
    }

    /// `out[c]` = operator applied to `input` (one slice per spectral plane).
    pub fn apply(&self, input: &[&[f32]], ws: &mut Workspace, out: [&mut [f32]; 3]) {
        let (w, h) = ws.size;
        assert_eq!(input.len(), self.planes);
        assert!(input.iter().all(|p| p.len() == w * h) && out.iter().all(|p| p.len() == w * h));
        let n = ws.down.len();
        for l in 0..n {
            let (fine, coarse) = ws.down.split_at_mut(l);
            let (geo, src): ((i64, i64, usize, usize), Vec<&[f32]>) = match fine.last() {
                None => ((0, 0, w, h), input.to_vec()),
                Some(f) => ((f.x0, f.y0, f.w, f.h), f.planes.iter().map(|p| p.as_slice()).collect()),
            };
            let c = &mut coarse[0];
            let cgeo = (c.x0, c.y0, c.w, c.h);
            for (src, dst) in src.iter().zip(&mut c.planes) {
                decimate(src, geo, dst, cgeo, self.wide);
            }
        }
        for l in (1..=n).rev() {
            let (this, coarser) = ws.up.split_at_mut(l);
            let d = &ws.down[l - 1];
            let u = this.last_mut().unwrap();
            let src: Vec<&[f32]> = d.planes.iter().map(|p| p.as_slice()).collect();
            let [a, b, c] = &mut u.planes[..] else { unreachable!() };
            self.level(l, &src, (d.x0, d.y0, d.w, d.h), coarser.first(), [a, b, c]);
        }
        self.level(0, input, (0, 0, w, h), ws.up.first(), out);
    }

    fn level(&self, l: usize, src: &[&[f32]], geo: (i64, i64, usize, usize), coarser: Option<&Level>, out: [&mut [f32]; 3]) {
        let (_, _, w, h) = geo;
        let tasks = 3 * rayon::current_num_threads();
        let band = h.div_ceil(tasks).max(MIN_BAND);
        let [a, b, c] = out;
        a.par_chunks_mut(band * w).zip(b.par_chunks_mut(band * w)).zip(c.par_chunks_mut(band * w)).enumerate().for_each(
            |(i, ((a, b), c))| {
                let job = Band { eng: self, l, src, geo, coarser, y: i * band, rows: a.len() / w };
                job.run([a, b, c]);
            },
        );
    }
}

struct Band<'a> {
    eng: &'a Engine,
    l: usize,
    src: &'a [&'a [f32]],
    geo: (i64, i64, usize, usize),
    coarser: Option<&'a Level>,
    y: usize,
    rows: usize,
}

/// Longest line a tile works on: tile, padding on both sides, and room to overrun a vector.
const LINE: usize = TILE + 64;

impl Band<'_> {
    fn run(&self, out: [&mut [f32]; 3]) {
        #[cfg(target_arch = "x86_64")]
        if self.eng.wide {
            #[target_feature(enable = "avx2,fma")]
            fn wide(b: &Band, out: [&mut [f32]; 3]) {
                b.body::<crate::simd::Avx>(out);
            }
            // SAFETY: `Engine::new` found both features.
            return unsafe { wide(self, out) };
        }
        self.body::<crate::simd::Plain>(out);
    }

    #[inline(always)]
    fn body<S: Simd>(&self, out: [&mut [f32]; 3]) {
        let (gx, gy, w, h) = self.geo;
        let e = self.eng;
        let wt = &e.weights[self.l];
        let (r, planes, ng) = (e.radius, e.planes, wt.taps.len());
        let has_near = !wt.near[0].is_empty();
        let ring_len = 2 * r + 1;
        let pad = r.max(e.near);
        assert!(2 * pad + 8 <= LINE - TILE);
        // Padded copies of input rows, only used where a tile touches the edge of the frame.
        let near_len = r + e.near + 1;
        let mut copies = vec![0.0f32; if has_near { near_len } else { 1 } * planes * LINE];
        let zeros = vec![0.0f32; LINE];
        let mut mixed = vec![0.0f32; LINE];
        let mut ring = vec![0.0f32; 3 * ng * ring_len * TILE];
        let mut folded = vec![0.0f32; (e.near + 1) * LINE];
        let mut acc = vec![0.0f32; 3 * TILE];
        let mut halves = vec![0.0f32; 3 * LINE];
        // Near weights by plane: `[p][orbit][c]`.
        let near_w: Vec<Vec<[f32; 3]>> = (0..planes)
            .map(|p| (0..wt.near[0].len() / planes).map(|k| std::array::from_fn(|c| wt.near[c][k * planes + p])).collect())
            .collect();
        for x in (0..w).step_by(TILE) {
            let n = TILE.min(w - x);
            // An interior tile reads the frame in place, vector overrun included.
            let interior = x >= pad && x + n + pad + 8 <= w && n == TILE;
            let slots = copies.len() / (planes * LINE);
            let first = self.y as i64 - r as i64;
            for y in first..(self.y + self.rows + r) as i64 {
                let inside = y >= 0 && (y as usize) < h;
                if inside && !interior {
                    let slot = y as usize % slots;
                    for p in 0..planes {
                        let line = &mut copies[(slot * planes + p) * LINE..][..LINE];
                        line.fill(0.0);
                        let row = &self.src[p][y as usize * w..][..w];
                        let (lo, hi) = (x.saturating_sub(pad), (x + n + pad).min(w));
                        line[lo + pad - x..][..hi - lo].copy_from_slice(&row[lo..hi]);
                    }
                }
                // Row `y` of plane `p`, starting `pad` samples before the tile.
                let line = |p: usize, y: i64| -> &[f32] {
                    if y < 0 || y as usize >= h {
                        &zeros
                    } else if interior {
                        &self.src[p][y as usize * w + x - pad..][..n + 2 * pad + 8]
                    } else {
                        &copies[(y as usize % slots * planes + p) * LINE..][..LINE]
                    }
                };
                // 1. Mix the planes and blur along the row, for each channel and Gaussian.
                let slot = (y - first) as usize % ring_len;
                for c in 0..3 {
                    for g in 0..ng {
                        let dst = &mut ring[((c * ng + g) * ring_len + slot) * TILE..][..TILE];
                        if inside {
                            mix::<S>(&|p| line(p, y), &wt.gauss[c][g * planes..][..planes], n + 2 * pad, &mut mixed);
                            blur_row::<S>(&mixed[pad - r..], &wt.taps[g], n, dst);
                        } else {
                            dst.fill(0.0);
                        }
                    }
                }
                let yo = y - r as i64;
                if yo < self.y as i64 {
                    continue;
                }
                // 2. Blur down the columns.
                let centre = yo - first;
                for c in 0..3 {
                    let dst = &mut acc[c * TILE..][..TILE];
                    dst.fill(0.0);
                    for g in 0..ng {
                        let rows = &ring[(c * ng + g) * ring_len * TILE..][..ring_len * TILE];
                        let at = |k: i64| &rows[((centre + k) as usize % ring_len) * TILE..][..TILE];
                        blur_column::<S>(&at, &wt.taps[g], n, dst);
                    }
                }
                // 3. The nearest pixels.
                if has_near {
                    for p in 0..planes {
                        let rows = |j: i64| line(p, yo + j);
                        match e.near {
                            1 => near_plane::<S, 1>(&rows, pad, &near_w[p], n, &mut folded, &mut acc),
                            2 => near_plane::<S, 2>(&rows, pad, &near_w[p], n, &mut folded, &mut acc),
                            3 => near_plane::<S, 3>(&rows, pad, &near_w[p], n, &mut folded, &mut acc),
                            4 => near_plane::<S, 4>(&rows, pad, &near_w[p], n, &mut folded, &mut acc),
                            5 => near_plane::<S, 5>(&rows, pad, &near_w[p], n, &mut folded, &mut acc),
                            k => panic!("near stencil of half-width {k} is not supported"),
                        }
                    }
                }
                // 4. What the coarser levels collected.
                let o = (yo as usize - self.y) * w + x;
                for c in 0..3 {
                    let acc = &mut acc[c * TILE..][..TILE];
                    if let Some(up) = self.coarser {
                        up_row::<S>(up, c, gx + x as i64, gy + yo, &mut halves, n, acc);
                    }
                    out[c][o..][..n].copy_from_slice(&acc[..n]);
                }
            }
        }
    }
}

/// `out[i] = sum_p w[p] line(p)[i]` for `i < n` (rounded up to whole vectors).
#[inline(always)]
fn mix<'a, S: Simd>(line: &impl Fn(usize) -> &'a [f32], w: &[f32], n: usize, out: &mut [f32]) {
    if let [w0, w1, w2, w3] = *w {
        let (a, b, c, d) = (line(0), line(1), line(2), line(3));
        let (w0, w1, w2, w3) = (S::splat(w0), S::splat(w1), S::splat(w2), S::splat(w3));
        for i in (0..n).step_by(8) {
            let v = S::load(d, i).mul(w3);
            S::load(a, i).madd(w0, S::load(b, i).madd(w1, S::load(c, i).madd(w2, v))).store(out, i);
        }
    } else {
        out.fill(0.0);
        for (p, w) in w.iter().enumerate() {
            let (l, w) = (line(p), S::splat(*w));
            for i in (0..n).step_by(8) {
                S::load(l, i).madd(w, S::load(out, i)).store(out, i);
            }
        }
    }
}

/// `src` starts `r` samples before the first output.
#[inline(always)]
fn blur_row<S: Simd>(src: &[f32], t: &[f32], n: usize, out: &mut [f32]) {
    match t.len() {
        7 => blur_row_n::<S, 7>(src, t, n, out),
        6 => blur_row_n::<S, 6>(src, t, n, out),
        8 => blur_row_n::<S, 8>(src, t, n, out),
        k => panic!("Gaussian radius {} is not supported", k - 1),
    }
}

#[inline(always)]
fn blur_row_n<S: Simd, const T: usize>(src: &[f32], t: &[f32], n: usize, out: &mut [f32]) {
    let r = T - 1;
    let t: [S; T] = std::array::from_fn(|k| S::splat(t[k]));
    for i in (0..n).step_by(8) {
        let mut v = S::load(src, i).add(S::load(src, i + 2 * r)).mul(t[r]);
        for k in (1..r).rev() {
            v = S::load(src, i + r - k).add(S::load(src, i + r + k)).madd(t[k], v);
        }
        S::load(src, i + r).madd(t[0], v).store(out, i);
    }
}

#[inline(always)]
fn blur_column<'a, S: Simd>(at: &impl Fn(i64) -> &'a [f32], t: &[f32], n: usize, out: &mut [f32]) {
    match t.len() {
        7 => blur_column_n::<S, 7>(at, t, n, out),
        6 => blur_column_n::<S, 6>(at, t, n, out),
        8 => blur_column_n::<S, 8>(at, t, n, out),
        k => panic!("Gaussian radius {} is not supported", k - 1),
    }
}

#[inline(always)]
fn blur_column_n<'a, S: Simd, const T: usize>(at: &impl Fn(i64) -> &'a [f32], t: &[f32], n: usize, out: &mut [f32]) {
    let up: [&[f32]; T] = std::array::from_fn(|k| at(-(k as i64)));
    let down: [&[f32]; T] = std::array::from_fn(|k| at(k as i64));
    let t: [S; T] = std::array::from_fn(|k| S::splat(t[k]));
    for i in (0..n).step_by(8) {
        let mut v = S::load(out, i);
        for k in (1..T).rev() {
            v = S::load(up[k], i).add(S::load(down[k], i)).madd(t[k], v);
        }
        S::load(up[0], i).madd(t[0], v).store(out, i);
    }
}

/// Adds one plane's share of the near stencil to the three channels in `acc`.
/// `rows(j)` starts `pad` samples before the tile.
#[inline(always)]
fn near_plane<'a, S: Simd, const R: usize>(
    rows: &impl Fn(i64) -> &'a [f32],
    pad: usize,
    w: &[[f32; 3]],
    n: usize,
    folded: &mut [f32],
    acc: &mut [f32],
) {
    // Rows at +j and -j together.
    for j in 0..=R {
        let (a, b) = (rows(j as i64), rows(-(j as i64)));
        let f = &mut folded[j * LINE..][..LINE];
        let m = n + 2 * pad;
        if j == 0 {
            f[..m].copy_from_slice(&a[..m]);
        } else {
            for i in (0..m).step_by(8) {
                S::load(a, i).add(S::load(b, i)).store(f, i);
            }
        }
    }
    let f: [&[f32]; 6] = std::array::from_fn(|j| if j <= R { &folded[j * LINE..][..LINE] } else { &folded[..LINE] });
    let w: [[S; 3]; 21] = std::array::from_fn(|k| if k < w.len() { w[k].map(S::splat) } else { [S::splat(0.0); 3] });
    let (a0, rest) = acc.split_at_mut(TILE);
    let (a1, a2) = rest.split_at_mut(TILE);
    for x in (0..n).step_by(8) {
        let mut v = [S::load(a0, x), S::load(a1, x), S::load(a2, x)];
        let c = x + pad;
        let mut k = 0;
        for i in 0..=R {
            for j in 0..=i {
                // The class of pixels at (+-i, +-j) and (+-j, +-i).
                let mut t = S::load(f[j], c + i);
                if i > 0 {
                    t = t.add(S::load(f[j], c - i));
                }
                if j < i {
                    t = t.add(S::load(f[i], c + j));
                    if j > 0 {
                        t = t.add(S::load(f[i], c - j));
                    }
                }
                v[0] = t.madd(w[k][0], v[0]);
                v[1] = t.madd(w[k][1], v[1]);
                v[2] = t.madd(w[k][2], v[2]);
                k += 1;
            }
        }
        v[0].store(a0, x);
        v[1].store(a1, x);
        v[2].store(a2, x);
    }
}

const T32: [f32; 8] = {
    let mut t = [0.0; 8];
    let mut i = 0;
    while i < 8 {
        t[i] = TAPS[i] as f32; // exact: small integers over 128
        i += 1;
    }
    t
};

/// Adds row `y` of the transposed decimation of `up` to `out`; `x`, `y` are cell indices.
#[inline(always)]
fn up_row<S: Simd>(up: &Level, c: usize, x: i64, y: i64, halves: &mut [f32], n: usize, out: &mut [f32]) {
    // Coarse cells m - 2 ..= m + 2 serve fine cells 2m and 2m + 1.
    let m0 = x.div_euclid(2);
    let cells = ((x + n as i64 - 1).div_euclid(2) - m0 + 1) as usize;
    let (col, rest) = halves.split_at_mut(LINE);
    let (even, odd) = rest.split_at_mut(LINE);
    let len = cells + 4;
    col[..len + 8].fill(0.0);
    let plane = &up.planes[c];
    let start = m0 - 2 - up.x0;
    let lo = (-start).clamp(0, len as i64) as usize;
    let hi = (up.w as i64 - start).clamp(0, len as i64) as usize;
    if lo >= hi {
        return;
    }
    // y = 2 j - 3 + k: the taps of the parity of y + 3.
    let row = |k: i64| -> Option<&[f32]> {
        let j = (y + 3 - k).div_euclid(2) - up.y0;
        (j >= 0 && j < up.h as i64).then(|| &plane[(j as usize * up.w) + (start + lo as i64) as usize..][..hi - lo])
    };
    let odd_taps = (y + 3).rem_euclid(2);
    let ks: [i64; 4] = std::array::from_fn(|i| odd_taps + 2 * i as i64);
    let dst = &mut col[lo..];
    let m = hi - lo;
    if let [Some(a), Some(b), Some(c), Some(d)] = ks.map(row) {
        let t = ks.map(|k| T32[k as usize]);
        let v = t.map(S::splat);
        let whole = m / 8 * 8;
        for i in (0..whole).step_by(8) {
            let s = S::load(d, i).mul(v[3]);
            S::load(a, i).madd(v[0], S::load(b, i).madd(v[1], S::load(c, i).madd(v[2], s))).store(dst, i);
        }
        for i in whole..m {
            dst[i] = t[0] * a[i] + t[1] * b[i] + t[2] * c[i] + t[3] * d[i];
        }
    } else {
        for k in ks {
            if let Some(r) = row(k) {
                for (o, v) in dst.iter_mut().zip(r) {
                    *o += T32[k as usize] * v;
                }
            }
        }
    }
    // Fine 2m: taps 7, 5, 3, 1 on cells m-2 .. m+1. Fine 2m+1: taps 6, 4, 2, 0 on m-1 .. m+2.
    let t = T32.map(S::splat);
    let aligned = x.rem_euclid(2) == 0;
    for i in (0..cells).step_by(8) {
        let s: [S; 5] = std::array::from_fn(|k| S::load(col, i + k));
        let e = s[0].madd(t[7], s[1].madd(t[5], s[2].madd(t[3], s[3].mul(t[1]))));
        let d = s[1].madd(t[6], s[2].madd(t[4], s[3].madd(t[2], s[4].mul(t[0]))));
        if aligned {
            let (a, b) = S::interleave(e, d);
            if 2 * i + 16 <= out.len() {
                a.add(S::load(out, 2 * i)).store(out, 2 * i);
                b.add(S::load(out, 2 * i + 8)).store(out, 2 * i + 8);
            } else {
                // Only for a tile shorter than a full one plus overrun.
                let mut v = [0.0f32; 16];
                a.store(&mut v, 0);
                b.store(&mut v, 8);
                for (o, v) in out[2 * i..].iter_mut().zip(v) {
                    *o += v;
                }
            }
        } else {
            e.store(even, i);
            d.store(odd, i);
        }
    }
    if !aligned {
        for (i, o) in out[..n].iter_mut().enumerate() {
            let q = i + 1;
            *o += if q % 2 == 0 { even[q / 2] } else { odd[q / 2] };
        }
    }
}

#[inline(always)]
fn madd<const F: bool>(a: f32, b: f32, c: f32) -> f32 {
    if F { a.mul_add(b, c) } else { a * b + c }
}

/// Filters with the 8 taps and keeps every second cell, both ways.
fn decimate(src: &[f32], fine: (i64, i64, usize, usize), dst: &mut [f32], coarse: (i64, i64, usize, usize), avx: bool) {
    let (_, _, cw, ch) = coarse;
    let band = ch.div_ceil(3 * rayon::current_num_threads()).max(MIN_BAND);
    dst.par_chunks_mut(band * cw).enumerate().for_each(|(i, dst)| {
        #[cfg(target_arch = "x86_64")]
        if avx {
            #[target_feature(enable = "avx2,fma")]
            fn wide(a: &[f32], b: (i64, i64, usize, usize), c: &mut [f32], d: (i64, i64, usize, usize), y: usize) {
                decimate_body::<true>(a, b, c, d, y);
            }
            // SAFETY: the caller found both features.
            return unsafe { wide(src, fine, dst, coarse, i * band) };
        }
        decimate_body::<false>(src, fine, dst, coarse, i * band);
    });
}

#[inline(always)]
fn decimate_body<const F: bool>(
    src: &[f32],
    (fx, fy, fw, fh): (i64, i64, usize, usize),
    dst: &mut [f32],
    (cx, cy, cw, _): (i64, i64, usize, usize),
    y0: usize,
) {
    // Column sums live in `line`, whose sample 0 is fine cell 2 cx - 4.
    let start = 2 * cx - 4;
    let mut line = vec![0.0f32; 2 * cw + 8];
    let at = (fx - start) as usize;
    let mut even = vec![0.0f32; cw + 4];
    let mut odd = vec![0.0f32; cw + 4];
    let zero = vec![0.0f32; fw];
    for (i, out) in dst.chunks_exact_mut(cw).enumerate() {
        let j = cy + (y0 + i) as i64;
        let row = |k: i64| -> &[f32] {
            let y = 2 * j - 3 + k - fy;
            if y >= 0 && y < fh as i64 { &src[y as usize * fw..][..fw] } else { &zero }
        };
        let r: [&[f32]; 8] = std::array::from_fn(|k| row(k as i64));
        let l = &mut line[at..][..fw];
        for x in 0..fw {
            let mut v = T32[0] * (r[0][x] + r[7][x]);
            v = madd::<F>(T32[1], r[1][x] + r[6][x], v);
            v = madd::<F>(T32[2], r[2][x] + r[5][x], v);
            l[x] = madd::<F>(T32[3], r[3][x] + r[4][x], v);
        }
        for ((p, e), o) in line.chunks_exact(2).zip(&mut even).zip(&mut odd) {
            *e = p[0];
            *o = p[1];
        }
        // Coarse cell j (from cx) reads fine 2j-3 .. 2j+4 = line 2i+1 .. 2i+8.
        let (o0, o1, o2, o3) = (&odd[..cw], &odd[1..][..cw], &odd[2..][..cw], &odd[3..][..cw]);
        let (e1, e2, e3, e4) = (&even[1..][..cw], &even[2..][..cw], &even[3..][..cw], &even[4..][..cw]);
        for x in 0..cw {
            let mut v = T32[0] * (o0[x] + e4[x]);
            v = madd::<F>(T32[1], e1[x] + o3[x], v);
            v = madd::<F>(T32[2], o1[x] + e3[x], v);
            out[x] = madd::<F>(T32[3], e2[x] + o2[x], v);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::design::Rng;
    use crate::pyramid::{factors, trace};

    /// The engine with random weights against its definition, `sum_g w_g u_g(x, x') u_g(y, y')`, summed in
    /// f64 over a random picture. Frame sizes put tile edges, odd origins and short bands in play.
    fn against_definition(w: usize, h: usize, shape: &Shape, wide: bool) -> f64 {
        let planes = 2;
        let mut rng = Rng((w * 1000 + h) as u64);
        let mut random = |n: usize| -> Vec<f32> { (0..n).map(|_| rng.unit() as f32 - 0.3).collect() };
        let gauss = shape.gaussians();
        let weights: Vec<LevelWeights> = (0..shape.levels)
            .map(|l| {
                let taps: Vec<Vec<f32>> =
                    gauss.iter().filter(|g| g.0 == l).map(|g| g.1.iter().map(|t| *t as f32).collect()).collect();
                LevelWeights {
                    gauss: std::array::from_fn(|_| random(taps.len() * planes)),
                    near: std::array::from_fn(|_| if l == 0 { random(shape.orbits().len() * planes) } else { vec![] }),
                    taps,
                }
            })
            .collect();
        // Sparse sources on the borders and at random.
        let mut sources: Vec<(usize, usize, usize, f32)> =
            vec![(0, 0, 0, 1.0), (w - 1, h - 1, 1, 2.0), (w - 1, 0, 0, 0.5), (0, h - 1, 1, 0.25)];
        for _ in 0..12 {
            let v = random(3).iter().map(|v| (v + 0.3).min(0.999)).collect::<Vec<f32>>();
            sources.push(((v[0] * w as f32) as usize, (v[1] * h as f32) as usize, sources.len() % 2, v[2] + 0.1));
        }
        let mut input = vec![vec![0.0f32; w * h]; planes];
        for (x, y, p, v) in &sources {
            input[*p][y * w + x] += v;
        }
        let src: Vec<&[f32]> = input.iter().map(|v| v.as_slice()).collect();
        let mut e = Engine::new(shape, planes, weights.clone());
        e.wide = wide && e.wide;
        let mut ws = e.workspace(w, h);
        let mut out = vec![vec![7.0f32; w * h]; 3];
        for _ in 0..2 {
            // Twice: nothing may survive in the buffers.
            let [a, b, c] = &mut out[..] else { unreachable!() };
            e.apply(&src, &mut ws, [a, b, c]);
        }
        let tx: Vec<_> = (0..w as i64).map(|x| trace(x, shape.levels)).collect();
        let ty: Vec<_> = (0..h as i64).map(|y| trace(y, shape.levels)).collect();
        let n = gauss.len();
        let column = |t: &[crate::pyramid::Trace], s: usize| -> Vec<f64> {
            let mut f = vec![0.0; n * t.len()];
            f.chunks_exact_mut(n).zip(t).for_each(|(f, a)| factors(&gauss, a, &t[s], f));
            f
        };
        let flat = |c: usize| -> Vec<f64> { weights.iter().flat_map(|l| l.gauss[c].iter().map(|v| *v as f64)).collect() };
        let flat: Vec<Vec<f64>> = (0..3).map(flat).collect();
        let orbits = shape.orbits();
        let mut want = vec![vec![0.0f64; w * h]; 3];
        for &(sx, sy, p, v) in &sources {
            let (fx, fy) = (column(&tx, sx), column(&ty, sy));
            for y in 0..h {
                for x in 0..w {
                    let (dx, dy) = (x.abs_diff(sx), y.abs_diff(sy));
                    let near = orbits.iter().position(|o| *o == (dx.max(dy), dx.min(dy)));
                    for c in 0..3 {
                        let far: f64 = (0..n).map(|g| flat[c][g * planes + p] * fx[x * n + g] * fy[y * n + g]).sum();
                        let near = near.map_or(0.0, |k| weights[0].near[c][k * planes + p] as f64);
                        want[c][y * w + x] += v as f64 * (far + near);
                    }
                }
            }
        }
        let mut worst = 0.0f64;
        for c in 0..3 {
            for (g, w) in out[c].iter().zip(&want[c]) {
                worst = worst.max((*g as f64 - w).abs());
            }
        }
        worst
    }

    #[test]
    fn engine_computes_the_defined_sum() {
        let shape = |radius, near, levels| Shape { fine: vec![1.6], coarse: vec![0.8, 1.5], radius, levels, near };
        for (w, h, s) in [
            (TILE + 37, 31, shape(6, 3, 5)),
            (2 * TILE + 24, 19, shape(6, 2, 4)),
            (45, 83, shape(5, 1, 3)),
            (17, 60, shape(7, 4, 3)),
            (16, 16, shape(6, 5, 1)),
        ] {
            for wide in [false, true] {
                let e = against_definition(w, h, &s, wide);
                println!("{w} x {h}, radius {}, near {}, levels {}, wide {wide}: largest error {e:.1e}", s.radius, s.near, s.levels);
                assert!(e < 3e-6, "{e:e}");
            }
        }
    }
}
