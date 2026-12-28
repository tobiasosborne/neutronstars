//! Which catalogue supplies a bright star: Gaia or Hipparcos, never both.

use crate::{astro::*, hip::*, photometry::*, raw::RawSource, raw::flag, vec3::*};
use std::collections::{BTreeMap, HashMap, HashSet};

/// A Hipparcos star that enters the sky in place of (or in the absence of) Gaia.
#[derive(Clone, Copy, Debug)]
pub struct HipStar {
    pub hip: u32,
    pub plx: f64,
    pub e_plx: f64,
    /// deg, mas/yr at J1991.25
    pub ra: f64,
    pub dec: f64,
    pub pmra: f64,
    pub pmdec: f64,
    pub g: f64,
    pub bp_rp: f64,
    pub bp_g: f64,
}

pub struct Merge {
    pub stars: Vec<HipStar>,
    /// Gaia sources that must be left out because their light is in `stars`
    pub skip: HashSet<u64>,
    pub stat: BTreeMap<&'static str, usize>,
    pub relation: ToGaia,
}

pub const HIP_EPOCH_GAP: f64 = 2016.0 - 1991.25;
const MATCH_RADIUS: f64 = 3000.0 * MAS;

fn mags(pb: &Passbands, r: &RawSource) -> Option<[f64; 3]> {
    (r.flux_g > 0.0 && r.flux_bp > 0.0 && r.flux_rp > 0.0)
        .then(|| [pb.vega_mag(Band::G, r.flux_g as f64), pb.vega_mag(Band::Bp, r.flux_bp as f64), pb.vega_mag(Band::Rp, r.flux_rp as f64)])
}

/// Gaia is preferred unless it is brighter than G = 4 (saturation,
/// `obs.gaia-magnitude-range-and-bright-end`) or lacks parallax or a band.
fn gaia_is_good(pb: &Passbands, r: &RawSource) -> bool {
    !r.parallax.is_nan() && mags(pb, r).is_some_and(|m| m[0] >= 4.0)
}

/// `near`: every Gaia source that is a Hipparcos cross-match or lies in a
/// level-12 pixel around a Hipparcos star's J2016 position.
pub fn merge(pb: &Passbands, hips: &[Hip], xm: &HashMap<u32, u64>, near: &[RawSource]) -> Merge {
    let by_id: HashMap<u64, usize> = near.iter().enumerate().map(|(i, r)| (r.source_id, i)).collect();
    let rows: Vec<[f64; 4]> = hips.iter().filter_map(|h| {
        let m = mags(pb, &near[*by_id.get(xm.get(&h.hip)?)?])?;
        (m[0] > 5.0).then_some([h.v_i?, m[0] - h.hp, m[1] - m[2], m[1] - m[0]])
    }).collect();
    let relation = ToGaia::measure(&rows);
    let dirs: Vec<V3> = near.iter().map(|r| triad(r.ra * DEG, r.dec * DEG).2).collect();
    let mut index: HashMap<u64, Vec<usize>> = HashMap::new();
    for (i, u) in dirs.iter().enumerate() {
        index.entry(crate::healpix::vec2pix(12, *u)).or_default().push(i);
    }
    let mut out = Merge { stars: vec![], skip: HashSet::new(), stat: BTreeMap::new(), relation };
    let mut used: HashSet<usize> = HashSet::new();
    for h in hips {
        let mut note = |k| *out.stat.entry(k).or_default() += 1;
        let vi = h.v_i.unwrap_or_else(|| { note("hip star without V-I (0.6 assumed)"); 0.6 });
        let t = out.relation.eval(vi);
        let g = h.hp + t[0];
        // direction at J2016; the distance does not matter here
        let u = unit(Motion::new(h.ra, h.dec, 100.0, h.pmra * MAS, h.pmdec * MAS, 0.0).at_epoch(HIP_EPOCH_GAP).b0);
        let mut hit = xm.get(&h.hip).and_then(|s| by_id.get(s)).copied();
        if hit.is_none() {
            hit = pixels_around(u, MATCH_RADIUS).collect::<HashSet<_>>().iter().filter_map(|p| index.get(p)).flatten().copied()
                .filter(|i| !used.contains(i) && angle(dirs[*i], u) < MATCH_RADIUS && near[*i].flux_g > 0.0
                    && (pb.vega_mag(Band::G, near[*i].flux_g as f64) - g).abs() < 1.5)
                .min_by(|a, b| angle(dirs[*a], u).total_cmp(&angle(dirs[*b], u)));
            if hit.is_some() { note("hip matched to Gaia by position only"); }
        }
        match hit {
            Some(i) => {
                used.insert(i);
                if gaia_is_good(pb, &near[i]) { note("hip star taken from Gaia"); continue; }
                out.skip.insert(near[i].source_id);
                note("Gaia source replaced by hip");
            }
            None => note("hip star absent from Gaia"),
        }
        out.stars.push(HipStar { hip: h.hip, plx: h.plx, e_plx: h.e_plx, ra: h.ra, dec: h.dec, pmra: h.pmra, pmdec: h.pmdec, g, bp_rp: t[1], bp_g: t[2] });
    }
    out
}

/// Gaia radial velocity or zero: "not measured" is counted by the callers.
#[inline]
pub fn vr_or_zero(r: &RawSource) -> f64 {
    if r.radial_velocity.is_nan() { 0.0 } else { r.radial_velocity as f64 }
}

const _: u16 = flag::FIVE_PARAM;
