//! Reduced archive record: the columns of `gaiadr3.gaia_source` we use, in a
//! fixed 72-byte little-endian layout, written once per bulk CSV file.
//!
//! Values are copied, never altered: a missing value is NaN (floats) or 0
//! (scaled integers), and the consumer must test for it.

use bytemuck::{Pod, Zeroable};

/// One Gaia DR3 source. Epoch J2016.0 (`obs.gaia-reference-epoch-j2016`),
/// Gaia-CRF3 axes (`obs.gaia-reference-frame-crf3`).
#[derive(Clone, Copy, Debug, PartialEq, Pod, Zeroable)]
#[repr(C)]
pub struct RawSource {
    pub source_id: u64,
    /// deg
    pub ra: f64,
    /// deg
    pub dec: f64,
    /// mas, NaN for two-parameter solutions
    pub parallax: f32,
    /// mas
    pub parallax_error: f32,
    /// mas/yr, includes cos(dec)
    pub pmra: f32,
    /// mas/yr
    pub pmdec: f32,
    /// e-/s
    pub flux_g: f32,
    pub flux_bp: f32,
    pub flux_rp: f32,
    /// e-/s
    pub err_bp: f32,
    pub err_rp: f32,
    /// km/s
    pub radial_velocity: f32,
    /// RUWE * 1000, saturating at 65535; 0 = missing
    pub ruwe_milli: u16,
    /// nu_eff (5-parameter) or pseudocolour (6-parameter), um^-1 * 1e4; 0 = missing
    pub nu_eff_1e4: u16,
    /// phot_bp_rp_excess_factor * 1000, saturating; 0 = missing
    pub excess_milli: u16,
    pub flags: u16,
}

pub const RECORD_BYTES: usize = 72;
const _: () = assert!(std::mem::size_of::<RawSource>() == RECORD_BYTES);

pub mod flag {
    pub const FIVE_PARAM: u16 = 1;
    pub const SIX_PARAM: u16 = 1 << 1;
    pub const XP_CONTINUOUS: u16 = 1 << 2;
    pub const XP_SAMPLED: u16 = 1 << 3;
    pub const QSO_CANDIDATE: u16 = 1 << 4;
    pub const GALAXY_CANDIDATE: u16 = 1 << 5;
    pub const DUPLICATED: u16 = 1 << 6;
    pub const NON_SINGLE: u16 = 1 << 7;
    pub const VARIABLE: u16 = 1 << 8;
}

/// The archive columns we read, in the order of [`Columns::idx`].
pub const NEEDED: [&str; 26] = [
    "source_id",
    "ra",
    "dec",
    "parallax",
    "parallax_error",
    "pmra",
    "pmdec",
    "phot_g_mean_flux",
    "phot_bp_mean_flux",
    "phot_rp_mean_flux",
    "phot_bp_mean_flux_error",
    "phot_rp_mean_flux_error",
    "radial_velocity",
    "ruwe",
    "nu_eff_used_in_astrometry",
    "pseudocolour",
    "phot_bp_rp_excess_factor",
    "astrometric_params_solved",
    "has_xp_continuous",
    "has_xp_sampled",
    "in_qso_candidates",
    "in_galaxy_candidates",
    "duplicated_source",
    "non_single_star",
    "phot_variable_flag",
    "ref_epoch",
];

/// Header map: which CSV field holds which needed column.
#[derive(Debug, Clone)]
pub struct Columns {
    idx: [Option<usize>; NEEDED.len()],
    slot: Vec<u8>,
    n: usize,
}

/// Columns the TAP extract may lack; everything else is mandatory.
const OPTIONAL: [&str; 3] = ["non_single_star", "phot_variable_flag", "ref_epoch"];

impl Columns {
    pub fn from_header(line: &str) -> Result<Self, String> {
        let names: Vec<&str> = line.trim_end().split(',').map(|s| s.trim_matches('"')).collect();
        let mut idx = [None; NEEDED.len()];
        let mut slot = vec![u8::MAX; names.len()];
        for (k, want) in NEEDED.iter().enumerate() {
            let hit = names.iter().position(|n| n == want);
            if hit.is_none() && !OPTIONAL.contains(want) {
                return Err(format!("column {want} missing from header: {line}"));
            }
            idx[k] = hit;
            if let Some(h) = hit {
                slot[h] = k as u8;
            }
        }
        Ok(Self { idx, slot, n: names.len() })
    }

    pub fn has(&self, name: &str) -> bool {
        NEEDED.iter().position(|n| *n == name).is_some_and(|k| self.idx[k].is_some())
    }

    /// Parse one CSV row. Quoted fields in this table never contain commas;
    /// the field count is asserted so that a violation cannot pass silently.
    pub fn parse(&self, line: &[u8]) -> Result<RawSource, String> {
        let mut f: [&[u8]; NEEDED.len()] = [b""; NEEDED.len()];
        let mut n = 0;
        for field in line.split(|b| *b == b',') {
            match self.slot.get(n) {
                None => return Err(format!("more than {} fields", self.n)),
                Some(&u8::MAX) => {}
                Some(&k) => f[k as usize] = field,
            }
            n += 1;
        }
        if n != self.n {
            return Err(format!("{n} fields, header has {}", self.n));
        }
        build(&f)
    }
}

fn text(s: &[u8]) -> &str {
    std::str::from_utf8(s).unwrap_or("<not utf-8>")
}

fn opt(s: &[u8]) -> Result<Option<f64>, String> {
    if s.is_empty() || s == b"null" {
        return Ok(None);
    }
    let v: f64 = text(s).parse().map_err(|e| format!("bad number {:?}: {e}", text(s)))?;
    if !v.is_finite() {
        return Err(format!("non-finite number {:?}", text(s)));
    }
    Ok(Some(v))
}

fn req(s: &[u8], what: &str) -> Result<f64, String> {
    opt(s)?.ok_or_else(|| format!("{what} is null"))
}

fn f32_or_nan(s: &[u8]) -> Result<f32, String> {
    Ok(opt(s)?.map_or(f32::NAN, |v| v as f32))
}

fn truth(s: &[u8]) -> Result<bool, String> {
    match s {
        b"\"True\"" | b"True" | b"\"true\"" | b"true" | b"1" => Ok(true),
        b"\"False\"" | b"False" | b"\"false\"" | b"false" | b"0" => Ok(false),
        _ => Err(format!("bad boolean {:?}", text(s))),
    }
}

fn scaled(v: Option<f64>, k: f64) -> u16 {
    v.map_or(0, |v| (v * k).round().clamp(1.0, 65535.0) as u16)
}

fn build(f: &[&[u8]; NEEDED.len()]) -> Result<RawSource, String> {
    let source_id = text(f[0]).parse::<u64>().map_err(|e| format!("source_id {:?}: {e}", text(f[0])))?;
    let (ra, dec) = (req(f[1], "ra")?, req(f[2], "dec")?);
    if !(0.0..360.0).contains(&ra) || !(-90.0..=90.0).contains(&dec) {
        return Err(format!("source {source_id}: ra {ra} dec {dec} out of range"));
    }
    if !f[25].is_empty() && req(f[25], "ref_epoch")? != 2016.0 {
        return Err(format!("source {source_id}: ref_epoch {} is not 2016.0", text(f[25])));
    }
    let mut flags = match req(f[17], "astrometric_params_solved")? as u32 {
        3 => 0,
        31 => flag::FIVE_PARAM,
        95 => flag::SIX_PARAM,
        p => return Err(format!("source {source_id}: astrometric_params_solved = {p}")),
    };
    for (k, bit) in [
        (18, flag::XP_CONTINUOUS),
        (19, flag::XP_SAMPLED),
        (20, flag::QSO_CANDIDATE),
        (21, flag::GALAXY_CANDIDATE),
        (22, flag::DUPLICATED),
    ] {
        if truth(f[k])? {
            flags |= bit;
        }
    }
    if opt(f[23])?.is_some_and(|v| v != 0.0) {
        flags |= flag::NON_SINGLE;
    }
    if f[24].trim_ascii() == b"\"VARIABLE\"" || f[24] == b"VARIABLE" {
        flags |= flag::VARIABLE;
    }
    let r = RawSource {
        source_id,
        ra,
        dec,
        parallax: f32_or_nan(f[3])?,
        parallax_error: f32_or_nan(f[4])?,
        pmra: f32_or_nan(f[5])?,
        pmdec: f32_or_nan(f[6])?,
        flux_g: f32_or_nan(f[7])?,
        flux_bp: f32_or_nan(f[8])?,
        flux_rp: f32_or_nan(f[9])?,
        err_bp: f32_or_nan(f[10])?,
        err_rp: f32_or_nan(f[11])?,
        radial_velocity: f32_or_nan(f[12])?,
        ruwe_milli: scaled(opt(f[13])?, 1e3),
        nu_eff_1e4: scaled(opt(f[14])?.or(opt(f[15])?), 1e4),
        excess_milli: scaled(opt(f[16])?, 1e3),
        flags,
    };
    let solved = flags & (flag::FIVE_PARAM | flag::SIX_PARAM) != 0;
    if solved == r.parallax.is_nan() || solved == r.pmra.is_nan() {
        return Err(format!("source {source_id}: solution type and parallax disagree"));
    }
    Ok(r)
}

/// Counts that survive ingestion, printed per file and summed over the catalogue.
#[derive(Default, Debug, Clone, Copy, PartialEq, Eq)]
pub struct Tally {
    pub rows: u64,
    pub two_param: u64,
    pub five_param: u64,
    pub six_param: u64,
    pub with_g: u64,
    pub with_bp: u64,
    pub with_rp: u64,
    pub with_rv: u64,
    pub xp_continuous: u64,
    pub xp_sampled: u64,
}

impl Tally {
    pub fn add(&mut self, r: &RawSource) {
        self.rows += 1;
        match r.flags & 3 {
            0 => self.two_param += 1,
            1 => self.five_param += 1,
            _ => self.six_param += 1,
        }
        self.with_g += !r.flux_g.is_nan() as u64;
        self.with_bp += !r.flux_bp.is_nan() as u64;
        self.with_rp += !r.flux_rp.is_nan() as u64;
        self.with_rv += !r.radial_velocity.is_nan() as u64;
        self.xp_continuous += (r.flags & flag::XP_CONTINUOUS != 0) as u64;
        self.xp_sampled += (r.flags & flag::XP_SAMPLED != 0) as u64;
    }
}

/// Read a (decompressed) CSV stream and hand every record to `sink`.
pub fn read_csv<R: std::io::BufRead>(
    mut input: R,
    mut sink: impl FnMut(&RawSource) -> std::io::Result<()>,
) -> Result<Tally, String> {
    let mut line = Vec::with_capacity(4096);
    let mut cols: Option<Columns> = None;
    let mut tally = Tally::default();
    let mut nr = 0u64;
    loop {
        line.clear();
        let n = input.read_until(b'\n', &mut line).map_err(|e| format!("line {nr}: {e}"))?;
        if n == 0 {
            break;
        }
        nr += 1;
        while line.last().is_some_and(|b| *b == b'\n' || *b == b'\r') {
            line.pop();
        }
        if line.is_empty() || line[0] == b'#' {
            continue;
        }
        match &cols {
            None => cols = Some(Columns::from_header(text(&line))?),
            Some(c) => {
                let r = c.parse(&line).map_err(|e| format!("line {nr}: {e}"))?;
                tally.add(&r);
                sink(&r).map_err(|e| format!("line {nr}: write: {e}"))?;
            }
        }
    }
    if tally.rows == 0 {
        return Err("no data rows".into());
    }
    Ok(tally)
}
