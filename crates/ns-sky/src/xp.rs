//! Gaia XP mean spectra in the continuous representation: 55 BP and 55 RP
//! basis-function coefficients per source.

use bytemuck::{Pod, Zeroable};

pub const N_BASES: usize = 55;

#[derive(Clone, Copy, Debug, Pod, Zeroable, PartialEq)]
#[repr(C)]
pub struct XpRecord {
    pub source_id: u64,
    pub n_bp: u16,
    pub n_rp: u16,
    pub pad: u32,
    pub bp: [f32; N_BASES],
    pub rp: [f32; N_BASES],
}
const _: () = assert!(size_of::<XpRecord>() == 456);

pub struct XpColumns {
    n: usize,
    at: [usize; 5],
}

/// Split a CSV row at the commas outside double quotes.
fn fields<'a>(line: &'a [u8], out: &mut Vec<&'a [u8]>) {
    out.clear();
    let (mut start, mut quoted) = (0, false);
    for (i, b) in line.iter().enumerate() {
        match b {
            b'"' => quoted = !quoted,
            b',' if !quoted => {
                out.push(&line[start..i]);
                start = i + 1;
            }
            _ => {}
        }
    }
    out.push(&line[start..]);
}

fn array(s: &[u8]) -> Result<[f32; N_BASES], String> {
    let t = std::str::from_utf8(s).map_err(|e| e.to_string())?;
    let t = t.trim_matches(|c| matches!(c, '"' | '(' | ')' | '[' | ']' | '{' | '}' | ' '));
    let mut a = [0f32; N_BASES];
    let mut n = 0;
    for v in t.split(',') {
        let v: f32 = v.trim().parse().map_err(|e| format!("coefficient {v:?}: {e}"))?;
        if n == N_BASES || !v.is_finite() {
            return Err(format!("coefficient {n}: {v}"));
        }
        a[n] = v;
        n += 1;
    }
    if n != N_BASES {
        return Err(format!("{n} coefficients, expected {N_BASES}"));
    }
    Ok(a)
}

impl XpColumns {
    pub fn from_header(l: &str) -> Result<Self, String> {
        let names: Vec<&str> = l.trim_end().split(',').map(|s| s.trim_matches('"')).collect();
        let f = |w: &str| names.iter().position(|n| *n == w).ok_or(format!("column {w} missing"));
        Ok(Self { n: names.len(), at: [f("source_id")?, f("bp_n_relevant_bases")?, f("rp_n_relevant_bases")?, f("bp_coefficients")?, f("rp_coefficients")?] })
    }
    /// Ok(None) for a source without one of the two spectra.
    pub fn parse<'a>(&self, line: &'a [u8], buf: &mut Vec<&'a [u8]>) -> Result<Option<XpRecord>, String> {
        fields(line, buf);
        if buf.len() != self.n {
            return Err(format!("{} fields, header has {}", buf.len(), self.n));
        }
        let int = |k: usize| -> Result<u64, String> {
            let s = std::str::from_utf8(buf[self.at[k]]).map_err(|e| e.to_string())?;
            s.parse().map_err(|e| format!("{s:?}: {e}"))
        };
        let (b, r) = (buf[self.at[3]], buf[self.at[4]]);
        if b.is_empty() || r.is_empty() || b == b"null" || r == b"null" {
            return Ok(None);
        }
        Ok(Some(XpRecord { source_id: int(0)?, n_bp: int(1)? as u16, n_rp: int(2)? as u16, pad: 0, bp: array(b)?, rp: array(r)? }))
    }
}

pub fn read_csv<R: std::io::BufRead>(mut input: R, mut sink: impl FnMut(&XpRecord)) -> Result<(u64, u64), String> {
    let (mut line, mut cols, mut nr, mut kept, mut skipped) = (vec![], None, 0u64, 0, 0);
    loop {
        line.clear();
        if input.read_until(b'\n', &mut line).map_err(|e| format!("line {nr}: {e}"))? == 0 {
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
            None => cols = Some(XpColumns::from_header(std::str::from_utf8(&line).map_err(|e| e.to_string())?)?),
            Some(c) => match c.parse(&line, &mut vec![]).map_err(|e| format!("line {nr}: {e}"))? {
                Some(r) => { sink(&r); kept += 1; }
                None => skipped += 1,
            },
        }
    }
    if kept == 0 { return Err("no spectra".into()); }
    Ok((kept, skipped))
}
