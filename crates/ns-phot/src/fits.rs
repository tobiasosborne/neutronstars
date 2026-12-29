//! A reader for the FITS binary tables of the STScI calibration archive.
//!
//! Scope: one-dimensional `BINTABLE` extensions with scalar columns of type `E`, `D`,
//! `K`, `J`, `I`, `B` and fixed-width strings `nA`. Anything else is an error.

use crate::error::{PhotError, Result};
use std::path::Path;

const BLOCK: usize = 2880;
const CARD: usize = 80;

#[derive(Clone, Copy, Debug, PartialEq)]
enum Kind {
    F32,
    F64,
    I64,
    I32,
    I16,
    U8,
    Text(usize),
}

impl Kind {
    fn width(self) -> usize {
        match self {
            Kind::F32 | Kind::I32 => 4,
            Kind::F64 | Kind::I64 => 8,
            Kind::I16 => 2,
            Kind::U8 => 1,
            Kind::Text(n) => n,
        }
    }
}

#[derive(Debug)]
struct Column {
    name: String,
    unit: String,
    kind: Kind,
    offset: usize,
}

/// The first binary table of a FITS file.
#[derive(Debug)]
pub struct Table {
    path: String,
    columns: Vec<Column>,
    rows: usize,
    row_bytes: usize,
    data: Vec<u8>,
}

type Header = Vec<(String, String)>;

/// Value of a header card: quoted strings are unquoted, comments dropped.
fn card_value(raw: &str) -> String {
    let raw = raw.trim_start();
    if let Some(rest) = raw.strip_prefix('\'') {
        let mut out = String::new();
        let mut chars = rest.chars().peekable();
        while let Some(c) = chars.next() {
            if c == '\'' {
                if chars.peek() == Some(&'\'') {
                    chars.next();
                } else {
                    break;
                }
            }
            out.push(c);
        }
        return out.trim_end().to_string();
    }
    raw.split('/').next().unwrap_or("").trim().to_string()
}

fn header(bytes: &[u8], start: usize, path: &str) -> Result<(Header, usize)> {
    let mut cards = Vec::new();
    let mut at = start;
    loop {
        let Some(block) = bytes.get(at..at + BLOCK) else {
            return Err(PhotError::File(format!("{path}: header at byte {start} has no END card")));
        };
        at += BLOCK;
        for card in block.chunks_exact(CARD) {
            let Ok(card) = std::str::from_utf8(card) else {
                return Err(PhotError::File(format!("{path}: non-ASCII header card")));
            };
            let key = card[..8].trim_end();
            if key == "END" {
                return Ok((cards, at));
            }
            if card[8..].starts_with("= ") {
                cards.push((key.to_string(), card_value(&card[10..])));
            }
        }
    }
}

fn get<'a>(h: &'a Header, key: &str) -> Option<&'a str> {
    h.iter().find(|(k, _)| k == key).map(|(_, v)| v.as_str())
}

fn int(h: &Header, key: &str, path: &str) -> Result<usize> {
    let v = get(h, key).ok_or_else(|| PhotError::File(format!("{path}: no {key} card")))?;
    v.parse().map_err(|_| PhotError::File(format!("{path}: {key} = {v:?} is not a count")))
}

/// Bytes of the data unit that follows a header, padded to whole blocks.
fn data_bytes(h: &Header, path: &str) -> Result<usize> {
    let naxis = int(h, "NAXIS", path)?;
    if naxis == 0 {
        return Ok(0);
    }
    let bitpix: i64 = get(h, "BITPIX")
        .and_then(|v| v.parse().ok())
        .ok_or_else(|| PhotError::File(format!("{path}: bad BITPIX")))?;
    let mut n = 1;
    for i in 1..=naxis {
        n *= int(h, &format!("NAXIS{i}"), path)?;
    }
    if get(h, "PCOUNT").is_some() {
        n += int(h, "PCOUNT", path)?;
    }
    Ok((n * (bitpix.unsigned_abs() as usize / 8)).div_ceil(BLOCK) * BLOCK)
}

fn kind(form: &str, path: &str) -> Result<Kind> {
    let split = form.find(|c: char| !c.is_ascii_digit()).unwrap_or(form.len());
    let repeat: usize = if split == 0 { 1 } else { form[..split].parse().unwrap_or(0) };
    match (&form[split..], repeat) {
        ("E", 1) => Ok(Kind::F32),
        ("D", 1) => Ok(Kind::F64),
        ("K", 1) => Ok(Kind::I64),
        ("J", 1) => Ok(Kind::I32),
        ("I", 1) => Ok(Kind::I16),
        ("B", 1) => Ok(Kind::U8),
        ("A", n) if n > 0 => Ok(Kind::Text(n)),
        _ => Err(PhotError::File(format!("{path}: unsupported TFORM {form:?}"))),
    }
}

impl Table {
    pub fn open(path: &Path) -> Result<Table> {
        let name = path.display().to_string();
        let bytes = std::fs::read(path).map_err(|e| PhotError::File(format!("{name}: {e}")))?;
        Table::parse(&bytes, &name)
    }

    pub fn parse(bytes: &[u8], path: &str) -> Result<Table> {
        let (primary, mut at) = header(bytes, 0, path)?;
        if get(&primary, "SIMPLE") != Some("T") {
            return Err(PhotError::File(format!("{path}: not a FITS file (no SIMPLE = T)")));
        }
        at += data_bytes(&primary, path)?;
        let (h, start) = header(bytes, at, path)?;
        if get(&h, "XTENSION") != Some("BINTABLE") {
            return Err(PhotError::File(format!("{path}: first extension is {:?}", get(&h, "XTENSION"))));
        }
        let row_bytes = int(&h, "NAXIS1", path)?;
        let rows = int(&h, "NAXIS2", path)?;
        let mut columns = Vec::new();
        let mut offset = 0;
        for i in 1..=int(&h, "TFIELDS", path)? {
            let form = get(&h, &format!("TFORM{i}"))
                .ok_or_else(|| PhotError::File(format!("{path}: no TFORM{i}")))?;
            for bad in ["TSCAL", "TZERO"] {
                if let Some(v) = get(&h, &format!("{bad}{i}")) {
                    return Err(PhotError::File(format!("{path}: scaled column {bad}{i} = {v}")));
                }
            }
            let kind = kind(form, path)?;
            columns.push(Column {
                name: get(&h, &format!("TTYPE{i}")).unwrap_or("").to_uppercase(),
                unit: get(&h, &format!("TUNIT{i}")).unwrap_or("").to_uppercase(),
                kind,
                offset,
            });
            offset += kind.width();
        }
        if offset != row_bytes {
            return Err(PhotError::File(format!("{path}: columns span {offset} bytes, NAXIS1 = {row_bytes}")));
        }
        let data = bytes
            .get(start..start + rows * row_bytes)
            .ok_or_else(|| PhotError::File(format!("{path}: truncated, {rows} rows of {row_bytes} bytes promised")))?
            .to_vec();
        Ok(Table { path: path.to_string(), columns, rows, row_bytes, data })
    }

    pub fn rows(&self) -> usize {
        self.rows
    }

    fn column(&self, name: &str) -> Result<&Column> {
        self.columns.iter().find(|c| c.name == name).ok_or_else(|| {
            let have: Vec<_> = self.columns.iter().map(|c| c.name.as_str()).collect();
            PhotError::File(format!("{}: no column {name}, have {have:?}", self.path))
        })
    }

    /// Unit string of a column, upper case.
    pub fn unit(&self, name: &str) -> Result<&str> {
        Ok(&self.column(name)?.unit)
    }

    /// A numeric column as `f64`.
    pub fn numbers(&self, name: &str) -> Result<Vec<f64>> {
        let c = self.column(name)?;
        self.data
            .chunks_exact(self.row_bytes)
            .map(|row| {
                let b = &row[c.offset..c.offset + c.kind.width()];
                match c.kind {
                    Kind::F32 => Ok(f32::from_be_bytes(b.try_into().unwrap()) as f64),
                    Kind::F64 => Ok(f64::from_be_bytes(b.try_into().unwrap())),
                    Kind::I64 => Ok(i64::from_be_bytes(b.try_into().unwrap()) as f64),
                    Kind::I32 => Ok(i32::from_be_bytes(b.try_into().unwrap()) as f64),
                    Kind::I16 => Ok(i16::from_be_bytes(b.try_into().unwrap()) as f64),
                    Kind::U8 => Ok(b[0] as f64),
                    Kind::Text(_) => Err(PhotError::File(format!("{}: column {name} holds text", self.path))),
                }
            })
            .collect()
    }

    /// A string column, trailing blanks and NULs removed.
    pub fn strings(&self, name: &str) -> Result<Vec<String>> {
        let c = self.column(name)?;
        let Kind::Text(n) = c.kind else {
            return Err(PhotError::File(format!("{}: column {name} is not text", self.path)));
        };
        Ok(self
            .data
            .chunks_exact(self.row_bytes)
            .map(|row| {
                let s = String::from_utf8_lossy(&row[c.offset..c.offset + n]).into_owned();
                s.trim_end_matches(['\0', ' ']).to_string()
            })
            .collect())
    }
}
