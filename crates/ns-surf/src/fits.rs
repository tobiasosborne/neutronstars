//! Minimal reader for FITS binary tables (gzipped or plain), enough for OGIP
//! spectra, effective areas and redistribution matrices.

use std::collections::HashMap;
use std::io::Read;
use std::path::Path;

pub struct Table {
    pub header: HashMap<String, String>,
    rows: usize,
    row_len: usize,
    cols: Vec<Column>,
    data: Vec<u8>,
    heap: usize,
}

#[derive(Clone, Debug)]
struct Column {
    name: String,
    offset: usize,
    repeat: usize,
    kind: u8,
    /// element type inside a variable-length descriptor
    inner: u8,
    scale: f64,
    zero: f64,
}

fn size(kind: u8) -> usize {
    match kind {
        b'L' | b'B' | b'A' => 1,
        b'I' => 2,
        b'J' | b'E' => 4,
        b'D' | b'K' | b'P' => 8,
        b'Q' => 16,
        other => panic!("fits: unsupported column type {}", other as char),
    }
}

fn number(kind: u8, b: &[u8]) -> f64 {
    match kind {
        b'B' => b[0] as f64,
        b'I' => i16::from_be_bytes(b[..2].try_into().unwrap()) as f64,
        b'J' => i32::from_be_bytes(b[..4].try_into().unwrap()) as f64,
        b'K' => i64::from_be_bytes(b[..8].try_into().unwrap()) as f64,
        b'E' => f32::from_be_bytes(b[..4].try_into().unwrap()) as f64,
        b'D' => f64::from_be_bytes(b[..8].try_into().unwrap()),
        other => panic!("fits: column type {} is not numeric", other as char),
    }
}

/// Read every binary-table extension of a file.
pub fn read_tables(path: &Path) -> Vec<Table> {
    let raw = std::fs::read(path).unwrap_or_else(|e| panic!("fits: cannot read {}: {e}", path.display()));
    let bytes = if raw.starts_with(&[0x1f, 0x8b]) {
        let mut out = Vec::new();
        flate2::read::MultiGzDecoder::new(&raw[..])
            .read_to_end(&mut out)
            .unwrap_or_else(|e| panic!("fits: gzip error in {}: {e}", path.display()));
        out
    } else {
        raw
    };
    let mut pos = 0;
    let mut tables = Vec::new();
    while pos + 2880 <= bytes.len() {
        let mut header = HashMap::new();
        'cards: loop {
            assert!(pos + 2880 <= bytes.len(), "fits: truncated header in {}", path.display());
            let block = &bytes[pos..pos + 2880];
            pos += 2880;
            for card in block.chunks(80) {
                let card = String::from_utf8_lossy(card);
                let key = card[..8].trim().to_string();
                if key == "END" {
                    break 'cards;
                }
                if card.get(8..10) == Some("= ") {
                    let body = &card[10..];
                    let value = if let Some(rest) = body.trim_start().strip_prefix('\'') {
                        rest.split('\'').next().unwrap_or("").trim().to_string()
                    } else {
                        body.split('/').next().unwrap_or("").trim().to_string()
                    };
                    header.insert(key, value);
                }
            }
        }
        let int = |k: &str| header.get(k).and_then(|v| v.parse::<i64>().ok()).unwrap_or(0);
        let naxis = int("NAXIS");
        let mut n = if naxis == 0 { 0 } else { (int("BITPIX").unsigned_abs() / 8) as usize };
        for a in 1..=naxis {
            n *= int(&format!("NAXIS{a}")) as usize;
        }
        n += int("PCOUNT") as usize * if naxis == 0 { 0 } else { 1 };
        assert!(pos + n <= bytes.len(), "fits: truncated data in {}", path.display());
        if header.get("XTENSION").is_some_and(|x| x == "BINTABLE") {
            let mut cols = Vec::new();
            let mut offset = 0;
            for f in 1..=int("TFIELDS") {
                let form = header[&format!("TFORM{f}")].clone();
                let split = form.find(|c: char| c.is_ascii_alphabetic()).unwrap();
                let repeat: usize = if split == 0 { 1 } else { form[..split].parse().unwrap() };
                let kind = form.as_bytes()[split];
                let inner = *form.as_bytes().get(split + 1).unwrap_or(&kind);
                let num = |k: String, d: f64| header.get(&k).and_then(|v| v.parse().ok()).unwrap_or(d);
                cols.push(Column {
                    name: header.get(&format!("TTYPE{f}")).cloned().unwrap_or_default(),
                    offset,
                    repeat,
                    kind,
                    inner,
                    scale: num(format!("TSCAL{f}"), 1.0),
                    zero: num(format!("TZERO{f}"), 0.0),
                });
                offset += repeat * size(kind);
            }
            let (rows, row_len) = (int("NAXIS2") as usize, int("NAXIS1") as usize);
            assert_eq!(offset, row_len, "fits: column widths disagree with NAXIS1 in {}", path.display());
            let heap = header.get("THEAP").and_then(|v| v.parse().ok()).unwrap_or(rows * row_len);
            tables.push(Table { rows, row_len, cols, data: bytes[pos..pos + n].to_vec(), heap, header });
        }
        pos += n.div_ceil(2880) * 2880;
    }
    tables
}

/// The one table with this EXTNAME.
pub fn read_table(path: &Path, extname: &[&str]) -> Table {
    read_tables(path)
        .into_iter()
        .find(|t| t.header.get("EXTNAME").is_some_and(|n| extname.contains(&n.as_str())))
        .unwrap_or_else(|| panic!("fits: no extension {extname:?} in {}", path.display()))
}

impl Table {
    pub fn len(&self) -> usize {
        self.rows
    }
    pub fn is_empty(&self) -> bool {
        self.rows == 0
    }
    pub fn key(&self, k: &str) -> f64 {
        let v = self.header.get(k).unwrap_or_else(|| panic!("fits: missing keyword {k}"));
        v.parse().unwrap_or_else(|_| panic!("fits: keyword {k} = {v:?} is not a number"))
    }
    pub fn has(&self, name: &str) -> bool {
        self.cols.iter().any(|c| c.name == name)
    }
    /// All elements of one cell, following variable-length descriptors.
    pub fn cell(&self, name: &str, row: usize) -> Vec<f64> {
        let c = self.cols.iter().find(|c| c.name == name).unwrap_or_else(|| panic!("fits: no column {name}"));
        let at = row * self.row_len + c.offset;
        let conv = |x: f64| x * c.scale + c.zero;
        if c.kind == b'P' || c.kind == b'Q' {
            let d = &self.data[at..];
            let (n, off) = if c.kind == b'P' {
                (number(b'J', d) as usize, number(b'J', &d[4..]) as usize)
            } else {
                (number(b'K', d) as usize, number(b'K', &d[8..]) as usize)
            };
            let s = size(c.inner);
            (0..n).map(|i| conv(number(c.inner, &self.data[self.heap + off + i * s..]))).collect()
        } else {
            let s = size(c.kind);
            (0..c.repeat).map(|i| conv(number(c.kind, &self.data[at + i * s..]))).collect()
        }
    }
    pub fn column(&self, name: &str) -> Vec<f64> {
        (0..self.rows).map(|r| self.cell(name, r)[0]).collect()
    }
}
