//! Minimal FITS binary-table reader for HST spectra (big-endian `D`, `E` and
//! `I` scalar columns only; anything else is an error).

pub struct Table {
    pub names: Vec<String>,
    pub cols: Vec<Vec<f64>>,
}

impl Table {
    pub fn col(&self, name: &str) -> &[f64] {
        let i = self.names.iter().position(|n| n == name).unwrap_or_else(|| panic!("no column {name} in {:?}", self.names));
        &self.cols[i]
    }
}

type Cards = std::collections::HashMap<String, String>;

fn header(b: &[u8], mut o: usize) -> Result<(Cards, usize), String> {
    let mut h = Cards::new();
    loop {
        let block = b.get(o..o + 2880).ok_or("truncated FITS header")?;
        o += 2880;
        for c in block.chunks(80) {
            let c = std::str::from_utf8(c).map_err(|e| e.to_string())?;
            if c.trim_end() == "END" {
                return Ok((h, o));
            }
            if &c[8..10] == "= " {
                let v = c[10..].trim();
                let v = match v.strip_prefix('\'') {
                    Some(q) => q.split('\'').next().unwrap_or("").trim(),
                    None => v.split('/').next().unwrap_or("").trim(),
                };
                h.insert(c[..8].trim().to_string(), v.to_string());
            }
        }
    }
}

fn int(h: &Cards, k: &str) -> Result<usize, String> {
    h.get(k).ok_or(format!("no {k}"))?.parse::<i64>().map(|v| v.unsigned_abs() as usize).map_err(|e| format!("{k}: {e}"))
}

/// First binary-table extension of the file.
pub fn read_table(b: &[u8]) -> Result<Table, String> {
    let (h0, o) = header(b, 0)?;
    if int(&h0, "NAXIS")? != 0 {
        return Err("primary HDU is not empty".into());
    }
    let (h, o) = header(b, o)?;
    if h.get("XTENSION").map(String::as_str) != Some("BINTABLE") {
        return Err(format!("extension is {:?}", h.get("XTENSION")));
    }
    let (row, n, nf) = (int(&h, "NAXIS1")?, int(&h, "NAXIS2")?, int(&h, "TFIELDS")?);
    let data = b.get(o..o + row * n).ok_or("truncated FITS table")?;
    let (mut names, mut cols, mut at) = (vec![], vec![], 0);
    for i in 1..=nf {
        let form = h.get(&format!("TFORM{i}")).ok_or("no TFORM")?.trim_start_matches('1').to_string();
        let w = match form.as_str() {
            "D" => 8,
            "E" => 4,
            "I" => 2,
            f => return Err(format!("TFORM{i} = {f}")),
        };
        names.push(h.get(&format!("TTYPE{i}")).ok_or("no TTYPE")?.clone());
        cols.push(
            data.chunks_exact(row)
                .map(|r| match w {
                    8 => f64::from_be_bytes(r[at..at + 8].try_into().unwrap()),
                    4 => f32::from_be_bytes(r[at..at + 4].try_into().unwrap()) as f64,
                    _ => i16::from_be_bytes(r[at..at + 2].try_into().unwrap()) as f64,
                })
                .collect(),
        );
        at += w;
    }
    if at != row {
        return Err(format!("row length {row}, columns fill {at}"));
    }
    Ok(Table { names, cols })
}
