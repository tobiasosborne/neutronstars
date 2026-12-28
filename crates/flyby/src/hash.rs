//! SHA-256 of files and of radiance.

use sha2::{Digest, Sha256};
use std::path::Path;
use std::sync::Mutex;

pub fn hex(b: &[u8]) -> String {
    b.iter().map(|b| format!("{b:02x}")).collect()
}

pub fn bytes(b: &[u8]) -> String {
    hex(&Sha256::digest(b))
}

pub fn file(p: &Path) -> Result<String, String> {
    let mut f = std::fs::File::open(p).map_err(|e| format!("{}: {e}", p.display()))?;
    let mut h = Sha256::new();
    std::io::copy(&mut f, &mut h).map_err(|e| format!("{}: {e}", p.display()))?;
    Ok(hex(&h.finalize()))
}

/// Hash of a frame that does not depend on the order in which tiles finish:
/// SHA-256 over the tiles' own SHA-256, ordered by (y0, x0). A tile hashes
/// x0, y0, w, h as u32, its I values, and its Q, U, V values unless all are zero,
/// all little-endian.
#[derive(Default)]
pub struct FrameHash(Mutex<Vec<((usize, usize), [u8; 32])>>);

impl FrameHash {
    pub fn tile(&self, t: &ns_render::frame::Tile) {
        let mut h = Sha256::new();
        for v in [t.x0, t.y0, t.w, t.h] {
            h.update((v as u32).to_le_bytes());
        }
        let mut buf = [0u8; 4096];
        let quv = t.quv.filter(|q| q.iter().any(|v| *v != 0.0)).unwrap_or(&[]);
        for v in [t.i, quv] {
            for c in v.chunks(1024) {
                for (o, v) in buf.as_chunks_mut::<4>().0.iter_mut().zip(c) {
                    *o = v.to_le_bytes();
                }
                h.update(&buf[..4 * c.len()]);
            }
        }
        self.0.lock().unwrap().push(((t.y0, t.x0), h.finalize().into()));
    }
    pub fn finish(self) -> String {
        let mut v = self.0.into_inner().unwrap();
        v.sort();
        let mut h = Sha256::new();
        v.iter().for_each(|(_, d)| h.update(d));
        hex(&h.finalize())
    }
}
