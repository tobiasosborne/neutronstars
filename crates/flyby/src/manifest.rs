//! What stands behind a frame: every parameter, the commit, the hash of every
//! data file, and for every equation its `truth/` entry with source and quote.

use serde_json::{Map, Value, json};
use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

/// Equations the renderer itself applies.
pub const RENDER_TRUTH: [&str; 16] = [
    "gr.static-tetrad",
    "gr.camera-four-velocity-static-frame",
    "gr.tetrad-lorentz-transformation",
    "gr.camera-aberration",
    "gr.camera-projection-convention",
    "gr.frequency-ratio-general",
    "gr.frequency-redshift",
    "gr.doppler-factor-sr",
    "gr.invariant-inu-over-nu3",
    "gr.intensity-g-cubed",
    "gr.approx-opaque-surface",
    "pipeline.camera-tetrad-projection",
    "pipeline.star-scale-adaptive",
    "pipeline.time-remapping",
    "pipeline.stokes-iau",
    "pipeline.polarisation-transport",
];

/// What every frame assumes, in the reader's words. `Session::assumptions` adds
/// what the shot at hand assumes.
pub const ASSUMPTIONS: [&str; 8] = [
    "Light from the sky is unpolarised: Q = U = V = 0 outside the star.",
    "Q, U and V reach the camera as they left the surface, up to the rotation of the image axes and the frequency shift; vacuum birefringence outside the star is not applied.",
    "The surface is at rest in the static frame: the 7 s spin moves the equator at 4e-5 c. The rotation phase is taken at the time light left the point below the camera.",
    "Extinction of every source is the one seen from the Sun (PRD, Scope).",
    "The core PSF is the band limit of the pixel grid, a cubic B-spline of sigma 0.577 px. Diffraction and glare belong to ns-display.",
    "Images of order higher than the secondary do not exist: the star is larger than its photon sphere.",
    "The sky catalogue holds positions and fluxes at one epoch; sources do not move or vary during the flyby.",
    "Mass, radius, distance, field, temperature and angles of the star are inputs. They rest on published fits to spectra and timing (the shot's `basis`) or are free choices (the shot's `notes`); this code does not derive them.",
];

pub fn repo() -> PathBuf {
    std::env::var_os("FLYBY_REPO").map_or_else(|| PathBuf::from(concat!(env!("CARGO_MANIFEST_DIR"), "/../..")), PathBuf::from)
}

/// The `truth/` database: id -> entry, plus the hash of each file.
pub struct Truth {
    entries: BTreeMap<String, (String, toml::Value)>,
    hashes: BTreeMap<String, String>,
}

impl Truth {
    pub fn open(dir: &Path) -> Result<Truth, String> {
        let mut t = Truth { entries: BTreeMap::new(), hashes: BTreeMap::new() };
        let rd = std::fs::read_dir(dir).map_err(|e| format!("{}: {e}", dir.display()))?;
        for f in rd {
            let p = f.map_err(|e| e.to_string())?.path();
            if p.extension().is_none_or(|e| e != "toml") {
                continue;
            }
            let name = p.file_name().unwrap().to_string_lossy().to_string();
            let text = std::fs::read_to_string(&p).map_err(|e| format!("{}: {e}", p.display()))?;
            t.hashes.insert(name.clone(), crate::hash::bytes(text.as_bytes()));
            let v: toml::Value = toml::from_str(&text).map_err(|e| format!("{}: {e}", p.display()))?;
            for e in v.get("entry").and_then(|e| e.as_array()).into_iter().flatten() {
                let id = e.get("id").and_then(|i| i.as_str()).ok_or(format!("{name}: entry without id"))?;
                t.entries.insert(id.to_string(), (name.clone(), e.clone()));
            }
        }
        Ok(t)
    }
    /// Source, place and quote of each entry. Unknown and rejected ids are errors.
    pub fn cite(&self, ids: &[String]) -> Result<Value, String> {
        let mut m = Map::new();
        for id in ids {
            let (file, e) = self.entries.get(id).ok_or(format!("no truth entry {id}"))?;
            let s = |k: &str| e.get(k).and_then(|v| v.as_str()).unwrap_or("").to_string();
            if s("status") == "rejected" {
                return Err(format!("truth entry {id} is rejected"));
            }
            m.insert(
                id.clone(),
                json!({ "status": s("status"), "source": s("source"), "locator": s("locator"), "quote": s("anchor"),
                        "file": file, "file_sha256": self.hashes[file] }),
            );
        }
        Ok(Value::Object(m))
    }
}
