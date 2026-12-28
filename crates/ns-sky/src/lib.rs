//! The sky as a camera at RX J1856.5-3754 records it. See `API.md`.

pub mod astro;
pub mod catalogue;
pub mod distance;
pub mod fits;
pub mod healpix;
pub mod hip;
pub mod photometry;
pub mod raw;
pub mod sed;
pub mod sedgrid;
pub mod vec3;
pub use catalogue::{Route, Sky, Star};
