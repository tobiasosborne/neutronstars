//! The instrument between spectral radiance and a screen. See `API.md`.

pub mod bessel;
pub mod camera;
pub mod design;
pub mod engine;
pub mod error;
pub mod files;
pub mod fits;
pub mod frame;
pub mod gamut;
pub mod glare;
pub mod kernel;
pub mod minimax;
pub mod observer;
pub mod overlay;
pub mod polar;
pub mod projector;
pub mod psf;
pub mod pyramid;
mod simd;
pub mod tone;
pub mod transfer;
pub mod video;

pub use camera::Camera;
pub use error::{DisplayError, Result};
pub use frame::{SpectralFrame, StokesFrame, XyzFrame};
pub use glare::Glare;
pub use observer::Observer;
pub use projector::Projector;
