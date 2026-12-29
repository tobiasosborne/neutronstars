//! Frame renderer of the neutron-star flyby. See `API.md`.
//!
//! One frame is the sum of three parts, each carried exactly by the scheme
//! that fits it: lensed point sources (every catalogue star is transformed and
//! deposited, no sampling), the star's own surface (interpolated from a polar
//! grid, limb integrated analytically) and diffuse light (smooth, so evaluated
//! on a coarse grid of rays).

pub mod camera;
pub mod clock;
pub mod diffuse;
pub mod disc;
pub mod fits;
pub mod frame;
pub mod heat;
pub mod lens;
pub mod limb;
pub mod math;
pub mod mock;
pub mod optics;
pub mod psf;
pub mod simd;
pub mod spectra;
pub mod stars;
pub mod surface;

pub use camera::{Camera, Pointing, Projection};
pub use clock::{Clock, FrameTime};
pub use diffuse::DiffuseSky;
pub use frame::{Frame, FrameReport, Scene, render_frame, render_tiles};
pub use optics::{CameraEvent, Optics, Provenance, RadialLens};
pub use spectra::SpectralLibrary;
pub use stars::PointCatalogue;
pub use surface::SurfaceRadiance;
