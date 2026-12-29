//! Hydrogen and radiation in the strong magnetic field of a neutron star.
//! See `API.md` for the calls, units and conventions.

#![allow(clippy::needless_range_loop)]

pub mod atoms;
pub mod bound;
pub mod constants;
pub mod coulomb;
pub mod distorted;
pub mod dual;
pub mod eos;
mod excess_table;
pub mod ffmag;
pub mod gaunt;
pub mod hydrogen;
pub mod linalg;
pub mod modes;
pub mod moving;
pub mod opacity;
pub mod saha;
pub mod special;
pub mod vacuum;

pub use dual::D2;
pub use eos::Eos;
pub use opacity::{Config, Error, Line, Matter, Micro, ModeOpacity, ModeOpacityD, NonBorn, Point, Slab, VacuumResonance};
