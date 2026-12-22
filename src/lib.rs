//! `nordic-gnss` — deterministic GNSS positioning engine written from scratch in Rust.
//!
//! Phase 1 implements bare GPS L1 Single Point Positioning (SPP):
//! - GPS time representation and calendar conversion (`time`)
//! - Geodetic coordinate transformations ECEF <-> WGS84 -> ENU (`coords`)
//! - Broadcast Keplerian satellite orbits via Newton-Raphson (`orbit`)
//! - RINEX 3.04 `.obs` and `.nav` parsing (`rinex`)
//! - Nonlinear Gauss-Newton least-squares solver in ECEF (`solver`)
//! - Constellation geometry (DOP) and ENU validation metrics (`metrics`)

pub mod constants;
pub mod coords;
pub mod corrections;
pub mod metrics;
pub mod orbit;
pub mod report;
pub mod rinex;
pub mod solver;
pub mod time;
pub mod troposphere;
pub mod types;
