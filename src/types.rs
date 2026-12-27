//! Core mathematical and GNSS domain types shared across the crate.
//!
//! All physical quantities carry explicit unit suffixes (`_m`, `_rad`, `_s`)
//! to prevent unit mix-ups between radians/degrees or seconds/meters.

use std::ops::{Add, Neg, Sub};

use crate::constants::SPEED_OF_LIGHT;

/// 3D Cartesian vector (typically ECEF position in meters or a dimensionless unit vector).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Vec3 {
    pub x: f64,
    pub y: f64,
    pub z: f64,
}

impl Vec3 {
    /// Creates a new 3D vector.
    pub const fn new(x: f64, y: f64, z: f64) -> Self {
        Self { x, y, z }
    }

    /// Returns the zero vector `(0, 0, 0)`.
    pub const fn zero() -> Self {
        Self {
            x: 0.0,
            y: 0.0,
            z: 0.0,
        }
    }

    /// Returns `true` if all three components are finite (not `NaN` or `±inf`).
    pub fn is_finite(self) -> bool {
        self.x.is_finite() && self.y.is_finite() && self.z.is_finite()
    }

    /// Dot product `self · other`.
    pub fn dot(self, other: Self) -> f64 {
        self.x * other.x + self.y * other.y + self.z * other.z
    }

    /// Euclidean norm `||self||_2 = sqrt(x^2 + y^2 + z^2)`.
    pub fn norm(self) -> f64 {
        self.dot(self).sqrt()
    }

    /// Euclidean distance `||self - other||_2`.
    pub fn distance(self, other: Self) -> f64 {
        (self - other).norm()
    }

    /// Multiplies the vector by a scalar `s`.
    pub fn scale(self, s: f64) -> Self {
        Self {
            x: self.x * s,
            y: self.y * s,
            z: self.z * s,
        }
    }

    /// Returns the unit vector `self / ||self||`, or `None` if the vector has zero length.
    pub fn normalize(self) -> Option<Self> {
        let n = self.norm();
        if n == 0.0 || !n.is_finite() {
            return None;
        }
        Some(self.scale(1.0 / n))
    }
}

impl Add for Vec3 {
    type Output = Self;

    fn add(self, rhs: Self) -> Self::Output {
        Self {
            x: self.x + rhs.x,
            y: self.y + rhs.y,
            z: self.z + rhs.z,
        }
    }
}

impl Sub for Vec3 {
    type Output = Self;

    fn sub(self, rhs: Self) -> Self::Output {
        Self {
            x: self.x - rhs.x,
            y: self.y - rhs.y,
            z: self.z - rhs.z,
        }
    }
}

impl Neg for Vec3 {
    type Output = Self;

    fn neg(self) -> Self::Output {
        Self {
            x: -self.x,
            y: -self.y,
            z: -self.z,
        }
    }
}

/// Geodetic coordinates on the WGS84 reference ellipsoid.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Geodetic {
    /// Geodetic latitude φ [rad], in `[-π/2, π/2]`.
    pub lat_rad: f64,
    /// Geodetic longitude λ [rad], in `[-π, π]`.
    pub lon_rad: f64,
    /// Ellipsoidal height h above WGS84 [m].
    pub height_m: f64,
}

impl Geodetic {
    /// Creates geodetic coordinates from radians and meters.
    pub const fn new(lat_rad: f64, lon_rad: f64, height_m: f64) -> Self {
        Self {
            lat_rad,
            lon_rad,
            height_m,
        }
    }

    /// Creates geodetic coordinates from degrees and meters.
    pub fn from_degrees(lat_deg: f64, lon_deg: f64, height_m: f64) -> Self {
        Self {
            lat_rad: lat_deg.to_radians(),
            lon_rad: lon_deg.to_radians(),
            height_m,
        }
    }

    /// Returns geodetic latitude in degrees.
    pub fn lat_deg(self) -> f64 {
        self.lat_rad.to_degrees()
    }

    /// Returns geodetic longitude in degrees.
    pub fn lon_deg(self) -> f64 {
        self.lon_rad.to_degrees()
    }
}

/// Local tangent-plane vector in East-North-Up (ENU) coordinates [m].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Enu {
    pub east_m: f64,
    pub north_m: f64,
    pub up_m: f64,
}

impl Enu {
    /// Creates a new ENU vector in meters.
    pub const fn new(east_m: f64, north_m: f64, up_m: f64) -> Self {
        Self {
            east_m,
            north_m,
            up_m,
        }
    }

    /// Horizontal magnitude `sqrt(E^2 + N^2)` [m].
    pub fn horizontal_norm(self) -> f64 {
        self.east_m.hypot(self.north_m)
    }

    /// 3D magnitude `sqrt(E^2 + N^2 + U^2)` [m].
    pub fn norm_3d(self) -> f64 {
        (self.east_m * self.east_m + self.north_m * self.north_m + self.up_m * self.up_m).sqrt()
    }
}

/// Satellite look angles from a receiver's local horizon.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AzEl {
    /// Azimuth clockwise from local North [rad].
    pub az_rad: f64,
    /// Elevation angle above the local horizon [rad].
    pub el_rad: f64,
}

impl AzEl {
    /// Creates azimuth/elevation angles in radians.
    pub const fn new(az_rad: f64, el_rad: f64) -> Self {
        Self { az_rad, el_rad }
    }

    /// Returns azimuth in degrees.
    pub fn az_deg(self) -> f64 {
        self.az_rad.to_degrees()
    }

    /// Returns elevation in degrees.
    pub fn el_deg(self) -> f64 {
        self.el_rad.to_degrees()
    }
}

/// Computed GPS satellite state at signal transmission time `t_tx`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SatelliteState {
    /// GPS satellite PRN number (`1..=32`).
    pub prn: u8,
    /// Satellite position in ECEF at transmission time [m].
    pub pos_ecef: Vec3,
    /// Satellite velocity in ECEF at transmission time [m/s] (analytical IS-GPS-200 derivative).
    pub vel_ecef: Vec3,
    /// Polynomial satellite clock bias correction δt^s [s].
    pub clock_bias_s: f64,
    /// Polynomial satellite clock drift rate d(δt^s)/dt = a_f1 + 2*a_f2*(t - t_oc) [s/s].
    pub clock_drift_s_per_s: f64,
    /// Einstein relativistic eccentricity clock correction Δt_rel [s] (Phase 2).
    pub relativistic_clock_s: f64,
    /// Time derivative of relativistic clock correction d(Δt_rel)/dt = F * e * sqrt(A) * cos(E_k) * E_dot [s/s].
    pub relativistic_clock_drift_s_per_s: f64,
    /// Broadcast group delay differential T_GD [s] (IS-GPS-200 §20.3.3.3.3.2;
    /// subtracted from satellite clock in single-frequency L1 mode, cancels in L1/L2 IF).
    pub tgd_s: f64,
}

/// Dimensionless Dilution of Precision (DOP) metrics derived from `(H^T H)^(-1)`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Dop {
    /// Geometric DOP: `sqrt(PDOP^2 + TDOP^2)`.
    pub gdop: f64,
    /// Position (3D) DOP: `sqrt(q_EE + q_NN + q_UU)`.
    pub pdop: f64,
    /// Horizontal DOP: `sqrt(q_EE + q_NN)`.
    pub hdop: f64,
    /// Vertical DOP: `sqrt(q_UU)`.
    pub vdop: f64,
    /// Time DOP: `sqrt(q_tt)`.
    pub tdop: f64,
}

/// Single-epoch Single Point Positioning (SPP) solution from the Gauss-Newton solver.
#[derive(Debug, Clone, PartialEq)]
pub struct EpochSolution {
    /// Estimated receiver position in ECEF [m].
    pub pos_ecef: Vec3,
    /// Estimated receiver clock bias scaled by `c` (`b = c * δt_r`) [m].
    pub clock_bias_m: f64,
    /// Cofactor matrix `Q_ECEF = (H^T H)^(-1)` in ECEF/clock space.
    pub q_ecef: [[f64; 4]; 4],
    /// Post-fit pseudorange residuals for the satellites used [m].
    pub residuals_m: Vec<f64>,
    /// Number of satellites included in the final least-squares solution.
    pub satellites_used: usize,
    /// States of the satellites included in the final solution (ECEF position & clock bias).
    pub satellites: Vec<SatelliteState>,
    /// Number of Gauss-Newton iterations executed until convergence.
    pub iterations: usize,
}

impl EpochSolution {
    /// Returns the estimated receiver clock bias `δt_r = b / c` in seconds.
    pub fn clock_bias_s(&self) -> f64 {
        self.clock_bias_m / SPEED_OF_LIGHT
    }
}
