//! Linear WLS receiver velocity and clock-drift estimation from GPS L1 Doppler.
//!
//! Observation model (Misra & Enge Ch. 5; Kaplan & Hegarty Ch. 5; RTKLIB Appendix E.4):
//! `rho_dot = -lambda_1 * D_1`
//! `rho_dot = u · (v_s - v_r) + c * (dt_dot_r - dt_dot_s)`
//! `          + (Omega_e / c) * (v_s.x * r_r.y + r_s.x * v_r.y - v_s.y * r_r.x - r_s.y * v_r.x)`
//! where `u = (r_s - r_r) / ||r_s - r_r||` points from receiver to satellite and
//! positive `D_1` indicates an approaching satellite (`rho_dot < 0`).

use std::error::Error;
use std::fmt;

use crate::constants::{
    DEFAULT_ELEVATION_MASK_DEG, GPS_L1_WAVELENGTH_M, MAX_ACCEPTABLE_PDOP, MIN_SATELLITES_SPP,
    OMEGA_EARTH, SPEED_OF_LIGHT, SURFACE_RADIUS_THRESHOLD_M,
};
use crate::coords::{compute_az_el, enu_rotation_matrix, ecef_to_geodetic};
use crate::orbit::{compute_satellite_state, select_ephemeris, GpsEphemeris};
use crate::rinex::ObservationEpoch;
use crate::solver::{invert_4x4, SolverError};
use crate::troposphere::elevation_weight;
use crate::types::{Geodetic, SatelliteState, Vec3};

/// Error returned when Doppler velocity estimation fails.
#[derive(Debug, Clone, PartialEq)]
pub enum DopplerError {
    InsufficientSatellites { available: usize, required: usize },
    SingularGeometry { min_pivot: f64 },
    InvalidInput { reason: &'static str },
    NonFiniteResult,
}

impl fmt::Display for DopplerError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InsufficientSatellites {
                available,
                required,
            } => {
                write!(
                    f,
                    "[doppler] insufficient satellites: got {available}, need at least {required}"
                )
            }
            Self::SingularGeometry { min_pivot } => {
                write!(
                    f,
                    "[doppler] singular or ill-conditioned velocity geometry (pivot = {min_pivot:.3e})"
                )
            }
            Self::InvalidInput { reason } => {
                write!(f, "[doppler] invalid input: {reason}")
            }
            Self::NonFiniteResult => {
                write!(f, "[doppler] velocity solution contains non-finite values")
            }
        }
    }
}

impl Error for DopplerError {}

impl From<SolverError> for DopplerError {
    fn from(err: SolverError) -> Self {
        match err {
            SolverError::InsufficientSatellites {
                available,
                required,
            } => Self::InsufficientSatellites {
                available,
                required,
            },
            SolverError::SingularGeometry { min_pivot } => Self::SingularGeometry { min_pivot },
            SolverError::InvalidInput { reason } => Self::InvalidInput { reason },
            SolverError::DidNotConverge { .. } => Self::NonFiniteResult,
        }
    }
}

/// Configuration for single-epoch Doppler velocity estimation.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DopplerConfig {
    /// Minimum satellite elevation angle [deg] applied in [`solve_epoch_velocity`].
    pub elevation_mask_deg: f64,
    /// Enable first-order Sagnac range-rate term derived from `(Omega_e / c) * (x_s * y_r - y_s * x_r)`.
    pub use_sagnac: bool,
    /// Enable analytical relativistic clock drift `d(Delta_t_rel)/dt` in satellite clock rate.
    pub use_relativity: bool,
    /// Enable elevation-dependent WLS weights `w_i = sin^2(el_i)`.
    pub use_elevation_weights: bool,
}

impl DopplerConfig {
    /// Full physical range-rate model with Sagnac, relativistic drift, and elevation weighting.
    pub fn full() -> Self {
        Self {
            elevation_mask_deg: DEFAULT_ELEVATION_MASK_DEG,
            use_sagnac: true,
            use_relativity: true,
            use_elevation_weights: true,
        }
    }
}

impl Default for DopplerConfig {
    fn default() -> Self {
        Self::full()
    }
}

/// Receiver velocity in local East-North-Up (ENU) coordinates [m/s].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct VelocityEnu {
    pub east_mps: f64,
    pub north_mps: f64,
    pub up_mps: f64,
}

impl VelocityEnu {
    /// Horizontal speed `sqrt(v_E^2 + v_N^2)` [m/s].
    pub fn horizontal_speed_mps(self) -> f64 {
        self.east_mps.hypot(self.north_mps)
    }

    /// 3D speed `sqrt(v_E^2 + v_N^2 + v_U^2)` [m/s].
    pub fn speed_3d_mps(self) -> f64 {
        (self.east_mps * self.east_mps
            + self.north_mps * self.north_mps
            + self.up_mps * self.up_mps)
            .sqrt()
    }
}

/// Single-epoch receiver velocity and clock-drift estimate from Doppler observations.
#[derive(Debug, Clone, PartialEq)]
pub struct VelocitySolution {
    /// Estimated receiver velocity in ECEF [m/s].
    pub velocity_ecef_mps: Vec3,
    /// Estimated receiver clock drift scaled by `c` (`c * d(dt_r)/dt`) [m/s].
    pub clock_drift_mps: f64,
    /// Unweighted geometric cofactor matrix `Q_ECEF = (H_geom^T H_geom)^(-1)`.
    pub q_ecef: [[f64; 4]; 4],
    /// Post-fit range-rate residuals `y_i - h_i · x_v` [m/s].
    pub residuals_mps: Vec<f64>,
    /// Number of satellites used in the solution.
    pub satellites_used: usize,
}

impl VelocitySolution {
    /// Returns the estimated receiver clock drift `d(dt_r)/dt` [s/s].
    pub fn clock_drift_s_per_s(&self) -> f64 {
        self.clock_drift_mps / SPEED_OF_LIGHT
    }

    /// Returns the 3D receiver speed `||v_r||_2` [m/s].
    pub fn speed_3d_mps(&self) -> f64 {
        self.velocity_ecef_mps.norm()
    }

    /// Rotates the ECEF velocity vector into local ENU at `reference_geo`.
    pub fn velocity_enu(&self, reference_geo: Geodetic) -> Result<VelocityEnu, DopplerError> {
        if !reference_geo.lat_rad.is_finite()
            || !reference_geo.lon_rad.is_finite()
            || !self.velocity_ecef_mps.is_finite()
        {
            return Err(DopplerError::InvalidInput {
                reason: "non-finite reference coordinates or velocity",
            });
        }

        let r = enu_rotation_matrix(reference_geo.lat_rad, reference_geo.lon_rad);
        let v = self.velocity_ecef_mps;
        let east_mps = r[0][0] * v.x + r[0][1] * v.y + r[0][2] * v.z;
        let north_mps = r[1][0] * v.x + r[1][1] * v.y + r[1][2] * v.z;
        let up_mps = r[2][0] * v.x + r[2][1] * v.y + r[2][2] * v.z;

        let out = VelocityEnu {
            east_mps,
            north_mps,
            up_mps,
        };
        if !east_mps.is_finite() || !north_mps.is_finite() || !up_mps.is_finite() {
            return Err(DopplerError::NonFiniteResult);
        }

        ensures!(
            (out.speed_3d_mps() - v.norm()).abs() <= 1e-11 * v.norm().max(1.0),
            "ECEF-to-ENU velocity rotation must preserve Euclidean norm"
        );

        Ok(out)
    }

    /// Rotates the ECEF velocity vector into local ENU at the given ECEF receiver position.
    pub fn velocity_enu_at_ecef(&self, receiver_pos_ecef: Vec3) -> Result<VelocityEnu, DopplerError> {
        let geo = ecef_to_geodetic(receiver_pos_ecef).map_err(|_| DopplerError::InvalidInput {
            reason: "receiver_pos_ecef cannot be converted to geodetic coordinates",
        })?;
        self.velocity_enu(geo)
    }
}

/// Converts a RINEX carrier Doppler measurement [Hz] to pseudorange rate [m/s].
///
/// Follows the standard RINEX sign convention where positive Doppler corresponds to
/// a closing range (`rho_dot = -wavelength * doppler`).
pub fn doppler_to_range_rate_mps(doppler_hz: f64, wavelength_m: f64) -> Result<f64, DopplerError> {
    if !doppler_hz.is_finite() {
        return Err(DopplerError::InvalidInput {
            reason: "doppler_hz must be finite",
        });
    }
    if !wavelength_m.is_finite() || wavelength_m <= 0.0 {
        return Err(DopplerError::InvalidInput {
            reason: "wavelength_m must be finite and strictly positive",
        });
    }

    let mut range_rate = -wavelength_m * doppler_hz;
    if range_rate == 0.0 {
        range_rate = 0.0;
    }
    if !range_rate.is_finite() {
        return Err(DopplerError::NonFiniteResult);
    }

    Ok(range_rate)
}

/// Solves for ECEF velocity `(v_x, v_y, v_z)` and clock drift `c * d(dt_r)/dt`
/// using one-step linear weighted least squares from GPS L1 Doppler shifts.
pub fn solve_doppler_velocity(
    satellites: &[SatelliteState],
    doppler_l1_hz: &[f64],
    receiver_pos_ecef: Vec3,
    config: &DopplerConfig,
) -> Result<VelocitySolution, DopplerError> {
    if satellites.len() != doppler_l1_hz.len() {
        return Err(DopplerError::InvalidInput {
            reason: "satellites and doppler_l1_hz slices must have equal length",
        });
    }
    if satellites.len() < MIN_SATELLITES_SPP {
        return Err(DopplerError::InsufficientSatellites {
            available: satellites.len(),
            required: MIN_SATELLITES_SPP,
        });
    }
    if !receiver_pos_ecef.is_finite() || receiver_pos_ecef.norm() < SURFACE_RADIUS_THRESHOLD_M {
        return Err(DopplerError::InvalidInput {
            reason: "receiver_pos_ecef must be finite and near Earth's surface",
        });
    }

    let omega_over_c = OMEGA_EARTH / SPEED_OF_LIGHT;
    let n = satellites.len();

    let mut normal_wls = [[0.0_f64; 4]; 4];
    let mut normal_geom = [[0.0_f64; 4]; 4];
    let mut rhs_wls = [0.0_f64; 4];
    let mut rows = Vec::with_capacity(n);
    let mut meas_y = Vec::with_capacity(n);
    let mut weights = Vec::with_capacity(n);

    for (sat, &doppler_hz) in satellites.iter().zip(doppler_l1_hz.iter()) {
        if !sat.pos_ecef.is_finite()
            || !sat.vel_ecef.is_finite()
            || !sat.clock_drift_s_per_s.is_finite()
            || !sat.relativistic_clock_drift_s_per_s.is_finite()
        {
            return Err(DopplerError::InvalidInput {
                reason: "satellite state contains non-finite position, velocity, or clock drift",
            });
        }

        let range_rate_meas_mps = doppler_to_range_rate_mps(doppler_hz, GPS_L1_WAVELENGTH_M)?;

        let diff = sat.pos_ecef - receiver_pos_ecef;
        let geometric_range = diff.norm();
        if !geometric_range.is_finite() || geometric_range < 1.0 {
            return Err(DopplerError::InvalidInput {
                reason: "receiver position coincides with a satellite position",
            });
        }

        let ux = diff.x / geometric_range;
        let uy = diff.y / geometric_range;
        let uz = diff.z / geometric_range;

        let weight = if config.use_elevation_weights {
            let look = compute_az_el(receiver_pos_ecef, sat.pos_ecef).map_err(|_| {
                DopplerError::InvalidInput {
                    reason: "failed to compute satellite elevation for weighting",
                }
            })?;
            elevation_weight(look.el_rad.max(0.0)).map_err(|_| DopplerError::InvalidInput {
                reason: "elevation weight failed on satellite elevation",
            })?
        } else {
            1.0
        };

        let sat_clock_drift_s_per_s = sat.clock_drift_s_per_s
            + if config.use_relativity {
                sat.relativistic_clock_drift_s_per_s
            } else {
                0.0
            };

        let sagnac_sat_mps = if config.use_sagnac {
            omega_over_c * (sat.vel_ecef.x * receiver_pos_ecef.y - sat.vel_ecef.y * receiver_pos_ecef.x)
        } else {
            0.0
        };

        // Design row h_i such that h_i · [v_r, c * dt_dot_r] = y_i.
        let h_wls = if config.use_sagnac {
            [
                -ux - omega_over_c * sat.pos_ecef.y,
                -uy + omega_over_c * sat.pos_ecef.x,
                -uz,
                1.0,
            ]
        } else {
            [-ux, -uy, -uz, 1.0]
        };
        let h_geom = [-ux, -uy, -uz, 1.0];

        let los_sat_vel_mps = ux * sat.vel_ecef.x + uy * sat.vel_ecef.y + uz * sat.vel_ecef.z;
        let y_i =
            range_rate_meas_mps - los_sat_vel_mps + SPEED_OF_LIGHT * sat_clock_drift_s_per_s
                - sagnac_sat_mps;

        if !y_i.is_finite() || h_wls.iter().any(|v| !v.is_finite()) {
            return Err(DopplerError::NonFiniteResult);
        }

        for r in 0..4 {
            rhs_wls[r] += weight * h_wls[r] * y_i;
            for c in 0..4 {
                normal_wls[r][c] += weight * h_wls[r] * h_wls[c];
                normal_geom[r][c] += h_geom[r] * h_geom[c];
            }
        }

        rows.push(h_wls);
        meas_y.push(y_i);
        weights.push(weight);
    }

    let q_wls = invert_4x4(normal_wls)?;
    let mut state = [0.0_f64; 4];
    for r in 0..4 {
        for c in 0..4 {
            state[r] += q_wls[r][c] * rhs_wls[c];
        }
    }

    if state.iter().any(|v| !v.is_finite()) {
        return Err(DopplerError::NonFiniteResult);
    }

    let q_ecef = if config.use_elevation_weights || config.use_sagnac {
        invert_4x4(normal_geom)?
    } else {
        q_wls
    };

    let pdop_sq = q_ecef[0][0] + q_ecef[1][1] + q_ecef[2][2];
    if !pdop_sq.is_finite() || pdop_sq <= 0.0 || pdop_sq > MAX_ACCEPTABLE_PDOP * MAX_ACCEPTABLE_PDOP
    {
        return Err(DopplerError::SingularGeometry { min_pivot: 0.0 });
    }

    let mut residuals_mps = Vec::with_capacity(n);
    for (h, &y_i) in rows.iter().zip(meas_y.iter()) {
        let predicted = h[0] * state[0] + h[1] * state[1] + h[2] * state[2] + h[3] * state[3];
        let residual = y_i - predicted;
        if !residual.is_finite() {
            return Err(DopplerError::NonFiniteResult);
        }
        residuals_mps.push(residual);
    }

    let velocity_ecef_mps = Vec3::new(state[0], state[1], state[2]);
    let clock_drift_mps = state[3];

    ensures!(
        velocity_ecef_mps.is_finite()
            && clock_drift_mps.is_finite()
            && residuals_mps.len() == n
            && (0..4).all(|r| (0..4).all(|c| (q_ecef[r][c] - q_ecef[c][r]).abs()
                <= 1e-9 * q_ecef[r][c].abs().max(1.0))),
        "VelocitySolution postcondition violated (finiteness, count, or Q_ECEF symmetry)"
    );

    ensures!(
        {
            let mut grad = [0.0_f64; 4];
            let mut max_y = 1.0_f64;
            for ((h, &w), (&y_i, &res)) in rows
                .iter()
                .zip(weights.iter())
                .zip(meas_y.iter().zip(residuals_mps.iter()))
            {
                max_y = max_y.max(y_i.abs());
                for c in 0..4 {
                    grad[c] += w * h[c] * res;
                }
            }
            let tol = 1e-8 * max_y * (n as f64);
            grad.iter().all(|g| g.abs() <= tol)
        },
        "Doppler WLS orthogonality violated: H^T W r != 0"
    );

    Ok(VelocitySolution {
        velocity_ecef_mps,
        clock_drift_mps,
        q_ecef,
        residuals_mps,
        satellites_used: n,
    })
}

/// Estimates receiver velocity and clock drift from a single RINEX observation epoch
/// using L1 `D1C` Doppler measurements and an already computed receiver ECEF position.
pub fn solve_epoch_velocity(
    epoch: &ObservationEpoch,
    ephemerides: &[GpsEphemeris],
    receiver_pos_ecef: Vec3,
    config: &DopplerConfig,
) -> Result<VelocitySolution, DopplerError> {
    if !receiver_pos_ecef.is_finite() || receiver_pos_ecef.norm() < SURFACE_RADIUS_THRESHOLD_M {
        return Err(DopplerError::InvalidInput {
            reason: "receiver_pos_ecef must be finite and near Earth's surface",
        });
    }
    if !config.elevation_mask_deg.is_finite() || !(0.0..90.0).contains(&config.elevation_mask_deg) {
        return Err(DopplerError::InvalidInput {
            reason: "config.elevation_mask_deg must be finite and in [0, 90) degrees",
        });
    }

    let mut satellites = Vec::with_capacity(epoch.observations.len());
    let mut dopplers_hz = Vec::with_capacity(epoch.observations.len());

    for obs in &epoch.observations {
        let Some(doppler_hz) = obs.doppler_d1c_hz else {
            continue;
        };
        let Some(eph) = select_ephemeris(ephemerides, obs.prn, epoch.time) else {
            continue;
        };
        let Ok(sat_state) = compute_satellite_state(eph, epoch.time, obs.pseudorange_c1c_m) else {
            continue;
        };

        if config.elevation_mask_deg > 0.0 {
            let Ok(look) = compute_az_el(receiver_pos_ecef, sat_state.pos_ecef) else {
                continue;
            };
            if look.el_deg() < config.elevation_mask_deg {
                continue;
            }
        }

        satellites.push(sat_state);
        dopplers_hz.push(doppler_hz);
    }

    if satellites.len() < MIN_SATELLITES_SPP {
        return Err(DopplerError::InsufficientSatellites {
            available: satellites.len(),
            required: MIN_SATELLITES_SPP,
        });
    }

    solve_doppler_velocity(&satellites, &dopplers_hz, receiver_pos_ecef, config)
}
