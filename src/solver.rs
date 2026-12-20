//! Single Point Positioning (SPP) Gauss-Newton least-squares solver in ECEF.
//!
//! Solves the nonlinear GPS L1 pseudorange system for 4 unknowns `(x_r, y_r, z_r, c * δt_r)`
//! using iterative Gauss-Newton least squares with an explicit 4×4 Gauss-Jordan inverter
//! (partial pivoting) and optional elevation-mask filtering.

use std::error::Error;
use std::fmt;

use crate::constants::{
    DEFAULT_ELEVATION_MASK_DEG, MIN_SATELLITES_SPP, SPEED_OF_LIGHT, SPP_CONVERGENCE_M,
    SPP_MAX_ITER,
};
use crate::coords::compute_az_el;
use crate::orbit::{compute_satellite_state, select_ephemeris, GpsEphemeris};
use crate::rinex::ObservationEpoch;
use crate::types::{EpochSolution, SatelliteState, Vec3};

/// Pivot magnitude threshold below which `H^T H` is treated as singular.
const SINGULAR_PIVOT_THRESHOLD: f64 = 1e-12;

/// Error returned when Single Point Positioning fails for an epoch.
#[derive(Debug, Clone, PartialEq)]
pub enum SolverError {
    InsufficientSatellites { available: usize, required: usize },
    SingularGeometry { min_pivot: f64 },
    DidNotConverge { iterations: usize, last_step_m: f64 },
    InvalidInput { reason: &'static str },
}

impl fmt::Display for SolverError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InsufficientSatellites {
                available,
                required,
            } => {
                write!(
                    f,
                    "[solver] insufficient satellites: got {available}, need at least {required}"
                )
            }
            Self::SingularGeometry { min_pivot } => {
                write!(
                    f,
                    "[solver::invert_4x4] singular or ill-conditioned normal matrix H^T H (pivot = {min_pivot:.3e})"
                )
            }
            Self::DidNotConverge {
                iterations,
                last_step_m,
            } => {
                write!(
                    f,
                    "[solver::solve_single_point_positioning] did not converge after {iterations} iterations (last step = {last_step_m:.3e} m)"
                )
            }
            Self::InvalidInput { reason } => {
                write!(f, "[solver] invalid input: {reason}")
            }
        }
    }
}

impl Error for SolverError {}

/// Configuration for Phase 1 Single Point Positioning.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SolverConfig {
    /// Initial receiver ECEF guess [m]. Defaults to Earth center `(0, 0, 0)`.
    pub initial_position_ecef: Vec3,
    /// Minimum satellite elevation angle [deg] above the local horizon (`0.0` disables masking).
    pub elevation_mask_deg: f64,
}

impl Default for SolverConfig {
    fn default() -> Self {
        Self {
            initial_position_ecef: Vec3::zero(),
            elevation_mask_deg: DEFAULT_ELEVATION_MASK_DEG,
        }
    }
}

/// Inverts a 4×4 matrix using Gauss-Jordan elimination with partial pivoting.
///
/// Used to compute the cofactor matrix `Q_ECEF = (H^T H)^(-1)` and the Gauss-Newton
/// update step `Δx = Q_ECEF * (H^T Δy)` without external linear algebra dependencies.
pub fn invert_4x4(matrix: [[f64; 4]; 4]) -> Result<[[f64; 4]; 4], SolverError> {
    for row in &matrix {
        if row.iter().any(|v| !v.is_finite()) {
            return Err(SolverError::InvalidInput {
                reason: "normal matrix contains non-finite (NaN/inf) entry",
            });
        }
    }

    // Build augmented matrix [A | I_4].
    let mut aug = [[0.0_f64; 8]; 4];
    for r in 0..4 {
        for c in 0..4 {
            aug[r][c] = matrix[r][c];
        }
        aug[r][4 + r] = 1.0;
    }

    for col in 0..4 {
        // Partial pivoting: choose row with largest absolute value in current column.
        let mut pivot_row = col;
        let mut max_abs = aug[col][col].abs();
        for (r, row) in aug.iter().enumerate().skip(col + 1) {
            let val = row[col].abs();
            if val > max_abs {
                max_abs = val;
                pivot_row = r;
            }
        }

        if !max_abs.is_finite() || max_abs < SINGULAR_PIVOT_THRESHOLD {
            return Err(SolverError::SingularGeometry { min_pivot: max_abs });
        }

        if pivot_row != col {
            aug.swap(col, pivot_row);
        }

        // Normalize pivot row.
        let inv_pivot = 1.0 / aug[col][col];
        for entry in aug[col].iter_mut().skip(col) {
            *entry *= inv_pivot;
        }

        // Eliminate current column from all other rows.
        let pivot_values = aug[col];
        for (r, row) in aug.iter_mut().enumerate() {
            if r == col {
                continue;
            }
            let factor = row[col];
            if factor != 0.0 {
                for k in col..8 {
                    row[k] -= factor * pivot_values[k];
                }
            }
        }
    }

    let mut inverse = [[0.0_f64; 4]; 4];
    for r in 0..4 {
        for c in 0..4 {
            let val = aug[r][4 + c];
            if !val.is_finite() {
                return Err(SolverError::SingularGeometry { min_pivot: 0.0 });
            }
            inverse[r][c] = val;
        }
    }

    Ok(inverse)
}

/// Solves Single Point Positioning for a prepared set of satellites and L1 pseudoranges.
///
/// Iteratively solves `(H^T H) Δx = H^T Δy` until `||Δx||_2 < SPP_CONVERGENCE_M` (0.1 mm).
pub fn solve_single_point_positioning(
    satellites: &[SatelliteState],
    pseudoranges_m: &[f64],
    initial_position_ecef: Vec3,
) -> Result<EpochSolution, SolverError> {
    if satellites.len() != pseudoranges_m.len() {
        return Err(SolverError::InvalidInput {
            reason: "satellites and pseudoranges_m slices must have equal length",
        });
    }
    if satellites.len() < MIN_SATELLITES_SPP {
        return Err(SolverError::InsufficientSatellites {
            available: satellites.len(),
            required: MIN_SATELLITES_SPP,
        });
    }
    if !initial_position_ecef.is_finite() {
        return Err(SolverError::InvalidInput {
            reason: "initial_position_ecef contains non-finite values",
        });
    }

    for (sat, &pr) in satellites.iter().zip(pseudoranges_m.iter()) {
        if !sat.pos_ecef.is_finite() || !sat.clock_bias_s.is_finite() {
            return Err(SolverError::InvalidInput {
                reason: "satellite state contains non-finite position or clock bias",
            });
        }
        if !pr.is_finite() || pr <= 0.0 {
            return Err(SolverError::InvalidInput {
                reason: "pseudorange must be finite and strictly positive",
            });
        }
    }

    let mut receiver_pos = initial_position_ecef;
    let mut clock_bias_m = 0.0_f64;
    let mut last_step_m = f64::INFINITY;

    for iteration in 1..=SPP_MAX_ITER {
        let mut normal = [[0.0_f64; 4]; 4];
        let mut rhs = [0.0_f64; 4];

        for (sat, &pr) in satellites.iter().zip(pseudoranges_m.iter()) {
            let diff = sat.pos_ecef - receiver_pos;
            let geometric_range = diff.norm();
            if !geometric_range.is_finite() || geometric_range < 1.0 {
                return Err(SolverError::InvalidInput {
                    reason: "receiver estimate coincides with a satellite position",
                });
            }

            let corrected_pr = pr + SPEED_OF_LIGHT * sat.clock_bias_s;
            let residual = corrected_pr - (geometric_range + clock_bias_m);

            // Row of the Jacobian H: [-unit_vector_to_satellite, 1].
            let h = [
                -diff.x / geometric_range,
                -diff.y / geometric_range,
                -diff.z / geometric_range,
                1.0,
            ];

            for r in 0..4 {
                rhs[r] += h[r] * residual;
                for c in 0..4 {
                    normal[r][c] += h[r] * h[c];
                }
            }
        }

        let q_ecef = invert_4x4(normal)?;

        let mut delta_x = [0.0_f64; 4];
        for r in 0..4 {
            for c in 0..4 {
                delta_x[r] += q_ecef[r][c] * rhs[c];
            }
        }

        if delta_x.iter().any(|v| !v.is_finite()) {
            return Err(SolverError::SingularGeometry { min_pivot: 0.0 });
        }

        receiver_pos = receiver_pos + Vec3::new(delta_x[0], delta_x[1], delta_x[2]);
        clock_bias_m += delta_x[3];

        last_step_m = (delta_x[0] * delta_x[0]
            + delta_x[1] * delta_x[1]
            + delta_x[2] * delta_x[2]
            + delta_x[3] * delta_x[3])
            .sqrt();

        if last_step_m < SPP_CONVERGENCE_M {
            // Compute final post-fit residuals at the converged state.
            let mut residuals_m = Vec::with_capacity(satellites.len());
            for (sat, &pr) in satellites.iter().zip(pseudoranges_m.iter()) {
                let geometric_range = sat.pos_ecef.distance(receiver_pos);
                let corrected_pr = pr + SPEED_OF_LIGHT * sat.clock_bias_s;
                residuals_m.push(corrected_pr - (geometric_range + clock_bias_m));
            }

            return Ok(EpochSolution {
                pos_ecef: receiver_pos,
                clock_bias_m,
                q_ecef,
                residuals_m,
                satellites_used: satellites.len(),
                satellites: satellites.to_vec(),
                iterations: iteration,
            });
        }
    }

    Err(SolverError::DidNotConverge {
        iterations: SPP_MAX_ITER,
        last_step_m,
    })
}

/// Runs the complete Phase 1 SPP pipeline on a single RINEX observation epoch.
///
/// Matches each GPS observation with its closest healthy broadcast ephemeris, computes
/// satellite positions at transmission time, optionally filters low-elevation satellites,
/// and solves for `(x_r, y_r, z_r, c * δt_r)`.
pub fn solve_epoch(
    epoch: &ObservationEpoch,
    ephemerides: &[GpsEphemeris],
    config: &SolverConfig,
) -> Result<EpochSolution, SolverError> {
    if !config.initial_position_ecef.is_finite() {
        return Err(SolverError::InvalidInput {
            reason: "config.initial_position_ecef contains non-finite values",
        });
    }
    if !config.elevation_mask_deg.is_finite() || !(0.0..90.0).contains(&config.elevation_mask_deg) {
        return Err(SolverError::InvalidInput {
            reason: "config.elevation_mask_deg must be finite and in [0, 90) degrees",
        });
    }

    let mut all_satellites = Vec::with_capacity(epoch.observations.len());
    let mut all_pseudoranges = Vec::with_capacity(epoch.observations.len());

    for obs in &epoch.observations {
        let Some(eph) = select_ephemeris(ephemerides, obs.prn, epoch.time) else {
            continue;
        };
        if let Ok(sat_state) = compute_satellite_state(eph, epoch.time, obs.pseudorange_c1c_m) {
            all_satellites.push(sat_state);
            all_pseudoranges.push(obs.pseudorange_c1c_m);
        }
    }

    if all_satellites.len() < MIN_SATELLITES_SPP {
        return Err(SolverError::InsufficientSatellites {
            available: all_satellites.len(),
            required: MIN_SATELLITES_SPP,
        });
    }

    if config.elevation_mask_deg == 0.0 {
        return solve_single_point_positioning(
            &all_satellites,
            &all_pseudoranges,
            config.initial_position_ecef,
        );
    }

    // If starting from Earth center (0, 0, 0), run an unmasked first pass so we have
    // a surface position before evaluating local horizon elevation angles.
    let approx_pos = if config.initial_position_ecef.norm() > 1_000.0 {
        config.initial_position_ecef
    } else {
        solve_single_point_positioning(&all_satellites, &all_pseudoranges, Vec3::zero())?.pos_ecef
    };

    let mut filtered_satellites = Vec::with_capacity(all_satellites.len());
    let mut filtered_pseudoranges = Vec::with_capacity(all_pseudoranges.len());

    for (sat, pr) in all_satellites.into_iter().zip(all_pseudoranges.into_iter()) {
        if let Ok(look) = compute_az_el(approx_pos, sat.pos_ecef) {
            if look.el_deg() >= config.elevation_mask_deg {
                filtered_satellites.push(sat);
                filtered_pseudoranges.push(pr);
            }
        }
    }

    if filtered_satellites.len() < MIN_SATELLITES_SPP {
        return Err(SolverError::InsufficientSatellites {
            available: filtered_satellites.len(),
            required: MIN_SATELLITES_SPP,
        });
    }

    solve_single_point_positioning(&filtered_satellites, &filtered_pseudoranges, approx_pos)
}
