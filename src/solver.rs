//! Single Point Positioning Gauss-Newton OLS/WLS solver in ECEF.

use std::error::Error;
use std::fmt;

use crate::constants::{
    CN0_MAX_DBHZ, CN0_MIN_DBHZ, DEFAULT_ELEVATION_MASK_DEG, MAX_ACCEPTABLE_PDOP,
    MIN_SATELLITES_SPP, SPEED_OF_LIGHT, SPP_CONVERGENCE_M, SPP_MAX_ITER,
    SURFACE_RADIUS_THRESHOLD_M,
};
use crate::coords::{compute_az_el, ecef_to_geodetic};
use crate::corrections::{apply_sagnac_rotation, ionosphere_free_pseudorange};
use crate::ionosphere::{klobuchar_delay_l1_m, KlobucharParams};
use crate::orbit::{compute_satellite_state, select_ephemeris, GpsEphemeris};
use crate::rinex::ObservationEpoch;
use crate::troposphere::{
    cn0_weight, combined_variance_m2, elevation_weight, passes_cn0_mask, saastamoinen_delay,
};
use crate::types::{EpochSolution, SatelliteState, Vec3};

/// Pivot magnitude threshold below which `H^T W H` or `H^T H` is treated as singular.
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
                    "[solver::invert_4x4] singular or ill-conditioned normal matrix (pivot = {min_pivot:.3e})"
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

/// Solver configuration for single-epoch SPP/WLS estimation.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SolverConfig {
    /// Initial receiver ECEF guess [m]. Defaults to Earth center `(0, 0, 0)`.
    pub initial_position_ecef: Vec3,
    /// Minimum satellite elevation angle [deg] above the local horizon (`0.0` disables masking).
    pub elevation_mask_deg: f64,
    /// Enable Sagnac Earth-rotation correction during signal flight time.
    pub use_sagnac: bool,
    /// Enable Einstein relativistic eccentricity clock correction `Δt_rel`.
    pub use_relativity: bool,
    /// Enable Saastamoinen + Black-Eisner tropospheric delay correction.
    pub use_troposphere: bool,
    /// Enable dual-frequency L1/L2 Ionosphere-Free pseudorange combination.
    pub use_ionosphere_free: bool,
    /// Optional Klobuchar L1 ionospheric parameters used only when `use_ionosphere_free` is false.
    pub klobuchar: Option<KlobucharParams>,
    /// Enable elevation-dependent WLS weights `w_i = sin^2(el_i)`.
    pub use_elevation_weights: bool,
    /// Optional minimum C/N0 threshold [dB-Hz] applied when `S1C` is present.
    pub min_cn0_dbhz: Option<f64>,
    /// Enable SIGMA-epsilon C/N0 WLS weighting when `S1C` is present.
    pub use_cn0_weights: bool,
}

impl SolverConfig {
    /// Bare GPS L1 code SPP with physical models disabled.
    pub fn phase1_bare() -> Self {
        Self {
            initial_position_ecef: Vec3::zero(),
            elevation_mask_deg: DEFAULT_ELEVATION_MASK_DEG,
            use_sagnac: false,
            use_relativity: false,
            use_troposphere: false,
            use_ionosphere_free: false,
            klobuchar: None,
            use_elevation_weights: false,
            min_cn0_dbhz: None,
            use_cn0_weights: false,
        }
    }

    /// Full physics WLS with Sagnac, relativity, troposphere, L1/L2 IF, and elevation weights.
    pub fn phase2_full() -> Self {
        Self {
            initial_position_ecef: Vec3::zero(),
            elevation_mask_deg: DEFAULT_ELEVATION_MASK_DEG,
            use_sagnac: true,
            use_relativity: true,
            use_troposphere: true,
            use_ionosphere_free: true,
            klobuchar: None,
            use_elevation_weights: true,
            min_cn0_dbhz: None,
            use_cn0_weights: false,
        }
    }
}

impl Default for SolverConfig {
    fn default() -> Self {
        Self::phase1_bare()
    }
}

/// Inverts a 4×4 matrix using Gauss-Jordan elimination with partial pivoting.
///
/// Used to solve `(H^T W H) Δx = H^T W Δy` and compute the geometric cofactor
/// matrix `Q_ECEF = (H^T H)^(-1)` without external linear algebra dependencies.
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

    ensures!(
        {
            let mut norm_a = 0.0_f64;
            let mut norm_inv = 0.0_f64;
            for r in 0..4 {
                for c in 0..4 {
                    norm_a = norm_a.max(matrix[r][c].abs());
                    norm_inv = norm_inv.max(inverse[r][c].abs());
                }
            }
            let tol = 1e-10 * (norm_a * norm_inv).max(1.0);
            let mut max_err = 0.0_f64;
            for r in 0..4 {
                for c in 0..4 {
                    let prod: f64 = (0..4).map(|k| matrix[r][k] * inverse[k][c]).sum();
                    let expected = if r == c { 1.0 } else { 0.0 };
                    max_err = max_err.max((prod - expected).abs());
                }
            }
            max_err <= tol
        },
        "invert_4x4 failed backward-stability check ||A * A^-1 - I||_inf"
    );

    Ok(inverse)
}

/// Solves bare GPS L1 SPP with default baseline configuration.
pub fn solve_single_point_positioning(
    satellites: &[SatelliteState],
    pseudoranges_m: &[f64],
    initial_position_ecef: Vec3,
) -> Result<EpochSolution, SolverError> {
    let config = SolverConfig {
        initial_position_ecef,
        ..SolverConfig::phase1_bare()
    };
    solve_single_point_positioning_with_config(satellites, pseudoranges_m, &config)
}

/// Solves Single Point Positioning for a prepared set of satellites and pseudoranges
/// using the physical models and weighting enabled in `config`.
///
/// Iteratively solves `(H^T W H) Δx = H^T W Δy` until `||Δx||_2 < SPP_CONVERGENCE_M` (0.1 mm),
/// and always stores the pure unweighted geometric cofactor matrix `Q_ECEF = (H^T H)^(-1)`
/// in [`EpochSolution`] for accurate DOP computation.
pub fn solve_single_point_positioning_with_config(
    satellites: &[SatelliteState],
    pseudoranges_m: &[f64],
    config: &SolverConfig,
) -> Result<EpochSolution, SolverError> {
    solve_spp_internal(satellites, pseudoranges_m, None, config, None)
}

fn solve_spp_internal(
    satellites: &[SatelliteState],
    pseudoranges_m: &[f64],
    cn0_dbhz: Option<&[Option<f64>]>,
    config: &SolverConfig,
    gps_tow_s: Option<f64>,
) -> Result<EpochSolution, SolverError> {
    if satellites.len() != pseudoranges_m.len() {
        return Err(SolverError::InvalidInput {
            reason: "satellites and pseudoranges_m slices must have equal length",
        });
    }
    if let Some(cn0_slice) = cn0_dbhz {
        if cn0_slice.len() != satellites.len() {
            return Err(SolverError::InvalidInput {
                reason: "cn0_dbhz slice length must match satellites slice",
            });
        }
    }
    if satellites.len() < MIN_SATELLITES_SPP {
        return Err(SolverError::InsufficientSatellites {
            available: satellites.len(),
            required: MIN_SATELLITES_SPP,
        });
    }
    if !config.initial_position_ecef.is_finite() {
        return Err(SolverError::InvalidInput {
            reason: "initial_position_ecef contains non-finite values",
        });
    }

    for (sat, &pr) in satellites.iter().zip(pseudoranges_m.iter()) {
        if !sat.pos_ecef.is_finite()
            || !sat.vel_ecef.is_finite()
            || !sat.clock_bias_s.is_finite()
            || !sat.clock_drift_s_per_s.is_finite()
            || !sat.relativistic_clock_s.is_finite()
            || !sat.relativistic_clock_drift_s_per_s.is_finite()
            || !sat.tgd_s.is_finite()
        {
            return Err(SolverError::InvalidInput {
                reason: "satellite state contains non-finite position, velocity, or clock terms",
            });
        }
        if !pr.is_finite() || pr <= 0.0 {
            return Err(SolverError::InvalidInput {
                reason: "pseudorange must be finite and strictly positive",
            });
        }
    }

    let mut receiver_pos = config.initial_position_ecef;
    let mut clock_bias_m = 0.0_f64;
    let mut last_step_m = f64::INFINITY;

    for iteration in 1..=SPP_MAX_ITER {
        let mut normal_wls = [[0.0_f64; 4]; 4];
        let mut normal_geom = [[0.0_f64; 4]; 4];
        let mut rhs_wls = [0.0_f64; 4];

        // Geodetic receiver position is only defined once the iterate leaves Earth's center.
        let receiver_geo = if receiver_pos.norm() > SURFACE_RADIUS_THRESHOLD_M {
            ecef_to_geodetic(receiver_pos).ok()
        } else {
            None
        };

        for (idx, (sat, &pr)) in satellites.iter().zip(pseudoranges_m.iter()).enumerate() {
            let sat_pos = if config.use_sagnac {
                let approx_range = sat.pos_ecef.distance(receiver_pos);
                let travel_time_s = approx_range / SPEED_OF_LIGHT;
                apply_sagnac_rotation(sat.pos_ecef, travel_time_s).map_err(|_| {
                    SolverError::InvalidInput {
                        reason: "Sagnac rotation failed on satellite position",
                    }
                })?
            } else {
                sat.pos_ecef
            };

            let diff = sat_pos - receiver_pos;
            let geometric_range = diff.norm();
            if !geometric_range.is_finite() || geometric_range < 1.0 {
                return Err(SolverError::InvalidInput {
                    reason: "receiver estimate coincides with a satellite position",
                });
            }

            // IS-GPS-200 §20.3.3.3.3.2: broadcast clock parameters are referenced to L1/L2 IF,
            // so single-frequency L1 pseudoranges subtract T_GD (while L1/L2 IF cancels T_GD).
            let tgd_term_s = if config.use_ionosphere_free {
                0.0
            } else {
                sat.tgd_s
            };
            let sat_clock_s = sat.clock_bias_s
                + if config.use_relativity {
                    sat.relativistic_clock_s
                } else {
                    0.0
                }
                - tgd_term_s;

            // Compute local look angles once near Earth's surface for troposphere, Klobuchar, and weights.
            let look_opt = if receiver_geo.is_some()
                && (config.use_troposphere
                    || config.use_elevation_weights
                    || (!config.use_ionosphere_free && config.klobuchar.is_some()))
            {
                compute_az_el(receiver_pos, sat_pos).ok()
            } else {
                None
            };
            let elevation_rad = look_opt.map(|look| look.el_rad.max(0.0));

            // During intermediate cold-start iterations from (0,0,0), receiver_geo may
            // transiently dip below MIN_TROPO_HEIGHT_M before converging to the surface.
            let tropo_delay_m = match (config.use_troposphere, receiver_geo, elevation_rad) {
                (true, Some(geo), Some(el)) => saastamoinen_delay(geo, el).unwrap_or(0.0),
                _ => 0.0,
            };

            let iono_delay_m = match (
                config.use_ionosphere_free,
                config.klobuchar,
                gps_tow_s,
                receiver_geo,
                look_opt,
            ) {
                (false, Some(params), Some(tow), Some(geo), Some(look)) => {
                    let clamped = crate::types::AzEl::new(look.az_rad, look.el_rad.max(0.0));
                    klobuchar_delay_l1_m(geo, clamped, tow, &params).unwrap_or(0.0)
                }
                _ => 0.0,
            };

            let obs_cn0 = cn0_dbhz.and_then(|slice| slice[idx]);
            let weight = match (config.use_elevation_weights, elevation_rad, config.use_cn0_weights, obs_cn0) {
                (true, Some(el), true, Some(cn0)) => {
                    let var_m2 = combined_variance_m2(el, cn0).map_err(|_| {
                        SolverError::InvalidInput {
                            reason: "combined elevation/C/N0 variance failed",
                        }
                    })?;
                    1.0 / var_m2
                }
                (false, _, true, Some(cn0)) => {
                    cn0_weight(cn0).map_err(|_| SolverError::InvalidInput {
                        reason: "C/N0 weight failed on observation",
                    })?
                }
                (true, Some(el), _, _) => elevation_weight(el).map_err(|_| SolverError::InvalidInput {
                    reason: "elevation weight failed on satellite elevation",
                })?,
                _ => 1.0,
            };

            let corrected_pr = pr + SPEED_OF_LIGHT * sat_clock_s - tropo_delay_m - iono_delay_m;
            let residual = corrected_pr - (geometric_range + clock_bias_m);

            // Row of the Jacobian H: [-unit_vector_to_satellite, 1].
            let h = [
                -diff.x / geometric_range,
                -diff.y / geometric_range,
                -diff.z / geometric_range,
                1.0,
            ];

            for r in 0..4 {
                rhs_wls[r] += weight * h[r] * residual;
                for c in 0..4 {
                    let hh = h[r] * h[c];
                    normal_wls[r][c] += weight * hh;
                    normal_geom[r][c] += hh;
                }
            }
        }

        let q_wls = invert_4x4(normal_wls)?;

        let mut delta_x = [0.0_f64; 4];
        for r in 0..4 {
            for c in 0..4 {
                delta_x[r] += q_wls[r][c] * rhs_wls[c];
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
            // Pure geometric Q_ECEF = (H^T H)^(-1) for DOP (unweighted by definition).
            let q_ecef = if config.use_elevation_weights || config.use_cn0_weights {
                invert_4x4(normal_geom)?
            } else {
                q_wls
            };

            let pdop_sq = q_ecef[0][0] + q_ecef[1][1] + q_ecef[2][2];
            if !pdop_sq.is_finite()
                || pdop_sq <= 0.0
                || pdop_sq > MAX_ACCEPTABLE_PDOP * MAX_ACCEPTABLE_PDOP
            {
                return Err(SolverError::SingularGeometry { min_pivot: 0.0 });
            }

            // Compute final post-fit residuals with the exact same physical model at convergence.
            let final_geo = if receiver_pos.norm() > SURFACE_RADIUS_THRESHOLD_M {
                ecef_to_geodetic(receiver_pos).ok()
            } else {
                None
            };
            let mut residuals_m = Vec::with_capacity(satellites.len());
            for (sat, &pr) in satellites.iter().zip(pseudoranges_m.iter()) {
                let sat_pos = if config.use_sagnac {
                    let travel_time_s = sat.pos_ecef.distance(receiver_pos) / SPEED_OF_LIGHT;
                    apply_sagnac_rotation(sat.pos_ecef, travel_time_s).map_err(|_| {
                        SolverError::InvalidInput {
                            reason: "Sagnac rotation failed on converged satellite position",
                        }
                    })?
                } else {
                    sat.pos_ecef
                };
                let geometric_range = sat_pos.distance(receiver_pos);
                let tgd_term_s = if config.use_ionosphere_free {
                    0.0
                } else {
                    sat.tgd_s
                };
                let sat_clock_s = sat.clock_bias_s
                    + if config.use_relativity {
                        sat.relativistic_clock_s
                    } else {
                        0.0
                    }
                    - tgd_term_s;
                let final_look = if config.use_troposphere
                    || (!config.use_ionosphere_free && config.klobuchar.is_some())
                {
                    compute_az_el(receiver_pos, sat_pos).ok()
                } else {
                    None
                };
                let tropo_delay_m = if config.use_troposphere {
                    match (final_geo, final_look) {
                        (Some(geo), Some(look)) => saastamoinen_delay(geo, look.el_rad.max(0.0))
                            .map_err(|_| SolverError::InvalidInput {
                                reason: "troposphere model failed on converged receiver position",
                            })?,
                        _ => 0.0,
                    }
                } else {
                    0.0
                };
                let iono_delay_m = match (
                    config.use_ionosphere_free,
                    config.klobuchar,
                    gps_tow_s,
                    final_geo,
                    final_look,
                ) {
                    (false, Some(params), Some(tow), Some(geo), Some(look)) => {
                        let clamped = crate::types::AzEl::new(look.az_rad, look.el_rad.max(0.0));
                        klobuchar_delay_l1_m(geo, clamped, tow, &params).map_err(|_| {
                            SolverError::InvalidInput {
                                reason: "Klobuchar model failed on converged receiver position",
                            }
                        })?
                    }
                    _ => 0.0,
                };
                let corrected_pr =
                    pr + SPEED_OF_LIGHT * sat_clock_s - tropo_delay_m - iono_delay_m;
                residuals_m.push(corrected_pr - (geometric_range + clock_bias_m));
            }

            ensures!(
                residuals_m.len() == satellites.len()
                    && (0..4).all(|r| (0..4).all(|c| (q_ecef[r][c] - q_ecef[c][r]).abs()
                        <= 1e-9 * q_ecef[r][c].abs().max(1.0))),
                "EpochSolution postcondition violated (residual count or Q_ECEF symmetry)"
            );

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

/// Runs the complete SPP/WLS pipeline on a single RINEX observation epoch.
///
/// Matches each GPS observation with its closest healthy broadcast ephemeris, optionally
/// forms the dual-frequency L1/L2 Ionosphere-Free pseudorange, computes satellite states,
/// applies the elevation mask, and solves for `(x_r, y_r, z_r, c * δt_r)`.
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
    if let Some(mask_dbhz) = config.min_cn0_dbhz {
        if !mask_dbhz.is_finite() || !(CN0_MIN_DBHZ..=CN0_MAX_DBHZ).contains(&mask_dbhz) {
            return Err(SolverError::InvalidInput {
                reason: "config.min_cn0_dbhz must be finite and in [0, 65] dB-Hz",
            });
        }
    }

    let mut all_satellites = Vec::with_capacity(epoch.observations.len());
    let mut all_pseudoranges = Vec::with_capacity(epoch.observations.len());
    let mut all_cn0 = Vec::with_capacity(epoch.observations.len());

    for obs in &epoch.observations {
        if let (Some(mask_dbhz), Some(cn0)) = (config.min_cn0_dbhz, obs.snr_s1c_dbhz) {
            match passes_cn0_mask(cn0, mask_dbhz) {
                Ok(true) => {}
                Ok(false) | Err(_) => continue,
            }
        }
        let Some(eph) = select_ephemeris(ephemerides, obs.prn, epoch.time) else {
            continue;
        };

        let effective_pr_m = if config.use_ionosphere_free {
            let Some(l2_m) = obs.pseudorange_l2_m else {
                continue;
            };
            match ionosphere_free_pseudorange(obs.pseudorange_c1c_m, l2_m) {
                Ok(p_if) => p_if,
                Err(_) => continue,
            }
        } else {
            obs.pseudorange_c1c_m
        };

        if let Ok(sat_state) = compute_satellite_state(eph, epoch.time, effective_pr_m) {
            all_satellites.push(sat_state);
            all_pseudoranges.push(effective_pr_m);
            all_cn0.push(obs.snr_s1c_dbhz);
        }
    }

    if all_satellites.len() < MIN_SATELLITES_SPP {
        return Err(SolverError::InsufficientSatellites {
            available: all_satellites.len(),
            required: MIN_SATELLITES_SPP,
        });
    }

    let tow_s = Some(epoch.time.tow());
    if config.elevation_mask_deg == 0.0 {
        return solve_spp_internal(
            &all_satellites,
            &all_pseudoranges,
            Some(&all_cn0),
            config,
            tow_s,
        );
    }

    // If starting from Earth center (0, 0, 0), run an unmasked first pass so we have
    // a surface position before evaluating local horizon elevation angles.
    let approx_pos = if config.initial_position_ecef.norm() > SURFACE_RADIUS_THRESHOLD_M {
        config.initial_position_ecef
    } else {
        solve_spp_internal(
            &all_satellites,
            &all_pseudoranges,
            Some(&all_cn0),
            config,
            tow_s,
        )?
        .pos_ecef
    };

    let mut filtered_satellites = Vec::with_capacity(all_satellites.len());
    let mut filtered_pseudoranges = Vec::with_capacity(all_pseudoranges.len());
    let mut filtered_cn0 = Vec::with_capacity(all_cn0.len());

    for ((sat, pr), cn0) in all_satellites
        .into_iter()
        .zip(all_pseudoranges.into_iter())
        .zip(all_cn0.into_iter())
    {
        if let Ok(look) = compute_az_el(approx_pos, sat.pos_ecef) {
            if look.el_deg() >= config.elevation_mask_deg {
                filtered_satellites.push(sat);
                filtered_pseudoranges.push(pr);
                filtered_cn0.push(cn0);
            }
        }
    }

    if filtered_satellites.len() < MIN_SATELLITES_SPP {
        return Err(SolverError::InsufficientSatellites {
            available: filtered_satellites.len(),
            required: MIN_SATELLITES_SPP,
        });
    }

    let final_config = SolverConfig {
        initial_position_ecef: approx_pos,
        ..*config
    };
    solve_spp_internal(
        &filtered_satellites,
        &filtered_pseudoranges,
        Some(&filtered_cn0),
        &final_config,
        tow_s,
    )
}
