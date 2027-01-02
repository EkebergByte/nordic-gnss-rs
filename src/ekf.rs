//! 8-state Extended Kalman Filter for GPS position, velocity, clock bias, and clock drift.
//!
//! State vector `x = [p_x, p_y, p_z, v_x, v_y, v_z, b, d]^T`:
//! - `p_x, p_y, p_z`: receiver ECEF position [m]
//! - `v_x, v_y, v_z`: receiver ECEF velocity [m/s]
//! - `b`: receiver clock bias scaled by `c` [m]
//! - `d`: receiver clock drift scaled by `c` [m/s]
//!
//! Prediction uses a constant-velocity kinematic model and two-state clock model.
//! Measurement updates process pseudorange and L1 Doppler observations sequentially
//! with Joseph-form covariance updates.

use std::error::Error;
use std::fmt;

use crate::constants::{
    CN0_MAX_DBHZ, CN0_MIN_DBHZ, DEFAULT_ELEVATION_MASK_DEG, GPS_L1_WAVELENGTH_M, OMEGA_EARTH,
    SPEED_OF_LIGHT, SURFACE_RADIUS_THRESHOLD_M,
};
use crate::coords::{compute_az_el, ecef_to_geodetic};
use crate::corrections::{apply_sagnac_rotation, ionosphere_free_pseudorange};
use crate::doppler::{doppler_to_range_rate_mps, VelocitySolution};
use crate::ionosphere::{klobuchar_delay_l1_m, KlobucharParams};
use crate::orbit::{compute_satellite_state, select_ephemeris, GpsEphemeris};
use crate::rinex::ObservationEpoch;
use crate::time::GpsTime;
use crate::troposphere::{
    cn0_variance_m2, elevation_weight, passes_cn0_mask, saastamoinen_delay,
};
use crate::types::{AzEl, EpochSolution, Vec3};

pub const EKF_STATE_DIM: usize = 8;

/// Error returned when EKF initialization, prediction, or update fails.
#[derive(Debug, Clone, PartialEq)]
pub enum EkfError {
    InvalidConfig { reason: &'static str },
    InvalidInput { reason: &'static str },
    NegativeTimeStep { dt_s: f64 },
    NonPositiveInnovationVariance { variance: f64 },
    NoUsableMeasurements { epoch_time: GpsTime },
    NonFiniteState,
}

impl fmt::Display for EkfError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidConfig { reason } => write!(f, "[ekf] invalid config: {reason}"),
            Self::InvalidInput { reason } => write!(f, "[ekf] invalid input: {reason}"),
            Self::NegativeTimeStep { dt_s } => {
                write!(f, "[ekf] negative time step: dt = {dt_s} s")
            }
            Self::NonPositiveInnovationVariance { variance } => {
                write!(
                    f,
                    "[ekf] non-positive or non-finite innovation variance: {variance:.3e}"
                )
            }
            Self::NoUsableMeasurements { epoch_time } => {
                write!(
                    f,
                    "[ekf] no usable GPS measurements at week {} tow {:.3} s",
                    epoch_time.week,
                    epoch_time.tow()
                )
            }
            Self::NonFiniteState => {
                write!(f, "[ekf] filter state or covariance contains non-finite values")
            }
        }
    }
}

impl Error for EkfError {}

/// Explicit physical model switches and noise parameters for the 8-state EKF.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct EkfConfig {
    /// Minimum satellite elevation angle [deg].
    pub elevation_mask_deg: f64,
    /// Enable Sagnac Earth-rotation correction for pseudoranges and Doppler.
    pub use_sagnac: bool,
    /// Enable relativistic eccentricity clock bias and drift corrections.
    pub use_relativity: bool,
    /// Enable Saastamoinen tropospheric delay correction.
    pub use_troposphere: bool,
    /// Enable dual-frequency L1/L2 Ionosphere-Free pseudorange when L2 is present.
    pub use_ionosphere_free: bool,
    /// Optional Klobuchar L1 ionospheric parameters applied when L1/L2 IF is not used.
    pub klobuchar: Option<KlobucharParams>,
    /// Enable L1 Doppler range-rate updates when `D1C` is present.
    pub use_doppler: bool,
    /// Enable elevation-dependent measurement variance scaling `1 / sin^2(el)`.
    pub use_elevation_weights: bool,
    /// Optional minimum C/N0 threshold [dB-Hz] applied when `S1C` is present.
    pub min_cn0_dbhz: Option<f64>,
    /// Enable SIGMA-epsilon C/N0 pseudorange variance term when `S1C` is present.
    pub use_cn0_weights: bool,
    /// Continuous white-noise acceleration PSD per ECEF axis [m^2/s^3].
    pub accel_psd_m2_per_s3: f64,
    /// Receiver clock bias random-walk PSD [m^2/s].
    pub clock_bias_psd_m2_per_s: f64,
    /// Receiver clock drift random-walk PSD [m^2/s^3].
    pub clock_drift_psd_m2_per_s3: f64,
    /// Zenith pseudorange measurement standard deviation [m].
    pub pseudorange_sigma_m: f64,
    /// Zenith L1 Doppler range-rate standard deviation [m/s].
    pub doppler_sigma_mps: f64,
    /// Initial position standard deviation when initializing from an SPP solution [m].
    pub init_pos_sigma_m: f64,
    /// Initial velocity standard deviation [m/s].
    pub init_vel_sigma_mps: f64,
    /// Initial clock bias standard deviation [m].
    pub init_clock_bias_sigma_m: f64,
    /// Initial clock drift standard deviation [m/s].
    pub init_clock_drift_sigma_mps: f64,
}

impl EkfConfig {
    /// Preset for a stationary receiver with dual-frequency observations when available.
    pub fn static_receiver() -> Self {
        Self {
            elevation_mask_deg: DEFAULT_ELEVATION_MASK_DEG,
            use_sagnac: true,
            use_relativity: true,
            use_troposphere: true,
            use_ionosphere_free: true,
            klobuchar: None,
            use_doppler: true,
            use_elevation_weights: true,
            min_cn0_dbhz: None,
            use_cn0_weights: false,
            accel_psd_m2_per_s3: 0.0,
            clock_bias_psd_m2_per_s: 0.05,
            clock_drift_psd_m2_per_s3: 0.01,
            pseudorange_sigma_m: 3.0,
            doppler_sigma_mps: 0.10,
            init_pos_sigma_m: 15.0,
            init_vel_sigma_mps: 5.0,
            init_clock_bias_sigma_m: 30.0,
            init_clock_drift_sigma_mps: 10.0,
        }
    }

    /// Preset for a moving receiver using constant-velocity kinematics.
    pub fn dynamic() -> Self {
        Self {
            elevation_mask_deg: DEFAULT_ELEVATION_MASK_DEG,
            use_sagnac: true,
            use_relativity: true,
            use_troposphere: true,
            use_ionosphere_free: true,
            klobuchar: None,
            use_doppler: true,
            use_elevation_weights: true,
            min_cn0_dbhz: None,
            use_cn0_weights: false,
            accel_psd_m2_per_s3: 0.25,
            clock_bias_psd_m2_per_s: 0.05,
            clock_drift_psd_m2_per_s3: 0.01,
            pseudorange_sigma_m: 3.0,
            doppler_sigma_mps: 0.15,
            init_pos_sigma_m: 15.0,
            init_vel_sigma_mps: 5.0,
            init_clock_bias_sigma_m: 30.0,
            init_clock_drift_sigma_mps: 10.0,
        }
    }

    /// Validates all noise parameters, standard deviations, and elevation mask bounds.
    pub fn validate(&self) -> Result<(), EkfError> {
        if !self.elevation_mask_deg.is_finite() || !(0.0..90.0).contains(&self.elevation_mask_deg) {
            return Err(EkfError::InvalidConfig {
                reason: "elevation_mask_deg must be finite and in [0, 90)",
            });
        }
        if let Some(params) = self.klobuchar {
            params.validate().map_err(|_| EkfError::InvalidConfig {
                reason: "klobuchar alpha/beta coefficients must be finite",
            })?;
        }
        if let Some(mask_dbhz) = self.min_cn0_dbhz {
            if !mask_dbhz.is_finite() || !(CN0_MIN_DBHZ..=CN0_MAX_DBHZ).contains(&mask_dbhz) {
                return Err(EkfError::InvalidConfig {
                    reason: "min_cn0_dbhz must be finite and in [0, 65] dB-Hz",
                });
            }
        }
        let non_negative = [
            (self.accel_psd_m2_per_s3, "accel_psd_m2_per_s3 must be finite and >= 0"),
            (
                self.clock_bias_psd_m2_per_s,
                "clock_bias_psd_m2_per_s must be finite and >= 0",
            ),
            (
                self.clock_drift_psd_m2_per_s3,
                "clock_drift_psd_m2_per_s3 must be finite and >= 0",
            ),
        ];
        for (val, reason) in non_negative {
            if !val.is_finite() || val < 0.0 {
                return Err(EkfError::InvalidConfig { reason });
            }
        }
        let strictly_positive = [
            (self.pseudorange_sigma_m, "pseudorange_sigma_m must be finite and > 0"),
            (self.doppler_sigma_mps, "doppler_sigma_mps must be finite and > 0"),
            (self.init_pos_sigma_m, "init_pos_sigma_m must be finite and > 0"),
            (self.init_vel_sigma_mps, "init_vel_sigma_mps must be finite and > 0"),
            (
                self.init_clock_bias_sigma_m,
                "init_clock_bias_sigma_m must be finite and > 0",
            ),
            (
                self.init_clock_drift_sigma_mps,
                "init_clock_drift_sigma_mps must be finite and > 0",
            ),
        ];
        for (val, reason) in strictly_positive {
            if !val.is_finite() || val <= 0.0 {
                return Err(EkfError::InvalidConfig { reason });
            }
        }
        Ok(())
    }
}

impl Default for EkfConfig {
    fn default() -> Self {
        Self::static_receiver()
    }
}

/// Output summary produced after processing one epoch with [`Ekf::step`].
#[derive(Debug, Clone, PartialEq)]
pub struct EkfEpochOutput {
    pub time: GpsTime,
    pub pos_ecef_m: Vec3,
    pub vel_ecef_mps: Vec3,
    pub clock_bias_m: f64,
    pub clock_drift_mps: f64,
    pub covariance: [[f64; EKF_STATE_DIM]; EKF_STATE_DIM],
    pub pseudoranges_used: usize,
    pub dopplers_used: usize,
    pub rejected_observations: usize,
    pub cn0_fallback_count: usize,
    pub pr_residuals_m: Vec<f64>,
    pub doppler_residuals_mps: Vec<f64>,
}

impl EkfEpochOutput {
    /// Returns receiver clock bias `b / c` [s].
    pub fn clock_bias_s(&self) -> f64 {
        self.clock_bias_m / SPEED_OF_LIGHT
    }

    /// Returns receiver clock drift `d / c` [s/s].
    pub fn clock_drift_s_per_s(&self) -> f64 {
        self.clock_drift_mps / SPEED_OF_LIGHT
    }
}

/// 8-state Extended Kalman Filter with sequential scalar updates and Joseph covariance form.
#[derive(Debug, Clone, PartialEq)]
pub struct Ekf {
    state: [f64; EKF_STATE_DIM],
    covariance: [[f64; EKF_STATE_DIM]; EKF_STATE_DIM],
    last_time: GpsTime,
    config: EkfConfig,
}

impl Ekf {
    /// Creates an EKF from an explicit initial state vector, diagonal covariance, and epoch time.
    pub fn new(
        pos_ecef_m: Vec3,
        vel_ecef_mps: Vec3,
        clock_bias_m: f64,
        clock_drift_mps: f64,
        initial_time: GpsTime,
        config: EkfConfig,
    ) -> Result<Self, EkfError> {
        config.validate()?;
        if !pos_ecef_m.is_finite() || pos_ecef_m.norm() < SURFACE_RADIUS_THRESHOLD_M {
            return Err(EkfError::InvalidInput {
                reason: "initial pos_ecef_m must be finite and near Earth's surface",
            });
        }
        if !vel_ecef_mps.is_finite() || !clock_bias_m.is_finite() || !clock_drift_mps.is_finite() {
            return Err(EkfError::InvalidInput {
                reason: "initial velocity and clock terms must be finite",
            });
        }

        let state = [
            pos_ecef_m.x,
            pos_ecef_m.y,
            pos_ecef_m.z,
            vel_ecef_mps.x,
            vel_ecef_mps.y,
            vel_ecef_mps.z,
            clock_bias_m,
            clock_drift_mps,
        ];

        let mut covariance = [[0.0_f64; EKF_STATE_DIM]; EKF_STATE_DIM];
        let p_var = config.init_pos_sigma_m * config.init_pos_sigma_m;
        let v_var = config.init_vel_sigma_mps * config.init_vel_sigma_mps;
        let b_var = config.init_clock_bias_sigma_m * config.init_clock_bias_sigma_m;
        let d_var = config.init_clock_drift_sigma_mps * config.init_clock_drift_sigma_mps;
        covariance[0][0] = p_var;
        covariance[1][1] = p_var;
        covariance[2][2] = p_var;
        covariance[3][3] = v_var;
        covariance[4][4] = v_var;
        covariance[5][5] = v_var;
        covariance[6][6] = b_var;
        covariance[7][7] = d_var;

        Ok(Self {
            state,
            covariance,
            last_time: initial_time,
            config,
        })
    }

    /// Initializes the EKF from a converged single-epoch SPP solution.
    pub fn from_spp(
        solution: &EpochSolution,
        initial_time: GpsTime,
        config: EkfConfig,
    ) -> Result<Self, EkfError> {
        Self::new(
            solution.pos_ecef,
            Vec3::zero(),
            solution.clock_bias_m,
            0.0,
            initial_time,
            config,
        )
    }

    /// Initializes the EKF from converged SPP position and Doppler velocity solutions.
    pub fn from_spp_and_doppler(
        spp: &EpochSolution,
        doppler: &VelocitySolution,
        initial_time: GpsTime,
        config: EkfConfig,
    ) -> Result<Self, EkfError> {
        Self::new(
            spp.pos_ecef,
            doppler.velocity_ecef_mps,
            spp.clock_bias_m,
            doppler.clock_drift_mps,
            initial_time,
            config,
        )
    }

    /// Returns the current 8-element state vector.
    pub fn state(&self) -> &[f64; EKF_STATE_DIM] {
        &self.state
    }

    /// Returns the current 8×8 covariance matrix.
    pub fn covariance(&self) -> &[[f64; EKF_STATE_DIM]; EKF_STATE_DIM] {
        &self.covariance
    }

    /// Returns the timestamp of the last processed epoch.
    pub fn last_time(&self) -> GpsTime {
        self.last_time
    }

    /// Returns the estimated ECEF position [m].
    pub fn position_ecef_m(&self) -> Vec3 {
        Vec3::new(self.state[0], self.state[1], self.state[2])
    }

    /// Returns the estimated ECEF velocity [m/s].
    pub fn velocity_ecef_mps(&self) -> Vec3 {
        Vec3::new(self.state[3], self.state[4], self.state[5])
    }

    /// Propagates state and covariance forward to `epoch_time` using constant velocity.
    pub fn predict_to(&mut self, epoch_time: GpsTime) -> Result<f64, EkfError> {
        let dt_s = epoch_time.diff_seconds(self.last_time);
        if !dt_s.is_finite() {
            return Err(EkfError::InvalidInput {
                reason: "time difference between epochs is non-finite",
            });
        }
        if dt_s < 0.0 {
            return Err(EkfError::NegativeTimeStep { dt_s });
        }
        if dt_s == 0.0 {
            return Ok(0.0);
        }

        // State propagation: p += dt * v, b += dt * d.
        let mut x_next = self.state;
        x_next[0] += dt_s * self.state[3];
        x_next[1] += dt_s * self.state[4];
        x_next[2] += dt_s * self.state[5];
        x_next[6] += dt_s * self.state[7];

        if x_next.iter().any(|v| !v.is_finite()) {
            return Err(EkfError::NonFiniteState);
        }

        // Build F explicitly for readable propagation F * P * F^T + Q.
        let mut f = [[0.0_f64; EKF_STATE_DIM]; EKF_STATE_DIM];
        for i in 0..EKF_STATE_DIM {
            f[i][i] = 1.0;
        }
        f[0][3] = dt_s;
        f[1][4] = dt_s;
        f[2][5] = dt_s;
        f[6][7] = dt_s;

        let fp = matmul_8x8(&f, &self.covariance);
        let mut p_next = [[0.0_f64; EKF_STATE_DIM]; EKF_STATE_DIM];
        for r in 0..EKF_STATE_DIM {
            for c in 0..EKF_STATE_DIM {
                let mut sum = 0.0_f64;
                for k in 0..EKF_STATE_DIM {
                    sum += fp[r][k] * f[c][k];
                }
                p_next[r][c] = sum;
            }
        }

        // Exact discrete process noise covariance for white acceleration and two-state clock.
        let dt2 = dt_s * dt_s;
        let dt3 = dt2 * dt_s;
        let q_pp = self.config.accel_psd_m2_per_s3 * dt3 / 3.0;
        let q_pv = self.config.accel_psd_m2_per_s3 * dt2 / 2.0;
        let q_vv = self.config.accel_psd_m2_per_s3 * dt_s;

        for axis in 0..3 {
            p_next[axis][axis] += q_pp;
            p_next[axis][axis + 3] += q_pv;
            p_next[axis + 3][axis] += q_pv;
            p_next[axis + 3][axis + 3] += q_vv;
        }

        let q_bb =
            self.config.clock_bias_psd_m2_per_s * dt_s + self.config.clock_drift_psd_m2_per_s3 * dt3 / 3.0;
        let q_bd = self.config.clock_drift_psd_m2_per_s3 * dt2 / 2.0;
        let q_dd = self.config.clock_drift_psd_m2_per_s3 * dt_s;

        p_next[6][6] += q_bb;
        p_next[6][7] += q_bd;
        p_next[7][6] += q_bd;
        p_next[7][7] += q_dd;

        symmetrize_8x8(&mut p_next);
        if has_non_finite_8x8(&p_next) {
            return Err(EkfError::NonFiniteState);
        }

        self.state = x_next;
        self.covariance = p_next;
        self.last_time = epoch_time;

        ensures!(
            is_symmetric_8x8(&self.covariance) && has_non_negative_diag_8x8(&self.covariance),
            "EKF covariance must remain symmetric with non-negative diagonal after predict"
        );

        Ok(dt_s)
    }

    /// Applies one scalar measurement update using the Joseph-form covariance update.
    pub fn update_scalar(
        &mut self,
        h: [f64; EKF_STATE_DIM],
        innovation: f64,
        meas_variance: f64,
    ) -> Result<(), EkfError> {
        if h.iter().any(|v| !v.is_finite())
            || !innovation.is_finite()
            || !meas_variance.is_finite()
            || meas_variance <= 0.0
        {
            return Err(EkfError::InvalidInput {
                reason: "measurement row, innovation, or variance is invalid",
            });
        }

        let mut ph = [0.0_f64; EKF_STATE_DIM];
        for r in 0..EKF_STATE_DIM {
            let mut sum = 0.0_f64;
            for c in 0..EKF_STATE_DIM {
                sum += self.covariance[r][c] * h[c];
            }
            ph[r] = sum;
        }

        let mut s = meas_variance;
        for i in 0..EKF_STATE_DIM {
            s += h[i] * ph[i];
        }
        if !s.is_finite() || s <= 0.0 {
            return Err(EkfError::NonPositiveInnovationVariance { variance: s });
        }

        let mut k = [0.0_f64; EKF_STATE_DIM];
        for i in 0..EKF_STATE_DIM {
            k[i] = ph[i] / s;
        }

        let mut x_next = self.state;
        for i in 0..EKF_STATE_DIM {
            x_next[i] += k[i] * innovation;
        }
        if x_next.iter().any(|v| !v.is_finite()) {
            return Err(EkfError::NonFiniteState);
        }

        // Joseph form: P_next = (I - K h^T) P (I - K h^T)^T + K r K^T.
        let mut a = [[0.0_f64; EKF_STATE_DIM]; EKF_STATE_DIM];
        for r in 0..EKF_STATE_DIM {
            for c in 0..EKF_STATE_DIM {
                a[r][c] = if r == c { 1.0 } else { 0.0 } - k[r] * h[c];
            }
        }

        let ap = matmul_8x8(&a, &self.covariance);
        let mut p_next = [[0.0_f64; EKF_STATE_DIM]; EKF_STATE_DIM];
        for r in 0..EKF_STATE_DIM {
            for c in 0..EKF_STATE_DIM {
                let mut sum = k[r] * meas_variance * k[c];
                for j in 0..EKF_STATE_DIM {
                    sum += ap[r][j] * a[c][j];
                }
                p_next[r][c] = sum;
            }
        }

        symmetrize_8x8(&mut p_next);
        if has_non_finite_8x8(&p_next) {
            return Err(EkfError::NonFiniteState);
        }

        self.state = x_next;
        self.covariance = p_next;

        ensures!(
            is_symmetric_8x8(&self.covariance) && has_non_negative_diag_8x8(&self.covariance),
            "EKF covariance must remain symmetric with non-negative diagonal after Joseph update"
        );

        Ok(())
    }

    /// Predicts to `epoch.time` and applies sequential pseudorange and Doppler updates.
    pub fn step(
        &mut self,
        epoch: &ObservationEpoch,
        ephemerides: &[GpsEphemeris],
    ) -> Result<EkfEpochOutput, EkfError> {
        let mut candidate = self.clone();
        candidate.predict_to(epoch.time)?;

        let omega_over_c = OMEGA_EARTH / SPEED_OF_LIGHT;
        let pr_var_base = candidate.config.pseudorange_sigma_m * candidate.config.pseudorange_sigma_m;
        let dop_var_base = candidate.config.doppler_sigma_mps * candidate.config.doppler_sigma_mps;

        let mut pseudoranges_used = 0usize;
        let mut dopplers_used = 0usize;
        let mut rejected_observations = 0usize;
        let mut cn0_fallback_count = 0usize;
        let mut pr_residuals_m = Vec::with_capacity(epoch.observations.len());
        let mut doppler_residuals_mps = Vec::with_capacity(epoch.observations.len());

        for obs in &epoch.observations {
            if let (Some(mask_dbhz), Some(cn0)) = (candidate.config.min_cn0_dbhz, obs.snr_s1c_dbhz) {
                match passes_cn0_mask(cn0, mask_dbhz) {
                    Ok(true) => {}
                    Ok(false) | Err(_) => {
                        rejected_observations += 1;
                        continue;
                    }
                }
            }
            let Some(eph) = select_ephemeris(ephemerides, obs.prn, epoch.time) else {
                rejected_observations += 1;
                continue;
            };
            let (meas_pr_m, if_used) = if candidate.config.use_ionosphere_free {
                if let Some(l2_m) = obs.pseudorange_l2_m {
                    match ionosphere_free_pseudorange(obs.pseudorange_c1c_m, l2_m) {
                        Ok(p_if) => (p_if, true),
                        Err(_) => {
                            rejected_observations += 1;
                            continue;
                        }
                    }
                } else {
                    (obs.pseudorange_c1c_m, false)
                }
            } else {
                (obs.pseudorange_c1c_m, false)
            };

            let Ok(sat) = compute_satellite_state(eph, epoch.time, meas_pr_m) else {
                rejected_observations += 1;
                continue;
            };

            let rx_pos = candidate.position_ecef_m();
            let sat_pos_pr = if candidate.config.use_sagnac {
                let travel_time_s = (sat.pos_ecef - rx_pos).norm() / SPEED_OF_LIGHT;
                match apply_sagnac_rotation(sat.pos_ecef, travel_time_s) {
                    Ok(rotated) => rotated,
                    Err(_) => {
                        rejected_observations += 1;
                        continue;
                    }
                }
            } else {
                sat.pos_ecef
            };

            let Ok(look) = compute_az_el(rx_pos, sat_pos_pr) else {
                rejected_observations += 1;
                continue;
            };
            if candidate.config.elevation_mask_deg > 0.0
                && look.el_deg() < candidate.config.elevation_mask_deg
            {
                rejected_observations += 1;
                continue;
            }

            let weight = if candidate.config.use_elevation_weights {
                match elevation_weight(look.el_rad.max(0.0)) {
                    Ok(w) => w,
                    Err(_) => {
                        rejected_observations += 1;
                        continue;
                    }
                }
            } else {
                1.0
            };

            // Pseudorange update.
            let diff = sat_pos_pr - rx_pos;
            let rho = diff.norm();
            if !rho.is_finite() || rho < 1.0 {
                rejected_observations += 1;
                continue;
            }
            let ux = diff.x / rho;
            let uy = diff.y / rho;
            let uz = diff.z / rho;

            let rx_geo_opt = if candidate.config.use_troposphere
                || (!if_used && candidate.config.klobuchar.is_some())
            {
                let Ok(geo) = ecef_to_geodetic(rx_pos) else {
                    rejected_observations += 1;
                    continue;
                };
                Some(geo)
            } else {
                None
            };

            let tropo_m = if candidate.config.use_troposphere {
                let Some(rx_geo) = rx_geo_opt else {
                    rejected_observations += 1;
                    continue;
                };
                match saastamoinen_delay(rx_geo, look.el_rad.max(0.0)) {
                    Ok(delay) => delay,
                    Err(_) => {
                        rejected_observations += 1;
                        continue;
                    }
                }
            } else {
                0.0
            };

            let iono_m = match (if_used, candidate.config.klobuchar, rx_geo_opt) {
                (false, Some(params), Some(rx_geo)) => {
                    let clamped = AzEl::new(look.az_rad, look.el_rad.max(0.0));
                    match klobuchar_delay_l1_m(rx_geo, clamped, epoch.time.tow(), &params) {
                        Ok(delay) => delay,
                        Err(_) => {
                            rejected_observations += 1;
                            continue;
                        }
                    }
                }
                _ => 0.0,
            };

            let mut sat_clock_s = sat.clock_bias_s;
            if candidate.config.use_relativity {
                sat_clock_s += sat.relativistic_clock_s;
            }
            if !if_used {
                sat_clock_s -= sat.tgd_s;
            }

            let pred_pr = rho + candidate.state[6] - SPEED_OF_LIGHT * sat_clock_s + tropo_m + iono_m;
            let pr_innov = meas_pr_m - pred_pr;
            let h_pr = [-ux, -uy, -uz, 0.0, 0.0, 0.0, 1.0, 0.0];
            let r_pr = if candidate.config.use_cn0_weights {
                match obs.snr_s1c_dbhz {
                    Some(cn0) => match cn0_variance_m2(cn0) {
                        Ok(cn0_var_m2) => pr_var_base / weight + cn0_var_m2,
                        Err(_) => {
                            rejected_observations += 1;
                            continue;
                        }
                    },
                    None => {
                        cn0_fallback_count += 1;
                        pr_var_base / weight
                    }
                }
            } else {
                if candidate.config.min_cn0_dbhz.is_some() && obs.snr_s1c_dbhz.is_none() {
                    cn0_fallback_count += 1;
                }
                pr_var_base / weight
            };
            candidate.update_scalar(h_pr, pr_innov, r_pr)?;
            pr_residuals_m.push(pr_innov);
            pseudoranges_used += 1;

            // Optional L1 Doppler update using updated position/velocity linearization.
            if candidate.config.use_doppler {
                if let Some(doppler_hz) = obs.doppler_d1c_hz {
                    let range_rate_meas_mps =
                        match doppler_to_range_rate_mps(doppler_hz, GPS_L1_WAVELENGTH_M) {
                            Ok(v) => v,
                            Err(_) => {
                                rejected_observations += 1;
                                continue;
                            }
                        };
                    let rx_pos = candidate.position_ecef_m();
                    let rx_vel = candidate.velocity_ecef_mps();
                    let d_los = sat.pos_ecef - rx_pos;
                    let d_rho = d_los.norm();
                    if !d_rho.is_finite() || d_rho < 1.0 {
                        rejected_observations += 1;
                        continue;
                    }
                    let d_ux = d_los.x / d_rho;
                    let d_uy = d_los.y / d_rho;
                    let d_uz = d_los.z / d_rho;

                    let sat_clock_drift = sat.clock_drift_s_per_s
                        + if candidate.config.use_relativity {
                            sat.relativistic_clock_drift_s_per_s
                        } else {
                            0.0
                        };

                    let sagnac_dot_mps = if candidate.config.use_sagnac {
                        omega_over_c
                            * (sat.vel_ecef.x * rx_pos.y + sat.pos_ecef.x * rx_vel.y
                                - sat.vel_ecef.y * rx_pos.x
                                - sat.pos_ecef.y * rx_vel.x)
                    } else {
                        0.0
                    };

                    let pred_rr = d_ux * (sat.vel_ecef.x - rx_vel.x)
                        + d_uy * (sat.vel_ecef.y - rx_vel.y)
                        + d_uz * (sat.vel_ecef.z - rx_vel.z)
                        + candidate.state[7]
                        - SPEED_OF_LIGHT * sat_clock_drift
                        + sagnac_dot_mps;

                    let h_dop = if candidate.config.use_sagnac {
                        [
                            0.0,
                            0.0,
                            0.0,
                            -d_ux - omega_over_c * sat.pos_ecef.y,
                            -d_uy + omega_over_c * sat.pos_ecef.x,
                            -d_uz,
                            0.0,
                            1.0,
                        ]
                    } else {
                        [0.0, 0.0, 0.0, -d_ux, -d_uy, -d_uz, 0.0, 1.0]
                    };

                    let dop_innov = range_rate_meas_mps - pred_rr;
                    let r_dop = dop_var_base / weight;
                    candidate.update_scalar(h_dop, dop_innov, r_dop)?;
                    doppler_residuals_mps.push(dop_innov);
                    dopplers_used += 1;
                }
            }
        }

        if pseudoranges_used == 0 && dopplers_used == 0 {
            return Err(EkfError::NoUsableMeasurements {
                epoch_time: epoch.time,
            });
        }

        *self = candidate;

        Ok(EkfEpochOutput {
            time: epoch.time,
            pos_ecef_m: self.position_ecef_m(),
            vel_ecef_mps: self.velocity_ecef_mps(),
            clock_bias_m: self.state[6],
            clock_drift_mps: self.state[7],
            covariance: self.covariance,
            pseudoranges_used,
            dopplers_used,
            rejected_observations,
            cn0_fallback_count,
            pr_residuals_m,
            doppler_residuals_mps,
        })
    }
}

fn matmul_8x8(
    a: &[[f64; EKF_STATE_DIM]; EKF_STATE_DIM],
    b: &[[f64; EKF_STATE_DIM]; EKF_STATE_DIM],
) -> [[f64; EKF_STATE_DIM]; EKF_STATE_DIM] {
    let mut out = [[0.0_f64; EKF_STATE_DIM]; EKF_STATE_DIM];
    for r in 0..EKF_STATE_DIM {
        for c in 0..EKF_STATE_DIM {
            let mut sum = 0.0_f64;
            for k in 0..EKF_STATE_DIM {
                sum += a[r][k] * b[k][c];
            }
            out[r][c] = sum;
        }
    }
    out
}

fn symmetrize_8x8(m: &mut [[f64; EKF_STATE_DIM]; EKF_STATE_DIM]) {
    for r in 0..EKF_STATE_DIM {
        for c in (r + 1)..EKF_STATE_DIM {
            let avg = 0.5 * (m[r][c] + m[c][r]);
            m[r][c] = avg;
            m[c][r] = avg;
        }
    }
}

fn has_non_finite_8x8(m: &[[f64; EKF_STATE_DIM]; EKF_STATE_DIM]) -> bool {
    m.iter().any(|row| row.iter().any(|v| !v.is_finite()))
}

#[cfg_attr(not(debug_assertions), allow(dead_code))]
fn is_symmetric_8x8(m: &[[f64; EKF_STATE_DIM]; EKF_STATE_DIM]) -> bool {
    for r in 0..EKF_STATE_DIM {
        for c in (r + 1)..EKF_STATE_DIM {
            let tol = 1e-10 * m[r][c].abs().max(1.0);
            if (m[r][c] - m[c][r]).abs() > tol {
                return false;
            }
        }
    }
    true
}

#[cfg_attr(not(debug_assertions), allow(dead_code))]
fn has_non_negative_diag_8x8(m: &[[f64; EKF_STATE_DIM]; EKF_STATE_DIM]) -> bool {
    (0..EKF_STATE_DIM).all(|i| m[i][i] >= 0.0)
}
