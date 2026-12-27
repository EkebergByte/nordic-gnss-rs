//! GPS broadcast ephemeris orbit computation (Kepler's equation via Newton-Raphson, IS-GPS-200).
//!
//! Implements the exact GPS broadcast ephemeris algorithm from IS-GPS-200 Table 20-IV
//! for Phase 1 (bare GPS L1 SPP, without the Phase 2 relativistic clock correction).

use std::error::Error;
use std::f64::consts::{PI, TAU};
use std::fmt;

use crate::constants::{
    KEPLER_MAX_ITER, KEPLER_TOLERANCE_RAD, MAX_EPHEMERIS_AGE_S, MU_GPS, OMEGA_EARTH, RELATIVITY_F,
    SPEED_OF_LIGHT,
};
use crate::corrections::{relativistic_clock_correction, CorrectionError};
use crate::time::{GpsTime, TimeError};
use crate::types::{SatelliteState, Vec3};

/// Error returned when satellite orbit or clock computation fails.
#[derive(Debug, Clone, PartialEq)]
pub enum OrbitError {
    UnhealthySatellite { prn: u8, health_code: u32 },
    InvalidEphemeris { prn: u8, reason: &'static str },
    EphemerisExpired { prn: u8, age_s: f64 },
    InvalidPseudorange { prn: u8, pseudorange_m: f64 },
    KeplerDidNotConverge { m_k: f64, eccentricity: f64, last_delta_rad: f64 },
    Correction(CorrectionError),
    Time(TimeError),
}

impl fmt::Display for OrbitError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::UnhealthySatellite { prn, health_code } => {
                write!(
                    f,
                    "[orbit::compute_satellite_state] GPS G{prn:02} flagged unhealthy (6-bit health code = {health_code})"
                )
            }
            Self::InvalidEphemeris { prn, reason } => {
                write!(
                    f,
                    "[orbit::validate_ephemeris] invalid ephemeris for GPS G{prn:02}: {reason}"
                )
            }
            Self::EphemerisExpired { prn, age_s } => {
                write!(
                    f,
                    "[orbit::compute_satellite_state] ephemeris expired for GPS G{prn:02}: |t - t_oe| = {:.1} s (limit {MAX_EPHEMERIS_AGE_S:.0} s)",
                    age_s.abs()
                )
            }
            Self::InvalidPseudorange { prn, pseudorange_m } => {
                write!(
                    f,
                    "[orbit::compute_satellite_state] invalid pseudorange for GPS G{prn:02}: {pseudorange_m} m"
                )
            }
            Self::KeplerDidNotConverge {
                m_k,
                eccentricity,
                last_delta_rad,
            } => {
                write!(
                    f,
                    "[orbit::solve_kepler] Newton-Raphson did not converge for M_k={m_k}, e={eccentricity} (last ΔE={last_delta_rad:.3e} rad)"
                )
            }
            Self::Correction(err) => write!(f, "[orbit] {err}"),
            Self::Time(err) => write!(f, "[orbit] {err}"),
        }
    }
}

impl Error for OrbitError {}

impl From<CorrectionError> for OrbitError {
    fn from(err: CorrectionError) -> Self {
        Self::Correction(err)
    }
}

impl From<TimeError> for OrbitError {
    fn from(err: TimeError) -> Self {
        Self::Time(err)
    }
}

/// Decoded GPS broadcast ephemeris record (from RINEX 3.04 `.nav`, IS-GPS-200).
///
/// All angular quantities are stored in radians (matching RINEX 3.04 `.nav` conventions).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct GpsEphemeris {
    /// GPS satellite PRN number (`1..=32`).
    pub prn: u8,
    /// Raw 6-bit SV health bitmask (`0` means all navigation data and signals are healthy).
    pub satellite_health: u32,

    // Clock correction parameters
    /// Clock data reference time `t_oc` (GPST).
    pub toc: GpsTime,
    /// Clock bias `a_f0` [s].
    pub af0: f64,
    /// Clock drift `a_f1` [s/s].
    pub af1: f64,
    /// Clock drift rate `a_f2` [s/s^2].
    pub af2: f64,
    /// Group delay differential `T_GD` [s] (IS-GPS-200 §20.3.3.3.3.2).
    pub tgd: f64,

    // Keplerian orbital parameters
    /// Ephemeris reference time `t_oe` (GPST).
    pub toe: GpsTime,
    /// Square root of semi-major axis `sqrt(A)` [m^(1/2)].
    pub sqrt_a: f64,
    /// Orbital eccentricity `e` (dimensionless, `0 <= e < 1`).
    pub e: f64,
    /// Mean anomaly at reference time `M_0` [rad].
    pub m0: f64,
    /// Argument of perigee `ω` [rad].
    pub omega: f64,
    /// Longitude of ascending node at weekly epoch `Ω_0` [rad].
    pub omega0: f64,
    /// Inclination angle at reference time `i_0` [rad].
    pub i0: f64,
    /// Mean motion difference from computed value `Δn` [rad/s].
    pub delta_n: f64,
    /// Rate of right ascension `Ω̇` [rad/s].
    pub omega_dot: f64,
    /// Rate of inclination angle `i̇` [rad/s].
    pub idot: f64,

    // Second-harmonic orbital perturbation corrections
    /// Cosine harmonic correction to argument of latitude `C_uc` [rad].
    pub cuc: f64,
    /// Sine harmonic correction to argument of latitude `C_us` [rad].
    pub cus: f64,
    /// Cosine harmonic correction to orbit radius `C_rc` [m].
    pub crc: f64,
    /// Sine harmonic correction to orbit radius `C_rs` [m].
    pub crs: f64,
    /// Cosine harmonic correction to inclination `C_ic` [rad].
    pub cic: f64,
    /// Sine harmonic correction to inclination `C_is` [rad].
    pub cis: f64,
}

impl GpsEphemeris {
    /// Returns `true` if the 6-bit SV health mask indicates a completely healthy satellite.
    pub fn is_healthy(&self) -> bool {
        self.satellite_health == 0
    }

    /// Validates physical and numerical invariants of the ephemeris record.
    pub fn validate(&self) -> Result<(), OrbitError> {
        if self.prn == 0 || self.prn > 32 {
            return Err(OrbitError::InvalidEphemeris {
                prn: self.prn,
                reason: "GPS PRN must be in 1..=32",
            });
        }

        if !self.is_healthy() {
            return Err(OrbitError::UnhealthySatellite {
                prn: self.prn,
                health_code: self.satellite_health,
            });
        }

        let floats = [
            self.af0,
            self.af1,
            self.af2,
            self.tgd,
            self.sqrt_a,
            self.e,
            self.m0,
            self.omega,
            self.omega0,
            self.i0,
            self.delta_n,
            self.omega_dot,
            self.idot,
            self.cuc,
            self.cus,
            self.crc,
            self.crs,
            self.cic,
            self.cis,
        ];
        if floats.iter().any(|v| !v.is_finite()) {
            return Err(OrbitError::InvalidEphemeris {
                prn: self.prn,
                reason: "contains non-finite (NaN/inf) parameter",
            });
        }

        if self.sqrt_a <= 0.0 {
            return Err(OrbitError::InvalidEphemeris {
                prn: self.prn,
                reason: "sqrt_a must be strictly positive",
            });
        }

        let a = self.sqrt_a * self.sqrt_a;
        let a_cubed = a * a * a;
        if !a_cubed.is_finite() || a_cubed <= 0.0 {
            return Err(OrbitError::InvalidEphemeris {
                prn: self.prn,
                reason: "semi-major axis a^3 overflows or underflows f64",
            });
        }

        if !(0.0..1.0).contains(&self.e) {
            return Err(OrbitError::InvalidEphemeris {
                prn: self.prn,
                reason: "eccentricity e must lie in [0, 1) for an elliptical orbit",
            });
        }

        Ok(())
    }
}

/// Solves Kepler's equation `E - e * sin(E) = M_k` for eccentric anomaly `E` [rad]
/// using Newton-Raphson iteration.
///
/// Reduces `M_k` into `[-π, π]` first to avoid precision loss for large angles and
/// switches initial guess for high eccentricities (`e > 0.8`) to ensure convergence
/// across the entire elliptical range `0 <= e < 1`.
pub fn solve_kepler(m_k: f64, eccentricity: f64) -> Result<f64, OrbitError> {
    if !m_k.is_finite() || !eccentricity.is_finite() || !(0.0..1.0).contains(&eccentricity) {
        return Err(OrbitError::KeplerDidNotConverge {
            m_k,
            eccentricity,
            last_delta_rad: f64::NAN,
        });
    }

    // Wrap M_k into [-π, π] so sin/cos remain maximally accurate.
    let m_wrapped = (m_k + PI).rem_euclid(TAU) - PI;
    let mut eccentric_anomaly = if eccentricity > 0.8 {
        if m_wrapped >= 0.0 { PI } else { -PI }
    } else {
        m_wrapped
    };
    let mut last_delta = f64::INFINITY;

    for _ in 0..KEPLER_MAX_ITER {
        let f = eccentric_anomaly - eccentricity * eccentric_anomaly.sin() - m_wrapped;
        let df = 1.0 - eccentricity * eccentric_anomaly.cos();
        if df <= 0.0 || !df.is_finite() {
            return Err(OrbitError::KeplerDidNotConverge {
                m_k,
                eccentricity,
                last_delta_rad: last_delta,
            });
        }

        let delta = f / df;
        eccentric_anomaly -= delta;
        last_delta = delta.abs();

        if last_delta < KEPLER_TOLERANCE_RAD {
            return Ok(eccentric_anomaly);
        }
    }

    Err(OrbitError::KeplerDidNotConverge {
        m_k,
        eccentricity,
        last_delta_rad: last_delta,
    })
}

/// Computes the Phase 1 polynomial satellite clock bias `δt^s(t) = a_f0 + a_f1*dt + a_f2*dt^2` [s].
///
/// Note: The Einstein relativistic eccentricity term `Δt_r = F * e * sqrt(A) * sin(E_k)` is
/// intentionally omitted in Phase 1 and added in Phase 2 for the ablation study.
pub fn satellite_clock_bias(ephemeris: &GpsEphemeris, t: GpsTime) -> Result<f64, OrbitError> {
    ephemeris.validate()?;
    let dt = t.diff_seconds(ephemeris.toc);
    let bias_s = ephemeris.af0 + ephemeris.af1 * dt + ephemeris.af2 * dt * dt;
    if !bias_s.is_finite() {
        return Err(OrbitError::InvalidEphemeris {
            prn: ephemeris.prn,
            reason: "computed non-finite satellite clock bias",
        });
    }
    Ok(bias_s)
}

/// Computes the polynomial satellite clock drift `d(δt^s)/dt = a_f1 + 2 * a_f2 * dt` [s/s].
///
/// The relativistic clock drift `d(Δt_rel)/dt = F * e * sqrt(A) * cos(E_k) * E_dot` is
/// computed alongside orbital velocity in [`compute_satellite_state`].
pub fn satellite_clock_drift(ephemeris: &GpsEphemeris, t: GpsTime) -> Result<f64, OrbitError> {
    ephemeris.validate()?;
    let dt = t.diff_seconds(ephemeris.toc);
    let drift = ephemeris.af1 + 2.0 * ephemeris.af2 * dt;
    if !drift.is_finite() {
        return Err(OrbitError::InvalidEphemeris {
            prn: ephemeris.prn,
            reason: "computed non-finite satellite clock drift",
        });
    }
    Ok(drift)
}

/// Computes GPS satellite ECEF position [m] and clock bias [s] at signal transmission time `t_tx`.
///
/// Implements IS-GPS-200 Table 20-IV using the receiver epoch `t_rx` and observed
/// L1 pseudorange `pseudorange_m` to recover `t_tx = t_rx - P/c - δt^s`.
pub fn compute_satellite_state(
    ephemeris: &GpsEphemeris,
    t_rx: GpsTime,
    pseudorange_m: f64,
) -> Result<SatelliteState, OrbitError> {
    ephemeris.validate()?;

    if !pseudorange_m.is_finite() || pseudorange_m <= 0.0 {
        return Err(OrbitError::InvalidPseudorange {
            prn: ephemeris.prn,
            pseudorange_m,
        });
    }

    // 1. Recover signal transmission time t_tx (two-pass clock refinement).
    let travel_time_s = pseudorange_m / SPEED_OF_LIGHT;
    let t_tx_approx = t_rx.add_seconds(-travel_time_s)?;
    let clock_bias_approx_s = satellite_clock_bias(ephemeris, t_tx_approx)?;
    let t_tx = t_rx.add_seconds(-travel_time_s - clock_bias_approx_s)?;
    let clock_bias_s = satellite_clock_bias(ephemeris, t_tx)?;
    let clock_drift_s_per_s = satellite_clock_drift(ephemeris, t_tx)?;

    // 2. Time elapsed since ephemeris reference epoch t_oe.
    // Allow a 1.0 s propagation margin beyond MAX_EPHEMERIS_AGE_S because t_tx is ~0.07 s
    // earlier than t_rx (which select_ephemeris checks against MAX_EPHEMERIS_AGE_S).
    const PROPAGATION_TIME_MARGIN_S: f64 = 1.0;
    let tk = t_tx.diff_seconds(ephemeris.toe);
    if tk.abs() > MAX_EPHEMERIS_AGE_S + PROPAGATION_TIME_MARGIN_S {
        return Err(OrbitError::EphemerisExpired {
            prn: ephemeris.prn,
            age_s: tk,
        });
    }

    // 3. Semi-major axis and corrected mean motion.
    let semi_major_axis = ephemeris.sqrt_a * ephemeris.sqrt_a;
    let n0 = (MU_GPS / (semi_major_axis * semi_major_axis * semi_major_axis)).sqrt();
    let mean_motion = n0 + ephemeris.delta_n;

    // 4. Mean anomaly and Kepler's equation -> eccentric anomaly E_k.
    let m_k = ephemeris.m0 + mean_motion * tk;
    let e_k = solve_kepler(m_k, ephemeris.e)?;
    let (sin_ek, cos_ek) = e_k.sin_cos();

    // Einstein relativistic eccentricity clock term Δt_rel (kept separate for Phase 1/2 ablation).
    let relativistic_clock_s =
        relativistic_clock_correction(ephemeris.e, ephemeris.sqrt_a, e_k)?;

    // 5. True anomaly ν_k (atan2 preserves quadrant unambiguously).
    let true_anomaly = ((1.0 - ephemeris.e * ephemeris.e).sqrt() * sin_ek)
        .atan2(cos_ek - ephemeris.e);

    // 6. Argument of latitude Φ_k and second-harmonic perturbation corrections.
    let phi_k = true_anomaly + ephemeris.omega;
    let (sin_2phi, cos_2phi) = (2.0 * phi_k).sin_cos();

    let delta_u = ephemeris.cus * sin_2phi + ephemeris.cuc * cos_2phi;
    let delta_r = ephemeris.crs * sin_2phi + ephemeris.crc * cos_2phi;
    let delta_i = ephemeris.cis * sin_2phi + ephemeris.cic * cos_2phi;

    // 7. Corrected argument of latitude, orbital radius, and inclination.
    let u_k = phi_k + delta_u;
    let r_k = semi_major_axis * (1.0 - ephemeris.e * cos_ek) + delta_r;
    let i_k = ephemeris.i0 + delta_i + ephemeris.idot * tk;

    // 8. Satellite position in the orbital plane.
    let (sin_uk, cos_uk) = u_k.sin_cos();
    let x_orbital = r_k * cos_uk;
    let y_orbital = r_k * sin_uk;

    // 9. Corrected longitude of ascending node (using weekly t_oe per IS-GPS-200).
    let omega_k = ephemeris.omega0
        + (ephemeris.omega_dot - OMEGA_EARTH) * tk
        - OMEGA_EARTH * ephemeris.toe.tow();

    // 10. Rotate from orbital plane into ECEF.
    let (sin_omega_k, cos_omega_k) = omega_k.sin_cos();
    let (sin_ik, cos_ik) = i_k.sin_cos();

    let x_ecef = x_orbital * cos_omega_k - y_orbital * cos_ik * sin_omega_k;
    let y_ecef = x_orbital * sin_omega_k + y_orbital * cos_ik * cos_omega_k;
    let z_ecef = y_orbital * sin_ik;

    let pos_ecef = Vec3::new(x_ecef, y_ecef, z_ecef);
    if !pos_ecef.is_finite() {
        return Err(OrbitError::InvalidEphemeris {
            prn: ephemeris.prn,
            reason: "computed non-finite ECEF position",
        });
    }

    // 11. Analytical ECEF velocity and relativistic clock drift (IS-GPS-200 / Remondi 2004).
    let one_minus_e_cos_ek = 1.0 - ephemeris.e * cos_ek;
    if !one_minus_e_cos_ek.is_finite() || one_minus_e_cos_ek <= 0.0 {
        return Err(OrbitError::InvalidEphemeris {
            prn: ephemeris.prn,
            reason: "singular (1 - e * cos(E_k)) in orbital velocity computation",
        });
    }

    let ek_dot = mean_motion / one_minus_e_cos_ek;
    let phi_dot = ek_dot * (1.0 - ephemeris.e * ephemeris.e).sqrt() / one_minus_e_cos_ek;

    let delta_u_dot = 2.0 * phi_dot * (ephemeris.cus * cos_2phi - ephemeris.cuc * sin_2phi);
    let delta_r_dot = 2.0 * phi_dot * (ephemeris.crs * cos_2phi - ephemeris.crc * sin_2phi);
    let delta_i_dot = 2.0 * phi_dot * (ephemeris.cis * cos_2phi - ephemeris.cic * sin_2phi);

    let u_dot = phi_dot + delta_u_dot;
    let r_dot = semi_major_axis * ephemeris.e * sin_ek * ek_dot + delta_r_dot;
    let i_dot = ephemeris.idot + delta_i_dot;
    let omega_k_dot = ephemeris.omega_dot - OMEGA_EARTH;

    let x_orbital_dot = r_dot * cos_uk - y_orbital * u_dot;
    let y_orbital_dot = r_dot * sin_uk + x_orbital * u_dot;

    let vx_ecef = x_orbital_dot * cos_omega_k
        - y_orbital_dot * cos_ik * sin_omega_k
        + y_orbital * sin_ik * sin_omega_k * i_dot
        - y_ecef * omega_k_dot;
    let vy_ecef = x_orbital_dot * sin_omega_k
        + y_orbital_dot * cos_ik * cos_omega_k
        - y_orbital * sin_ik * cos_omega_k * i_dot
        + x_ecef * omega_k_dot;
    let vz_ecef = y_orbital_dot * sin_ik + y_orbital * cos_ik * i_dot;

    let vel_ecef = Vec3::new(vx_ecef, vy_ecef, vz_ecef);
    if !vel_ecef.is_finite() {
        return Err(OrbitError::InvalidEphemeris {
            prn: ephemeris.prn,
            reason: "computed non-finite ECEF velocity",
        });
    }

    let relativistic_clock_drift_s_per_s = RELATIVITY_F * ephemeris.e * ephemeris.sqrt_a * cos_ek * ek_dot;
    if !relativistic_clock_drift_s_per_s.is_finite() {
        return Err(OrbitError::InvalidEphemeris {
            prn: ephemeris.prn,
            reason: "computed non-finite relativistic clock drift",
        });
    }

    Ok(SatelliteState {
        prn: ephemeris.prn,
        pos_ecef,
        vel_ecef,
        clock_bias_s,
        clock_drift_s_per_s,
        relativistic_clock_s,
        relativistic_clock_drift_s_per_s,
        tgd_s: ephemeris.tgd,
    })
}

/// Selects the closest ephemeris in time (`|t - t_oe| <= 7200 s`) for a GPS PRN and
/// validates it.
///
/// Integrity safeguard: the closest-in-time ephemeris is selected before checking
/// health or parameter validity. If the most current broadcast ephemeris flags the
/// satellite as unhealthy (`satellite_health != 0`) or invalid, this function returns
/// `None` rather than silently falling back to an older healthy ephemeris.
pub fn select_ephemeris<'a>(
    ephemerides: &'a [GpsEphemeris],
    prn: u8,
    t: GpsTime,
) -> Option<&'a GpsEphemeris> {
    let (closest, _) = ephemerides
        .iter()
        .filter(|eph| eph.prn == prn)
        .filter_map(|eph| {
            let age_s = t.diff_seconds(eph.toe).abs();
            if age_s <= MAX_EPHEMERIS_AGE_S {
                Some((eph, age_s))
            } else {
                None
            }
        })
        .min_by(|(_, age_a), (_, age_b)| age_a.total_cmp(age_b))?;

    if closest.validate().is_ok() {
        Some(closest)
    } else {
        None
    }
}
