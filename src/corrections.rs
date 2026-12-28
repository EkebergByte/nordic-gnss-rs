//! Physical corrections for GPS positioning: Sagnac rotation, relativistic clock
//! eccentricity, and dual-frequency L1/L2 Ionosphere-Free combination.

use std::error::Error;
use std::fmt;

use crate::constants::{GPS_L1_FREQ_HZ, GPS_L2_FREQ_HZ, OMEGA_EARTH, RELATIVITY_F};
use crate::types::Vec3;

/// Error returned when a physical correction receives invalid or unphysical input.
#[derive(Debug, Clone, PartialEq)]
pub enum CorrectionError {
    NonFiniteInput { context: &'static str },
    InvalidTravelTime { travel_time_s: f64 },
    InvalidOrbitalParameter { reason: &'static str },
    InvalidPseudorange { context: &'static str, value_m: f64 },
    NonPositiveIonosphereFreeResult { p_if_m: f64 },
}

impl fmt::Display for CorrectionError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NonFiniteInput { context } => {
                write!(f, "[corrections::{context}] non-finite input (NaN/inf)")
            }
            Self::InvalidTravelTime { travel_time_s } => {
                write!(
                    f,
                    "[corrections::apply_sagnac_rotation] signal travel time must be finite and >= 0, got {travel_time_s} s"
                )
            }
            Self::InvalidOrbitalParameter { reason } => {
                write!(
                    f,
                    "[corrections::relativistic_clock_correction] invalid orbital parameter: {reason}"
                )
            }
            Self::InvalidPseudorange { context, value_m } => {
                write!(
                    f,
                    "[corrections::{context}] pseudorange must be finite and > 0, got {value_m} m"
                )
            }
            Self::NonPositiveIonosphereFreeResult { p_if_m } => {
                write!(
                    f,
                    "[corrections::ionosphere_free_pseudorange] combined L1/L2 pseudorange is non-positive or non-finite ({p_if_m} m)"
                )
            }
        }
    }
}

impl Error for CorrectionError {}

/// Rotates a satellite ECEF position from transmission-time ECEF (`t_tx`) to reception-time
/// ECEF (`t_rx`) to compensate for Earth's rotation during signal flight (the Sagnac effect).
///
/// Applies the exact orthogonal rotation `R_z(Ω_e * τ)` around the Z-axis, preserving
/// both orbital radius `||r_s||` and the `z` coordinate.
pub fn apply_sagnac_rotation(
    satellite_ecef: Vec3,
    travel_time_s: f64,
) -> Result<Vec3, CorrectionError> {
    if !satellite_ecef.is_finite() {
        return Err(CorrectionError::NonFiniteInput {
            context: "apply_sagnac_rotation",
        });
    }
    if !travel_time_s.is_finite() || travel_time_s < 0.0 {
        return Err(CorrectionError::InvalidTravelTime { travel_time_s });
    }

    let angle_rad = OMEGA_EARTH * travel_time_s;
    let (sin_a, cos_a) = angle_rad.sin_cos();

    let x_corr = cos_a * satellite_ecef.x + sin_a * satellite_ecef.y;
    let y_corr = -sin_a * satellite_ecef.x + cos_a * satellite_ecef.y;
    let rotated = Vec3::new(x_corr, y_corr, satellite_ecef.z);

    if !rotated.is_finite() {
        return Err(CorrectionError::NonFiniteInput {
            context: "apply_sagnac_rotation (overflow)",
        });
    }

    ensures!(
        rotated.z == satellite_ecef.z
            && (rotated.norm() - satellite_ecef.norm()).abs()
                <= 1e-11 * satellite_ecef.norm().max(1.0),
        "Sagnac R_z rotation must preserve Z and Euclidean norm"
    );

    Ok(rotated)
}

/// Computes the Einstein relativistic eccentricity clock correction `Δt_rel = F * e * sqrt(A) * sin(E_k)` [s]
/// per IS-GPS-200 Section 20.3.3.3.3.1.
///
/// This correction is added directly to the polynomial satellite clock bias `δt^s`.
pub fn relativistic_clock_correction(
    eccentricity: f64,
    sqrt_a: f64,
    eccentric_anomaly_rad: f64,
) -> Result<f64, CorrectionError> {
    if !eccentricity.is_finite() || !sqrt_a.is_finite() || !eccentric_anomaly_rad.is_finite() {
        return Err(CorrectionError::NonFiniteInput {
            context: "relativistic_clock_correction",
        });
    }
    if !(0.0..1.0).contains(&eccentricity) {
        return Err(CorrectionError::InvalidOrbitalParameter {
            reason: "eccentricity e must lie in [0, 1)",
        });
    }
    if sqrt_a <= 0.0 {
        return Err(CorrectionError::InvalidOrbitalParameter {
            reason: "sqrt_a must be strictly positive",
        });
    }

    let mut dt_rel = RELATIVITY_F * eccentricity * sqrt_a * eccentric_anomaly_rad.sin();
    if dt_rel == 0.0 {
        dt_rel = 0.0;
    }
    if !dt_rel.is_finite() {
        return Err(CorrectionError::NonFiniteInput {
            context: "relativistic_clock_correction",
        });
    }

    Ok(dt_rel)
}

/// Computes the first-order Ionosphere-Free (IF) pseudorange combination from GPS L1 and L2 [m].
///
/// Uses the cancellation-free difference form:
/// `P_IF = P_1 + (f_2^2 / (f_1^2 - f_2^2)) * (P_1 - P_2)`
/// which is algebraically identical to `(f_1^2 P_1 - f_2^2 P_2) / (f_1^2 - f_2^2)` while
/// avoiding catastrophic subtraction of two ~22,000 km pseudoranges.
pub fn ionosphere_free_pseudorange(
    pseudorange_l1_m: f64,
    pseudorange_l2_m: f64,
) -> Result<f64, CorrectionError> {
    if !pseudorange_l1_m.is_finite() || pseudorange_l1_m <= 0.0 {
        return Err(CorrectionError::InvalidPseudorange {
            context: "ionosphere_free_pseudorange (L1)",
            value_m: pseudorange_l1_m,
        });
    }
    if !pseudorange_l2_m.is_finite() || pseudorange_l2_m <= 0.0 {
        return Err(CorrectionError::InvalidPseudorange {
            context: "ionosphere_free_pseudorange (L2)",
            value_m: pseudorange_l2_m,
        });
    }

    let f1_sq = GPS_L1_FREQ_HZ * GPS_L1_FREQ_HZ;
    let f2_sq = GPS_L2_FREQ_HZ * GPS_L2_FREQ_HZ;
    let coeff = f2_sq / (f1_sq - f2_sq);

    let p_if = pseudorange_l1_m + coeff * (pseudorange_l1_m - pseudorange_l2_m);
    if !p_if.is_finite() || p_if <= 0.0 {
        return Err(CorrectionError::NonPositiveIonosphereFreeResult { p_if_m: p_if });
    }

    ensures!(
        p_if.is_finite() && p_if > 0.0,
        "ionosphere_free_pseudorange must be finite and strictly positive"
    );

    Ok(p_if)
}
