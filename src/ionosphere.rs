//! Klobuchar single-frequency GPS L1 ionospheric delay model per IS-GPS-200 Section 20.3.3.5.2.5.

use std::error::Error;
use std::f64::consts::{FRAC_PI_2, PI, TAU};
use std::fmt;

use crate::constants::{SECONDS_PER_DAY, SPEED_OF_LIGHT};
use crate::types::{AzEl, Geodetic};

/// Nighttime vertical ionospheric delay floor [s].
const NIGHT_DELAY_S: f64 = 5.0e-9;
/// Minimum allowed ionospheric cosine period [s].
const MIN_PERIOD_S: f64 = 72_000.0;
/// Local solar time of peak ionospheric delay, 14:00 [s].
const PEAK_LOCAL_TIME_S: f64 = 50_400.0;
/// Phase threshold separating daytime polynomial from nighttime floor [rad].
const PHASE_LIMIT_RAD: f64 = 1.57;
/// Maximum absolute sub-ionospheric latitude [semi-circles].
const MAX_SUB_IONO_LAT_SC: f64 = 0.416;
/// Geomagnetic pole longitude offset [semi-circles].
const GEOMAG_LON_OFFSET_SC: f64 = 1.617;

/// Broadcast Klobuchar ionospheric parameters from GPS navigation headers.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct KlobucharParams {
    /// Amplitude coefficients alpha_0..alpha_3 in seconds per semi-circle power.
    pub alpha: [f64; 4],
    /// Period coefficients beta_0..beta_3 in seconds per semi-circle power.
    pub beta: [f64; 4],
}

impl KlobucharParams {
    /// Creates validated Klobuchar parameters rejecting non-finite entries.
    pub fn new(alpha: [f64; 4], beta: [f64; 4]) -> Result<Self, IonosphereError> {
        let params = Self { alpha, beta };
        params.validate()?;
        Ok(params)
    }

    /// Checks that all alpha and beta coefficients are finite.
    pub fn validate(&self) -> Result<(), IonosphereError> {
        if self.alpha.iter().any(|v| !v.is_finite()) || self.beta.iter().any(|v| !v.is_finite()) {
            return Err(IonosphereError::InvalidParameters);
        }
        Ok(())
    }
}

/// Error returned when Klobuchar ionospheric delay receives invalid input.
#[derive(Debug, Clone, PartialEq)]
pub enum IonosphereError {
    NonFiniteInput { context: &'static str },
    InvalidParameters,
    LatitudeOutOfRange { lat_deg: f64 },
    ElevationOutOfRange { elevation_deg: f64 },
}

impl fmt::Display for IonosphereError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NonFiniteInput { context } => {
                write!(f, "[ionosphere::{context}] non-finite input")
            }
            Self::InvalidParameters => {
                write!(f, "[ionosphere] Klobuchar alpha/beta coefficients must be finite")
            }
            Self::LatitudeOutOfRange { lat_deg } => {
                write!(
                    f,
                    "[ionosphere::klobuchar_delay_l1_m] latitude out of [-90 deg, 90 deg]: {lat_deg}"
                )
            }
            Self::ElevationOutOfRange { elevation_deg } => {
                write!(
                    f,
                    "[ionosphere::klobuchar_delay_l1_m] elevation out of [0 deg, 90 deg]: {elevation_deg}"
                )
            }
        }
    }
}

impl Error for IonosphereError {}

/// Computes slant GPS L1 ionospheric group delay [m] using the broadcast Klobuchar model.
pub fn klobuchar_delay_l1_m(
    receiver_geo: Geodetic,
    look: AzEl,
    gps_tow_s: f64,
    params: &KlobucharParams,
) -> Result<f64, IonosphereError> {
    params.validate()?;

    if !receiver_geo.lat_rad.is_finite()
        || !receiver_geo.lon_rad.is_finite()
        || !look.az_rad.is_finite()
        || !look.el_rad.is_finite()
        || !gps_tow_s.is_finite()
    {
        return Err(IonosphereError::NonFiniteInput {
            context: "klobuchar_delay_l1_m",
        });
    }

    if receiver_geo.lat_rad.abs() > FRAC_PI_2 + 1e-12 {
        return Err(IonosphereError::LatitudeOutOfRange {
            lat_deg: receiver_geo.lat_deg(),
        });
    }

    if look.el_rad < 0.0 || look.el_rad > FRAC_PI_2 + 1e-12 {
        return Err(IonosphereError::ElevationOutOfRange {
            elevation_deg: look.el_deg(),
        });
    }

    let lat_sc = receiver_geo.lat_rad.clamp(-FRAC_PI_2, FRAC_PI_2) / PI;
    let lon_sc = receiver_geo.lon_rad / PI;
    let el_sc = look.el_rad.clamp(0.0, FRAC_PI_2) / PI;

    // Earth-centered angle psi and sub-ionospheric pierce point in semi-circles.
    let psi_sc = 0.0137 / (el_sc + 0.11) - 0.022;
    let phi_i_sc = (lat_sc + psi_sc * look.az_rad.cos()).clamp(-MAX_SUB_IONO_LAT_SC, MAX_SUB_IONO_LAT_SC);
    let cos_phi_i = (phi_i_sc * PI).cos();
    let lambda_i_sc = lon_sc + (psi_sc * look.az_rad.sin()) / cos_phi_i;

    // Geomagnetic latitude at the ionospheric pierce point in semi-circles.
    let phi_m_sc = phi_i_sc + 0.064 * ((lambda_i_sc - GEOMAG_LON_OFFSET_SC) * PI).cos();

    // Local solar time wrapped into [0, 86400) s.
    let local_time_s = (43_200.0 * lambda_i_sc + gps_tow_s).rem_euclid(SECONDS_PER_DAY);

    let a = params.alpha;
    let b = params.beta;
    let amp_s = (a[0] + phi_m_sc * (a[1] + phi_m_sc * (a[2] + phi_m_sc * a[3]))).max(0.0);
    let per_s = (b[0] + phi_m_sc * (b[1] + phi_m_sc * (b[2] + phi_m_sc * b[3]))).max(MIN_PERIOD_S);

    let x_rad = TAU * (local_time_s - PEAK_LOCAL_TIME_S) / per_s;
    let one_minus_el = 0.53 - el_sc;
    let slant_factor = 1.0 + 16.0 * one_minus_el * one_minus_el * one_minus_el;

    let vertical_delay_s = if x_rad.abs() < PHASE_LIMIT_RAD {
        let x2 = x_rad * x_rad;
        let x4 = x2 * x2;
        NIGHT_DELAY_S + amp_s * (1.0 - x2 * 0.5 + x4 / 24.0)
    } else {
        NIGHT_DELAY_S
    };

    let delay_m = SPEED_OF_LIGHT * slant_factor * vertical_delay_s;
    if !delay_m.is_finite() || delay_m < 0.0 {
        return Err(IonosphereError::NonFiniteInput {
            context: "klobuchar_delay_l1_m (output)",
        });
    }

    ensures!(
        delay_m.is_finite() && delay_m >= 0.0,
        "klobuchar_delay_l1_m must be finite and non-negative: {delay_m}"
    );

    Ok(delay_m)
}
