//! Saastamoinen tropospheric delay model, Black-Eisner mapping, and elevation WLS weights.

use std::error::Error;
use std::f64::consts::FRAC_PI_2;
use std::fmt;

use crate::constants::{CN0_MAX_DBHZ, CN0_MIN_DBHZ, CN0_SIGMA_A_M2, CN0_SIGMA_B_M2};
use crate::types::Geodetic;

/// Sea-level standard atmospheric pressure [hPa].
const ISA_PRESSURE_HPA: f64 = 1013.25;
/// Sea-level standard temperature (15.0 °C) [K].
const ISA_TEMP_K: f64 = 288.15;
/// Standard tropospheric temperature lapse rate [K/m].
const ISA_LAPSE_RATE_K_PER_M: f64 = 0.0065;
/// Barometric pressure scale factor [1/m].
const ISA_PRESSURE_SCALE_PER_M: f64 = 2.2557e-5;
/// Barometric pressure exponent (dimensionless).
const ISA_PRESSURE_EXPONENT: f64 = 5.2568;
/// Default relative humidity (50%).
const DEFAULT_RELATIVE_HUMIDITY: f64 = 0.50;

/// Lower height bound [m] covering all terrestrial depressions (Dead Sea ≈ -430 m)
/// and open-pit mines while rejecting unphysical Earth-interior coordinates.
pub const MIN_TROPO_HEIGHT_M: f64 = -1_500.0;

/// Minimum strictly positive WLS weight floor (corresponds to ~0.57° elevation),
/// preventing zero weights from degrading normal matrix `H^T W H` conditioning.
pub const MIN_ELEVATION_WEIGHT: f64 = 1e-4;

/// Error returned when tropospheric delay or elevation weight receives invalid input.
#[derive(Debug, Clone, PartialEq)]
pub enum TroposphereError {
    NonFiniteInput { context: &'static str },
    LatitudeOutOfRange { lat_deg: f64 },
    HeightOutOfRange { height_m: f64 },
    ElevationOutOfRange { elevation_deg: f64 },
    Cn0OutOfRange { cn0_dbhz: f64 },
}

impl fmt::Display for TroposphereError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NonFiniteInput { context } => {
                write!(f, "[troposphere::{context}] non-finite input (NaN/inf)")
            }
            Self::LatitudeOutOfRange { lat_deg } => {
                write!(
                    f,
                    "[troposphere::saastamoinen_delay] latitude out of [-90°, 90°]: {lat_deg}°"
                )
            }
            Self::HeightOutOfRange { height_m } => {
                write!(
                    f,
                    "[troposphere::saastamoinen_delay] receiver height {height_m} m below supported minimum ({MIN_TROPO_HEIGHT_M} m)"
                )
            }
            Self::ElevationOutOfRange { elevation_deg } => {
                write!(
                    f,
                    "[troposphere] satellite elevation out of [0°, 90°]: {elevation_deg}°"
                )
            }
            Self::Cn0OutOfRange { cn0_dbhz } => {
                write!(
                    f,
                    "[troposphere] C/N0 out of [{CN0_MIN_DBHZ}, {CN0_MAX_DBHZ}] dB-Hz: {cn0_dbhz}"
                )
            }
        }
    }
}

impl Error for TroposphereError {}

/// Computes slant tropospheric delay [m] using the Saastamoinen (1972) zenith model
/// paired with the Black-Eisner elevation mapping function.
///
/// - Smoothly returns `0.0 m` above the ISA pressure cutoff (~44,332 m).
/// - Guards the water-vapor saturation exponential below `T = 100 K` (where vapor pressure
///   is `< 1e-20 hPa`) to eliminate the mathematical pole at `T = 38.45 K`.
/// - Uses Black-Eisner mapping `1.001 / sqrt(0.002001 + sin^2(el))` so the delay remains
///   finite and physically bounded even at `el = 0°`.
pub fn saastamoinen_delay(
    receiver_geo: Geodetic,
    elevation_rad: f64,
) -> Result<f64, TroposphereError> {
    if !receiver_geo.lat_rad.is_finite()
        || !receiver_geo.height_m.is_finite()
        || !elevation_rad.is_finite()
    {
        return Err(TroposphereError::NonFiniteInput {
            context: "saastamoinen_delay",
        });
    }

    if receiver_geo.lat_rad.abs() > FRAC_PI_2 + 1e-12 {
        return Err(TroposphereError::LatitudeOutOfRange {
            lat_deg: receiver_geo.lat_deg(),
        });
    }

    if receiver_geo.height_m < MIN_TROPO_HEIGHT_M {
        return Err(TroposphereError::HeightOutOfRange {
            height_m: receiver_geo.height_m,
        });
    }

    if elevation_rad < 0.0 || elevation_rad > FRAC_PI_2 + 1e-12 {
        return Err(TroposphereError::ElevationOutOfRange {
            elevation_deg: elevation_rad.to_degrees(),
        });
    }

    // Above the ISA barometric pressure domain boundary (~44,332 m), pressure -> 0 continuously.
    let pressure_base = 1.0 - ISA_PRESSURE_SCALE_PER_M * receiver_geo.height_m;
    if pressure_base <= 0.0 {
        return Ok(0.0);
    }

    let pressure_hpa = ISA_PRESSURE_HPA * pressure_base.powf(ISA_PRESSURE_EXPONENT);
    let temperature_k = ISA_TEMP_K - ISA_LAPSE_RATE_K_PER_M * receiver_geo.height_m;

    // Below 100 K (~29 km), water vapor pressure is < 1e-20 hPa; clamping to 0 avoids the pole at T = 38.45 K.
    let wet_term = if temperature_k > 100.0 {
        let water_vapor_hpa = DEFAULT_RELATIVE_HUMIDITY
            * 6.108
            * ((17.15 * temperature_k - 4684.0) / (temperature_k - 38.45)).exp();
        (1255.0 / temperature_k + 0.05) * water_vapor_hpa
    } else {
        0.0
    };

    let lat = receiver_geo.lat_rad.clamp(-FRAC_PI_2, FRAC_PI_2);
    let height_km = receiver_geo.height_m / 1000.0;
    let gravity_factor = 1.0 - 0.00266 * (2.0 * lat).cos() - 0.00028 * height_km;

    // Zenith Total Delay (ZTD) [m].
    let ztd_m = (0.002277 / gravity_factor) * (pressure_hpa + wet_term);

    // Black-Eisner mapping function from zenith to slant path.
    let sin_el = elevation_rad.clamp(0.0, FRAC_PI_2).sin();
    let mapping = 1.001 / (0.002001 + sin_el * sin_el).sqrt();

    let delay_m = ztd_m * mapping;
    if !delay_m.is_finite() || delay_m < 0.0 {
        return Err(TroposphereError::NonFiniteInput {
            context: "saastamoinen_delay (output)",
        });
    }

    ensures!(
        delay_m.is_finite() && delay_m >= 0.0,
        "saastamoinen_delay must be finite and non-negative: {delay_m}"
    );

    Ok(delay_m)
}

/// Computes the elevation-dependent WLS weight `w(el) = max(sin^2(el), MIN_ELEVATION_WEIGHT)`.
///
/// Higher-elevation satellites receive weights approaching `1.0`, while low-horizon
/// satellites (higher atmospheric noise and multipath) are strongly downweighted without
/// ever introducing exact zeros into `H^T W H`.
pub fn elevation_weight(elevation_rad: f64) -> Result<f64, TroposphereError> {
    if !elevation_rad.is_finite() {
        return Err(TroposphereError::NonFiniteInput {
            context: "elevation_weight",
        });
    }
    if elevation_rad < 0.0 || elevation_rad > FRAC_PI_2 + 1e-12 {
        return Err(TroposphereError::ElevationOutOfRange {
            elevation_deg: elevation_rad.to_degrees(),
        });
    }

    let sin_el = elevation_rad.clamp(0.0, FRAC_PI_2).sin();
    let weight = (sin_el * sin_el).max(MIN_ELEVATION_WEIGHT);
    ensures!(
        weight.is_finite() && (MIN_ELEVATION_WEIGHT..=1.0).contains(&weight),
        "elevation_weight out of bounds: {weight}"
    );
    Ok(weight)
}

/// Computes pseudorange variance [m^2] from carrier-to-noise density using the
/// SIGMA-epsilon model `a + b * 10^(-cn0 / 10)`.
pub fn cn0_variance_m2(cn0_dbhz: f64) -> Result<f64, TroposphereError> {
    if !cn0_dbhz.is_finite() {
        return Err(TroposphereError::NonFiniteInput {
            context: "cn0_variance_m2",
        });
    }
    if !(CN0_MIN_DBHZ..=CN0_MAX_DBHZ).contains(&cn0_dbhz) {
        return Err(TroposphereError::Cn0OutOfRange { cn0_dbhz });
    }

    let variance_m2 = CN0_SIGMA_A_M2 + CN0_SIGMA_B_M2 * 10.0_f64.powf(-cn0_dbhz / 10.0);
    ensures!(
        variance_m2.is_finite() && variance_m2 > CN0_SIGMA_A_M2,
        "cn0_variance_m2 out of bounds: {variance_m2}"
    );
    Ok(variance_m2)
}

/// Computes inverse-variance WLS weight `1 / cn0_variance_m2(cn0)` [1/m^2].
pub fn cn0_weight(cn0_dbhz: f64) -> Result<f64, TroposphereError> {
    let variance_m2 = cn0_variance_m2(cn0_dbhz)?;
    let weight = 1.0 / variance_m2;
    let max_weight = 1.0 / CN0_SIGMA_A_M2;
    ensures!(
        weight.is_finite() && weight > 0.0 && weight <= max_weight,
        "cn0_weight out of bounds: {weight}"
    );
    Ok(weight)
}

/// Combines independent elevation and C/N0 variance terms [m^2].
pub fn combined_variance_m2(elevation_rad: f64, cn0_dbhz: f64) -> Result<f64, TroposphereError> {
    let el_variance_m2 = 1.0 / elevation_weight(elevation_rad)?;
    let cn0_var_m2 = cn0_variance_m2(cn0_dbhz)?;
    let total_m2 = el_variance_m2 + cn0_var_m2;
    ensures!(
        total_m2.is_finite() && total_m2 > el_variance_m2 && total_m2 > cn0_var_m2,
        "combined_variance_m2 invalid: {total_m2}"
    );
    Ok(total_m2)
}

/// Returns true when `cn0_dbhz >= mask_dbhz` after validating both bounds.
pub fn passes_cn0_mask(cn0_dbhz: f64, mask_dbhz: f64) -> Result<bool, TroposphereError> {
    if !cn0_dbhz.is_finite() || !mask_dbhz.is_finite() {
        return Err(TroposphereError::NonFiniteInput {
            context: "passes_cn0_mask",
        });
    }
    if !(CN0_MIN_DBHZ..=CN0_MAX_DBHZ).contains(&cn0_dbhz) {
        return Err(TroposphereError::Cn0OutOfRange { cn0_dbhz });
    }
    if !(CN0_MIN_DBHZ..=CN0_MAX_DBHZ).contains(&mask_dbhz) {
        return Err(TroposphereError::Cn0OutOfRange { cn0_dbhz: mask_dbhz });
    }
    Ok(cn0_dbhz >= mask_dbhz)
}
