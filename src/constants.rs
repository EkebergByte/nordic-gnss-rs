//! Physical, orbital, geodetic, and solver constants (WGS84 and IS-GPS-200).

// ---------------------------------------------------------------------------
// Fundamental physical & GPS time constants
// ---------------------------------------------------------------------------

/// Speed of light in vacuum [m/s] (exact SI / IS-GPS-200 definition).
pub const SPEED_OF_LIGHT: f64 = 299_792_458.0;

/// Number of seconds in one solar day [s].
pub const SECONDS_PER_DAY: f64 = 86_400.0;

/// Exact integer number of seconds in one solar day [s].
pub const SECONDS_PER_DAY_I64: i64 = 86_400;

/// Number of seconds in one GPS week (7 * 86,400) [s].
pub const SECONDS_PER_WEEK: f64 = 604_800.0;

/// Exact integer number of seconds in one GPS week (7 * 86,400) [s].
pub const SECONDS_PER_WEEK_I64: i64 = 604_800;

/// Half of a GPS week [s], used to wrap time differences into [-302400, 302400].
pub const HALF_WEEK_SECONDS: f64 = 302_400.0;

/// Julian Day Number of the GPS epoch (1980-01-06 00:00:00 GPST).
pub const GPS_EPOCH_JDN: i64 = 2_444_245;

// ---------------------------------------------------------------------------
// GPS broadcast ephemeris orbital constants (IS-GPS-200, Table 20-IV)
// ---------------------------------------------------------------------------

/// Earth's gravitational parameter GM for GPS broadcast ephemerides [m^3 / s^2].
///
/// Note: IS-GPS-200 mandates `3.986005e14` (whereas Galileo uses `3.986004418e14`).
/// Naming this `MU_GPS` avoids accidentally mixing constellation constants later.
pub const MU_GPS: f64 = 3.986_005e14;

/// Earth's rotation rate [rad/s] (WGS84 / IS-GPS-200).
pub const OMEGA_EARTH: f64 = 7.292_115_146_7e-5;

/// GPS L1 carrier frequency (154 * 10.23 MHz) [Hz].
pub const GPS_L1_FREQ_HZ: f64 = 1_575.42e6;

/// GPS L2 carrier frequency (120 * 10.23 MHz) [Hz].
pub const GPS_L2_FREQ_HZ: f64 = 1_227.60e6;

/// GPS L1 carrier wavelength `c / f_1` [m] (~0.1903 m), used to convert Doppler [Hz] to range-rate [m/s].
pub const GPS_L1_WAVELENGTH_M: f64 = SPEED_OF_LIGHT / GPS_L1_FREQ_HZ;

/// GPS L2 carrier wavelength `c / f_2` [m] (~0.2442 m).
pub const GPS_L2_WAVELENGTH_M: f64 = SPEED_OF_LIGHT / GPS_L2_FREQ_HZ;

/// Einstein relativistic eccentricity clock constant `F = -2 * sqrt(MU_GPS) / c^2` [s / m^(1/2)]
/// (IS-GPS-200, Section 20.3.3.3.3.1).
pub const RELATIVITY_F: f64 = -4.442_807_633e-10;

// ---------------------------------------------------------------------------
// WGS84 reference ellipsoid parameters
// ---------------------------------------------------------------------------

/// Semi-major axis (equatorial radius) of the WGS84 ellipsoid [m].
pub const WGS84_A: f64 = 6_378_137.0;

/// Flattening of the WGS84 ellipsoid (dimensionless): f = 1 / 298.257223563.
pub const WGS84_F: f64 = 1.0 / 298.257_223_563;

/// Semi-minor axis (polar radius) of the WGS84 ellipsoid [m]: b = a * (1 - f).
pub const WGS84_B: f64 = WGS84_A * (1.0 - WGS84_F);

/// First eccentricity squared (dimensionless): e^2 = 2f - f^2.
pub const WGS84_E2: f64 = WGS84_F * (2.0 - WGS84_F);

// ---------------------------------------------------------------------------
// Numerical tolerances and solver limits
// ---------------------------------------------------------------------------

/// Convergence threshold for Newton-Raphson solution of Kepler's equation [rad].
pub const KEPLER_TOLERANCE_RAD: f64 = 1e-12;

/// Maximum iterations for Kepler's equation solver.
pub const KEPLER_MAX_ITER: usize = 15;

/// Convergence threshold for iterative ECEF -> WGS84 latitude computation [rad].
pub const GEODETIC_TOLERANCE_RAD: f64 = 1e-12;

/// Maximum iterations for iterative ECEF -> WGS84 conversion.
pub const GEODETIC_MAX_ITER: usize = 15;

/// Convergence threshold for Gauss-Newton SPP position/clock update norm [m].
pub const SPP_CONVERGENCE_M: f64 = 1e-4;

/// Maximum Gauss-Newton iterations per epoch.
pub const SPP_MAX_ITER: usize = 20;

/// Minimum number of satellites required to solve 4 unknowns (x, y, z, c*dt_r).
pub const MIN_SATELLITES_SPP: usize = 4;

/// Maximum validity age of a GPS broadcast ephemeris from its t_oe [s] (2 hours).
pub const MAX_EPHEMERIS_AGE_S: f64 = 7_200.0;

/// Default elevation mask angle [deg] to reject low-horizon satellites.
pub const DEFAULT_ELEVATION_MASK_DEG: f64 = 10.0;

/// Minimum ECEF radius [m] at which a receiver estimate is safely outside Earth's center.
pub const SURFACE_RADIUS_THRESHOLD_M: f64 = 1_000_000.0;

/// Maximum acceptable geometric PDOP before rejecting an epoch as ill-conditioned.
pub const MAX_ACCEPTABLE_PDOP: f64 = 1_000.0;

// ---------------------------------------------------------------------------
// C/N0 SIGMA-epsilon weighting and mask constants
// ---------------------------------------------------------------------------

/// Constant zenith code variance floor `a` in SIGMA-epsilon model [m^2].
pub const CN0_SIGMA_A_M2: f64 = 0.25;

/// Signal-dependent scale factor `b` in SIGMA-epsilon model `a + b * 10^(-cn0/10)` [m^2].
pub const CN0_SIGMA_B_M2: f64 = 10_000.0;

/// Lower valid bound for carrier-to-noise density ratio [dB-Hz].
pub const CN0_MIN_DBHZ: f64 = 0.0;

/// Upper valid bound for carrier-to-noise density ratio [dB-Hz].
pub const CN0_MAX_DBHZ: f64 = 65.0;

/// Default minimum C/N0 mask for dynamic/noisy receivers [dB-Hz].
pub const DEFAULT_CN0_MASK_DBHZ: f64 = 20.0;
