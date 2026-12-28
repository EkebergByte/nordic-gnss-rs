//! GPS time representation `(week, tow_seconds, tow_subsecond)`, calendar conversion,
//! and week rollover handling.
//!
//! GPS Time (GPST) is a continuous atomic time scale starting at `1980-01-06 00:00:00`
//! with **no leap seconds**. Splitting Time of Week into exact whole seconds
//! (`tow_seconds: u32` in `0..604_800`) and a fractional part (`tow_subsecond: f64` in `[0.0, 1.0)`)
//! preserves full 53-bit `f64` mantissa precision (`~1.1e-16 s`, sub-femtosecond) even
//! at the end of a GPS week (`604_799.999... s`), eliminating floating-point cancellation
//! across week rollovers and preparing the engine for future centimeter/millimeter RTK.

use std::error::Error;
use std::fmt;

use crate::constants::{
    GPS_EPOCH_JDN, HALF_WEEK_SECONDS, SECONDS_PER_DAY_I64, SECONDS_PER_WEEK, SECONDS_PER_WEEK_I64,
};

/// Error returned when a GPS time operation receives invalid or out-of-range input.
#[derive(Debug, Clone, PartialEq)]
pub enum TimeError {
    InvalidDate { year: i32, month: u32, day: u32 },
    InvalidTime { hour: u32, min: u32, sec: f64 },
    NonFiniteSeconds { context: &'static str, value: f64 },
    WeekOverflow { week: i32, shift: f64 },
}

impl fmt::Display for TimeError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidDate { year, month, day } => {
                write!(
                    f,
                    "[time::from_calendar] invalid Gregorian date: {year:04}-{month:02}-{day:02}"
                )
            }
            Self::InvalidTime { hour, min, sec } => {
                write!(
                    f,
                    "[time::from_calendar] invalid time of day: {hour:02}:{min:02}:{sec}"
                )
            }
            Self::NonFiniteSeconds { context, value } => {
                write!(f, "[time::{context}] non-finite seconds value: {value}")
            }
            Self::WeekOverflow { week, shift } => {
                write!(
                    f,
                    "[time::GpsTime] GPS week/seconds integer overflow: week={week}, shift={shift}"
                )
            }
        }
    }
}

impl Error for TimeError {}

/// Continuous high-precision GPS timestamp represented as `(week, tow_seconds, tow_subsecond)`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct GpsTime {
    /// Full GPS week number since 1980-01-06 (unwrapped, not modulo 1024).
    pub week: i32,
    /// Whole seconds of the GPS week, normalized to `0..604_800`.
    pub tow_seconds: u32,
    /// Fractional part of the second [s], normalized to `[0.0, 1.0)`.
    pub tow_subsecond: f64,
}

impl GpsTime {
    /// Creates a normalized [`GpsTime`] from exact integer seconds and a fractional part.
    ///
    /// Handles arbitrary positive or negative `tow_seconds` and `tow_subsecond` values
    /// (including week rollovers and `f64` boundary rounding) without losing subsecond precision.
    pub fn from_parts(week: i32, tow_seconds: i64, tow_subsecond: f64) -> Result<Self, TimeError> {
        if !tow_subsecond.is_finite() {
            return Err(TimeError::NonFiniteSeconds {
                context: "GpsTime::from_parts",
                value: tow_subsecond,
            });
        }

        let extra_whole_f = tow_subsecond.floor();
        // Bound check before casting f64 -> i64 (avoid saturating cast UB-like logic errors).
        const MAX_SAFE_I64_F: f64 = 9.0e18;
        if extra_whole_f.abs() > MAX_SAFE_I64_F {
            return Err(TimeError::WeekOverflow {
                week,
                shift: extra_whole_f / SECONDS_PER_WEEK,
            });
        }

        let extra_whole = extra_whole_f as i64;
        let mut frac = tow_subsecond - extra_whole_f;
        let mut total_sec = tow_seconds
            .checked_add(extra_whole)
            .ok_or(TimeError::WeekOverflow {
                week,
                shift: extra_whole_f / SECONDS_PER_WEEK,
            })?;

        // Guard against f64 rounding landing on exact 1.0 (e.g. -1e-17 + 1.0 == 1.0).
        if frac >= 1.0 {
            frac -= 1.0;
            total_sec = total_sec
                .checked_add(1)
                .ok_or(TimeError::WeekOverflow { week, shift: 1.0 })?;
        } else if frac < 0.0 {
            frac += 1.0;
            total_sec = total_sec
                .checked_sub(1)
                .ok_or(TimeError::WeekOverflow { week, shift: -1.0 })?;
        }

        // Canonicalize -0.0 to +0.0.
        if frac == 0.0 {
            frac = 0.0;
        }

        // Exact Euclidean division handles negative total_sec across week boundaries cleanly.
        let week_shift = total_sec.div_euclid(SECONDS_PER_WEEK_I64);
        let norm_tow_seconds = total_sec.rem_euclid(SECONDS_PER_WEEK_I64) as u32;

        let norm_week_i64 = (week as i64)
            .checked_add(week_shift)
            .ok_or(TimeError::WeekOverflow {
                week,
                shift: week_shift as f64,
            })?;
        let norm_week = i32::try_from(norm_week_i64).map_err(|_| TimeError::WeekOverflow {
            week,
            shift: week_shift as f64,
        })?;

        ensures!(
            norm_tow_seconds < SECONDS_PER_WEEK_I64 as u32
                && (0.0..1.0).contains(&frac)
                && !frac.is_sign_negative(),
            "GpsTime canonical invariant violated: tow_seconds={norm_tow_seconds}, frac={frac}"
        );

        Ok(Self {
            week: norm_week,
            tow_seconds: norm_tow_seconds,
            tow_subsecond: frac,
        })
    }

    /// Creates a normalized [`GpsTime`] from `(week, tow)` where `tow` is given as a single `f64` [s].
    pub fn new(week: i32, tow: f64) -> Result<Self, TimeError> {
        if !tow.is_finite() {
            return Err(TimeError::NonFiniteSeconds {
                context: "GpsTime::new",
                value: tow,
            });
        }

        const MAX_SAFE_I64_F: f64 = 9.0e18;
        let whole_f = tow.floor();
        if whole_f.abs() > MAX_SAFE_I64_F {
            return Err(TimeError::WeekOverflow {
                week,
                shift: whole_f / SECONDS_PER_WEEK,
            });
        }

        let whole = whole_f as i64;
        let frac = tow - whole_f;
        Self::from_parts(week, whole, frac)
    }

    /// Returns total Time of Week [s] as a single `f64` (convenience accessor for formulas like `Ω_k`).
    pub fn tow(self) -> f64 {
        self.tow_seconds as f64 + self.tow_subsecond
    }

    /// Converts a Gregorian calendar timestamp in GPST (as found in RINEX 3.04) to [`GpsTime`].
    ///
    /// Computes whole seconds purely in `i64` so subsecond digits from RINEX are never rounded
    /// against large week-second magnitudes.
    pub fn from_calendar(
        year: i32,
        month: u32,
        day: u32,
        hour: u32,
        min: u32,
        sec: f64,
    ) -> Result<Self, TimeError> {
        let max_day = days_in_month(year, month).ok_or(TimeError::InvalidDate {
            year,
            month,
            day,
        })?;
        if year < 1583 || day == 0 || day > max_day {
            return Err(TimeError::InvalidDate { year, month, day });
        }

        if hour > 23 || min > 59 || !sec.is_finite() || !(0.0..60.0).contains(&sec) {
            return Err(TimeError::InvalidTime { hour, min, sec });
        }

        let jdn = gregorian_to_jdn(year, month, day);
        let days_since_gps_epoch = jdn - GPS_EPOCH_JDN;

        // Euclidean division guarantees day_of_week in 0..=6 even for dates before 1980.
        let week_i64 = days_since_gps_epoch.div_euclid(7);
        let week = i32::try_from(week_i64).map_err(|_| TimeError::WeekOverflow {
            week: 0,
            shift: week_i64 as f64,
        })?;
        let day_of_week = days_since_gps_epoch.rem_euclid(7);

        let sec_whole = sec.floor() as i64;
        let sec_frac = sec - (sec_whole as f64);

        let tow_seconds = day_of_week * SECONDS_PER_DAY_I64
            + (hour as i64) * 3600
            + (min as i64) * 60
            + sec_whole;

        Self::from_parts(week, tow_seconds, sec_frac)
    }

    /// Returns a new [`GpsTime`] shifted by `dt` seconds (positive or negative)
    /// while preserving full subsecond precision across week boundaries.
    pub fn add_seconds(self, dt: f64) -> Result<Self, TimeError> {
        if !dt.is_finite() {
            return Err(TimeError::NonFiniteSeconds {
                context: "GpsTime::add_seconds",
                value: dt,
            });
        }

        const MAX_SAFE_I64_F: f64 = 9.0e18;
        let dt_whole_f = dt.floor();
        if dt_whole_f.abs() > MAX_SAFE_I64_F {
            return Err(TimeError::WeekOverflow {
                week: self.week,
                shift: dt_whole_f / SECONDS_PER_WEEK,
            });
        }

        let dt_whole = dt_whole_f as i64;
        let dt_frac = dt - dt_whole_f;

        let new_whole = (self.tow_seconds as i64)
            .checked_add(dt_whole)
            .ok_or(TimeError::WeekOverflow {
                week: self.week,
                shift: dt_whole_f / SECONDS_PER_WEEK,
            })?;

        Self::from_parts(self.week, new_whole, self.tow_subsecond + dt_frac)
    }

    /// Exact signed difference `self - other` in seconds.
    ///
    /// Computes week and whole-second differences in exact `i64` first, then adds the
    /// subsecond difference, preserving picosecond/femtosecond accuracy for nearby epochs.
    pub fn diff_seconds(self, other: Self) -> f64 {
        let week_diff = self.week as i64 - other.week as i64;
        let sec_diff = self.tow_seconds as i64 - other.tow_seconds as i64;
        let whole_diff = week_diff * SECONDS_PER_WEEK_I64 + sec_diff;
        (whole_diff as f64) + (self.tow_subsecond - other.tow_subsecond)
    }
}

/// Wraps a time difference `dt` [s] into `[-302_400.0, 302_400.0]` (half a GPS week) in `O(1)` time.
///
/// Required by IS-GPS-200 when computing `t_k = t - t_oe` across a GPS week rollover.
/// Returns `Err` if `dt` is non-finite (`NaN`, `±inf`).
pub fn wrap_week_diff(dt: f64) -> Result<f64, TimeError> {
    if !dt.is_finite() {
        return Err(TimeError::NonFiniteSeconds {
            context: "wrap_week_diff",
            value: dt,
        });
    }

    if (-HALF_WEEK_SECONDS..=HALF_WEEK_SECONDS).contains(&dt) {
        return Ok(if dt == 0.0 { 0.0 } else { dt });
    }

    let weeks = ((dt + HALF_WEEK_SECONDS) / SECONDS_PER_WEEK).floor();
    let mut wrapped = dt - weeks * SECONDS_PER_WEEK;

    if wrapped > HALF_WEEK_SECONDS {
        wrapped -= SECONDS_PER_WEEK;
    } else if wrapped < -HALF_WEEK_SECONDS {
        wrapped += SECONDS_PER_WEEK;
    }

    if wrapped == 0.0 {
        wrapped = 0.0;
    }

    ensures!(
        (-HALF_WEEK_SECONDS..=HALF_WEEK_SECONDS).contains(&wrapped)
            && (wrapped != 0.0 || !wrapped.is_sign_negative()),
        "wrap_week_diff out of [-302400, 302400]: {wrapped}"
    );

    Ok(wrapped)
}

/// Returns `true` if `year` is a Gregorian leap year.
fn is_leap_year(year: i32) -> bool {
    (year % 4 == 0 && year % 100 != 0) || (year % 400 == 0)
}

/// Returns the number of days in `(year, month)` for the Gregorian calendar.
fn days_in_month(year: i32, month: u32) -> Option<u32> {
    match month {
        1 | 3 | 5 | 7 | 8 | 10 | 12 => Some(31),
        4 | 6 | 9 | 11 => Some(30),
        2 => Some(if is_leap_year(year) { 29 } else { 28 }),
        _ => None,
    }
}

/// Exact integer Julian Day Number (at noon) for a valid Gregorian date
/// using the Fliegel & Van Flandern algorithm.
fn gregorian_to_jdn(year: i32, month: u32, day: u32) -> i64 {
    let m_i64 = month as i64;
    let d_i64 = day as i64;
    let a = (14 - m_i64) / 12;
    let y = year as i64 + 4800 - a;
    let m = m_i64 + 12 * a - 3;

    d_i64 + (153 * m + 2) / 5 + 365 * y + y / 4 - y / 100 + y / 400 - 32_045
}
