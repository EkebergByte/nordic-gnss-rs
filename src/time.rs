//! GPS time representation `(week, tow)`, calendar conversion, and week rollover handling.
//!
//! GPS Time (GPST) is a continuous atomic time scale starting at `1980-01-06 00:00:00`
//! with **no leap seconds**. Representing time as `(week: i32, tow: f64)` keeps `tow`
//! bounded in `[0.0, 604_800.0)`, preserving sub-nanosecond (`~1e-10 s`) precision in `f64`.

use std::error::Error;
use std::fmt;

use crate::constants::{
    GPS_EPOCH_JDN, HALF_WEEK_SECONDS, SECONDS_PER_DAY, SECONDS_PER_WEEK,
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
                    "[time::GpsTime::new] GPS week i32 overflow: week={week}, week_shift={shift}"
                )
            }
        }
    }
}

impl Error for TimeError {}

/// Continuous GPS timestamp represented as `(week, tow)`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct GpsTime {
    /// Full GPS week number since 1980-01-06 (unwrapped, not modulo 1024).
    pub week: i32,
    /// Time of Week [s], normalized to `[0.0, 604_800.0)`.
    pub tow: f64,
}

impl GpsTime {
    /// Creates a normalized [`GpsTime`] with `tow` wrapped into `[0.0, 604_800.0)`.
    ///
    /// Rejects non-finite `tow` (`NaN`, `±inf`) and week integer overflows instead of
    /// silently producing corrupted timestamps or panicking.
    pub fn new(week: i32, tow: f64) -> Result<Self, TimeError> {
        if !tow.is_finite() {
            return Err(TimeError::NonFiniteSeconds {
                context: "GpsTime::new",
                value: tow,
            });
        }

        let week_shift_f = (tow / SECONDS_PER_WEEK).floor();
        if week_shift_f < (i32::MIN as f64) || week_shift_f > (i32::MAX as f64) {
            return Err(TimeError::WeekOverflow {
                week,
                shift: week_shift_f,
            });
        }

        let week_shift = week_shift_f as i32;
        let mut norm_week = week
            .checked_add(week_shift)
            .ok_or(TimeError::WeekOverflow {
                week,
                shift: week_shift_f,
            })?;
        let mut norm_tow = tow - week_shift_f * SECONDS_PER_WEEK;

        // Guard against f64 rounding landing on exact boundary (e.g. -1e-16 + 604800.0 == 604800.0).
        if norm_tow >= SECONDS_PER_WEEK {
            norm_tow -= SECONDS_PER_WEEK;
            norm_week = norm_week
                .checked_add(1)
                .ok_or(TimeError::WeekOverflow {
                    week: norm_week,
                    shift: 1.0,
                })?;
        } else if norm_tow < 0.0 {
            norm_tow += SECONDS_PER_WEEK;
            norm_week = norm_week
                .checked_sub(1)
                .ok_or(TimeError::WeekOverflow {
                    week: norm_week,
                    shift: -1.0,
                })?;
        }

        // Canonicalize -0.0 to +0.0.
        if norm_tow == 0.0 {
            norm_tow = 0.0;
        }

        Ok(Self {
            week: norm_week,
            tow: norm_tow,
        })
    }

    /// Converts a Gregorian calendar timestamp in GPST (as found in RINEX 3.04) to [`GpsTime`].
    ///
    /// Validates the date (including Gregorian leap-year rules) and time-of-day bounds:
    /// `year >= 1583`, `month` in `1..=12`, `day` in `1..=days_in_month`, `hour` in `0..=23`,
    /// `min` in `0..=59`, and finite `sec` in `[0.0, 60.0)`.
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
        let day_of_week = days_since_gps_epoch.rem_euclid(7) as f64;

        let tow = day_of_week * SECONDS_PER_DAY
            + (hour as f64) * 3600.0
            + (min as f64) * 60.0
            + sec;

        Self::new(week, tow)
    }

    /// Returns a new [`GpsTime`] shifted by `dt` seconds (positive or negative).
    pub fn add_seconds(self, dt: f64) -> Result<Self, TimeError> {
        if !dt.is_finite() {
            return Err(TimeError::NonFiniteSeconds {
                context: "GpsTime::add_seconds",
                value: dt,
            });
        }
        Self::new(self.week, self.tow + dt)
    }

    /// Exact signed difference `self - other` in seconds.
    pub fn diff_seconds(self, other: Self) -> f64 {
        let week_diff = (self.week as i64 - other.week as i64) as f64;
        week_diff * SECONDS_PER_WEEK + (self.tow - other.tow)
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
