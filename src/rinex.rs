//! RINEX 3.x/4.x observation parser and RINEX 3.x GPS navigation parser.

use std::error::Error;
use std::fmt;
use std::fs;
use std::path::Path;

use crate::ionosphere::KlobucharParams;
use crate::orbit::GpsEphemeris;
use crate::time::{GpsTime, TimeError};
use crate::types::{Enu, Vec3};

/// Error returned while reading or parsing a RINEX 3.04 file.
#[derive(Debug)]
pub enum RinexError {
    Io(std::io::Error),
    UnsupportedVersion { version: f64 },
    UnsupportedTimeSystem { system: String },
    MissingHeaderField(&'static str),
    ParseError { line_number: usize, message: String },
    Time(TimeError),
}

impl fmt::Display for RinexError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Io(err) => write!(f, "[rinex] I/O error: {err}"),
            Self::UnsupportedVersion { version } => {
                write!(
                    f,
                    "[rinex] unsupported RINEX version {version:.2} (expected 3.x/4.x obs or 3.x nav)"
                )
            }
            Self::UnsupportedTimeSystem { system } => {
                write!(
                    f,
                    "[rinex] unsupported observation time system '{system}' in TIME OF FIRST OBS (expected GPS)"
                )
            }
            Self::MissingHeaderField(field) => {
                write!(f, "[rinex] missing required header field: {field}")
            }
            Self::ParseError {
                line_number,
                message,
            } => {
                write!(f, "[rinex] parse error at line {line_number}: {message}")
            }
            Self::Time(err) => write!(f, "[rinex] {err}"),
        }
    }
}

impl Error for RinexError {}

impl From<std::io::Error> for RinexError {
    fn from(err: std::io::Error) -> Self {
        Self::Io(err)
    }
}

impl From<TimeError> for RinexError {
    fn from(err: TimeError) -> Self {
        Self::Time(err)
    }
}

/// Single GPS satellite observation within an epoch (L1 code + optional L2, Doppler, and C/N0).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SatelliteObservation {
    /// GPS satellite PRN number (`1..=32`).
    pub prn: u8,
    /// Raw GPS L1 C/A code pseudorange (`C1C`) [m].
    pub pseudorange_c1c_m: f64,
    /// Optional raw GPS L2 code pseudorange (`C2W`, fallback `C2L`/`C2X`/`C2S`/`C2P`) [m].
    pub pseudorange_l2_m: Option<f64>,
    /// Optional GPS L1 C/A Doppler shift (`D1C`) [Hz].
    pub doppler_d1c_hz: Option<f64>,
    /// Optional GPS L1 C/A carrier-to-noise density ratio (`S1C`) [dB-Hz].
    pub snr_s1c_dbhz: Option<f64>,
}

/// Single observation epoch from a RINEX 3.04 observation file.
#[derive(Debug, Clone, PartialEq)]
pub struct ObservationEpoch {
    /// Receiver epoch timestamp in GPST.
    pub time: GpsTime,
    /// RINEX epoch flag (`0` = OK, `1` = power failure between previous and current epoch).
    pub epoch_flag: u8,
    /// GPS satellite observations recorded at this epoch.
    pub observations: Vec<SatelliteObservation>,
}

/// Parsed contents of a RINEX 3.04 observation file.
#[derive(Debug, Clone, PartialEq)]
pub struct ObservationFile {
    /// Approximate marker position from `APPROX POSITION XYZ` [m] in ECEF, if present.
    pub approx_position_ecef: Option<Vec3>,
    /// Antenna Reference Point (ARP) offset relative to the marker from
    /// `ANTENNA: DELTA H/E/N` [m] in local ENU (`H` -> Up, `E` -> East, `N` -> North), if present.
    pub antenna_delta_enu: Option<Enu>,
    /// Chronological list of parsed GPS observation epochs.
    pub epochs: Vec<ObservationEpoch>,
}

/// Parses a RINEX 3.04 observation file from disk.
pub fn parse_observation_file(path: &Path) -> Result<ObservationFile, RinexError> {
    let content = fs::read_to_string(path)?;
    parse_observation_str(&content)
}

/// Parses a RINEX 3.04 observation file from an in-memory string.
pub fn parse_observation_str(content: &str) -> Result<ObservationFile, RinexError> {
    let lines: Vec<&str> = content.lines().collect();
    let mut index = 0;

    let mut version: Option<f64> = None;
    let mut approx_position_ecef: Option<Vec3> = None;
    let mut antenna_delta_enu: Option<Enu> = None;
    let mut gps_obs_types: Vec<String> = Vec::new();
    let mut active_obs_system: Option<char> = None;
    let mut found_end_of_header = false;

    // 1. Parse header
    while index < lines.len() {
        let line = lines[index];
        let line_number = index + 1;
        index += 1;

        let label = slice_columns(line, 60, 80).trim();

        if label == "END OF HEADER" {
            found_end_of_header = true;
            break;
        }

        if label == "RINEX VERSION / TYPE" {
            let ver = parse_rinex_float(slice_columns(line, 0, 9)).ok_or_else(|| {
                RinexError::ParseError {
                    line_number,
                    message: "cannot parse RINEX version".to_string(),
                }
            })?;
            if !(3.0..5.0).contains(&ver) {
                return Err(RinexError::UnsupportedVersion { version: ver });
            }
            version = Some(ver);
            active_obs_system = None;
        } else if label == "APPROX POSITION XYZ" {
            let x = parse_rinex_float(slice_columns(line, 0, 14));
            let y = parse_rinex_float(slice_columns(line, 14, 28));
            let z = parse_rinex_float(slice_columns(line, 28, 42));
            if let (Some(x), Some(y), Some(z)) = (x, y, z) {
                approx_position_ecef = Some(Vec3::new(x, y, z));
            }
            active_obs_system = None;
        } else if label == "ANTENNA: DELTA H/E/N" {
            let up_m = parse_rinex_float(slice_columns(line, 0, 14));
            let east_m = parse_rinex_float(slice_columns(line, 14, 28));
            let north_m = parse_rinex_float(slice_columns(line, 28, 42));
            if let (Some(up_m), Some(east_m), Some(north_m)) = (up_m, east_m, north_m) {
                antenna_delta_enu = Some(Enu::new(east_m, north_m, up_m));
            }
            active_obs_system = None;
        } else if label == "TIME OF FIRST OBS" {
            let time_sys = slice_columns(line, 48, 51).trim();
            if !time_sys.is_empty() && time_sys != "GPS" {
                return Err(RinexError::UnsupportedTimeSystem {
                    system: time_sys.to_string(),
                });
            }
            active_obs_system = None;
        } else if label == "SYS / # / OBS TYPES" {
            let first_char = line.as_bytes().first().copied().map(char::from);
            match first_char {
                Some(sys) if !sys.is_ascii_whitespace() => {
                    active_obs_system = Some(sys);
                }
                _ => {}
            }

            if active_obs_system == Some('G') {
                for code in slice_columns(line, 7, 60).split_whitespace() {
                    gps_obs_types.push(code.to_string());
                }
            }
        } else {
            active_obs_system = None;
        }
    }

    if !found_end_of_header {
        return Err(RinexError::MissingHeaderField("END OF HEADER"));
    }
    if version.is_none() {
        return Err(RinexError::MissingHeaderField("RINEX VERSION / TYPE"));
    }

    let c1c_column = gps_obs_types
        .iter()
        .position(|code| code == "C1C")
        .ok_or(RinexError::MissingHeaderField("GPS C1C in SYS / # / OBS TYPES"))?;

    // Collect available GPS L2 code columns in priority order (C2W preferred for all-SV coverage).
    const L2_PRIORITY: [&str; 5] = ["C2W", "C2L", "C2X", "C2S", "C2P"];
    let l2_columns: Vec<usize> = L2_PRIORITY
        .iter()
        .filter_map(|&target| gps_obs_types.iter().position(|code| code == target))
        .collect();

    // Optional Phase 3/4 columns: GPS L1 Doppler (D1C) and signal strength (S1C).
    let d1c_column = gps_obs_types.iter().position(|code| code == "D1C");
    let s1c_column = gps_obs_types.iter().position(|code| code == "S1C");

    // 2. Parse epochs
    let mut epochs = Vec::new();

    while index < lines.len() {
        let line = lines[index];
        let line_number = index + 1;
        index += 1;

        if line.trim().is_empty() {
            continue;
        }

        if !line.starts_with('>') {
            return Err(RinexError::ParseError {
                line_number,
                message: format!("expected epoch header starting with '>', found: '{line}'"),
            });
        }

        let epoch_flag: u8 = slice_columns(line, 31, 32)
            .trim()
            .parse()
            .map_err(|_| RinexError::ParseError {
                line_number,
                message: "invalid epoch flag".to_string(),
            })?;

        let record_count: usize = slice_columns(line, 32, 35)
            .trim()
            .parse()
            .map_err(|_| RinexError::ParseError {
                line_number,
                message: "invalid satellite/event line count in epoch header".to_string(),
            })?;

        if index + record_count > lines.len() {
            return Err(RinexError::ParseError {
                line_number,
                message: format!(
                    "epoch declares {record_count} lines but file ends prematurely"
                ),
            });
        }

        // Special events (epoch_flag >= 2) have no observations; skip their payload lines safely.
        if epoch_flag > 1 {
            index += record_count;
            continue;
        }

        let year: i32 = parse_int_field(line, 2, 6, line_number, "epoch year")?;
        let month: u32 = parse_int_field(line, 7, 9, line_number, "epoch month")?;
        let day: u32 = parse_int_field(line, 10, 12, line_number, "epoch day")?;
        let hour: u32 = parse_int_field(line, 13, 15, line_number, "epoch hour")?;
        let min: u32 = parse_int_field(line, 16, 18, line_number, "epoch minute")?;
        let sec: f64 =
            parse_rinex_float(slice_columns(line, 19, 29)).ok_or_else(|| {
                RinexError::ParseError {
                    line_number,
                    message: "invalid epoch seconds".to_string(),
                }
            })?;

        let time = GpsTime::from_calendar(year, month, day, hour, min, sec)?;

        let mut observations = Vec::new();
        for offset in 0..record_count {
            let sat_line = lines[index + offset];
            let sat_line_number = index + offset + 1;

            if !sat_line.starts_with('G') {
                continue;
            }

            let prn: u8 = parse_int_field(sat_line, 1, 3, sat_line_number, "GPS PRN")?;
            if prn == 0 || prn > 32 {
                continue;
            }

            let field_start = 3 + c1c_column * 16;
            let field_end = field_start + 14;
            if let Some(pseudorange_m) =
                parse_rinex_float(slice_columns(sat_line, field_start, field_end))
            {
                if pseudorange_m.is_finite() && pseudorange_m > 0.0 {
                    // Pick first valid L2 code observation according to L2_PRIORITY.
                    let mut pseudorange_l2_m = None;
                    for &l2_col in &l2_columns {
                        let l2_start = 3 + l2_col * 16;
                        let l2_end = l2_start + 14;
                        if let Some(val) =
                            parse_rinex_float(slice_columns(sat_line, l2_start, l2_end))
                        {
                            if val.is_finite() && val > 0.0 {
                                pseudorange_l2_m = Some(val);
                                break;
                            }
                        }
                    }

                    let doppler_d1c_hz = d1c_column.and_then(|col| {
                        let start = 3 + col * 16;
                        parse_rinex_float(slice_columns(sat_line, start, start + 14))
                            .filter(|v| v.is_finite())
                    });

                    let snr_s1c_dbhz = s1c_column.and_then(|col| {
                        let start = 3 + col * 16;
                        parse_rinex_float(slice_columns(sat_line, start, start + 14))
                            .filter(|v| v.is_finite() && *v > 0.0)
                    });

                    observations.push(SatelliteObservation {
                        prn,
                        pseudorange_c1c_m: pseudorange_m,
                        pseudorange_l2_m,
                        doppler_d1c_hz,
                        snr_s1c_dbhz,
                    });
                }
            }
        }

        index += record_count;
        epochs.push(ObservationEpoch {
            time,
            epoch_flag,
            observations,
        });
    }

    Ok(ObservationFile {
        approx_position_ecef,
        antenna_delta_enu,
        epochs,
    })
}

/// Parses a RINEX 3.04 navigation file from disk and returns all GPS broadcast ephemerides.
pub fn parse_navigation_file(path: &Path) -> Result<Vec<GpsEphemeris>, RinexError> {
    let content = fs::read_to_string(path)?;
    parse_navigation_str(&content)
}

/// Parses a RINEX 3.04 navigation file from an in-memory string and returns all GPS ephemerides.
pub fn parse_navigation_str(content: &str) -> Result<Vec<GpsEphemeris>, RinexError> {
    let lines: Vec<&str> = content.lines().collect();
    let mut index = 0;

    let mut version: Option<f64> = None;
    let mut found_end_of_header = false;

    // 1. Parse header
    while index < lines.len() {
        let line = lines[index];
        let line_number = index + 1;
        index += 1;

        let label = slice_columns(line, 60, 80).trim();
        if label == "END OF HEADER" {
            found_end_of_header = true;
            break;
        }

        if label == "RINEX VERSION / TYPE" {
            let ver = parse_rinex_float(slice_columns(line, 0, 9)).ok_or_else(|| {
                RinexError::ParseError {
                    line_number,
                    message: "cannot parse RINEX navigation version".to_string(),
                }
            })?;
            if !(3.0..4.0).contains(&ver) {
                return Err(RinexError::UnsupportedVersion { version: ver });
            }
            version = Some(ver);
        }
    }

    if !found_end_of_header {
        return Err(RinexError::MissingHeaderField("END OF HEADER"));
    }
    if version.is_none() {
        return Err(RinexError::MissingHeaderField("RINEX VERSION / TYPE"));
    }

    // 2. Parse navigation records
    let mut ephemerides = Vec::new();

    while index < lines.len() {
        let header_line = lines[index];
        let line_number = index + 1;

        if header_line.trim().is_empty() {
            index += 1;
            continue;
        }

        let system = header_line
            .as_bytes()
            .first()
            .copied()
            .map(char::from)
            .ok_or_else(|| RinexError::ParseError {
                line_number,
                message: "empty navigation record header".to_string(),
            })?;

        let record_lines = match system {
            'G' | 'E' | 'C' | 'J' | 'I' => 8,
            'S' => 4,
            'R' => {
                // RINEX 3.05 adds a 5th line (BROADCAST ORBIT - 4) to GLONASS nav records.
                // Continuation lines always begin with ' ', while the next record begins with a constellation prefix.
                let has_fifth_line = lines.get(index + 4).is_some_and(|next_line| {
                    !next_line.trim().is_empty() && next_line.starts_with(' ')
                });
                if has_fifth_line { 5 } else { 4 }
            }
            other => {
                return Err(RinexError::ParseError {
                    line_number,
                    message: format!("unknown GNSS constellation prefix '{other}' in nav file"),
                });
            }
        };

        if index + record_lines > lines.len() {
            return Err(RinexError::ParseError {
                line_number,
                message: format!(
                    "truncated navigation record for system '{system}' (expected {record_lines} lines)"
                ),
            });
        }

        if system != 'G' {
            index += record_lines;
            continue;
        }

        let prn: u8 = parse_int_field(header_line, 1, 3, line_number, "GPS PRN")?;
        let year: i32 = parse_int_field(header_line, 4, 8, line_number, "toc year")?;
        let month: u32 = parse_int_field(header_line, 9, 11, line_number, "toc month")?;
        let day: u32 = parse_int_field(header_line, 12, 14, line_number, "toc day")?;
        let hour: u32 = parse_int_field(header_line, 15, 17, line_number, "toc hour")?;
        let min: u32 = parse_int_field(header_line, 18, 20, line_number, "toc minute")?;
        let sec: f64 = parse_required_float(header_line, 21, 23, line_number, "toc second")?;

        let toc = GpsTime::from_calendar(year, month, day, hour, min, sec)?;
        let af0 = parse_required_float(header_line, 23, 42, line_number, "af0")?;
        let af1 = parse_required_float(header_line, 42, 61, line_number, "af1")?;
        let af2 = parse_required_float(header_line, 61, 80, line_number, "af2")?;

        // BROADCAST ORBIT - 1: [IODE, C_rs, Delta n, M0]
        let orb1 = lines[index + 1];
        let crs = parse_required_float(orb1, 23, 42, line_number + 1, "C_rs")?;
        let delta_n = parse_required_float(orb1, 42, 61, line_number + 1, "Delta n")?;
        let m0 = parse_required_float(orb1, 61, 80, line_number + 1, "M0")?;

        // BROADCAST ORBIT - 2: [C_uc, e, C_us, sqrt(A)]
        let orb2 = lines[index + 2];
        let cuc = parse_required_float(orb2, 4, 23, line_number + 2, "C_uc")?;
        let e = parse_required_float(orb2, 23, 42, line_number + 2, "e")?;
        let cus = parse_required_float(orb2, 42, 61, line_number + 2, "C_us")?;
        let sqrt_a = parse_required_float(orb2, 61, 80, line_number + 2, "sqrt(A)")?;

        // BROADCAST ORBIT - 3: [t_oe, C_ic, OMEGA0, C_is]
        let orb3 = lines[index + 3];
        let toe_tow = parse_required_float(orb3, 4, 23, line_number + 3, "t_oe")?;
        let cic = parse_required_float(orb3, 23, 42, line_number + 3, "C_ic")?;
        let omega0 = parse_required_float(orb3, 42, 61, line_number + 3, "OMEGA0")?;
        let cis = parse_required_float(orb3, 61, 80, line_number + 3, "C_is")?;

        // BROADCAST ORBIT - 4: [i0, C_rc, omega, OMEGA DOT]
        let orb4 = lines[index + 4];
        let i0 = parse_required_float(orb4, 4, 23, line_number + 4, "i0")?;
        let crc = parse_required_float(orb4, 23, 42, line_number + 4, "C_rc")?;
        let omega = parse_required_float(orb4, 42, 61, line_number + 4, "omega")?;
        let omega_dot = parse_required_float(orb4, 61, 80, line_number + 4, "OMEGA DOT")?;

        // BROADCAST ORBIT - 5: [IDOT, Codes on L2, GPS Week #, L2 P flag]
        let orb5 = lines[index + 5];
        let idot = parse_required_float(orb5, 4, 23, line_number + 5, "IDOT")?;
        let gps_week_f = parse_required_float(orb5, 42, 61, line_number + 5, "GPS Week")?;
        if !gps_week_f.is_finite()
            || gps_week_f < (i32::MIN as f64)
            || gps_week_f > (i32::MAX as f64)
        {
            return Err(RinexError::ParseError {
                line_number: line_number + 5,
                message: format!("GPS week out of i32 range: {gps_week_f}"),
            });
        }
        let toe = GpsTime::new(gps_week_f.round() as i32, toe_tow)?;

        // BROADCAST ORBIT - 6: [SV accuracy, SV health, TGD, IODC]
        let orb6 = lines[index + 6];
        let health_f = parse_required_float(orb6, 23, 42, line_number + 6, "SV health")?;
        if !health_f.is_finite() || health_f < 0.0 || health_f > (u32::MAX as f64) {
            return Err(RinexError::ParseError {
                line_number: line_number + 6,
                message: format!("invalid SV health value: {health_f}"),
            });
        }
        let satellite_health = health_f.round() as u32;
        let tgd = parse_required_float(orb6, 42, 61, line_number + 6, "TGD")?;

        ephemerides.push(GpsEphemeris {
            prn,
            satellite_health,
            toc,
            af0,
            af1,
            af2,
            tgd,
            toe,
            sqrt_a,
            e,
            m0,
            omega,
            omega0,
            i0,
            delta_n,
            omega_dot,
            idot,
            cuc,
            cus,
            crc,
            crs,
            cic,
            cis,
        });

        index += record_lines;
    }

    Ok(ephemerides)
}

/// Parses a RINEX floating-point field, converting Fortran `'D'`/`'d'` exponents to `'e'`.
///
/// Returns `None` if the slice is blank or cannot be parsed as a finite `f64`.
pub fn parse_rinex_float(slice: &str) -> Option<f64> {
    let trimmed = slice.trim();
    if trimmed.is_empty() {
        return None;
    }
    let normalized = if trimmed.contains(['D', 'd']) {
        trimmed.replace(['D', 'd'], "e")
    } else {
        trimmed.to_string()
    };
    let value: f64 = normalized.parse().ok()?;
    if value.is_finite() {
        Some(value)
    } else {
        None
    }
}

/// Safely extracts ASCII column range `[start..end)` from a RINEX line without panicking
/// on short lines or unexpected non-ASCII bytes.
fn slice_columns(line: &str, start: usize, end: usize) -> &str {
    let len = line.len();
    if start >= len || start >= end {
        return "";
    }
    let clamped_end = end.min(len);
    line.get(start..clamped_end).unwrap_or("")
}

/// Parses a required integer field from fixed columns with line-numbered error reporting.
fn parse_int_field<T: std::str::FromStr>(
    line: &str,
    start: usize,
    end: usize,
    line_number: usize,
    field_name: &str,
) -> Result<T, RinexError> {
    let raw = slice_columns(line, start, end).trim();
    raw.parse::<T>().map_err(|_| RinexError::ParseError {
        line_number,
        message: format!("invalid {field_name}: '{raw}'"),
    })
}

/// Parses a required RINEX floating-point field with line-numbered error reporting.
fn parse_required_float(
    line: &str,
    start: usize,
    end: usize,
    line_number: usize,
    field_name: &str,
) -> Result<f64, RinexError> {
    let raw = slice_columns(line, start, end);
    parse_rinex_float(raw).ok_or_else(|| RinexError::ParseError {
        line_number,
        message: format!("missing or invalid {field_name}: '{}'", raw.trim()),
    })
}

/// Reads GPS Klobuchar `GPSA` and `GPSB` coefficients from a RINEX navigation file header.
///
/// Returns `Ok(None)` when either record is absent.
pub fn parse_klobuchar_file(path: &Path) -> Result<Option<KlobucharParams>, RinexError> {
    let content = fs::read_to_string(path)?;
    parse_klobuchar_str(&content)
}

/// Parses GPS Klobuchar `GPSA` and `GPSB` coefficients from a RINEX navigation header string.
///
/// Returns `Ok(None)` when either record is absent.
pub fn parse_klobuchar_str(content: &str) -> Result<Option<KlobucharParams>, RinexError> {
    let mut alpha: Option<[f64; 4]> = None;
    let mut beta: Option<[f64; 4]> = None;

    for (idx, line) in content.lines().enumerate() {
        let line_number = idx + 1;
        let label = slice_columns(line, 60, 80).trim();
        if label == "END OF HEADER" {
            break;
        }
        if label != "IONOSPHERIC CORR" {
            continue;
        }

        let corr_type = slice_columns(line, 0, 4).trim();
        if corr_type != "GPSA" && corr_type != "GPSB" {
            continue;
        }

        let coeffs = [
            parse_required_float(line, 5, 17, line_number, "ionospheric coeff 0")?,
            parse_required_float(line, 17, 29, line_number, "ionospheric coeff 1")?,
            parse_required_float(line, 29, 41, line_number, "ionospheric coeff 2")?,
            parse_required_float(line, 41, 53, line_number, "ionospheric coeff 3")?,
        ];
        if corr_type == "GPSA" {
            alpha = Some(coeffs);
        } else {
            beta = Some(coeffs);
        }
    }

    match (alpha, beta) {
        (Some(a), Some(b)) => {
            let params = KlobucharParams::new(a, b).map_err(|_| RinexError::ParseError {
                line_number: 1,
                message: "invalid Klobuchar alpha/beta coefficients".to_string(),
            })?;
            Ok(Some(params))
        }
        _ => Ok(None),
    }
}
