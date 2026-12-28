//! Dilution of Precision (GDOP/PDOP/HDOP/VDOP/TDOP), RMSE/P95 validation, and CSV export.
//!
//! Rotates the ECEF cofactor matrix `Q_ECEF = (H^T H)^(-1)` into the local ENU tangent frame
//! (`Q_ENU = R_ENU * Q_xyz * R_ENU^T`), aggregates multi-epoch ENU errors into RMSE and
//! 95th-percentile (P95) statistics, and exports per-epoch results to CSV.

use std::error::Error;
use std::fmt;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

use crate::coords::enu_rotation_matrix;
use crate::time::GpsTime;
use crate::types::{Dop, Enu, EpochSolution, Geodetic};

/// Error returned by DOP computation, statistical aggregation, or CSV export.
#[derive(Debug)]
pub enum MetricsError {
    Io(std::io::Error),
    EmptyDataset(&'static str),
    NonFiniteValue(&'static str),
    InvalidCofactorMatrix { reason: &'static str },
    InvalidPercentile { value: f64 },
}

impl fmt::Display for MetricsError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Io(err) => write!(f, "[metrics] I/O error: {err}"),
            Self::EmptyDataset(context) => {
                write!(
                    f,
                    "[metrics::{context}] cannot compute statistics on empty dataset"
                )
            }
            Self::NonFiniteValue(context) => {
                write!(
                    f,
                    "[metrics::{context}] dataset contains non-finite value (NaN/inf)"
                )
            }
            Self::InvalidCofactorMatrix { reason } => {
                write!(
                    f,
                    "[metrics::compute_dop] invalid cofactor matrix Q_ECEF: {reason}"
                )
            }
            Self::InvalidPercentile { value } => {
                write!(
                    f,
                    "[metrics::percentile] percentile must be finite and in [0, 100], got {value}"
                )
            }
        }
    }
}

impl Error for MetricsError {}

impl From<std::io::Error> for MetricsError {
    fn from(err: std::io::Error) -> Self {
        Self::Io(err)
    }
}

/// Complete per-epoch positioning output used for validation reports and CSV export.
#[derive(Debug, Clone, PartialEq)]
pub struct EpochRecord {
    pub time: GpsTime,
    pub solution: EpochSolution,
    pub geodetic: Geodetic,
    pub enu_error: Option<Enu>,
    pub dop: Dop,
}

/// Aggregate accuracy and geometry summary across a positioning session (e.g. 24h at OSLS).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ValidationReport {
    pub epochs_total: usize,
    pub epochs_solved: usize,
    pub epochs_validated: usize,
    pub rmse_east_m: f64,
    pub rmse_north_m: f64,
    pub rmse_up_m: f64,
    pub rmse_horizontal_m: f64,
    pub rmse_3d_m: f64,
    pub p95_horizontal_m: f64,
    pub p95_3d_m: f64,
    pub max_3d_m: f64,
    pub mean_pdop: f64,
    pub mean_hdop: f64,
    pub mean_vdop: f64,
}

/// Computes GDOP, PDOP, HDOP, VDOP, and TDOP from `Q_ECEF = (H^T H)^(-1)` at `receiver_geo`.
///
/// Transforms the 3×3 spatial sub-block into the local ENU frame via
/// `Q_ENU = R_ENU * Q_xyz * R_ENU^T` and validates finite, non-negative variances on the diagonal.
pub fn compute_dop(q_ecef: [[f64; 4]; 4], receiver_geo: Geodetic) -> Result<Dop, MetricsError> {
    if !receiver_geo.lat_rad.is_finite() || !receiver_geo.lon_rad.is_finite() {
        return Err(MetricsError::InvalidCofactorMatrix {
            reason: "receiver geodetic latitude/longitude is non-finite",
        });
    }

    for row in &q_ecef {
        if row.iter().any(|v| !v.is_finite()) {
            return Err(MetricsError::InvalidCofactorMatrix {
                reason: "Q_ECEF contains non-finite (NaN/inf) entry",
            });
        }
    }

    let r = enu_rotation_matrix(receiver_geo.lat_rad, receiver_geo.lon_rad);

    // temp = R_ENU * Q_xyz
    let mut temp = [[0.0_f64; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            for k in 0..3 {
                temp[i][j] += r[i][k] * q_ecef[k][j];
            }
        }
    }

    // Q_ENU = temp * R_ENU^T (only diagonal entries are needed for DOP)
    let mut q_enu_diag = [0.0_f64; 3];
    for i in 0..3 {
        for k in 0..3 {
            q_enu_diag[i] += temp[i][k] * r[i][k];
        }
    }

    let q_ee = q_enu_diag[0];
    let q_nn = q_enu_diag[1];
    let q_uu = q_enu_diag[2];
    let q_tt = q_ecef[3][3];

    if !q_ee.is_finite() || !q_nn.is_finite() || !q_uu.is_finite() || !q_tt.is_finite() {
        return Err(MetricsError::InvalidCofactorMatrix {
            reason: "overflow while rotating Q_ECEF into ENU",
        });
    }

    if q_ee < 0.0 || q_nn < 0.0 || q_uu < 0.0 || q_tt < 0.0 {
        return Err(MetricsError::InvalidCofactorMatrix {
            reason: "negative diagonal entry in Q_ENU or Q_tt (matrix not positive semi-definite)",
        });
    }

    let hdop = (q_ee + q_nn).sqrt();
    let vdop = q_uu.sqrt();
    let pdop = (q_ee + q_nn + q_uu).sqrt();
    let tdop = q_tt.sqrt();
    let gdop = (q_ee + q_nn + q_uu + q_tt).sqrt();

    if !gdop.is_finite() {
        return Err(MetricsError::InvalidCofactorMatrix {
            reason: "DOP computation overflowed f64",
        });
    }

    ensures!(
        gdop + 1e-12 >= pdop
            && pdop + 1e-12 >= hdop
            && pdop + 1e-12 >= vdop
            && (hdop.hypot(vdop) - pdop).abs() <= 1e-11 * pdop.max(1.0),
        "DOP hierarchy/Pythagorean invariant violated: GDOP={gdop}, PDOP={pdop}, HDOP={hdop}, VDOP={vdop}"
    );

    Ok(Dop {
        gdop,
        pdop,
        hdop,
        vdop,
        tdop,
    })
}

/// Computes the Root Mean Square Error `sqrt((1/N) * sum(v_i^2))` using overflow-safe scaling.
pub fn rmse(values: &[f64]) -> Result<f64, MetricsError> {
    if values.is_empty() {
        return Err(MetricsError::EmptyDataset("rmse"));
    }

    let mut max_abs = 0.0_f64;
    for &v in values {
        if !v.is_finite() {
            return Err(MetricsError::NonFiniteValue("rmse"));
        }
        let a = v.abs();
        if a > max_abs {
            max_abs = a;
        }
    }

    if max_abs == 0.0 {
        return Ok(0.0);
    }

    let sum_scaled_sq: f64 = values
        .iter()
        .map(|&v| {
            let s = v / max_abs;
            s * s
        })
        .sum();

    let result = max_abs * (sum_scaled_sq / (values.len() as f64)).sqrt();
    ensures!(
        result.is_finite() && result >= 0.0,
        "rmse must be finite and non-negative: {result}"
    );
    Ok(result)
}

/// Computes the `p`-th percentile (`p` in `[0.0, 100.0]`) using R-7 linear interpolation
/// (matching `numpy.percentile`). Rejects any non-finite elements explicitly.
pub fn percentile(values: &[f64], p: f64) -> Result<f64, MetricsError> {
    if !p.is_finite() || !(0.0..=100.0).contains(&p) {
        return Err(MetricsError::InvalidPercentile { value: p });
    }
    if values.is_empty() {
        return Err(MetricsError::EmptyDataset("percentile"));
    }
    if values.iter().any(|v| !v.is_finite()) {
        return Err(MetricsError::NonFiniteValue("percentile"));
    }

    let mut sorted = values.to_vec();
    sorted.sort_by(f64::total_cmp);

    if sorted.len() == 1 {
        return Ok(sorted[0]);
    }

    let rank = (p / 100.0) * ((sorted.len() - 1) as f64);
    let lower = rank.floor() as usize;
    let upper = rank.ceil() as usize;
    let weight = rank - (lower as f64);

    Ok(sorted[lower] * (1.0 - weight) + sorted[upper] * weight)
}

/// Aggregates per-epoch ENU errors and DOP values into a [`ValidationReport`].
pub fn compute_validation_report(
    records: &[EpochRecord],
    epochs_total: usize,
) -> Result<ValidationReport, MetricsError> {
    if records.is_empty() {
        return Err(MetricsError::EmptyDataset("compute_validation_report"));
    }

    let mut sum_pdop = 0.0_f64;
    let mut sum_hdop = 0.0_f64;
    let mut sum_vdop = 0.0_f64;

    let mut east_errs = Vec::new();
    let mut north_errs = Vec::new();
    let mut up_errs = Vec::new();
    let mut horiz_errs = Vec::new();
    let mut norm3d_errs = Vec::new();

    for rec in records {
        if !rec.dop.pdop.is_finite() || !rec.dop.hdop.is_finite() || !rec.dop.vdop.is_finite() {
            return Err(MetricsError::NonFiniteValue(
                "compute_validation_report (DOP)",
            ));
        }
        sum_pdop += rec.dop.pdop;
        sum_hdop += rec.dop.hdop;
        sum_vdop += rec.dop.vdop;

        if let Some(enu) = rec.enu_error {
            if !enu.east_m.is_finite() || !enu.north_m.is_finite() || !enu.up_m.is_finite() {
                return Err(MetricsError::NonFiniteValue(
                    "compute_validation_report (ENU error)",
                ));
            }
            east_errs.push(enu.east_m);
            north_errs.push(enu.north_m);
            up_errs.push(enu.up_m);
            horiz_errs.push(enu.horizontal_norm());
            norm3d_errs.push(enu.norm_3d());
        }
    }

    if norm3d_errs.is_empty() {
        return Err(MetricsError::EmptyDataset(
            "compute_validation_report (no epochs with ENU reference error)",
        ));
    }

    let n_solved = records.len() as f64;
    let max_3d_m = norm3d_errs
        .iter()
        .copied()
        .fold(0.0_f64, f64::max);

    Ok(ValidationReport {
        epochs_total,
        epochs_solved: records.len(),
        epochs_validated: norm3d_errs.len(),
        rmse_east_m: rmse(&east_errs)?,
        rmse_north_m: rmse(&north_errs)?,
        rmse_up_m: rmse(&up_errs)?,
        rmse_horizontal_m: rmse(&horiz_errs)?,
        rmse_3d_m: rmse(&norm3d_errs)?,
        p95_horizontal_m: percentile(&horiz_errs, 95.0)?,
        p95_3d_m: percentile(&norm3d_errs, 95.0)?,
        max_3d_m,
        mean_pdop: sum_pdop / n_solved,
        mean_hdop: sum_hdop / n_solved,
        mean_vdop: sum_vdop / n_solved,
    })
}

/// Exports per-epoch positioning results, ENU errors, and DOP metrics to a CSV file.
pub fn write_epochs_csv(path: &Path, records: &[EpochRecord]) -> Result<(), MetricsError> {
    let file = File::create(path)?;
    let mut writer = BufWriter::new(file);

    writeln!(
        writer,
        "week,tow_s,lat_deg,lon_deg,height_m,east_err_m,north_err_m,up_err_m,pdop,hdop,vdop,satellites_used,iterations,clock_bias_m"
    )?;

    for rec in records {
        let (e_str, n_str, u_str) = match rec.enu_error {
            Some(enu) => (
                format!("{:.4}", enu.east_m),
                format!("{:.4}", enu.north_m),
                format!("{:.4}", enu.up_m),
            ),
            None => (String::new(), String::new(), String::new()),
        };

        writeln!(
            writer,
            "{},{:.6},{:.8},{:.8},{:.4},{},{},{},{:.4},{:.4},{:.4},{},{},{:.4}",
            rec.time.week,
            rec.time.tow(),
            rec.geodetic.lat_deg(),
            rec.geodetic.lon_deg(),
            rec.geodetic.height_m,
            e_str,
            n_str,
            u_str,
            rec.dop.pdop,
            rec.dop.hdop,
            rec.dop.vdop,
            rec.solution.satellites_used,
            rec.solution.iterations,
            rec.solution.clock_bias_m
        )?;
    }

    writer.flush()?;
    Ok(())
}
