//! Adversarial stress tests and mathematical invariant checks for `src/metrics.rs`.

use nordic_gnss::metrics::{
    compute_dop, compute_validation_report, percentile, rmse, write_epochs_csv, EpochRecord,
    MetricsError,
};
use nordic_gnss::time::GpsTime;
use nordic_gnss::types::{Enu, EpochSolution, Geodetic, Vec3};

#[test]
fn stress_dop_trace_invariance_and_bounds() {
    // Any symmetric positive-definite Q_xyz rotated by orthogonal R_ENU must preserve trace:
    // PDOP^2 == tr(Q_ENU) == tr(Q_xyz) == q_XX + q_YY + q_ZZ at EVERY latitude/longitude on Earth!
    let q_ecef = [
        [2.5, 0.4, -0.3, 0.1],
        [0.4, 1.8, 0.2, -0.2],
        [-0.3, 0.2, 3.7, 0.3],
        [0.1, -0.2, 0.3, 1.4],
    ];
    let expected_pdop = (2.5_f64 + 1.8 + 3.7).sqrt();
    let expected_tdop = 1.4_f64.sqrt();
    let expected_gdop = (2.5_f64 + 1.8 + 3.7 + 1.4).sqrt();

    let locations = [
        Geodetic::from_degrees(0.0, 0.0, 0.0),
        Geodetic::from_degrees(59.7366, 10.3679, 250.0),   // Oslo
        Geodetic::from_degrees(78.9296, 11.8653, 84.3),    // Svalbard
        Geodetic::from_degrees(-89.9, -179.5, 1000.0),     // near South Pole
    ];

    for &loc in &locations {
        let dop = compute_dop(q_ecef, loc).unwrap();
        assert!((dop.pdop - expected_pdop).abs() < 1e-14);
        assert!((dop.tdop - expected_tdop).abs() < 1e-14);
        assert!((dop.gdop - expected_gdop).abs() < 1e-14);
        assert!((dop.hdop.hypot(dop.vdop) - dop.pdop).abs() < 1e-14);
    }

    // Reject negative variance (not positive semi-definite)
    let mut bad_neg = q_ecef;
    bad_neg[3][3] = -0.1;
    assert!(matches!(
        compute_dop(bad_neg, locations[1]),
        Err(MetricsError::InvalidCofactorMatrix { .. })
    ));

    // Reject overflow in Q_ECEF
    let overflow_q = [
        [1e308, 0.0, 0.0, 0.0],
        [0.0, 1e308, 0.0, 0.0],
        [0.0, 0.0, 1e308, 0.0],
        [0.0, 0.0, 0.0, 1e308],
    ];
    assert!(matches!(
        compute_dop(overflow_q, locations[1]),
        Err(MetricsError::InvalidCofactorMatrix { .. })
    ));

    // Reject NaN entry
    let mut nan_q = q_ecef;
    nan_q[0][1] = f64::NAN;
    assert!(matches!(
        compute_dop(nan_q, locations[1]),
        Err(MetricsError::InvalidCofactorMatrix { .. })
    ));
}

#[test]
fn stress_rmse_and_percentile_edge_cases() {
    // Overflow-safe RMSE on extreme magnitudes (1e200 and 1e-200 would overflow/underflow naive v*v!)
    assert!((rmse(&[1e200, -1e200]).unwrap() - 1e200).abs() / 1e200 < 1e-15);
    assert!((rmse(&[1e-200, -1e-200]).unwrap() - 1e-200).abs() / 1e-200 < 1e-15);
    assert_eq!(rmse(&[0.0, 0.0, 0.0]).unwrap(), 0.0);
    assert!((rmse(&[3.0, -4.0]).unwrap() - (12.5_f64).sqrt()).abs() < 1e-15);

    // Reject empty and non-finite
    assert!(matches!(rmse(&[]), Err(MetricsError::EmptyDataset(_))));
    assert!(matches!(rmse(&[1.0, f64::NAN]), Err(MetricsError::NonFiniteValue(_))));
    assert!(matches!(rmse(&[1.0, f64::INFINITY]), Err(MetricsError::NonFiniteValue(_))));

    // Percentile R-7 exactness (matches numpy.percentile)
    let data = [10.0, 40.0, 20.0, 50.0, 30.0]; // sorted: 10, 20, 30, 40, 50
    assert!((percentile(&data, 0.0).unwrap() - 10.0).abs() < 1e-15);
    assert!((percentile(&data, 50.0).unwrap() - 30.0).abs() < 1e-15);
    assert!((percentile(&data, 95.0).unwrap() - 48.0).abs() < 1e-15);
    assert!((percentile(&data, 100.0).unwrap() - 50.0).abs() < 1e-15);
    assert_eq!(percentile(&[42.0], 95.0).unwrap(), 42.0);

    // Reject invalid percentiles, empty, and NaN
    assert!(matches!(percentile(&data, -0.1), Err(MetricsError::InvalidPercentile { .. })));
    assert!(matches!(percentile(&data, 100.1), Err(MetricsError::InvalidPercentile { .. })));
    assert!(matches!(percentile(&data, f64::NAN), Err(MetricsError::InvalidPercentile { .. })));
    assert!(matches!(percentile(&[], 95.0), Err(MetricsError::EmptyDataset(_))));
    assert!(matches!(
        percentile(&[1.0, f64::NAN, 3.0], 95.0),
        Err(MetricsError::NonFiniteValue(_))
    ));
}

#[test]
fn stress_validation_report_and_csv_export() {
    let oslo = Geodetic::from_degrees(59.7366, 10.3679, 250.0);
    let q_id = [
        [1.0, 0.0, 0.0, 0.0],
        [0.0, 1.0, 0.0, 0.0],
        [0.0, 0.0, 1.0, 0.0],
        [0.0, 0.0, 0.0, 1.0],
    ];
    let dop = compute_dop(q_id, oslo).unwrap();

    let rec1 = EpochRecord {
        time: GpsTime::new(2450, 0.0).unwrap(),
        solution: EpochSolution {
            pos_ecef: Vec3::new(3_149_785.0, 598_260.0, 5_495_348.0),
            clock_bias_m: 12.5,
            q_ecef: q_id,
            residuals_m: vec![0.1, -0.1, 0.2, -0.2],
            satellites_used: 4,
            satellites: Vec::new(),
            iterations: 5,
        },
        geodetic: oslo,
        enu_error: Some(Enu::new(3.0, 4.0, 12.0)), // H = 5.0, 3D = 13.0
        dop,
    };
    let mut rec2 = rec1.clone();
    rec2.time = GpsTime::new(2450, 30.0).unwrap();
    rec2.enu_error = Some(Enu::new(0.0, 0.0, 0.0)); // H = 0.0, 3D = 0.0

    let report = compute_validation_report(&[rec1.clone(), rec2.clone()], 3).unwrap();
    assert_eq!(report.epochs_total, 3);
    assert_eq!(report.epochs_solved, 2);
    assert_eq!(report.epochs_validated, 2);
    assert!((report.rmse_horizontal_m - (12.5_f64).sqrt()).abs() < 1e-12);
    assert!((report.rmse_3d_m - (84.5_f64).sqrt()).abs() < 1e-12);
    assert!((report.max_3d_m - 13.0).abs() < 1e-12);

    // Reject empty or NaN ENU error
    assert!(matches!(
        compute_validation_report(&[], 0),
        Err(MetricsError::EmptyDataset(_))
    ));
    let mut bad_rec = rec1.clone();
    bad_rec.enu_error = Some(Enu::new(f64::NAN, 0.0, 0.0));
    assert!(matches!(
        compute_validation_report(&[bad_rec], 1),
        Err(MetricsError::NonFiniteValue(_))
    ));

    // CSV export roundtrip check (temp file cleaned up immediately)
    let tmp_path = std::env::temp_dir().join("nordic_gnss_metrics_stress.csv");
    write_epochs_csv(&tmp_path, &[rec1, rec2]).unwrap();
    let content = std::fs::read_to_string(&tmp_path).unwrap();
    let _ = std::fs::remove_file(&tmp_path);
    let lines: Vec<&str> = content.lines().collect();
    assert_eq!(lines.len(), 3); // 1 header + 2 rows
    assert!(lines[0].starts_with("week,tow_s,lat_deg"));
    assert_eq!(lines[1].split(',').count(), 14);
}
