//! Targeted regression tests for known boundary cases and past fixes.

mod common;

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use common::{satellite_at_az_el, synthetic_ephemeris_constellation};
use nordic_gnss::constants::{
    CN0_MAX_DBHZ, CN0_MIN_DBHZ, CN0_SIGMA_A_M2, CN0_SIGMA_B_M2, DEFAULT_CN0_MASK_DBHZ,
    GPS_L1_FREQ_HZ, GPS_L1_WAVELENGTH_M, GPS_L2_FREQ_HZ, HALF_WEEK_SECONDS, MU_GPS, OMEGA_EARTH,
    RELATIVITY_F, SECONDS_PER_WEEK, SPEED_OF_LIGHT, WGS84_A, WGS84_B, WGS84_E2,
};
use nordic_gnss::coords::{
    compute_az_el, ecef_to_enu, ecef_to_geodetic, enu_rotation_matrix, enu_to_ecef,
    geodetic_to_ecef, CoordError, ReferencePoint,
};
use nordic_gnss::corrections::{
    apply_sagnac_rotation, ionosphere_free_pseudorange, relativistic_clock_correction,
    CorrectionError,
};
use nordic_gnss::doppler::{
    doppler_to_range_rate_mps, solve_doppler_velocity, solve_epoch_velocity, DopplerConfig,
    DopplerError,
};
use nordic_gnss::ekf::{Ekf, EkfConfig, EkfError, EKF_STATE_DIM};
use nordic_gnss::ionosphere::{klobuchar_delay_l1_m, IonosphereError, KlobucharParams};
use nordic_gnss::types::AzEl;
use nordic_gnss::metrics::{
    compute_dop, compute_validation_report, percentile, rmse, write_epochs_csv, EpochRecord,
    MetricsError,
};
use nordic_gnss::orbit::{
    compute_satellite_state, satellite_clock_bias, select_ephemeris, solve_kepler, GpsEphemeris,
    OrbitError,
};
use nordic_gnss::rinex::{
    parse_klobuchar_str, parse_navigation_str, parse_observation_str, parse_rinex_float,
    ObservationEpoch, RinexError, SatelliteObservation,
};
use nordic_gnss::solver::{
    invert_4x4, solve_epoch, solve_single_point_positioning,
    solve_single_point_positioning_with_config, SolverConfig, SolverError,
};
use nordic_gnss::time::{wrap_week_diff, GpsTime, TimeError};
use nordic_gnss::troposphere::{
    cn0_variance_m2, cn0_weight, combined_variance_m2, elevation_weight, passes_cn0_mask,
    saastamoinen_delay, TroposphereError, MIN_ELEVATION_WEIGHT, MIN_TROPO_HEIGHT_M,
};
use nordic_gnss::types::{Enu, EpochSolution, Geodetic, SatelliteState, Vec3};

// ===========================================================================
// 1. Core: constants, types, GPS time, geodesy, orbits, and RINEX parsing
// ===========================================================================

#[test]
fn regression_constants_and_types() {
    let e2_from_axes = 1.0 - (WGS84_B / WGS84_A).powi(2);
    assert!((WGS84_E2 - e2_from_axes).abs() < 1e-15);

    assert_eq!(Vec3::zero().normalize(), None);
    assert_eq!(Vec3::new(f64::NAN, 1.0, 0.0).normalize(), None);
    assert_eq!(Vec3::new(f64::INFINITY, 1.0, 0.0).normalize(), None);
    assert!(!Vec3::new(1.0, f64::NEG_INFINITY, 0.0).is_finite());

    let unit = Vec3::new(3.0, -4.0, 12.0).normalize().unwrap();
    assert!((unit.norm() - 1.0).abs() < 1e-15);
}

#[test]
fn regression_time_boundaries_and_overflows() {
    let epoch = GpsTime::from_calendar(1980, 1, 6, 0, 0, 0.0).unwrap();
    assert_eq!((epoch.week, epoch.tow_seconds, epoch.tow_subsecond), (0, 0, 0.0));

    let today = GpsTime::from_calendar(2026, 12, 20, 0, 0, 0.0).unwrap();
    assert_eq!((today.week, today.tow_seconds, today.tow_subsecond), (2450, 0, 0.0));

    let before = GpsTime::from_calendar(1979, 12, 30, 0, 0, 0.0).unwrap();
    assert_eq!((before.week, before.tow_seconds, before.tow_subsecond), (-1, 0, 0.0));

    // Gregorian century leap-year rules
    assert!(GpsTime::from_calendar(2000, 2, 29, 23, 59, 59.999_999_9).is_ok());
    assert!(GpsTime::from_calendar(2024, 2, 29, 0, 0, 0.0).is_ok());
    assert!(GpsTime::from_calendar(1900, 2, 29, 0, 0, 0.0).is_err());
    assert!(GpsTime::from_calendar(2026, 2, 29, 0, 0, 0.0).is_err());
    assert!(GpsTime::from_calendar(2100, 2, 29, 0, 0, 0.0).is_err());

    // Invalid calendar & time values
    assert!(GpsTime::from_calendar(1582, 12, 20, 0, 0, 0.0).is_err());
    assert!(GpsTime::from_calendar(2026, 0, 1, 0, 0, 0.0).is_err());
    assert!(GpsTime::from_calendar(2026, 13, 1, 0, 0, 0.0).is_err());
    assert!(GpsTime::from_calendar(2026, 4, 31, 0, 0, 0.0).is_err());
    assert!(GpsTime::from_calendar(2026, 12, 20, 24, 0, 0.0).is_err());
    assert!(GpsTime::from_calendar(2026, 12, 20, 0, 60, 0.0).is_err());
    assert!(GpsTime::from_calendar(2026, 12, 20, 0, 0, 60.0).is_err());
    assert!(GpsTime::from_calendar(2026, 12, 20, 0, 0, -1e-12).is_err());
    assert!(GpsTime::from_calendar(2026, 12, 20, 0, 0, f64::NAN).is_err());

    // Floating-point boundary rounding at Sunday 00:00:00 (sub-femtosecond precision)
    let tiny_neg = GpsTime::new(2450, -1e-17).unwrap();
    assert_eq!((tiny_neg.week, tiny_neg.tow_seconds, tiny_neg.tow_subsecond), (2450, 0, 0.0));
    assert!(!tiny_neg.tow_subsecond.is_sign_negative());

    let rolled_back = GpsTime::new(2450, 0.01).unwrap().add_seconds(-0.08).unwrap();
    assert_eq!(rolled_back.week, 2449);
    assert_eq!(rolled_back.tow_seconds, 604_799);
    assert!((rolled_back.tow_subsecond - 0.93).abs() < 1e-15);
    assert!((today.diff_seconds(rolled_back) - 0.07).abs() < 1e-15);

    // Overflow & non-finite guards
    assert!(matches!(
        GpsTime::new(i32::MAX, SECONDS_PER_WEEK),
        Err(TimeError::WeekOverflow { .. })
    ));
    assert!(matches!(
        GpsTime::new(i32::MIN, -1.0),
        Err(TimeError::WeekOverflow { .. })
    ));
    assert!(matches!(
        GpsTime::new(0, 1e30),
        Err(TimeError::WeekOverflow { .. })
    ));
    assert!(matches!(
        GpsTime::new(0, f64::NAN),
        Err(TimeError::NonFiniteSeconds { .. })
    ));

    // O(1) wrap_week_diff stress (1e25 would hang naive while-loops)
    assert_eq!(wrap_week_diff(HALF_WEEK_SECONDS).unwrap(), HALF_WEEK_SECONDS);
    assert_eq!(wrap_week_diff(-HALF_WEEK_SECONDS).unwrap(), -HALF_WEEK_SECONDS);
    assert!((wrap_week_diff(HALF_WEEK_SECONDS + 1e-6).unwrap() - (-HALF_WEEK_SECONDS + 1e-6)).abs() < 1e-9);
    assert!((wrap_week_diff(-HALF_WEEK_SECONDS - 1e-6).unwrap() - (HALF_WEEK_SECONDS - 1e-6)).abs() < 1e-9);
    assert!(wrap_week_diff(1e25).unwrap().is_finite());
    assert!(wrap_week_diff(-1e25).unwrap().is_finite());
    assert!(wrap_week_diff(f64::INFINITY).is_err());
}

#[test]
fn regression_coords_extreme_geodesy() {
    assert!(matches!(
        ecef_to_geodetic(Vec3::zero()),
        Err(CoordError::SingularEarthCenter { .. })
    ));
    assert!(matches!(
        ecef_to_geodetic(Vec3::new(f64::NAN, 1.0, 2.0)),
        Err(CoordError::NonFiniteInput { .. })
    ));
    assert!(matches!(
        geodetic_to_ecef(Geodetic::from_degrees(90.001, 10.0, 0.0)),
        Err(CoordError::LatitudeOutOfRange { .. })
    ));
    assert!(matches!(
        geodetic_to_ecef(Geodetic::from_degrees(-90.001, 10.0, 0.0)),
        Err(CoordError::LatitudeOutOfRange { .. })
    ));

    let points = [
        Geodetic::from_degrees(0.0, 0.0, 0.0),
        Geodetic::from_degrees(0.0, 180.0, 0.0),
        Geodetic::from_degrees(0.0, -180.0, 0.0),
        Geodetic::from_degrees(45.0, 10.0, 250.0),
        Geodetic::from_degrees(-45.0, -120.0, -10_000.0),
        Geodetic::from_degrees(59.7366, 10.3679, 250.0),
        Geodetic::from_degrees(69.6627, 18.9383, 132.5),
        Geodetic::from_degrees(78.9296, 11.8653, 84.3),
        Geodetic::from_degrees(89.9999, 45.0, 500.0),
        Geodetic::from_degrees(-89.9999, -45.0, 500.0),
        Geodetic::from_degrees(60.0, 10.0, 20_200_000.0),
        Geodetic::from_degrees(0.0, 15.0, 35_786_000.0),
    ];

    for &g in &points {
        let ecef = geodetic_to_ecef(g).unwrap();
        let back = ecef_to_geodetic(ecef).unwrap();
        let ecef2 = geodetic_to_ecef(back).unwrap();
        let err_m = ecef.distance(ecef2);
        assert!(err_m < 1e-7, "roundtrip error {err_m} m for {g:?}");
    }

    // Exact poles
    let np = ecef_to_geodetic(Vec3::new(0.0, 0.0, WGS84_B + 500.0)).unwrap();
    assert!((np.lat_deg() - 90.0).abs() < 1e-12);
    assert!((np.height_m - 500.0).abs() < 1e-9);

    let sp = ecef_to_geodetic(Vec3::new(0.0, 0.0, -(WGS84_B - 123.0))).unwrap();
    assert!((sp.lat_deg() + 90.0).abs() < 1e-12);
    assert!((sp.height_m + 123.0).abs() < 1e-9);

    // R_ENU orthogonality and right-handedness
    let r = enu_rotation_matrix(59.7366_f64.to_radians(), 10.3679_f64.to_radians());
    for i in 0..3 {
        for j in 0..3 {
            let dot = r[i][0] * r[j][0] + r[i][1] * r[j][1] + r[i][2] * r[j][2];
            assert!((dot - if i == j { 1.0 } else { 0.0 }).abs() < 1e-15);
        }
    }
    let det = r[0][0] * (r[1][1] * r[2][2] - r[1][2] * r[2][1])
        - r[0][1] * (r[1][0] * r[2][2] - r[1][2] * r[2][0])
        + r[0][2] * (r[1][0] * r[2][1] - r[1][1] * r[2][0]);
    assert!((det - 1.0).abs() < 1e-15);

    // Cardinal azimuths & zenith/nadir elevations at Oslo
    let oslo = ReferencePoint::from_geodetic(Geodetic::from_degrees(59.7366, 10.3679, 250.0)).unwrap();
    let e_hat = Vec3::new(r[0][0], r[0][1], r[0][2]);
    let n_hat = Vec3::new(r[1][0], r[1][1], r[1][2]);
    let u_hat = Vec3::new(r[2][0], r[2][1], r[2][2]);

    assert!(matches!(compute_az_el(oslo.ecef, oslo.ecef), Err(CoordError::ZeroLineOfSight)));
    assert!((compute_az_el(oslo.ecef, oslo.ecef + n_hat.scale(1e6)).unwrap().az_deg() - 0.0).abs() < 1e-9);
    assert!((compute_az_el(oslo.ecef, oslo.ecef + e_hat.scale(1e6)).unwrap().az_deg() - 90.0).abs() < 1e-9);
    assert!((compute_az_el(oslo.ecef, oslo.ecef - n_hat.scale(1e6)).unwrap().az_deg() - 180.0).abs() < 1e-9);
    assert!((compute_az_el(oslo.ecef, oslo.ecef - e_hat.scale(1e6)).unwrap().az_deg() - 270.0).abs() < 1e-9);
    assert!((compute_az_el(oslo.ecef, oslo.ecef + u_hat.scale(2e7)).unwrap().el_deg() - 90.0).abs() < 1e-9);
    assert!((compute_az_el(oslo.ecef, oslo.ecef - u_hat.scale(1e5)).unwrap().el_deg() + 90.0).abs() < 1e-9);

    let zero_enu = ecef_to_enu(oslo.ecef, &oslo).unwrap();
    assert!(zero_enu.norm_3d() < 1e-15);
}

#[test]
fn regression_orbit_kepler_velocity_and_health_integrity() {
    for &e in &[0.0, 1e-8, 0.01, 0.3, 0.75, 0.85, 0.95, 0.99] {
        for &m in &[-1e4, -PI, -1e-4, 0.0, 1e-4, 2.5, PI, 1e4] {
            let ek = solve_kepler(m, e).unwrap();
            let m_wrapped = (m + PI).rem_euclid(TAU) - PI;
            let res = (ek - e * ek.sin() - m_wrapped).abs();
            assert!(res < 1e-11, "Kepler residual {res} for m={m}, e={e}");
        }
    }
    assert!(solve_kepler(0.5, 1.0).is_err());
    assert!(solve_kepler(0.5, -1e-9).is_err());

    let toe = GpsTime::new(2449, SECONDS_PER_WEEK - 30.0).unwrap();
    let eph = GpsEphemeris {
        prn: 12,
        satellite_health: 0,
        toc: toe,
        af0: 1.5e-4,
        af1: -2.0e-12,
        af2: 0.0,
        tgd: -5.0e-9,
        toe,
        sqrt_a: 5153.795_890_81,
        e: 0.015,
        m0: FRAC_PI_2,
        omega: 0.5,
        omega0: 1.0,
        i0: 55.0_f64.to_radians(),
        delta_n: 4.5e-9,
        omega_dot: -8.0e-9,
        idot: 1.0e-10,
        cuc: 0.0,
        cus: 0.0,
        crc: 0.0,
        crs: 0.0,
        cic: 0.0,
        cis: 0.0,
    };

    let p = 21_500_000.0;
    let t_rx = GpsTime::new(2450, 30.0 + p / SPEED_OF_LIGHT + eph.af0).unwrap();
    let state = compute_satellite_state(&eph, t_rx, p).unwrap();

    let a = eph.sqrt_a * eph.sqrt_a;
    let n = (MU_GPS / (a * a * a)).sqrt() + eph.delta_n;
    let tk = t_rx
        .add_seconds(-p / SPEED_OF_LIGHT - state.clock_bias_s)
        .unwrap()
        .diff_seconds(eph.toe);
    let ek = solve_kepler(eph.m0 + n * tk, eph.e).unwrap();
    let expected_r = a * (1.0 - eph.e * ek.cos());
    assert!((state.pos_ecef.norm() - expected_r).abs() < 1e-5);
    assert!((OMEGA_EARTH * eph.toe.tow()).is_finite());

    let bias = satellite_clock_bias(&eph, toe.add_seconds(100.0).unwrap()).unwrap();
    assert!((bias - (1.5e-4 - 2.0e-10)).abs() < 1e-18);

    // Analytical satellite velocity & clock drifts vs central finite differences
    let mut perturbed = eph;
    perturbed.af2 = 1.5e-18;
    perturbed.idot = -3.2e-10;
    perturbed.cuc = 1.2e-6;
    perturbed.cus = -2.4e-6;
    perturbed.crc = 210.5;
    perturbed.crs = -45.2;
    perturbed.cic = 1.8e-7;
    perturbed.cis = -1.1e-7;

    let h = 1e-3;
    let s_mid = compute_satellite_state(&perturbed, t_rx, p).unwrap();
    let s_plus = compute_satellite_state(&perturbed, t_rx.add_seconds(h).unwrap(), p).unwrap();
    let s_minus = compute_satellite_state(&perturbed, t_rx.add_seconds(-h).unwrap(), p).unwrap();

    let vel_fd = (s_plus.pos_ecef - s_minus.pos_ecef).scale(1.0 / (2.0 * h));
    assert!((s_mid.vel_ecef - vel_fd).norm() < 1e-4);
    let speed = s_mid.vel_ecef.norm();
    assert!(speed > 2_500.0 && speed < 4_500.0);

    let rel_drift_fd = (s_plus.relativistic_clock_s - s_minus.relativistic_clock_s) / (2.0 * h);
    assert!((s_mid.relativistic_clock_drift_s_per_s - rel_drift_fd).abs() < 1e-14);

    let clk_drift_fd = (s_plus.clock_bias_s - s_minus.clock_bias_s) / (2.0 * h);
    assert!((s_mid.clock_drift_s_per_s - clk_drift_fd).abs() < 1e-15);

    // Health integrity safeguard (no fallback to older healthy ephemeris)
    let mut bad = eph;
    bad.satellite_health = 1;
    assert!(matches!(
        compute_satellite_state(&bad, t_rx, p),
        Err(OrbitError::UnhealthySatellite { prn: 12, health_code: 1 })
    ));

    let mut newer_unhealthy = eph;
    newer_unhealthy.toe = toe.add_seconds(5400.0).unwrap();
    newer_unhealthy.toc = newer_unhealthy.toe;
    newer_unhealthy.satellite_health = 1;

    let t_after_outage = toe.add_seconds(6300.0).unwrap();
    assert!(select_ephemeris(&[eph, newer_unhealthy], 12, t_after_outage).is_none());
    assert!(select_ephemeris(&[eph, newer_unhealthy], 12, t_rx).is_some());

    let mut newer_corrupt = eph;
    newer_corrupt.toe = toe.add_seconds(5400.0).unwrap();
    newer_corrupt.sqrt_a = 1e60;
    assert!(select_ephemeris(&[eph, newer_corrupt], 12, t_after_outage).is_none());

    // Exact -7200 s boundary with light-travel margin
    let t_rx_boundary = toe.add_seconds(-7200.0).unwrap();
    let eph_list = [eph];
    let selected = select_ephemeris(&eph_list, 12, t_rx_boundary).unwrap();
    assert!(compute_satellite_state(selected, t_rx_boundary, p).is_ok());

    assert!(matches!(
        compute_satellite_state(&eph, toe.add_seconds(7205.0).unwrap(), p),
        Err(OrbitError::EphemerisExpired { prn: 12, .. })
    ));

    // ENU -> ECEF inverse round-trip (ANTENNA: DELTA H/E/N ARP shift)
    let oslo_marker = ReferencePoint::from_ecef(Vec3::new(3_169_982.1455, 579_956.5934, 5_485_936.4657)).unwrap();
    let antenna_delta = Enu::new(0.0130, 0.0170, 5.4960);
    let arp_ecef = enu_to_ecef(antenna_delta, &oslo_marker).unwrap();
    let recovered = ecef_to_enu(arp_ecef, &oslo_marker).unwrap();
    assert!((recovered.east_m - antenna_delta.east_m).abs() < 1e-9);
    assert!((recovered.north_m - antenna_delta.north_m).abs() < 1e-9);
    assert!((recovered.up_m - antenna_delta.up_m).abs() < 1e-9);
    assert!(matches!(
        enu_to_ecef(Enu::new(f64::NAN, 0.0, 0.0), &oslo_marker),
        Err(CoordError::NonFiniteInput { .. })
    ));
}

#[test]
fn regression_rinex_obs_and_multi_gnss_nav() {
    assert_eq!(parse_rinex_float("   "), None);
    assert!((parse_rinex_float(" -1.234567890123D-04").unwrap() + 1.234567890123e-4).abs() < 1e-16);
    assert!((parse_rinex_float("  2.5d+03 ").unwrap() - 2500.0).abs() < 1e-12);
    assert_eq!(parse_rinex_float("NaN"), None);

    let obs_sample = concat!(
        "     3.04           OBSERVATION DATA    M: Mixed            RINEX VERSION / TYPE\n",
        "  3149785.9652   598260.8822  5495348.4927                  APPROX POSITION XYZ \n",
        "        5.4960        0.0130        0.0170                  ANTENNA: DELTA H/E/N\n",
        "G   14 L1C D1C S1C C2W L2W D2W S2W C2L L2L D2L S2L C5Q L5Q  SYS / # / OBS TYPES \n",
        "       C1C                                                  SYS / # / OBS TYPES \n",
        "R    2 C1C L1C                                              SYS / # / OBS TYPES \n",
        "                                                            END OF HEADER       \n",
        ">                              4  2\n",
        "                            SPECIAL EVENT COMMENT 1         COMMENT\n",
        "                            SPECIAL EVENT COMMENT 2         COMMENT\n",
        "> 2026 12 20 00 00 00.0000000  0  4\n",
        "R01  21111111.123\n",
        "E02  22222222.456\n",
        "G05  100.000         200.000         300.000\n",
        "G12  1.000           2.000           3.000           4.000           5.000           6.000           7.000           8.000           9.000           10.000          11.000          12.000          13.000          21456789.125  7\n",
    );

    let obs = parse_observation_str(obs_sample).unwrap();
    let approx = obs.approx_position_ecef.unwrap();
    assert!((approx.x - 3_149_785.9652).abs() < 1e-4);
    let delta = obs.antenna_delta_enu.unwrap();
    assert!((delta.up_m - 5.4960).abs() < 1e-9);
    assert!((delta.east_m - 0.0130).abs() < 1e-9);
    assert!((delta.north_m - 0.0170).abs() < 1e-9);
    assert_eq!(obs.epochs.len(), 1);
    assert_eq!(obs.epochs[0].time, GpsTime::new(2450, 0.0).unwrap());
    assert_eq!(obs.epochs[0].observations.len(), 1);
    assert_eq!(obs.epochs[0].observations[0].prn, 12);
    assert!((obs.epochs[0].observations[0].pseudorange_c1c_m - 21_456_789.125).abs() < 1e-6);

    let nav_sample = concat!(
        "     3.04           N: GNSS NAV DATA    M: Mixed            RINEX VERSION / TYPE\n",
        "                                                            END OF HEADER       \n",
        "R01 2026 12 20 00 15 00-1.000000000000D-04 0.000000000000D+00 0.000000000000D+00\n",
        "     1.000000000000D+04 0.000000000000D+00 0.000000000000D+00 0.000000000000D+00\n",
        "     2.000000000000D+04 0.000000000000D+00 0.000000000000D+00 0.000000000000D+00\n",
        "     1.500000000000D+04 0.000000000000D+00 0.000000000000D+00 0.000000000000D+00\n",
        "S23 2026 12 20 00 00 00 0.000000000000D+00 0.000000000000D+00 0.000000000000D+00\n",
        "     0.000000000000D+00 0.000000000000D+00 0.000000000000D+00 0.000000000000D+00\n",
        "     0.000000000000D+00 0.000000000000D+00 0.000000000000D+00 0.000000000000D+00\n",
        "     0.000000000000D+00 0.000000000000D+00 0.000000000000D+00 0.000000000000D+00\n",
        "E05 2026 12 20 00 00 00 0.000000000000D+00 0.000000000000D+00 0.000000000000D+00\n",
        "     0.000000000000D+00 0.000000000000D+00 0.000000000000D+00 0.000000000000D+00\n",
        "     0.000000000000D+00 0.000000000000D+00 0.000000000000D+00 0.000000000000D+00\n",
        "     0.000000000000D+00 0.000000000000D+00 0.000000000000D+00 0.000000000000D+00\n",
        "     0.000000000000D+00 0.000000000000D+00 0.000000000000D+00 0.000000000000D+00\n",
        "     0.000000000000D+00 0.000000000000D+00 0.000000000000D+00 0.000000000000D+00\n",
        "     0.000000000000D+00 0.000000000000D+00 0.000000000000D+00 0.000000000000D+00\n",
        "     0.000000000000D+00\n",
        "G12 2026 12 20 00 00 00-1.500000000000D-04 2.000000000000D-12 0.000000000000D+00\n",
        "     5.200000000000D+01 1.000000000000D+01 4.500000000000D-09 1.000000000000D+00\n",
        "     1.000000000000D-06 1.000000000000D-02 2.000000000000D-06 5.153795890810D+03\n",
        "     0.000000000000D+00 1.000000000000D-07 5.000000000000D-01-1.000000000000D-07\n",
        "     9.600000000000D-01 2.000000000000D+02 3.000000000000D-01-8.000000000000D-09\n",
        "     1.000000000000D-10 1.000000000000D+00 2.450000000000D+03 0.000000000000D+00\n",
        "     2.000000000000D+00 0.000000000000D+00-5.000000000000D-09 5.200000000000D+01\n",
        "     0.000000000000D+00\n",
    );

    let ephs = parse_navigation_str(nav_sample).unwrap();
    assert_eq!(ephs.len(), 1);
    let eph = &ephs[0];
    assert_eq!(eph.prn, 12);
    assert_eq!(eph.satellite_health, 0);
    assert_eq!(eph.toe, GpsTime::new(2450, 0.0).unwrap());
    assert!((eph.sqrt_a - 5153.795_890_81).abs() < 1e-9);
    assert!((eph.af0 + 1.5e-4).abs() < 1e-16);
    assert!((eph.tgd + 5.0e-9).abs() < 1e-18);

    let sat = compute_satellite_state(
        eph,
        obs.epochs[0].time,
        obs.epochs[0].observations[0].pseudorange_c1c_m,
    )
    .unwrap();
    let r = sat.pos_ecef.norm();
    assert!(r > 25_000_000.0 && r < 28_000_000.0);

    let rinex2 = concat!(
        "     2.11           OBSERVATION DATA    M (MIXED)           RINEX VERSION / TYPE\n",
        "                                                            END OF HEADER       \n",
    );
    assert!(matches!(
        parse_observation_str(rinex2),
        Err(RinexError::UnsupportedVersion { .. })
    ));

    let glo_obs = concat!(
        "     3.04           OBSERVATION DATA    M: Mixed            RINEX VERSION / TYPE\n",
        "  2026    12    20    00    00    0.0000000     GLO         TIME OF FIRST OBS   \n",
        "G    1 C1C                                                  SYS / # / OBS TYPES \n",
        "                                                            END OF HEADER       \n",
    );
    assert!(matches!(
        parse_observation_str(glo_obs),
        Err(RinexError::UnsupportedTimeSystem { ref system }) if system == "GLO"
    ));

    let nav_305 = concat!(
        "     3.05           N: GNSS NAV DATA    M: Mixed            RINEX VERSION / TYPE\n",
        "                                                            END OF HEADER       \n",
        "R01 2026 12 20 00 15 00-1.000000000000D-04 0.000000000000D+00 0.000000000000D+00\n",
        "     1.000000000000D+04 0.000000000000D+00 0.000000000000D+00 0.000000000000D+00\n",
        "     2.000000000000D+04 0.000000000000D+00 0.000000000000D+00 0.000000000000D+00\n",
        "     1.500000000000D+04 0.000000000000D+00 0.000000000000D+00 0.000000000000D+00\n",
        "     0.000000000000D+00 1.000000000000D+00 0.000000000000D+00 0.000000000000D+00\n",
        "G12 2026 12 20 00 00 00-1.500000000000D-04 2.000000000000D-12 0.000000000000D+00\n",
        "     5.200000000000D+01 1.000000000000D+01 4.500000000000D-09 1.000000000000D+00\n",
        "     1.000000000000D-06 1.000000000000D-02 2.000000000000D-06 5.153795890810D+03\n",
        "     0.000000000000D+00 1.000000000000D-07 5.000000000000D-01-1.000000000000D-07\n",
        "     9.600000000000D-01 2.000000000000D+02 3.000000000000D-01-8.000000000000D-09\n",
        "     1.000000000000D-10 1.000000000000D+00 2.450000000000D+03 0.000000000000D+00\n",
        "     2.000000000000D+00 0.000000000000D+00-5.000000000000D-09 5.200000000000D+01\n",
        "     0.000000000000D+00\n",
    );
    let ephs_305 = parse_navigation_str(nav_305).unwrap();
    assert_eq!(ephs_305.len(), 1);
    assert_eq!(ephs_305[0].prn, 12);
}

// ===========================================================================
// 2. Physics & Atmosphere: Sagnac, Relativity, Ionosphere-Free, Troposphere
// ===========================================================================

#[test]
fn regression_phase2_constants_match_primary_definitions() {
    assert_eq!(GPS_L1_FREQ_HZ, 154.0 * 10.23e6);
    assert_eq!(GPS_L2_FREQ_HZ, 120.0 * 10.23e6);

    let derived_f = -2.0 * MU_GPS.sqrt() / (SPEED_OF_LIGHT * SPEED_OF_LIGHT);
    assert!((RELATIVITY_F - derived_f).abs() < 1e-18);
}

#[test]
fn regression_sagnac_invariants_direction_and_boundaries() {
    let sat = Vec3::new(15_234_567.89, -18_765_432.10, 11_111_222.33);
    let r_orig = sat.norm();

    assert_eq!(apply_sagnac_rotation(sat, 0.0).unwrap(), sat);

    for &tau in &[1e-9, 0.067, 0.085, 1.0, 3600.0, 86_400.0, 1e6] {
        let rot = apply_sagnac_rotation(sat, tau).unwrap();
        assert_eq!(rot.z, sat.z);
        assert!((rot.norm() - r_orig).abs() < 1e-7);
    }

    let sat_y = Vec3::new(0.0, 26_560_000.0, 0.0);
    let rot_y = apply_sagnac_rotation(sat_y, 0.070).unwrap();
    let expected_dx = 26_560_000.0 * (OMEGA_EARTH * 0.070).sin();
    assert!(rot_y.x > 130.0 && rot_y.x < 140.0);
    assert!((rot_y.x - expected_dx).abs() < 1e-9);
    assert!(rot_y.y < sat_y.y);

    let sidereal_day_s = TAU / OMEGA_EARTH;
    assert!(apply_sagnac_rotation(sat, sidereal_day_s).unwrap().distance(sat) < 1e-6);

    assert!(matches!(apply_sagnac_rotation(sat, -1e-15), Err(CorrectionError::InvalidTravelTime { .. })));
    assert!(matches!(apply_sagnac_rotation(sat, f64::NAN), Err(CorrectionError::InvalidTravelTime { .. })));
    assert!(matches!(apply_sagnac_rotation(sat, f64::INFINITY), Err(CorrectionError::InvalidTravelTime { .. })));
    assert!(matches!(apply_sagnac_rotation(Vec3::new(f64::NAN, 0.0, 0.0), 0.07), Err(CorrectionError::NonFiniteInput { .. })));

    let tau_45_deg = std::f64::consts::FRAC_PI_4 / OMEGA_EARTH;
    assert!(matches!(
        apply_sagnac_rotation(Vec3::new(1.5e308, 1.5e308, 0.0), tau_45_deg),
        Err(CorrectionError::NonFiniteInput { .. })
    ));
}

#[test]
fn regression_relativistic_clock_correction() {
    let sqrt_a = 5153.795_890_81;

    let zero_circ = relativistic_clock_correction(0.0, sqrt_a, FRAC_PI_2).unwrap();
    assert_eq!(zero_circ, 0.0);
    assert!(!zero_circ.is_sign_negative());

    let zero_perigee = relativistic_clock_correction(0.01, sqrt_a, 0.0).unwrap();
    assert_eq!(zero_perigee, 0.0);
    assert!(!zero_perigee.is_sign_negative());

    assert!(relativistic_clock_correction(0.01, sqrt_a, PI).unwrap().abs() < 1e-22);

    let dt_pos = relativistic_clock_correction(0.01, sqrt_a, FRAC_PI_2).unwrap();
    assert!(dt_pos < 0.0);
    assert!((dt_pos * SPEED_OF_LIGHT - (-6.864_5)).abs() < 0.01);

    let dt_neg = relativistic_clock_correction(0.01, sqrt_a, -FRAC_PI_2).unwrap();
    assert!((dt_pos + dt_neg).abs() < 1e-22);

    assert!(matches!(relativistic_clock_correction(-1e-12, sqrt_a, 1.0), Err(CorrectionError::InvalidOrbitalParameter { .. })));
    assert!(matches!(relativistic_clock_correction(1.0, sqrt_a, 1.0), Err(CorrectionError::InvalidOrbitalParameter { .. })));
    assert!(matches!(relativistic_clock_correction(0.01, 0.0, 1.0), Err(CorrectionError::InvalidOrbitalParameter { .. })));
    assert!(matches!(relativistic_clock_correction(0.01, -5000.0, 1.0), Err(CorrectionError::InvalidOrbitalParameter { .. })));
    assert!(matches!(relativistic_clock_correction(0.01, sqrt_a, f64::NAN), Err(CorrectionError::NonFiniteInput { .. })));
}

#[test]
fn regression_ionosphere_free_cancellation_and_edge_cases() {
    let true_range_m = 21_456_789.123_456;
    assert_eq!(ionosphere_free_pseudorange(true_range_m, true_range_m).unwrap(), true_range_m);

    let gamma = (GPS_L1_FREQ_HZ / GPS_L2_FREQ_HZ).powi(2);
    for &iono_l1_m in &[5.0, 25.0, 150.0] {
        let p1 = true_range_m + iono_l1_m;
        let p2 = true_range_m + gamma * iono_l1_m;
        let p_if = ionosphere_free_pseudorange(p1, p2).unwrap();
        assert!((p_if - true_range_m).abs() < 1e-8);
    }

    assert!(matches!(ionosphere_free_pseudorange(0.0, 20_000_000.0), Err(CorrectionError::InvalidPseudorange { .. })));
    assert!(matches!(ionosphere_free_pseudorange(20_000_000.0, -10.0), Err(CorrectionError::InvalidPseudorange { .. })));
    assert!(matches!(ionosphere_free_pseudorange(f64::NAN, 20_000_000.0), Err(CorrectionError::InvalidPseudorange { .. })));
    assert!(matches!(ionosphere_free_pseudorange(20_000_000.0, 40_000_000.0), Err(CorrectionError::NonPositiveIonosphereFreeResult { .. })));
}

#[test]
fn regression_saastamoinen_physics_continuity_and_adversarial_bounds() {
    let sea_level = Geodetic::from_degrees(45.0, 0.0, 0.0);
    let ztd_sea = saastamoinen_delay(sea_level, FRAC_PI_2).unwrap();
    assert!((2.30..=2.50).contains(&ztd_sea));

    let oslo = Geodetic::from_degrees(59.7366, 10.3679, 221.5);
    assert!((2.25..=2.45).contains(&saastamoinen_delay(oslo, FRAC_PI_2).unwrap()));
    assert!((4.50..=5.00).contains(&saastamoinen_delay(oslo, 30.0_f64.to_radians()).unwrap()));
    assert!((12.5..=14.0).contains(&saastamoinen_delay(oslo, 10.0_f64.to_radians()).unwrap()));

    let dead_sea = Geodetic::from_degrees(31.5, 35.5, -430.0);
    let ztd_dead_sea = saastamoinen_delay(dead_sea, FRAC_PI_2).unwrap();
    assert!(ztd_dead_sea > ztd_sea && ztd_dead_sea < 2.8);

    let everest = Geodetic::from_degrees(27.99, 86.92, 8_849.0);
    assert!((0.65..=0.95).contains(&saastamoinen_delay(everest, FRAC_PI_2).unwrap()));

    let heights = [
        MIN_TROPO_HEIGHT_M,
        -430.0,
        0.0,
        221.5,
        5_000.0,
        15_000.0,
        28_945.0,
        28_947.0,
        38_415.0,
        44_331.0,
        44_333.0,
        100_000.0,
    ];
    let mut prev = f64::INFINITY;
    for &h in &heights {
        let d = saastamoinen_delay(Geodetic::from_degrees(60.0, 10.0, h), FRAC_PI_2).unwrap();
        assert!(d.is_finite() && d >= 0.0 && d <= prev);
        prev = d;
    }
    assert_eq!(saastamoinen_delay(Geodetic::from_degrees(60.0, 10.0, 45_000.0), FRAC_PI_2).unwrap(), 0.0);

    let d_before_100k = saastamoinen_delay(Geodetic::from_degrees(60.0, 10.0, 28_945.0), FRAC_PI_2).unwrap();
    let d_after_100k = saastamoinen_delay(Geodetic::from_degrees(60.0, 10.0, 28_947.0), FRAC_PI_2).unwrap();
    assert!((d_before_100k - d_after_100k).abs() < 1e-3);

    let d_near_cutoff = saastamoinen_delay(Geodetic::from_degrees(60.0, 10.0, 44_331.0), FRAC_PI_2).unwrap();
    assert!(d_near_cutoff < 1e-6);

    let elevations_deg = [90.0_f64, 60.0, 30.0, 10.0, 2.0, 0.0];
    let mut prev_el_delay = 0.0;
    for &el_deg in &elevations_deg {
        let d = saastamoinen_delay(oslo, el_deg.to_radians()).unwrap();
        assert!(d.is_finite() && d > prev_el_delay);
        prev_el_delay = d;
    }
    assert!(prev_el_delay < 60.0);

    assert!(matches!(saastamoinen_delay(Geodetic::from_degrees(60.0, 10.0, -1_500.01), FRAC_PI_2), Err(TroposphereError::HeightOutOfRange { .. })));
    assert!(matches!(saastamoinen_delay(Geodetic::from_degrees(60.0, 10.0, -1_000_000.0), FRAC_PI_2), Err(TroposphereError::HeightOutOfRange { .. })));
    assert!(matches!(saastamoinen_delay(oslo, -1e-9), Err(TroposphereError::ElevationOutOfRange { .. })));
    assert!(matches!(saastamoinen_delay(oslo, 91.0_f64.to_radians()), Err(TroposphereError::ElevationOutOfRange { .. })));
    assert!(matches!(saastamoinen_delay(Geodetic::from_degrees(91.0, 10.0, 0.0), FRAC_PI_2), Err(TroposphereError::LatitudeOutOfRange { .. })));
    assert!(matches!(saastamoinen_delay(Geodetic::new(f64::NAN, 0.0, 0.0), FRAC_PI_2), Err(TroposphereError::NonFiniteInput { .. })));
}

#[test]
fn regression_elevation_weights_wls_bounds() {
    assert!((elevation_weight(FRAC_PI_2).unwrap() - 1.0).abs() < 1e-15);
    assert!((elevation_weight(30.0_f64.to_radians()).unwrap() - 0.25).abs() < 1e-15);
    assert_eq!(elevation_weight(0.0).unwrap(), MIN_ELEVATION_WEIGHT);
    assert_eq!(elevation_weight(0.1_f64.to_radians()).unwrap(), MIN_ELEVATION_WEIGHT);

    let mut prev = 0.0;
    for el_deg in [1, 5, 10, 20, 45, 70, 90] {
        let w = elevation_weight((el_deg as f64).to_radians()).unwrap();
        assert!(w > prev && w <= 1.0);
        prev = w;
    }

    assert!(matches!(elevation_weight(-1e-9), Err(TroposphereError::ElevationOutOfRange { .. })));
    assert!(matches!(elevation_weight(91.0_f64.to_radians()), Err(TroposphereError::ElevationOutOfRange { .. })));
    assert!(matches!(elevation_weight(f64::NAN), Err(TroposphereError::NonFiniteInput { .. })));
}

// ===========================================================================
// 3. Solver: 4x4 matrix inversion, Gauss-Newton SPP, degeneracy, elevation mask
// ===========================================================================

#[test]
fn regression_invert_4x4_pivoting_and_singularity() {
    let perm = [
        [0.0, 1.0, 0.0, 0.0],
        [0.0, 0.0, 1.0, 0.0],
        [0.0, 0.0, 0.0, 1.0],
        [1.0, 0.0, 0.0, 0.0],
    ];
    let inv = invert_4x4(perm).unwrap();
    for r in 0..4 {
        for c in 0..4 {
            let prod: f64 = (0..4).map(|k| perm[r][k] * inv[k][c]).sum();
            assert!((prod - if r == c { 1.0 } else { 0.0 }).abs() < 1e-14);
        }
    }

    let mat = [
        [4.0, 1.0, 0.5, -0.2],
        [1.0, 3.5, -0.3, 0.4],
        [0.5, -0.3, 5.0, 0.1],
        [-0.2, 0.4, 0.1, 8.0],
    ];
    let inv_m = invert_4x4(mat).unwrap();
    for r in 0..4 {
        for c in 0..4 {
            let prod: f64 = (0..4).map(|k| mat[r][k] * inv_m[k][c]).sum();
            assert!((prod - if r == c { 1.0 } else { 0.0 }).abs() < 1e-14);
        }
    }

    let singular = [
        [1.0, 2.0, 3.0, 4.0],
        [5.0, 6.0, 7.0, 8.0],
        [2.0, 1.0, 0.0, 3.0],
        [6.0, 8.0, 10.0, 12.0],
    ];
    assert!(matches!(invert_4x4(singular), Err(SolverError::SingularGeometry { .. })));

    let mut bad = mat;
    bad[2][1] = f64::NAN;
    assert!(matches!(invert_4x4(bad), Err(SolverError::InvalidInput { .. })));
}

#[test]
fn regression_spp_exact_recovery_from_earth_center() {
    let cases = [
        (Geodetic::from_degrees(59.7366, 10.3679, 250.0), 123_456.789),
        (Geodetic::from_degrees(78.9296, 11.8653, 84.3), 300_000_000.0),
        (Geodetic::from_degrees(69.6627, 18.9383, 132.5), -5_000_000.0),
    ];

    let geometry = [
        (1, 15.0, 25.0, 22_000_000.0, 1.2e-4),
        (3, 75.0, 55.0, 20_800_000.0, -3.4e-5),
        (7, 130.0, 35.0, 21_500_000.0, 5.1e-5),
        (11, 195.0, 70.0, 20_300_000.0, -8.9e-5),
        (14, 245.0, 20.0, 23_100_000.0, 2.2e-4),
        (19, 305.0, 45.0, 21_200_000.0, -1.5e-4),
        (24, 350.0, 80.0, 20_200_000.0, 4.0e-5),
        (31, 105.0, 15.0, 23_800_000.0, -6.0e-5),
    ];

    for &(true_geo, true_clock_bias_m) in &cases {
        let true_ecef = geodetic_to_ecef(true_geo).unwrap();
        let sats: Vec<SatelliteState> = geometry
            .iter()
            .map(|&(prn, az, el, rng, clk)| {
                satellite_at_az_el(prn, true_geo, true_ecef, az, el, rng, clk)
            })
            .collect();

        let prs: Vec<f64> = sats
            .iter()
            .map(|s| s.pos_ecef.distance(true_ecef) + true_clock_bias_m - SPEED_OF_LIGHT * s.clock_bias_s)
            .collect();

        let sol = solve_single_point_positioning(&sats, &prs, Vec3::zero()).unwrap();
        assert!(sol.iterations <= 8);
        assert_eq!(sol.satellites_used, sats.len());
        assert!(sol.pos_ecef.distance(true_ecef) < 1e-6);
        assert!((sol.clock_bias_m - true_clock_bias_m).abs() < 1e-6);
        for &res in &sol.residuals_m {
            assert!(res.abs() < 1e-6);
        }
        for r in 0..4 {
            for c in 0..4 {
                assert!((sol.q_ecef[r][c] - sol.q_ecef[c][r]).abs() < 1e-12);
            }
        }
    }
}

#[test]
fn regression_spp_least_squares_orthogonality_with_noise() {
    let oslo_geo = Geodetic::from_degrees(59.7366, 10.3679, 250.0);
    let oslo_ecef = geodetic_to_ecef(oslo_geo).unwrap();
    let true_bias = 50_000.0;

    let geometry = [
        (1, 10.0, 25.0, 22_000_000.0, 3.2),
        (2, 60.0, 50.0, 21_000_000.0, -2.5),
        (5, 115.0, 30.0, 21_800_000.0, 4.1),
        (9, 175.0, 65.0, 20_400_000.0, -1.8),
        (12, 230.0, 40.0, 21_300_000.0, -3.7),
        (17, 290.0, 55.0, 20_900_000.0, 2.9),
        (22, 340.0, 75.0, 20_250_000.0, -1.1),
        (28, 145.0, 20.0, 22_900_000.0, -1.1),
    ];

    let sats: Vec<SatelliteState> = geometry
        .iter()
        .map(|&(prn, az, el, rng, _)| satellite_at_az_el(prn, oslo_geo, oslo_ecef, az, el, rng, 0.0))
        .collect();
    let prs: Vec<f64> = sats
        .iter()
        .zip(geometry.iter())
        .map(|(s, &(_, _, _, _, noise))| s.pos_ecef.distance(oslo_ecef) + true_bias + noise)
        .collect();

    let sol = solve_single_point_positioning(&sats, &prs, Vec3::zero()).unwrap();

    let mut ht_r = [0.0_f64; 4];
    for (s, &res) in sats.iter().zip(sol.residuals_m.iter()) {
        let diff = s.pos_ecef - sol.pos_ecef;
        let rng = diff.norm();
        let h = [-diff.x / rng, -diff.y / rng, -diff.z / rng, 1.0];
        for k in 0..4 {
            ht_r[k] += h[k] * res;
        }
    }
    for &val in &ht_r {
        assert!(val.abs() < 1e-4);
    }
}

#[test]
fn regression_spp_degenerate_geometries_and_errors() {
    let oslo_geo = Geodetic::from_degrees(59.7366, 10.3679, 250.0);
    let oslo_ecef = geodetic_to_ecef(oslo_geo).unwrap();

    let three_sats: Vec<SatelliteState> = [10.0, 130.0, 250.0]
        .iter()
        .enumerate()
        .map(|(i, &az)| satellite_at_az_el((i + 1) as u8, oslo_geo, oslo_ecef, az, 45.0, 21e6, 0.0))
        .collect();
    let three_prs = vec![21e6; 3];
    assert!(matches!(
        solve_single_point_positioning(&three_sats, &three_prs, oslo_ecef),
        Err(SolverError::InsufficientSatellites { available: 3, required: 4 })
    ));

    let cone_sats: Vec<SatelliteState> = [0.0, 90.0, 180.0, 270.0]
        .iter()
        .enumerate()
        .map(|(i, &az)| satellite_at_az_el((i + 1) as u8, oslo_geo, oslo_ecef, az, 45.0, 21e6, 0.0))
        .collect();
    let cone_prs = vec![21e6; 4];
    assert!(matches!(
        solve_single_point_positioning(&cone_sats, &cone_prs, oslo_ecef),
        Err(SolverError::SingularGeometry { .. })
    ));

    let bad_prs = vec![21e6, f64::NAN, 21e6, 21e6];
    assert!(matches!(
        solve_single_point_positioning(&cone_sats, &bad_prs, oslo_ecef),
        Err(SolverError::InvalidInput { .. })
    ));
    assert!(matches!(
        solve_single_point_positioning(&cone_sats, &three_prs, oslo_ecef),
        Err(SolverError::InvalidInput { .. })
    ));
}

#[test]
fn regression_solve_epoch_elevation_mask_filters_low_multipath() {
    let oslo_geo = Geodetic::from_degrees(59.7366, 10.3679, 250.0);
    let oslo_ecef = geodetic_to_ecef(oslo_geo).unwrap();
    let t0 = GpsTime::new(2450, 0.0).unwrap();

    let mut ephemerides = Vec::new();
    let orbit_angles: [(f64, f64); 12] = [
        (0.0, 50.0), (60.0, 70.0), (120.0, 60.0), (180.0, 80.0),
        (240.0, 40.0), (300.0, 65.0), (30.0, 10.0), (90.0, 15.0),
        (150.0, 120.0), (210.0, 110.0), (270.0, 130.0), (330.0, 95.0),
    ];
    for (idx, &(omega0_deg, m0_deg)) in orbit_angles.iter().enumerate() {
        ephemerides.push(GpsEphemeris {
            prn: (idx + 1) as u8,
            satellite_health: 0,
            toc: t0,
            af0: 1e-5 * (idx as f64 + 1.0),
            af1: 0.0,
            af2: 0.0,
            tgd: 0.0,
            toe: t0,
            sqrt_a: 5153.795_890_81,
            e: 0.005,
            m0: m0_deg.to_radians(),
            omega: 0.0,
            omega0: omega0_deg.to_radians(),
            i0: 55.0_f64.to_radians(),
            delta_n: 0.0,
            omega_dot: 0.0,
            idot: 0.0,
            cuc: 0.0,
            cus: 0.0,
            crc: 0.0,
            crs: 0.0,
            cic: 0.0,
            cis: 0.0,
        });
    }

    let mut observations = Vec::new();
    let mut expected_high_count = 0usize;

    for eph in &ephemerides {
        let mut pr = 22_000_000.0;
        for _ in 0..3 {
            let st = compute_satellite_state(eph, t0, pr).unwrap();
            pr = st.pos_ecef.distance(oslo_ecef) - SPEED_OF_LIGHT * st.clock_bias_s;
        }
        let st = compute_satellite_state(eph, t0, pr).unwrap();
        let look = compute_az_el(oslo_ecef, st.pos_ecef).unwrap();
        if look.el_deg() >= 10.0 {
            expected_high_count += 1;
            observations.push(SatelliteObservation {
                prn: eph.prn,
                pseudorange_c1c_m: pr,
                pseudorange_l2_m: None,
                doppler_d1c_hz: None,
                snr_s1c_dbhz: None,
            });
        } else if look.el_deg() > 0.0 {
            observations.push(SatelliteObservation {
                prn: eph.prn,
                pseudorange_c1c_m: pr + 500.0,
                pseudorange_l2_m: None,
                doppler_d1c_hz: None,
                snr_s1c_dbhz: None,
            });
        }
    }

    assert!(expected_high_count >= 4);
    let epoch = ObservationEpoch { time: t0, epoch_flag: 0, observations };
    let config = SolverConfig {
        initial_position_ecef: Vec3::zero(),
        elevation_mask_deg: 10.0,
        ..SolverConfig::phase1_bare()
    };
    let sol = solve_epoch(&epoch, &ephemerides, &config).unwrap();
    assert_eq!(sol.satellites_used, expected_high_count);
    assert!(sol.pos_ecef.distance(oslo_ecef) < 1e-4);
}

// ===========================================================================
// 4. Metrics: DOP trace invariance, overflow-safe RMSE, percentile, CSV
// ===========================================================================

#[test]
fn regression_dop_trace_invariance_and_bounds() {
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
        Geodetic::from_degrees(59.7366, 10.3679, 250.0),
        Geodetic::from_degrees(78.9296, 11.8653, 84.3),
        Geodetic::from_degrees(-89.9, -179.5, 1000.0),
    ];

    for &loc in &locations {
        let dop = compute_dop(q_ecef, loc).unwrap();
        assert!((dop.pdop - expected_pdop).abs() < 1e-14);
        assert!((dop.tdop - expected_tdop).abs() < 1e-14);
        assert!((dop.gdop - expected_gdop).abs() < 1e-14);
        assert!((dop.hdop.hypot(dop.vdop) - dop.pdop).abs() < 1e-14);
    }

    let mut bad_neg = q_ecef;
    bad_neg[3][3] = -0.1;
    assert!(matches!(compute_dop(bad_neg, locations[1]), Err(MetricsError::InvalidCofactorMatrix { .. })));

    let overflow_q = [
        [1e308, 0.0, 0.0, 0.0],
        [0.0, 1e308, 0.0, 0.0],
        [0.0, 0.0, 1e308, 0.0],
        [0.0, 0.0, 0.0, 1e308],
    ];
    assert!(matches!(compute_dop(overflow_q, locations[1]), Err(MetricsError::InvalidCofactorMatrix { .. })));

    let mut nan_q = q_ecef;
    nan_q[0][1] = f64::NAN;
    assert!(matches!(compute_dop(nan_q, locations[1]), Err(MetricsError::InvalidCofactorMatrix { .. })));
}

#[test]
fn regression_rmse_and_percentile_edge_cases() {
    assert!((rmse(&[1e200, -1e200]).unwrap() - 1e200).abs() / 1e200 < 1e-15);
    assert!((rmse(&[1e-200, -1e-200]).unwrap() - 1e-200).abs() / 1e-200 < 1e-15);
    assert_eq!(rmse(&[0.0, 0.0, 0.0]).unwrap(), 0.0);
    assert!((rmse(&[3.0, -4.0]).unwrap() - (12.5_f64).sqrt()).abs() < 1e-15);

    assert!(matches!(rmse(&[]), Err(MetricsError::EmptyDataset(_))));
    assert!(matches!(rmse(&[1.0, f64::NAN]), Err(MetricsError::NonFiniteValue(_))));
    assert!(matches!(rmse(&[1.0, f64::INFINITY]), Err(MetricsError::NonFiniteValue(_))));

    let data = [10.0, 40.0, 20.0, 50.0, 30.0];
    assert!((percentile(&data, 0.0).unwrap() - 10.0).abs() < 1e-15);
    assert!((percentile(&data, 50.0).unwrap() - 30.0).abs() < 1e-15);
    assert!((percentile(&data, 95.0).unwrap() - 48.0).abs() < 1e-15);
    assert!((percentile(&data, 100.0).unwrap() - 50.0).abs() < 1e-15);
    assert_eq!(percentile(&[42.0], 95.0).unwrap(), 42.0);

    assert!(matches!(percentile(&data, -0.1), Err(MetricsError::InvalidPercentile { .. })));
    assert!(matches!(percentile(&data, 100.1), Err(MetricsError::InvalidPercentile { .. })));
    assert!(matches!(percentile(&data, f64::NAN), Err(MetricsError::InvalidPercentile { .. })));
    assert!(matches!(percentile(&[], 95.0), Err(MetricsError::EmptyDataset(_))));
    assert!(matches!(percentile(&[1.0, f64::NAN, 3.0], 95.0), Err(MetricsError::NonFiniteValue(_))));
}

#[test]
fn regression_validation_report_and_csv_export() {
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
        enu_error: Some(Enu::new(3.0, 4.0, 12.0)),
        dop,
    };
    let mut rec2 = rec1.clone();
    rec2.time = GpsTime::new(2450, 30.0).unwrap();
    rec2.enu_error = Some(Enu::new(0.0, 0.0, 0.0));

    let report = compute_validation_report(&[rec1.clone(), rec2.clone()], 3).unwrap();
    assert_eq!(report.epochs_total, 3);
    assert_eq!(report.epochs_solved, 2);
    assert_eq!(report.epochs_validated, 2);
    assert!((report.rmse_horizontal_m - (12.5_f64).sqrt()).abs() < 1e-12);
    assert!((report.rmse_3d_m - (84.5_f64).sqrt()).abs() < 1e-12);
    assert!((report.max_3d_m - 13.0).abs() < 1e-12);

    assert!(matches!(compute_validation_report(&[], 0), Err(MetricsError::EmptyDataset(_))));
    let mut bad_rec = rec1.clone();
    bad_rec.enu_error = Some(Enu::new(f64::NAN, 0.0, 0.0));
    assert!(matches!(compute_validation_report(&[bad_rec], 1), Err(MetricsError::NonFiniteValue(_))));

    let tmp_path = std::env::temp_dir().join("nordic_gnss_metrics_regression.csv");
    write_epochs_csv(&tmp_path, &[rec1, rec2]).unwrap();
    let content = std::fs::read_to_string(&tmp_path).unwrap();
    let _ = std::fs::remove_file(&tmp_path);
    let lines: Vec<&str> = content.lines().collect();
    assert_eq!(lines.len(), 3);
    assert!(lines[0].starts_with("week,tow_s,lat_deg"));
    assert_eq!(lines[1].split(',').count(), 14);
}

// ===========================================================================
// 5. Adversarial real-world edge cases
// ===========================================================================

#[test]
fn regression_near_coplanar_geometry_rejected_by_pdop_guard() {
    let oslo_geo = Geodetic::from_degrees(59.7366, 10.3679, 250.0);
    let oslo_ecef = geodetic_to_ecef(oslo_geo).unwrap();

    // 4 satellites nearly on the same elevation cone: pivots stay above 1e-12,
    // but PDOP exceeds MAX_ACCEPTABLE_PDOP (1000.0).
    let sats = [
        satellite_at_az_el(1, oslo_geo, oslo_ecef, 0.0, 45.00, 21e6, 0.0),
        satellite_at_az_el(2, oslo_geo, oslo_ecef, 90.0, 45.02, 21e6, 0.0),
        satellite_at_az_el(3, oslo_geo, oslo_ecef, 180.0, 45.01, 21e6, 0.0),
        satellite_at_az_el(4, oslo_geo, oslo_ecef, 270.0, 45.03, 21e6, 0.0),
    ];
    let prs: Vec<f64> = sats.iter().map(|s| s.pos_ecef.distance(oslo_ecef)).collect();

    let err = solve_single_point_positioning(&sats, &prs, oslo_ecef).unwrap_err();
    assert!(
        matches!(err, SolverError::SingularGeometry { min_pivot } if min_pivot == 0.0),
        "expected PDOP guard (min_pivot == 0.0), got: {err}"
    );
}

#[test]
fn regression_ionosphere_free_missing_l2_and_tgd_modes() {
    let oslo_geo = Geodetic::from_degrees(59.7366, 10.3679, 250.0);
    let oslo_ecef = geodetic_to_ecef(oslo_geo).unwrap();
    let t0 = GpsTime::new(2450, 0.0).unwrap();

    let geometry = [
        (1, 10.0, 25.0, 22_000_000.0, 1.0e-4, -9.0e-9),
        (2, 70.0, 55.0, 20_800_000.0, -3.0e-5, 6.0e-9),
        (3, 135.0, 35.0, 21_500_000.0, 4.0e-5, -1.2e-8),
        (4, 200.0, 70.0, 20_300_000.0, -8.0e-5, 8.0e-9),
        (5, 265.0, 28.0, 22_300_000.0, 2.0e-5, -5.0e-9),
        (6, 325.0, 60.0, 20_600_000.0, -1.0e-5, 1.1e-8),
    ];

    let sats: Vec<SatelliteState> = geometry
        .iter()
        .map(|&(prn, az, el, rng, clk, tgd)| {
            let mut s = satellite_at_az_el(prn, oslo_geo, oslo_ecef, az, el, rng, clk);
            s.tgd_s = tgd;
            s
        })
        .collect();

    // L1-only mode must subtract T_GD from satellite clock bias.
    let true_bias_m = 42_000.0;
    let l1_prs: Vec<f64> = sats
        .iter()
        .map(|s| s.pos_ecef.distance(oslo_ecef) + true_bias_m - SPEED_OF_LIGHT * (s.clock_bias_s - s.tgd_s))
        .collect();
    let l1_cfg = SolverConfig {
        initial_position_ecef: Vec3::zero(),
        elevation_mask_deg: 0.0,
        use_sagnac: false,
        use_relativity: false,
        use_troposphere: false,
        use_ionosphere_free: false,
        klobuchar: None,
        use_elevation_weights: false,
        min_cn0_dbhz: None,
        use_cn0_weights: false,
    };
    let l1_sol = solve_single_point_positioning_with_config(&sats, &l1_prs, &l1_cfg).unwrap();
    assert!(l1_sol.pos_ecef.distance(oslo_ecef) < 1e-4);

    // L1/L2 IF mode must NOT subtract T_GD.
    let if_prs: Vec<f64> = sats
        .iter()
        .map(|s| s.pos_ecef.distance(oslo_ecef) + true_bias_m - SPEED_OF_LIGHT * s.clock_bias_s)
        .collect();
    let if_cfg = SolverConfig {
        use_ionosphere_free: true,
        ..l1_cfg
    };
    let if_sol = solve_single_point_positioning_with_config(&sats, &if_prs, &if_cfg).unwrap();
    assert!(if_sol.pos_ecef.distance(oslo_ecef) < 1e-4);

    // solve_epoch with missing L2 on all but 3 satellites must return InsufficientSatellites.
    let mut ephs = Vec::new();
    let mut obs_only_3_l2 = Vec::new();
    for (idx, &(prn, _, _, _, clk, tgd)) in geometry.iter().enumerate() {
        let eph = GpsEphemeris {
            prn,
            satellite_health: 0,
            toc: t0,
            af0: clk,
            af1: 0.0,
            af2: 0.0,
            tgd,
            toe: t0,
            sqrt_a: 5153.795_890_81,
            e: 0.005,
            m0: (idx as f64 * 50.0).to_radians(),
            omega: 0.0,
            omega0: (idx as f64 * 60.0).to_radians(),
            i0: 55.0_f64.to_radians(),
            delta_n: 0.0,
            omega_dot: 0.0,
            idot: 0.0,
            cuc: 0.0,
            cus: 0.0,
            crc: 0.0,
            crs: 0.0,
            cic: 0.0,
            cis: 0.0,
        };
        ephs.push(eph);
        let l2 = if idx < 3 { Some(22_000_000.0) } else { None };
        obs_only_3_l2.push(SatelliteObservation {
            prn,
            pseudorange_c1c_m: 22_000_000.0,
            pseudorange_l2_m: l2,
            doppler_d1c_hz: None,
            snr_s1c_dbhz: None,
        });
    }
    let epoch = ObservationEpoch {
        time: t0,
        epoch_flag: 0,
        observations: obs_only_3_l2,
    };
    let res = solve_epoch(&epoch, &ephs, &SolverConfig::phase2_full());
    assert!(matches!(res, Err(SolverError::InsufficientSatellites { available: 3, required: 4 })));
}

#[test]
fn regression_rinex_401_doppler_snr_flags_and_utf8_safety() {
    // RINEX 4.01 smartphone-like observation with negative Doppler, negative SNR (ignored),
    // epoch_flag = 1 (power failure), blank default GPS time system, and UTF-8 bytes in comment/line.
    let obs_401 = concat!(
        "     4.01           OBSERVATION DATA    M                   RINEX VERSION / TYPE\n",
        "  2026    12    27    19    00   32.0000000                 TIME OF FIRST OBS   \n",
        "G    3 C1C D1C S1C                                          SYS / # / OBS TYPES \n",
        "Zażółć gęślą jaźń                                           COMMENT             \n",
        "                                                            END OF HEADER       \n",
        "> 2026 12 27 19 00 32.5943609  1  2\n",
        "G07  24923161.77326     -1898.65026        40.80026\n",
        "G08  20728909.99326      1474.70026        -5.00000\n",
    );
    let parsed = parse_observation_str(obs_401).unwrap();
    assert_eq!(parsed.epochs.len(), 1);
    assert_eq!(parsed.epochs[0].epoch_flag, 1);

    // RINEX fields are F14.3 + LLI(1) + SSI(1); e.g. "-1898.65026" -> value "-1898.650", LLI=2, SSI=6.
    let g07 = parsed.epochs[0].observations[0];
    assert_eq!(g07.prn, 7);
    assert!((g07.pseudorange_c1c_m - 24_923_161.773).abs() < 1e-6);
    assert!((g07.doppler_d1c_hz.unwrap() + 1898.650).abs() < 1e-6);
    assert!((g07.snr_s1c_dbhz.unwrap() - 40.800).abs() < 1e-6);

    let g08 = parsed.epochs[0].observations[1];
    assert_eq!(g08.prn, 8);
    assert!((g08.pseudorange_c1c_m - 20_728_909.993).abs() < 1e-6);
    assert!((g08.doppler_d1c_hz.unwrap() - 1474.700).abs() < 1e-6);
    assert_eq!(g08.snr_s1c_dbhz, None);

    // Non-GPS BDT time system must be rejected explicitly.
    let bdt_obs = concat!(
        "     3.04           OBSERVATION DATA    M: Mixed            RINEX VERSION / TYPE\n",
        "  2026    12    27    00    00    0.0000000     BDT         TIME OF FIRST OBS   \n",
        "G    1 C1C                                                  SYS / # / OBS TYPES \n",
        "                                                            END OF HEADER       \n",
    );
    assert!(matches!(
        parse_observation_str(bdt_obs),
        Err(RinexError::UnsupportedTimeSystem { ref system }) if system == "BDT"
    ));

    // Multibyte UTF-8 characters crossing fixed ASCII column boundaries must not panic.
    let utf8_obs = concat!(
        "     4.01           OBSERVATION DATA    M                   RINEX VERSION / TYPE\n",
        "G    1 C1C                                                  SYS / # / OBS TYPES \n",
        "                                                            END OF HEADER       \n",
        "> 2026 12 27 19 00 32.0000000  0  1\n",
        "G07  24923161.773  ęóąśłżźćń\n",
    );
    let _ = parse_observation_str(utf8_obs);
}

#[test]
fn regression_time_new_year_rollover() {
    let before = GpsTime::from_calendar(2026, 12, 31, 23, 59, 59.98).unwrap();
    let after_shifted = before.add_seconds(0.05).unwrap();
    let after_expected = GpsTime::from_calendar(2027, 1, 1, 0, 0, 0.03).unwrap();
    assert!((after_shifted.diff_seconds(after_expected)).abs() < 1e-12);
    assert!((after_shifted.diff_seconds(before) - 0.05).abs() < 1e-12);
}

#[test]
fn regression_solver_invalid_config_nonfinite_state_and_depression_tropo() {
    let oslo_geo = Geodetic::from_degrees(59.7366, 10.3679, 250.0);
    let oslo_ecef = geodetic_to_ecef(oslo_geo).unwrap();
    let t0 = GpsTime::new(2450, 0.0).unwrap();
    let empty_epoch = ObservationEpoch { time: t0, epoch_flag: 0, observations: Vec::new() };

    for bad_mask in [-1.0, 90.0, f64::NAN] {
        let cfg = SolverConfig {
            elevation_mask_deg: bad_mask,
            ..SolverConfig::phase1_bare()
        };
        assert!(matches!(
            solve_epoch(&empty_epoch, &[], &cfg),
            Err(SolverError::InvalidInput { .. })
        ));
    }

    let sats_base = [
        satellite_at_az_el(1, oslo_geo, oslo_ecef, 0.0, 30.0, 21e6, 0.0),
        satellite_at_az_el(2, oslo_geo, oslo_ecef, 90.0, 60.0, 21e6, 0.0),
        satellite_at_az_el(3, oslo_geo, oslo_ecef, 180.0, 40.0, 21e6, 0.0),
        satellite_at_az_el(4, oslo_geo, oslo_ecef, 270.0, 75.0, 21e6, 0.0),
    ];
    let prs: Vec<f64> = sats_base.iter().map(|s| s.pos_ecef.distance(oslo_ecef)).collect();

    let mut bad_tgd = sats_base;
    bad_tgd[0].tgd_s = f64::NAN;
    assert!(matches!(
        solve_single_point_positioning(&bad_tgd, &prs, oslo_ecef),
        Err(SolverError::InvalidInput { .. })
    ));

    let mut bad_vel = sats_base;
    bad_vel[1].vel_ecef = Vec3::new(f64::INFINITY, 0.0, 0.0);
    assert!(matches!(
        solve_single_point_positioning(&bad_vel, &prs, oslo_ecef),
        Err(SolverError::InvalidInput { .. })
    ));

    // Converging below MIN_TROPO_HEIGHT_M (-1500 m) with troposphere enabled must fail explicitly.
    let deep_geo = Geodetic::from_degrees(59.7366, 10.3679, -2_000.0);
    let deep_ecef = geodetic_to_ecef(deep_geo).unwrap();
    let deep_sats = [
        satellite_at_az_el(1, deep_geo, deep_ecef, 0.0, 30.0, 21e6, 0.0),
        satellite_at_az_el(2, deep_geo, deep_ecef, 90.0, 60.0, 21e6, 0.0),
        satellite_at_az_el(3, deep_geo, deep_ecef, 180.0, 40.0, 21e6, 0.0),
        satellite_at_az_el(4, deep_geo, deep_ecef, 270.0, 75.0, 21e6, 0.0),
    ];
    let deep_prs: Vec<f64> = deep_sats.iter().map(|s| s.pos_ecef.distance(deep_ecef)).collect();
    let tropo_cfg = SolverConfig {
        initial_position_ecef: deep_ecef,
        elevation_mask_deg: 0.0,
        use_sagnac: false,
        use_relativity: false,
        use_troposphere: true,
        use_ionosphere_free: false,
        klobuchar: None,
        use_elevation_weights: false,
        min_cn0_dbhz: None,
        use_cn0_weights: false,
    };
    let err = solve_single_point_positioning_with_config(&deep_sats, &deep_prs, &tropo_cfg)
        .unwrap_err();
    assert!(
        matches!(err, SolverError::InvalidInput { reason } if reason.contains("troposphere")),
        "expected troposphere failure on converged deep depression, got: {err}"
    );
}

#[test]
fn regression_doppler_sign_and_invalid_inputs() {
    let rr_pos = doppler_to_range_rate_mps(100.0, GPS_L1_WAVELENGTH_M).unwrap();
    assert!(rr_pos < 0.0);
    assert!((rr_pos + 100.0 * GPS_L1_WAVELENGTH_M).abs() < 1e-12);
    assert_eq!(doppler_to_range_rate_mps(-0.0, GPS_L1_WAVELENGTH_M).unwrap().to_bits(), 0.0_f64.to_bits());
    assert!(matches!(doppler_to_range_rate_mps(f64::NAN, GPS_L1_WAVELENGTH_M), Err(DopplerError::InvalidInput { .. })));
    assert!(matches!(doppler_to_range_rate_mps(10.0, 0.0), Err(DopplerError::InvalidInput { .. })));
    assert!(matches!(doppler_to_range_rate_mps(10.0, -0.19), Err(DopplerError::InvalidInput { .. })));
    assert!(matches!(doppler_to_range_rate_mps(f64::MAX, 1e10), Err(DopplerError::NonFiniteResult)));

    let oslo_geo = Geodetic::from_degrees(59.7366, 10.3679, 250.0);
    let oslo_ecef = geodetic_to_ecef(oslo_geo).unwrap();
    let cfg = DopplerConfig::full();

    let three_sats: Vec<SatelliteState> = [10.0, 130.0, 250.0]
        .iter()
        .enumerate()
        .map(|(i, &az)| satellite_at_az_el((i + 1) as u8, oslo_geo, oslo_ecef, az, 45.0, 21e6, 0.0))
        .collect();
    assert!(matches!(
        solve_doppler_velocity(&three_sats, &[0.0; 3], oslo_ecef, &cfg),
        Err(DopplerError::InsufficientSatellites { available: 3, required: 4 })
    ));

    let cone_sats: Vec<SatelliteState> = [0.0, 90.0, 180.0, 270.0]
        .iter()
        .enumerate()
        .map(|(i, &az)| satellite_at_az_el((i + 1) as u8, oslo_geo, oslo_ecef, az, 45.0, 21e6, 0.0))
        .collect();
    assert!(matches!(
        solve_doppler_velocity(&cone_sats, &[0.0; 4], oslo_ecef, &cfg),
        Err(DopplerError::SingularGeometry { .. })
    ));
    assert!(matches!(
        solve_doppler_velocity(&cone_sats, &[0.0; 3], oslo_ecef, &cfg),
        Err(DopplerError::InvalidInput { .. })
    ));
    assert!(matches!(
        solve_doppler_velocity(&cone_sats, &[0.0; 4], Vec3::zero(), &cfg),
        Err(DopplerError::InvalidInput { .. })
    ));
    assert!(matches!(
        solve_doppler_velocity(&cone_sats, &[0.0, f64::NAN, 0.0, 0.0], oslo_ecef, &cfg),
        Err(DopplerError::InvalidInput { .. })
    ));

    let mut bad_sat = cone_sats;
    bad_sat[2].clock_drift_s_per_s = f64::INFINITY;
    assert!(matches!(
        solve_doppler_velocity(&bad_sat, &[0.0; 4], oslo_ecef, &cfg),
        Err(DopplerError::InvalidInput { .. })
    ));

    let empty_epoch = ObservationEpoch {
        time: GpsTime::new(2450, 0.0).unwrap(),
        epoch_flag: 0,
        observations: Vec::new(),
    };
    let bad_mask = DopplerConfig { elevation_mask_deg: 90.0, ..cfg };
    assert!(matches!(
        solve_epoch_velocity(&empty_epoch, &[], oslo_ecef, &bad_mask),
        Err(DopplerError::InvalidInput { .. })
    ));
}

#[test]
fn regression_doppler_zero_noise_recovery_and_sagnac() {
    let oslo_geo = Geodetic::from_degrees(59.7366, 10.3679, 250.0);
    let oslo_ecef = geodetic_to_ecef(oslo_geo).unwrap();
    let true_vel = Vec3::new(12.5, -8.3, 4.1);
    let true_clk_drift_mps = 145.7;
    let omega_over_c = OMEGA_EARTH / SPEED_OF_LIGHT;

    let geometry = [
        (1, 15.0, 25.0, 22_000_000.0, Vec3::new(1200.0, -2100.0, 2800.0), 1.2e-11, -3.4e-13),
        (3, 75.0, 55.0, 20_800_000.0, Vec3::new(-1900.0, 1400.0, -2900.0), -2.5e-11, 4.1e-13),
        (7, 130.0, 35.0, 21_500_000.0, Vec3::new(2400.0, 900.0, -2700.0), 8.0e-12, 1.5e-13),
        (11, 195.0, 70.0, 20_300_000.0, Vec3::new(-800.0, -2600.0, 2600.0), -6.3e-12, -2.2e-13),
        (14, 245.0, 20.0, 23_100_000.0, Vec3::new(1600.0, 2200.0, 2100.0), 3.1e-11, 5.0e-13),
        (19, 305.0, 45.0, 21_200_000.0, Vec3::new(-2500.0, -1100.0, -2400.0), -1.7e-11, -1.8e-13),
    ];

    let sats: Vec<SatelliteState> = geometry
        .iter()
        .map(|&(prn, az, el, rng, vel, df, drel)| {
            let mut s = satellite_at_az_el(prn, oslo_geo, oslo_ecef, az, el, rng, 0.0);
            s.vel_ecef = vel;
            s.clock_drift_s_per_s = df;
            s.relativistic_clock_drift_s_per_s = drel;
            s
        })
        .collect();

    let dopplers_hz: Vec<f64> = sats
        .iter()
        .map(|s| {
            let u = (s.pos_ecef - oslo_ecef).normalize().unwrap();
            let sagnac = omega_over_c
                * (s.vel_ecef.x * oslo_ecef.y + s.pos_ecef.x * true_vel.y
                    - s.vel_ecef.y * oslo_ecef.x - s.pos_ecef.y * true_vel.x);
            let range_rate = u.dot(s.vel_ecef - true_vel)
                + true_clk_drift_mps
                - SPEED_OF_LIGHT * (s.clock_drift_s_per_s + s.relativistic_clock_drift_s_per_s)
                + sagnac;
            -range_rate / GPS_L1_WAVELENGTH_M
        })
        .collect();

    let sol = solve_doppler_velocity(&sats, &dopplers_hz, oslo_ecef, &DopplerConfig::full()).unwrap();
    assert_eq!(sol.satellites_used, sats.len());
    assert!(sol.velocity_ecef_mps.distance(true_vel) < 1e-8);
    assert!((sol.clock_drift_mps - true_clk_drift_mps).abs() < 1e-8);
    assert!((sol.clock_drift_s_per_s() - true_clk_drift_mps / SPEED_OF_LIGHT).abs() < 1e-16);
    for &res in &sol.residuals_mps {
        assert!(res.abs() < 1e-8);
    }

    let enu = sol.velocity_enu_at_ecef(oslo_ecef).unwrap();
    assert!((enu.speed_3d_mps() - true_vel.norm()).abs() < 1e-8);

    // Without Sagnac correction, the residual bias should be small but strictly non-zero (~mm/s).
    let no_sagnac = DopplerConfig { use_sagnac: false, ..DopplerConfig::full() };
    let sol_no_sagnac = solve_doppler_velocity(&sats, &dopplers_hz, oslo_ecef, &no_sagnac).unwrap();
    let diff_mps = sol_no_sagnac.velocity_ecef_mps.distance(true_vel);
    assert!(diff_mps > 1e-4 && diff_mps < 0.1, "unexpected Sagnac delta: {diff_mps} m/s");
}

#[test]
fn regression_doppler_solve_epoch_velocity_filters_missing_and_low_el() {
    let oslo_geo = Geodetic::from_degrees(59.7366, 10.3679, 250.0);
    let oslo_ecef = geodetic_to_ecef(oslo_geo).unwrap();
    let t0 = GpsTime::new(2450, 0.0).unwrap();
    let true_vel = Vec3::new(-1.4, 2.2, 0.5);
    let true_clk_drift_mps = -42.5;
    let omega_over_c = OMEGA_EARTH / SPEED_OF_LIGHT;

    let orbit_angles: [(f64, f64); 12] = [
        (0.0, 50.0), (60.0, 70.0), (120.0, 60.0), (180.0, 80.0),
        (240.0, 40.0), (300.0, 65.0), (30.0, 10.0), (90.0, 15.0),
        (150.0, 120.0), (210.0, 110.0), (270.0, 130.0), (330.0, 95.0),
    ];
    let ephemerides: Vec<GpsEphemeris> = orbit_angles
        .iter()
        .enumerate()
        .map(|(idx, &(omega0_deg, m0_deg))| GpsEphemeris {
            prn: (idx + 1) as u8,
            satellite_health: 0,
            toc: t0,
            af0: 0.0,
            af1: 1e-11,
            af2: 0.0,
            tgd: 0.0,
            toe: t0,
            sqrt_a: 5153.795_890_81,
            e: 0.005,
            m0: m0_deg.to_radians(),
            omega: 0.0,
            omega0: omega0_deg.to_radians(),
            i0: 55.0_f64.to_radians(),
            delta_n: 0.0,
            omega_dot: 0.0,
            idot: 0.0,
            cuc: 0.0,
            cus: 0.0,
            crc: 0.0,
            crs: 0.0,
            cic: 0.0,
            cis: 0.0,
        })
        .collect();

    let mut observations = Vec::new();
    let mut high_count = 0usize;
    let mut dropped_one = false;

    for eph in &ephemerides {
        let mut pr = 22_000_000.0;
        for _ in 0..3 {
            let st = compute_satellite_state(eph, t0, pr).unwrap();
            pr = st.pos_ecef.distance(oslo_ecef) - SPEED_OF_LIGHT * st.clock_bias_s;
        }
        let st = compute_satellite_state(eph, t0, pr).unwrap();
        let look = compute_az_el(oslo_ecef, st.pos_ecef).unwrap();
        let u = (st.pos_ecef - oslo_ecef).normalize().unwrap();
        let sagnac = omega_over_c
            * (st.vel_ecef.x * oslo_ecef.y + st.pos_ecef.x * true_vel.y
                - st.vel_ecef.y * oslo_ecef.x - st.pos_ecef.y * true_vel.x);
        let range_rate = u.dot(st.vel_ecef - true_vel)
            + true_clk_drift_mps
            - SPEED_OF_LIGHT * (st.clock_drift_s_per_s + st.relativistic_clock_drift_s_per_s)
            + sagnac;
        let doppler_hz = -range_rate / GPS_L1_WAVELENGTH_M;

        if look.el_deg() >= 10.0 {
            if !dropped_one {
                dropped_one = true;
                observations.push(SatelliteObservation {
                    prn: eph.prn,
                    pseudorange_c1c_m: pr,
                    pseudorange_l2_m: None,
                    doppler_d1c_hz: None,
                    snr_s1c_dbhz: None,
                });
            } else {
                high_count += 1;
                observations.push(SatelliteObservation {
                    prn: eph.prn,
                    pseudorange_c1c_m: pr,
                    pseudorange_l2_m: None,
                    doppler_d1c_hz: Some(doppler_hz),
                    snr_s1c_dbhz: None,
                });
            }
        } else if look.el_deg() > 0.0 {
            // Inject a gross Doppler outlier below the elevation mask.
            observations.push(SatelliteObservation {
                prn: eph.prn,
                pseudorange_c1c_m: pr,
                pseudorange_l2_m: None,
                doppler_d1c_hz: Some(doppler_hz + 500.0),
                snr_s1c_dbhz: None,
            });
        }
    }

    assert!(high_count >= 4);
    let epoch = ObservationEpoch { time: t0, epoch_flag: 0, observations };
    let sol = solve_epoch_velocity(&epoch, &ephemerides, oslo_ecef, &DopplerConfig::full()).unwrap();
    assert_eq!(sol.satellites_used, high_count);
    assert!(sol.velocity_ecef_mps.distance(true_vel) < 1e-8);
    assert!((sol.clock_drift_mps - true_clk_drift_mps).abs() < 1e-8);
}

#[test]
fn regression_ekf_config_validation() {
    assert!(EkfConfig::static_receiver().validate().is_ok());
    assert!(EkfConfig::dynamic().validate().is_ok());
    assert_eq!(EkfConfig::static_receiver().accel_psd_m2_per_s3, 0.0);
    assert!(EkfConfig::dynamic().accel_psd_m2_per_s3 > 0.0);

    let bad_configs = [
        EkfConfig { elevation_mask_deg: -0.1, ..EkfConfig::static_receiver() },
        EkfConfig { elevation_mask_deg: 90.0, ..EkfConfig::static_receiver() },
        EkfConfig { elevation_mask_deg: f64::NAN, ..EkfConfig::static_receiver() },
        EkfConfig { accel_psd_m2_per_s3: -1e-6, ..EkfConfig::static_receiver() },
        EkfConfig { clock_bias_psd_m2_per_s: f64::INFINITY, ..EkfConfig::static_receiver() },
        EkfConfig { clock_drift_psd_m2_per_s3: -0.01, ..EkfConfig::static_receiver() },
        EkfConfig { pseudorange_sigma_m: 0.0, ..EkfConfig::static_receiver() },
        EkfConfig { doppler_sigma_mps: -0.1, ..EkfConfig::static_receiver() },
        EkfConfig { init_pos_sigma_m: 0.0, ..EkfConfig::static_receiver() },
        EkfConfig { init_vel_sigma_mps: f64::NAN, ..EkfConfig::static_receiver() },
        EkfConfig { init_clock_bias_sigma_m: -1.0, ..EkfConfig::static_receiver() },
        EkfConfig { init_clock_drift_sigma_mps: 0.0, ..EkfConfig::static_receiver() },
    ];
    for cfg in bad_configs {
        assert!(matches!(cfg.validate(), Err(EkfError::InvalidConfig { .. })));
    }
}

#[test]
fn regression_ekf_negative_dt_and_week_rollover() {
    let rx_ecef = geodetic_to_ecef(Geodetic::from_degrees(59.9139, 10.7522, 50.0)).unwrap();
    let t0 = GpsTime::from_parts(2450, 604_790, 0.0).unwrap();
    let mut ekf = Ekf::new(
        rx_ecef,
        Vec3::new(1.0, -2.0, 0.5),
        10.0,
        0.2,
        t0,
        EkfConfig::dynamic(),
    )
    .unwrap();

    let snapshot = ekf.clone();
    let earlier = t0.add_seconds(-0.5).unwrap();
    assert!(matches!(
        ekf.predict_to(earlier),
        Err(EkfError::NegativeTimeStep { .. })
    ));
    assert_eq!(ekf, snapshot);

    let next_week = GpsTime::from_parts(2451, 5, 0.0).unwrap();
    let dt = ekf.predict_to(next_week).unwrap();
    assert!((dt - 15.0).abs() < 1e-12);
    assert!(ekf.position_ecef_m().distance(rx_ecef + Vec3::new(15.0, -30.0, 7.5)) < 1e-9);
    assert!((ekf.state()[6] - 13.0).abs() < 1e-9);
}

#[test]
fn regression_ekf_zero_dt_is_noop() {
    let rx_ecef = geodetic_to_ecef(Geodetic::from_degrees(59.9139, 10.7522, 50.0)).unwrap();
    let t0 = GpsTime::from_parts(2450, 1000, 0.0).unwrap();
    let mut ekf = Ekf::new(
        rx_ecef,
        Vec3::new(3.0, 4.0, 5.0),
        -12.0,
        0.5,
        t0,
        EkfConfig::dynamic(),
    )
    .unwrap();
    let before = ekf.clone();
    let dt = ekf.predict_to(t0).unwrap();
    assert_eq!(dt, 0.0);
    assert_eq!(ekf, before);
}

#[test]
fn regression_ekf_transactional_rollback_on_failed_epoch() {
    let rx_ecef = geodetic_to_ecef(Geodetic::from_degrees(59.9139, 10.7522, 50.0)).unwrap();
    let t0 = GpsTime::from_parts(2450, 1000, 0.0).unwrap();
    let t1 = t0.add_seconds(1.0).unwrap();
    let mut ekf = Ekf::new(
        rx_ecef,
        Vec3::new(1.0, 0.0, 0.0),
        0.0,
        0.0,
        t0,
        EkfConfig::dynamic(),
    )
    .unwrap();
    let before = ekf.clone();

    let empty_epoch = ObservationEpoch {
        time: t1,
        epoch_flag: 0,
        observations: vec![],
    };
    assert!(matches!(
        ekf.step(&empty_epoch, &[]),
        Err(EkfError::NoUsableMeasurements { .. })
    ));
    assert_eq!(ekf, before);
}

#[test]
fn regression_ekf_missing_d1c_and_missing_l2() {
    let oslo_geo = Geodetic::from_degrees(59.9139, 10.7522, 50.0);
    let oslo_ecef = geodetic_to_ecef(oslo_geo).unwrap();
    let t0 = GpsTime::from_parts(2450, 10_000, 0.0).unwrap();
    let ephemerides = synthetic_ephemeris_constellation(t0);
    let mut observations = Vec::new();

    for eph in &ephemerides {
        let Ok(sat) = compute_satellite_state(eph, t0, 22_000_000.0) else {
            continue;
        };
        let look = compute_az_el(oslo_ecef, sat.pos_ecef).unwrap();
        if look.el_deg() < 15.0 {
            continue;
        }
        let pr = sat.pos_ecef.distance(oslo_ecef) - SPEED_OF_LIGHT * (sat.clock_bias_s - sat.tgd_s);
        observations.push(SatelliteObservation {
            prn: eph.prn,
            pseudorange_c1c_m: pr,
            pseudorange_l2_m: None,
            doppler_d1c_hz: None,
            snr_s1c_dbhz: None,
        });
    }
    assert!(observations.len() >= 4);

    let cfg = EkfConfig {
        use_sagnac: false,
        use_relativity: false,
        use_troposphere: false,
        ..EkfConfig::static_receiver()
    };
    let mut ekf = Ekf::new(oslo_ecef, Vec3::zero(), 0.0, 0.0, t0, cfg).unwrap();
    let epoch = ObservationEpoch {
        time: t0.add_seconds(1.0).unwrap(),
        epoch_flag: 0,
        observations,
    };
    let out = ekf.step(&epoch, &ephemerides).unwrap();
    assert!(out.pseudoranges_used >= 4);
    assert_eq!(out.dopplers_used, 0);
    assert_eq!(out.covariance.len(), EKF_STATE_DIM);
}

#[test]
fn regression_ekf_from_spp_and_doppler() {
    let oslo_geo = Geodetic::from_degrees(59.9139, 10.7522, 50.0);
    let oslo_ecef = geodetic_to_ecef(oslo_geo).unwrap();
    let true_vel = Vec3::new(1.5, -2.5, 0.4);
    let true_bias_m = 42.0;
    let true_drift_mps = -0.35;
    let t0 = GpsTime::from_parts(2450, 10_000, 0.0).unwrap();
    let ephemerides = synthetic_ephemeris_constellation(t0);
    let mut observations = Vec::new();

    for eph in &ephemerides {
        let Ok(sat) = compute_satellite_state(eph, t0, 22_000_000.0) else {
            continue;
        };
        let look = compute_az_el(oslo_ecef, sat.pos_ecef).unwrap();
        if look.el_deg() < 15.0 {
            continue;
        }
        let u = (sat.pos_ecef - oslo_ecef).normalize().unwrap();
        let pr = sat.pos_ecef.distance(oslo_ecef) + true_bias_m
            - SPEED_OF_LIGHT * (sat.clock_bias_s - sat.tgd_s);
        let rr = u.dot(sat.vel_ecef - true_vel) + true_drift_mps
            - SPEED_OF_LIGHT * sat.clock_drift_s_per_s;
        let doppler_hz = -rr / GPS_L1_WAVELENGTH_M;
        observations.push(SatelliteObservation {
            prn: eph.prn,
            pseudorange_c1c_m: pr,
            pseudorange_l2_m: None,
            doppler_d1c_hz: Some(doppler_hz),
            snr_s1c_dbhz: None,
        });
    }

    let epoch = ObservationEpoch {
        time: t0,
        epoch_flag: 0,
        observations,
    };
    let spp_cfg = SolverConfig::phase1_bare();
    let spp = solve_epoch(&epoch, &ephemerides, &spp_cfg).unwrap();
    let dop_cfg = DopplerConfig {
        use_sagnac: false,
        use_relativity: false,
        ..DopplerConfig::full()
    };
    let dop = solve_epoch_velocity(&epoch, &ephemerides, spp.pos_ecef, &dop_cfg).unwrap();
    let ekf = Ekf::from_spp_and_doppler(&spp, &dop, t0, EkfConfig::dynamic()).unwrap();

    assert!(ekf.position_ecef_m().distance(spp.pos_ecef) < 1e-12);
    assert!(ekf.velocity_ecef_mps().distance(dop.velocity_ecef_mps) < 1e-12);
    assert!((ekf.state()[6] - spp.clock_bias_m).abs() < 1e-12);
    assert!((ekf.state()[7] - dop.clock_drift_mps).abs() < 1e-12);
}

#[test]
fn regression_klobuchar_reference_and_boundaries() {
    let slant = |el_deg: f64| -> f64 {
        let one_minus_el = 0.53 - el_deg.to_radians() / PI;
        1.0 + 16.0 * one_minus_el * one_minus_el * one_minus_el
    };
    let night_floor = |el_deg: f64| -> f64 { SPEED_OF_LIGHT * 5.0e-9 * slant(el_deg) };

    // Zero alpha must match exact nighttime floor across elevations.
    let zero_params = KlobucharParams::new([0.0; 4], [72_000.0, 0.0, 0.0, 0.0]).unwrap();
    let oslo = Geodetic::from_degrees(59.9139, 10.7522, 50.0);
    for el_deg in [0.0_f64, 15.0, 45.0, 90.0] {
        let look = AzEl::new(1.2, el_deg.to_radians());
        let d = klobuchar_delay_l1_m(oslo, look, 43_200.0, &zero_params).unwrap();
        assert!(
            (d - night_floor(el_deg)).abs() < 1e-9,
            "el={el_deg}: expected {}, got {d}",
            night_floor(el_deg)
        );
    }

    // Negative AMP clamps to 0.0, never below nighttime floor.
    let neg_amp = KlobucharParams::new([-1e-7, 0.0, 0.0, 0.0], [100_000.0, 0.0, 0.0, 0.0]).unwrap();
    let look_zenith = AzEl::new(0.0, FRAC_PI_2);
    let d_neg = klobuchar_delay_l1_m(oslo, look_zenith, 50_400.0, &neg_amp).unwrap();
    assert!((d_neg - night_floor(90.0)).abs() < 1e-9);

    // PER < 72000 s clamps to 72000 s.
    let low_per = KlobucharParams::new([2e-8, 0.0, 0.0, 0.0], [10_000.0, 0.0, 0.0, 0.0]).unwrap();
    let min_per = KlobucharParams::new([2e-8, 0.0, 0.0, 0.0], [72_000.0, 0.0, 0.0, 0.0]).unwrap();
    let d_low = klobuchar_delay_l1_m(oslo, look_zenith, 45_000.0, &low_per).unwrap();
    let d_min = klobuchar_delay_l1_m(oslo, look_zenith, 45_000.0, &min_per).unwrap();
    assert!((d_low - d_min).abs() < 1e-12);

    // Concrete IS-GPS-200 Section 20.3.3.5.2.5 point check.
    let ref_params = KlobucharParams::new(
        [1.1176e-8, 1.4901e-8, -5.9605e-8, -1.1921e-7],
        [9.0112e4, 1.1469e5, -1.9661e5, -1.3107e5],
    )
    .unwrap();
    let rx = Geodetic::from_degrees(40.0, -100.0, 0.0);
    let look = AzEl::new(210.0_f64.to_radians(), 20.0_f64.to_radians());
    let tow = 74_400.0;
    let d_ref = klobuchar_delay_l1_m(rx, look, tow, &ref_params).unwrap();

    let lat_sc = 40.0 / 180.0;
    let lon_sc = -100.0 / 180.0;
    let el_sc = 20.0 / 180.0;
    let az_rad = 210.0_f64.to_radians();
    let psi_sc = 0.0137 / (el_sc + 0.11) - 0.022;
    let phi_i = (lat_sc + psi_sc * az_rad.cos()).clamp(-0.416, 0.416);
    let lam_i = lon_sc + (psi_sc * az_rad.sin()) / (phi_i * PI).cos();
    let phi_m = phi_i + 0.064 * ((lam_i - 1.617) * PI).cos();
    let t_loc = (43_200.0 * lam_i + tow).rem_euclid(86_400.0);
    let a = ref_params.alpha;
    let b = ref_params.beta;
    let amp = (a[0] + phi_m * (a[1] + phi_m * (a[2] + phi_m * a[3]))).max(0.0);
    let per = (b[0] + phi_m * (b[1] + phi_m * (b[2] + phi_m * b[3]))).max(72_000.0);
    let x = TAU * (t_loc - 50_400.0) / per;
    let f = 1.0 + 16.0 * (0.53 - el_sc).powi(3);
    let vert = if x.abs() < 1.57 {
        5.0e-9 + amp * (1.0 - x * x / 2.0 + x.powi(4) / 24.0)
    } else {
        5.0e-9
    };
    let expected_m = SPEED_OF_LIGHT * f * vert;
    assert!((d_ref - expected_m).abs() < 1e-11);
    assert!(d_ref > night_floor(20.0));

    // Extreme poles at horizon must remain finite without division by zero.
    for pole_deg in [-90.0, 90.0] {
        let pole = Geodetic::from_degrees(pole_deg, 15.0, 0.0);
        let d_pole = klobuchar_delay_l1_m(pole, AzEl::new(0.7, 0.0), 50_400.0, &ref_params).unwrap();
        assert!(d_pole.is_finite() && d_pole >= night_floor(0.0) - 1e-9);
    }

    // Invalid inputs must fail explicitly.
    assert!(matches!(
        KlobucharParams::new([f64::NAN, 0.0, 0.0, 0.0], [72_000.0, 0.0, 0.0, 0.0]),
        Err(IonosphereError::InvalidParameters)
    ));
    assert!(matches!(
        KlobucharParams::new([0.0; 4], [72_000.0, 0.0, f64::INFINITY, 0.0]),
        Err(IonosphereError::InvalidParameters)
    ));
    assert!(matches!(
        klobuchar_delay_l1_m(Geodetic::from_degrees(90.5, 0.0, 0.0), look, 0.0, &ref_params),
        Err(IonosphereError::LatitudeOutOfRange { .. })
    ));
    assert!(matches!(
        klobuchar_delay_l1_m(oslo, AzEl::new(0.0, -0.01), 0.0, &ref_params),
        Err(IonosphereError::ElevationOutOfRange { .. })
    ));
    assert!(matches!(
        klobuchar_delay_l1_m(oslo, AzEl::new(0.0, FRAC_PI_2 + 0.01), 0.0, &ref_params),
        Err(IonosphereError::ElevationOutOfRange { .. })
    ));
    let nan_tow_err = klobuchar_delay_l1_m(oslo, look, f64::NAN, &ref_params).unwrap_err();
    assert!(matches!(nan_tow_err, IonosphereError::NonFiniteInput { .. }));
    assert!(matches!(
        klobuchar_delay_l1_m(Geodetic::new(f64::NAN, oslo.lon_rad, 0.0), look, 0.0, &ref_params),
        Err(IonosphereError::NonFiniteInput { .. })
    ));
    assert!(matches!(
        klobuchar_delay_l1_m(Geodetic::new(oslo.lat_rad, f64::NAN, 0.0), look, 0.0, &ref_params),
        Err(IonosphereError::NonFiniteInput { .. })
    ));
    assert!(matches!(
        klobuchar_delay_l1_m(oslo, AzEl::new(f64::NAN, look.el_rad), 0.0, &ref_params),
        Err(IonosphereError::NonFiniteInput { .. })
    ));
    assert!(matches!(
        klobuchar_delay_l1_m(oslo, AzEl::new(look.az_rad, f64::NAN), 0.0, &ref_params),
        Err(IonosphereError::NonFiniteInput { .. })
    ));

    let err_msgs = [
        nan_tow_err.to_string(),
        IonosphereError::InvalidParameters.to_string(),
        IonosphereError::LatitudeOutOfRange { lat_deg: 95.0 }.to_string(),
        IonosphereError::ElevationOutOfRange { elevation_deg: -1.0 }.to_string(),
    ];
    for msg in err_msgs {
        assert!(msg.starts_with("[ionosphere"), "unexpected Display output: {msg}");
    }
}

#[test]
fn regression_parse_klobuchar_header() {
    let valid = concat!(
        "     3.04           N: GNSS NAV DATA    M: Mixed            RINEX VERSION / TYPE\n",
        "GAL    1.1450D+02 -1.6406D-01 -4.4861D-03                   IONOSPHERIC CORR    \n",
        "GPSA   1.3970D-08 -1.4901D-08 -5.9605D-08  1.1921D-07       IONOSPHERIC CORR    \n",
        "GPSB   1.1878D+05 -2.4576D+05  0.0000D+00  8.5197D+05       IONOSPHERIC CORR    \n",
        "                                                            END OF HEADER       \n",
    );
    let parsed = parse_klobuchar_str(valid).unwrap().unwrap();
    assert!((parsed.alpha[0] - 1.3970e-8).abs() < 1e-18);
    assert!((parsed.alpha[3] - 1.1921e-7).abs() < 1e-18);
    assert!((parsed.beta[0] - 1.1878e5).abs() < 1e-6);
    assert!((parsed.beta[3] - 8.5197e5).abs() < 1e-6);

    let missing_gpsb = concat!(
        "GPSA   1.3970D-08 -1.4901D-08 -5.9605D-08  1.1921D-07       IONOSPHERIC CORR    \n",
        "                                                            END OF HEADER       \n",
    );
    assert!(parse_klobuchar_str(missing_gpsb).unwrap().is_none());

    let corrupt = concat!(
        "GPSA   NOT_A_NUM  -1.4901D-08 -5.9605D-08  1.1921D-07       IONOSPHERIC CORR    \n",
        "GPSB   1.1878D+05 -2.4576D+05  0.0000D+00  8.5197D+05       IONOSPHERIC CORR    \n",
        "                                                            END OF HEADER       \n",
    );
    assert!(matches!(
        parse_klobuchar_str(corrupt),
        Err(RinexError::ParseError { .. })
    ));
}

#[test]
fn regression_cn0_variance_weight_and_mask_boundaries() {
    let var_20 = cn0_variance_m2(20.0).unwrap();
    let expected_20 = CN0_SIGMA_A_M2 + CN0_SIGMA_B_M2 * 10.0_f64.powf(-2.0);
    assert!((var_20 - expected_20).abs() < 1e-12);
    assert!((cn0_weight(20.0).unwrap() - 1.0 / expected_20).abs() < 1e-12);

    let var_0 = cn0_variance_m2(CN0_MIN_DBHZ).unwrap();
    assert!((var_0 - (CN0_SIGMA_A_M2 + CN0_SIGMA_B_M2)).abs() < 1e-12);

    let var_max = cn0_variance_m2(CN0_MAX_DBHZ).unwrap();
    assert!(var_max > CN0_SIGMA_A_M2 && var_max < var_20);

    // Mask boundary check: exact equality passes, below fails.
    let mask = DEFAULT_CN0_MASK_DBHZ;
    assert_eq!(passes_cn0_mask(mask - 1e-12, mask).unwrap(), false);
    assert_eq!(passes_cn0_mask(mask, mask).unwrap(), true);
    assert_eq!(passes_cn0_mask(mask + 1e-12, mask).unwrap(), true);
    assert_eq!(passes_cn0_mask(CN0_MIN_DBHZ, CN0_MIN_DBHZ).unwrap(), true);
    assert_eq!(passes_cn0_mask(CN0_MAX_DBHZ, CN0_MAX_DBHZ).unwrap(), true);

    // Out-of-range and non-finite inputs fail explicitly.
    for bad in [-0.01, CN0_MAX_DBHZ + 0.01, -1000.0, 1000.0] {
        assert!(matches!(
            cn0_variance_m2(bad),
            Err(TroposphereError::Cn0OutOfRange { .. })
        ));
        assert!(matches!(
            cn0_weight(bad),
            Err(TroposphereError::Cn0OutOfRange { .. })
        ));
        assert!(matches!(
            combined_variance_m2(0.5, bad),
            Err(TroposphereError::Cn0OutOfRange { .. })
        ));
        assert!(matches!(
            passes_cn0_mask(bad, mask),
            Err(TroposphereError::Cn0OutOfRange { .. })
        ));
        assert!(matches!(
            passes_cn0_mask(mask, bad),
            Err(TroposphereError::Cn0OutOfRange { .. })
        ));
    }

    for nf in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        assert!(matches!(
            cn0_variance_m2(nf),
            Err(TroposphereError::NonFiniteInput { .. })
        ));
        assert!(matches!(
            cn0_weight(nf),
            Err(TroposphereError::NonFiniteInput { .. })
        ));
        assert!(matches!(
            passes_cn0_mask(nf, mask),
            Err(TroposphereError::NonFiniteInput { .. })
        ));
        assert!(matches!(
            passes_cn0_mask(mask, nf),
            Err(TroposphereError::NonFiniteInput { .. })
        ));
    }

    let msg = TroposphereError::Cn0OutOfRange { cn0_dbhz: 99.0 }.to_string();
    assert!(msg.starts_with("[troposphere]"), "unexpected Display output: {msg}");
}

#[test]
fn regression_solver_and_ekf_cn0_mask_weighting_and_fallback() {
    let oslo_geo = Geodetic::from_degrees(59.9139, 10.7522, 50.0);
    let oslo_ecef = geodetic_to_ecef(oslo_geo).unwrap();
    let t0 = GpsTime::from_parts(2450, 10_000, 0.0).unwrap();
    let ephemerides = synthetic_ephemeris_constellation(t0);

    // Build clean observations with strong S1C, then corrupt one satellite with weak S1C + 500 m multipath.
    let mut base_obs = Vec::new();
    for eph in &ephemerides {
        let mut pr = 22_000_000.0;
        for _ in 0..3 {
            let Ok(st) = compute_satellite_state(eph, t0, pr) else {
                continue;
            };
            pr = st.pos_ecef.distance(oslo_ecef) - SPEED_OF_LIGHT * (st.clock_bias_s - st.tgd_s);
        }
        let Ok(sat) = compute_satellite_state(eph, t0, pr) else {
            continue;
        };
        let look = compute_az_el(oslo_ecef, sat.pos_ecef).unwrap();
        if look.el_deg() < 15.0 {
            continue;
        }
        base_obs.push(SatelliteObservation {
            prn: eph.prn,
            pseudorange_c1c_m: pr,
            pseudorange_l2_m: None,
            doppler_d1c_hz: None,
            snr_s1c_dbhz: Some(44.0),
        });
    }
    assert!(base_obs.len() >= 6);

    // Invalid min_cn0_dbhz must fail explicitly in both Solver and EKF.
    let empty_epoch = ObservationEpoch {
        time: t0,
        epoch_flag: 0,
        observations: vec![],
    };
    for bad in [-1.0, 66.0, f64::NAN, f64::INFINITY] {
        let bad_spp = SolverConfig {
            min_cn0_dbhz: Some(bad),
            ..SolverConfig::phase1_bare()
        };
        assert!(matches!(
            solve_epoch(&empty_epoch, &ephemerides, &bad_spp),
            Err(SolverError::InvalidInput { .. })
        ));
        let bad_ekf = EkfConfig {
            min_cn0_dbhz: Some(bad),
            ..EkfConfig::static_receiver()
        };
        assert!(matches!(
            bad_ekf.validate(),
            Err(EkfError::InvalidConfig { .. })
        ));
    }

    // Corrupt first visible satellite with 500 m multipath and weak 14 dB-Hz C/N0.
    let mut noisy_obs = base_obs.clone();
    noisy_obs[0].pseudorange_c1c_m += 500.0;
    noisy_obs[0].snr_s1c_dbhz = Some(14.0);
    let noisy_epoch = ObservationEpoch {
        time: t0,
        epoch_flag: 0,
        observations: noisy_obs.clone(),
    };

    let bare_cfg = SolverConfig {
        initial_position_ecef: oslo_ecef,
        ..SolverConfig::phase1_bare()
    };
    let sol_bare = solve_epoch(&noisy_epoch, &ephemerides, &bare_cfg).unwrap();
    let err_bare_m = sol_bare.pos_ecef.distance(oslo_ecef);

    let weighted_cfg = SolverConfig {
        initial_position_ecef: oslo_ecef,
        use_cn0_weights: true,
        ..SolverConfig::phase1_bare()
    };
    let sol_weighted = solve_epoch(&noisy_epoch, &ephemerides, &weighted_cfg).unwrap();
    let err_weighted_m = sol_weighted.pos_ecef.distance(oslo_ecef);
    assert!(
        err_weighted_m < err_bare_m * 0.25,
        "C/N0 weighting did not suppress weak outlier: bare={err_bare_m:.2} m, weighted={err_weighted_m:.2} m"
    );
    assert_eq!(sol_weighted.satellites_used, base_obs.len());

    let masked_cfg = SolverConfig {
        initial_position_ecef: oslo_ecef,
        min_cn0_dbhz: Some(20.0),
        use_cn0_weights: true,
        ..SolverConfig::phase1_bare()
    };
    let sol_masked = solve_epoch(&noisy_epoch, &ephemerides, &masked_cfg).unwrap();
    let err_masked_m = sol_masked.pos_ecef.distance(oslo_ecef);
    assert_eq!(sol_masked.satellites_used, base_obs.len() - 1);
    assert!(
        err_masked_m < 1e-3,
        "C/N0 mask failed to exclude weak outlier: err={err_masked_m:.4} m"
    );

    // EKF: verify boundary filtering, NaN S1C rejection, and explicit missing-S1C fallback count.
    let mut mixed_obs = base_obs.clone();
    mixed_obs[0].snr_s1c_dbhz = Some(19.99);
    mixed_obs[1].snr_s1c_dbhz = Some(20.0);
    mixed_obs[2].snr_s1c_dbhz = Some(f64::NAN);
    mixed_obs[3].snr_s1c_dbhz = None;
    let mixed_epoch = ObservationEpoch {
        time: t0.add_seconds(1.0).unwrap(),
        epoch_flag: 0,
        observations: mixed_obs,
    };

    let ekf_cfg = EkfConfig {
        use_sagnac: false,
        use_relativity: false,
        use_troposphere: false,
        use_ionosphere_free: false,
        min_cn0_dbhz: Some(20.0),
        use_cn0_weights: true,
        ..EkfConfig::static_receiver()
    };
    let mut ekf = Ekf::new(oslo_ecef, Vec3::zero(), 0.0, 0.0, t0, ekf_cfg).unwrap();
    let out = ekf.step(&mixed_epoch, &ephemerides).unwrap();
    assert_eq!(out.pseudoranges_used, base_obs.len() - 2);
    assert_eq!(out.rejected_observations, 2);
    assert_eq!(out.cn0_fallback_count, 1);

    // Also verify missing-S1C fallback is counted when only min_cn0_dbhz is enabled.
    let ekf_mask_only_cfg = EkfConfig {
        use_cn0_weights: false,
        ..ekf_cfg
    };
    let mut ekf_mask_only =
        Ekf::new(oslo_ecef, Vec3::zero(), 0.0, 0.0, t0, ekf_mask_only_cfg).unwrap();
    let out_mask_only = ekf_mask_only.step(&mixed_epoch, &ephemerides).unwrap();
    assert_eq!(out_mask_only.cn0_fallback_count, 1);
}
