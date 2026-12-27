//! Comprehensive adversarial stress tests for Phase 1 core modules:
//! `constants`, `types`, `time`, `coords`, `orbit`, and `rinex`.

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use nordic_gnss::constants::{
    HALF_WEEK_SECONDS, MU_GPS, OMEGA_EARTH, SECONDS_PER_WEEK, SPEED_OF_LIGHT, WGS84_A, WGS84_B,
    WGS84_E2,
};
use nordic_gnss::coords::{
    compute_az_el, ecef_to_enu, ecef_to_geodetic, enu_rotation_matrix, enu_to_ecef,
    geodetic_to_ecef, CoordError, ReferencePoint,
};
use nordic_gnss::orbit::{
    compute_satellite_state, satellite_clock_bias, select_ephemeris, solve_kepler, GpsEphemeris,
    OrbitError,
};
use nordic_gnss::rinex::{
    parse_navigation_str, parse_observation_str, parse_rinex_float, RinexError,
};
use nordic_gnss::time::{wrap_week_diff, GpsTime, TimeError};
use nordic_gnss::types::{Enu, Geodetic, Vec3};

#[test]
fn stress_constants_and_types() {
    // WGS84 defining identity: e^2 == 1 - (b/a)^2
    let e2_from_axes = 1.0 - (WGS84_B / WGS84_A).powi(2);
    assert!((WGS84_E2 - e2_from_axes).abs() < 1e-15);

    // Vec3 finite & normalization edge cases
    assert_eq!(Vec3::zero().normalize(), None);
    assert_eq!(Vec3::new(f64::NAN, 1.0, 0.0).normalize(), None);
    assert_eq!(Vec3::new(f64::INFINITY, 1.0, 0.0).normalize(), None);
    assert!(!Vec3::new(1.0, f64::NEG_INFINITY, 0.0).is_finite());

    let unit = Vec3::new(3.0, -4.0, 12.0).normalize().unwrap();
    assert!((unit.norm() - 1.0).abs() < 1e-15);
}

#[test]
fn stress_time_boundaries_and_overflows() {
    // Exact known GPS dates
    let epoch = GpsTime::from_calendar(1980, 1, 6, 0, 0, 0.0).unwrap();
    assert_eq!((epoch.week, epoch.tow_seconds, epoch.tow_subsecond), (0, 0, 0.0));

    let today = GpsTime::from_calendar(2026, 12, 20, 0, 0, 0.0).unwrap();
    assert_eq!((today.week, today.tow_seconds, today.tow_subsecond), (2450, 0, 0.0));

    // Pre-1980 date (1 week before GPS epoch: 1979-12-30 Sunday)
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

    // Floating-point boundary rounding at Sunday 00:00:00 (sub-femtosecond precision!)
    let tiny_neg = GpsTime::new(2450, -1e-17).unwrap();
    assert_eq!((tiny_neg.week, tiny_neg.tow_seconds, tiny_neg.tow_subsecond), (2450, 0, 0.0));
    assert!(!tiny_neg.tow_subsecond.is_sign_negative());

    // Subtracting travel time across week boundary — now exact to < 1e-15 s (femtoseconds!)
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

    // wrap_week_diff O(1) stress (including 1e25 which would hang naive while-loops)
    assert_eq!(wrap_week_diff(HALF_WEEK_SECONDS).unwrap(), HALF_WEEK_SECONDS);
    assert_eq!(wrap_week_diff(-HALF_WEEK_SECONDS).unwrap(), -HALF_WEEK_SECONDS);
    assert!((wrap_week_diff(HALF_WEEK_SECONDS + 1e-6).unwrap() - (-HALF_WEEK_SECONDS + 1e-6)).abs() < 1e-9);
    assert!((wrap_week_diff(-HALF_WEEK_SECONDS - 1e-6).unwrap() - (HALF_WEEK_SECONDS - 1e-6)).abs() < 1e-9);
    assert!(wrap_week_diff(1e25).unwrap().is_finite());
    assert!(wrap_week_diff(-1e25).unwrap().is_finite());
    assert!(wrap_week_diff(f64::INFINITY).is_err());
}

#[test]
fn stress_coords_extreme_geodesy() {
    // Reject singular & non-finite inputs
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

    // High-precision roundtrips across globe, Arctic, orbits, negative heights, 45° switch
    let points = [
        Geodetic::from_degrees(0.0, 0.0, 0.0),
        Geodetic::from_degrees(0.0, 180.0, 0.0),
        Geodetic::from_degrees(0.0, -180.0, 0.0),
        Geodetic::from_degrees(45.0, 10.0, 250.0),
        Geodetic::from_degrees(-45.0, -120.0, -10_000.0),
        Geodetic::from_degrees(59.7366, 10.3679, 250.0),     // OSLS (Oslo)
        Geodetic::from_degrees(69.6627, 18.9383, 132.5),     // TROM (Tromso)
        Geodetic::from_degrees(78.9296, 11.8653, 84.3),      // NYA2 (Svalbard)
        Geodetic::from_degrees(89.9999, 45.0, 500.0),        // ~11 m from North Pole
        Geodetic::from_degrees(-89.9999, -45.0, 500.0),      // ~11 m from South Pole
        Geodetic::from_degrees(60.0, 10.0, 20_200_000.0),    // GPS orbit altitude
        Geodetic::from_degrees(0.0, 15.0, 35_786_000.0),     // GEO orbit altitude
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

    // R_ENU orthogonality (R * R^T == I) and right-handedness (det(R) == +1)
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
fn stress_orbit_kepler_and_rollover() {
    // Kepler stress up to e = 0.99 and huge M_k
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

    // Analytical inclined GPS orbit across Saturday -> Sunday week rollover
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

    // Verify orbital radius r = a * (1 - e * cos(E)) matches ECEF norm to sub-millimeter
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

    // Clock bias sign check
    let bias = satellite_clock_bias(&eph, toe.add_seconds(100.0).unwrap()).unwrap();
    assert!((bias - (1.5e-4 - 2.0e-10)).abs() < 1e-18);

    // Analytical satellite velocity & relativistic clock drift vs central finite difference
    // using realistic non-zero second-harmonic perturbations (cuc/cus/crc/crs/cic/cis), idot, and af2.
    let mut perturbed = eph;
    perturbed.af2 = 1.5e-18;
    perturbed.idot = -3.2e-10;
    perturbed.cuc = 1.2e-6;
    perturbed.cus = -2.4e-6;
    perturbed.crc = 210.5;
    perturbed.crs = -45.2;
    perturbed.cic = 1.8e-7;
    perturbed.cis = -1.1e-7;

    let h = 1e-3; // 1 ms central difference step
    let s_mid = compute_satellite_state(&perturbed, t_rx, p).unwrap();
    let s_plus = compute_satellite_state(&perturbed, t_rx.add_seconds(h).unwrap(), p).unwrap();
    let s_minus = compute_satellite_state(&perturbed, t_rx.add_seconds(-h).unwrap(), p).unwrap();

    // Note: t_tx shifts by dt * (1 - clock_drift), which differs from dt by ~1e-12; negligible at 1e-4 m/s.
    let vel_fd = (s_plus.pos_ecef - s_minus.pos_ecef).scale(1.0 / (2.0 * h));
    let vel_err_mps = (s_mid.vel_ecef - vel_fd).norm();
    assert!(
        vel_err_mps < 1e-4,
        "analytical vel_ecef disagrees with central finite diff by {vel_err_mps} m/s"
    );
    // GPS orbital speed in ECEF is ~3.0 - 4.0 km/s (rotating frame)
    let speed = s_mid.vel_ecef.norm();
    assert!(
        speed > 2_500.0 && speed < 4_500.0,
        "unexpected GPS ECEF speed: {speed} m/s"
    );

    let rel_drift_fd = (s_plus.relativistic_clock_s - s_minus.relativistic_clock_s) / (2.0 * h);
    let rel_drift_err = (s_mid.relativistic_clock_drift_s_per_s - rel_drift_fd).abs();
    assert!(
        rel_drift_err < 1e-14,
        "analytical relativistic clock drift disagrees with finite diff by {rel_drift_err} s/s"
    );

    let clk_drift_fd = (s_plus.clock_bias_s - s_minus.clock_bias_s) / (2.0 * h);
    let clk_drift_err = (s_mid.clock_drift_s_per_s - clk_drift_fd).abs();
    assert!(
        clk_drift_err < 1e-15,
        "analytical clock drift disagrees with finite diff by {clk_drift_err} s/s"
    );

    // Rejection of unhealthy, expired, invalid PRN, and corrupt ephemeris
    let mut bad = eph;
    bad.satellite_health = 1;
    assert!(matches!(
        compute_satellite_state(&bad, t_rx, p),
        Err(OrbitError::UnhealthySatellite { prn: 12, health_code: 1 })
    ));

    // Integrity safeguard: if the closest ephemeris is unhealthy or corrupt, select_ephemeris
    // must return None instead of silently falling back to an older healthy ephemeris.
    let mut newer_unhealthy = eph;
    newer_unhealthy.toe = toe.add_seconds(5400.0).unwrap(); // 01:30 unhealthy upload
    newer_unhealthy.toc = newer_unhealthy.toe;
    newer_unhealthy.satellite_health = 1;

    let t_after_outage = toe.add_seconds(6300.0).unwrap(); // 01:45 (both within 7200 s, 01:30 is closer)
    assert!(
        select_ephemeris(&[eph, newer_unhealthy], 12, t_after_outage).is_none(),
        "must not fall back to older healthy ephemeris when closest ephemeris is unhealthy"
    );

    // Closest ephemeris is healthy -> selected even if a further one is unhealthy
    assert!(select_ephemeris(&[eph, newer_unhealthy], 12, t_rx).is_some());

    // Closest ephemeris is corrupt -> rejected without fallback to older healthy one
    let mut newer_corrupt = eph;
    newer_corrupt.toe = toe.add_seconds(5400.0).unwrap();
    newer_corrupt.sqrt_a = 1e60;
    assert!(select_ephemeris(&[eph, newer_corrupt], 12, t_after_outage).is_none());

    // Boundary check: an ephemeris selected at t_rx = toe - 7200.0 s must not be rejected
    // by compute_satellite_state due to the ~0.07 s light-travel time shift.
    let t_rx_boundary = toe.add_seconds(-7200.0).unwrap();
    let eph_list = [eph];
    let selected = select_ephemeris(&eph_list, 12, t_rx_boundary).unwrap();
    assert!(compute_satellite_state(selected, t_rx_boundary, p).is_ok());

    assert!(matches!(
        compute_satellite_state(&eph, toe.add_seconds(7205.0).unwrap(), p),
        Err(OrbitError::EphemerisExpired { prn: 12, .. })
    ));

    // ENU -> ECEF inverse round-trip (used for ANTENNA: DELTA H/E/N ARP shift)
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
fn stress_rinex_obs_and_multi_gnss_nav() {
    // 1. RINEX float parsing edge cases
    assert_eq!(parse_rinex_float("   "), None);
    assert!((parse_rinex_float(" -1.234567890123D-04").unwrap() + 1.234567890123e-4).abs() < 1e-16);
    assert!((parse_rinex_float("  2.5d+03 ").unwrap() - 2500.0).abs() < 1e-12);
    assert_eq!(parse_rinex_float("NaN"), None);

    // 2. Observation file with:
    //    - multi-line SYS / # / OBS TYPES (C1C placed on the 2nd continuation line, column 13!)
    //    - mid-file special event (flag = 4, blank timestamp, 2 comment lines)
    //    - mixed constellations (R, E, G)
    //    - short satellite line where C1C is missing (stripped trailing spaces)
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
    // G05 had truncated line (no column 13) -> skipped safely; only G12 remains
    assert_eq!(obs.epochs[0].observations.len(), 1);
    assert_eq!(obs.epochs[0].observations[0].prn, 12);
    assert!((obs.epochs[0].observations[0].pseudorange_c1c_m - 21_456_789.125).abs() < 1e-6);

    // 3. Multi-GNSS BRDC navigation file: R (4 lines) + S (4 lines) + E (8 lines) + G (8 lines)
    //    followed by feeding parsed GPS ephemeris straight into orbit::compute_satellite_state!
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

    // End-to-end check: parsed observation + parsed ephemeris -> valid GPS orbit position
    let sat = compute_satellite_state(
        eph,
        obs.epochs[0].time,
        obs.epochs[0].observations[0].pseudorange_c1c_m,
    )
    .unwrap();
    let r = sat.pos_ecef.norm();
    assert!(r > 25_000_000.0 && r < 28_000_000.0, "unexpected GPS radius: {r}");

    // Unsupported RINEX 2.11 must be rejected explicitly
    let rinex2 = concat!(
        "     2.11           OBSERVATION DATA    M (MIXED)           RINEX VERSION / TYPE\n",
        "                                                            END OF HEADER       \n",
    );
    assert!(matches!(
        parse_observation_str(rinex2),
        Err(RinexError::UnsupportedVersion { .. })
    ));

    // Non-GPS observation time system (e.g. GLO / BDT) must be rejected explicitly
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

    // RINEX 3.05 multi-GNSS BRDC with 5-line GLONASS record followed by GPS record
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
