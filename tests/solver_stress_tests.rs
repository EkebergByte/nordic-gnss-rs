//! Adversarial stress tests and mathematical verification for `src/solver.rs`.

use nordic_gnss::constants::SPEED_OF_LIGHT;
use nordic_gnss::coords::{enu_rotation_matrix, geodetic_to_ecef};
use nordic_gnss::orbit::{compute_satellite_state, GpsEphemeris};
use nordic_gnss::rinex::{ObservationEpoch, SatelliteObservation};
use nordic_gnss::solver::{
    invert_4x4, solve_epoch, solve_single_point_positioning, SolverConfig, SolverError,
};
use nordic_gnss::time::GpsTime;
use nordic_gnss::types::{Geodetic, SatelliteState, Vec3};

/// Places a synthetic GPS satellite at a given azimuth/elevation [deg] and slant range [m]
/// relative to a receiver on Earth's surface.
fn satellite_at_az_el(
    prn: u8,
    rx_geo: Geodetic,
    rx_ecef: Vec3,
    az_deg: f64,
    el_deg: f64,
    range_m: f64,
    clock_bias_s: f64,
) -> SatelliteState {
    let r = enu_rotation_matrix(rx_geo.lat_rad, rx_geo.lon_rad);
    let e_hat = Vec3::new(r[0][0], r[0][1], r[0][2]);
    let n_hat = Vec3::new(r[1][0], r[1][1], r[1][2]);
    let u_hat = Vec3::new(r[2][0], r[2][1], r[2][2]);

    let az = az_deg.to_radians();
    let el = el_deg.to_radians();
    let los_unit = e_hat
        .scale(el.cos() * az.sin())
        .add_scaled(n_hat, el.cos() * az.cos())
        .add_scaled(u_hat, el.sin());

    SatelliteState {
        prn,
        pos_ecef: rx_ecef + los_unit.scale(range_m),
        vel_ecef: Vec3::zero(),
        clock_bias_s,
        clock_drift_s_per_s: 0.0,
        relativistic_clock_s: 0.0,
        relativistic_clock_drift_s_per_s: 0.0,
        tgd_s: 0.0,
    }
}

trait Vec3Ext {
    fn add_scaled(self, other: Vec3, s: f64) -> Vec3;
}

impl Vec3Ext for Vec3 {
    fn add_scaled(self, other: Vec3, s: f64) -> Vec3 {
        self + other.scale(s)
    }
}

#[test]
fn stress_invert_4x4_pivoting_and_singularity() {
    // 1. Permutation matrix (all zeros on main diagonal -> forces partial pivoting!)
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
            let expected = if r == c { 1.0 } else { 0.0 };
            assert!((prod - expected).abs() < 1e-14);
        }
    }

    // 2. General well-conditioned symmetric matrix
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
            let expected = if r == c { 1.0 } else { 0.0 };
            assert!((prod - expected).abs() < 1e-14);
        }
    }

    // 3. Rank-3 singular matrix (row 3 = row 0 + row 1)
    let singular = [
        [1.0, 2.0, 3.0, 4.0],
        [5.0, 6.0, 7.0, 8.0],
        [2.0, 1.0, 0.0, 3.0],
        [6.0, 8.0, 10.0, 12.0],
    ];
    assert!(matches!(
        invert_4x4(singular),
        Err(SolverError::SingularGeometry { .. })
    ));

    // 4. NaN entry
    let mut bad = mat;
    bad[2][1] = f64::NAN;
    assert!(matches!(
        invert_4x4(bad),
        Err(SolverError::InvalidInput { .. })
    ));
}

#[test]
fn stress_spp_exact_recovery_from_earth_center() {
    // Test Oslo (OSLS) with normal bias, Svalbard (NYA2) with giant +1s bias, and Tromso with -16ms bias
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
            .map(|s| {
                s.pos_ecef.distance(true_ecef) + true_clock_bias_m - SPEED_OF_LIGHT * s.clock_bias_s
            })
            .collect();

        // Start from Earth center (0, 0, 0) — 6,371 km away!
        let sol = solve_single_point_positioning(&sats, &prs, Vec3::zero()).unwrap();

        assert!(sol.iterations <= 8, "took {} iterations", sol.iterations);
        assert_eq!(sol.satellites_used, sats.len());
        assert!(
            sol.pos_ecef.distance(true_ecef) < 1e-6,
            "position error: {} m",
            sol.pos_ecef.distance(true_ecef)
        );
        assert!(
            (sol.clock_bias_m - true_clock_bias_m).abs() < 1e-6,
            "clock error: {} m",
            (sol.clock_bias_m - true_clock_bias_m).abs()
        );
        for &res in &sol.residuals_m {
            assert!(res.abs() < 1e-6, "non-zero noiseless residual: {res} m");
        }

        // Q_ECEF must be symmetric
        for r in 0..4 {
            for c in 0..4 {
                assert!((sol.q_ecef[r][c] - sol.q_ecef[c][r]).abs() < 1e-12);
            }
        }
    }
}

#[test]
fn stress_spp_least_squares_orthogonality_with_noise() {
    // Fundamental theorem of least squares: H^T * r_post == 0 at the converged minimum.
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

    // Check H^T * r_post ≈ 0
    let mut ht_r = [0.0_f64; 4];
    for (s, &res) in sats.iter().zip(sol.residuals_m.iter()) {
        let diff = s.pos_ecef - sol.pos_ecef;
        let rng = diff.norm();
        let h = [-diff.x / rng, -diff.y / rng, -diff.z / rng, 1.0];
        for k in 0..4 {
            ht_r[k] += h[k] * res;
        }
    }
    for (k, &val) in ht_r.iter().enumerate() {
        assert!(val.abs() < 1e-4, "H^T r[{k}] = {val} (expected ~0)");
    }
}

#[test]
fn stress_spp_degenerate_geometries_and_errors() {
    let oslo_geo = Geodetic::from_degrees(59.7366, 10.3679, 250.0);
    let oslo_ecef = geodetic_to_ecef(oslo_geo).unwrap();

    // 1. Fewer than 4 satellites -> InsufficientSatellites
    let three_sats: Vec<SatelliteState> = [10.0, 130.0, 250.0]
        .iter()
        .enumerate()
        .map(|(i, &az)| satellite_at_az_el((i + 1) as u8, oslo_geo, oslo_ecef, az, 45.0, 21e6, 0.0))
        .collect();
    let three_prs = vec![21e6; 3];
    assert!(matches!(
        solve_single_point_positioning(&three_sats, &three_prs, oslo_ecef),
        Err(SolverError::InsufficientSatellites {
            available: 3,
            required: 4
        })
    ));

    // 2. Degenerate cone: ALL 4 satellites at exact same elevation (45°) ->
    //    their unit vectors all share identical Up component = sin(45°), so the Up column
    //    is a scalar multiple of the clock column [1, 1, 1, 1]^T => rank(H) == 3 => SingularGeometry!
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

    // 3. Invalid inputs: NaN pseudorange, mismatched lengths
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
fn stress_solve_epoch_elevation_mask_filters_low_multipath_satellites() {
    // Build 7 real Keplerian GPS ephemerides: 5 high-elevation + 2 very low-elevation
    // (the 2 low-elevation satellites get a +500 m multipath error that must be rejected by the 10° mask).
    let oslo_geo = Geodetic::from_degrees(59.7366, 10.3679, 250.0);
    let oslo_ecef = geodetic_to_ecef(oslo_geo).unwrap();
    let t0 = GpsTime::new(2450, 0.0).unwrap();

    // Generate ephemerides spread around the sky so several are above Oslo at t0
    let mut ephemerides = Vec::new();
    let orbit_angles: [(f64, f64); 12] = [
        (0.0, 50.0),
        (60.0, 70.0),
        (120.0, 60.0),
        (180.0, 80.0),
        (240.0, 40.0),
        (300.0, 65.0),
        (30.0, 10.0),
        (90.0, 15.0),
        (150.0, 120.0),
        (210.0, 110.0),
        (270.0, 130.0),
        (330.0, 95.0),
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

    // Keep all satellites above horizon (el > 0°), and inject +500 m multipath into those with el < 10°
    let mut observations = Vec::new();
    let mut expected_high_count = 0usize;
    let mut low_count = 0usize;

    for eph in &ephemerides {
        // Quick iterative geometric pseudorange so t_tx matches exactly
        let mut pr = 22_000_000.0;
        for _ in 0..3 {
            let st = compute_satellite_state(eph, t0, pr).unwrap();
            pr = st.pos_ecef.distance(oslo_ecef) - SPEED_OF_LIGHT * st.clock_bias_s;
        }
        let st = compute_satellite_state(eph, t0, pr).unwrap();
        let look = nordic_gnss::coords::compute_az_el(oslo_ecef, st.pos_ecef).unwrap();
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
            low_count += 1;
            observations.push(SatelliteObservation {
                prn: eph.prn,
                pseudorange_c1c_m: pr + 500.0, // corrupted low-elevation multipath!
                pseudorange_l2_m: None,
                doppler_d1c_hz: None,
                snr_s1c_dbhz: None,
            });
        }
    }

    assert!(
        expected_high_count >= 4,
        "test setup needs >= 4 high satellites, got {expected_high_count}"
    );
    let epoch = ObservationEpoch {
        time: t0,
        epoch_flag: 0,
        observations,
    };

    let config = SolverConfig {
        initial_position_ecef: Vec3::zero(),
        elevation_mask_deg: 10.0,
        ..SolverConfig::phase1_bare()
    };
    let sol = solve_epoch(&epoch, &ephemerides, &config).unwrap();

    assert_eq!(sol.satellites_used, expected_high_count);
    assert!(
        sol.pos_ecef.distance(oslo_ecef) < 1e-4,
        "low-elevation multipath leaked into solution (low_count={low_count}, err={} m)",
        sol.pos_ecef.distance(oslo_ecef)
    );
}
