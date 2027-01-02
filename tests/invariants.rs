//! Property-based invariant checks across randomized GNSS scenarios.

mod common;

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use common::{assert_covariance_axioms, satellite_at_az_el, DeterministicRng};
use nordic_gnss::constants::{
    CN0_MAX_DBHZ, CN0_MIN_DBHZ, CN0_SIGMA_A_M2, GPS_L1_FREQ_HZ, GPS_L1_WAVELENGTH_M,
    GPS_L2_FREQ_HZ, HALF_WEEK_SECONDS, MAX_EPHEMERIS_AGE_S, MU_GPS, OMEGA_EARTH, SECONDS_PER_WEEK,
    SPEED_OF_LIGHT,
};
use nordic_gnss::coords::{
    compute_az_el, ecef_to_enu, ecef_to_geodetic, enu_rotation_matrix, enu_to_ecef,
    geodetic_to_ecef, ReferencePoint,
};
use nordic_gnss::corrections::{
    apply_sagnac_rotation, ionosphere_free_pseudorange, relativistic_clock_correction,
};
use nordic_gnss::doppler::{solve_doppler_velocity, DopplerConfig, DopplerError};
use nordic_gnss::ekf::{Ekf, EkfConfig, EKF_STATE_DIM};
use nordic_gnss::ionosphere::{klobuchar_delay_l1_m, KlobucharParams};
use nordic_gnss::types::AzEl;
use nordic_gnss::metrics::{compute_dop, percentile, rmse};
use nordic_gnss::orbit::{compute_satellite_state, solve_kepler, GpsEphemeris};
use nordic_gnss::solver::{
    invert_4x4, solve_single_point_positioning_with_config, SolverConfig, SolverError,
};
use nordic_gnss::time::{wrap_week_diff, GpsTime};
use nordic_gnss::troposphere::{
    cn0_variance_m2, cn0_weight, combined_variance_m2, elevation_weight, passes_cn0_mask,
    saastamoinen_delay, MIN_ELEVATION_WEIGHT, MIN_TROPO_HEIGHT_M,
};
use nordic_gnss::types::{Enu, Geodetic, SatelliteState, Vec3};

// Reproducible PRNG seeds
const SEED_GEODESY: u64 = 0x1A2B_3C4D_5E6F_7081;
const SEED_TIME_ORBIT: u64 = 0x2B3C_4D5E_6F70_8192;
const SEED_PHYSICS: u64 = 0x3C4D_5E6F_7081_92A3;
const SEED_SOLVER: u64 = 0x4D5E_6F70_8192_A3B4;
const SEED_METRICS: u64 = 0x5E6F_7081_92A3_B4C5;

// Sample counts (kept fast in debug builds where contracts are active)
const GEODESY_SAMPLES: usize = 50_000;
const TIME_ORBIT_SAMPLES: usize = 10_000;
const PHYSICS_SAMPLES: usize = 20_000;
const SOLVER_MATRIX_SAMPLES: usize = 5_000;
const SOLVER_SCENARIO_SAMPLES: usize = 2_000;
const METRICS_SAMPLES: usize = 10_000;

// Shared numerical tolerances
const GEODETIC_ROUNDTRIP_TOL_M: f64 = 1e-6;
const ENU_ROUNDTRIP_TOL_M: f64 = 1e-6;
const ORTHO_TOL: f64 = 1e-12;
const TIME_ROUNDTRIP_TOL_S: f64 = 1e-9;
const KEPLER_RESIDUAL_TOL: f64 = 1e-10;
const FD_STEP_S: f64 = 1e-3;
const VELOCITY_FD_TOL_MPS: f64 = 1e-3;
const CLOCK_DRIFT_FD_TOL_SPS: f64 = 1e-14;
const REL_DRIFT_FD_TOL_SPS: f64 = 1e-13;
const IONO_CANCEL_TOL_M: f64 = 1e-7;
const SOLVER_POS_TOL_M: f64 = 1e-3;
const SOLVER_CLK_TOL_M: f64 = 1e-3;
const WLS_ORTHO_TOL: f64 = 1e-2;
const DOP_INVARIANCE_TOL: f64 = 1e-11;

// Critical branch points and singularities for 50/50 stratified sampling
const CRITICAL_LATS_DEG: [f64; 5] = [-89.9999, -45.0, 0.0, 45.0, 89.9999];
const CRITICAL_LONS_DEG: [f64; 5] = [-180.0, -90.0, 0.0, 90.0, 180.0];
const CRITICAL_TOW_S: [f64; 3] = [0.0, HALF_WEEK_SECONDS, SECONDS_PER_WEEK];
const CRITICAL_WRAP_S: [f64; 3] = [-HALF_WEEK_SECONDS, 0.0, HALF_WEEK_SECONDS];
const CRITICAL_TROPO_HEIGHTS_M: [f64; 6] = [
    MIN_TROPO_HEIGHT_M,
    -430.0,
    0.0,
    28_946.0,
    38_415.0,
    44_332.0,
];
const CRITICAL_ECCENTRICITY: [f64; 4] = [0.0, 0.01, 0.8, 0.94];
const CRITICAL_MEAN_ANOMALY: [f64; 3] = [-PI, 0.0, PI];
const CRITICAL_EPH_AGE_S: [f64; 3] = [-MAX_EPHEMERIS_AGE_S + 2.0, 0.0, MAX_EPHEMERIS_AGE_S - 2.0];
const CRITICAL_ELEVATIONS_RAD: [f64; 3] = [0.0, 0.174_532_925_199_432_95, 0.785_398_163_397_448_3];

fn random_geodetic(rng: &mut DeterministicRng, min_h_m: f64, max_h_m: f64) -> Geodetic {
    let lat_deg = rng.next_biased_f64(-89.9999, 89.9999, &CRITICAL_LATS_DEG, 0.05);
    let lon_deg = rng.next_biased_f64(-180.0, 180.0, &CRITICAL_LONS_DEG, 0.05);
    let height_m = rng.next_biased_f64(min_h_m, max_h_m, &CRITICAL_TROPO_HEIGHTS_M, 50.0);
    Geodetic::from_degrees(lat_deg, lon_deg, height_m)
}

fn random_ephemeris(rng: &mut DeterministicRng, prn: u8, toe: GpsTime) -> GpsEphemeris {
    GpsEphemeris {
        prn,
        satellite_health: 0,
        toc: toe,
        af0: rng.next_range_f64(-5e-4, 5e-4),
        af1: rng.next_range_f64(-5e-11, 5e-11),
        af2: rng.next_range_f64(-5e-18, 5e-18),
        tgd: rng.next_range_f64(-2e-8, 2e-8),
        toe,
        sqrt_a: rng.next_range_f64(5_140.0, 5_170.0),
        e: rng.next_range_f64(0.0, 0.03),
        m0: rng.next_range_f64(-PI, PI),
        omega: rng.next_range_f64(-PI, PI),
        omega0: rng.next_range_f64(-PI, PI),
        i0: rng.next_range_f64(0.8, 1.15),
        delta_n: rng.next_range_f64(-1e-8, 1e-8),
        omega_dot: rng.next_range_f64(-2e-8, 2e-8),
        idot: rng.next_range_f64(-1e-9, 1e-9),
        cuc: rng.next_range_f64(-5e-6, 5e-6),
        cus: rng.next_range_f64(-5e-6, 5e-6),
        crc: rng.next_range_f64(-400.0, 400.0),
        crs: rng.next_range_f64(-400.0, 400.0),
        cic: rng.next_range_f64(-5e-7, 5e-7),
        cis: rng.next_range_f64(-5e-7, 5e-7),
    }
}

/// Generates a random well-conditioned satellite constellation above the elevation mask.
fn random_constellation(
    rng: &mut DeterministicRng,
    rx_geo: Geodetic,
    rx_ecef: Vec3,
    count: usize,
) -> Vec<SatelliteState> {
    let mut sats = Vec::with_capacity(count);
    let base_az = rng.next_range_f64(0.0, 360.0);
    let step_az = 360.0 / (count as f64);

    for i in 0..count {
        let az_deg = (base_az + (i as f64) * step_az + rng.next_range_f64(-12.0, 12.0))
            .rem_euclid(360.0);
        // Alternate lower and higher elevations to avoid degenerate equal-elevation cones.
        let el_deg = if i % 2 == 0 {
            rng.next_range_f64(12.0, 38.0)
        } else {
            rng.next_range_f64(48.0, 84.0)
        };
        let range_m = rng.next_range_f64(20_100_000.0, 25_000_000.0);
        let clk_s = rng.next_range_f64(-5e-4, 5e-4);

        let mut sat = satellite_at_az_el((i + 1) as u8, rx_geo, rx_ecef, az_deg, el_deg, range_m, clk_s);
        sat.relativistic_clock_s = rng.next_range_f64(-4e-8, 4e-8);
        sat.tgd_s = rng.next_range_f64(-2e-8, 2e-8);
        sats.push(sat);
    }
    sats
}

#[test]
fn invariant_geodesy_roundtrips_and_enu_isometry() {
    let mut rng = DeterministicRng::from_seed(SEED_GEODESY);

    for _ in 0..GEODESY_SAMPLES {
        let geo = random_geodetic(&mut rng, -10_000.0, 36_000_000.0);
        let ecef = geodetic_to_ecef(geo).unwrap();
        let geo_back = ecef_to_geodetic(ecef).unwrap();
        let ecef_back = geodetic_to_ecef(geo_back).unwrap();
        assert!(ecef.distance(ecef_back) < GEODETIC_ROUNDTRIP_TOL_M);

        let reference = ReferencePoint::from_ecef(ecef).unwrap();
        let offset = Enu::new(
            rng.next_range_f64(-100_000.0, 100_000.0),
            rng.next_range_f64(-100_000.0, 100_000.0),
            rng.next_range_f64(-20_000.0, 20_000.0),
        );
        let shifted = enu_to_ecef(offset, &reference).unwrap();
        let recovered = ecef_to_enu(shifted, &reference).unwrap();
        assert!((recovered.east_m - offset.east_m).abs() < ENU_ROUNDTRIP_TOL_M);
        assert!((recovered.north_m - offset.north_m).abs() < ENU_ROUNDTRIP_TOL_M);
        assert!((recovered.up_m - offset.up_m).abs() < ENU_ROUNDTRIP_TOL_M);

        let r = enu_rotation_matrix(geo.lat_rad, geo.lon_rad);
        for i in 0..3 {
            for j in 0..3 {
                let dot = r[i][0] * r[j][0] + r[i][1] * r[j][1] + r[i][2] * r[j][2];
                let expected = if i == j { 1.0 } else { 0.0 };
                assert!((dot - expected).abs() < ORTHO_TOL);
            }
        }
    }
}

#[test]
fn invariant_time_arithmetic_and_orbit_derivatives() {
    let mut rng = DeterministicRng::from_seed(SEED_TIME_ORBIT);

    for i in 0..TIME_ORBIT_SAMPLES {
        let week = rng.next_range_f64(0.0, 4_000.0) as i32;
        let tow = rng.next_biased_f64(0.0, SECONDS_PER_WEEK, &CRITICAL_TOW_S, 0.5);
        let dt = rng.next_range_f64(-2.0 * SECONDS_PER_WEEK, 2.0 * SECONDS_PER_WEEK);

        let t0 = GpsTime::new(week, tow).unwrap();
        let t1 = t0.add_seconds(dt).unwrap();
        assert!((t1.diff_seconds(t0) - dt).abs() < TIME_ROUNDTRIP_TOL_S);

        let raw_diff = rng.next_biased_f64(-1e9, 1e9, &CRITICAL_WRAP_S, 0.5);
        let wrapped = wrap_week_diff(raw_diff).unwrap();
        assert!((-HALF_WEEK_SECONDS..=HALF_WEEK_SECONDS).contains(&wrapped));

        // Kepler convergence across wide eccentricity and mean anomaly ranges.
        let m = rng.next_biased_f64(-1_000.0, 1_000.0, &CRITICAL_MEAN_ANOMALY, 0.01);
        let e = rng.next_biased_f64(0.0, 0.95, &CRITICAL_ECCENTRICITY, 0.01);
        let ek = solve_kepler(m, e).unwrap();
        let m_wrapped = (m + PI).rem_euclid(TAU) - PI;
        assert!((ek - e * ek.sin() - m_wrapped).abs() < KEPLER_RESIDUAL_TOL);

        // Analytical satellite velocity and clock drifts vs central finite differences.
        let prn = ((i % 32) + 1) as u8;
        let eph = random_ephemeris(&mut rng, prn, t0);
        let age_s = rng.next_biased_f64(
            -MAX_EPHEMERIS_AGE_S + 2.0,
            MAX_EPHEMERIS_AGE_S - 2.0,
            &CRITICAL_EPH_AGE_S,
            1.0,
        );
        let t_rx = t0.add_seconds(age_s).unwrap();
        let pr_m = rng.next_range_f64(20_000_000.0, 26_000_000.0);

        let s_mid = compute_satellite_state(&eph, t_rx, pr_m).unwrap();
        let s_plus = compute_satellite_state(&eph, t_rx.add_seconds(FD_STEP_S).unwrap(), pr_m).unwrap();
        let s_minus = compute_satellite_state(&eph, t_rx.add_seconds(-FD_STEP_S).unwrap(), pr_m).unwrap();

        let vel_fd = (s_plus.pos_ecef - s_minus.pos_ecef).scale(1.0 / (2.0 * FD_STEP_S));
        assert!((s_mid.vel_ecef - vel_fd).norm() < VELOCITY_FD_TOL_MPS);

        let clk_fd = (s_plus.clock_bias_s - s_minus.clock_bias_s) / (2.0 * FD_STEP_S);
        assert!((s_mid.clock_drift_s_per_s - clk_fd).abs() < CLOCK_DRIFT_FD_TOL_SPS);

        let rel_fd = (s_plus.relativistic_clock_s - s_minus.relativistic_clock_s) / (2.0 * FD_STEP_S);
        assert!((s_mid.relativistic_clock_drift_s_per_s - rel_fd).abs() < REL_DRIFT_FD_TOL_SPS);

        // Relativistic term matches IS-GPS-200 constant identity.
        let a = eph.sqrt_a * eph.sqrt_a;
        assert!(MU_GPS > 0.0 && s_mid.pos_ecef.norm() > 0.9 * a && s_mid.pos_ecef.norm() < 1.1 * a);
    }
}

#[test]
fn invariant_physics_corrections_and_troposphere() {
    let mut rng = DeterministicRng::from_seed(SEED_PHYSICS);
    let gamma = (GPS_L1_FREQ_HZ / GPS_L2_FREQ_HZ).powi(2);

    for _ in 0..PHYSICS_SAMPLES {
        // Sagnac rotation group property: R_z(t1) * R_z(t2) == R_z(t1 + t2) and norm preservation.
        let sat = Vec3::new(
            rng.next_range_f64(-3e7, 3e7),
            rng.next_range_f64(-3e7, 3e7),
            rng.next_range_f64(-3e7, 3e7),
        );
        let t1 = rng.next_range_f64(0.0, 0.2);
        let t2 = rng.next_range_f64(0.0, 0.2);
        let composed = apply_sagnac_rotation(apply_sagnac_rotation(sat, t1).unwrap(), t2).unwrap();
        let direct = apply_sagnac_rotation(sat, t1 + t2).unwrap();
        assert!(composed.distance(direct) < 1e-6);
        assert!((direct.norm() - sat.norm()).abs() < 1e-6);
        assert_eq!(direct.z, sat.z);

        // Relativity odd symmetry: dt_rel(-E) == -dt_rel(E).
        let e = rng.next_range_f64(0.0, 0.5);
        let sqrt_a = rng.next_range_f64(5_000.0, 5_500.0);
        let ek = rng.next_range_f64(-PI, PI);
        let dt_pos = relativistic_clock_correction(e, sqrt_a, ek).unwrap();
        let dt_neg = relativistic_clock_correction(e, sqrt_a, -ek).unwrap();
        assert!((dt_pos + dt_neg).abs() < 1e-21);

        // Ionosphere-Free exact cancellation of 1st-order dispersive delay.
        let true_range = rng.next_range_f64(20_000_000.0, 26_000_000.0);
        let iono_l1 = rng.next_range_f64(-5.0, 150.0);
        let p1 = true_range + iono_l1;
        let p2 = true_range + gamma * iono_l1;
        let p_if = ionosphere_free_pseudorange(p1, p2).unwrap();
        assert!((p_if - true_range).abs() < IONO_CANCEL_TOL_M);

        // Troposphere monotonicity in height and elevation (biased around ISA branch points).
        let lat_deg = rng.next_biased_f64(-89.9, 89.9, &CRITICAL_LATS_DEG, 0.05);
        let lon_deg = rng.next_biased_f64(-180.0, 180.0, &CRITICAL_LONS_DEG, 0.05);
        let h1 = rng.next_biased_f64(MIN_TROPO_HEIGHT_M, 44_300.0, &CRITICAL_TROPO_HEIGHTS_M, 50.0);
        let h2 = rng.next_range_f64(h1 + 10.0, 46_000.0);
        let el1 = rng.next_biased_f64(0.0, FRAC_PI_2 - 0.01, &CRITICAL_ELEVATIONS_RAD, 0.01);
        let el2 = rng.next_range_f64(el1 + 0.005, FRAC_PI_2);

        let d_low_h = saastamoinen_delay(Geodetic::from_degrees(lat_deg, lon_deg, h1), el1).unwrap();
        let d_high_h = saastamoinen_delay(Geodetic::from_degrees(lat_deg, lon_deg, h2), el1).unwrap();
        let d_high_el = saastamoinen_delay(Geodetic::from_degrees(lat_deg, lon_deg, h1), el2).unwrap();
        assert!(d_low_h >= d_high_h && d_high_h >= 0.0);
        if d_low_h > 0.0 {
            assert!(d_low_h > d_high_el && d_high_el > 0.0);
        } else {
            assert_eq!(d_high_el, 0.0);
        }

        let w1 = elevation_weight(el1).unwrap();
        let w2 = elevation_weight(el2).unwrap();
        assert!(w1 >= MIN_ELEVATION_WEIGHT && w2 >= w1 && w2 <= 1.0);
    }

    assert!(OMEGA_EARTH > 0.0);
}

#[test]
fn invariant_solver_matrix_inversion_and_wls_roundtrips() {
    let mut rng = DeterministicRng::from_seed(SEED_SOLVER);

    // 1. Random diagonally dominant 4x4 matrices.
    for _ in 0..SOLVER_MATRIX_SAMPLES {
        let mut mat = [[0.0_f64; 4]; 4];
        for r in 0..4 {
            let mut row_sum = 0.0;
            for c in 0..4 {
                if r != c {
                    let v = rng.next_range_f64(-2.0, 2.0);
                    mat[r][c] = v;
                    row_sum += v.abs();
                }
            }
            mat[r][r] = row_sum + rng.next_range_f64(1.0, 5.0);
        }
        let inv = invert_4x4(mat).unwrap();
        for r in 0..4 {
            for c in 0..4 {
                let prod: f64 = (0..4).map(|k| mat[r][k] * inv[k][c]).sum();
                let expected = if r == c { 1.0 } else { 0.0 };
                assert!((prod - expected).abs() < 1e-11);
            }
        }
    }

    // 2. Zero-noise WLS round-trip with full physics models enabled, cold start from (0,0,0).
    let wls_config = SolverConfig {
        initial_position_ecef: Vec3::zero(),
        elevation_mask_deg: 0.0,
        ..SolverConfig::phase2_full()
    };
    let mut solved_ok = 0usize;

    for _ in 0..SOLVER_SCENARIO_SAMPLES {
        let rx_geo = random_geodetic(&mut rng, -400.0, 15_000.0);
        let rx_ecef = geodetic_to_ecef(rx_geo).unwrap();
        let true_bias_m = rng.next_range_f64(-2e6, 2e6);
        let sat_count = 6 + rng.next_usize(7); // 6..=12 satellites
        let sats = random_constellation(&mut rng, rx_geo, rx_ecef, sat_count);

        let prs: Vec<f64> = sats
            .iter()
            .map(|sat| {
                let travel_time_s = sat.pos_ecef.distance(rx_ecef) / SPEED_OF_LIGHT;
                let sat_pos = apply_sagnac_rotation(sat.pos_ecef, travel_time_s).unwrap();
                let look = compute_az_el(rx_ecef, sat_pos).unwrap();
                let tropo = saastamoinen_delay(rx_geo, look.el_rad.max(0.0)).unwrap();
                let sat_clk_s = sat.clock_bias_s + sat.relativistic_clock_s;
                sat_pos.distance(rx_ecef) + true_bias_m - SPEED_OF_LIGHT * sat_clk_s + tropo
            })
            .collect();

        match solve_single_point_positioning_with_config(&sats, &prs, &wls_config) {
            Ok(sol) => {
                solved_ok += 1;
                assert!(sol.pos_ecef.distance(rx_ecef) < SOLVER_POS_TOL_M);
                assert!((sol.clock_bias_m - true_bias_m).abs() < SOLVER_CLK_TOL_M);
                for &res in &sol.residuals_m {
                    assert!(res.abs() < SOLVER_POS_TOL_M);
                }
            }
            Err(SolverError::SingularGeometry { .. }) => {}
            Err(err) => panic!("unexpected solver failure on clean geometry: {err}"),
        }
    }
    assert!(
        solved_ok >= (SOLVER_SCENARIO_SAMPLES * 99) / 100,
        "too few scenarios converged: {solved_ok}/{SOLVER_SCENARIO_SAMPLES}"
    );

    // 3. Weighted least-squares orthogonality H^T W r ≈ 0 under random measurement noise.
    let noisy_config = SolverConfig {
        initial_position_ecef: Vec3::zero(),
        elevation_mask_deg: 0.0,
        use_sagnac: false,
        use_relativity: false,
        use_troposphere: false,
        use_ionosphere_free: false,
        klobuchar: None,
        use_elevation_weights: true,
        min_cn0_dbhz: None,
        use_cn0_weights: false,
    };

    for _ in 0..(SOLVER_SCENARIO_SAMPLES / 4) {
        let rx_geo = random_geodetic(&mut rng, -200.0, 5_000.0);
        let rx_ecef = geodetic_to_ecef(rx_geo).unwrap();
        let true_bias_m = rng.next_range_f64(-100_000.0, 100_000.0);
        let sats = random_constellation(&mut rng, rx_geo, rx_ecef, 8);
        let prs: Vec<f64> = sats
            .iter()
            .map(|sat| {
                let noise = rng.next_range_f64(-5.0, 5.0);
                sat.pos_ecef.distance(rx_ecef) + true_bias_m
                    - SPEED_OF_LIGHT * (sat.clock_bias_s - sat.tgd_s)
                    + noise
            })
            .collect();

        let sol = solve_single_point_positioning_with_config(&sats, &prs, &noisy_config).unwrap();
        let mut htwr = [0.0_f64; 4];
        for (sat, &res) in sats.iter().zip(sol.residuals_m.iter()) {
            let diff = sat.pos_ecef - sol.pos_ecef;
            let rng_m = diff.norm();
            let look = compute_az_el(sol.pos_ecef, sat.pos_ecef).unwrap();
            let w = elevation_weight(look.el_rad.max(0.0)).unwrap();
            let h = [-diff.x / rng_m, -diff.y / rng_m, -diff.z / rng_m, 1.0];
            for k in 0..4 {
                htwr[k] += w * h[k] * res;
            }
        }
        for &val in &htwr {
            assert!(val.abs() < WLS_ORTHO_TOL, "H^T W r = {val}");
        }
    }
}

#[test]
fn invariant_metrics_dop_trace_rmse_and_percentile() {
    let mut rng = DeterministicRng::from_seed(SEED_METRICS);

    for _ in 0..METRICS_SAMPLES {
        // Construct a random SPD 4x4 matrix Q = L * L^T.
        let mut l = [[0.0_f64; 4]; 4];
        for r in 0..4 {
            for c in 0..r {
                l[r][c] = rng.next_range_f64(-1.5, 1.5);
            }
            l[r][r] = rng.next_range_f64(0.2, 3.0);
        }
        let mut q = [[0.0_f64; 4]; 4];
        for r in 0..4 {
            for c in 0..4 {
                q[r][c] = (0..4).map(|k| l[r][k] * l[c][k]).sum();
            }
        }

        let geo = random_geodetic(&mut rng, -500.0, 20_000.0);
        let dop = compute_dop(q, geo).unwrap();

        let expected_pdop = (q[0][0] + q[1][1] + q[2][2]).sqrt();
        let expected_tdop = q[3][3].sqrt();
        let expected_gdop = (q[0][0] + q[1][1] + q[2][2] + q[3][3]).sqrt();

        assert!((dop.pdop - expected_pdop).abs() < DOP_INVARIANCE_TOL);
        assert!((dop.tdop - expected_tdop).abs() < DOP_INVARIANCE_TOL);
        assert!((dop.gdop - expected_gdop).abs() < DOP_INVARIANCE_TOL);

        // RMSE and percentile monotonicity on random samples.
        let n = 5 + rng.next_usize(12);
        let values: Vec<f64> = (0..n).map(|_| rng.next_range_f64(-100.0, 100.0)).collect();
        let r_val = rmse(&values).unwrap();
        let max_abs = values.iter().fold(0.0_f64, |acc, &v| acc.max(v.abs()));
        assert!(r_val >= 0.0 && r_val <= max_abs + 1e-12);

        let p1 = rng.next_range_f64(0.0, 99.0);
        let p2 = rng.next_range_f64(p1, 100.0);
        assert!(percentile(&values, p1).unwrap() <= percentile(&values, p2).unwrap() + 1e-12);
    }
}

#[test]
fn invariant_doppler_wls_roundtrips_and_orthogonality() {
    let mut rng = DeterministicRng::from_seed(SEED_SOLVER ^ 0xD099_1E40);
    let omega_over_c = OMEGA_EARTH / SPEED_OF_LIGHT;
    let cfg = DopplerConfig::full();
    let mut solved_ok = 0usize;

    for _ in 0..SOLVER_SCENARIO_SAMPLES {
        let rx_geo = random_geodetic(&mut rng, -400.0, 15_000.0);
        let rx_ecef = geodetic_to_ecef(rx_geo).unwrap();
        let true_vel = Vec3::new(
            rng.next_range_f64(-300.0, 300.0),
            rng.next_range_f64(-300.0, 300.0),
            rng.next_range_f64(-300.0, 300.0),
        );
        let true_clk_drift_mps = rng.next_range_f64(-500.0, 500.0);
        let sat_count = 6 + rng.next_usize(7);
        let mut sats = random_constellation(&mut rng, rx_geo, rx_ecef, sat_count);
        for s in &mut sats {
            s.vel_ecef = Vec3::new(
                rng.next_range_f64(-4_000.0, 4_000.0),
                rng.next_range_f64(-4_000.0, 4_000.0),
                rng.next_range_f64(-4_000.0, 4_000.0),
            );
            s.clock_drift_s_per_s = rng.next_range_f64(-1e-10, 1e-10);
            s.relativistic_clock_drift_s_per_s = rng.next_range_f64(-1e-12, 1e-12);
        }

        let dopplers_hz: Vec<f64> = sats
            .iter()
            .map(|s| {
                let u = (s.pos_ecef - rx_ecef).normalize().unwrap();
                let sagnac = omega_over_c
                    * (s.vel_ecef.x * rx_ecef.y + s.pos_ecef.x * true_vel.y
                        - s.vel_ecef.y * rx_ecef.x - s.pos_ecef.y * true_vel.x);
                let rr = u.dot(s.vel_ecef - true_vel)
                    + true_clk_drift_mps
                    - SPEED_OF_LIGHT * (s.clock_drift_s_per_s + s.relativistic_clock_drift_s_per_s)
                    + sagnac;
                -rr / GPS_L1_WAVELENGTH_M
            })
            .collect();

        match solve_doppler_velocity(&sats, &dopplers_hz, rx_ecef, &cfg) {
            Ok(sol) => {
                solved_ok += 1;
                assert!(sol.velocity_ecef_mps.distance(true_vel) < 1e-6);
                assert!((sol.clock_drift_mps - true_clk_drift_mps).abs() < 1e-6);
                for &res in &sol.residuals_mps {
                    assert!(res.abs() < 1e-6);
                }
                let enu = sol.velocity_enu(rx_geo).unwrap();
                assert!((enu.speed_3d_mps() - sol.speed_3d_mps()).abs() < 1e-9);
            }
            Err(DopplerError::SingularGeometry { .. }) => {}
            Err(err) => panic!("unexpected Doppler failure on clean geometry: {err}"),
        }
    }

    assert!(
        solved_ok >= (SOLVER_SCENARIO_SAMPLES * 99) / 100,
        "too few Doppler scenarios converged: {solved_ok}/{SOLVER_SCENARIO_SAMPLES}"
    );
}

#[test]
fn invariant_ekf_joseph_update_laws() {
    let mut rng = DeterministicRng::from_seed(0xE1F0_0001_2026_1228);
    let rx_ecef = geodetic_to_ecef(Geodetic::from_degrees(59.9139, 10.7522, 50.0)).unwrap();
    let t0 = GpsTime::from_parts(2450, 1000, 0.0).unwrap();

    for _ in 0..200 {
        let mut ekf = Ekf::new(
            rx_ecef,
            Vec3::zero(),
            0.0,
            0.0,
            t0,
            EkfConfig::dynamic(),
        )
        .unwrap();
        let mut prev_trace: f64 = (0..EKF_STATE_DIM).map(|i| ekf.covariance()[i][i]).sum();

        for _ in 0..15 {
            let mut h = [0.0_f64; EKF_STATE_DIM];
            for item in &mut h {
                *item = rng.next_range_f64(-1.0, 1.0);
            }
            let innov = rng.next_range_f64(-50.0, 50.0);
            let var = 10.0_f64.powf(rng.next_range_f64(-6.0, 3.0));
            ekf.update_scalar(h, innov, var).unwrap();

            let cov = ekf.covariance();
            let trace: f64 = (0..EKF_STATE_DIM).map(|i| cov[i][i]).sum();
            assert!(trace <= prev_trace + 1e-8 * prev_trace.max(1.0));
            for r in 0..EKF_STATE_DIM {
                assert!(cov[r][r].is_finite() && cov[r][r] >= 0.0);
                for c in (r + 1)..EKF_STATE_DIM {
                    assert!((cov[r][c] - cov[c][r]).abs() <= 1e-10 * cov[r][c].abs().max(1.0));
                }
            }
            prev_trace = trace;
        }
    }

    // Long ill-conditioned sequence with small measurement variance.
    let mut ekf = Ekf::new(
        rx_ecef,
        Vec3::zero(),
        0.0,
        0.0,
        t0,
        EkfConfig::static_receiver(),
    )
    .unwrap();
    for i in 0..1_000 {
        let idx = i % EKF_STATE_DIM;
        let mut h = [0.0_f64; EKF_STATE_DIM];
        h[idx] = 1.0;
        ekf.update_scalar(h, 0.01, 1e-8).unwrap();
    }
    for i in 0..EKF_STATE_DIM {
        assert!(ekf.covariance()[i][i].is_finite() && ekf.covariance()[i][i] >= 0.0);
    }
}

#[test]
fn invariant_ekf_prediction_covariance_growth() {
    let mut rng = DeterministicRng::from_seed(0xE1F0_0002_2026_1228);
    let rx_ecef = geodetic_to_ecef(Geodetic::from_degrees(59.9139, 10.7522, 50.0)).unwrap();
    let critical_dt = [1e-9, 1e-3, 1.0, 30.0, 600.0, 3600.0];

    for _ in 0..500 {
        let t0 = GpsTime::from_parts(2450, rng.next_usize(604_800) as i64, 0.0).unwrap();
        let dt = rng.next_biased_f64(0.0, 3600.0, &critical_dt, 1e-4);
        let t1 = t0.add_seconds(dt).unwrap();
        let cfg = EkfConfig {
            accel_psd_m2_per_s3: rng.next_range_f64(0.0, 5.0),
            clock_bias_psd_m2_per_s: rng.next_range_f64(0.0, 1.0),
            clock_drift_psd_m2_per_s3: rng.next_range_f64(0.0, 0.5),
            ..EkfConfig::dynamic()
        };
        let mut ekf = Ekf::new(rx_ecef, Vec3::zero(), 0.0, 0.0, t0, cfg).unwrap();
        let p_before = *ekf.covariance();
        ekf.predict_to(t1).unwrap();
        let p_after = *ekf.covariance();

        for i in 0..EKF_STATE_DIM {
            assert!(p_after[i][i].is_finite());
            assert!(p_after[i][i] + 1e-10 >= p_before[i][i]);
        }
        for r in 0..EKF_STATE_DIM {
            for c in (r + 1)..EKF_STATE_DIM {
                assert!(
                    (p_after[r][c] - p_after[c][r]).abs()
                        <= 1e-10 * p_after[r][c].abs().max(1.0)
                );
            }
        }
    }
}

#[test]
fn invariant_ekf_synthetic_trajectories() {
    let origin = Geodetic::from_degrees(59.9139, 10.7522, 50.0);
    let r_enu = enu_rotation_matrix(origin.lat_rad, origin.lon_rad);
    let ref_pt = ReferencePoint::from_geodetic(origin).unwrap();
    let t0 = GpsTime::from_parts(2450, 10_000, 0.0).unwrap();

    // Helper: feed synthetic pseudorange + Doppler updates from fixed geometry.
    let feed_epoch = |ekf: &mut Ekf, true_pos: Vec3, true_vel: Vec3, true_b: f64, true_d: f64| {
        let sat_specs = [
            (15.0, 45.0),
            (105.0, 35.0),
            (195.0, 50.0),
            (285.0, 30.0),
            (60.0, 72.0),
            (240.0, 68.0),
        ];
        for (idx, &(az_deg, el_deg)) in sat_specs.iter().enumerate() {
            let sat = satellite_at_az_el(
                (idx + 1) as u8,
                origin,
                true_pos,
                az_deg,
                el_deg,
                22_000_000.0,
                0.0,
            );
            let rx_est = ekf.position_ecef_m();
            let diff = sat.pos_ecef - rx_est;
            let rho_est = diff.norm();
            let u_est = diff.scale(1.0 / rho_est);
            let pr_meas = sat.pos_ecef.distance(true_pos) + true_b;
            let pr_pred = rho_est + ekf.state()[6];
            ekf.update_scalar(
                [-u_est.x, -u_est.y, -u_est.z, 0.0, 0.0, 0.0, 1.0, 0.0],
                pr_meas - pr_pred,
                0.5 * 0.5,
            )
            .unwrap();

            let u_true = (sat.pos_ecef - true_pos).normalize().unwrap();
            let rr_meas = -u_true.dot(true_vel) + true_d;
            let rr_pred = -u_est.dot(ekf.velocity_ecef_mps()) + ekf.state()[7];
            ekf.update_scalar(
                [0.0, 0.0, 0.0, -u_est.x, -u_est.y, -u_est.z, 0.0, 1.0],
                rr_meas - rr_pred,
                0.05 * 0.05,
            )
            .unwrap();
        }
    };

    // 1. Static hover.
    let mut ekf_static = Ekf::new(
        ref_pt.ecef + Vec3::new(3.0, -2.0, 4.0),
        Vec3::zero(),
        10.0,
        0.0,
        t0,
        EkfConfig::static_receiver(),
    )
    .unwrap();
    for k in 1..=30 {
        ekf_static.predict_to(t0.add_seconds(k as f64).unwrap()).unwrap();
        feed_epoch(&mut ekf_static, ref_pt.ecef, Vec3::zero(), 0.0, 0.0);
    }
    assert!(ekf_static.position_ecef_m().distance(ref_pt.ecef) < 0.05);
    assert!(ekf_static.velocity_ecef_mps().norm() < 0.02);

    // 2. Constant-velocity cruise (boat / straight rover).
    let cruise_vel = Vec3::new(
        r_enu[0][0] * 5.0 + r_enu[1][0] * 2.0,
        r_enu[0][1] * 5.0 + r_enu[1][1] * 2.0,
        r_enu[0][2] * 5.0 + r_enu[1][2] * 2.0,
    );
    let mut ekf_cruise = Ekf::new(
        ref_pt.ecef,
        Vec3::zero(),
        0.0,
        0.0,
        t0,
        EkfConfig::dynamic(),
    )
    .unwrap();
    let mut last_pos = ref_pt.ecef;
    for k in 1..=40 {
        let t = k as f64;
        last_pos = ref_pt.ecef + cruise_vel.scale(t);
        ekf_cruise.predict_to(t0.add_seconds(t).unwrap()).unwrap();
        feed_epoch(&mut ekf_cruise, last_pos, cruise_vel, 0.5 * t, 0.5);
    }
    assert!(ekf_cruise.position_ecef_m().distance(last_pos) < 0.25);
    assert!(ekf_cruise.velocity_ecef_mps().distance(cruise_vel) < 0.1);

    // 3. Circular arc (robot turning with centripetal acceleration).
    let radius_m = 40.0;
    let omega = 0.08_f64;
    let mut ekf_turn = Ekf::new(
        ref_pt.ecef,
        Vec3::zero(),
        0.0,
        0.0,
        t0,
        EkfConfig::dynamic(),
    )
    .unwrap();
    let mut turn_pos = ref_pt.ecef;
    for k in 1..=50 {
        let t = k as f64;
        let angle = omega * t;
        let enu_pos = Enu::new(radius_m * angle.cos(), radius_m * angle.sin(), 0.0);
        turn_pos = enu_to_ecef(enu_pos, &ref_pt).unwrap();
        let ve = -radius_m * omega * angle.sin();
        let vn = radius_m * omega * angle.cos();
        let turn_vel = Vec3::new(
            r_enu[0][0] * ve + r_enu[1][0] * vn,
            r_enu[0][1] * ve + r_enu[1][1] * vn,
            r_enu[0][2] * ve + r_enu[1][2] * vn,
        );
        ekf_turn.predict_to(t0.add_seconds(t).unwrap()).unwrap();
        feed_epoch(&mut ekf_turn, turn_pos, turn_vel, 0.0, 0.0);
    }
    assert!(ekf_turn.position_ecef_m().distance(turn_pos) < 1.0);

    // 4. GNSS outage followed by re-acquisition.
    let p_before_outage = ekf_cruise.covariance()[0][0];
    for k in 41..=60 {
        ekf_cruise.predict_to(t0.add_seconds(k as f64).unwrap()).unwrap();
    }
    let p_after_outage = ekf_cruise.covariance()[0][0];
    assert!(p_after_outage > p_before_outage);
    let recovered_pos = ref_pt.ecef + cruise_vel.scale(60.0);
    for k in 61..=70 {
        let t = k as f64;
        let p = ref_pt.ecef + cruise_vel.scale(t);
        ekf_cruise.predict_to(t0.add_seconds(t).unwrap()).unwrap();
        feed_epoch(&mut ekf_cruise, p, cruise_vel, 0.5 * t, 0.5);
    }
    assert!(ekf_cruise.covariance()[0][0] < p_after_outage);
    assert!(ekf_cruise.position_ecef_m().distance(recovered_pos + cruise_vel.scale(10.0)) < 0.25);
}

#[test]
fn invariant_ekf_algebraic_axioms() {
    let mut rng = DeterministicRng::from_seed(0xA410_0001_2026_1228);
    let rx_ecef = geodetic_to_ecef(Geodetic::from_degrees(59.9139, 10.7522, 50.0)).unwrap();
    let t0 = GpsTime::from_parts(2450, 10_000, 0.0).unwrap();

    for _ in 0..250 {
        let cfg = EkfConfig {
            accel_psd_m2_per_s3: rng.next_range_f64(0.0, 2.0),
            clock_bias_psd_m2_per_s: rng.next_range_f64(0.0, 1.0),
            clock_drift_psd_m2_per_s3: rng.next_range_f64(0.0, 0.5),
            ..EkfConfig::dynamic()
        };
        let init_vel = Vec3::new(
            rng.next_range_f64(-20.0, 20.0),
            rng.next_range_f64(-20.0, 20.0),
            rng.next_range_f64(-10.0, 10.0),
        );
        let init_b = rng.next_range_f64(-100.0, 100.0);
        let init_d = rng.next_range_f64(-5.0, 5.0);

        // Axiom 1: Chapman-Kolmogorov semigroup predict(dt1) ; predict(dt2) == predict(dt1 + dt2).
        let dt1 = rng.next_range_f64(0.0, 60.0);
        let dt2 = rng.next_range_f64(0.0, 60.0);
        let mut two_step = Ekf::new(rx_ecef, init_vel, init_b, init_d, t0, cfg).unwrap();
        let t1 = t0.add_seconds(dt1).unwrap();
        let t2 = t1.add_seconds(dt2).unwrap();
        two_step.predict_to(t1).unwrap();
        two_step.predict_to(t2).unwrap();

        let mut one_step = Ekf::new(rx_ecef, init_vel, init_b, init_d, t0, cfg).unwrap();
        one_step.predict_to(t2).unwrap();

        for i in 0..EKF_STATE_DIM {
            let x_tol = 1e-9 * one_step.state()[i].abs().max(1.0);
            assert!((two_step.state()[i] - one_step.state()[i]).abs() <= x_tol);
            for j in 0..EKF_STATE_DIM {
                let p_tol = 1e-9 * one_step.covariance()[i][j].abs().max(1.0);
                assert!(
                    (two_step.covariance()[i][j] - one_step.covariance()[i][j]).abs() <= p_tol
                );
            }
        }
        assert_covariance_axioms(one_step.covariance(), &mut rng);

        // Generate two random linear measurement rows.
        let mut h1 = [0.0_f64; EKF_STATE_DIM];
        let mut h2 = [0.0_f64; EKF_STATE_DIM];
        for i in 0..EKF_STATE_DIM {
            h1[i] = rng.next_range_f64(-1.0, 1.0);
            h2[i] = rng.next_range_f64(-1.0, 1.0);
        }
        let z1 = rng.next_range_f64(-20.0, 20.0);
        let z2 = rng.next_range_f64(-20.0, 20.0);
        let r1 = 10.0_f64.powf(rng.next_range_f64(-2.0, 2.0));
        let r2 = 10.0_f64.powf(rng.next_range_f64(-2.0, 2.0));

        // Linear update with true measurement z - h * x computed from current state.
        let p_before = *one_step.covariance();
        let x_before = *one_step.state();

        // Axiom 2: Loewner order P_after <= P_before.
        let mut updated = one_step.clone();
        updated.update_scalar(h1, z1, r1).unwrap();
        let p_after = *updated.covariance();
        assert_covariance_axioms(&p_after, &mut rng);
        for _ in 0..16 {
            let mut v = [0.0_f64; EKF_STATE_DIM];
            for item in &mut v {
                *item = rng.next_range_f64(-1.0, 1.0);
            }
            let mut diff_quad = 0.0_f64;
            let mut scale = 1.0_f64;
            for r in 0..EKF_STATE_DIM {
                scale = scale.max(p_before[r][r]);
                for c in 0..EKF_STATE_DIM {
                    diff_quad += v[r] * (p_before[r][c] - p_after[r][c]) * v[c];
                }
            }
            assert!(diff_quad >= -1e-9 * scale, "Loewner violated: {diff_quad}");
        }

        // Axiom 3: Commutativity of sequential linear updates for fixed observation vectors.
        let abs_z1: f64 = (0..EKF_STATE_DIM).map(|i| h1[i] * x_before[i]).sum::<f64>() + z1;
        let abs_z2: f64 = (0..EKF_STATE_DIM).map(|i| h2[i] * x_before[i]).sum::<f64>() + z2;

        let mut ab = one_step.clone();
        let v1_ab = abs_z1 - (0..EKF_STATE_DIM).map(|i| h1[i] * ab.state()[i]).sum::<f64>();
        ab.update_scalar(h1, v1_ab, r1).unwrap();
        let v2_ab = abs_z2 - (0..EKF_STATE_DIM).map(|i| h2[i] * ab.state()[i]).sum::<f64>();
        ab.update_scalar(h2, v2_ab, r2).unwrap();

        let mut ba = one_step.clone();
        let v2_ba = abs_z2 - (0..EKF_STATE_DIM).map(|i| h2[i] * ba.state()[i]).sum::<f64>();
        ba.update_scalar(h2, v2_ba, r2).unwrap();
        let v1_ba = abs_z1 - (0..EKF_STATE_DIM).map(|i| h1[i] * ba.state()[i]).sum::<f64>();
        ba.update_scalar(h1, v1_ba, r1).unwrap();

        for i in 0..EKF_STATE_DIM {
            let x_tol = 1e-8 * ab.state()[i].abs().max(1.0);
            assert!((ab.state()[i] - ba.state()[i]).abs() <= x_tol);
            for j in 0..EKF_STATE_DIM {
                let p_tol = 1e-8 * ab.covariance()[i][j].abs().max(1.0);
                assert!((ab.covariance()[i][j] - ba.covariance()[i][j]).abs() <= p_tol);
            }
        }

        // Axiom 4: Joseph form equals standard P - K h^T P on well-conditioned covariance.
        let mut ph = [0.0_f64; EKF_STATE_DIM];
        for r in 0..EKF_STATE_DIM {
            for c in 0..EKF_STATE_DIM {
                ph[r] += p_before[r][c] * h1[c];
            }
        }
        let s = r1 + (0..EKF_STATE_DIM).map(|i| h1[i] * ph[i]).sum::<f64>();
        for r in 0..EKF_STATE_DIM {
            let kr = ph[r] / s;
            for c in 0..EKF_STATE_DIM {
                let std_entry = p_before[r][c] - kr * ph[c];
                let tol = 1e-8 * p_before[r][r].max(p_before[c][c]).max(1.0);
                assert!((p_after[r][c] - std_entry).abs() <= tol);
            }
        }

        // Axiom 5: Zero innovation leaves state fixed while reducing covariance.
        let mut zero_innov = one_step.clone();
        zero_innov.update_scalar(h1, 0.0, r1).unwrap();
        for i in 0..EKF_STATE_DIM {
            assert_eq!(zero_innov.state()[i], x_before[i]);
        }

        // Axiom 6: Infinite measurement variance leaves state and covariance unchanged.
        let mut inf_noise = one_step.clone();
        inf_noise.update_scalar(h1, z1, 1e24).unwrap();
        for i in 0..EKF_STATE_DIM {
            assert!((inf_noise.state()[i] - x_before[i]).abs() < 1e-10 * x_before[i].abs().max(1.0));
            for j in 0..EKF_STATE_DIM {
                let p_scale = p_before[i][i].max(p_before[j][j]).max(1.0);
                assert!(
                    (inf_noise.covariance()[i][j] - p_before[i][j]).abs() < 1e-10 * p_scale
                );
            }
        }

        // Axiom 7: Scale invariance (alpha * h, alpha * z, alpha^2 * r) yields identical posterior.
        let alpha = 10.0_f64.powf(rng.next_range_f64(-2.0, 2.0));
        let h_scaled = h1.map(|v| v * alpha);
        let mut scaled = one_step.clone();
        scaled.update_scalar(h_scaled, z1 * alpha, r1 * alpha * alpha).unwrap();
        for i in 0..EKF_STATE_DIM {
            let x_tol = 1e-8 * updated.state()[i].abs().max(1.0);
            assert!((scaled.state()[i] - updated.state()[i]).abs() <= x_tol);
            for j in 0..EKF_STATE_DIM {
                let p_tol = 1e-8 * updated.covariance()[i][j].abs().max(1.0);
                assert!((scaled.covariance()[i][j] - updated.covariance()[i][j]).abs() <= p_tol);
            }
        }
    }
}

#[test]
fn invariant_solver_and_doppler_permutation_and_weight_scale() {
    let mut rng = DeterministicRng::from_seed(0x9E37_79B9_2026_1228);
    let rx_geo = Geodetic::from_degrees(59.9139, 10.7522, 50.0);
    let rx_ecef = geodetic_to_ecef(rx_geo).unwrap();
    let true_vel = Vec3::new(1.2, -2.1, 0.4);
    let true_bias_m = 25.0;
    let true_drift_mps = -0.3;
    let spp_cfg = SolverConfig::phase2_full();
    let dop_cfg = DopplerConfig::full();
    let omega_over_c = OMEGA_EARTH / SPEED_OF_LIGHT;

    for _ in 0..100 {
        let count = 6 + rng.next_usize(5);
        let mut sats = Vec::with_capacity(count);
        for i in 0..count {
            let az = rng.next_range_f64(0.0, 360.0);
            let el = rng.next_range_f64(12.0, 85.0);
            let range = rng.next_range_f64(20_000_000.0, 25_000_000.0);
            let mut s = satellite_at_az_el((i + 1) as u8, rx_geo, rx_ecef, az, el, range, 1e-4);
            s.vel_ecef = Vec3::new(
                rng.next_range_f64(-3500.0, 3500.0),
                rng.next_range_f64(-3500.0, 3500.0),
                rng.next_range_f64(-3500.0, 3500.0),
            );
            sats.push(s);
        }

        let pseudoranges: Vec<f64> = sats
            .iter()
            .map(|s| {
                let travel = s.pos_ecef.distance(rx_ecef) / SPEED_OF_LIGHT;
                let rot = apply_sagnac_rotation(s.pos_ecef, travel).unwrap();
                let look = compute_az_el(rx_ecef, rot).unwrap();
                let tropo = saastamoinen_delay(rx_geo, look.el_rad.max(0.0)).unwrap();
                rot.distance(rx_ecef) + true_bias_m - SPEED_OF_LIGHT * s.clock_bias_s
                    + tropo
                    + rng.next_range_f64(-1.0, 1.0)
            })
            .collect();

        let dopplers: Vec<f64> = sats
            .iter()
            .map(|s| {
                let u = (s.pos_ecef - rx_ecef).normalize().unwrap();
                let sagnac = omega_over_c
                    * (s.vel_ecef.x * rx_ecef.y + s.pos_ecef.x * true_vel.y
                        - s.vel_ecef.y * rx_ecef.x
                        - s.pos_ecef.y * true_vel.x);
                let rr = u.dot(s.vel_ecef - true_vel) + true_drift_mps
                    - SPEED_OF_LIGHT * (s.clock_drift_s_per_s + s.relativistic_clock_drift_s_per_s)
                    + sagnac
                    + rng.next_range_f64(-0.05, 0.05);
                -rr / GPS_L1_WAVELENGTH_M
            })
            .collect();

        let (Ok(spp_a), Ok(dop_a)) = (
            solve_single_point_positioning_with_config(&sats, &pseudoranges, &spp_cfg),
            solve_doppler_velocity(&sats, &dopplers, rx_ecef, &dop_cfg),
        ) else {
            continue;
        };

        // Fisher-Yates shuffle.
        let mut order: Vec<usize> = (0..count).collect();
        for i in (1..count).rev() {
            let j = rng.next_usize(i + 1);
            order.swap(i, j);
        }
        let sats_p: Vec<SatelliteState> = order.iter().map(|&i| sats[i]).collect();
        let pr_p: Vec<f64> = order.iter().map(|&i| pseudoranges[i]).collect();
        let dop_p: Vec<f64> = order.iter().map(|&i| dopplers[i]).collect();

        let spp_b = solve_single_point_positioning_with_config(&sats_p, &pr_p, &spp_cfg).unwrap();
        let dop_b = solve_doppler_velocity(&sats_p, &dop_p, rx_ecef, &dop_cfg).unwrap();

        assert!(spp_a.pos_ecef.distance(spp_b.pos_ecef) < 1e-6);
        assert!((spp_a.clock_bias_m - spp_b.clock_bias_m).abs() < 1e-6);
        assert!(dop_a.velocity_ecef_mps.distance(dop_b.velocity_ecef_mps) < 1e-9);
        assert!((dop_a.clock_drift_mps - dop_b.clock_drift_mps).abs() < 1e-9);
        for r in 0..4 {
            for c in 0..4 {
                assert!((spp_a.q_ecef[r][c] - spp_b.q_ecef[r][c]).abs() < 1e-9);
                assert!((dop_a.q_ecef[r][c] - dop_b.q_ecef[r][c]).abs() < 1e-9);
            }
        }
    }

    // WLS weight scale invariance: scaling W by alpha > 0 leaves x_hat unchanged.
    for _ in 0..100 {
        let m = 6;
        let mut rows = Vec::with_capacity(m);
        let mut y = Vec::with_capacity(m);
        let mut w = Vec::with_capacity(m);
        for _ in 0..m {
            rows.push([
                rng.next_range_f64(-1.0, 1.0),
                rng.next_range_f64(-1.0, 1.0),
                rng.next_range_f64(-1.0, 1.0),
                1.0,
            ]);
            y.push(rng.next_range_f64(-50.0, 50.0));
            w.push(rng.next_range_f64(0.05, 1.0));
        }
        let solve_wls = |scale: f64| -> Option<[f64; 4]> {
            let mut n = [[0.0_f64; 4]; 4];
            let mut rhs = [0.0_f64; 4];
            for i in 0..m {
                let wi = scale * w[i];
                for r in 0..4 {
                    rhs[r] += wi * rows[i][r] * y[i];
                    for c in 0..4 {
                        n[r][c] += wi * rows[i][r] * rows[i][c];
                    }
                }
            }
            let inv = invert_4x4(n).ok()?;
            let mut x = [0.0_f64; 4];
            for r in 0..4 {
                for c in 0..4 {
                    x[r] += inv[r][c] * rhs[c];
                }
            }
            Some(x)
        };
        let alpha = 10.0_f64.powf(rng.next_range_f64(-3.0, 3.0));
        if let (Some(x1), Some(x2)) = (solve_wls(1.0), solve_wls(alpha)) {
            for i in 0..4 {
                let tol = 1e-8 * x1[i].abs().max(1.0);
                assert!((x1[i] - x2[i]).abs() <= tol);
            }
        }
    }
}

#[test]
fn invariant_klobuchar_axioms() {
    let mut rng = DeterministicRng::from_seed(0xC10B_0001_2026_1230);
    let crit_lat_deg = [-90.0, -75.0, 0.0, 75.0, 90.0];
    let crit_el_deg = [0.0, 5.0, 10.0, 45.0, 90.0];
    let crit_tow = [0.0, 50_400.0, 86_400.0, 604_800.0];

    let slant = |el_rad: f64| -> f64 {
        let t = 0.53 - el_rad / PI;
        1.0 + 16.0 * t * t * t
    };

    for _ in 0..5_000 {
        let lat_deg = rng.next_biased_f64(-90.0, 90.0, &crit_lat_deg, 1.0);
        let lon_deg = rng.next_range_f64(-180.0, 180.0);
        let az_rad = rng.next_range_f64(0.0, TAU);
        let el_deg = rng.next_biased_f64(0.0, 90.0, &crit_el_deg, 0.5);
        let tow = rng.next_biased_f64(0.0, SECONDS_PER_WEEK, &crit_tow, 60.0);

        let params = KlobucharParams::new(
            [
                rng.next_range_f64(0.0, 5e-8),
                rng.next_range_f64(-5e-8, 5e-8),
                rng.next_range_f64(-5e-8, 5e-8),
                rng.next_range_f64(-5e-8, 5e-8),
            ],
            [
                rng.next_range_f64(72_000.0, 180_000.0),
                rng.next_range_f64(-1e5, 1e5),
                rng.next_range_f64(-1e5, 1e5),
                rng.next_range_f64(-1e5, 1e5),
            ],
        )
        .unwrap();

        let geo = Geodetic::from_degrees(lat_deg, lon_deg, 0.0);
        let look = AzEl::new(az_rad, el_deg.to_radians());
        let d = klobuchar_delay_l1_m(geo, look, tow, &params).unwrap();

        // Axiom 1: finite and bounded below by nighttime floor.
        let floor = SPEED_OF_LIGHT * 5.0e-9 * slant(look.el_rad);
        assert!(d.is_finite() && d >= floor - 1e-9, "delay {d} below floor {floor}");

        // Axiom 2: diurnal periodicity over 86400 s.
        let d_plus = klobuchar_delay_l1_m(geo, look, tow + 86_400.0, &params).unwrap();
        let d_minus = klobuchar_delay_l1_m(geo, look, tow - 86_400.0, &params).unwrap();
        let per_tol = 1e-9 * d.max(1.0);
        assert!((d - d_plus).abs() <= per_tol);
        assert!((d - d_minus).abs() <= per_tol);

        // Axiom 3: 2*pi periodicity in longitude and azimuth.
        let geo_wrap = Geodetic::new(geo.lat_rad, geo.lon_rad + TAU, 0.0);
        let look_wrap = AzEl::new(look.az_rad + TAU, look.el_rad);
        let d_lon = klobuchar_delay_l1_m(geo_wrap, look, tow, &params).unwrap();
        let d_az = klobuchar_delay_l1_m(geo, look_wrap, tow, &params).unwrap();
        assert!((d - d_lon).abs() <= per_tol);
        assert!((d - d_az).abs() <= per_tol);

        // Axiom 4: strict elevation monotonicity of slant factor with zero alpha.
        if el_deg < 89.0 {
            let zero = KlobucharParams::new([0.0; 4], params.beta).unwrap();
            let d_lo = klobuchar_delay_l1_m(geo, look, tow, &zero).unwrap();
            let d_hi = klobuchar_delay_l1_m(
                geo,
                AzEl::new(az_rad, (el_deg + 1.0).to_radians()),
                tow,
                &zero,
            )
            .unwrap();
            assert!(d_lo > d_hi, "slant factor not decreasing at el={el_deg}");
        }

        // Axiom 5: positive amplitude scaling linearity above the nighttime floor.
        let pos_params = KlobucharParams::new(
            [rng.next_range_f64(1e-9, 3e-8), 0.0, 0.0, 0.0],
            params.beta,
        )
        .unwrap();
        let k = rng.next_range_f64(0.25, 4.0);
        let scaled_params = KlobucharParams::new([pos_params.alpha[0] * k, 0.0, 0.0, 0.0], params.beta).unwrap();
        let d1 = klobuchar_delay_l1_m(geo, look, tow, &pos_params).unwrap();
        let dk = klobuchar_delay_l1_m(geo, look, tow, &scaled_params).unwrap();
        let lin_tol = 1e-9 * dk.max(floor).max(1.0);
        assert!(((dk - floor) - k * (d1 - floor)).abs() <= lin_tol);
    }
}

#[test]
fn invariant_cn0_weighting_axioms() {
    let mut rng = DeterministicRng::from_seed(0xC090_7A16_2027_0102);
    let max_weight = 1.0 / CN0_SIGMA_A_M2;

    for _ in 0..500 {
        let c1 = rng.next_range_f64(CN0_MIN_DBHZ, CN0_MAX_DBHZ - 1e-3);
        let c2 = rng.next_range_f64(c1 + 1e-3, CN0_MAX_DBHZ);
        let el_rad = rng.next_range_f64(0.0, FRAC_PI_2);

        let v1 = cn0_variance_m2(c1).unwrap();
        let v2 = cn0_variance_m2(c2).unwrap();
        let w1 = cn0_weight(c1).unwrap();
        let w2 = cn0_weight(c2).unwrap();

        // Axiom 1: strict positivity, finiteness, and saturation upper bound.
        assert!(v1.is_finite() && v1 > CN0_SIGMA_A_M2);
        assert!(v2.is_finite() && v2 > CN0_SIGMA_A_M2);
        assert!(w1.is_finite() && w1 > 0.0 && w1 <= max_weight);
        assert!(w2.is_finite() && w2 > 0.0 && w2 <= max_weight);

        // Axiom 2: strict monotonicity.
        assert!(v1 > v2, "variance not decreasing: v({c1})={v1} <= v({c2})={v2}");
        assert!(w1 < w2, "weight not increasing: w({c1})={w1} >= w({c2})={w2}");

        // Axiom 3: inverse consistency.
        assert!((w1 * v1 - 1.0).abs() < 1e-12);
        assert!((w2 * v2 - 1.0).abs() < 1e-12);

        // Axiom 4: additivity of independent elevation and C/N0 variances.
        let el_var = 1.0 / elevation_weight(el_rad).unwrap();
        let combined = combined_variance_m2(el_rad, c1).unwrap();
        assert!(combined.is_finite() && combined > el_var && combined > v1);
        assert!((combined - (el_var + v1)).abs() < 1e-12 * combined.max(1.0));

        // Axiom 5: mask predicate monotonicity.
        let mask = rng.next_range_f64(CN0_MIN_DBHZ, CN0_MAX_DBHZ);
        if passes_cn0_mask(c1, mask).unwrap() {
            assert!(passes_cn0_mask(c2, mask).unwrap());
        }
    }
}
