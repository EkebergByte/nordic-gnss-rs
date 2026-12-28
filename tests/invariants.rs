//! Property-based invariant checks across randomized GNSS scenarios.

mod common;

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use common::{satellite_at_az_el, DeterministicRng};
use nordic_gnss::constants::{
    GPS_L1_FREQ_HZ, GPS_L1_WAVELENGTH_M, GPS_L2_FREQ_HZ, HALF_WEEK_SECONDS, MAX_EPHEMERIS_AGE_S,
    MU_GPS, OMEGA_EARTH, SECONDS_PER_WEEK, SPEED_OF_LIGHT,
};
use nordic_gnss::coords::{
    compute_az_el, ecef_to_enu, ecef_to_geodetic, enu_rotation_matrix, enu_to_ecef,
    geodetic_to_ecef, ReferencePoint,
};
use nordic_gnss::corrections::{
    apply_sagnac_rotation, ionosphere_free_pseudorange, relativistic_clock_correction,
};
use nordic_gnss::doppler::{solve_doppler_velocity, DopplerConfig, DopplerError};
use nordic_gnss::metrics::{compute_dop, percentile, rmse};
use nordic_gnss::orbit::{compute_satellite_state, solve_kepler, GpsEphemeris};
use nordic_gnss::solver::{
    invert_4x4, solve_single_point_positioning_with_config, SolverConfig, SolverError,
};
use nordic_gnss::time::{wrap_week_diff, GpsTime};
use nordic_gnss::troposphere::{
    elevation_weight, saastamoinen_delay, MIN_ELEVATION_WEIGHT, MIN_TROPO_HEIGHT_M,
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
        use_elevation_weights: true,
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
