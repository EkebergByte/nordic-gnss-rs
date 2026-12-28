//! End-to-end integration tests on static RINEX datasets.
//!
//! Default tests use the committed 2-hour samples in `data/samples/` so `cargo test`
//! runs cleanly after `git clone`. Full 24-hour verification tests read from `data/raw/`
//! and are marked `#[ignore]`; run them locally with:
//! `cargo test --release --test integration -- --ignored --nocapture`

use std::path::Path;

use nordic_gnss::doppler::{solve_epoch_velocity, DopplerConfig, DopplerError};
use nordic_gnss::metrics::rmse;
use nordic_gnss::orbit::GpsEphemeris;
use nordic_gnss::rinex::{parse_navigation_file, parse_observation_file};
use nordic_gnss::solver::{solve_epoch, SolverConfig};

const BRDC_SAMPLE: &str = "data/samples/BRDC00IGS_2026350_04H_GN.rnx";
const OSLS_SAMPLE: &str = "data/samples/OSLS00NOR_2026350_02H_30S_MO.rnx";
const ALIC_SAMPLE: &str = "data/samples/ALIC00AUS_2026350_02H_30S_MO.rnx";
const CAS1_SAMPLE: &str = "data/samples/CAS100ATA_2026350_02H_30S_MO.rnx";

const BRDC_24H: &str = "data/raw/BRDC00IGS_R_20263500000_01D_MN.rnx";
const OSLS_24H: &str = "data/raw/OSLS00NOR_R_20263500000_01D_30S_MO.rnx";
const ALIC_24H: &str = "data/raw/ALIC00AUS_R_20263500000_01D_30S_MO.rnx";

// Static geodetic GPS L1 Doppler bounds (Misra & Enge Ch. 5; Kaplan & Hegarty Ch. 5).
const MAX_STATIC_RMSE_3D_MPS: f64 = 0.25;
const MAX_STATIC_ABS_MEAN_ENU_MPS: f64 = 0.05;
const MAX_ABS_CLOCK_DRIFT_MPS: f64 = 1_000.0;
const MIN_SOLVE_RATE: f64 = 0.90;

#[derive(Debug)]
struct DopplerStats {
    epochs_total: usize,
    epochs_solved: usize,
    mean_e_mps: f64,
    mean_n_mps: f64,
    mean_u_mps: f64,
    rmse_e_mps: f64,
    rmse_n_mps: f64,
    rmse_u_mps: f64,
    rmse_3d_mps: f64,
    max_3d_mps: f64,
    mean_abs_clock_drift_mps: f64,
    max_abs_clock_drift_mps: f64,
    mean_abs_residual_mps: f64,
}

fn evaluate_station_doppler(
    station: &str,
    obs_path: &str,
    nav: &[GpsEphemeris],
    doppler_cfg: &DopplerConfig,
) -> DopplerStats {
    let obs = parse_observation_file(Path::new(obs_path))
        .unwrap_or_else(|e| panic!("failed to parse {obs_path}: {e}"));
    let spp_cfg = SolverConfig::phase2_full();

    let mut ve = Vec::new();
    let mut vn = Vec::new();
    let mut vu = Vec::new();
    let mut v3d = Vec::new();
    let mut clock_drifts = Vec::new();
    let mut abs_residuals = Vec::new();

    for epoch in &obs.epochs {
        let Ok(spp) = solve_epoch(epoch, nav, &spp_cfg) else {
            continue;
        };
        let Ok(vel) = solve_epoch_velocity(epoch, nav, spp.pos_ecef, doppler_cfg) else {
            continue;
        };
        let enu = vel
            .velocity_enu_at_ecef(spp.pos_ecef)
            .unwrap_or_else(|e| panic!("{station}: ENU rotation failed: {e}"));

        ve.push(enu.east_mps);
        vn.push(enu.north_mps);
        vu.push(enu.up_mps);
        v3d.push(enu.speed_3d_mps());
        clock_drifts.push(vel.clock_drift_mps.abs());
        for &r in &vel.residuals_mps {
            abs_residuals.push(r.abs());
        }
    }

    assert!(
        !v3d.is_empty(),
        "{station}: zero epochs solved for Doppler velocity"
    );

    let n = v3d.len() as f64;
    DopplerStats {
        epochs_total: obs.epochs.len(),
        epochs_solved: v3d.len(),
        mean_e_mps: ve.iter().sum::<f64>() / n,
        mean_n_mps: vn.iter().sum::<f64>() / n,
        mean_u_mps: vu.iter().sum::<f64>() / n,
        rmse_e_mps: rmse(&ve).expect("non-empty East series"),
        rmse_n_mps: rmse(&vn).expect("non-empty North series"),
        rmse_u_mps: rmse(&vu).expect("non-empty Up series"),
        rmse_3d_mps: rmse(&v3d).expect("non-empty 3D speed series"),
        max_3d_mps: v3d.iter().copied().fold(0.0_f64, f64::max),
        mean_abs_clock_drift_mps: clock_drifts.iter().sum::<f64>() / n,
        max_abs_clock_drift_mps: clock_drifts.iter().copied().fold(0.0_f64, f64::max),
        mean_abs_residual_mps: abs_residuals.iter().sum::<f64>() / (abs_residuals.len() as f64),
    }
}

fn assert_common_doppler_bounds(station: &str, label: &str, stats: &DopplerStats) {
    let solve_rate = stats.epochs_solved as f64 / stats.epochs_total as f64;
    println!(
        "[{station} {label}] solved={}/{} ({:.1}%), mean_ENU=({:+.5}, {:+.5}, {:+.5}) m/s, RMSE_ENU=({:.5}, {:.5}, {:.5}) m/s, RMSE_3D={:.5} m/s, max_3D={:.5} m/s, mean|c*dt_dot|={:.4} m/s, max|c*dt_dot|={:.4} m/s, mean|res|={:.5} m/s",
        stats.epochs_solved,
        stats.epochs_total,
        solve_rate * 100.0,
        stats.mean_e_mps,
        stats.mean_n_mps,
        stats.mean_u_mps,
        stats.rmse_e_mps,
        stats.rmse_n_mps,
        stats.rmse_u_mps,
        stats.rmse_3d_mps,
        stats.max_3d_mps,
        stats.mean_abs_clock_drift_mps,
        stats.max_abs_clock_drift_mps,
        stats.mean_abs_residual_mps,
    );

    assert!(
        solve_rate >= MIN_SOLVE_RATE,
        "{station} ({label}): solve rate {:.1}% below {:.1}%",
        solve_rate * 100.0,
        MIN_SOLVE_RATE * 100.0
    );
    assert!(
        stats.rmse_3d_mps < MAX_STATIC_RMSE_3D_MPS,
        "{station} ({label}): RMSE_3D {:.5} m/s >= {:.5} m/s",
        stats.rmse_3d_mps,
        MAX_STATIC_RMSE_3D_MPS
    );
    assert!(
        stats.mean_e_mps.abs() < MAX_STATIC_ABS_MEAN_ENU_MPS
            && stats.mean_n_mps.abs() < MAX_STATIC_ABS_MEAN_ENU_MPS
            && stats.mean_u_mps.abs() < MAX_STATIC_ABS_MEAN_ENU_MPS,
        "{station} ({label}): ENU mean bias ({:+.5}, {:+.5}, {:+.5}) m/s exceeds {:.5} m/s",
        stats.mean_e_mps,
        stats.mean_n_mps,
        stats.mean_u_mps,
        MAX_STATIC_ABS_MEAN_ENU_MPS
    );
    assert!(
        stats.max_abs_clock_drift_mps < MAX_ABS_CLOCK_DRIFT_MPS,
        "{station} ({label}): max |c * dt_dot_r| = {:.4} m/s >= {:.1} m/s",
        stats.max_abs_clock_drift_mps,
        MAX_ABS_CLOCK_DRIFT_MPS
    );
}

#[test]
fn static_doppler_osls_sample() {
    let nav = parse_navigation_file(Path::new(BRDC_SAMPLE)).expect("parse BRDC sample");
    let stats = evaluate_station_doppler("OSLS", OSLS_SAMPLE, &nav, &DopplerConfig::full());
    assert_common_doppler_bounds("OSLS", "2h", &stats);
}

#[test]
fn static_doppler_alic_sample() {
    let nav = parse_navigation_file(Path::new(BRDC_SAMPLE)).expect("parse BRDC sample");
    let stats = evaluate_station_doppler("ALIC", ALIC_SAMPLE, &nav, &DopplerConfig::full());
    assert_common_doppler_bounds("ALIC", "2h", &stats);
}

#[test]
fn static_doppler_cas1_without_d1c_errors_explicitly() {
    let obs = parse_observation_file(Path::new(CAS1_SAMPLE)).expect("parse CAS1 sample");
    let nav = parse_navigation_file(Path::new(BRDC_SAMPLE)).expect("parse BRDC sample");
    let spp_cfg = SolverConfig::phase2_full();
    let doppler_cfg = DopplerConfig::full();

    let mut checked = 0usize;
    for epoch in &obs.epochs {
        let Ok(spp) = solve_epoch(epoch, &nav, &spp_cfg) else {
            continue;
        };
        let err = solve_epoch_velocity(epoch, &nav, spp.pos_ecef, &doppler_cfg)
            .expect_err("CAS1 lacks D1C Doppler observations and must fail explicitly");
        assert_eq!(
            err,
            DopplerError::InsufficientSatellites {
                available: 0,
                required: 4
            }
        );
        checked += 1;
    }

    assert!(checked > 0, "CAS1 should still solve SPP epochs");
}

fn assert_24h_doppler_with_ablations(station: &str, obs_path: &str) {
    let nav = parse_navigation_file(Path::new(BRDC_24H))
        .unwrap_or_else(|e| panic!("failed to parse {BRDC_24H}: {e}"));
    let full_cfg = DopplerConfig::full();
    let full = evaluate_station_doppler(station, obs_path, &nav, &full_cfg);
    assert_common_doppler_bounds(station, "24h full", &full);

    let no_sagnac = evaluate_station_doppler(
        station,
        obs_path,
        &nav,
        &DopplerConfig {
            use_sagnac: false,
            ..full_cfg
        },
    );
    let no_rel = evaluate_station_doppler(
        station,
        obs_path,
        &nav,
        &DopplerConfig {
            use_relativity: false,
            ..full_cfg
        },
    );
    let no_weights = evaluate_station_doppler(
        station,
        obs_path,
        &nav,
        &DopplerConfig {
            use_elevation_weights: false,
            ..full_cfg
        },
    );

    println!(
        "[{station} 24h delta] sagnac: RMSE_3D={:+.5}, mean|res|={:+.5} | rel: RMSE_3D={:+.5}, mean|res|={:+.5} | weights: RMSE_3D={:+.5}, mean|res|={:+.5}",
        full.rmse_3d_mps - no_sagnac.rmse_3d_mps,
        full.mean_abs_residual_mps - no_sagnac.mean_abs_residual_mps,
        full.rmse_3d_mps - no_rel.rmse_3d_mps,
        full.mean_abs_residual_mps - no_rel.mean_abs_residual_mps,
        full.rmse_3d_mps - no_weights.rmse_3d_mps,
        full.mean_abs_residual_mps - no_weights.mean_abs_residual_mps,
    );

    assert!(
        full.mean_abs_residual_mps <= no_sagnac.mean_abs_residual_mps,
        "{station}: Sagnac increased mean|res| ({:.5} > {:.5} m/s)",
        full.mean_abs_residual_mps,
        no_sagnac.mean_abs_residual_mps
    );
    assert!(
        full.rmse_3d_mps <= no_rel.rmse_3d_mps,
        "{station}: relativity increased RMSE_3D ({:.5} > {:.5} m/s)",
        full.rmse_3d_mps,
        no_rel.rmse_3d_mps
    );
    assert!(
        full.rmse_3d_mps < no_weights.rmse_3d_mps,
        "{station}: elevation weights failed to reduce RMSE_3D ({:.5} >= {:.5} m/s)",
        full.rmse_3d_mps,
        no_weights.rmse_3d_mps
    );
}

#[test]
#[ignore = "requires local 24h RINEX files in data/raw/"]
fn static_doppler_osls_24h() {
    assert_24h_doppler_with_ablations("OSLS", OSLS_24H);
}

#[test]
#[ignore = "requires local 24h RINEX files in data/raw/"]
fn static_doppler_alic_24h() {
    assert_24h_doppler_with_ablations("ALIC", ALIC_24H);
}
