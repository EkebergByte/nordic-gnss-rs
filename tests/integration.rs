//! End-to-end integration tests on static RINEX datasets.
//!
//! Default tests use the committed 2-hour files in `data/samples/`.
//! Full 24-hour tests use `data/raw/` and are marked `#[ignore]`.

use std::path::Path;

use nordic_gnss::coords::{ecef_to_enu, ecef_to_geodetic, enu_to_ecef, ReferencePoint};
use nordic_gnss::doppler::{solve_epoch_velocity, DopplerConfig, DopplerError};
use nordic_gnss::ekf::{Ekf, EkfConfig};
use nordic_gnss::metrics::{compute_dop, compute_validation_report, rmse, EpochRecord};
use nordic_gnss::orbit::GpsEphemeris;
use nordic_gnss::rinex::{parse_klobuchar_file, parse_navigation_file, parse_observation_file};
use nordic_gnss::solver::{solve_epoch, SolverConfig};

const BRDC_SAMPLE: &str = "data/samples/BRDC00IGS_2026350_04H_GN.rnx";
const OSLS_SAMPLE: &str = "data/samples/OSLS00NOR_2026350_02H_30S_MO.rnx";
const ALIC_SAMPLE: &str = "data/samples/ALIC00AUS_2026350_02H_30S_MO.rnx";
const CAS1_SAMPLE: &str = "data/samples/CAS100ATA_2026350_02H_30S_MO.rnx";

const BRDC_24H: &str = "data/raw/BRDC00IGS_R_20263500000_01D_MN.rnx";
const OSLS_24H: &str = "data/raw/OSLS00NOR_R_20263500000_01D_30S_MO.rnx";
const ALIC_24H: &str = "data/raw/ALIC00AUS_R_20263500000_01D_30S_MO.rnx";

const MIN_SOLVE_RATE: f64 = 0.95;

// Regression bounds for static geodetic GPS L1 Doppler velocity.
const MAX_STATIC_RMSE_3D_MPS: f64 = 0.08;
const MAX_STATIC_ABS_MEAN_ENU_MPS: f64 = 0.01;
const MAX_STATIC_MAX_3D_MPS: f64 = 0.60;
const MAX_MEAN_ABS_RESIDUAL_MPS: f64 = 0.03;
const MAX_ABS_CLOCK_DRIFT_MPS: f64 = 2.0;

// Regression bounds for Phase 2 dual-frequency WLS positioning.
const MAX_SPP_PHASE2_RMSE_3D_M: f64 = 5.0;
const MAX_SPP_PHASE2_P95_3D_M: f64 = 8.0;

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

    assert!(!v3d.is_empty(), "{station}: zero Doppler epochs solved");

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
        "[{station} {label}] solved={}/{} {:.1}%, mean_ENU=({:+.5}, {:+.5}, {:+.5}) m/s, RMSE_ENU=({:.5}, {:.5}, {:.5}) m/s, RMSE_3D={:.5} m/s, max_3D={:.5} m/s, mean|c*dt_dot|={:.4} m/s, max|c*dt_dot|={:.4} m/s, mean|res|={:.5} m/s",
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
        "{station} {label}: solve rate {:.1}% below {:.1}%",
        solve_rate * 100.0,
        MIN_SOLVE_RATE * 100.0
    );
    assert!(
        stats.rmse_3d_mps < MAX_STATIC_RMSE_3D_MPS,
        "{station} {label}: RMSE_3D {:.5} m/s >= {:.5} m/s",
        stats.rmse_3d_mps,
        MAX_STATIC_RMSE_3D_MPS
    );
    assert!(
        stats.max_3d_mps < MAX_STATIC_MAX_3D_MPS,
        "{station} {label}: max_3D {:.5} m/s >= {:.5} m/s",
        stats.max_3d_mps,
        MAX_STATIC_MAX_3D_MPS
    );
    assert!(
        stats.mean_e_mps.abs() < MAX_STATIC_ABS_MEAN_ENU_MPS
            && stats.mean_n_mps.abs() < MAX_STATIC_ABS_MEAN_ENU_MPS
            && stats.mean_u_mps.abs() < MAX_STATIC_ABS_MEAN_ENU_MPS,
        "{station} {label}: ENU bias ({:+.5}, {:+.5}, {:+.5}) m/s exceeds {:.5} m/s",
        stats.mean_e_mps,
        stats.mean_n_mps,
        stats.mean_u_mps,
        MAX_STATIC_ABS_MEAN_ENU_MPS
    );
    assert!(
        stats.mean_abs_residual_mps < MAX_MEAN_ABS_RESIDUAL_MPS,
        "{station} {label}: mean|res| {:.5} m/s >= {:.5} m/s",
        stats.mean_abs_residual_mps,
        MAX_MEAN_ABS_RESIDUAL_MPS
    );
    assert!(
        stats.max_abs_clock_drift_mps < MAX_ABS_CLOCK_DRIFT_MPS,
        "{station} {label}: max|c*dt_dot| {:.4} m/s >= {:.1} m/s",
        stats.max_abs_clock_drift_mps,
        MAX_ABS_CLOCK_DRIFT_MPS
    );
}

fn assert_spp_phase2_station(station: &str, obs_path: &str, nav: &[GpsEphemeris]) {
    let obs = parse_observation_file(Path::new(obs_path))
        .unwrap_or_else(|e| panic!("failed to parse {obs_path}: {e}"));
    let marker_ecef = obs
        .approx_position_ecef
        .unwrap_or_else(|| panic!("{station}: missing APPROX POSITION XYZ"));
    let marker_ref = ReferencePoint::from_ecef(marker_ecef).expect("valid marker reference");
    let arp_ecef = match obs.antenna_delta_enu {
        Some(delta) => enu_to_ecef(delta, &marker_ref).expect("valid antenna delta"),
        None => marker_ecef,
    };
    let arp_ref = ReferencePoint::from_ecef(arp_ecef).expect("valid ARP reference");

    let cfg = SolverConfig::phase2_full();
    let mut records = Vec::with_capacity(obs.epochs.len());
    for epoch in &obs.epochs {
        let Ok(sol) = solve_epoch(epoch, nav, &cfg) else {
            continue;
        };
        let geo = ecef_to_geodetic(sol.pos_ecef).expect("valid geodetic solution");
        let dop = compute_dop(sol.q_ecef, geo).expect("valid DOP");
        let enu_error = Some(ecef_to_enu(sol.pos_ecef, &arp_ref).expect("valid ENU error"));
        records.push(EpochRecord {
            time: epoch.time,
            solution: sol,
            geodetic: geo,
            enu_error,
            dop,
        });
    }

    let report = compute_validation_report(&records, obs.epochs.len())
        .unwrap_or_else(|e| panic!("{station}: validation report failed: {e}"));
    let solve_rate = report.epochs_solved as f64 / report.epochs_total as f64;

    println!(
        "[{station} SPP v2] solved={}/{} {:.1}%, RMSE_ENU=({:.3}, {:.3}, {:.3}) m, RMSE_3D={:.3} m, P95_3D={:.3} m, max_3D={:.3} m",
        report.epochs_solved,
        report.epochs_total,
        solve_rate * 100.0,
        report.rmse_east_m,
        report.rmse_north_m,
        report.rmse_up_m,
        report.rmse_3d_m,
        report.p95_3d_m,
        report.max_3d_m,
    );

    assert!(
        solve_rate >= MIN_SOLVE_RATE,
        "{station} SPP v2: solve rate {:.1}% below {:.1}%",
        solve_rate * 100.0,
        MIN_SOLVE_RATE * 100.0
    );
    assert!(
        report.rmse_3d_m < MAX_SPP_PHASE2_RMSE_3D_M,
        "{station} SPP v2: RMSE_3D {:.3} m >= {:.3} m",
        report.rmse_3d_m,
        MAX_SPP_PHASE2_RMSE_3D_M
    );
    assert!(
        report.p95_3d_m < MAX_SPP_PHASE2_P95_3D_M,
        "{station} SPP v2: P95_3D {:.3} m >= {:.3} m",
        report.p95_3d_m,
        MAX_SPP_PHASE2_P95_3D_M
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
            .expect_err("CAS1 lacks D1C observations and must return Err");
        assert_eq!(
            err,
            DopplerError::InsufficientSatellites {
                available: 0,
                required: 4
            }
        );
        checked += 1;
    }

    assert!(checked > 0, "CAS1 should solve SPP epochs");
}

#[test]
fn static_spp_phase2_samples() {
    let nav = parse_navigation_file(Path::new(BRDC_SAMPLE)).expect("parse BRDC sample");
    assert_spp_phase2_station("OSLS", OSLS_SAMPLE, &nav);
    assert_spp_phase2_station("ALIC", ALIC_SAMPLE, &nav);
    assert_spp_phase2_station("CAS1", CAS1_SAMPLE, &nav);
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

fn assert_static_ekf_station(station: &str, label: &str, obs_path: &str, nav_path: &str) {
    let obs = parse_observation_file(Path::new(obs_path))
        .unwrap_or_else(|e| panic!("failed to parse {obs_path}: {e}"));
    let nav = parse_navigation_file(Path::new(nav_path))
        .unwrap_or_else(|e| panic!("failed to parse {nav_path}: {e}"));
    let marker_ecef = obs
        .approx_position_ecef
        .unwrap_or_else(|| panic!("{station}: missing APPROX POSITION XYZ"));
    let marker_ref = ReferencePoint::from_ecef(marker_ecef).expect("valid marker reference");
    let arp_ecef = match obs.antenna_delta_enu {
        Some(delta) => enu_to_ecef(delta, &marker_ref).expect("valid antenna delta"),
        None => marker_ecef,
    };
    let arp_ref = ReferencePoint::from_ecef(arp_ecef).expect("valid ARP reference");

    let spp_cfg = SolverConfig::phase2_full();
    let ekf_cfg = EkfConfig::static_receiver();
    let mut ekf: Option<Ekf> = None;
    let mut pos_err_3d = Vec::new();
    let mut vel_3d = Vec::new();
    let mut epochs_solved = 0usize;

    for epoch in &obs.epochs {
        if ekf.is_none() {
            if let Ok(spp) = solve_epoch(epoch, &nav, &spp_cfg) {
                ekf = Some(
                    Ekf::from_spp(&spp, epoch.time, ekf_cfg)
                        .unwrap_or_else(|e| panic!("{station} EKF init failed: {e}")),
                );
                let enu = ecef_to_enu(spp.pos_ecef, &arp_ref).expect("valid ENU");
                pos_err_3d.push(enu.norm_3d());
                vel_3d.push(0.0);
                epochs_solved += 1;
            }
            continue;
        }
        if let Some(filter) = ekf.as_mut() {
            if let Ok(out) = filter.step(epoch, &nav) {
                let enu = ecef_to_enu(out.pos_ecef_m, &arp_ref).expect("valid ENU");
                pos_err_3d.push(enu.norm_3d());
                vel_3d.push(out.vel_ecef_mps.norm());
                epochs_solved += 1;
            }
        }
    }

    let solve_rate = epochs_solved as f64 / obs.epochs.len() as f64;
    let pos_rmse = rmse(&pos_err_3d).expect("non-empty position errors");
    let vel_rmse = rmse(&vel_3d).expect("non-empty velocity norms");
    println!(
        "[{station} EKF {label}] solved={}/{} {:.1}%, pos_RMSE_3D={:.3} m, vel_RMSE_3D={:.5} m/s",
        epochs_solved,
        obs.epochs.len(),
        solve_rate * 100.0,
        pos_rmse,
        vel_rmse,
    );

    assert!(solve_rate >= MIN_SOLVE_RATE);
    assert!(pos_rmse < MAX_SPP_PHASE2_RMSE_3D_M);
    assert!(vel_rmse < MAX_STATIC_RMSE_3D_MPS);
}

#[test]
fn static_ekf_osls_sample() {
    assert_static_ekf_station("OSLS", "2h", OSLS_SAMPLE, BRDC_SAMPLE);
}

#[test]
fn static_ekf_alic_sample() {
    assert_static_ekf_station("ALIC", "2h", ALIC_SAMPLE, BRDC_SAMPLE);
}

#[test]
#[ignore = "requires local 24h RINEX files in data/raw/"]
fn static_ekf_osls_24h() {
    assert_static_ekf_station("OSLS", "24h", OSLS_24H, BRDC_24H);
}

#[test]
#[ignore = "requires local 24h RINEX files in data/raw/"]
fn static_ekf_alic_24h() {
    assert_static_ekf_station("ALIC", "24h", ALIC_24H, BRDC_24H);
}

#[test]
#[ignore = "requires local 24h RINEX files in data/raw/"]
fn static_spp_l1_klobuchar_comparison_24h() {
    let nav = parse_navigation_file(Path::new(BRDC_24H)).expect("parse 24h BRDC");
    let klobuchar = parse_klobuchar_file(Path::new(BRDC_24H))
        .expect("parse Klobuchar header")
        .expect("BRDC 24h must contain GPSA/GPSB");

    let bare_cfg = SolverConfig {
        use_sagnac: true,
        use_relativity: true,
        use_troposphere: true,
        use_ionosphere_free: false,
        klobuchar: None,
        use_elevation_weights: true,
        ..SolverConfig::phase1_bare()
    };
    let klob_cfg = SolverConfig {
        klobuchar: Some(klobuchar),
        ..bare_cfg
    };

    for (station, obs_path) in [
        ("OSLS", OSLS_24H),
        ("ALIC", ALIC_24H),
        ("CAS1", "data/raw/CAS100ATA_R_20263500000_01D_30S_MO.rnx"),
    ] {
        let obs = parse_observation_file(Path::new(obs_path)).expect("parse 24h obs");
        let marker_ecef = obs.approx_position_ecef.expect("approx pos");
        let marker_ref = ReferencePoint::from_ecef(marker_ecef).expect("marker ref");
        let arp_ecef = match obs.antenna_delta_enu {
            Some(delta) => enu_to_ecef(delta, &marker_ref).expect("arp"),
            None => marker_ecef,
        };
        let arp_ref = ReferencePoint::from_ecef(arp_ecef).expect("arp ref");

        let mut errs_no_iono = Vec::new();
        let mut errs_klob = Vec::new();
        for epoch in &obs.epochs {
            if let Ok(sol) = solve_epoch(epoch, &nav, &bare_cfg) {
                errs_no_iono.push(ecef_to_enu(sol.pos_ecef, &arp_ref).expect("enu").norm_3d());
            }
            if let Ok(sol) = solve_epoch(epoch, &nav, &klob_cfg) {
                errs_klob.push(ecef_to_enu(sol.pos_ecef, &arp_ref).expect("enu").norm_3d());
            }
        }
        let rmse_no = rmse(&errs_no_iono).expect("no iono");
        let rmse_klob = rmse(&errs_klob).expect("klob");
        println!(
            "[{station} L1 24h] no_iono RMSE_3D={rmse_no:.3} m ({}/{}), klobuchar RMSE_3D={rmse_klob:.3} m ({}/{}), delta={:+.3} m",
            errs_no_iono.len(),
            obs.epochs.len(),
            errs_klob.len(),
            obs.epochs.len(),
            rmse_klob - rmse_no,
        );
    }
}
