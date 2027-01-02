//! CLI entry point for `nordic-gnss`.

use std::env;
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::process::{self, Command};

use nordic_gnss::constants::DEFAULT_ELEVATION_MASK_DEG;
use nordic_gnss::coords::{ecef_to_enu, ecef_to_geodetic, enu_to_ecef, ReferencePoint};
use nordic_gnss::doppler::{solve_epoch_velocity, DopplerConfig};
use nordic_gnss::ekf::{Ekf, EkfConfig, EkfEpochOutput};
use nordic_gnss::metrics::{
    compute_dop, compute_validation_report, percentile, rmse, write_epochs_csv, EpochRecord,
    ValidationReport,
};
use nordic_gnss::orbit::GpsEphemeris;
use nordic_gnss::report::{
    build_enu_svg_from_series, format_kpi_html, write_comparison_html_report, ModeView,
};
use nordic_gnss::rinex::{
    parse_klobuchar_file, parse_navigation_file, parse_observation_file, ObservationFile,
};
use nordic_gnss::solver::{solve_epoch, SolverConfig};
use nordic_gnss::types::Vec3;

const RAW_DATA_DIR: &str = "data/raw";
const SAMPLE_DATA_DIR: &str = "data/samples";

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum RunMode {
    Phase1,
    Phase2,
    Phase3,
    Ablation,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum EkfPreset {
    Static,
    Dynamic,
}

struct CliArgs {
    station_label: String,
    obs_path: PathBuf,
    nav_path: PathBuf,
    out_csv: Option<PathBuf>,
    elevation_mask_deg: f64,
    ref_ecef_override: Option<Vec3>,
    open_report: bool,
    mode: RunMode,
    ekf_preset: Option<EkfPreset>,
}

fn print_usage() {
    eprintln!(
        "nordic-gnss v{ver} - GPS/GNSS Positioning Engine\n\n\
         Quick Start:\n  \
         cargo run --release                    # Oslo (OSLS), Phase 2 full physics WLS\n  \
         cargo run --release -- OSLS --v1       # Phase 1: bare GPS L1 SPP\n  \
         cargo run --release -- OSLS --v2       # Phase 2: Sagnac + Einstein + Tropo + Iono-Free L1/L2 + WLS\n  \
         cargo run --release -- OSLS --v3       # Phase 3: 8-state EKF + Doppler + Klobuchar L1\n  \
         cargo run --release -- OSLS --ablation # Run all 6 Phase 1 -> Phase 2 steps and print ablation table\n  \
         cargo run --release -- ALIC --v2       # Alice Springs, Australia\n  \
         cargo run --release -- CAS1 --ablation # Casey Station, Antarctica\n\n\
         Usage:\n  \
         nordic-gnss [CODE] [--v1 | --v2 | --v3 | --ablation] [--dir <path>] [--out <csv>] [--mask <deg>] [--ref-xyz <X,Y,Z>] [--no-open]\n  \
         nordic-gnss <obs.rnx> <nav.rnx> [--v1 | --v2 | --v3 | --ablation] [--out <csv>] [--mask <deg>] [--ref-xyz <X,Y,Z>] [--no-open]\n\n\
         Options:\n  \
         --v1               Run Phase 1 (bare GPS L1 SPP baseline)\n  \
         --v2               Run Phase 2 (full physics WLS, default)\n  \
         --v3               Run Phase 3 (8-state EKF with Doppler and Klobuchar L1)\n  \
         --static           Force static_receiver preset in --v3 mode\n  \
         --dynamic          Force dynamic preset in --v3 mode\n  \
         --ablation         Run 6-step ablation study (Phase 1 -> Phase 2) and print comparison table\n  \
         --station <CODE>   Explicit station code (same as passing CODE directly)\n  \
         --dir <path>       Custom directory to search for station files\n  \
         --out <path>       Export per-epoch positions, ENU errors, and DOP to CSV\n  \
         --mask <deg>       Minimum satellite elevation angle above horizon [deg] (default: {DEFAULT_ELEVATION_MASK_DEG})\n  \
         --ref-xyz <X,Y,Z>  Known reference ECEF coordinates [m] (default: APPROX POSITION XYZ from RINEX header)\n  \
         --no-open          Generate HTML 3D report without automatically opening the browser",
        ver = env!("CARGO_PKG_VERSION")
    );
}

/// Finds observation (`<CODE>*_MO.rnx` / `.obs`) and navigation (`BRDC*.rnx` / `.nav`) files in `dir`.
fn discover_station_files(dir: &Path, station_code: &str) -> Result<(PathBuf, PathBuf), String> {
    let entries = fs::read_dir(dir)
        .map_err(|err| format!("cannot read data directory '{}': {err}", dir.display()))?;

    let code_upper = station_code.to_ascii_uppercase();
    let mut obs_matches: Vec<PathBuf> = Vec::new();
    let mut brdc_matches: Vec<PathBuf> = Vec::new();
    let mut fallback_nav_matches: Vec<PathBuf> = Vec::new();

    for entry in entries.flatten() {
        let path = entry.path();
        if !path.is_file() {
            continue;
        }
        let Some(name) = path.file_name().and_then(|n| n.to_str()) else {
            continue;
        };
        let upper = name.to_ascii_uppercase();

        let is_obs = upper.starts_with(&code_upper)
            && (upper.ends_with("_MO.RNX")
                || upper.ends_with(".OBS")
                || (upper.ends_with(".RNX") && !upper.ends_with("N.RNX")));

        if is_obs {
            obs_matches.push(path);
            continue;
        }

        if upper.starts_with("BRDC") && (upper.ends_with(".RNX") || upper.ends_with(".NAV")) {
            brdc_matches.push(path);
        } else if upper.starts_with(&code_upper)
            && (upper.ends_with("_GN.RNX")
                || upper.ends_with("_MN.RNX")
                || upper.ends_with(".NAV"))
        {
            fallback_nav_matches.push(path);
        }
    }

    obs_matches.sort();
    brdc_matches.sort();
    fallback_nav_matches.sort();

    let obs_path = obs_matches.into_iter().next().ok_or_else(|| {
        format!(
            "no RINEX observation file matching '{code_upper}*' found in '{}'",
            dir.display()
        )
    })?;

    let nav_path = brdc_matches
        .into_iter()
        .next()
        .or_else(|| fallback_nav_matches.into_iter().next())
        .ok_or_else(|| {
            format!(
                "no RINEX navigation file (BRDC*.rnx or {code_upper}*_GN.rnx) found in '{}'",
                dir.display()
            )
        })?;

    Ok((obs_path, nav_path))
}

fn parse_args() -> Result<CliArgs, String> {
    let args: Vec<String> = env::args().skip(1).collect();
    if args.iter().any(|a| a == "-h" || a == "--help") {
        print_usage();
        process::exit(0);
    }

    let mut positional: Vec<String> = Vec::new();
    let mut station: Option<String> = None;
    let mut custom_dir: Option<PathBuf> = None;
    let mut out_csv: Option<PathBuf> = None;
    let mut elevation_mask_deg = DEFAULT_ELEVATION_MASK_DEG;
    let mut ref_ecef_override: Option<Vec3> = None;
    let mut open_report = true;
    let mut mode = RunMode::Phase2;
    let mut ekf_preset: Option<EkfPreset> = None;

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-v1" | "--v1" => mode = RunMode::Phase1,
            "-v2" | "--v2" => mode = RunMode::Phase2,
            "-v3" | "--v3" => mode = RunMode::Phase3,
            "--static" => ekf_preset = Some(EkfPreset::Static),
            "--dynamic" => ekf_preset = Some(EkfPreset::Dynamic),
            "--ablation" => mode = RunMode::Ablation,
            "--no-open" => open_report = false,
            "--station" => {
                i += 1;
                let val = args
                    .get(i)
                    .ok_or("--station requires a station code (e.g. OSLS, ALIC, CAS1)")?;
                station = Some(val.clone());
            }
            "--dir" => {
                i += 1;
                let val = args.get(i).ok_or("--dir requires a directory path")?;
                custom_dir = Some(PathBuf::from(val));
            }
            "--out" => {
                i += 1;
                let val = args.get(i).ok_or("--out requires a file path")?;
                out_csv = Some(PathBuf::from(val));
            }
            "--mask" => {
                i += 1;
                let val = args.get(i).ok_or("--mask requires an angle in degrees")?;
                elevation_mask_deg = val
                    .parse::<f64>()
                    .map_err(|_| format!("invalid --mask value: '{val}'"))?;
            }
            "--ref-xyz" => {
                i += 1;
                let val = args.get(i).ok_or("--ref-xyz requires X,Y,Z in meters")?;
                let parts: Vec<&str> = val.split(',').collect();
                if parts.len() != 3 {
                    return Err(format!("--ref-xyz must be X,Y,Z, got '{val}'"));
                }
                let x: f64 = parts[0]
                    .trim()
                    .parse()
                    .map_err(|_| format!("invalid X in --ref-xyz: '{}'", parts[0]))?;
                let y: f64 = parts[1]
                    .trim()
                    .parse()
                    .map_err(|_| format!("invalid Y in --ref-xyz: '{}'", parts[1]))?;
                let z: f64 = parts[2]
                    .trim()
                    .parse()
                    .map_err(|_| format!("invalid Z in --ref-xyz: '{}'", parts[2]))?;
                ref_ecef_override = Some(Vec3::new(x, y, z));
            }
            other if other.starts_with('-') => {
                return Err(format!("unknown argument: '{other}'"));
            }
            other => {
                positional.push(other.to_string());
            }
        }
        i += 1;
    }

    let station_code = station.or_else(|| {
        if positional.is_empty() {
            Some("OSLS".to_string())
        } else if positional.len() == 1 {
            Some(positional[0].clone())
        } else {
            None
        }
    });

    let (station_label, obs_path, nav_path) = if let Some(code) = station_code {
        let (obs, nav) = if let Some(dir) = custom_dir {
            discover_station_files(&dir, &code)?
        } else {
            discover_station_files(Path::new(RAW_DATA_DIR), &code)
                .or_else(|_| discover_station_files(Path::new(SAMPLE_DATA_DIR), &code))?
        };
        (code.to_ascii_uppercase(), obs, nav)
    } else if positional.len() == 2 {
        let obs = PathBuf::from(&positional[0]);
        let label = obs
            .file_stem()
            .and_then(|s| s.to_str())
            .map(|s| s.chars().take(4).collect::<String>().to_ascii_uppercase())
            .unwrap_or_else(|| "STATION".to_string());
        (label, obs, PathBuf::from(&positional[1]))
    } else {
        return Err("provide [CODE] (e.g. OSLS) or both <obs.rnx> and <nav.rnx>".to_string());
    };

    Ok(CliArgs {
        station_label,
        obs_path,
        nav_path,
        out_csv,
        elevation_mask_deg,
        ref_ecef_override,
        open_report,
        mode,
        ekf_preset,
    })
}

/// Solves all epochs for a single [`SolverConfig`] and returns solved records + skipped count.
fn evaluate_config(
    obs_file: &ObservationFile,
    ephemerides: &[GpsEphemeris],
    reference: Option<&ReferencePoint>,
    config: &SolverConfig,
    log_errors: bool,
) -> Result<(Vec<EpochRecord>, usize), Box<dyn std::error::Error>> {
    let mut records = Vec::with_capacity(obs_file.epochs.len());
    let mut failed_epochs = 0usize;
    let mut last_solved_ecef: Option<Vec3> = None;
    const MAX_LOGGED_ERRORS: usize = 5;

    for (idx, epoch) in obs_file.epochs.iter().enumerate() {
        // Epoch 1 starts cold from (0, 0, 0) without peeking at Ground Truth.
        // Subsequent epochs warm-start from the previous solved position so the elevation
        // mask filters low-elevation outliers before the first iteration (with cold-start fallback).
        let epoch_result = match last_solved_ecef {
            Some(prev_pos) if config.initial_position_ecef.norm() < 1.0 => {
                let warm_config = SolverConfig {
                    initial_position_ecef: prev_pos,
                    ..*config
                };
                solve_epoch(epoch, ephemerides, &warm_config)
                    .or_else(|_| solve_epoch(epoch, ephemerides, config))
            }
            _ => solve_epoch(epoch, ephemerides, config),
        };

        let solution = match epoch_result {
            Ok(sol) => {
                last_solved_ecef = Some(sol.pos_ecef);
                sol
            }
            Err(err) => {
                failed_epochs += 1;
                if log_errors && failed_epochs <= MAX_LOGGED_ERRORS {
                    eprintln!(
                        "[main] epoch #{idx} (week {}, tow {:.1}s) skipped: {err}",
                        epoch.time.week,
                        epoch.time.tow()
                    );
                }
                continue;
            }
        };

        let geodetic = ecef_to_geodetic(solution.pos_ecef)?;
        let dop = compute_dop(solution.q_ecef, geodetic)?;
        let enu_error = match reference {
            Some(rp) => Some(ecef_to_enu(solution.pos_ecef, rp)?),
            None => None,
        };

        records.push(EpochRecord {
            time: epoch.time,
            solution,
            geodetic,
            enu_error,
            dop,
        });
    }

    if log_errors && failed_epochs > MAX_LOGGED_ERRORS {
        eprintln!(
            "[main] ... and {} additional epoch failures suppressed",
            failed_epochs - MAX_LOGGED_ERRORS
        );
    }

    Ok((records, failed_epochs))
}

fn run_ablation(
    station_label: &str,
    obs_file: &ObservationFile,
    ephemerides: &[GpsEphemeris],
    reference: &ReferencePoint,
    elevation_mask_deg: f64,
) -> Result<(), Box<dyn std::error::Error>> {
    let base = SolverConfig {
        elevation_mask_deg,
        ..SolverConfig::phase1_bare()
    };

    let stages: [(&str, SolverConfig); 6] = [
        ("1. Baseline (Phase 1 Bare L1)", base),
        (
            "2. + Sagnac Earth Rotation",
            SolverConfig {
                use_sagnac: true,
                ..base
            },
        ),
        (
            "3. + Einstein Relativity",
            SolverConfig {
                use_sagnac: true,
                use_relativity: true,
                ..base
            },
        ),
        (
            "4. + Saastamoinen Troposphere",
            SolverConfig {
                use_sagnac: true,
                use_relativity: true,
                use_troposphere: true,
                ..base
            },
        ),
        (
            "5. + Ionosphere-Free (L1/L2)",
            SolverConfig {
                use_sagnac: true,
                use_relativity: true,
                use_troposphere: true,
                use_ionosphere_free: true,
                ..base
            },
        ),
        (
            "6. + Elevation WLS (Phase 2)",
            SolverConfig {
                elevation_mask_deg,
                ..SolverConfig::phase2_full()
            },
        ),
    ];

    println!(
        "\n=== Phase 2 Ablation Study — Station {} ({} epochs, mask {:.1}°) ===",
        station_label,
        obs_file.epochs.len(),
        elevation_mask_deg
    );
    println!(
        "{:<32} | {:>9} | {:>7} | {:>7} | {:>7} | {:>7} | {:>7} | {:>8}",
        "Configuration", "Solved", "East", "North", "Up", "3D RMSE", "P95 3D", "vs Base"
    );
    println!("{}", "-".repeat(104));

    let mut baseline_3d: Option<f64> = None;

    for (name, cfg) in &stages {
        let (records, _) = evaluate_config(obs_file, ephemerides, Some(reference), cfg, false)?;
        if records.is_empty() {
            println!("{:<32} | {:>9} |  (no solved epochs)", name, "0");
            continue;
        }
        let rep: ValidationReport = compute_validation_report(&records, obs_file.epochs.len())?;
        let delta_str = match baseline_3d {
            None => {
                baseline_3d = Some(rep.rmse_3d_m);
                "baseline".to_string()
            }
            Some(b) if b > 0.0 => {
                let pct = ((rep.rmse_3d_m - b) / b) * 100.0;
                format!("{pct:+.1}%")
            }
            Some(_) => "n/a".to_string(),
        };

        println!(
            "{:<32} | {:>4}/{:<4} | {:>6.2}m | {:>6.2}m | {:>6.2}m | {:>6.2}m | {:>6.2}m | {:>8}",
            name,
            rep.epochs_solved,
            rep.epochs_total,
            rep.rmse_east_m,
            rep.rmse_north_m,
            rep.rmse_up_m,
            rep.rmse_3d_m,
            rep.p95_3d_m,
            delta_str
        );
    }

    println!("{}", "=".repeat(104));
    Ok(())
}

fn run(cli: CliArgs) -> Result<(), Box<dyn std::error::Error>> {
    let ver = env!("CARGO_PKG_VERSION");
    let (banner_title, phase_tag) = match cli.mode {
        RunMode::Phase1 => (
            format!("nordic-gnss v{ver} — Phase 1: Bare GPS L1 Single Point Positioning (SPP)"),
            "PHASE 01 · BARE GPS L1 SPP",
        ),
        RunMode::Phase2 => (
            format!("nordic-gnss v{ver} — Phase 2: Full Physics WLS (Sagnac + Einstein + Tropo + L1/L2)"),
            "PHASE 02 · FULL PHYSICS WLS (L1/L2)",
        ),
        RunMode::Phase3 => (
            format!("nordic-gnss v{ver} — Phase 3: 8-State EKF + Doppler + Klobuchar L1"),
            "PHASE 03 · 8-STATE EKF",
        ),
        RunMode::Ablation => (
            format!("nordic-gnss v{ver} — Phase 2 Ablation Study (Phase 1 -> Phase 2)"),
            "PHASE 02 · ABLATION STUDY",
        ),
    };

    println!("==========================================================================");
    println!("  {banner_title}");
    println!("==========================================================================");
    println!("  Observations (RINEX .obs) : {}", cli.obs_path.display());
    println!("  Orbits / NAV (RINEX .nav) : {}", cli.nav_path.display());

    let obs_file = parse_observation_file(&cli.obs_path)?;
    let ephemerides = parse_navigation_file(&cli.nav_path)?;

    println!(
        "  Loaded                    : {} epochs, {} GPS satellite ephemerides",
        obs_file.epochs.len(),
        ephemerides.len()
    );

    let reference = match cli.ref_ecef_override {
        Some(ref_ecef) => {
            let rp = ReferencePoint::from_ecef(ref_ecef)?;
            println!("\n[Ground Truth — User Override Reference Position (--ref-xyz)]");
            println!(
                "  ECEF (Earth-Centered)     : X={:.3} m, Y={:.3} m, Z={:.3} m",
                rp.ecef.x, rp.ecef.y, rp.ecef.z
            );
            println!(
                "  WGS84 (Lat / Lon / Alt)   : {:.6}°, {:.6}°, {:.2} m",
                rp.geo.lat_deg(),
                rp.geo.lon_deg(),
                rp.geo.height_m
            );
            Some(rp)
        }
        None => match obs_file.approx_position_ecef {
            Some(marker_ecef) if marker_ecef.norm() < 1.0 => {
                eprintln!(
                    "[main] info: APPROX POSITION XYZ is (0, 0, 0) (kinematic/rover file); ENU accuracy metrics skipped"
                );
                None
            }
            Some(marker_ecef) => {
                let marker_rp = ReferencePoint::from_ecef(marker_ecef)?;
                let (rp, applied_delta) = match obs_file.antenna_delta_enu {
                    Some(delta) if delta.norm_3d() > 0.0 => {
                        let arp_ecef = enu_to_ecef(delta, &marker_rp)?;
                        (ReferencePoint::from_ecef(arp_ecef)?, Some(delta))
                    }
                    _ => (marker_rp, None),
                };
                println!("\n[Ground Truth — Known Reference Station Position (ARP)]");
                println!(
                    "  ECEF (Earth-Centered)     : X={:.3} m, Y={:.3} m, Z={:.3} m",
                    rp.ecef.x, rp.ecef.y, rp.ecef.z
                );
                println!(
                    "  WGS84 (Lat / Lon / Alt)   : {:.6}°, {:.6}°, {:.2} m",
                    rp.geo.lat_deg(),
                    rp.geo.lon_deg(),
                    rp.geo.height_m
                );
                if let Some(delta) = applied_delta {
                    println!(
                        "  Antenna Delta (H / E / N) : +{:.4} m Up, {:+.4} m E, {:+.4} m N (applied to marker)",
                        delta.up_m, delta.east_m, delta.north_m
                    );
                }
                Some(rp)
            }
            None => {
                eprintln!(
                    "[main] warning: no reference position (--ref-xyz or APPROX POSITION XYZ); ENU accuracy metrics skipped"
                );
                None
            }
        },
    };

    if cli.mode == RunMode::Phase3 {
        return run_phase3(&cli, &obs_file, &ephemerides, reference.as_ref());
    }

    if cli.mode == RunMode::Ablation {
        let Some(rp) = reference.as_ref() else {
            return Err("ablation study requires a reference position (--ref-xyz or APPROX POSITION XYZ)".into());
        };
        return run_ablation(
            &cli.station_label,
            &obs_file,
            &ephemerides,
            rp,
            cli.elevation_mask_deg,
        );
    }

    let solver_config = match cli.mode {
        RunMode::Phase1 => SolverConfig {
            elevation_mask_deg: cli.elevation_mask_deg,
            ..SolverConfig::phase1_bare()
        },
        RunMode::Phase2 | RunMode::Phase3 | RunMode::Ablation => SolverConfig {
            elevation_mask_deg: cli.elevation_mask_deg,
            ..SolverConfig::phase2_full()
        },
    };

    let (records, failed_epochs) = evaluate_config(
        &obs_file,
        &ephemerides,
        reference.as_ref(),
        &solver_config,
        true,
    )?;

    println!("\n[Solver Summary — Cold Start from Earth Center (0, 0, 0)]");
    println!(
        "  Epochs Solved             : {}/{} (skipped: {}, elevation mask: {:.1}°)",
        records.len(),
        obs_file.epochs.len(),
        failed_epochs,
        cli.elevation_mask_deg
    );

    if let Some(first) = records.first() {
        println!(
            "  First Epoch Estimate      : {:.6}°, {:.6}°, {:.2} m ({} GPS satellites used)",
            first.geodetic.lat_deg(),
            first.geodetic.lon_deg(),
            first.geodetic.height_m,
            first.solution.satellites_used
        );
    }

    let validation_report = if reference.is_some() && !records.is_empty() {
        let report = compute_validation_report(&records, obs_file.epochs.len())?;
        println!("\n[Accuracy Report — Local East-North-Up (ENU) Error vs Ground Truth]");
        println!("  RMSE (Root Mean Square Error — typical error magnitude):");
        println!("    East  (West <-> East)   : {:>7.3} m", report.rmse_east_m);
        println!("    North (South <-> North) : {:>7.3} m", report.rmse_north_m);
        println!("    Up    (Altitude)        : {:>7.3} m", report.rmse_up_m);
        println!("    Horizontal (2D Map)     : {:>7.3} m", report.rmse_horizontal_m);
        println!("    3D Total Position       : {:>7.3} m", report.rmse_3d_m);
        println!("  Percentiles & Worst Case:");
        println!("    P95 Horizontal (95% <=) : {:>7.3} m", report.p95_horizontal_m);
        println!("    P95 3D Total   (95% <=) : {:>7.3} m", report.p95_3d_m);
        println!("    Max 3D Error            : {:>7.3} m", report.max_3d_m);
        println!("\n[Constellation Geometry — Mean DOP (Dilution of Precision; < 2.0 is excellent)]");
        println!("  PDOP (3D Position)        : {:.2}", report.mean_pdop);
        println!("  HDOP (2D Horizontal)      : {:.2}", report.mean_hdop);
        println!("  VDOP (Vertical Altitude)  : {:.2}", report.mean_vdop);
        Some(report)
    } else {
        None
    };

    if let Some(out_path) = cli.out_csv {
        write_epochs_csv(&out_path, &records)?;
        println!(
            "\n[Export] Wrote {} epochs to {}",
            records.len(),
            out_path.display()
        );
    }

    if !records.is_empty() {
        let report_dir = if Path::new(RAW_DATA_DIR).is_dir() {
            PathBuf::from(RAW_DATA_DIR)
        } else {
            env::temp_dir()
        };
        let html_path = report_dir.join(format!(
            "report_{}.html",
            cli.station_label.to_ascii_lowercase()
        ));
        let mut views = Vec::new();
        let klobuchar = parse_klobuchar_file(&cli.nav_path)?;

        // Build V1 view.
        let v1_cfg = SolverConfig {
            elevation_mask_deg: cli.elevation_mask_deg,
            ..SolverConfig::phase1_bare()
        };
        if let Ok((v1_recs, _)) = evaluate_config(&obs_file, &ephemerides, reference.as_ref(), &v1_cfg, true) {
            if !v1_recs.is_empty() {
                if let Ok(v1_view) = mode_view_from_records("v1", &v1_recs, obs_file.epochs.len(), reference.is_some()) {
                    views.push(v1_view);
                }
            }
        }

        // Build V2 view (when L2 data yields solved epochs).
        let v2_cfg = SolverConfig {
            elevation_mask_deg: cli.elevation_mask_deg,
            ..SolverConfig::phase2_full()
        };
        if let Ok((v2_recs, _)) = evaluate_config(&obs_file, &ephemerides, reference.as_ref(), &v2_cfg, true) {
            if !v2_recs.is_empty() {
                if let Ok(v2_view) = mode_view_from_records("v2", &v2_recs, obs_file.epochs.len(), reference.is_some()) {
                    views.push(v2_view);
                }
            }
        }

        // Build V3 view (8-state EKF + Doppler + Klobuchar L1).
        if let Ok(v3_outputs) = compute_phase3_outputs(&obs_file, &ephemerides, reference.as_ref(), cli.elevation_mask_deg, klobuchar, cli.ekf_preset) {
            if !v3_outputs.is_empty() {
                if let Ok(v3_view) = mode_view_from_ekf(&v3_outputs, obs_file.epochs.len(), reference.as_ref()) {
                    views.push(v3_view);
                }
            }
        }

        let initial_mode = match cli.mode {
            RunMode::Phase1 => "v1",
            RunMode::Phase2 | RunMode::Ablation => "v2",
            RunMode::Phase3 => "v3",
        };
        let first = &records[0];
        let station_geo = reference.map(|r| r.geo).unwrap_or(first.geodetic);
        let station_ecef = reference.map(|r| r.ecef).unwrap_or(first.solution.pos_ecef);
        let _ = phase_tag;
        let _ = validation_report;

        if !views.is_empty() {
            write_comparison_html_report(
                &html_path,
                &cli.station_label,
                initial_mode,
                station_geo,
                station_ecef,
                &first.solution,
                obs_file.epochs.len(),
                &views,
            )?;
            println!(
                "\n[Map Dashboard] Saved interactive V1/V2/V3 report to {}",
                html_path.display()
            );

            if cli.open_report {
                open_in_browser(&html_path);
            }
        }
    }

    println!("==========================================================================");
    Ok(())
}

fn mode_view_from_records(
    id: &'static str,
    records: &[EpochRecord],
    epochs_total: usize,
    has_ref: bool,
) -> Result<ModeView, Box<dyn std::error::Error>> {
    let kpi_html = if has_ref {
        let rep = compute_validation_report(records, epochs_total)?;
        format_kpi_html(&rep, None)
    } else {
        format!(
            "<div class=\"kpi\"><span class=\"k\">Solved</span><span class=\"v\">{}/{}</span></div>\
             <div class=\"kpi\"><span class=\"k\">PDOP</span><span class=\"v\">{:.2}</span></div>",
            records.len(),
            epochs_total,
            records[0].dop.pdop
        )
    };
    let mut times = Vec::with_capacity(records.len());
    let mut east = Vec::with_capacity(records.len());
    let mut north = Vec::with_capacity(records.len());
    let mut up = Vec::with_capacity(records.len());
    for rec in records {
        if let Some(enu) = rec.enu_error {
            times.push(rec.time.tow());
            east.push(enu.east_m);
            north.push(enu.north_m);
            up.push(enu.up_m);
        }
    }
    Ok(ModeView {
        id,
        kpi_html,
        enu_svg: build_enu_svg_from_series(&times, &east, &north, &up),
    })
}

fn compute_phase3_outputs(
    obs_file: &ObservationFile,
    ephemerides: &[GpsEphemeris],
    reference: Option<&ReferencePoint>,
    elevation_mask_deg: f64,
    klobuchar: Option<nordic_gnss::ionosphere::KlobucharParams>,
    preset: Option<EkfPreset>,
) -> Result<Vec<EkfEpochOutput>, Box<dyn std::error::Error>> {
    let resolved = preset.unwrap_or(if reference.is_some() {
        EkfPreset::Static
    } else {
        EkfPreset::Dynamic
    });
    let base_cfg = match resolved {
        EkfPreset::Static => EkfConfig::static_receiver(),
        EkfPreset::Dynamic => EkfConfig::dynamic(),
    };
    let ekf_cfg = EkfConfig {
        elevation_mask_deg,
        klobuchar,
        ..base_cfg
    };
    let init_spp_cfg = SolverConfig {
        elevation_mask_deg,
        use_sagnac: true,
        use_relativity: true,
        use_troposphere: true,
        use_ionosphere_free: false,
        klobuchar,
        use_elevation_weights: true,
        ..SolverConfig::phase1_bare()
    };
    let dop_cfg = DopplerConfig {
        elevation_mask_deg,
        ..DopplerConfig::full()
    };

    let mut ekf: Option<Ekf> = None;
    let mut outputs: Vec<EkfEpochOutput> = Vec::with_capacity(obs_file.epochs.len());
    for epoch in &obs_file.epochs {
        if ekf.is_none() {
            let Ok(spp) = solve_epoch(epoch, ephemerides, &init_spp_cfg) else {
                continue;
            };
            let dop = solve_epoch_velocity(epoch, ephemerides, spp.pos_ecef, &dop_cfg);
            let filter = match dop {
                Ok(ref vel) => Ekf::from_spp_and_doppler(&spp, vel, epoch.time, ekf_cfg)?,
                Err(_) => Ekf::from_spp(&spp, epoch.time, ekf_cfg)?,
            };
            let (vel_ecef_mps, clock_drift_mps, dopplers_used) = match dop {
                Ok(vel) => (vel.velocity_ecef_mps, vel.clock_drift_mps, vel.satellites_used),
                Err(_) => (Vec3::zero(), 0.0, 0),
            };
            outputs.push(EkfEpochOutput {
                time: epoch.time,
                pos_ecef_m: spp.pos_ecef,
                vel_ecef_mps,
                clock_bias_m: spp.clock_bias_m,
                clock_drift_mps,
                covariance: *filter.covariance(),
                pseudoranges_used: spp.satellites_used,
                dopplers_used,
                rejected_observations: 0,
                cn0_fallback_count: 0,
                pr_residuals_m: spp.residuals_m,
                doppler_residuals_mps: Vec::new(),
            });
            ekf = Some(filter);
            continue;
        }
        if let Some(filter) = ekf.as_mut() {
            if let Ok(out) = filter.step(epoch, ephemerides) {
                outputs.push(out);
            }
        }
    }
    Ok(outputs)
}

fn mode_view_from_ekf(
    outputs: &[EkfEpochOutput],
    epochs_total: usize,
    reference: Option<&ReferencePoint>,
) -> Result<ModeView, Box<dyn std::error::Error>> {
    let mut times = Vec::with_capacity(outputs.len());
    let mut east = Vec::with_capacity(outputs.len());
    let mut north = Vec::with_capacity(outputs.len());
    let mut up = Vec::with_capacity(outputs.len());
    let mut err_3d = Vec::with_capacity(outputs.len());
    let mut horiz = Vec::with_capacity(outputs.len());
    let mut vel_3d = Vec::with_capacity(outputs.len());

    if let Some(rp) = reference {
        for out in outputs {
            let enu = ecef_to_enu(out.pos_ecef_m, rp)?;
            times.push(out.time.tow());
            east.push(enu.east_m);
            north.push(enu.north_m);
            up.push(enu.up_m);
            horiz.push(enu.horizontal_norm());
            err_3d.push(enu.norm_3d());
            vel_3d.push(out.vel_ecef_mps.norm());
        }
    }

    let kpi_html = if !err_3d.is_empty() {
        let rep = ValidationReport {
            epochs_total,
            epochs_solved: outputs.len(),
            epochs_validated: err_3d.len(),
            rmse_east_m: rmse(&east)?,
            rmse_north_m: rmse(&north)?,
            rmse_up_m: rmse(&up)?,
            rmse_horizontal_m: rmse(&horiz)?,
            rmse_3d_m: rmse(&err_3d)?,
            p95_horizontal_m: percentile(&horiz, 95.0)?,
            p95_3d_m: percentile(&err_3d, 95.0)?,
            max_3d_m: err_3d.iter().copied().fold(0.0_f64, f64::max),
            mean_pdop: 0.0,
            mean_hdop: 0.0,
            mean_vdop: 0.0,
        };
        format_kpi_html(&rep, Some(rmse(&vel_3d)?))
    } else {
        format!(
            "<div class=\"kpi\"><span class=\"k\">Solved</span><span class=\"v\">{}/{}</span></div>",
            outputs.len(),
            epochs_total
        )
    };

    Ok(ModeView {
        id: "v3",
        kpi_html,
        enu_svg: build_enu_svg_from_series(&times, &east, &north, &up),
    })
}

fn write_phase3_csv(path: &Path, outputs: &[EkfEpochOutput]) -> Result<(), Box<dyn std::error::Error>> {
    let file = File::create(path)?;
    let mut w = BufWriter::new(file);
    writeln!(
        w,
        "week,tow_s,lat_deg,lon_deg,height_m,vel_x_mps,vel_y_mps,vel_z_mps,clock_bias_m,clock_drift_mps,prs_used,dopplers_used,rejected"
    )?;
    for out in outputs {
        let geo = ecef_to_geodetic(out.pos_ecef_m)?;
        writeln!(
            w,
            "{},{:.6},{:.9},{:.9},{:.4},{:.6},{:.6},{:.6},{:.4},{:.6},{},{},{}",
            out.time.week,
            out.time.tow(),
            geo.lat_deg(),
            geo.lon_deg(),
            geo.height_m,
            out.vel_ecef_mps.x,
            out.vel_ecef_mps.y,
            out.vel_ecef_mps.z,
            out.clock_bias_m,
            out.clock_drift_mps,
            out.pseudoranges_used,
            out.dopplers_used,
            out.rejected_observations,
        )?;
    }
    w.flush()?;
    Ok(())
}

fn svg_polyline(values: &[f64], width: f64, height: f64, pad: f64, max_val: f64) -> String {
    if values.is_empty() || !max_val.is_finite() || max_val <= 0.0 {
        return String::new();
    }
    let inner_w = width - 2.0 * pad;
    let inner_h = height - 2.0 * pad;
    let denom = (values.len().saturating_sub(1)).max(1) as f64;
    let mut pts = String::with_capacity(values.len() * 14);
    for (i, &v) in values.iter().enumerate() {
        let x = pad + (i as f64 / denom) * inner_w;
        let clamped = v.clamp(0.0, max_val);
        let y = height - pad - (clamped / max_val) * inner_h;
        if i > 0 {
            pts.push(' ');
        }
        pts.push_str(&format!("{x:.1},{y:.1}"));
    }
    pts
}

fn write_phase3_html_report(
    path: &Path,
    station: &str,
    preset: &str,
    outputs: &[EkfEpochOutput],
    reference: Option<&ReferencePoint>,
) -> Result<(), Box<dyn std::error::Error>> {
    let speeds: Vec<f64> = outputs.iter().map(|o| o.vel_ecef_mps.norm()).collect();
    let max_speed = speeds.iter().copied().fold(0.0_f64, f64::max).max(1e-3);
    let speed_pts = svg_polyline(&speeds, 900.0, 220.0, 32.0, max_speed);

    let (top_title, top_pts, top_max) = if let Some(rp) = reference {
        let errs: Vec<f64> = outputs
            .iter()
            .filter_map(|o| ecef_to_enu(o.pos_ecef_m, rp).ok().map(|e| e.norm_3d()))
            .collect();
        let m = errs.iter().copied().fold(0.0_f64, f64::max).max(1e-3);
        ("3D Position Error [m]", svg_polyline(&errs, 900.0, 220.0, 32.0, m), m)
    } else {
        let mut xs = Vec::with_capacity(outputs.len());
        let mut ys = Vec::with_capacity(outputs.len());
        if let Some(first) = outputs.first() {
            if let Ok(origin) = ReferencePoint::from_ecef(first.pos_ecef_m) {
                for o in outputs {
                    if let Ok(e) = ecef_to_enu(o.pos_ecef_m, &origin) {
                        xs.push(e.east_m);
                        ys.push(e.north_m);
                    }
                }
            }
        }
        let min_x = xs.iter().copied().fold(f64::INFINITY, f64::min);
        let max_x = xs.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        let min_y = ys.iter().copied().fold(f64::INFINITY, f64::min);
        let max_y = ys.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        let span = (max_x - min_x).max(max_y - min_y).max(1.0);
        let mut pts = String::new();
        for (i, (&x, &y)) in xs.iter().zip(ys.iter()).enumerate() {
            let sx = 32.0 + ((x - min_x) / span) * 836.0;
            let sy = 188.0 - ((y - min_y) / span) * 156.0;
            if i > 0 {
                pts.push(' ');
            }
            pts.push_str(&format!("{sx:.1},{sy:.1}"));
        }
        ("Local ENU Track [m]", pts, span)
    };

    let file = File::create(path)?;
    let mut w = BufWriter::new(file);
    writeln!(
        w,
        "<!doctype html><html><head><meta charset=\"utf-8\"><title>{station} Phase 3 EKF</title>\
         <style>body{{background:#0f172a;color:#e2e8f0;font-family:monospace;padding:24px;}}\
         h1{{font-size:18px;margin:0 0 8px;}}p{{color:#94a3b8;margin:0 0 20px;}}\
         .card{{background:#1e293b;border:1px solid #334155;border-radius:8px;padding:16px;margin-bottom:16px;}}\
         svg{{width:100%;height:auto;display:block;}}</style></head><body>\
         <h1>{station} · Phase 3 EKF · {preset}</h1>\
         <p>{} epochs solved</p>\
         <div class=\"card\"><div>{top_title} (max/span: {top_max:.3})</div>\
         <svg viewBox=\"0 0 900 220\"><polyline fill=\"none\" stroke=\"#38bdf8\" stroke-width=\"2\" points=\"{top_pts}\"/></svg></div>\
         <div class=\"card\"><div>3D Speed [m/s] (max: {max_speed:.4})</div>\
         <svg viewBox=\"0 0 900 220\"><polyline fill=\"none\" stroke=\"#34d399\" stroke-width=\"2\" points=\"{speed_pts}\"/></svg></div>\
         </body></html>",
        outputs.len()
    )?;
    w.flush()?;
    Ok(())
}

fn run_phase3(
    cli: &CliArgs,
    obs_file: &ObservationFile,
    ephemerides: &[GpsEphemeris],
    reference: Option<&ReferencePoint>,
) -> Result<(), Box<dyn std::error::Error>> {
    let klobuchar = parse_klobuchar_file(&cli.nav_path)?;
    let resolved_preset = cli.ekf_preset.unwrap_or(if reference.is_some() {
        EkfPreset::Static
    } else {
        EkfPreset::Dynamic
    });
    let (preset_name, base_cfg) = match resolved_preset {
        EkfPreset::Static => ("static_receiver", EkfConfig::static_receiver()),
        EkfPreset::Dynamic => ("dynamic", EkfConfig::dynamic()),
    };
    let ekf_cfg = EkfConfig {
        elevation_mask_deg: cli.elevation_mask_deg,
        klobuchar,
        ..base_cfg
    };
    let init_spp_cfg = SolverConfig {
        elevation_mask_deg: cli.elevation_mask_deg,
        use_sagnac: true,
        use_relativity: true,
        use_troposphere: true,
        use_ionosphere_free: false,
        klobuchar,
        use_elevation_weights: true,
        ..SolverConfig::phase1_bare()
    };
    let dop_cfg = DopplerConfig {
        elevation_mask_deg: cli.elevation_mask_deg,
        ..DopplerConfig::full()
    };

    let mut ekf: Option<Ekf> = None;
    let mut outputs: Vec<EkfEpochOutput> = Vec::with_capacity(obs_file.epochs.len());
    let mut skipped_epochs = 0usize;

    for epoch in &obs_file.epochs {
        if ekf.is_none() {
            let spp = match solve_epoch(epoch, ephemerides, &init_spp_cfg) {
                Ok(sol) => sol,
                Err(_) => {
                    skipped_epochs += 1;
                    continue;
                }
            };
            let dop = solve_epoch_velocity(epoch, ephemerides, spp.pos_ecef, &dop_cfg);
            let filter = match dop {
                Ok(ref vel) => Ekf::from_spp_and_doppler(&spp, vel, epoch.time, ekf_cfg)?,
                Err(_) => Ekf::from_spp(&spp, epoch.time, ekf_cfg)?,
            };
            let (vel_ecef_mps, clock_drift_mps, dopplers_used) = match dop {
                Ok(vel) => (vel.velocity_ecef_mps, vel.clock_drift_mps, vel.satellites_used),
                Err(_) => (Vec3::zero(), 0.0, 0),
            };
            outputs.push(EkfEpochOutput {
                time: epoch.time,
                pos_ecef_m: spp.pos_ecef,
                vel_ecef_mps,
                clock_bias_m: spp.clock_bias_m,
                clock_drift_mps,
                covariance: *filter.covariance(),
                pseudoranges_used: spp.satellites_used,
                dopplers_used,
                rejected_observations: 0,
                cn0_fallback_count: 0,
                pr_residuals_m: spp.residuals_m,
                doppler_residuals_mps: Vec::new(),
            });
            ekf = Some(filter);
            continue;
        }

        if let Some(filter) = ekf.as_mut() {
            match filter.step(epoch, ephemerides) {
                Ok(out) => outputs.push(out),
                Err(_) => skipped_epochs += 1,
            }
        }
    }

    println!("\n[EKF Summary]");
    println!("  Preset                    : {preset_name}");
    println!(
        "  Klobuchar L1              : {}",
        if klobuchar.is_some() { "enabled" } else { "absent in BRDC header" }
    );
    println!(
        "  Epochs Solved             : {}/{} (skipped: {}, elevation mask: {:.1}°)",
        outputs.len(),
        obs_file.epochs.len(),
        skipped_epochs,
        cli.elevation_mask_deg
    );

    if let Some(first) = outputs.first() {
        let g = ecef_to_geodetic(first.pos_ecef_m)?;
        println!(
            "  First Epoch Estimate      : {:.6}°, {:.6}°, {:.2} m",
            g.lat_deg(),
            g.lon_deg(),
            g.height_m
        );
    }
    if let Some(last) = outputs.last() {
        let g = ecef_to_geodetic(last.pos_ecef_m)?;
        println!(
            "  Last Epoch Estimate       : {:.6}°, {:.6}°, {:.2} m",
            g.lat_deg(),
            g.lon_deg(),
            g.height_m
        );
    }

    if let Some(rp) = reference {
        if !outputs.is_empty() {
            let mut err_e = Vec::with_capacity(outputs.len());
            let mut err_n = Vec::with_capacity(outputs.len());
            let mut err_u = Vec::with_capacity(outputs.len());
            let mut err_3d = Vec::with_capacity(outputs.len());
            let mut vel_3d = Vec::with_capacity(outputs.len());
            for out in &outputs {
                let enu = ecef_to_enu(out.pos_ecef_m, rp)?;
                err_e.push(enu.east_m);
                err_n.push(enu.north_m);
                err_u.push(enu.up_m);
                err_3d.push(enu.norm_3d());
                vel_3d.push(out.vel_ecef_mps.norm());
            }
            println!("\n[Accuracy Report — Local ENU vs Reference]");
            println!("  RMSE East                 : {:>7.3} m", rmse(&err_e)?);
            println!("  RMSE North                : {:>7.3} m", rmse(&err_n)?);
            println!("  RMSE Up                   : {:>7.3} m", rmse(&err_u)?);
            println!("  RMSE 3D                   : {:>7.3} m", rmse(&err_3d)?);
            println!("  P95 3D                    : {:>7.3} m", percentile(&err_3d, 95.0)?);
            println!(
                "  Max 3D                    : {:>7.3} m",
                err_3d.iter().copied().fold(0.0_f64, f64::max)
            );
            println!("  Velocity RMSE 3D          : {:>7.5} m/s", rmse(&vel_3d)?);
        }
    }

    if let Some(out_path) = cli.out_csv.as_ref() {
        write_phase3_csv(out_path, &outputs)?;
        println!(
            "\n[Export] Wrote {} epochs to {}",
            outputs.len(),
            out_path.display()
        );
    }

    if !outputs.is_empty() {
        let report_dir = if Path::new(RAW_DATA_DIR).is_dir() {
            PathBuf::from(RAW_DATA_DIR)
        } else {
            env::temp_dir()
        };
        let html_path = report_dir.join(format!(
            "report_{}_v3.html",
            cli.station_label.to_ascii_lowercase()
        ));
        write_phase3_html_report(
            &html_path,
            &cli.station_label,
            preset_name,
            &outputs,
            reference,
        )?;
        println!(
            "\n[Report] Saved Phase 3 HTML plot to {}",
            html_path.display()
        );
        if cli.open_report {
            open_in_browser(&html_path);
        }
    }

    println!("==========================================================================");
    Ok(())
}

fn open_in_browser(path: &Path) {
    let target = fs::canonicalize(path).unwrap_or_else(|_| path.to_path_buf());
    let target_str = target.to_string_lossy();
    let clean_path = target_str.strip_prefix(r"\\?\").unwrap_or(&target_str);

    #[cfg(target_os = "windows")]
    let _ = Command::new("cmd")
        .args(["/C", "start", "", clean_path])
        .spawn();

    #[cfg(target_os = "macos")]
    let _ = Command::new("open").arg(clean_path).spawn();

    #[cfg(all(unix, not(target_os = "macos")))]
    let _ = Command::new("xdg-open").arg(clean_path).spawn();
}

fn main() {
    let cli = match parse_args() {
        Ok(args) => args,
        Err(msg) => {
            eprintln!("[main] argument error: {msg}\n");
            print_usage();
            process::exit(1);
        }
    };

    if let Err(err) = run(cli) {
        eprintln!("[main] fatal error: {err}");
        process::exit(1);
    }
}
