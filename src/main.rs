//! CLI entry point for `nordic-gnss` (Phase 1: Bare GPS L1 Single Point Positioning).
//!
//! Usage:
//!   nordic-gnss --station <CODE> [--dir <path>] [--out <csv>] [--mask <deg>] [--ref-xyz <X,Y,Z>]
//!   nordic-gnss <obs.rnx> <nav.rnx> [--out <csv>] [--mask <deg>] [--ref-xyz <X,Y,Z>]

use std::env;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::{self, Command};

use nordic_gnss::constants::DEFAULT_ELEVATION_MASK_DEG;
use nordic_gnss::coords::{ecef_to_enu, ecef_to_geodetic, ReferencePoint};
use nordic_gnss::metrics::{
    compute_dop, compute_validation_report, write_epochs_csv, EpochRecord,
};
use nordic_gnss::report::write_html_report;
use nordic_gnss::rinex::{parse_navigation_file, parse_observation_file};
use nordic_gnss::solver::{solve_epoch, SolverConfig};
use nordic_gnss::types::Vec3;

const RAW_DATA_DIR: &str = "data/raw";
const SAMPLE_DATA_DIR: &str = "data/samples";

struct CliArgs {
    station_label: String,
    obs_path: PathBuf,
    nav_path: PathBuf,
    out_csv: Option<PathBuf>,
    elevation_mask_deg: f64,
    ref_ecef_override: Option<Vec3>,
    open_report: bool,
}

fn print_usage() {
    eprintln!(
        "nordic-gnss — Deterministic GPS L1 Single Point Positioning (SPP) engine\n\n\
         Quick Start (zero arguments needed — runs Oslo by default):\n  \
         cargo run --release              # Oslo, Norway (OSLS)\n  \
         cargo run --release -- ALIC      # Alice Springs, Australia\n  \
         cargo run --release -- CAS1      # Casey Station, Antarctica\n\n\
         Usage:\n  \
         nordic-gnss [CODE] [--dir <path>] [--out <csv>] [--mask <deg>] [--ref-xyz <X,Y,Z>] [--no-open]\n  \
         nordic-gnss <obs.rnx> <nav.rnx> [--out <csv>] [--mask <deg>] [--ref-xyz <X,Y,Z>] [--no-open]\n\n\
         Options:\n  \
         --station <CODE>   Explicit station code (same as passing CODE directly)\n  \
         --dir <path>       Custom directory to search for station files\n  \
         --out <path>       Export per-epoch positions, ENU errors, and DOP to CSV\n  \
         --mask <deg>       Minimum satellite elevation angle above horizon [deg] (default: {DEFAULT_ELEVATION_MASK_DEG})\n  \
         --ref-xyz <X,Y,Z>  Known reference ECEF coordinates [m] (default: APPROX POSITION XYZ from RINEX header)\n  \
         --no-open          Generate HTML 3D report without automatically opening the browser"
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

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--no-open" => {
                open_report = false;
            }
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
            other if other.starts_with("--") => {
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
            // Check local full-day data/raw first, then fall back to bundled data/samples.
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
    })
}

fn run(cli: CliArgs) -> Result<(), Box<dyn std::error::Error>> {
    println!("==========================================================================");
    println!("  nordic-gnss v0.1.0 — Phase 1: Bare GPS L1 Single Point Positioning (SPP)");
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

    let reference = match cli.ref_ecef_override.or(obs_file.approx_position_ecef) {
        Some(ref_ecef) => {
            let rp = ReferencePoint::from_ecef(ref_ecef)?;
            println!("\n[Ground Truth — Known Reference Station Position]");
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
        None => {
            eprintln!(
                "[main] warning: no reference position (--ref-xyz or APPROX POSITION XYZ); ENU accuracy metrics skipped"
            );
            None
        }
    };

    // Cold start from Earth center (0, 0, 0) so the solver proves true global convergence.
    let solver_config = SolverConfig {
        initial_position_ecef: Vec3::zero(),
        elevation_mask_deg: cli.elevation_mask_deg,
    };

    let mut records = Vec::with_capacity(obs_file.epochs.len());
    let mut failed_epochs = 0usize;
    const MAX_LOGGED_ERRORS: usize = 5;

    for (idx, epoch) in obs_file.epochs.iter().enumerate() {
        let solution = match solve_epoch(epoch, &ephemerides, &solver_config) {
            Ok(sol) => sol,
            Err(err) => {
                failed_epochs += 1;
                if failed_epochs <= MAX_LOGGED_ERRORS {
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
        let enu_error = match &reference {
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

    if failed_epochs > MAX_LOGGED_ERRORS {
        eprintln!(
            "[main] ... and {} additional epoch failures suppressed",
            failed_epochs - MAX_LOGGED_ERRORS
        );
    }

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
        write_html_report(
            &html_path,
            &cli.station_label,
            &records,
            reference.as_ref(),
            validation_report.as_ref(),
        )?;
        println!("\n[Map Dashboard] Saved interactive report to {}", html_path.display());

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
    // Strip Windows extended-length prefix `\\?\` so browsers open the local file cleanly.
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
