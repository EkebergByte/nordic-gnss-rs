# nordic-gnss-rs

A deterministic GPS/GNSS positioning engine built from scratch in pure Rust, with zero external crates.

![Rust](assets/badges/rust.svg)
![Dependencies](assets/badges/dependencies.svg)
![Version](assets/badges/version.svg)
![RINEX](assets/badges/rinex.svg)
![Standard](assets/badges/spec.svg)
![Geodesy](assets/badges/ellipsoid.svg)
![UiO](assets/badges/uio.svg)
![Phase](assets/badges/phase.svg)
![Tests](assets/badges/tests.svg)
![License](assets/badges/license.svg)

---

## What This Project Is

`nordic-gnss-rs` is an open-source, deterministic satellite positioning engine written in pure Rust with zero external crates and zero GNSS libraries (no RTKLIB, no `nalgebra`, no external APIs). Every layer, from RINEX 3.04 parsing and Keplerian orbital mechanics to matrix inversion, relativistic physics, and atmospheric modeling, is implemented explicitly so every equation can be inspected, audited, and reproduced.

## What This Project Does

The engine takes raw radio signal measurements (RINEX 3.04 observation and broadcast navigation files) from GPS satellites orbiting 20,200 km above Earth, computes the 3D position and clock bias of each satellite at signal transmission time, and solves for the receiver's location anywhere on Earth starting cold from the center of the planet `(0, 0, 0)` with no initial position guess.

It then compares each epoch against the station's known reference coordinates in the local East-North-Up (ENU) frame, prints accuracy and geometry reports (`RMSE`, `P95`, `PDOP/HDOP/VDOP`) or a step-by-step `--ablation` comparison in the console, and opens an interactive 3D Earth telemetry sheet in your browser.

## Five-Phase Development

The engine is built incrementally in 5 modular phases, moving from bare single-frequency geometry to full physics, dynamic filtering, anti-spoofing resilience, and centimeter-level RTK. Completed phases can be toggled directly from the CLI (`--v1`, `--v2`, `--ablation`), so you can compare bare geometry against full physical modeling on the exact same raw satellite files.

---

## Visual Output

Early version of the HTML dashboard (still rough and minimal):

| True-Scale 3D Orbital Geometry (`OSLS`, Oslo) | Validation Telemetry & Active GPS Constellation |
| :---: | :---: |
| ![3D Orbital Geometry above Oslo](assets/1.png) | ![Oslo ENU Validation Telemetry](assets/2.png) |

---

## Quick Start

The repository includes real 2-hour RINEX 3.04 samples (240 epochs at 30 s intervals from `2026-12-16`, DOY 350) in `data/samples/` for three stations across three continents, along with matching GPS broadcast ephemerides (`BRDC00IGS`):

- `OSLS`: Oslo, Norway (Kartverket / EPN, `59.74°N`)
- `ALIC`: Alice Springs, Australia (IGS, `23.67°S`)
- `CAS1`: Casey Station, Antarctica (IGS, `66.28°S`)

Clone and run Oslo immediately with no arguments (defaults to Phase 2 full physics):

```bash
git clone https://github.com/EkebergByte/nordic-gnss-rs.git
cd nordic-gnss-rs
cargo run --release
```

Compare Phase 1 vs. Phase 2, run the 6-step ablation study, or test another station:

```bash
cargo run --release -- OSLS --v1        # Phase 1: bare GPS L1 SPP
cargo run --release -- OSLS --v2        # Phase 2: full physics WLS (L1/L2)
cargo run --release -- OSLS --ablation  # 6-step Phase 1 -> Phase 2 comparison table
cargo run --release -- ALIC --v2        # Alice Springs, Australia
cargo run --release -- CAS1 --ablation  # Casey Station, Antarctica
```

### CLI Options (`--help`)

Run `cargo run --release -- --help` to view all options:

| Flag | Description |
| :--- | :--- |
| `[CODE]` or `--station <CODE>` | Auto-discovers station observation & `BRDC` navigation files. Checks `data/raw/` first (for your own 24h files), then falls back to `data/samples/`. Defaults to `OSLS`. |
| `--v1` / `--v2` | Select engine phase: `--v1` (Phase 1 bare GPS L1 SPP) or `--v2` (Phase 2 full physics WLS, default). |
| `--ablation` | Run all 6 cumulative configurations from Phase 1 to Phase 2 and print the accuracy breakdown table. |
| `--dir <path>` | Override the search directory for station files. |
| `--out <path>` | Export all solved epochs (WGS84 lat/lon/height, ENU errors, DOP, clock bias) to CSV. |
| `--mask <deg>` | Minimum satellite elevation mask above the local horizon in degrees (default: `10.0`). |
| `--ref-xyz <X,Y,Z>` | Override ground-truth ECEF coordinates [m] (defaults to `APPROX POSITION XYZ` from the RINEX header). |
| `--no-open` | Generate the interactive 3D HTML report without auto-opening the browser. |

---

## How to Download or Create Test Data

Full instructions for downloading public 24-hour RINEX station files and GPS broadcast ephemerides (same day) or recording your own outdoor walk with Google GNSSLogger on Android are in [docs/how-to-get-test-data.md](docs/how-to-get-test-data.md).

---

## Mathematics

Mathematical derivations, spaces, theorems, and equations are split into separate documents:

- [Math: Phase 1](docs/math-phase-1.md) — bare GPS L1 SPP (Kepler orbits, Newton-Raphson, Gauss-Newton LS, Jacobian matrix, Hilbert space projection, WGS84/ENU, DOP)
- [Math: Phase 2](docs/math-phase-2.md) — physics & error budget (Sagnac `SO(3)` rotation, relativity, Saastamoinen troposphere, `L1`/`L2` Ionosphere-Free, Weighted Least Squares)

---

## Roadmap

- ✅ Phase 1 (Bare GPS L1 SPP): RINEX 3.04 parser, Kepler orbits, Gauss-Newton LS in ECEF, WGS84/ENU, DOP, validation across Norway/Australia/Antarctica, 3D telemetry viewer.
- ✅ Phase 2 (Physics & Error Budget): Sagnac Earth rotation, Einstein relativistic clock correction, Saastamoinen troposphere, dual-frequency Ionosphere-Free (L1/L2), elevation WLS weighting, and 6-step `--ablation` CLI.
- ⬜ Phase 3 (Dynamics & Smartphone Data): Extended Kalman Filter (EKF) with Doppler velocity, Differential GNSS (DGNSS) from `OSLS`, and raw Google GNSSLogger walks in Oslo.
- ⬜ Phase 4 (Resilience & Security): Huber M-estimator / RANSAC for urban multipath + RAIM ($\chi^2$ residual & Doppler consistency checks) for jamming/spoofing detection.
- ⬜ Phase 5 (RTK): Carrier-phase RTK (centimeter-level accuracy), Multi-GNSS (Galileo + Arctic), and live NTRIP/RTCM 3.2 streaming.

---

## Running Tests

```bash
cargo test
```

## License

MIT
