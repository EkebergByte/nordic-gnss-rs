# nordic-gnss-rs

A deterministic GPS/GNSS positioning engine in Rust.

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

`nordic-gnss-rs` calculates a receiver's position anywhere on Earth directly from raw GPS satellite data, without using any existing GPS or math libraries. It computes where each satellite was in orbit, accounts for Earth's rotation, relativity, and the atmosphere, then checks its answer against the station's real location.

Interactive HTML report generated from 24-hour `OSLS` validation:

| ENU Error & Summary (`OSLS`) | Skyplot & Satellites (`OSLS`) |
| :---: | :---: |
| ![OSLS ENU Error and Summary](assets/dashboard_enu.png) | ![OSLS Skyplot and Satellites](assets/dashboard_skyplot.png) |

## Results

Static 24-hour validation on `OSLS` in Oslo, 2880/2880 epochs, 10° elevation mask, broadcast GPS ephemerides:

![OSLS 24h validation results](assets/results_osls.svg?v=2)

## Quick start

Two-hour samples for `OSLS`, `ALIC`, and `CAS1` are included in `data/samples/`. One command runs all three phases and opens the interactive report where you can switch between `V1`, `V2`, and `V3` directly in the browser:

```bash
git clone https://github.com/EkebergByte/nordic-gnss-rs.git
cd nordic-gnss-rs
cargo run --release
```

```bash
cargo run --release -- ALIC
cargo run --release -- CAS1
cargo run --release -- OSLS --ablation
```

| Flag | Description |
| :--- | :--- |
| `[CODE]` or `--station <CODE>` | Auto-discovers station and `BRDC` files (`data/raw/` first, then `data/samples/`). Defaults to `OSLS`. |
| `--v1` / `--v2` / `--v3` | Selects the initial mode shown in the terminal and HTML report. |
| `--static` / `--dynamic` | Explicit EKF preset for `V3`. Defaults to `static` when a reference position is available. |
| `--ablation` | Run all 6 cumulative stages from Phase 1 to Phase 2. |
| `--dir <path>` | Override the search directory for station files. |
| `--out <path>` | Export per-epoch results to CSV. |
| `--mask <deg>` | Minimum elevation mask in degrees (default: `10.0`). |
| `--ref-xyz <X,Y,Z>` | Override reference ECEF coordinates [m]. |
| `--no-open` | Skip opening the HTML report in the browser. |

## Documentation

- [How to Download or Create Test Data](docs/how-to-get-test-data.md)
- [Testing Architecture](docs/testing.md)
- [Math: Phase 1](docs/math-phase-1.md)
- [Math: Phase 2](docs/math-phase-2.md)
- [Math: Phase 3](docs/math-phase-3.md)

## Phases

- ✅ Phase 1: bare GPS L1 SPP, RINEX parser, Kepler orbits, Gauss-Newton LS, WGS84/ENU, DOP, HTML viewer.
- ✅ Phase 2: Sagnac rotation, relativity, Saastamoinen troposphere, `L1`/`L2` Ionosphere-Free, elevation WLS, `--ablation`.
- ✅ Phase 3: analytical satellite velocity, Doppler WLS, 8-state EKF with Joseph covariance update, Klobuchar L1, `--v3` CLI and HTML plot, Oslo walk baseline.
- ⬜ Phase 4: Huber / RANSAC multipath rejection and RAIM / spoofing detection.
- ⬜ Phase 5: Carrier-phase RTK, Galileo, live NTRIP / RTCM 3.2.
