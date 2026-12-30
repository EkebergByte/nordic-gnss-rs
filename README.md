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

Early version of the HTML dashboard:

| 3D Orbital Geometry (`OSLS`) | ENU Error & Active Satellites |
| :---: | :---: |
| ![3D Orbital Geometry above Oslo](assets/1.png) | ![Oslo ENU Validation Telemetry](assets/2.png) |

## Results

Static 24-hour validation on `OSLS` in Oslo, 2880/2880 epochs, 10° elevation mask, broadcast GPS ephemerides:

| Mode | Horizontal RMSE | 3D RMSE | P95 3D | Max 3D | Velocity 3D RMSE |
| :--- | ---: | ---: | ---: | ---: | ---: |
| `--v1` bare L1 SPP | 19.115 m | 22.757 m | 28.006 m | 37.143 m | — |
| `--v2` physics WLS `L1/L2` | 1.420 m | 2.625 m | 4.598 m | 7.022 m | — |
| `--v3` EKF + Doppler + Klobuchar | 0.977 m | 1.816 m | 3.720 m | 6.173 m | 0.00082 m/s |

## Quick start

Two-hour samples for `OSLS` (Oslo), `ALIC` (Alice Springs), and `CAS1` (Casey Station) are included in `data/samples/`. Run Oslo with defaults:

```bash
git clone https://github.com/EkebergByte/nordic-gnss-rs.git
cd nordic-gnss-rs
cargo run --release
```

```bash
cargo run --release -- OSLS --v1        # Phase 1: bare GPS L1 SPP
cargo run --release -- OSLS --v2        # Phase 2: full physics WLS (L1/L2)
cargo run --release -- OSLS --v3        # Phase 3: 8-state EKF + Doppler + Klobuchar L1
cargo run --release -- OSLS --ablation  # 6-step Phase 1 -> Phase 2 table
cargo run --release -- ALIC --v2        # Alice Springs, Australia
cargo run --release -- CAS1 --ablation  # Casey Station, Antarctica
```

| Flag | Description |
| :--- | :--- |
| `[CODE]` or `--station <CODE>` | Auto-discovers station and `BRDC` files (`data/raw/` first, then `data/samples/`). Defaults to `OSLS`. |
| `--v1` / `--v2` / `--v3` | `--v1` bare GPS L1 SPP, `--v2` full physics WLS, `--v3` 8-state EKF with Doppler and Klobuchar L1. |
| `--static` / `--dynamic` | Explicit `--v3` EKF preset. Defaults to `static` when a reference position is available. |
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
