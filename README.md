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

`nordic-gnss-rs` takes raw RINEX observation and broadcast orbit files, computes GPS satellite positions and clock biases at transmission time, and solves for receiver coordinates starting cold from `(0, 0, 0)`. It compares each epoch against known station coordinates in local ENU, prints accuracy and DOP summaries (or a 6-step `--ablation` comparison across `--v1` and `--v2`), and opens an HTML report.

Early version of the HTML dashboard:

| 3D Orbital Geometry (`OSLS`) | ENU Error & Active Satellites |
| :---: | :---: |
| ![3D Orbital Geometry above Oslo](assets/1.png) | ![Oslo ENU Validation Telemetry](assets/2.png) |

## Quick Start

Two-hour samples for `OSLS` (Oslo), `ALIC` (Alice Springs), and `CAS1` (Casey Station) are included in `data/samples/`. Run Oslo with defaults:

```bash
git clone https://github.com/EkebergByte/nordic-gnss-rs.git
cd nordic-gnss-rs
cargo run --release
```

```bash
cargo run --release -- OSLS --v1        # Phase 1: bare GPS L1 SPP
cargo run --release -- OSLS --v2        # Phase 2: full physics WLS (L1/L2)
cargo run --release -- OSLS --ablation  # 6-step Phase 1 -> Phase 2 table
cargo run --release -- ALIC --v2        # Alice Springs, Australia
cargo run --release -- CAS1 --ablation  # Casey Station, Antarctica
```

| Flag | Description |
| :--- | :--- |
| `[CODE]` or `--station <CODE>` | Auto-discovers station and `BRDC` files (`data/raw/` first, then `data/samples/`). Defaults to `OSLS`. |
| `--v1` / `--v2` | `--v1` bare GPS L1 SPP, `--v2` full physics WLS (default). |
| `--ablation` | Run all 6 cumulative stages from Phase 1 to Phase 2. |
| `--dir <path>` | Override the search directory for station files. |
| `--out <path>` | Export per-epoch results to CSV. |
| `--mask <deg>` | Minimum elevation mask in degrees (default: `10.0`). |
| `--ref-xyz <X,Y,Z>` | Override reference ECEF coordinates [m]. |
| `--no-open` | Skip opening the HTML report in the browser. |

## Docs

- [How to Download or Create Test Data](docs/how-to-get-test-data.md)
- [Math: Phase 1](docs/math-phase-1.md)
- [Math: Phase 2](docs/math-phase-2.md)

## Roadmap

- ✅ Phase 1: bare GPS L1 SPP, RINEX parser, Kepler orbits, Gauss-Newton LS, WGS84/ENU, DOP, HTML viewer.
- ✅ Phase 2: Sagnac rotation, relativity, Saastamoinen troposphere, `L1`/`L2` Ionosphere-Free, elevation WLS, `--ablation`.
- ⬜ Phase 3: EKF with Doppler velocity, DGNSS from `OSLS`, Google GNSSLogger walks in Oslo.
- ⬜ Phase 4: Huber / RANSAC multipath rejection and RAIM / spoofing detection.
- ⬜ Phase 5: Carrier-phase RTK, Galileo, live NTRIP / RTCM 3.2.
