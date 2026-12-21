# nordic-gnss-rs

**A deterministic GPS/GNSS positioning engine built from scratch in pure Rust (`std` only, zero external crates).**

![Rust](https://img.shields.io/badge/Rust-std%20only-000000?style=flat-square&logo=rust&logoColor=white)
![Dependencies](https://img.shields.io/badge/Dependencies-0%20crates-10b981?style=flat-square)
![RINEX](https://img.shields.io/badge/RINEX-3.04-ff6b2b?style=flat-square)
![Standard](https://img.shields.io/badge/Spec-IS--GPS--200-2563eb?style=flat-square)
![Geodesy](https://img.shields.io/badge/Ellipsoid-WGS84-0f766e?style=flat-square)
![UiO](https://img.shields.io/badge/University%20of%20Oslo-UiO-b91c1c?style=flat-square)
![Phase](https://img.shields.io/badge/Phase-1%20%2F%205%20(SPP)-ff6b2b?style=flat-square)
![Stations](https://img.shields.io/badge/Validated-OSLS%20%7C%20ALIC%20%7C%20CAS1-374151?style=flat-square)
![Tests](https://img.shields.io/badge/Stress%20Tests-13%20passing-10b981?style=flat-square)
![License](https://img.shields.io/badge/License-MIT-525252?style=flat-square)

`nordic-gnss-rs` computes receiver positions directly from raw **RINEX 3.04** satellite observations and broadcast ephemerides without relying on RTKLIB, linear algebra crates, or black-box APIs. Every equation — from Keplerian orbital mechanics and nonlinear Gauss-Newton least squares to ellipsoidal geodesy and covariance propagation — is implemented explicitly, deterministically, and validated against millimeter-accurate permanent geodetic stations (Kartverket / EPN / IGS).

---

## Visual Output (Interactive 3D Telemetry Report)

Running the CLI automatically generates and opens a standalone dark-mode HTML telemetry report featuring a true-scale 3D Three.js Earth (approx. 20,200 km GPS orbital shell), ENU position error series, and active satellite table *(click either image to view full resolution)*:

| True-Scale 3D Orbital Geometry (`OSLS`, Oslo) | Validation Telemetry & Active GPS Constellation |
| :---: | :---: |
| ![3D Orbital Geometry above Oslo](assets/1.png) | ![Oslo ENU Validation Telemetry](assets/2.png) |

---

## Quick Start (One Command, Zero Setup)

The repository includes **real 2-hour RINEX 3.04 samples** (240 epochs at 30 s intervals from `2026-12-16`, DOY 350) in `data/samples/` for three stations across three continents, plus matching GPS broadcast ephemerides (`BRDC00IGS`):

- **`OSLS`** — Oslo, Norway (Kartverket / EPN, `59.74°N`)
- **`ALIC`** — Alice Springs, Australia (IGS, `23.67°S`)
- **`CAS1`** — Casey Station, Antarctica (IGS, `66.28°S`)

Clone and run Oslo immediately with **zero arguments**:

```bash
git clone https://github.com/EkebergByte/nordic-gnss-rs.git
cd nordic-gnss-rs
cargo run --release
```

Or pick another bundled station by passing its 4-letter code:

```bash
cargo run --release -- ALIC
cargo run --release -- CAS1
```

Each run starts **cold from the center of the Earth `(0, 0, 0)`** with zero prior position hints, prints the accuracy and geometry report to the console, and opens the interactive 3D telemetry sheet in your browser.

### Advanced Options (`--help`)

Run `cargo run --release -- --help` to see all options:

| Flag | Description |
| :--- | :--- |
| `[CODE]` or `--station <CODE>` | Auto-discovers station observation & `BRDC` navigation files. Checks `data/raw/` first (for your own 24h files), then falls back to `data/samples/`. Defaults to `OSLS`. |
| `--dir <path>` | Override the search directory. |
| `--out <path>` | Export all solved epochs (WGS84 lat/lon/height, ENU errors, DOP, clock bias) to CSV. |
| `--mask <deg>` | Minimum satellite elevation mask above the local horizon in degrees (default: `10.0`). |
| `--ref-xyz <X,Y,Z>` | Override ground-truth ECEF coordinates [m] (defaults to `APPROX POSITION XYZ` from the RINEX header). |
| `--no-open` | Generate the interactive 3D HTML report without opening the browser. |

### Downloading Full 24h Data for Any Station Worldwide

No account or API key is required. All files are publicly available via HTTPS from the **BKG GNSS Data Center**:

| Data Type | Archive URL (browse `YYYY/DDD/`, e.g. `2026/350/`) | Example Filename |
| :--- | :--- | :--- |
| **European Stations (EPN)** — Oslo (`OSLS`), Tromsø (`TROM`), Warsaw (`JOZ2`), etc. | https://igs.bkg.bund.de/root_ftp/EUREF/obs/ | `OSLS00NOR_R_20263500000_01D_30S_MO.crx.gz` |
| **Global Stations (IGS)** — Australia (`ALIC`), Antarctica (`CAS1`), Svalbard (`NYA2`), etc. | https://igs.bkg.bund.de/root_ftp/IGS/obs/ | `ALIC00AUS_R_20263500000_01D_30S_MO.crx.gz` |
| **Global GPS Broadcast Orbits (`BRDC`)** — *one file works for all stations on Earth for that day* | https://igs.bkg.bund.de/root_ftp/IGS/BRDC/ | `BRDC00IGS_R_20263500000_01D_MN.rnx.gz` |

**Step-by-step setup:**
1. Pick any year and day-of-year folder (`YYYY/DDD/`, e.g. `2026/350/`) and download **two files from the same day** into `data/raw/` (gitignored):
   - One station observation file (`*_01D_30S_MO.crx.gz`),
   - One global broadcast navigation file (`BRDC00IGS_R_*_01D_MN.rnx.gz`).
2. Decompress both files to plain `.rnx` (`.crx.gz` uses gzip + Hatanaka Compact RINEX; Python's `hatanaka` package unpacks both `.crx.gz` and `.rnx.gz` in one step):
   ```bash
   pip install hatanaka
   python -c "import glob, hatanaka; [hatanaka.decompress_on_disk(f, delete=True) for f in glob.glob('data/raw/*.gz')]"
   ```
   *(Alternatively, use `gzip -d` followed by `crx2rnx` from RNXCMP.)*
3. Run the engine with the 4-letter station code (it automatically picks up the files from `data/raw/`):
   ```bash
   cargo run --release -- TROM
   ```
   Or pass explicit paths directly:
   ```bash
   cargo run --release -- path/to/station.rnx path/to/brdc.rnx --out results.csv
   ```

---

## Phase 1 Blind Validation Results (Full 24h, 2,880 Epochs / Station)

Tested blind on full 24-hour RINEX 3.04 files (`2026-12-16`, cold start from `(0, 0, 0)`, 10° elevation mask, bare GPS L1 code pseudoranges `C1C`):

| Station | Latitude | Epochs Solved | RMSE East | RMSE North | RMSE Up | RMSE 3D | P95 Horiz. | Mean PDOP / HDOP / VDOP |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`ALIC`** (Australia) | `-23.67°` | `2880 / 2880` | `28.77 m` | `4.14 m` | `22.13 m` | `36.53 m` | `33.34 m` | `1.89 / 0.91 / 1.64` |
| **`OSLS`** (Oslo, Norway) | `+59.74°` | `2880 / 2880` | `18.44 m` | `6.01 m` | `17.49 m` | `26.12 m` | `25.04 m` | `1.80 / 0.94 / 1.53` |
| **`CAS1`** (Antarctica) | `-66.28°` | `2880 / 2880` | `14.37 m` | `3.88 m` | `16.47 m` | `22.20 m` | `19.26 m` | `1.95 / 0.90 / 1.73` |

### Why is the Phase 1 error 22–36 m?
Phase 1 intentionally omits atmospheric and relativistic corrections to establish a clean mathematical baseline for the Phase 2 ablation study. You can directly observe physical reality in the table above:
- **Earth's rotation (Sagnac effect):** During the $\Delta t \approx 70\ \mathrm{ms}$ signal travel time from orbit, Earth rotates eastward at $v_{\mathrm{East}}(\varphi) = \Omega_e R_E \cos\varphi \approx 465 \cos\varphi\ \mathrm{m/s}$. That produces a purely eastward displacement of approx. 30 m in Australia, 16 m in Oslo, and 13 m in Antarctica — matching our measured `RMSE East` while `RMSE North` stays at `4–6 m`.
- **Ionosphere & Troposphere + Geometry:** Unmodeled atmospheric signal delay pushes altitude estimates upward, amplified by `VDOP` being roughly $2\times$ `HDOP` (satellites only exist above the horizon, never beneath the Earth).

---

## Mathematical Formulation

### 1. Satellite Orbits (IS-GPS-200 & Kepler's Equation)
For each observation at receiver time $t_{rx}$ with pseudorange $P$, signal transmission time is recovered via two-pass clock refinement:

```math
t_{tx} = t_{rx} - \frac{P}{c} - \delta t^s, \qquad \delta t^s(t) = a_{f0} + a_{f1}(t - t_{oc}) + a_{f2}(t - t_{oc})^2
```

Using elapsed ephemeris time $t_k = t_{tx} - t_{oe}$ and corrected mean motion $n = \sqrt{\mu_{\mathrm{GPS}} / A^3} + \Delta n$, the transcendental Kepler equation is solved for eccentric anomaly $E_k$ via **Newton-Raphson**:

```math
E^{(j+1)} = E^{(j)} - \frac{E^{(j)} - e\sin E^{(j)} - M_k}{1 - e\cos E^{(j)}}, \qquad M_k = M_0 + n t_k
```

True anomaly $\nu_k$ is combined with second-harmonic perturbations $(\delta u_k, \delta r_k, \delta i_k)$ and rotated into ECEF:

```math
\nu_k = \mathrm{atan2}\left(\sqrt{1 - e^2}\sin E_k,\; \cos E_k - e\right), \qquad \Omega_k = \Omega_0 + (\dot{\Omega} - \dot{\Omega}_e) t_k - \dot{\Omega}_e t_{oe}
```

### 2. Nonlinear Gauss-Newton Least Squares in ECEF
For $m \ge 4$ satellites, we estimate $\mathbf{x} = [x_r, y_r, z_r, c\,\delta t_r]^T \in \mathbb{R}^4$ by linearizing the pseudorange model $\tilde{P}_i = \rho_i(\mathbf{r}) + b + \varepsilon_i$ (where $\tilde{P}_i = P_i + c\,\delta t^s_i$) around the current iterate $\mathbf{x}^{(k)}$:

```math
H = \begin{bmatrix}
-\frac{X_{s,1} - x_r}{\rho_1} & -\frac{Y_{s,1} - y_r}{\rho_1} & -\frac{Z_{s,1} - z_r}{\rho_1} & 1 \\
\vdots & \vdots & \vdots & \vdots \\
-\frac{X_{s,m} - x_r}{\rho_m} & -\frac{Y_{s,m} - y_r}{\rho_m} & -\frac{Z_{s,m} - z_r}{\rho_m} & 1
\end{bmatrix} \in \mathbb{R}^{m \times 4}
```

When $H : \mathbb{R}^4 \to \mathbb{R}^m$ is injective ($\mathrm{rank}(H) = 4$), the orthogonal projection of the prefit residual vector $\Delta\mathbf{y}$ onto $\mathrm{im}(H)$ yields the normal equations:

```math
(H^T H)\,\Delta\mathbf{x} = H^T \Delta\mathbf{y}, \qquad \mathbf{x}^{(k+1)} = \mathbf{x}^{(k)} + \Delta\mathbf{x}
```

solved via custom $4 \times 4$ Gauss-Jordan elimination with partial pivoting until $\lVert \Delta\mathbf{x} \rVert_2 < 10^{-4}\ \mathrm{m}$, satisfying $H^T \mathbf{r}_{\mathrm{post}} = \mathbf{0}$ at convergence.

### 3. Ellipsoidal Geodesy & Covariance Propagation (DOP)
ECEF positions are converted to WGS84 $(\varphi, \lambda, h)$ using the pole-safe fixed-point iteration:

```math
\varphi_{k+1} = \mathrm{atan2}\left(Z + e^2 N_k \sin\varphi_k,\; p\right), \qquad N_k = \frac{a}{\sqrt{1 - e^2 \sin^2\varphi_k}}
```

and rotated into the local East-North-Up tangent plane via the orthogonal matrix $R_{\mathrm{ENU}} \in SO(3)$:

```math
Q_{\mathrm{ENU}} = R_{\mathrm{ENU}}\, Q_{xyz}\, R_{\mathrm{ENU}}^T, \qquad Q_{\mathrm{ECEF}} = (H^T H)^{-1}
```

```math
\mathrm{HDOP} = \sqrt{q_{EE} + q_{NN}}, \quad \mathrm{VDOP} = \sqrt{q_{UU}}, \quad \mathrm{PDOP} = \sqrt{q_{EE} + q_{NN} + q_{UU}}, \quad \mathrm{GDOP} = \sqrt{\mathrm{PDOP}^2 + q_{tt}}
```

---

## Roadmap

| Phase | Status | Scope |
| :--- | :---: | :--- |
| **Phase 1 — Bare GPS L1 SPP** | ![Done](https://img.shields.io/badge/DONE-10b981?style=flat-square) | RINEX 3.04 parser, Kepler orbits, Gauss-Newton LS in ECEF, WGS84/ENU, DOP, blind validation across Norway/Australia/Antarctica, 3D telemetry viewer. |
| **Phase 2 — Physics & Error Budget** | ![Next](https://img.shields.io/badge/NEXT-ff6b2b?style=flat-square) | Sagnac Earth rotation, Einstein relativistic clock correction, Saastamoinen troposphere, dual-frequency Ionosphere-Free (L1/L2), elevation weighting, ablation study table. |
| **Phase 3 — Dynamics & Smartphone** | ![Planned](https://img.shields.io/badge/PLANNED-525252?style=flat-square) | Extended Kalman Filter (EKF) with Doppler velocity, Differential GNSS (DGNSS) from `OSLS`, raw Google GNSSLogger walks in Oslo. |
| **Phase 4 — Resilience & Security** | ![Planned](https://img.shields.io/badge/PLANNED-525252?style=flat-square) | Huber M-estimator / RANSAC for urban multipath + RAIM ($\chi^2$ residual & Doppler consistency checks) for jamming/spoofing detection. |
| **Phase 5 — Advanced** | ![Planned](https://img.shields.io/badge/PLANNED-525252?style=flat-square) | Carrier-phase RTK (centimeter-level accuracy), Multi-GNSS (Galileo + Arctic), or live NTRIP/RTCM 3.2 streaming. |

---

## Running Tests

```bash
cargo test
```

## License

MIT
