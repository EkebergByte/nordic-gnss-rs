# nordic-gnss-rs

A deterministic GPS/GNSS positioning engine built from scratch in pure Rust, with zero external crates.

![Rust](https://img.shields.io/badge/Rust-pure%20std-000000?style=flat-square&logo=rust&logoColor=white)
![Dependencies](https://img.shields.io/badge/Dependencies-0%20crates-10b981?style=flat-square)
![Version](https://img.shields.io/badge/Version-0.2.0-ff6b2b?style=flat-square)
![RINEX](https://img.shields.io/badge/RINEX-3.04-ff6b2b?style=flat-square)
![Standard](https://img.shields.io/badge/Spec-IS--GPS--200-2563eb?style=flat-square)
![Geodesy](https://img.shields.io/badge/Ellipsoid-WGS84-0f766e?style=flat-square)
![UiO](https://img.shields.io/badge/University%20of%20Oslo-UiO-b91c1c?style=flat-square)
![Phase](https://img.shields.io/badge/Phase-2%20%2F%205%20(Physics%20WLS)-10b981?style=flat-square)
![Tests](https://img.shields.io/badge/Stress%20Tests-19%20passing-10b981?style=flat-square)
![License](https://img.shields.io/badge/License-MIT-525252?style=flat-square)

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

Running the CLI generates and opens a standalone dark-mode HTML telemetry report with a true-scale 3D Three.js Earth (approx. 20,200 km GPS orbital shell), ENU error series, and active satellite table. Click either image to view full resolution:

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

## How to Download Data

No account or API key is required. Full 24-hour RINEX 3.04 files for hundreds of permanent stations worldwide are publicly available via HTTPS from the BKG GNSS Data Center:

| Data Type | Archive URL (browse `YYYY/DDD/`, e.g. `2026/350/`) | Example Filename |
| :--- | :--- | :--- |
| European Stations (EPN): Oslo (`OSLS`), Tromsø (`TROM`), Warsaw (`JOZ2`), etc. | https://igs.bkg.bund.de/root_ftp/EUREF/obs/ | `OSLS00NOR_R_20263500000_01D_30S_MO.crx.gz` |
| Global Stations (IGS): Australia (`ALIC`), Antarctica (`CAS1`, `MCM4`), Svalbard (`NYA2`), etc. | https://igs.bkg.bund.de/root_ftp/IGS/obs/ | `MCM400ATA_R_20263500000_01D_30S_MO.crx.gz` |
| Global GPS Broadcast Orbits (`BRDC`): one file works for every station on Earth for that day | https://igs.bkg.bund.de/root_ftp/IGS/BRDC/ | `BRDC00IGS_R_20263500000_01D_MN.rnx.gz` |

Setup in 3 steps:
1. Pick any `YYYY/DDD/` folder and download two files from the same day into `data/raw/` (gitignored): one station observation file (`*_01D_30S_MO.crx.gz`) and one global broadcast navigation file (`BRDC00IGS_R_*_01D_MN.rnx.gz`).
2. Decompress both files to plain `.rnx` (`.crx.gz` uses gzip + Hatanaka Compact RINEX; Python's `hatanaka` package unpacks both `.crx.gz` and `.rnx.gz` in one command):
   ```bash
   pip install hatanaka
   python -c "import glob, hatanaka; [hatanaka.decompress_on_disk(f, delete=True) for f in glob.glob('data/raw/*.gz')]"
   ```
   Alternatively, use `gzip -d` followed by `crx2rnx` from RNXCMP.
3. Run the engine with the 4-letter station code, or pass file paths directly:
   ```bash
   cargo run --release -- MCM4 --ablation
   cargo run --release -- path/to/station.rnx path/to/brdc.rnx --v2 --out results.csv
   ```

---

## Phase 1 Mathematics: Bare GPS L1 SPP

Phase 1 is the bare baseline solver: it computes single-epoch receiver positions from raw GPS L1 pseudoranges using pure geometry and broadcast orbital mechanics. Because this stage intentionally omits Earth rotation during signal flight, relativistic clock effects, tropospheric refraction, and ionospheric delay, positioning errors typically remain in the 20 to 35 meter range.

### 1. Satellite Orbits & Clock (IS-GPS-200 & Newton-Raphson)
Because GPS satellites move at approx. `3.9 km/s`, signal transmission time $t_{tx}$ is recovered by subtracting light travel time and the 2nd-order Taylor polynomial satellite clock model:

```math
t_{tx} = t_{rx} - \frac{P}{c} - \delta t^s, \qquad \delta t^s(t) = a_{f0} + a_{f1}(t - t_{oc}) + a_{f2}(t - t_{oc})^2
```

From elapsed ephemeris time $t_k = t_{tx} - t_{oe}$ and corrected mean motion $n = \sqrt{\mu_{\mathrm{GPS}} / A^3} + \Delta n$, the transcendental Kepler equation is solved for eccentric anomaly $E_k$ via quadratically convergent Newton-Raphson iteration:

```math
E^{(j+1)} = E^{(j)} - \frac{E^{(j)} - e\sin E^{(j)} - M_k}{1 - e\cos E^{(j)}}, \qquad M_k = M_0 + n t_k
```

True anomaly $\nu_k$ is combined with second-harmonic gravitational perturbations $(\delta u_k, \delta r_k, \delta i_k)$ and rotated into Earth-Centered Earth-Fixed (ECEF) coordinates:

```math
\nu_k = \mathrm{atan2}\left(\sqrt{1 - e^2}\sin E_k,\; \cos E_k - e\right), \qquad \Omega_k = \Omega_0 + (\dot{\Omega} - \dot{\Omega}_e) t_k - \dot{\Omega}_e t_{oe}
```

### 2. Nonlinear Gauss-Newton Least Squares in ECEF
For $m \ge 4$ satellites, we estimate $\mathbf{x} = [x_r, y_r, z_r, c\,\delta t_r]^T \in \mathbb{R}^4$ by linearizing the pseudorange equations $\tilde{P}_i = \rho_i(\mathbf{r}) + b + \varepsilon_i$ (where $\tilde{P}_i = P_i + c\,\delta t^s_i$) around the current iterate via a 1st-order Taylor expansion (Jacobian design matrix $H$):

```math
H = \begin{bmatrix}
-\frac{X_{s,1} - x_r}{\rho_1} & -\frac{Y_{s,1} - y_r}{\rho_1} & -\frac{Z_{s,1} - z_r}{\rho_1} & 1 \\
\vdots & \vdots & \vdots & \vdots \\
-\frac{X_{s,m} - x_r}{\rho_m} & -\frac{Y_{s,m} - y_r}{\rho_m} & -\frac{Z_{s,m} - z_r}{\rho_m} & 1
\end{bmatrix} \in \mathbb{R}^{m \times 4}
```

Viewing $H : \mathbb{R}^4 \to \mathbb{R}^m$ as a linear map between finite-dimensional Hilbert spaces, a unique least-squares update exists when $H$ is injective ($\mathrm{rank}(H) = 4$). The orthogonal projection of the residual vector $\Delta\mathbf{y}$ onto $\mathrm{im}(H)$ yields the normal equations:

```math
(H^T H)\,\Delta\mathbf{x} = H^T \Delta\mathbf{y}, \qquad \mathbf{x}^{(k+1)} = \mathbf{x}^{(k)} + \Delta\mathbf{x}
```

solved via custom $4 \times 4$ Gauss-Jordan elimination with partial pivoting until $\lVert \Delta\mathbf{x} \rVert_2 < 10^{-4}\ \mathrm{m}$ (satisfying $H^T \mathbf{r}_{\mathrm{post}} = \mathbf{0}$ at convergence).

### 3. WGS84 Geodesy, ENU Tangent Plane & DOP
ECEF coordinates are converted to WGS84 $(\varphi, \lambda, h)$ via pole-safe fixed-point iteration and rotated into the local East-North-Up (ENU) tangent plane by an orthogonal matrix $R_{\mathrm{ENU}} \in SO(3)$:

```math
\varphi_{k+1} = \mathrm{atan2}\left(Z + e^2 N_k \sin\varphi_k,\; p\right), \qquad N_k = \frac{a}{\sqrt{1 - e^2 \sin^2\varphi_k}}
```

Propagating the geometric cofactor matrix $Q_{\mathrm{ECEF}} = (H^T H)^{-1}$ into ENU yields the dimensionless Dilution of Precision (DOP) multipliers:

```math
Q_{\mathrm{ENU}} = R_{\mathrm{ENU}}\, Q_{xyz}\, R_{\mathrm{ENU}}^T
```

```math
\mathrm{HDOP} = \sqrt{q_{EE} + q_{NN}}, \quad \mathrm{VDOP} = \sqrt{q_{UU}}, \quad \mathrm{PDOP} = \sqrt{q_{EE} + q_{NN} + q_{UU}}, \quad \mathrm{GDOP} = \sqrt{\mathrm{PDOP}^2 + q_{tt}}
```

---

## Phase 2 Mathematics: Physics & Error Budget (WLS)

Phase 2 adds five physical and statistical models on top of the Phase 1 solver, eliminating systematic errors from Earth rotation, relativity, and the atmosphere. With these corrections active, horizontal positioning error typically drops below 1.5 meters (with 3D RMSE around 2 to 3 meters across stations worldwide).

Constellation scope: the engine currently focuses exclusively on GPS signals. When reading mixed multi-GNSS RINEX files, Russian (GLONASS) and Chinese (BeiDou) satellite records are intentionally skipped rather than used in the position solution. Support for European Galileo is planned for a later phase to form a trusted GPS + Galileo configuration suited for European and US applications.

### 1. Sagnac Effect (Earth Rotation During Signal Flight)
During the $\tau = \rho / c \approx 70\ \mathrm{ms}$ signal flight time, the ECEF frame rotates eastward around the $Z$-axis by $\theta = \dot{\Omega}_e\,\tau$. Satellite coordinates are rotated from transmission-time ECEF to reception-time ECEF via an orthogonal rotation $R_z(\theta) \in SO(3)$:

```math
\begin{bmatrix} X_s^{\mathrm{corr}} \\ Y_s^{\mathrm{corr}} \\ Z_s^{\mathrm{corr}} \end{bmatrix}
=
\begin{bmatrix}
\cos\theta & \sin\theta & 0 \\
-\sin\theta & \cos\theta & 0 \\
0 & 0 & 1
\end{bmatrix}
\begin{bmatrix} X_s \\ Y_s \\ Z_s \end{bmatrix},
\qquad \theta = \dot{\Omega}_e \frac{\rho}{c}
```

### 2. Einstein Relativistic Eccentricity Correction
Because GPS orbits are slightly elliptical ($e \approx 0.01$), gravitational potential and orbital speed vary periodically along each orbit, inducing a periodic clock shift (IS-GPS-200) added directly to $\delta t^s$:

```math
\Delta t_{\mathrm{rel}} = F\, e \sqrt{A} \sin E_k, \qquad F = -\frac{2\sqrt{\mu_{\mathrm{GPS}}}}{c^2} = -4.442807633 \times 10^{-10}\ \mathrm{s/\sqrt{m}}
```

### 3. Saastamoinen Tropospheric Delay & Black-Eisner Mapping
Neutral atmosphere delay is modeled by integrating refractivity under hydrostatic equilibrium (dry air + polar water vapor dipole) with International Standard Atmosphere (ISA) pressure $p(h)$, temperature $T(h)$, and water vapor pressure $e_w(T)$, mapped from zenith to slant elevation $\mathrm{el}$:

```math
\mathrm{ZTD} = \frac{0.002277}{1 - 0.00266\cos(2\varphi) - 0.00028\,(h/1000)} \left(p + \left(\frac{1255}{T} + 0.05\right) e_w\right)
```

```math
T_{\mathrm{tropo}}(\mathrm{el}) = \mathrm{ZTD} \cdot \frac{1.001}{\sqrt{0.002001 + \sin^2(\mathrm{el})}}
```

### 4. Dual-Frequency Ionosphere-Free Combination (GPS L1 / L2)
Because the ionosphere is dispersive ($I(f) \propto 1/f^2$), combining GPS `L1` ($f_1 = 1575.42\ \mathrm{MHz}$, `C1C`) and `L2` ($f_2 = 1227.60\ \mathrm{MHz}$, `C2W`/`C2L`) cancels first-order ionospheric delay (and satellite hardware group delay `TGD`) exactly. Implemented in the cancellation-free difference form to preserve full `f64` mantissa precision:

```math
P_{\mathrm{IF}} = \frac{f_1^2 P_1 - f_2^2 P_2}{f_1^2 - f_2^2} = P_1 + \frac{f_2^2}{f_1^2 - f_2^2}(P_1 - P_2)
```

### 5. Elevation-Weighted Least Squares (WLS)
Low-horizon satellites experience thicker atmosphere and stronger multipath. Introducing a weighted inner product $\langle \mathbf{u}, \mathbf{v} \rangle_W = \mathbf{u}^T W \mathbf{v}$ in $\mathbb{R}^m$ with diagonal weights $W = \mathrm{diag}(w_1, \dots, w_m)$ yields the weighted normal equations:

```math
(H^T W H)\,\Delta\mathbf{x} = H^T W \Delta\mathbf{y}, \qquad w_i = \max\!\left(\sin^2(\mathrm{el}_i),\; 10^{-4}\right)
```

while pure geometric DOP continues to be evaluated from the unweighted $(H^T H)^{-1}$.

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
