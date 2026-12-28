# Math: Phase 1

Bare GPS L1 Single Point Positioning (SPP). Computes single-epoch receiver positions from raw GPS L1 pseudoranges using geometry and broadcast orbital mechanics. Without Earth rotation, relativity, troposphere, and ionosphere corrections, positioning errors typically remain around 20 to 35 meters.

## Methods & Theory Used

- Transcendental Kepler equation solved via quadratically convergent Newton-Raphson iteration
- 2nd-order Taylor polynomial satellite clock model (`af0`, `af1`, `af2`) and group delay differential (`T_GD`)
- Second-harmonic orbital perturbations and Earth-Centered Earth-Fixed (ECEF) frame rotation
- Nonlinear Gauss-Newton optimization using 1st-order Taylor linearization and Jacobian design matrix `H`
- Finite-dimensional Hilbert spaces (`R^4 -> R^m`), orthogonal projection onto `im(H)`, and normal equations
- Custom `4x4` Gauss-Jordan elimination with partial pivoting
- Pole-safe WGS84 ellipsoidal geodesy via fixed-point iteration
- Local East-North-Up (ENU) tangent plane via orthogonal rotation matrix `R_ENU` in `SO(3)`
- Covariance / cofactor propagation and Dilution of Precision (`HDOP`, `VDOP`, `PDOP`, `GDOP`)

## Equations

### 1. Satellite Orbits & Clock

Signal transmission time $t_{tx}$ is recovered by subtracting light travel time and the polynomial clock model:

```math
t_{tx} = t_{rx} - \frac{P}{c} - \delta t^s, \qquad \delta t^s(t) = a_{f0} + a_{f1}(t - t_{oc}) + a_{f2}(t - t_{oc})^2
```

From elapsed ephemeris time $t_k = t_{tx} - t_{oe}$ and corrected mean motion $n = \sqrt{\mu_{\mathrm{GPS}} / A^3} + \Delta n$:

```math
E^{(j+1)} = E^{(j)} - \frac{E^{(j)} - e\sin E^{(j)} - M_k}{1 - e\cos E^{(j)}}, \qquad M_k = M_0 + n t_k
```

True anomaly $\nu_k$ is combined with harmonic perturbations $(\delta u_k, \delta r_k, \delta i_k)$ and rotated into ECEF:

```math
\nu_k = \mathrm{atan2}\left(\sqrt{1 - e^2}\sin E_k,\; \cos E_k - e\right), \qquad \Omega_k = \Omega_0 + (\dot{\Omega} - \dot{\Omega}_e) t_k - \dot{\Omega}_e t_{oe}
```

### 2. Nonlinear Gauss-Newton Least Squares

For $m \ge 4$ satellites, we estimate $\mathbf{x} = [x_r, y_r, z_r, c\,\delta t_r]^T \in \mathbb{R}^4$ by linearizing around the current iterate via the Jacobian matrix $H$:

```math
H = \begin{bmatrix}
-\frac{X_{s,1} - x_r}{\rho_1} & -\frac{Y_{s,1} - y_r}{\rho_1} & -\frac{Z_{s,1} - z_r}{\rho_1} & 1 \\
\vdots & \vdots & \vdots & \vdots \\
-\frac{X_{s,m} - x_r}{\rho_m} & -\frac{Y_{s,m} - y_r}{\rho_m} & -\frac{Z_{s,m} - z_r}{\rho_m} & 1
\end{bmatrix} \in \mathbb{R}^{m \times 4}
```

Viewing $H : \mathbb{R}^4 \to \mathbb{R}^m$ as a linear map between finite-dimensional Hilbert spaces, a unique update exists when $\mathrm{rank}(H) = 4$. Orthogonal projection of $\Delta\mathbf{y}$ onto $\mathrm{im}(H)$ yields the normal equations:

```math
(H^T H)\,\Delta\mathbf{x} = H^T \Delta\mathbf{y}, \qquad \mathbf{x}^{(k+1)} = \mathbf{x}^{(k)} + \Delta\mathbf{x}
```

solved via `4x4` Gauss-Jordan elimination with partial pivoting until $\lVert \Delta\mathbf{x} \rVert_2 < 10^{-4}\ \mathrm{m}$ ($H^T \mathbf{r}_{\mathrm{post}} = \mathbf{0}$ at convergence).

### 3. WGS84 Geodesy, ENU & DOP

ECEF coordinates convert to WGS84 $(\varphi, \lambda, h)$ via pole-safe fixed-point iteration:

```math
\varphi_{k+1} = \mathrm{atan2}\left(Z + e^2 N_k \sin\varphi_k,\; p\right), \qquad N_k = \frac{a}{\sqrt{1 - e^2 \sin^2\varphi_k}}
```

Propagating $Q_{\mathrm{ECEF}} = (H^T H)^{-1}$ into ENU via $R_{\mathrm{ENU}} \in SO(3)$ yields DOP multipliers:

```math
Q_{\mathrm{ENU}} = R_{\mathrm{ENU}}\, Q_{xyz}\, R_{\mathrm{ENU}}^T
```

```math
\mathrm{HDOP} = \sqrt{q_{EE} + q_{NN}}, \quad \mathrm{VDOP} = \sqrt{q_{UU}}, \quad \mathrm{PDOP} = \sqrt{q_{EE} + q_{NN} + q_{UU}}, \quad \mathrm{GDOP} = \sqrt{\mathrm{PDOP}^2 + q_{tt}}
```
