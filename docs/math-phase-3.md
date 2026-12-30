# Phase 3 math

Velocity estimation, sequential state filtering, and single-frequency L1 ionospheric modeling built on Phase 2. CLI access is exposed via `--v3`.

## Methods

- Analytical time derivatives of broadcast Keplerian orbits and polynomial satellite clocks
- Relativistic eccentricity clock drift rate
- Linear elevation-weighted least squares velocity and clock-drift estimation from L1 Doppler `D1C`
- First-order Sagnac range-rate term
- 8-state Extended Kalman Filter in ECEF with constant-velocity kinematics and a two-state clock model
- Discrete-time process noise covariance `Q` from continuous white-noise acceleration and clock random-walk PSDs
- Sequential scalar measurement updates with Joseph-form covariance propagation and explicit symmetrization
- Broadcast Klobuchar single-frequency L1 ionospheric delay model per IS-GPS-200 Section 20.3.3.5.2.5

## Equations

### Doppler range-rate model

RINEX Doppler shift $D_1$ in Hz maps to pseudorange rate $\dot{\rho}$ in m/s with positive $D_1$ indicating a closing satellite:

```math
\dot{\rho} = -\lambda_1 D_1
```

With unit line-of-sight vector $\mathbf{u} = (\mathbf{r}_s - \mathbf{r}_r) / \lVert \mathbf{r}_s - \mathbf{r}_r \rVert$:

```math
\dot{\rho} = \mathbf{u} \cdot (\mathbf{v}_s - \mathbf{v}_r) + c(\dot{\delta t}_r - \dot{\delta t}_s) + \frac{\dot{\Omega}_e}{c}\left(v_{s,x} y_r + x_s v_{r,y} - v_{s,y} x_r - y_s v_{r,x}\right)
```

where the satellite clock drift combines the polynomial and relativistic terms:

```math
\dot{\delta t}_s = a_{f1} + 2 a_{f2}(t - t_{oc}) + F e \sqrt{A} \cos(E_k)\,\dot{E}_k
```

For $m \ge 4$ satellites, receiver velocity and scaled clock drift $\mathbf{x}_v = [v_x, v_y, v_z, c\dot{\delta t}_r]^T$ are solved in one step via:

```math
(H_v^T W H_v)\,\mathbf{x}_v = H_v^T W \mathbf{y}_v, \qquad w_i = \max\!\left(\sin^2(\mathrm{el}_i),\; 10^{-4}\right)
```

### 8-state Extended Kalman Filter

The state vector combines ECEF position, ECEF velocity, scaled clock bias $b = c\,\delta t_r$, and scaled clock drift $d = c\,\dot{\delta t}_r$:

```math
\mathbf{x} = [p_x, p_y, p_z, v_x, v_y, v_z, b, d]^T \in \mathbb{R}^8
```

Prediction over $\Delta t > 0$ applies constant-velocity kinematics and two-state clock drift:

```math
\mathbf{p}_{k|k-1} = \mathbf{p}_{k-1} + \Delta t\,\mathbf{v}_{k-1}, \qquad b_{k|k-1} = b_{k-1} + \Delta t\,d_{k-1}
```

```math
P_{k|k-1} = F(\Delta t)\,P_{k-1}\,F(\Delta t)^T + Q(\Delta t)
```

For each spatial axis with white-noise acceleration PSD $S_a$ in $\mathrm{m^2/s^3}$, the discrete block of $Q$ is:

```math
Q_{\mathrm{pos/vel}} = S_a \begin{bmatrix} \Delta t^3 / 3 & \Delta t^2 / 2 \\ \Delta t^2 / 2 & \Delta t \end{bmatrix}
```

For the clock pair $(b, d)$ with bias PSD $S_f$ in $\mathrm{m^2/s}$ and drift PSD $S_g$ in $\mathrm{m^2/s^3}$:

```math
Q_{\mathrm{clk}} = \begin{bmatrix} S_f \Delta t + S_g \Delta t^3 / 3 & S_g \Delta t^2 / 2 \\ S_g \Delta t^2 / 2 & S_g \Delta t \end{bmatrix}
```

Each scalar pseudorange or Doppler observation with row Jacobian $\mathbf{h}^T$, innovation $\nu$, and variance $r = \sigma^2 / w_i$ updates the state sequentially:

```math
S = \mathbf{h}^T P \mathbf{h} + r, \qquad \mathbf{K} = \frac{P \mathbf{h}}{S}, \qquad \mathbf{x} \leftarrow \mathbf{x} + \mathbf{K}\nu
```

Covariance uses the Joseph form to preserve symmetry and positive semi-definiteness:

```math
P \leftarrow (I_8 - \mathbf{K}\mathbf{h}^T)\,P\,(I_8 - \mathbf{K}\mathbf{h}^T)^T + \mathbf{K}\,r\,\mathbf{K}^T
```

### Klobuchar L1 ionospheric delay

Using broadcast `GPSA` coefficients $\alpha_0,\dots,\alpha_3$ and `GPSB` coefficients $\beta_0,\dots,\beta_3$ from the RINEX navigation header, angles are converted to semi-circles $\mathrm{sc} = \mathrm{rad} / \pi$:

```math
\psi = \frac{0.0137}{\mathrm{el}_{\mathrm{sc}} + 0.11} - 0.022, \qquad \varphi_i = \mathrm{clamp}\!\left(\varphi_u + \psi \cos\mathrm{az},\; -0.416,\; 0.416\right)
```

```math
\lambda_i = \lambda_u + \frac{\psi \sin\mathrm{az}}{\cos(\pi \varphi_i)}, \qquad \varphi_m = \varphi_i + 0.064 \cos\!\left(\pi(\lambda_i - 1.617)\right)
```

Local solar time $t = (43200\,\lambda_i + t_{\mathrm{GPS}}) \bmod 86400$ enters the cosine approximation with amplitude $\mathrm{AMP} = \max\!\left(\sum_{n=0}^{3} \alpha_n \varphi_m^n,\; 0\right)$ and period $\mathrm{PER} = \max\!\left(\sum_{n=0}^{3} \beta_n \varphi_m^n,\; 72000\right)$:

```math
x = \frac{2\pi(t - 50400)}{\mathrm{PER}}, \qquad F = 1 + 16\,(0.53 - \mathrm{el}_{\mathrm{sc}})^3
```

```math
I_{L1} = c \cdot F \cdot \begin{cases}
5\times 10^{-9} + \mathrm{AMP}\left(1 - \frac{x^2}{2} + \frac{x^4}{24}\right), & |x| < 1.57 \\
5\times 10^{-9}, & |x| \ge 1.57
\end{cases}
```

Klobuchar is applied only when dual-frequency `L1/L2` Ionosphere-Free is not active for that observation.
