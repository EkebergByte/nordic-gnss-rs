# Math: Phase 2

Physical error models and Weighted Least Squares (WLS) built on top of Phase 1. With these corrections active, horizontal error typically drops below 1.5 meters (3D RMSE around 2 to 3 meters across tested stations worldwide).

Constellation scope: focuses on GPS signals. In mixed multi-GNSS RINEX files, non-GPS records are skipped for now, with European Galileo planned in a later phase.

## Methods & Theory Used

- Sagnac effect via orthogonal `SO(3)` rotation `R_z(theta)` around Earth's spin axis
- General/special relativistic orbital eccentricity clock correction (IS-GPS-200)
- Analytical Keplerian velocity and clock-drift derivatives (prepares Doppler/EKF)
- Saastamoinen tropospheric refraction model under hydrostatic equilibrium with ISA atmosphere
- Black-Eisner zenith-to-slant tropospheric mapping function
- Dispersive dual-frequency Ionosphere-Free combination (`L1`/`L2`) in cancellation-free difference form
- Weighted inner product spaces `<u, v>_W = u^T W v` and Weighted Least Squares (WLS)
- Elevation-dependent variance weighting `sin^2(el)` with conditioning floor
- Trace invariance of orthogonal similarity transforms (`tr(Q_ENU) = tr(Q_xyz)`)

## Equations

### 1. Sagnac Effect (Earth Rotation During Signal Flight)

During signal flight time $\tau = \rho / c \approx 70\ \mathrm{ms}$, the ECEF frame rotates eastward around the $Z$-axis by $\theta = \dot{\Omega}_e\,\tau$:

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

### 2. Relativistic Eccentricity Clock Correction

Elliptical GPS orbits induce a periodic clock shift added directly to $\delta t^s$:

```math
\Delta t_{\mathrm{rel}} = F\, e \sqrt{A} \sin E_k, \qquad F = -\frac{2\sqrt{\mu_{\mathrm{GPS}}}}{c^2} = -4.442807633 \times 10^{-10}\ \mathrm{s/\sqrt{m}}
```

### 3. Saastamoinen Troposphere & Black-Eisner Mapping

Neutral atmosphere delay computed from ISA pressure $p(h)$, temperature $T(h)$, and water vapor pressure $e_w(T)$:

```math
\mathrm{ZTD} = \frac{0.002277}{1 - 0.00266\cos(2\varphi) - 0.00028\,(h/1000)} \left(p + \left(\frac{1255}{T} + 0.05\right) e_w\right)
```

```math
T_{\mathrm{tropo}}(\mathrm{el}) = \mathrm{ZTD} \cdot \frac{1.001}{\sqrt{0.002001 + \sin^2(\mathrm{el})}}
```

### 4. Dual-Frequency Ionosphere-Free Combination (`L1` / `L2`)

First-order ionospheric delay and `T_GD` cancel in the difference form that avoids catastrophic cancellation in `f64`:

```math
P_{\mathrm{IF}} = \frac{f_1^2 P_1 - f_2^2 P_2}{f_1^2 - f_2^2} = P_1 + \frac{f_2^2}{f_1^2 - f_2^2}(P_1 - P_2)
```

### 5. Elevation-Weighted Least Squares (WLS)

Introducing a weighted inner product $\langle \mathbf{u}, \mathbf{v} \rangle_W = \mathbf{u}^T W \mathbf{v}$ with diagonal weights $W = \mathrm{diag}(w_1, \dots, w_m)$ yields the weighted normal equations:

```math
(H^T W H)\,\Delta\mathbf{x} = H^T W \Delta\mathbf{y}, \qquad w_i = \max\!\left(\sin^2(\mathrm{el}_i),\; 10^{-4}\right)
```

Pure geometric DOP continues to be evaluated from the unweighted $(H^T H)^{-1}$.
