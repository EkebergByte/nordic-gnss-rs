//! Shared deterministic RNG and synthetic geometry helpers for integration tests.

#![allow(dead_code)]

use nordic_gnss::coords::enu_rotation_matrix;
use nordic_gnss::orbit::GpsEphemeris;
use nordic_gnss::time::GpsTime;
use nordic_gnss::types::{Geodetic, SatelliteState, Vec3};

/// Deterministic 256-bit PRNG (`Xoshiro256++`) for reproducible property testing and fuzzing.
#[derive(Debug, Clone)]
pub struct DeterministicRng {
    state: [u64; 4],
}

impl DeterministicRng {
    /// Creates a new generator from a 64-bit seed using `SplitMix64` state expansion.
    pub fn from_seed(mut seed: u64) -> Self {
        let mut next_splitmix = || {
            seed = seed.wrapping_add(0x9E37_79B9_7F4A_7C15);
            let mut z = seed;
            z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
            z ^ (z >> 31)
        };
        Self {
            state: [
                next_splitmix(),
                next_splitmix(),
                next_splitmix(),
                next_splitmix(),
            ],
        }
    }

    /// Generates the next 64-bit unsigned integer.
    pub fn next_u64(&mut self) -> u64 {
        let result = self.state[0]
            .wrapping_add(self.state[3])
            .rotate_left(23)
            .wrapping_add(self.state[0]);

        let t = self.state[1] << 17;
        self.state[2] ^= self.state[0];
        self.state[3] ^= self.state[1];
        self.state[1] ^= self.state[2];
        self.state[0] ^= self.state[3];
        self.state[2] ^= t;
        self.state[3] = self.state[3].rotate_left(45);
        result
    }

    /// Generates a uniform `f64` in `[0.0, 1.0)` with full 53-bit mantissa precision.
    pub fn next_unit_f64(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 * (1.0 / ((1_u64 << 53) as f64))
    }

    /// Generates a uniform `f64` in `[min, max)`.
    pub fn next_range_f64(&mut self, min: f64, max: f64) -> f64 {
        min + (max - min) * self.next_unit_f64()
    }

    /// Generates a uniform `usize` in `0..upper` (panics if `upper == 0`).
    pub fn next_usize(&mut self, upper: usize) -> usize {
        (self.next_u64() as usize) % upper
    }

    /// Samples uniformly across `[min, max]` 50% of the time, and within `±eps` around
    /// a randomly chosen point from `critical_points` (clamped to `[min, max]`) 50% of the time.
    pub fn next_biased_f64(
        &mut self,
        min: f64,
        max: f64,
        critical_points: &[f64],
        eps: f64,
    ) -> f64 {
        if critical_points.is_empty() || (self.next_u64() & 1) == 0 {
            return self.next_range_f64(min, max);
        }
        let center = critical_points[self.next_usize(critical_points.len())];
        let lo = (center - eps).max(min);
        let hi = (center + eps).min(max);
        self.next_range_f64(lo, hi)
    }
}

/// Places a synthetic GPS satellite at a given azimuth/elevation [deg] and slant range [m]
/// relative to a receiver on Earth's surface.
pub fn satellite_at_az_el(
    prn: u8,
    rx_geo: Geodetic,
    rx_ecef: Vec3,
    az_deg: f64,
    el_deg: f64,
    range_m: f64,
    clock_bias_s: f64,
) -> SatelliteState {
    let r = enu_rotation_matrix(rx_geo.lat_rad, rx_geo.lon_rad);
    let e_hat = Vec3::new(r[0][0], r[0][1], r[0][2]);
    let n_hat = Vec3::new(r[1][0], r[1][1], r[1][2]);
    let u_hat = Vec3::new(r[2][0], r[2][1], r[2][2]);

    let az = az_deg.to_radians();
    let el = el_deg.to_radians();
    let los_unit = e_hat.scale(el.cos() * az.sin())
        + n_hat.scale(el.cos() * az.cos())
        + u_hat.scale(el.sin());

    SatelliteState {
        prn,
        pos_ecef: rx_ecef + los_unit.scale(range_m),
        vel_ecef: Vec3::zero(),
        clock_bias_s,
        clock_drift_s_per_s: 0.0,
        relativistic_clock_s: 0.0,
        relativistic_clock_drift_s_per_s: 0.0,
        tgd_s: 0.0,
    }
}

/// Checks finiteness, symmetry, Cauchy-Schwarz bounds, and PSD quadratic form on an 8x8 covariance.
pub fn assert_covariance_axioms(p: &[[f64; 8]; 8], rng: &mut DeterministicRng) {
    let mut scale = 1.0_f64;
    for r in 0..8 {
        assert!(p[r][r].is_finite() && p[r][r] >= 0.0, "diag[{r}]={}", p[r][r]);
        scale = scale.max(p[r][r]);
        for c in 0..8 {
            assert!(p[r][c].is_finite(), "P[{r}][{c}] non-finite");
            let sym_tol = 1e-10 * p[r][c].abs().max(p[c][r].abs()).max(1.0);
            assert!(
                (p[r][c] - p[c][r]).abs() <= sym_tol,
                "symmetry violated at ({r},{c}): {} vs {}",
                p[r][c],
                p[c][r]
            );
        }
    }

    for r in 0..8 {
        for c in (r + 1)..8 {
            let bound = (p[r][r] * p[c][c]).sqrt();
            let cs_tol = 1e-9 * scale;
            assert!(
                p[r][c].abs() <= bound + cs_tol,
                "Cauchy-Schwarz violated at ({r},{c}): |{}| > {bound}",
                p[r][c]
            );
        }
    }

    let psd_tol = 1e-9 * scale;
    for _ in 0..32 {
        let mut z = [0.0_f64; 8];
        for item in &mut z {
            *item = rng.next_range_f64(-1.0, 1.0);
        }
        let mut quad = 0.0_f64;
        for r in 0..8 {
            for c in 0..8 {
                quad += z[r] * p[r][c] * z[c];
            }
        }
        assert!(quad >= -psd_tol, "PSD violated: z^T P z = {quad}");
    }
}

/// Builds a deterministic 12-satellite GPS ephemeris constellation centered on `t0`.
pub fn synthetic_ephemeris_constellation(t0: GpsTime) -> Vec<GpsEphemeris> {
    let orbit_angles: [(f64, f64); 12] = [
        (0.0, 50.0), (60.0, 70.0), (120.0, 60.0), (180.0, 80.0),
        (240.0, 40.0), (300.0, 65.0), (30.0, 10.0), (90.0, 15.0),
        (150.0, 120.0), (210.0, 110.0), (270.0, 130.0), (330.0, 95.0),
    ];
    orbit_angles
        .iter()
        .enumerate()
        .map(|(idx, &(omega0_deg, m0_deg))| GpsEphemeris {
            prn: (idx + 1) as u8,
            satellite_health: 0,
            toc: t0,
            af0: 0.0,
            af1: 1e-11,
            af2: 0.0,
            tgd: 0.0,
            toe: t0,
            sqrt_a: 5153.795_890_81,
            e: 0.005,
            m0: m0_deg.to_radians(),
            omega: 0.0,
            omega0: omega0_deg.to_radians(),
            i0: 55.0_f64.to_radians(),
            delta_n: 0.0,
            omega_dot: 0.0,
            idot: 0.0,
            cuc: 0.0,
            cus: 0.0,
            crc: 0.0,
            crs: 0.0,
            cic: 0.0,
            cis: 0.0,
        })
        .collect()
}
