//! Geodetic coordinate transformations: ECEF <-> WGS84, ECEF -> ENU, azimuth and elevation.
//!
//! All formulas follow the WGS84 reference ellipsoid definition (`constants.rs`),
//! validate inputs explicitly (rejecting `NaN`, `±inf`, out-of-range latitudes, and
//! singular Earth-center points), and remain numerically stable at high latitudes
//! (Norway / Svalbard) and at the poles.

use std::error::Error;
use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, TAU};
use std::fmt;

use crate::constants::{
    GEODETIC_MAX_ITER, GEODETIC_TOLERANCE_RAD, WGS84_A, WGS84_B, WGS84_E2,
};
use crate::types::{AzEl, Enu, Geodetic, Vec3};

/// Error returned when a coordinate transformation receives invalid or singular input.
#[derive(Debug, Clone, PartialEq)]
pub enum CoordError {
    NonFiniteInput { context: &'static str },
    LatitudeOutOfRange { lat_deg: f64 },
    SingularEarthCenter { context: &'static str },
    GeodeticDidNotConverge { ecef: Vec3, last_delta_rad: f64 },
    ZeroLineOfSight,
}

impl fmt::Display for CoordError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NonFiniteInput { context } => {
                write!(f, "[coords::{context}] non-finite coordinate input (NaN/inf)")
            }
            Self::LatitudeOutOfRange { lat_deg } => {
                write!(
                    f,
                    "[coords::geodetic_to_ecef] latitude out of valid range [-90°, 90°]: {lat_deg}°"
                )
            }
            Self::SingularEarthCenter { context } => {
                write!(
                    f,
                    "[coords::{context}] singular ECEF point at Earth center (0, 0, 0)"
                )
            }
            Self::GeodeticDidNotConverge {
                ecef,
                last_delta_rad,
            } => {
                write!(
                    f,
                    "[coords::ecef_to_geodetic] latitude iteration did not converge for {:?} (last Δφ = {last_delta_rad:.3e} rad)",
                    ecef
                )
            }
            Self::ZeroLineOfSight => {
                write!(
                    f,
                    "[coords::compute_az_el] receiver and satellite positions coincide (zero line of sight)"
                )
            }
        }
    }
}

impl Error for CoordError {}

/// Validated reference station combining ECEF and WGS84 coordinates so they cannot go out of sync.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ReferencePoint {
    pub ecef: Vec3,
    pub geo: Geodetic,
}

impl ReferencePoint {
    /// Builds a consistent reference point from an ECEF position [m].
    pub fn from_ecef(ecef: Vec3) -> Result<Self, CoordError> {
        let geo = ecef_to_geodetic(ecef)?;
        Ok(Self { ecef, geo })
    }

    /// Builds a consistent reference point from WGS84 geodetic coordinates.
    pub fn from_geodetic(geo: Geodetic) -> Result<Self, CoordError> {
        let ecef = geodetic_to_ecef(geo)?;
        Ok(Self { ecef, geo })
    }
}

/// Converts WGS84 geodetic coordinates `(φ, λ, h)` to Earth-Centered Earth-Fixed (ECEF) `[m]`.
pub fn geodetic_to_ecef(geo: Geodetic) -> Result<Vec3, CoordError> {
    if !geo.lat_rad.is_finite() || !geo.lon_rad.is_finite() || !geo.height_m.is_finite() {
        return Err(CoordError::NonFiniteInput {
            context: "geodetic_to_ecef",
        });
    }
    if geo.lat_rad.abs() > FRAC_PI_2 + 1e-12 {
        return Err(CoordError::LatitudeOutOfRange {
            lat_deg: geo.lat_deg(),
        });
    }

    let lat = geo.lat_rad.clamp(-FRAC_PI_2, FRAC_PI_2);
    let (sin_lat, cos_lat) = lat.sin_cos();
    let (sin_lon, cos_lon) = geo.lon_rad.sin_cos();

    // Prime vertical radius of curvature N(φ).
    let n = WGS84_A / (1.0 - WGS84_E2 * sin_lat * sin_lat).sqrt();

    let x = (n + geo.height_m) * cos_lat * cos_lon;
    let y = (n + geo.height_m) * cos_lat * sin_lon;
    let z = (n * (1.0 - WGS84_E2) + geo.height_m) * sin_lat;

    Ok(Vec3::new(x, y, z))
}

/// Converts ECEF coordinates `(X, Y, Z)` [m] to WGS84 geodetic coordinates `(φ, λ, h)`.
///
/// Uses the pole-safe iterative formulation `φ_{k+1} = atan2(Z + e^2 N_k sin(φ_k), p)`
/// (no division by `cos(φ)` during iteration) and switches between `p / cos(φ)` and
/// `Z / sin(φ)` at `|φ| = 45°` to keep the height computation well-conditioned globally.
pub fn ecef_to_geodetic(ecef: Vec3) -> Result<Geodetic, CoordError> {
    if !ecef.is_finite() {
        return Err(CoordError::NonFiniteInput {
            context: "ecef_to_geodetic",
        });
    }

    let p = ecef.x.hypot(ecef.y);
    if !p.is_finite() {
        return Err(CoordError::NonFiniteInput {
            context: "ecef_to_geodetic (overflow in hypot)",
        });
    }

    // Reject the exact Earth center (0, 0, 0), where geodetic latitude is undefined.
    if p < 1e-10 && ecef.z.abs() < 1e-10 {
        return Err(CoordError::SingularEarthCenter {
            context: "ecef_to_geodetic",
        });
    }

    // Handle the polar axis (p ≈ 0, |z| > 0) explicitly to avoid degenerate geometry.
    if p < 1e-10 {
        let lat_rad = if ecef.z >= 0.0 { FRAC_PI_2 } else { -FRAC_PI_2 };
        let height_m = ecef.z.abs() - WGS84_B;
        return Ok(Geodetic::new(lat_rad, 0.0, height_m));
    }

    let lon_rad = ecef.y.atan2(ecef.x);
    let mut lat_rad = ecef.z.atan2(p * (1.0 - WGS84_E2));
    let mut last_delta = f64::INFINITY;

    for _ in 0..GEODETIC_MAX_ITER {
        let sin_lat = lat_rad.sin();
        let n = WGS84_A / (1.0 - WGS84_E2 * sin_lat * sin_lat).sqrt();
        let next_lat = (ecef.z + WGS84_E2 * n * sin_lat).atan2(p);
        last_delta = (next_lat - lat_rad).abs();
        lat_rad = next_lat;

        if last_delta < GEODETIC_TOLERANCE_RAD {
            break;
        }
    }

    if last_delta >= GEODETIC_TOLERANCE_RAD {
        return Err(CoordError::GeodeticDidNotConverge {
            ecef,
            last_delta_rad: last_delta,
        });
    }

    let (sin_lat, cos_lat) = lat_rad.sin_cos();
    let n = WGS84_A / (1.0 - WGS84_E2 * sin_lat * sin_lat).sqrt();

    let height_m = if lat_rad.abs() < FRAC_PI_4 {
        p / cos_lat - n
    } else {
        ecef.z / sin_lat - n * (1.0 - WGS84_E2)
    };

    if !lat_rad.is_finite() || !lon_rad.is_finite() || !height_m.is_finite() {
        return Err(CoordError::NonFiniteInput {
            context: "ecef_to_geodetic (overflow in output)",
        });
    }

    ensures!(
        lat_rad.is_finite() && lon_rad.is_finite() && height_m.is_finite(),
        "ecef_to_geodetic produced non-finite output"
    );

    Ok(Geodetic::new(lat_rad, lon_rad, height_m))
}

/// Returns the 3×3 orthogonal rotation matrix `R_ENU` transforming ECEF difference vectors
/// into the local East-North-Up tangent plane at `(lat_rad, lon_rad)`.
pub fn enu_rotation_matrix(lat_rad: f64, lon_rad: f64) -> [[f64; 3]; 3] {
    let (sin_lat, cos_lat) = lat_rad.sin_cos();
    let (sin_lon, cos_lon) = lon_rad.sin_cos();

    let r = [
        [-sin_lon, cos_lon, 0.0],
        [-sin_lat * cos_lon, -sin_lat * sin_lon, cos_lat],
        [cos_lat * cos_lon, cos_lat * sin_lon, sin_lat],
    ];

    ensures!(
        {
            let det = r[0][0] * (r[1][1] * r[2][2] - r[1][2] * r[2][1])
                - r[0][1] * (r[1][0] * r[2][2] - r[1][2] * r[2][0])
                + r[0][2] * (r[1][0] * r[2][1] - r[1][1] * r[2][0]);
            (det - 1.0).abs() < 1e-12
        },
        "R_ENU must be a right-handed SO(3) rotation matrix (det == +1)"
    );

    r
}

/// Transforms an ECEF position `ecef` into local ENU coordinates [m] relative to `reference`.
pub fn ecef_to_enu(ecef: Vec3, reference: &ReferencePoint) -> Result<Enu, CoordError> {
    if !ecef.is_finite() {
        return Err(CoordError::NonFiniteInput {
            context: "ecef_to_enu",
        });
    }

    let d = ecef - reference.ecef;
    let r = enu_rotation_matrix(reference.geo.lat_rad, reference.geo.lon_rad);

    let east_m = r[0][0] * d.x + r[0][1] * d.y + r[0][2] * d.z;
    let north_m = r[1][0] * d.x + r[1][1] * d.y + r[1][2] * d.z;
    let up_m = r[2][0] * d.x + r[2][1] * d.y + r[2][2] * d.z;

    let enu = Enu::new(east_m, north_m, up_m);
    ensures!(
        (enu.norm_3d() - d.norm()).abs() <= 1e-11 * d.norm().max(1.0),
        "ecef_to_enu must preserve Euclidean norm: ||d||={}, ||enu||={}",
        d.norm(),
        enu.norm_3d()
    );

    Ok(enu)
}

/// Transforms a local ENU offset vector [m] relative to `reference` back into ECEF [m]
/// via the inverse (transpose) rotation `ecef = reference.ecef + R_ENU^T * enu`.
pub fn enu_to_ecef(enu: Enu, reference: &ReferencePoint) -> Result<Vec3, CoordError> {
    if !enu.east_m.is_finite() || !enu.north_m.is_finite() || !enu.up_m.is_finite() {
        return Err(CoordError::NonFiniteInput {
            context: "enu_to_ecef",
        });
    }

    let r = enu_rotation_matrix(reference.geo.lat_rad, reference.geo.lon_rad);
    let dx = r[0][0] * enu.east_m + r[1][0] * enu.north_m + r[2][0] * enu.up_m;
    let dy = r[0][1] * enu.east_m + r[1][1] * enu.north_m + r[2][1] * enu.up_m;
    let dz = r[0][2] * enu.east_m + r[1][2] * enu.north_m + r[2][2] * enu.up_m;

    let ecef = reference.ecef + Vec3::new(dx, dy, dz);
    if !ecef.is_finite() {
        return Err(CoordError::NonFiniteInput {
            context: "enu_to_ecef",
        });
    }

    ensures!(
        ((ecef - reference.ecef).norm() - enu.norm_3d()).abs()
            <= 1e-11 * reference.ecef.norm().max(enu.norm_3d()).max(1.0),
        "enu_to_ecef must preserve Euclidean offset norm"
    );

    Ok(ecef)
}

/// Computes satellite azimuth (clockwise from North, in `[0, 2π)`) and elevation
/// (above the local horizon, in `[-π/2, π/2]`) as seen from `receiver_ecef`.
pub fn compute_az_el(receiver_ecef: Vec3, satellite_ecef: Vec3) -> Result<AzEl, CoordError> {
    if !receiver_ecef.is_finite() || !satellite_ecef.is_finite() {
        return Err(CoordError::NonFiniteInput {
            context: "compute_az_el",
        });
    }

    let los_norm = (satellite_ecef - receiver_ecef).norm();
    if los_norm == 0.0 || !los_norm.is_finite() {
        return Err(CoordError::ZeroLineOfSight);
    }

    let reference = ReferencePoint::from_ecef(receiver_ecef)?;
    let los = ecef_to_enu(satellite_ecef, &reference)?;

    let horiz = los.horizontal_norm();
    let el_rad = los.up_m.atan2(horiz);

    let mut az_rad = los.east_m.atan2(los.north_m);
    if az_rad < 0.0 {
        az_rad += TAU;
    }
    if az_rad >= TAU {
        az_rad = 0.0;
    }

    ensures!(
        (0.0..TAU).contains(&az_rad)
            && el_rad >= -std::f64::consts::FRAC_PI_2 - 1e-12
            && el_rad <= std::f64::consts::FRAC_PI_2 + 1e-12,
        "compute_az_el out of range: az={az_rad}, el={el_rad}"
    );

    Ok(AzEl::new(az_rad, el_rad))
}
