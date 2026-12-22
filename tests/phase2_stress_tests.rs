//! Adversarial stress tests and mathematical invariant verification for Phase 2 modules.

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use nordic_gnss::constants::{
    GPS_L1_FREQ_HZ, GPS_L2_FREQ_HZ, MU_GPS, OMEGA_EARTH, RELATIVITY_F, SPEED_OF_LIGHT,
};
use nordic_gnss::corrections::{
    apply_sagnac_rotation, ionosphere_free_pseudorange, relativistic_clock_correction,
    CorrectionError,
};
use nordic_gnss::troposphere::{
    elevation_weight, saastamoinen_delay, TroposphereError, MIN_ELEVATION_WEIGHT,
    MIN_TROPO_HEIGHT_M,
};
use nordic_gnss::types::{Geodetic, Vec3};

#[test]
fn stress_phase2_constants_match_primary_definitions() {
    // Exact GPS carrier multiples of 10.23 MHz fundamental clock
    assert_eq!(GPS_L1_FREQ_HZ, 154.0 * 10.23e6);
    assert_eq!(GPS_L2_FREQ_HZ, 120.0 * 10.23e6);

    // IS-GPS-200 Section 20.3.3.3.3.1: F = -2 * sqrt(MU_GPS) / c^2
    let derived_f = -2.0 * MU_GPS.sqrt() / (SPEED_OF_LIGHT * SPEED_OF_LIGHT);
    assert!(
        (RELATIVITY_F - derived_f).abs() < 1e-18,
        "RELATIVITY_F mismatch: const={RELATIVITY_F:.12e}, derived={derived_f:.12e}"
    );
}

#[test]
fn stress_sagnac_invariants_direction_and_boundaries() {
    let sat = Vec3::new(15_234_567.89, -18_765_432.10, 11_111_222.33);
    let r_orig = sat.norm();

    // 1. Zero travel time is exact identity
    assert_eq!(apply_sagnac_rotation(sat, 0.0).unwrap(), sat);

    // 2. Orthogonal rotation preserves norm and Z coordinate bit-for-bit across huge time range
    for &tau in &[1e-9, 0.067, 0.085, 1.0, 3600.0, 86_400.0, 1e6] {
        let rot = apply_sagnac_rotation(sat, tau).unwrap();
        assert_eq!(rot.z, sat.z, "Z coordinate must never change under R_z");
        assert!(
            (rot.norm() - r_orig).abs() < 1e-7,
            "norm drift {} m at tau={tau}",
            (rot.norm() - r_orig).abs()
        );
    }

    // 3. Physical direction check: satellite on +Y axis rotates toward +X in reception-time ECEF
    let sat_y = Vec3::new(0.0, 26_560_000.0, 0.0);
    let rot_y = apply_sagnac_rotation(sat_y, 0.070).unwrap();
    let expected_dx = 26_560_000.0 * (OMEGA_EARTH * 0.070).sin();
    assert!(rot_y.x > 130.0 && rot_y.x < 140.0);
    assert!((rot_y.x - expected_dx).abs() < 1e-9);
    assert!(rot_y.y < sat_y.y);

    // 4. Full sidereal rotation (2π / OMEGA_EARTH) returns to original coordinates
    let sidereal_day_s = TAU / OMEGA_EARTH;
    let full_turn = apply_sagnac_rotation(sat, sidereal_day_s).unwrap();
    assert!(full_turn.distance(sat) < 1e-6);

    // 5. Adversarial rejections: negative tau, NaN/inf, overflow
    assert!(matches!(
        apply_sagnac_rotation(sat, -1e-15),
        Err(CorrectionError::InvalidTravelTime { .. })
    ));
    assert!(matches!(
        apply_sagnac_rotation(sat, f64::NAN),
        Err(CorrectionError::InvalidTravelTime { .. })
    ));
    assert!(matches!(
        apply_sagnac_rotation(sat, f64::INFINITY),
        Err(CorrectionError::InvalidTravelTime { .. })
    ));
    assert!(matches!(
        apply_sagnac_rotation(Vec3::new(f64::NAN, 0.0, 0.0), 0.07),
        Err(CorrectionError::NonFiniteInput { .. })
    ));
    // Overflow at 45° rotation of huge coordinates
    let tau_45_deg = std::f64::consts::FRAC_PI_4 / OMEGA_EARTH;
    assert!(matches!(
        apply_sagnac_rotation(Vec3::new(1.5e308, 1.5e308, 0.0), tau_45_deg),
        Err(CorrectionError::NonFiniteInput { .. })
    ));
}

#[test]
fn stress_relativistic_clock_correction() {
    let sqrt_a = 5153.795_890_81;

    // 1. Exact zero for circular orbit or perigee/apogee (canonical +0.0)
    let zero_circ = relativistic_clock_correction(0.0, sqrt_a, FRAC_PI_2).unwrap();
    assert_eq!(zero_circ, 0.0);
    assert!(!zero_circ.is_sign_negative());

    let zero_perigee = relativistic_clock_correction(0.01, sqrt_a, 0.0).unwrap();
    assert_eq!(zero_perigee, 0.0);
    assert!(!zero_perigee.is_sign_negative());

    assert!(relativistic_clock_correction(0.01, sqrt_a, PI).unwrap().abs() < 1e-22);

    // 2. Physical sign & magnitude: for e=0.01, E_k = π/2 -> dt_rel ≈ -22.90 ns (-6.86 m)
    let dt_pos = relativistic_clock_correction(0.01, sqrt_a, FRAC_PI_2).unwrap();
    assert!(dt_pos < 0.0);
    let range_effect_m = dt_pos * SPEED_OF_LIGHT;
    assert!((range_effect_m - (-6.864_5)).abs() < 0.01, "got {range_effect_m} m");

    // 3. Odd symmetry: Δt_rel(-E_k) == -Δt_rel(E_k)
    let dt_neg = relativistic_clock_correction(0.01, sqrt_a, -FRAC_PI_2).unwrap();
    assert!((dt_pos + dt_neg).abs() < 1e-22);

    // 4. Adversarial rejections
    assert!(matches!(
        relativistic_clock_correction(-1e-12, sqrt_a, 1.0),
        Err(CorrectionError::InvalidOrbitalParameter { .. })
    ));
    assert!(matches!(
        relativistic_clock_correction(1.0, sqrt_a, 1.0),
        Err(CorrectionError::InvalidOrbitalParameter { .. })
    ));
    assert!(matches!(
        relativistic_clock_correction(0.01, 0.0, 1.0),
        Err(CorrectionError::InvalidOrbitalParameter { .. })
    ));
    assert!(matches!(
        relativistic_clock_correction(0.01, -5000.0, 1.0),
        Err(CorrectionError::InvalidOrbitalParameter { .. })
    ));
    assert!(matches!(
        relativistic_clock_correction(0.01, sqrt_a, f64::NAN),
        Err(CorrectionError::NonFiniteInput { .. })
    ));
}

#[test]
fn stress_ionosphere_free_cancellation_and_edge_cases() {
    let true_range_m = 21_456_789.123_456;

    // 1. Zero-ULP exact identity when P1 == P2 (no catastrophic cancellation!)
    let exact_same = ionosphere_free_pseudorange(true_range_m, true_range_m).unwrap();
    assert_eq!(exact_same, true_range_m);

    // 2. Exact cancellation of synthetic 1st-order ionosphere (normal 25 m & severe storm 150 m)
    let gamma = (GPS_L1_FREQ_HZ / GPS_L2_FREQ_HZ).powi(2);
    for &iono_l1_m in &[5.0, 25.0, 150.0] {
        let p1 = true_range_m + iono_l1_m;
        let p2 = true_range_m + gamma * iono_l1_m;
        let p_if = ionosphere_free_pseudorange(p1, p2).unwrap();
        assert!(
            (p_if - true_range_m).abs() < 1e-8,
            "iono cancellation residual {} m for I1={iono_l1_m} m",
            (p_if - true_range_m).abs()
        );
    }

    // 3. Adversarial rejections: non-positive inputs, NaN/inf, corrupted L2 giving negative P_IF
    assert!(matches!(
        ionosphere_free_pseudorange(0.0, 20_000_000.0),
        Err(CorrectionError::InvalidPseudorange { .. })
    ));
    assert!(matches!(
        ionosphere_free_pseudorange(20_000_000.0, -10.0),
        Err(CorrectionError::InvalidPseudorange { .. })
    ));
    assert!(matches!(
        ionosphere_free_pseudorange(f64::NAN, 20_000_000.0),
        Err(CorrectionError::InvalidPseudorange { .. })
    ));
    assert!(matches!(
        ionosphere_free_pseudorange(20_000_000.0, 40_000_000.0),
        Err(CorrectionError::NonPositiveIonosphereFreeResult { .. })
    ));
}

#[test]
fn stress_saastamoinen_physics_continuity_and_adversarial_bounds() {
    // 1. Textbook physical magnitudes
    let sea_level = Geodetic::from_degrees(45.0, 0.0, 0.0);
    let ztd_sea = saastamoinen_delay(sea_level, FRAC_PI_2).unwrap();
    assert!(
        (2.30..=2.50).contains(&ztd_sea),
        "unexpected sea-level ZTD: {ztd_sea} m"
    );

    let oslo = Geodetic::from_degrees(59.7366, 10.3679, 221.5);
    let ztd_oslo = saastamoinen_delay(oslo, FRAC_PI_2).unwrap();
    let slant_30 = saastamoinen_delay(oslo, 30.0_f64.to_radians()).unwrap();
    let slant_10 = saastamoinen_delay(oslo, 10.0_f64.to_radians()).unwrap();
    assert!((2.25..=2.45).contains(&ztd_oslo), "Oslo ZTD={ztd_oslo}");
    assert!((4.50..=5.00).contains(&slant_30), "Oslo 30°={slant_30}");
    assert!((12.5..=14.0).contains(&slant_10), "Oslo 10°={slant_10}");

    // Dead Sea depression (-430 m) has thicker atmosphere than sea level
    let dead_sea = Geodetic::from_degrees(31.5, 35.5, -430.0);
    let ztd_dead_sea = saastamoinen_delay(dead_sea, FRAC_PI_2).unwrap();
    assert!(ztd_dead_sea > ztd_sea && ztd_dead_sea < 2.8);

    // Mount Everest (8849 m) has much thinner atmosphere (~0.7-0.9 m)
    let everest = Geodetic::from_degrees(27.99, 86.92, 8_849.0);
    let ztd_everest = saastamoinen_delay(everest, FRAC_PI_2).unwrap();
    assert!((0.65..=0.95).contains(&ztd_everest), "Everest ZTD={ztd_everest}");

    // 2. Strict height monotonicity across depressions, T=100K switch (~28.95 km),
    //    old water-vapor pole (38.415 km), and ISA pressure cutoff (~44.332 km)
    let heights = [
        MIN_TROPO_HEIGHT_M,
        -430.0,
        0.0,
        221.5,
        5_000.0,
        15_000.0,
        28_945.0,
        28_947.0,
        38_415.0,
        44_331.0,
        44_333.0,
        100_000.0,
    ];
    let mut prev = f64::INFINITY;
    for &h in &heights {
        let d = saastamoinen_delay(Geodetic::from_degrees(60.0, 10.0, h), FRAC_PI_2).unwrap();
        assert!(d.is_finite() && d >= 0.0, "invalid delay {d} at h={h}");
        assert!(d <= prev, "non-monotonic delay at h={h}: {d} > {prev}");
        prev = d;
    }
    assert_eq!(
        saastamoinen_delay(Geodetic::from_degrees(60.0, 10.0, 45_000.0), FRAC_PI_2).unwrap(),
        0.0
    );

    // Smooth continuity across T=100K guard and 44.332 km cutoff
    let d_before_100k = saastamoinen_delay(Geodetic::from_degrees(60.0, 10.0, 28_945.0), FRAC_PI_2).unwrap();
    let d_after_100k = saastamoinen_delay(Geodetic::from_degrees(60.0, 10.0, 28_947.0), FRAC_PI_2).unwrap();
    assert!((d_before_100k - d_after_100k).abs() < 1e-3);

    let d_near_cutoff = saastamoinen_delay(Geodetic::from_degrees(60.0, 10.0, 44_331.0), FRAC_PI_2).unwrap();
    assert!(d_near_cutoff < 1e-6);

    // 3. Strict elevation monotonicity from 90° down to exact horizon 0° (finite, never inf)
    let elevations_deg = [90.0_f64, 60.0, 30.0, 10.0, 2.0, 0.0];
    let mut prev_el_delay = 0.0;
    for &el_deg in &elevations_deg {
        let d = saastamoinen_delay(oslo, el_deg.to_radians()).unwrap();
        assert!(d.is_finite() && d > prev_el_delay, "elevation {el_deg}° failed: {d}");
        prev_el_delay = d;
    }
    assert!(prev_el_delay < 60.0, "horizon delay should stay bounded (~52 m), got {prev_el_delay}");

    // 4. Adversarial rejections
    assert!(matches!(
        saastamoinen_delay(Geodetic::from_degrees(60.0, 10.0, -1_500.01), FRAC_PI_2),
        Err(TroposphereError::HeightOutOfRange { .. })
    ));
    assert!(matches!(
        saastamoinen_delay(Geodetic::from_degrees(60.0, 10.0, -1_000_000.0), FRAC_PI_2),
        Err(TroposphereError::HeightOutOfRange { .. })
    ));
    assert!(matches!(
        saastamoinen_delay(oslo, -1e-9),
        Err(TroposphereError::ElevationOutOfRange { .. })
    ));
    assert!(matches!(
        saastamoinen_delay(oslo, 91.0_f64.to_radians()),
        Err(TroposphereError::ElevationOutOfRange { .. })
    ));
    assert!(matches!(
        saastamoinen_delay(Geodetic::from_degrees(91.0, 10.0, 0.0), FRAC_PI_2),
        Err(TroposphereError::LatitudeOutOfRange { .. })
    ));
    assert!(matches!(
        saastamoinen_delay(Geodetic::new(f64::NAN, 0.0, 0.0), FRAC_PI_2),
        Err(TroposphereError::NonFiniteInput { .. })
    ));
}

#[test]
fn stress_elevation_weights_wls_bounds() {
    assert!((elevation_weight(FRAC_PI_2).unwrap() - 1.0).abs() < 1e-15);
    assert!((elevation_weight(30.0_f64.to_radians()).unwrap() - 0.25).abs() < 1e-15);

    // Horizon & near-horizon clamp cleanly to MIN_ELEVATION_WEIGHT (never 0.0)
    assert_eq!(elevation_weight(0.0).unwrap(), MIN_ELEVATION_WEIGHT);
    assert_eq!(elevation_weight(0.1_f64.to_radians()).unwrap(), MIN_ELEVATION_WEIGHT);

    // Monotonicity above 1°
    let mut prev = 0.0;
    for el_deg in [1, 5, 10, 20, 45, 70, 90] {
        let w = elevation_weight((el_deg as f64).to_radians()).unwrap();
        assert!(w > prev && w <= 1.0);
        prev = w;
    }

    // Adversarial rejections
    assert!(matches!(
        elevation_weight(-1e-9),
        Err(TroposphereError::ElevationOutOfRange { .. })
    ));
    assert!(matches!(
        elevation_weight(91.0_f64.to_radians()),
        Err(TroposphereError::ElevationOutOfRange { .. })
    ));
    assert!(matches!(
        elevation_weight(f64::NAN),
        Err(TroposphereError::NonFiniteInput { .. })
    ));
}
