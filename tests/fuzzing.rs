//! Adversarial fuzzing suite for RINEX observation and navigation parsers.

mod common;

use common::{assert_covariance_axioms, DeterministicRng};
use nordic_gnss::coords::{ecef_to_geodetic, geodetic_to_ecef};
use nordic_gnss::corrections::{
    apply_sagnac_rotation, ionosphere_free_pseudorange, relativistic_clock_correction,
};
use nordic_gnss::doppler::{doppler_to_range_rate_mps, solve_doppler_velocity, DopplerConfig};
use nordic_gnss::ekf::{Ekf, EkfConfig, EKF_STATE_DIM};
use nordic_gnss::ionosphere::{klobuchar_delay_l1_m, KlobucharParams};
use nordic_gnss::types::AzEl;
use nordic_gnss::metrics::rmse;
use nordic_gnss::orbit::{compute_satellite_state, solve_kepler};
use nordic_gnss::rinex::{
    parse_navigation_str, parse_observation_str, parse_rinex_float, ObservationEpoch,
    SatelliteObservation,
};
use nordic_gnss::solver::invert_4x4;
use nordic_gnss::time::{wrap_week_diff, GpsTime};
use nordic_gnss::troposphere::{
    cn0_variance_m2, cn0_weight, combined_variance_m2, elevation_weight, passes_cn0_mask,
    saastamoinen_delay,
};
use nordic_gnss::types::{Geodetic, Vec3};

const SEED_OBS_FUZZ: u64 = 0xF00D_0001_CAFE_BABE;
const SEED_NAV_FUZZ: u64 = 0xF00D_0002_DEAD_BEEF;
const SEED_FLOAT_FUZZ: u64 = 0xF00D_0003_1337_C0DE;

const MUTATION_TRIALS: usize = 3_000;
const RANDOM_STRING_TRIALS: usize = 3_000;
const FLOAT_FUZZ_TRIALS: usize = 20_000;

const BASE_OBS: &str = concat!(
    "     4.01           OBSERVATION DATA    M                   RINEX VERSION / TYPE\n",
    "  3149785.9652   598260.8822  5495348.4927                  APPROX POSITION XYZ \n",
    "        5.4960        0.0130        0.0170                  ANTENNA: DELTA H/E/N\n",
    "  2026    12    27    19    00   32.0000000     GPS         TIME OF FIRST OBS   \n",
    "G    5 C1C C2W D1C S1C C5Q                                  SYS / # / OBS TYPES \n",
    "                                                            END OF HEADER       \n",
    "> 2026 12 27 19 00 32.5943609  0  3\n",
    "G07  24923161.77326  24923170.11226     -1898.65026        40.80026  24923165.00124\n",
    "R09  21568823.18326  21568825.00026      3530.61926        38.10026\n",
    "G12  23229447.35725  23229451.80025      3684.75325        35.30025\n",
);

const BASE_NAV: &str = concat!(
    "     3.05           N: GNSS NAV DATA    M: Mixed            RINEX VERSION / TYPE\n",
    "                                                            END OF HEADER       \n",
    "R01 2026 12 20 00 15 00-1.000000000000D-04 0.000000000000D+00 0.000000000000D+00\n",
    "     1.000000000000D+04 0.000000000000D+00 0.000000000000D+00 0.000000000000D+00\n",
    "     2.000000000000D+04 0.000000000000D+00 0.000000000000D+00 0.000000000000D+00\n",
    "     1.500000000000D+04 0.000000000000D+00 0.000000000000D+00 0.000000000000D+00\n",
    "     0.000000000000D+00 1.000000000000D+00 0.000000000000D+00 0.000000000000D+00\n",
    "G12 2026 12 20 00 00 00-1.500000000000D-04 2.000000000000D-12 0.000000000000D+00\n",
    "     5.200000000000D+01 1.000000000000D+01 4.500000000000D-09 1.000000000000D+00\n",
    "     1.000000000000D-06 1.000000000000D-02 2.000000000000D-06 5.153795890810D+03\n",
    "     0.000000000000D+00 1.000000000000D-07 5.000000000000D-01-1.000000000000D-07\n",
    "     9.600000000000D-01 2.000000000000D+02 3.000000000000D-01-8.000000000000D-09\n",
    "     1.000000000000D-10 1.000000000000D+00 2.450000000000D+03 0.000000000000D+00\n",
    "     2.000000000000D+00 0.000000000000D+00-5.000000000000D-09 5.200000000000D+01\n",
    "     0.000000000000D+00\n",
);

const POISON_TOKENS: [&str; 18] = [
    "NaN",
    "-NaN",
    "inf",
    "-inf",
    "1D+999",
    "1d-999",
    "1e308",
    "1e-324",
    "-0.0",
    "99999999999999999999",
    "-999999",
    "++1.2",
    "1.2.3",
    "   ",
    "GLO",
    "BDT",
    "R01",
    "æøåж中🛰",
];

const FUZZ_CHARS: [char; 30] = [
    '0', '1', '2', '9', '-', '+', '.', ' ', '\t', '\r', '\n', 'D', 'd', 'E', 'e', 'G', 'R', 'C',
    'S', '>', 'X', '\0', '\x07', 'a', 'N', 'æ', 'ø', 'å', 'ж', '中',
];

fn assert_obs_invariants(input: &str) {
    if let Ok(obs) = parse_observation_str(input) {
        for epoch in &obs.epochs {
            for sat in &epoch.observations {
                assert!((1..=32).contains(&sat.prn), "invalid PRN {}", sat.prn);
                assert!(
                    sat.pseudorange_c1c_m.is_finite() && sat.pseudorange_c1c_m > 0.0,
                    "invalid C1C {}",
                    sat.pseudorange_c1c_m
                );
                if let Some(l2) = sat.pseudorange_l2_m {
                    assert!(l2.is_finite() && l2 > 0.0, "invalid L2 {l2}");
                }
                if let Some(d1) = sat.doppler_d1c_hz {
                    assert!(d1.is_finite(), "non-finite D1C {d1}");
                }
                if let Some(s1) = sat.snr_s1c_dbhz {
                    assert!(s1.is_finite() && s1 > 0.0, "invalid S1C {s1}");
                }
            }
        }
    }
}

fn mutate_rinex(base: &str, rng: &mut DeterministicRng) -> String {
    let mut lines: Vec<String> = base.lines().map(String::from).collect();
    if lines.is_empty() {
        return String::new();
    }

    let ops = 1 + rng.next_usize(6);
    for _ in 0..ops {
        if lines.is_empty() {
            break;
        }
        match rng.next_usize(6) {
            // 0: Inject a poisoned token into a random line.
            0 => {
                let idx = rng.next_usize(lines.len());
                let token = POISON_TOKENS[rng.next_usize(POISON_TOKENS.len())];
                let chars: Vec<char> = lines[idx].chars().collect();
                let pos = if chars.is_empty() { 0 } else { rng.next_usize(chars.len()) };
                let mut mutated: String = chars[..pos].iter().collect();
                mutated.push_str(token);
                if pos < chars.len() {
                    mutated.extend(chars[pos..].iter());
                }
                lines[idx] = mutated;
            }
            // 1: Truncate a random line at a random character boundary.
            1 => {
                let idx = rng.next_usize(lines.len());
                let chars: Vec<char> = lines[idx].chars().collect();
                if !chars.is_empty() {
                    let cut = rng.next_usize(chars.len());
                    lines[idx] = chars[..cut].iter().collect();
                }
            }
            // 2: Duplicate a random line (headers, END OF HEADER, epoch headers, nav lines).
            2 => {
                let idx = rng.next_usize(lines.len());
                let copy = lines[idx].clone();
                lines.insert(idx, copy);
            }
            // 3: Delete a random line.
            3 => {
                let idx = rng.next_usize(lines.len());
                lines.remove(idx);
            }
            // 4: Swap two lines.
            4 => {
                let a = rng.next_usize(lines.len());
                let b = rng.next_usize(lines.len());
                lines.swap(a, b);
            }
            // 5: Flip the leading constellation/prefix character.
            _ => {
                let idx = rng.next_usize(lines.len());
                let prefix = FUZZ_CHARS[rng.next_usize(FUZZ_CHARS.len())];
                let mut rest = lines[idx].chars();
                let _ = rest.next();
                let mut replaced = String::new();
                replaced.push(prefix);
                replaced.extend(rest);
                lines[idx] = replaced;
            }
        }
    }

    let sep = if (rng.next_u64() & 1) == 0 { "\n" } else { "\r\n" };
    lines.join(sep)
}

fn random_string(rng: &mut DeterministicRng, max_len: usize) -> String {
    let len = rng.next_usize(max_len);
    let mut s = String::with_capacity(len);
    for _ in 0..len {
        s.push(FUZZ_CHARS[rng.next_usize(FUZZ_CHARS.len())]);
    }
    s
}

#[test]
fn fuzz_observation_parser_truncation_mutations_and_garbage() {
    // 1. Truncate valid observation file at every single character boundary.
    let chars: Vec<char> = BASE_OBS.chars().collect();
    for cut in 0..=chars.len() {
        let prefix: String = chars[..cut].iter().collect();
        assert_obs_invariants(&prefix);
    }

    // 2. Malformed observation cases: non-GPS satellites, oversized record_count,
    //    out-of-range PRN, unsupported versions, missing END OF HEADER.
    let malformed_cases = [
        BASE_OBS.replace("G07", "R07").replace("G12", "R12"),
        BASE_OBS.replace("  0  3", "  0 999999999"),
        BASE_OBS.replace("  0  3", "  0 -5"),
        BASE_OBS.replace("G07", "G99"),
        BASE_OBS.replace("G07", "G00"),
        BASE_OBS.replace("G07", "G-1"),
        BASE_OBS.replace("4.01", "5.00"),
        BASE_OBS.replace("4.01", "NaN "),
        BASE_OBS.replace("GPS", "GLO"),
        BASE_OBS.replace("GPS", "BDT"),
        BASE_OBS.replace("END OF HEADER", "NOT AN HEADER"),
    ];
    for case in &malformed_cases {
        assert_obs_invariants(case);
    }

    // 3. Structural and token mutations.
    let mut rng = DeterministicRng::from_seed(SEED_OBS_FUZZ);
    for _ in 0..MUTATION_TRIALS {
        let mutated = mutate_rinex(BASE_OBS, &mut rng);
        assert_obs_invariants(&mutated);
    }

    // 4. Pure random ASCII/control/UTF-8 garbage.
    for _ in 0..RANDOM_STRING_TRIALS {
        let garbage = random_string(&mut rng, 260);
        assert_obs_invariants(&garbage);
    }
}

#[test]
fn fuzz_navigation_parser_and_orbit_handoff() {
    let probe_time = GpsTime::new(2450, 0.0).unwrap();

    let check_nav = |input: &str| {
        if let Ok(ephs) = parse_navigation_str(input) {
            // Passing any parsed ephemeris into orbit propagation may return Err, never panic.
            for eph in &ephs {
                let _ = compute_satellite_state(eph, probe_time, 22_000_000.0);
            }
        }
    };

    // 1. Truncate valid multi-GNSS RINEX 3.05 nav file at every character boundary.
    let chars: Vec<char> = BASE_NAV.chars().collect();
    for cut in 0..=chars.len() {
        let prefix: String = chars[..cut].iter().collect();
        check_nav(&prefix);
    }

    // 2. Malformed navigation cases: non-GPS constellation, overflow GPS week, huge SV health, bad sqrt(A).
    let malformed_cases = [
        BASE_NAV.replace("G12", "R12"),
        BASE_NAV.replace("5.153795890810D+03", "9.999999999999D+99"),
        BASE_NAV.replace("2.450000000000D+03", "9.999999999999D+15"),
        BASE_NAV.replace("0.000000000000D+00 2.450000000000D+03", "1.000000000000D+20 2.450000000000D+03"),
        BASE_NAV.replace("1.000000000000D-02", "9.999999999999D+00"),
        BASE_NAV.replace("3.05", "4.01"),
        BASE_NAV.replace("3.05", "2.11"),
    ];
    for case in &malformed_cases {
        check_nav(case);
    }

    // 3. Structural and token mutations.
    let mut rng = DeterministicRng::from_seed(SEED_NAV_FUZZ);
    for _ in 0..MUTATION_TRIALS {
        let mutated = mutate_rinex(BASE_NAV, &mut rng);
        check_nav(&mutated);
    }

    // 4. Pure random ASCII/control/UTF-8 garbage.
    for _ in 0..RANDOM_STRING_TRIALS {
        let garbage = random_string(&mut rng, 320);
        check_nav(&garbage);
    }
}

#[test]
fn fuzz_rinex_float_never_panics_or_returns_nonfinite() {
    let mut rng = DeterministicRng::from_seed(SEED_FLOAT_FUZZ);

    for token in POISON_TOKENS {
        if let Some(v) = parse_rinex_float(token) {
            assert!(v.is_finite(), "non-finite float returned for '{token}': {v}");
        }
    }

    for _ in 0..FLOAT_FUZZ_TRIALS {
        let raw = random_string(&mut rng, 28);
        if let Some(v) = parse_rinex_float(&raw) {
            assert!(v.is_finite(), "non-finite float returned for '{raw}': {v}");
        }
    }
}

#[test]
fn fuzz_locale_bom_rtl_leap_second_and_control_bytes() {
    let malformed_obs = [
        // UTF-8 BOM at byte 0 before version / header
        format!("\u{FEFF}{BASE_OBS}"),
        // European/Polish/Norwegian decimal comma instead of dot
        BASE_OBS.replace('.', ","),
        // Leap second 60.0 and invalid timezone/calendar times
        BASE_OBS.replace("19 00 32.5943609", "23 59 60.0000000"),
        BASE_OBS.replace("2026 12 27 19 00 32.5943609", "2026 02 29 25 99 99.9999999"),
        BASE_OBS.replace("2026 12 27", "0000 00 00"),
        BASE_OBS.replace("2026 12 27", "-2026 12 27"),
        // Non-GPS timezone labels in TIME OF FIRST OBS
        BASE_OBS.replace("GPS", "UTC"),
        BASE_OBS.replace("GPS", "TAI"),
        BASE_OBS.replace("GPS", "CET"),
        // Zero-width space, RTL override, full-width digits, and embedded NUL bytes
        BASE_OBS.replace("G07", "\u{200B}G07"),
        BASE_OBS.replace("G07", "\u{202E}G07"),
        BASE_OBS.replace("24923161", "２４９２３１６１"),
        BASE_OBS.replace(' ', "\0"),
        // Lone CR line endings
        BASE_OBS.replace('\n', "\r"),
    ];

    for case in &malformed_obs {
        assert_obs_invariants(case);
    }

    // Decimal comma and full-width digits must never parse as valid RINEX floats.
    for raw in ["24923161,773", "1,5e3", "２４９.５", "\u{FEFF}1.0", "1\0.0", "1\u{200B}2"] {
        assert_eq!(parse_rinex_float(raw), None, "unexpectedly parsed '{raw}'");
    }
}

#[test]
fn fuzz_bit_level_ieee754_extremes_on_math_core() {
    let bit_patterns: [u64; 14] = [
        0x0000_0000_0000_0000, // +0.0
        0x8000_0000_0000_0000, // -0.0
        0x0000_0000_0000_0001, // smallest positive subnormal
        0x8000_0000_0000_0001, // smallest negative subnormal
        0x0010_0000_0000_0000, // MIN_POSITIVE
        0x7FEF_FFFF_FFFF_FFFF, // f64::MAX
        0xFFEF_FFFF_FFFF_FFFF, // f64::MIN
        0x7FF0_0000_0000_0000, // +inf
        0xFFF0_0000_0000_0000, // -inf
        0x7FF8_0000_0000_0000, // quiet +NaN
        0x7FF8_0000_0000_0001, // tagged NaN payload
        0xFFF8_0000_0000_0000, // negative quiet NaN
        0x3CB0_0000_0000_0000, // f64::EPSILON
        0x43E0_0000_0000_0000, // 2^63
    ];

    for &bits in &bit_patterns {
        let x = f64::from_bits(bits);
        let v = Vec3::new(x, x, x);
        let g = Geodetic::new(x, x, x);

        if let Ok(w) = wrap_week_diff(x) {
            assert!(w.is_finite(), "wrap_week_diff returned non-finite for bits={bits:#x}");
        }
        if let Ok(e_k) = solve_kepler(x, x) {
            assert!(e_k.is_finite(), "solve_kepler returned non-finite for bits={bits:#x}");
        }
        if let Ok(p) = geodetic_to_ecef(g) {
            assert!(p.is_finite(), "geodetic_to_ecef returned non-finite for bits={bits:#x}");
        }
        if let Ok(geo) = ecef_to_geodetic(v) {
            assert!(
                geo.lat_rad.is_finite() && geo.lon_rad.is_finite() && geo.height_m.is_finite(),
                "ecef_to_geodetic returned non-finite for bits={bits:#x}"
            );
        }
        if let Ok(rot) = apply_sagnac_rotation(v, x) {
            assert!(rot.is_finite(), "apply_sagnac_rotation returned non-finite for bits={bits:#x}");
        }
        if let Ok(dt) = relativistic_clock_correction(x, x, x) {
            assert!(dt.is_finite(), "relativistic_clock_correction returned non-finite for bits={bits:#x}");
        }
        if let Ok(p_if) = ionosphere_free_pseudorange(x, x) {
            assert!(p_if.is_finite() && p_if > 0.0, "ionosphere_free_pseudorange invalid for bits={bits:#x}");
        }
        if let Ok(d) = saastamoinen_delay(g, x) {
            assert!(d.is_finite() && d >= 0.0, "saastamoinen_delay invalid for bits={bits:#x}");
        }
        if let Ok(w) = elevation_weight(x) {
            assert!(w.is_finite() && w > 0.0 && w <= 1.0, "elevation_weight invalid for bits={bits:#x}");
        }
        if let Ok(v) = cn0_variance_m2(x) {
            assert!(v.is_finite() && v > 0.0, "cn0_variance_m2 invalid for bits={bits:#x}");
        }
        if let Ok(w) = cn0_weight(x) {
            assert!(w.is_finite() && w > 0.0, "cn0_weight invalid for bits={bits:#x}");
        }
        if let Ok(cv) = combined_variance_m2(x, x) {
            assert!(cv.is_finite() && cv > 0.0, "combined_variance_m2 invalid for bits={bits:#x}");
        }
        let _ = passes_cn0_mask(x, x);
        if let Ok(r) = rmse(&[x, -x]) {
            assert!(r.is_finite() && r >= 0.0, "rmse invalid for bits={bits:#x}");
        }
        let m = [[x; 4]; 4];
        if let Ok(inv) = invert_4x4(m) {
            for row in inv {
                for val in row {
                    assert!(val.is_finite(), "invert_4x4 returned non-finite for bits={bits:#x}");
                }
            }
        }
        if let Ok(rr) = doppler_to_range_rate_mps(x, x) {
            assert!(rr.is_finite(), "doppler_to_range_rate_mps returned non-finite for bits={bits:#x}");
        }
        if let Ok(sol) = solve_doppler_velocity(&[], &[x], v, &DopplerConfig::full()) {
            assert!(sol.velocity_ecef_mps.is_finite() && sol.clock_drift_mps.is_finite());
        }
        if let Ok(kp) = KlobucharParams::new([x, -x, x, -x], [x, x, -x, x]) {
            if let Ok(d) = klobuchar_delay_l1_m(g, AzEl::new(x, x), x, &kp) {
                assert!(
                    d.is_finite() && d >= 0.0,
                    "klobuchar_delay_l1_m invalid for bits={bits:#x}"
                );
            }
        }
    }
}

#[test]
fn fuzz_ekf_ieee754_extremes_and_bad_measurements() {
    let patterns: [u64; 18] = [
        0x0000_0000_0000_0000,
        0x8000_0000_0000_0000,
        0x0000_0000_0000_0001,
        0x8000_0000_0000_0001,
        0x000F_FFFF_FFFF_FFFF,
        0x0010_0000_0000_0000,
        0x3CB0_0000_0000_0000,
        0x7FEF_FFFF_FFFF_FFFF,
        0xFFEF_FFFF_FFFF_FFFF,
        0x7FF0_0000_0000_0000,
        0xFFF0_0000_0000_0000,
        0x7FF8_0000_0000_0000,
        0xFFF8_0000_0000_0001,
        0x7FF8_DEAD_BEEF_CAFE,
        (-1.0_f64).to_bits(),
        (-1e9_f64).to_bits(),
        1e9_f64.to_bits(),
        1e-300_f64.to_bits(),
    ];

    let base_pos = geodetic_to_ecef(Geodetic::from_degrees(59.9139, 10.7522, 50.0)).unwrap();
    let t0 = GpsTime::from_parts(2450, 1000, 0.0).unwrap();

    for bits in patterns {
        let x = f64::from_bits(bits);
        let bad_cfg = EkfConfig {
            accel_psd_m2_per_s3: x,
            pseudorange_sigma_m: x,
            doppler_sigma_mps: x,
            elevation_mask_deg: x,
            ..EkfConfig::dynamic()
        };
        let _ = bad_cfg.validate();

        let v = Vec3::new(x, -x, x);
        if let Ok(ekf) = Ekf::new(v, v, x, -x, t0, EkfConfig::dynamic()) {
            assert!(ekf.state().iter().all(|s| s.is_finite()));
            assert!(ekf.covariance().iter().all(|row| row.iter().all(|c| c.is_finite())));
        }

        let mut ekf = Ekf::new(base_pos, Vec3::zero(), 0.0, 0.0, t0, EkfConfig::dynamic()).unwrap();
        let h = [x; EKF_STATE_DIM];
        if ekf.update_scalar(h, x, x).is_ok() {
            assert!(ekf.state().iter().all(|s| s.is_finite()));
            assert!(ekf.covariance().iter().all(|row| row.iter().all(|c| c.is_finite() && !c.is_nan())));
        }
    }
}

#[test]
fn fuzz_ekf_step_corrupt_epochs() {
    let mut rng = DeterministicRng::from_seed(0xE1F0_F00D_2026_1228);
    let base_pos = geodetic_to_ecef(Geodetic::from_degrees(59.9139, 10.7522, 50.0)).unwrap();
    let t0 = GpsTime::from_parts(2450, 1000, 0.0).unwrap();
    let nav = parse_navigation_str(BASE_NAV).unwrap_or_default();

    let bad_vals = [
        f64::NAN,
        f64::INFINITY,
        f64::NEG_INFINITY,
        0.0,
        -0.0,
        -1.0,
        -22_000_000.0,
        1e-300,
        1e9,
        1e20,
    ];

    let mut ekf = Ekf::new(base_pos, Vec3::zero(), 0.0, 0.0, t0, EkfConfig::dynamic()).unwrap();
    for (k, &val) in bad_vals.iter().enumerate() {
        let before = ekf.clone();
        let observations = vec![
            SatelliteObservation {
                prn: 1,
                pseudorange_c1c_m: val,
                pseudorange_l2_m: Some(-val),
                doppler_d1c_hz: Some(val),
                snr_s1c_dbhz: Some(val),
            },
            SatelliteObservation {
                prn: 32,
                pseudorange_c1c_m: -val,
                pseudorange_l2_m: None,
                doppler_d1c_hz: Some(1e9),
                snr_s1c_dbhz: None,
            },
        ];
        let epoch = ObservationEpoch {
            time: t0.add_seconds((k + 1) as f64).unwrap(),
            epoch_flag: 0,
            observations,
        };
        match ekf.step(&epoch, &nav) {
            Ok(out) => {
                assert!(out.pos_ecef_m.is_finite());
                assert!(out.vel_ecef_mps.is_finite());
                assert!(out.clock_bias_m.is_finite());
                assert!(out.clock_drift_mps.is_finite());
                assert_covariance_axioms(&out.covariance, &mut rng);
            }
            Err(_) => {
                assert_eq!(ekf, before);
            }
        }
    }
}
