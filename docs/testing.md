# Testing

## Scope

A positioning engine can produce plausible-looking coordinates while containing serious math bugs. A flipped sign in Earth rotation, an unguarded division near the poles, a stale ephemeris after a satellite outage, or a silent `NaN` in a covariance matrix can shift a solution by meters or kilometers without crashing the program.

In navigation software, passing a handful of sample files is not enough. Testing exists to prove three separate things:
- internal equations obey mathematical and physical laws,
- known edge cases and singularities fail loudly instead of silently corrupting output,
- malformed external data can never panic the parser or poison downstream math.

## Layers

The test suite is split by role rather than by project phase so it scales cleanly as new modules are added.

### Debug contracts

Lightweight `requires!` and `ensures!` macros active in debug and `cargo test` builds, compiled away completely in `--release`. They guard internal invariants at runtime inside every math module: canonical GPS time, right-handed `SO(3)` rotation matrices, Kepler residual bounds, norm preservation under Sagnac rotation, non-negative tropospheric delay, backward stability of `4x4` matrix inversion, and DOP identities.

External input validation always uses explicit `Result::Err` so it stays active in `--release`.

### Regressions

Pins down exact known boundary conditions and past bugs that random sampling would almost never hit:
- polar latitudes and Earth center singularity,
- `T = 38.45 K` troposphere pole and `-1500 m` height bound,
- GPS week rollovers, leap-year rules, and New Year midnight boundaries,
- ephemeris health integrity and exact `-7200 s` validity boundary,
- `ANTENNA: DELTA H/E/N`, `T_GD` handling in L1 vs. L1/L2 IF, and missing L2 fallback,
- near-coplanar geometries caught by the `PDOP` guard,
- RINEX `3.05` / `4.01` parsing, `epoch_flag == 1`, rejected time systems, and UTF-8 safety.

### Property-based invariants

Uses a deterministic `Xoshiro256++` PRNG (`tests/common/mod.rs`) to verify continuous mathematical and physical laws across tens of thousands of reproducible random scenarios:
- `geodetic <-> ecef` and `ecef <-> enu` round-trips and rotation orthogonality,
- GPS time arithmetic reversibility, Kepler convergence, and analytical velocity vs. finite differences,
- Sagnac rotation composition, relativistic odd symmetry, exact `1/f^2` ionospheric cancellation, and troposphere monotonicity,
- zero-noise WLS round-trips from `(0, 0, 0)` and weighted least-squares orthogonality `H^T W r ≈ 0`,
- trace invariance of `compute_dop` across random positive-definite covariance matrices.

Sampling uses a 50/50 stratified strategy: half uniform across the full domain, half clustered in narrow bands around branch points and singularities (`±45°`, `±90°`, `±180°`, week boundaries, `28.9 km` / `38.4 km` / `44.3 km` atmosphere cutoffs, and ephemeris age edges).

### Fuzzing

Feeds truncated, mutated, and malformed text inputs into the RINEX parsers plus extreme IEEE-754 bit patterns (`+0.0`, `-0.0`, subnormals, `f64::MAX`, `±inf`, quiet and tagged `NaN`) directly into core math functions. Checks that parsers never panic, reject non-standard encodings (decimal commas, BOM, RTL overrides, embedded NUL bytes), and never leak invalid values into downstream equations.

### Integration tests

End-to-end checks on the committed 2-hour RINEX samples in `data/samples/` verify SPP, Doppler, and EKF accuracy without requiring external downloads. Full 24-hour verification tests read from `data/raw/` and are marked `#[ignore]`.

### Mutation testing

We run `cargo-mutants` locally on core math modules to verify that the test suite actually catches injected faults such as flipped signs, changed boundary comparisons, or removed validation checks. Any surviving mutant exposes a concrete gap in assertions that passing tests alone would not reveal.

## Commands

```bash
cargo test
cargo test --test invariants
cargo test --test regressions
cargo test --test fuzzing
cargo test --release --test integration -- --ignored --nocapture
cargo mutants -f src/ionosphere.rs --no-shuffle --output target/mutants-iono
```
