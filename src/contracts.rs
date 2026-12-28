//! Debug-only contract macros for internal mathematical invariants.

/// Checks a precondition in debug and test builds.
#[macro_export]
macro_rules! requires {
    ($cond:expr) => {
        debug_assert!($cond, "[contract::requires] {}", stringify!($cond));
    };
    ($cond:expr, $($arg:tt)+) => {
        debug_assert!($cond, "[contract::requires] {}", format_args!($($arg)+));
    };
}

/// Checks a postcondition or invariant in debug and test builds.
#[macro_export]
macro_rules! ensures {
    ($cond:expr) => {
        debug_assert!($cond, "[contract::ensures] {}", stringify!($cond));
    };
    ($cond:expr, $($arg:tt)+) => {
        debug_assert!($cond, "[contract::ensures] {}", format_args!($($arg)+));
    };
}
