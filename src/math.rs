//! The elementary functions the model uses, called by name.
//!
//! Under the `libm` feature the crate is `no_std` and `x.sin()` resolves to `num_traits::Float`.
//! num-traits chooses its `Float` implementation for `f64` by its own features: with
//! `num-traits/std` it forwards to `std`'s `f64::sin`, the platform's C library (glibc, the UCRT,
//! Apple's libm), and only without it does it call `libm`. Cargo unifies features, so any crate in
//! the build that enables `num-traits/std` (nalgebra and criterion do) silently moved the
//! propagator off `libm`, and its results then differed in the last bits between platforms and
//! from a build without that crate. These functions call `libm` directly under the `libm` feature,
//! and `std`'s methods under the `std` feature, as before.

#[cfg(feature = "libm")]
pub(crate) use libm::{atan2, cos, pow as powf, sin};

#[cfg(not(feature = "libm"))]
#[inline]
pub(crate) fn sin(x: f64) -> f64 {
    x.sin()
}

#[cfg(not(feature = "libm"))]
#[inline]
pub(crate) fn cos(x: f64) -> f64 {
    x.cos()
}

#[cfg(not(feature = "libm"))]
#[inline]
pub(crate) fn atan2(y: f64, x: f64) -> f64 {
    y.atan2(x)
}

#[cfg(not(feature = "libm"))]
#[inline]
pub(crate) fn powf(x: f64, y: f64) -> f64 {
    x.powf(y)
}

/// `x` to the integer power `n`, by the product chain num-traits runs without `std`: the reciprocal
/// first for a negative `n`, then binary powering. `libm` has no `powi`.
#[cfg(feature = "libm")]
#[inline]
pub(crate) fn powi(x: f64, n: i32) -> f64 {
    let mut base = if n < 0 { 1.0 / x } else { x };
    let mut bits = n.unsigned_abs();
    let mut product = 1.0;
    loop {
        if bits & 1 == 1 {
            product *= base;
        }
        bits >>= 1;
        if bits == 0 {
            break;
        }
        base *= base;
    }
    product
}

#[cfg(not(feature = "libm"))]
#[inline]
pub(crate) fn powi(x: f64, n: i32) -> f64 {
    x.powi(n)
}

#[cfg(all(test, feature = "libm"))]
mod tests {
    /// Position and velocity bits at `minutes` past the epoch of a two-line element set.
    fn state(line1: &[u8], line2: &[u8], minutes: f64) -> [u64; 6] {
        #[cfg(feature = "alloc")]
        let elements = crate::Elements::from_tle(None, line1, line2).unwrap();
        #[cfg(not(feature = "alloc"))]
        let elements = crate::Elements::from_tle(line1, line2).unwrap();
        let prediction = crate::Constants::from_elements(&elements)
            .unwrap()
            .propagate(crate::MinutesSinceEpoch(minutes))
            .unwrap();
        let [x, y, z] = prediction.position;
        let [vx, vy, vz] = prediction.velocity;
        [x, y, z, vx, vy, vz].map(f64::to_bits)
    }

    /// The expected bits are what sgp4 2.4.0 returns when built with `default-features = false,
    /// features = ["libm"]` and nothing else in the build enables `num-traits/std`. A test build
    /// links `std`, and criterion enables `num-traits/std` through plotters, so before `math` these
    /// states came from the platform's C library and differed in the last bits: 260 of the 666
    /// states of `tests/test_cases.toml` on x86_64 glibc.
    #[test]
    fn the_libm_feature_computes_with_libm() {
        let near_earth = (
            b"1 00005U 58002B   00179.78495062  .00000023  00000-0  28098-4 0  4753",
            b"2 00005  34.2682 348.7242 1859667 331.7664  19.3264 10.82419157413667",
        );
        let deep_space = (
            b"1 08195U 75081A   06176.33215444  .00000099  00000-0  11873-3 0   813",
            b"2 08195  64.1586 279.0717 6877146 264.7651  20.2257  2.00491383225656",
        );
        assert_eq!(
            state(near_earth.0, near_earth.1, 720.0),
            [
                0xc0bbde95d4c8134b,
                0x40b983b247865ee6,
                0x40a9789039789cf5,
                0xc0107485c525638c,
                0xc0074b9b142163fc,
                0xc0047565fb4dc6f1,
            ]
        );
        assert_eq!(
            state(deep_space.0, deep_space.1, 0.0),
            [
                0x40a25bd994042a51,
                0xc0cce0f74b056db4,
                0x3fb5aba60a53b0a7,
                0x4005c59c040410d0,
                0xc00a0dec21ca3ab3,
                0x4011fe6293353974,
            ]
        );
        assert_eq!(
            state(deep_space.0, deep_space.1, 360.0),
            [
                0x40d2a453b8b204ce,
                0x40a847c8219af6b2,
                0x40e382c554f6f4db,
                0xbfda42794972db37,
                0x3ffa3ec8828a410a,
                0xbfd3a3d14b8a077f,
            ]
        );
    }
}
