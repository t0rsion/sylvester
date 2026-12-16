//! Field context for the F4 engine (design section 4).
//!
//! [`Small31`] delays modular reduction until it reads a lane. An
//! addition that carries across `2^64` adds the residue of `2^64`.

/// The exclusive upper bound on a modulus, 2^31.
///
/// `PolynomialRing::prime_field` accepts `2 <= p <= 2^31 - 1`, so every
/// prime the crate supports fits the kernel.
pub(crate) const MODULUS_LIMIT: u64 = 1 << 31;

/// The high 64 bits of a 64-by-64 bit product.
///
/// The `u128` multiply is one widening machine multiply. The pivot application
/// uses `u64` products.
#[inline]
const fn mulhi(a: u64, b: u64) -> u64 {
    (((a as u128) * (b as u128)) >> 64) as u64
}

/// Extended Euclid, the inverse of `a` modulo `p`.
fn inverse(a: u32, p: u32) -> u32 {
    debug_assert!(a != 0 && a < p, "the value must be in 1 ..= p - 1");
    let (mut r, mut new_r) = (p as i64, a as i64);
    let (mut t, mut new_t) = (0i64, 1i64);
    while new_r != 0 {
        let q = r / new_r;
        (r, new_r) = (new_r, r - q * new_r);
        (t, new_t) = (new_t, t - q * new_t);
    }
    debug_assert_eq!(r, 1, "the modulus must be prime");
    if t < 0 {
        (t + p as i64) as u32
    } else {
        t as u32
    }
}

/// The field kernel for a prime below 2^31.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Small31 {
    p: u32,
    p64: u64,
    /// Barrett's multiplier, `floor(2^64 / p)`.
    mu: u64,
    /// The residue of the value discarded by a `u64` carry.
    radix: u64,
}

impl Small31 {
    pub(crate) fn is_binary(&self) -> bool {
        self.p == 2
    }

    /// Build the context for the modulus `p`, with `2 <= p < 2^31`.
    pub(crate) fn new(p: u32) -> Self {
        assert!(p >= 2, "the modulus must be at least 2");
        assert!((p as u64) < MODULUS_LIMIT, "the modulus must be below 2^31");
        let p64 = p as u64;
        Self {
            p,
            p64,
            mu: ((1u128 << 64) / p64 as u128) as u64,
            radix: ((1u128 << 64) % p64 as u128) as u64,
        }
    }

    #[inline]
    pub(super) fn add_product(&self, lane: &mut u64, value: u32, factor: u64) {
        debug_assert!(value < self.p, "a coefficient is below p");
        let product = u64::from(value) * factor;
        let (sum, carry) = lane.overflowing_add(product);
        // A carry leaves sum below product, so adding radix < p fits.
        *lane = sum + if carry { self.radix } else { 0 };
    }

    /// Add `factor * vals[k]` into lane `cols[k]`, for every `k`.
    ///
    /// `cols` and `vals` have the same length. Column indices increase
    /// strictly and are below `acc.len()`. `factor` and each value are
    /// below `p`.
    #[inline]
    pub(crate) fn axpy(&self, acc: &mut [u64], cols: &[u32], vals: &[u32], factor: u32) {
        self.axpy_rows(acc.as_chunks_mut::<1>().0, cols, vals, [factor]);
    }

    #[inline]
    #[cfg(test)]
    pub(crate) fn add(&self, a: u32, b: u32) -> u32 {
        debug_assert!(a < self.p && b < self.p, "both terms are below p");
        // p < 2^31 keeps the sum inside u32.
        let s = a + b;
        if s >= self.p { s - self.p } else { s }
    }

    #[inline]
    pub(crate) fn sub(&self, a: u32, b: u32) -> u32 {
        debug_assert!(a < self.p && b < self.p, "both terms are below p");
        // a + (p - b) is at most 2p - 1, which is inside u32.
        let d = a + (self.p - b);
        if d >= self.p { d - self.p } else { d }
    }

    #[inline]
    pub(crate) fn reduce_acc(&self, acc: u64) -> u32 {
        // mu = floor(2^64 / p) makes q either floor(acc / p) or one less,
        // so r is below 2p and one correction is enough. q * p is at most
        // acc, so it does not overflow.
        let q = mulhi(acc, self.mu);
        let r = acc - q * self.p64;
        let r = if r >= self.p64 { r - self.p64 } else { r };
        debug_assert!(r < self.p64, "Barrett left a value at or above p");
        r as u32
    }

    pub(crate) fn inv(&self, a: u32) -> u32 {
        inverse(a, self.p)
    }

    /// Apply a pivot tail to the rows of a tile.
    #[inline]
    pub(crate) fn axpy_rows<const N: usize>(
        &self,
        acc: &mut [[u64; N]],
        cols: &[u32],
        vals: &[u32],
        factors: [u32; N],
    ) {
        debug_assert_eq!(cols.len(), vals.len(), "a row has one column per value");
        debug_assert!(factors.iter().all(|&factor| factor < self.p));
        debug_assert!(
            cols.windows(2).all(|pair| pair[0] < pair[1]),
            "column indices are strictly increasing"
        );
        let factors = factors.map(u64::from);
        for (&col, &value) in cols.iter().zip(vals) {
            for (lane, factor) in acc[col as usize].iter_mut().zip(factors) {
                self.add_product(lane, value, factor);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const BENCH_P: u32 = 1073741827;

    #[test]
    fn mulhi_matches_the_u128_product() {
        let cases = [
            (0u64, 0u64),
            (1, u64::MAX),
            (u64::MAX, u64::MAX),
            (1 << 63, 3),
            (0x0123_4567_89ab_cdef, 0xfedc_ba98_7654_3210),
        ];
        for (a, b) in cases {
            let want = ((a as u128 * b as u128) >> 64) as u64;
            assert_eq!(mulhi(a, b), want, "a = {a}, b = {b}");
        }
    }

    #[test]
    fn barrett_multiplier_is_the_floor_of_two_to_the_64() {
        for p in [2u32, 3, 7, 65521, 1 << 30, BENCH_P, (1 << 31) - 1] {
            let ctx = Small31::new(p);
            assert_eq!(ctx.mu, ((1u128 << 64) / p as u128) as u64, "p = {p}");
        }
    }

    #[test]
    fn reduce_acc_covers_the_boundary_values() {
        for p in [2u32, 3, 97, 65521, BENCH_P, (1 << 31) - 1] {
            let ctx = Small31::new(p);
            let p64 = p as u64;
            assert_eq!(ctx.reduce_acc(2 * (p64 - 1)), ctx.add(p - 1, p - 1));
            for x in [0, 1, p64 - 1, p64, p64 + 1, 2 * p64 - 1, 1 << 32, u64::MAX] {
                assert_eq!(ctx.reduce_acc(x) as u64, x % p64, "p = {p}, x = {x}");
            }
        }
    }

    #[test]
    fn axpy_matches_wide_arithmetic_across_carries() {
        for p in [2u32, 3, 97, 65521, BENCH_P, (1 << 31) - 1] {
            let field = Small31::new(p);
            for start in [0, u64::MAX / 2, u64::MAX - 1, u64::MAX] {
                let mut acc = [0, start];
                let mut expected = u128::from(start);
                for _ in 0..64 {
                    field.axpy(&mut acc, &[1], &[p - 1], p - 1);
                    expected += u128::from(p - 1).pow(2);
                    assert_eq!(
                        u128::from(field.reduce_acc(acc[1])),
                        expected % u128::from(p),
                        "p = {p}, start = {start}"
                    );
                }
                assert_eq!(acc[0], 0);
            }
        }
    }
}
