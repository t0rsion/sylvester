//! Exact natural, integer, and rational arithmetic for the v3 verifier.
//!
//! The verifier shares no code with the engines and takes no dependency, so
//! it carries its own big numbers. Every type holds one canonical form, so
//! derived equality is value equality.
//!
//! No operation panics. Each binary operation of `Natural` and `Integer` has
//! a cost function that returns an upper bound on its work in limb
//! operations, so a caller can charge a meter before the call. The cost
//! functions saturate at `u64::MAX`. The gcd and the rational operations
//! take a charge closure instead: each of their integer steps charges its
//! own cost before it runs, so a caller's meter sees the work as it
//! happens. The plain forms of those operations are for tests.

use std::cmp::Ordering;

/// Convert a length to `u64`, saturating.
fn len_u64(n: usize) -> u64 {
    u64::try_from(n).unwrap_or(u64::MAX)
}

/// Read a limb, or zero past the end.
fn limb(s: &[u64], i: usize) -> u64 {
    s.get(i).copied().unwrap_or(0)
}

/// Write a limb. A position past the end is ignored.
fn put(s: &mut [u64], i: usize, v: u64) {
    if let Some(slot) = s.get_mut(i) {
        *slot = v;
    }
}

/// Cost of adding or subtracting numbers of the given limb lengths: the sum
/// of the two limb counts, each at least 1, as section 7.1 of the contract
/// states.
fn add_len_cost(a: usize, b: usize) -> u64 {
    len_u64(a.max(1)).saturating_add(len_u64(b.max(1)))
}

/// Cost of the schoolbook product.
fn mul_len_cost(a: usize, b: usize) -> u64 {
    len_u64(a).saturating_mul(len_u64(b))
}

/// Cost of dividing a number of `a` limbs by one of `b` limbs.
///
/// Each of the `a - b + 1` quotient digits does a multiply-subtract and a
/// correction over `b` limbs, at most `2 * b + 3` limb operations. The
/// normalizing shifts of both operands and the final shift of the remainder
/// add `2 * (a + b)`. The product `a * b` is added so the cost never falls
/// below the charge of section 7.1 of the contract.
fn div_len_cost(a: usize, b: usize) -> u64 {
    let quotient = len_u64(a.saturating_sub(b)).saturating_add(1);
    let digit = len_u64(b).saturating_mul(2).saturating_add(3);
    quotient
        .saturating_mul(digit)
        .saturating_add(len_u64(a).saturating_add(len_u64(b)).saturating_mul(2))
        .saturating_add(mul_len_cost(a, b))
}

/// The charge of one round of the gcd loop on a longer operand of `long`
/// limbs.
///
/// A round does at most two linear combinations of two streams each, one
/// comparison, and the top-bit reads, which is `6 * (long + 2)` limb
/// operations. The word-sized cofactor simulation adds at most 64.
fn gcd_round_cost(long: usize) -> u64 {
    len_u64(long)
        .saturating_add(2)
        .saturating_mul(6)
        .saturating_add(64)
}

/// The charge of the final word-sized loop of the gcd on a longer operand
/// of `long` limbs: one remainder over the limbs, then Euclid on words,
/// which takes fewer than 128 steps.
fn gcd_tail_cost(long: usize) -> u64 {
    len_u64(long).saturating_add(128)
}

#[derive(Clone, Debug, PartialEq, Eq, Hash)]
enum Limbs {
    Inline([u64; 2]),
    Heap(Vec<u64>),
}

/// An unsigned integer of unbounded size.
///
/// The limbs are little-endian base 2^64. The limb slice excludes high
/// zero words. Values of at most two limbs use inline storage.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub(crate) struct Natural {
    limbs: Limbs,
}

impl Default for Natural {
    fn default() -> Self {
        Natural::zero()
    }
}

impl Natural {
    /// The number zero.
    pub(crate) fn zero() -> Self {
        Natural::from_u64(0)
    }

    /// The number one.
    pub(crate) fn one() -> Self {
        Natural::from_u64(1)
    }

    /// Build from one machine word.
    pub(crate) fn from_u64(x: u64) -> Self {
        Natural::from_u128(u128::from(x))
    }

    fn from_u128(x: u128) -> Self {
        Natural {
            limbs: Limbs::Inline([x as u64, (x >> u64::BITS) as u64]),
        }
    }

    fn inline_values(&self, other: &Self) -> Option<(u128, u128)> {
        let (Limbs::Inline(a), Limbs::Inline(b)) = (&self.limbs, &other.limbs) else {
            return None;
        };
        let widen = |[low, high]: [u64; 2]| u128::from(low) | (u128::from(high) << u64::BITS);
        Some((widen(*a), widen(*b)))
    }

    /// Build from little-endian limbs. High zero limbs are dropped.
    pub(crate) fn from_limbs(mut limbs: Vec<u64>) -> Self {
        while limbs.last() == Some(&0) {
            limbs.pop();
        }
        let limbs = match limbs.as_slice() {
            [] => return Natural::zero(),
            [low] => return Natural::from_u64(*low),
            [low, high] => Limbs::Inline([*low, *high]),
            _ => Limbs::Heap(limbs),
        };
        Natural { limbs }
    }

    /// Build from canonical little-endian magnitude bytes.
    ///
    /// The empty slice is zero. A slice whose last byte is zero is not
    /// canonical, and the result is `None`.
    pub(crate) fn from_le_bytes(bytes: &[u8]) -> Option<Self> {
        if bytes.last() == Some(&0) {
            return None;
        }
        let mut inline = [0; size_of::<u128>()];
        if bytes.len() <= inline.len() {
            inline[..bytes.len()].copy_from_slice(bytes);
            return Some(Natural::from_u128(u128::from_le_bytes(inline)));
        }
        let limbs = bytes
            .chunks(8)
            .map(|chunk| {
                let mut word = [0u8; 8];
                for (dst, src) in word.iter_mut().zip(chunk) {
                    *dst = *src;
                }
                u64::from_le_bytes(word)
            })
            .collect();
        Some(Natural::from_limbs(limbs))
    }

    /// The canonical little-endian bytes. Zero is the empty vector.
    pub(crate) fn to_le_bytes(&self) -> Vec<u8> {
        let mut out: Vec<u8> = self.limbs().iter().flat_map(|l| l.to_le_bytes()).collect();
        while out.last() == Some(&0) {
            out.pop();
        }
        out
    }

    /// The limbs, little-endian.
    fn limbs(&self) -> &[u64] {
        match &self.limbs {
            Limbs::Inline(words) => {
                let len = if words[1] != 0 {
                    2
                } else {
                    usize::from(words[0] != 0)
                };
                &words[..len]
            }
            Limbs::Heap(words) => words,
        }
    }

    /// Report whether the value is zero.
    pub(crate) fn is_zero(&self) -> bool {
        matches!(&self.limbs, Limbs::Inline([0, 0]))
    }

    /// Report whether the value is one.
    pub(crate) fn is_one(&self) -> bool {
        matches!(&self.limbs, Limbs::Inline([1, 0]))
    }

    /// The number of limbs. Zero has none.
    pub(crate) fn limb_len(&self) -> usize {
        self.limbs().len()
    }

    /// The number of bits in the binary expansion. Zero has none.
    pub(crate) fn bit_len(&self) -> u64 {
        let limbs = self.limbs();
        match limbs.last() {
            None => 0,
            Some(top) => len_u64(limbs.len() - 1)
                .saturating_mul(64)
                .saturating_add(u64::from(64 - top.leading_zeros())),
        }
    }

    /// Upper bound on the limb operations of [`Natural::add`] and
    /// [`Natural::checked_sub`].
    #[cfg(test)]
    pub(crate) fn add_cost(&self, other: &Natural) -> u64 {
        add_len_cost(self.limb_len(), other.limb_len())
    }

    /// Upper bound on the limb operations of [`Natural::mul`]. It is the
    /// product of the limb lengths.
    pub(crate) fn mul_cost(&self, other: &Natural) -> u64 {
        mul_len_cost(self.limb_len(), other.limb_len())
    }

    /// Upper bound on the limb operations of [`Natural::div_rem`] with
    /// `self` as the dividend.
    pub(crate) fn div_rem_cost(&self, divisor: &Natural) -> u64 {
        div_len_cost(self.limb_len(), divisor.limb_len())
    }

    /// The sum.
    pub(crate) fn add(&self, other: &Natural) -> Natural {
        if let Some((a, b)) = self.inline_values(other)
            && let Some(sum) = a.checked_add(b)
        {
            return Natural::from_u128(sum);
        }
        let (a, b) = (self.limbs(), other.limbs());
        let (long, short) = if a.len() >= b.len() { (a, b) } else { (b, a) };
        let mut out = Vec::with_capacity(long.len().saturating_add(1));
        let mut carry = false;
        for (i, &x) in long.iter().enumerate() {
            let (s1, c1) = x.overflowing_add(limb(short, i));
            let (s2, c2) = s1.overflowing_add(u64::from(carry));
            out.push(s2);
            carry = c1 || c2;
        }
        if carry {
            out.push(1);
        }
        Natural::from_limbs(out)
    }

    /// The difference, or `None` when `other` exceeds `self`.
    pub(crate) fn checked_sub(&self, other: &Natural) -> Option<Natural> {
        if let Some((a, b)) = self.inline_values(other) {
            return a.checked_sub(b).map(Natural::from_u128);
        }
        if self < other {
            return None;
        }
        let (a, b) = (self.limbs(), other.limbs());
        let mut out = Vec::with_capacity(a.len());
        let mut borrow = false;
        for (i, &x) in a.iter().enumerate() {
            let (d1, b1) = x.overflowing_sub(limb(b, i));
            let (d2, b2) = d1.overflowing_sub(u64::from(borrow));
            out.push(d2);
            borrow = b1 || b2;
        }
        Some(Natural::from_limbs(out))
    }

    /// The product, using schoolbook multiplication when it exceeds two limbs.
    pub(crate) fn mul(&self, other: &Natural) -> Natural {
        if self.is_zero() || other.is_zero() {
            return Natural::zero();
        }
        if let Some((a, b)) = self.inline_values(other)
            && let Some(product) = a.checked_mul(b)
        {
            return Natural::from_u128(product);
        }
        let (a, b) = (self.limbs(), other.limbs());
        let total = a.len().saturating_add(b.len());
        let mut out = vec![0u64; total];
        for (i, &x) in a.iter().enumerate() {
            let mut carry = 0u64;
            for (slot, &y) in out.iter_mut().skip(i).zip(b) {
                let t = u128::from(x) * u128::from(y) + u128::from(*slot) + u128::from(carry);
                *slot = t as u64;
                carry = (t >> 64) as u64;
            }
            put(&mut out, i.saturating_add(b.len()), carry);
        }
        Natural::from_limbs(out)
    }

    /// The quotient and remainder, or `None` when `divisor` is zero.
    ///
    /// The remainder is strictly less than the divisor. A dividend of
    /// more than two limbs with a divisor of at least two limbs uses
    /// Knuth's algorithm D in base 2^64.
    pub(crate) fn div_rem(&self, divisor: &Natural) -> Option<(Natural, Natural)> {
        self.div_rem_inner(divisor, true)
    }

    /// The remainder, or `None` when `divisor` is zero.
    fn rem(&self, divisor: &Natural) -> Option<Natural> {
        self.div_rem_inner(divisor, false).map(|(_, r)| r)
    }

    fn div_rem_inner(&self, divisor: &Natural, want_quotient: bool) -> Option<(Natural, Natural)> {
        if divisor.is_zero() {
            return None;
        }
        if let Some((a, b)) = self.inline_values(divisor) {
            let quotient = if want_quotient { a / b } else { 0 };
            return Some((Natural::from_u128(quotient), Natural::from_u128(a % b)));
        }
        if self < divisor {
            return Some((Natural::zero(), self.clone()));
        }
        let (a, b) = (self.limbs(), divisor.limbs());
        if let [d] = b {
            let (q, r) = short_div(a, *d, want_quotient);
            return Some((Natural::from_limbs(q), Natural::from_u64(r)));
        }
        let (q, r) = knuth_d(a, b, want_quotient);
        Some((Natural::from_limbs(q), Natural::from_limbs(r)))
    }

    /// The remainder modulo `m`, or `None` when `m` is zero.
    pub(crate) fn rem_u64(&self, m: u64) -> Option<u64> {
        if m == 0 {
            return None;
        }
        let m128 = u128::from(m);
        let mut r = 0u128;
        for &x in self.limbs().iter().rev() {
            r = ((r << 64) | u128::from(x)) % m128;
        }
        Some(r as u64)
    }

    /// The greatest common divisor, by Lehmer's algorithm. `gcd(0, 0)` is
    /// zero.
    ///
    /// Each round runs Euclid on the top 62 bits of both operands, tracking
    /// cofactors, and applies them to the full operands. A round whose
    /// cofactors make no progress does one division step instead. Operands
    /// of one limb finish with word arithmetic.
    ///
    /// `charge` receives the work before it runs, in limb operations. The
    /// call first charges the product of the limb counts, at least 1. Then
    /// it charges each round, each fallback division, and the final word
    /// loop. The first error from `charge` stops the call and is returned.
    pub(crate) fn gcd_with<E>(
        &self,
        other: &Natural,
        charge: &mut impl FnMut(u64) -> Result<(), E>,
    ) -> Result<Natural, E> {
        charge(mul_len_cost(self.limb_len(), other.limb_len()).max(1))?;
        let (mut a, mut b) = larger_first(self, other);
        while b.limb_len() >= 2 {
            charge(gcd_round_cost(a.limb_len()))?;
            match lehmer_round(&a, &b) {
                Some((na, nb)) if na < a => {
                    (a, b) = if na >= nb { (na, nb) } else { (nb, na) };
                }
                _ => {
                    charge(div_len_cost(a.limb_len(), b.limb_len()))?;
                    let Some(r) = a.rem(&b) else {
                        return Ok(a);
                    };
                    a = std::mem::replace(&mut b, r);
                }
            }
        }
        let Some(&b0) = b.limbs().first() else {
            return Ok(a);
        };
        charge(gcd_tail_cost(a.limb_len()))?;
        Ok(gcd_word(&a, b0))
    }

    /// The greatest common divisor without metering.
    #[cfg(test)]
    pub(crate) fn gcd(&self, other: &Natural) -> Natural {
        let Ok(g) = self.gcd_with(other, &mut |_| Ok::<(), std::convert::Infallible>(()));
        g
    }
}

impl PartialOrd for Natural {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for Natural {
    fn cmp(&self, other: &Self) -> Ordering {
        if let Some((a, b)) = self.inline_values(other) {
            return a.cmp(&b);
        }
        let (a, b) = (self.limbs(), other.limbs());
        a.len()
            .cmp(&b.len())
            .then_with(|| a.iter().rev().cmp(b.iter().rev()))
    }
}

/// Clones the operands ordered so that the first is at least the second.
fn larger_first(x: &Natural, y: &Natural) -> (Natural, Natural) {
    if x >= y {
        (x.clone(), y.clone())
    } else {
        (y.clone(), x.clone())
    }
}

/// The gcd of `a` and the word `b0`, by Euclid on words.
fn gcd_word(a: &Natural, b0: u64) -> Natural {
    let mut x = b0;
    let mut y = a.rem_u64(b0).unwrap_or(0);
    while y != 0 {
        (x, y) = (y, x % y);
    }
    Natural::from_u64(x)
}

/// The 64 bits of `n` starting at bit `shift`.
fn top_bits(n: &Natural, shift: u64) -> u64 {
    let k = usize::try_from(shift / 64).unwrap_or(usize::MAX);
    let r = (shift % 64) as u32;
    let limbs = n.limbs();
    let lo = limb(limbs, k) >> r;
    if r == 0 {
        lo
    } else {
        lo | (limb(limbs, k.saturating_add(1)) << (64 - r))
    }
}

/// The next cofactor `a - q * c`, or `None` on overflow.
fn next_cofactor(a: i64, q: i64, c: i64) -> Option<i64> {
    a.checked_sub(q.checked_mul(c)?)
}

/// Orders `(x, cx)` and `(y, cy)` as the nonnegative-coefficient term
/// first, then the other term with its coefficient negated. `None` when the
/// signs agree or the negation overflows.
fn split_by_sign<'a>(
    x: &'a Natural,
    y: &'a Natural,
    cx: i64,
    cy: i64,
) -> Option<(&'a Natural, i64, &'a Natural, i64)> {
    if cx >= 0 && cy <= 0 {
        Some((x, cx, y, cy.checked_neg()?))
    } else if cx <= 0 && cy >= 0 {
        Some((y, cy, x, cx.checked_neg()?))
    } else {
        None
    }
}

/// The value `cx * x + cy * y`, for cofactors of opposite sign.
///
/// The result is `None` when the signs agree, a magnitude exceeds one
/// word, or the value is negative.
fn linear_combination(x: &Natural, y: &Natural, cx: i64, cy: i64) -> Option<Natural> {
    let (p, pc, n, nc) = split_by_sign(x, y, cx, cy)?;
    let (pc, nc) = (
        u128::from(u64::try_from(pc).ok()?),
        u128::from(u64::try_from(nc).ok()?),
    );
    let (p, n) = (p.limbs(), n.limbs());
    let len = p.len().max(n.len()).saturating_add(2);
    let mut out = Vec::with_capacity(len);
    let (mut c1, mut c2) = (0u128, 0u128);
    let mut borrow = false;
    for i in 0..len {
        let t1 = pc * u128::from(limb(p, i)) + c1;
        let t2 = nc * u128::from(limb(n, i)) + c2;
        (c1, c2) = (t1 >> 64, t2 >> 64);
        let (d1, b1) = (t1 as u64).overflowing_sub(t2 as u64);
        let (d2, b2) = d1.overflowing_sub(u64::from(borrow));
        out.push(d2);
        borrow = b1 || b2;
    }
    if borrow {
        return None;
    }
    Some(Natural::from_limbs(out))
}

/// One round of Lehmer's algorithm for `a >= b` with `b` of two or more
/// limbs. Returns the reduced pair, or `None` when the leading words allow
/// no step.
///
/// The loop is Knuth's Algorithm L (volume 2, section 4.5.2). A step is
/// taken only when both bounds on the quotient agree, so every accepted
/// cofactor pair reproduces true Euclidean steps.
fn lehmer_round(a: &Natural, b: &Natural) -> Option<(Natural, Natural)> {
    let shift = a.bit_len().saturating_sub(62);
    let mut x = i64::try_from(top_bits(a, shift)).ok()?;
    let mut y = i64::try_from(top_bits(b, shift)).ok()?;
    let (mut ca, mut cb, mut cc, mut cd) = (1i64, 0i64, 0i64, 1i64);
    loop {
        let (Some(d1), Some(d2), Some(n1), Some(n2)) = (
            y.checked_add(cc),
            y.checked_add(cd),
            x.checked_add(ca),
            x.checked_add(cb),
        ) else {
            break;
        };
        if d1 <= 0 || d2 <= 0 {
            break;
        }
        let q = n1 / d1;
        if q != n2 / d2 {
            break;
        }
        let (Some(nc), Some(nd), Some(ny)) = (
            next_cofactor(ca, q, cc),
            next_cofactor(cb, q, cd),
            next_cofactor(x, q, y),
        ) else {
            break;
        };
        (ca, cb, cc, cd) = (cc, cd, nc, nd);
        (x, y) = (y, ny);
    }
    if cb == 0 {
        return None;
    }
    let na = linear_combination(a, b, ca, cb)?;
    let nb = linear_combination(a, b, cc, cd)?;
    Some((na, nb))
}

/// Divide limbs by one nonzero word. Returns the quotient limbs, which may
/// carry a high zero, and the remainder. The quotient is empty unless
/// requested.
fn short_div(u: &[u64], d: u64, want_quotient: bool) -> (Vec<u64>, u64) {
    let d128 = u128::from(d).max(1);
    let mut q = if want_quotient {
        vec![0u64; u.len()]
    } else {
        Vec::new()
    };
    let mut r = 0u128;
    for (i, &x) in u.iter().enumerate().rev() {
        let cur = (r << 64) | u128::from(x);
        if want_quotient {
            put(&mut q, i, (cur / d128) as u64);
        }
        r = cur % d128;
    }
    (q, r as u64)
}

/// Shift limbs left by `s < 64` bits into a vector one limb longer.
fn shl_limbs(src: &[u64], s: u32) -> Vec<u64> {
    let mut out = Vec::with_capacity(src.len().saturating_add(1));
    let mut carry = 0u64;
    for &x in src {
        if s == 0 {
            out.push(x);
        } else {
            out.push((x << s) | carry);
            carry = x >> (64 - s);
        }
    }
    out.push(carry);
    out
}

/// Shift limbs right by `s < 64` bits, keeping the length.
fn shr_limbs(src: &[u64], s: u32) -> Vec<u64> {
    (0..src.len())
        .map(|i| {
            if s == 0 {
                limb(src, i)
            } else {
                (limb(src, i) >> s) | (limb(src, i.saturating_add(1)) << (64 - s))
            }
        })
        .collect()
}

/// Knuth's algorithm D for a divisor of at least two limbs whose top limb
/// is nonzero and a dividend at least as long.
///
/// Returns quotient limbs and remainder limbs, both possibly with high
/// zeros. The quotient is all zeros unless requested. Input that breaks
/// the preconditions returns the dividend as the remainder.
fn knuth_d(u: &[u64], v: &[u64], want_quotient: bool) -> (Vec<u64>, Vec<u64>) {
    let n = v.len();
    let top = v.last().copied().unwrap_or(0);
    if n < 2 || top == 0 || u.len() < n {
        return (Vec::new(), u.to_vec());
    }
    let m = u.len() - n;
    let shift = top.leading_zeros();
    let mut vn = shl_limbs(v, shift);
    vn.pop();
    let mut un = shl_limbs(u, shift);
    let mut q = vec![0u64; m.saturating_add(1)];
    let vtop = u128::from(limb(&vn, n - 1));
    let vsec = u128::from(limb(&vn, n - 2));
    for j in (0..=m).rev() {
        let num = (u128::from(limb(&un, j + n)) << 64) | u128::from(limb(&un, j + n - 1));
        let mut qhat = num / vtop;
        let mut rhat = num % vtop;
        // The product runs only once qhat fits one word, so it cannot
        // overflow. The loop leaves when rhat reaches 2^64.
        while qhat >> 64 != 0 || qhat * vsec > ((rhat << 64) | u128::from(limb(&un, j + n - 2))) {
            qhat -= 1;
            rhat += vtop;
            if rhat >> 64 != 0 {
                break;
            }
        }
        let mut qd = qhat as u64;
        if mul_sub_step(&mut un, &vn, qd, j) {
            qd = qd.wrapping_sub(1);
            add_back_step(&mut un, &vn, j);
        }
        if want_quotient {
            put(&mut q, j, qd);
        }
    }
    un.truncate(n);
    (q, shr_limbs(&un, shift))
}

/// Subtracts `qd * vn` from `un` at offset `j`, through the limb at
/// `j + vn.len()`. Returns whether the subtraction borrowed out of that
/// limb.
fn mul_sub_step(un: &mut [u64], vn: &[u64], qd: u64, j: usize) -> bool {
    let n = vn.len();
    let mut mul_carry = 0u64;
    let mut borrow = false;
    for (i, &vi) in vn.iter().enumerate() {
        let p = u128::from(qd) * u128::from(vi) + u128::from(mul_carry);
        mul_carry = (p >> 64) as u64;
        let (d1, b1) = limb(un, i + j).overflowing_sub(p as u64);
        let (d2, b2) = d1.overflowing_sub(u64::from(borrow));
        put(un, i + j, d2);
        borrow = b1 || b2;
    }
    let (d1, b1) = limb(un, j + n).overflowing_sub(mul_carry);
    let (d2, b2) = d1.overflowing_sub(u64::from(borrow));
    put(un, j + n, d2);
    b1 || b2
}

/// Adds `vn` back into `un` at offset `j`, after `mul_sub_step` borrowed.
fn add_back_step(un: &mut [u64], vn: &[u64], j: usize) {
    let n = vn.len();
    let mut carry = false;
    for (i, &vi) in vn.iter().enumerate() {
        let (s1, c1) = limb(un, i + j).overflowing_add(vi);
        let (s2, c2) = s1.overflowing_add(u64::from(carry));
        put(un, i + j, s2);
        carry = c1 || c2;
    }
    let top_limb = limb(un, j + n).wrapping_add(u64::from(carry));
    put(un, j + n, top_limb);
}

/// A signed integer of unbounded size.
///
/// Zero is never negative.
#[derive(Clone, Debug, Default, PartialEq, Eq, Hash)]
pub(crate) struct Integer {
    negative: bool,
    magnitude: Natural,
}

impl Integer {
    /// The number zero.
    pub(crate) fn zero() -> Self {
        Integer::default()
    }

    /// The number one.
    pub(crate) fn one() -> Self {
        Integer::from_natural(Natural::one())
    }

    /// Build from an unsigned word.
    #[cfg(test)]
    pub(crate) fn from_u64(x: u64) -> Self {
        Integer::from_natural(Natural::from_u64(x))
    }

    /// Build from a signed word.
    #[cfg(test)]
    pub(crate) fn from_i64(x: i64) -> Self {
        Integer::from_sign_magnitude(x < 0, Natural::from_u64(x.unsigned_abs()))
    }

    /// Build a nonnegative integer.
    pub(crate) fn from_natural(magnitude: Natural) -> Self {
        Integer {
            negative: false,
            magnitude,
        }
    }

    /// Build from a sign and a magnitude. A zero magnitude gives zero.
    pub(crate) fn from_sign_magnitude(negative: bool, magnitude: Natural) -> Self {
        Integer {
            negative: negative && !magnitude.is_zero(),
            magnitude,
        }
    }

    /// Build from a sign and canonical magnitude bytes.
    ///
    /// The result is `None` for non-canonical bytes and for a negative
    /// zero.
    #[cfg(test)]
    pub(crate) fn from_sign_le_bytes(negative: bool, bytes: &[u8]) -> Option<Self> {
        let magnitude = Natural::from_le_bytes(bytes)?;
        if negative && magnitude.is_zero() {
            return None;
        }
        Some(Integer {
            negative,
            magnitude,
        })
    }

    /// The absolute value.
    pub(crate) fn magnitude(&self) -> &Natural {
        &self.magnitude
    }

    /// Report whether the value is below zero.
    pub(crate) fn is_negative(&self) -> bool {
        self.negative
    }

    /// Report whether the value is zero.
    pub(crate) fn is_zero(&self) -> bool {
        self.magnitude.is_zero()
    }

    /// Report whether the value is one.
    pub(crate) fn is_one(&self) -> bool {
        !self.negative && self.magnitude.is_one()
    }

    /// The number of limbs of the magnitude.
    pub(crate) fn limb_len(&self) -> usize {
        self.magnitude.limb_len()
    }

    /// The number of bits of the magnitude.
    pub(crate) fn bit_len(&self) -> u64 {
        self.magnitude.bit_len()
    }

    /// Upper bound on the limb operations of [`Integer::add`] and
    /// [`Integer::sub`].
    pub(crate) fn add_cost(&self, other: &Integer) -> u64 {
        add_len_cost(self.limb_len(), other.limb_len())
    }

    /// Upper bound on the limb operations of [`Integer::mul`].
    pub(crate) fn mul_cost(&self, other: &Integer) -> u64 {
        mul_len_cost(self.limb_len(), other.limb_len())
    }

    /// Upper bound on the limb operations of [`Integer::divide_exact`].
    #[cfg(test)]
    pub(crate) fn divide_exact_cost(&self, divisor: &Integer) -> u64 {
        div_len_cost(self.limb_len(), divisor.limb_len())
    }

    /// The negation.
    pub(crate) fn neg(&self) -> Integer {
        Integer::from_sign_magnitude(!self.negative, self.magnitude.clone())
    }

    fn add_signed(&self, other_negative: bool, other: &Natural) -> Integer {
        if self.negative == other_negative {
            return Integer::from_sign_magnitude(self.negative, self.magnitude.add(other));
        }
        match self.magnitude.cmp(other) {
            Ordering::Equal => Integer::zero(),
            Ordering::Greater => {
                let diff = self.magnitude.checked_sub(other).unwrap_or_default();
                Integer::from_sign_magnitude(self.negative, diff)
            }
            Ordering::Less => {
                let diff = other.checked_sub(&self.magnitude).unwrap_or_default();
                Integer::from_sign_magnitude(other_negative, diff)
            }
        }
    }

    /// The sum.
    pub(crate) fn add(&self, other: &Integer) -> Integer {
        self.add_signed(other.negative, &other.magnitude)
    }

    /// The difference.
    pub(crate) fn sub(&self, other: &Integer) -> Integer {
        self.add_signed(!other.negative, &other.magnitude)
    }

    /// The product.
    pub(crate) fn mul(&self, other: &Integer) -> Integer {
        Integer::from_sign_magnitude(
            self.negative != other.negative,
            self.magnitude.mul(&other.magnitude),
        )
    }

    /// The quotient, or `None` when `divisor` is zero or does not divide
    /// `self`.
    #[cfg(test)]
    pub(crate) fn divide_exact(&self, divisor: &Integer) -> Option<Integer> {
        let (q, r) = self.magnitude.div_rem(&divisor.magnitude)?;
        if !r.is_zero() {
            return None;
        }
        Some(Integer::from_sign_magnitude(
            self.negative != divisor.negative,
            q,
        ))
    }

    /// The residue in `[0, m)`, or `None` when `m` is zero.
    pub(crate) fn rem_euclid_u64(&self, m: u64) -> Option<u64> {
        let r = self.magnitude.rem_u64(m)?;
        if self.negative && r != 0 {
            Some(m - r)
        } else {
            Some(r)
        }
    }
}

impl PartialOrd for Integer {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for Integer {
    fn cmp(&self, other: &Self) -> Ordering {
        match (self.negative, other.negative) {
            (false, true) => Ordering::Greater,
            (true, false) => Ordering::Less,
            (false, false) => self.magnitude.cmp(&other.magnitude),
            (true, true) => other.magnitude.cmp(&self.magnitude),
        }
    }
}

/// The quotient `n / g` for a divisor `g` of `n`, charged before it runs.
/// A divisor of one skips the division. A zero divisor, which no caller
/// passes, gives zero.
fn exact_quotient<E>(
    n: &Natural,
    g: &Natural,
    charge: &mut impl FnMut(u64) -> Result<(), E>,
) -> Result<Natural, E> {
    if g.is_one() {
        charge(len_u64(n.limb_len()).max(1))?;
        return Ok(n.clone());
    }
    charge(div_len_cost(n.limb_len(), g.limb_len()))?;
    Ok(n.div_rem(g).map(|(q, _)| q).unwrap_or_default())
}

/// The product of two naturals, charged before it runs.
fn charged_mul<E>(
    a: &Natural,
    b: &Natural,
    charge: &mut impl FnMut(u64) -> Result<(), E>,
) -> Result<Natural, E> {
    charge(a.mul_cost(b).max(1))?;
    Ok(a.mul(b))
}

/// The sum or difference `x * dx +- y * dy`, charging each product and the
/// final add before it runs.
fn cross_sum<E>(
    x: &Integer,
    dx: &Integer,
    y: &Integer,
    dy: &Integer,
    subtract: bool,
    charge: &mut impl FnMut(u64) -> Result<(), E>,
) -> Result<Integer, E> {
    charge(x.mul_cost(dx).max(1))?;
    let left = x.mul(dx);
    charge(y.mul_cost(dy).max(1))?;
    let right = y.mul(dy);
    charge(left.add_cost(&right))?;
    Ok(if subtract {
        left.sub(&right)
    } else {
        left.add(&right)
    })
}

/// The product `(x / gx) * (y / gy)`, charging each exact division and the
/// product before it runs.
fn cancelled_product<E>(
    (x, gx): (&Natural, &Natural),
    (y, gy): (&Natural, &Natural),
    charge: &mut impl FnMut(u64) -> Result<(), E>,
) -> Result<Natural, E> {
    let qx = exact_quotient(x, gx, charge)?;
    let qy = exact_quotient(y, gy, charge)?;
    charged_mul(&qx, &qy, charge)
}

/// A rational number in lowest terms.
///
/// The denominator is positive and coprime to the numerator. Zero is 0/1.
/// Every constructor normalizes or checks, so derived equality is value
/// equality.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub(crate) struct Rational {
    numerator: Integer,
    denominator: Natural,
}

impl Default for Rational {
    fn default() -> Self {
        Rational::zero()
    }
}

impl Rational {
    /// The number zero.
    pub(crate) fn zero() -> Self {
        Rational::from_integer(Integer::zero())
    }

    /// The number one.
    pub(crate) fn one() -> Self {
        Rational::from_integer(Integer::one())
    }

    /// Build an integer value.
    pub(crate) fn from_integer(numerator: Integer) -> Self {
        Rational {
            numerator,
            denominator: Natural::one(),
        }
    }

    /// Build `numerator / denominator` in lowest terms, or `None` when the
    /// denominator is zero. Tests only.
    #[cfg(test)]
    pub(crate) fn new(numerator: Integer, denominator: Natural) -> Option<Self> {
        if denominator.is_zero() {
            return None;
        }
        if numerator.is_zero() {
            return Some(Rational::zero());
        }
        let free = &mut |_| Ok::<(), std::convert::Infallible>(());
        let Ok(g) = numerator.magnitude.gcd_with(&denominator, free);
        if g.is_one() {
            return Some(Rational {
                numerator,
                denominator,
            });
        }
        let (n, _) = numerator.magnitude.div_rem(&g)?;
        let (d, _) = denominator.div_rem(&g)?;
        Some(Rational {
            numerator: Integer::from_sign_magnitude(numerator.negative, n),
            denominator: d,
        })
    }

    /// Build from parts that must already be in lowest terms.
    ///
    /// The result is `Ok(None)` for a zero denominator, a gcd above one, or
    /// a zero not written 0/1. A decoder uses this to demand canonical
    /// input. The gcd charges `charge` as [`Natural::gcd_with`] does.
    pub(crate) fn from_reduced<E>(
        numerator: Integer,
        denominator: Natural,
        charge: &mut impl FnMut(u64) -> Result<(), E>,
    ) -> Result<Option<Self>, E> {
        if denominator.is_zero() {
            return Ok(None);
        }
        let reduced = if numerator.is_zero() {
            denominator.is_one()
        } else {
            numerator.magnitude.gcd_with(&denominator, charge)?.is_one()
        };
        Ok(reduced.then_some(Rational {
            numerator,
            denominator,
        }))
    }

    /// The numerator.
    pub(crate) fn numerator(&self) -> &Integer {
        &self.numerator
    }

    /// The denominator, which is positive.
    pub(crate) fn denominator(&self) -> &Natural {
        &self.denominator
    }

    /// Report whether the value is zero.
    pub(crate) fn is_zero(&self) -> bool {
        self.numerator.is_zero()
    }

    /// Report whether the value is one.
    pub(crate) fn is_one(&self) -> bool {
        self.numerator.is_one() && self.denominator.is_one()
    }

    /// The limb count of the numerator and denominator together.
    pub(crate) fn limb_len(&self) -> usize {
        self.numerator
            .limb_len()
            .saturating_add(self.denominator.limb_len())
    }

    /// The bit length of the numerator and denominator together.
    #[cfg(test)]
    pub(crate) fn bit_len(&self) -> u64 {
        self.numerator
            .bit_len()
            .saturating_add(self.denominator.bit_len())
    }

    /// The negation.
    pub(crate) fn neg(&self) -> Rational {
        Rational {
            numerator: self.numerator.neg(),
            denominator: self.denominator.clone(),
        }
    }

    /// The reciprocal, or `None` for zero.
    #[cfg(test)]
    pub(crate) fn inverse(&self) -> Option<Rational> {
        if self.is_zero() {
            return None;
        }
        Some(Rational {
            numerator: Integer::from_sign_magnitude(
                self.numerator.negative,
                self.denominator.clone(),
            ),
            denominator: self.numerator.magnitude.clone(),
        })
    }

    /// Henrici's sum. With `g = gcd(b, d)`, the numerator `t` of the sum
    /// over `(b / g) * d` shares only factors of `g` with the denominator,
    /// so one `gcd(t, g)` finishes the reduction.
    ///
    /// Each integer step charges its own cost before it runs.
    fn add_signed<E>(
        &self,
        other: &Rational,
        subtract: bool,
        charge: &mut impl FnMut(u64) -> Result<(), E>,
    ) -> Result<Rational, E> {
        let g = self.denominator.gcd_with(&other.denominator, charge)?;
        let b_over_g = exact_quotient(&self.denominator, &g, charge)?;
        let d_over_g = Integer::from_natural(exact_quotient(&other.denominator, &g, charge)?);
        let b_int = Integer::from_natural(b_over_g.clone());
        let t = cross_sum(
            &self.numerator,
            &d_over_g,
            &other.numerator,
            &b_int,
            subtract,
            charge,
        )?;
        if t.is_zero() {
            return Ok(Rational::zero());
        }
        let g2 = t.magnitude.gcd_with(&g, charge)?;
        let numerator =
            Integer::from_sign_magnitude(t.negative, exact_quotient(&t.magnitude, &g2, charge)?);
        let d_reduced = exact_quotient(&other.denominator, &g2, charge)?;
        let denominator = charged_mul(&b_over_g, &d_reduced, charge)?;
        Ok(Rational {
            numerator,
            denominator,
        })
    }

    /// The sum without metering.
    #[cfg(test)]
    pub(crate) fn add(&self, other: &Rational) -> Rational {
        let free = &mut |_| Ok::<(), std::convert::Infallible>(());
        let Ok(r) = self.add_signed(other, false, free);
        r
    }

    /// The difference, charging `charge` as [`Rational::mul_with`] does.
    pub(crate) fn sub_with<E>(
        &self,
        other: &Rational,
        charge: &mut impl FnMut(u64) -> Result<(), E>,
    ) -> Result<Rational, E> {
        self.add_signed(other, true, charge)
    }

    /// The difference without metering.
    #[cfg(test)]
    pub(crate) fn sub(&self, other: &Rational) -> Rational {
        let free = &mut |_| Ok::<(), std::convert::Infallible>(());
        let Ok(r) = self.add_signed(other, true, free);
        r
    }

    /// The product. Each numerator cancels against the other denominator
    /// first, so the result is already in lowest terms.
    ///
    /// Each integer step charges `charge` before it runs: the two gcds with
    /// their rounds, the four exact divisions, and the two products. The
    /// first error from `charge` stops the call.
    pub(crate) fn mul_with<E>(
        &self,
        other: &Rational,
        charge: &mut impl FnMut(u64) -> Result<(), E>,
    ) -> Result<Rational, E> {
        if self.is_zero() || other.is_zero() {
            return Ok(Rational::zero());
        }
        let g1 = self
            .numerator
            .magnitude
            .gcd_with(&other.denominator, charge)?;
        let g2 = other
            .numerator
            .magnitude
            .gcd_with(&self.denominator, charge)?;
        let numerator = cancelled_product(
            (&self.numerator.magnitude, &g1),
            (&other.numerator.magnitude, &g2),
            charge,
        )?;
        let denominator =
            cancelled_product((&self.denominator, &g2), (&other.denominator, &g1), charge)?;
        Ok(Rational {
            numerator: Integer::from_sign_magnitude(
                self.numerator.negative != other.numerator.negative,
                numerator,
            ),
            denominator,
        })
    }

    /// The product without metering.
    #[cfg(test)]
    pub(crate) fn mul(&self, other: &Rational) -> Rational {
        let free = &mut |_| Ok::<(), std::convert::Infallible>(());
        let Ok(r) = self.mul_with(other, free);
        r
    }

    /// The quotient, or `None` when `other` is zero. Tests only.
    #[cfg(test)]
    pub(crate) fn checked_div(&self, other: &Rational) -> Option<Rational> {
        let inverse = other.inverse()?;
        Some(self.mul(&inverse))
    }
}

impl PartialOrd for Rational {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for Rational {
    fn cmp(&self, other: &Self) -> Ordering {
        let left = self
            .numerator
            .mul(&Integer::from_natural(other.denominator.clone()));
        let right = other
            .numerator
            .mul(&Integer::from_natural(self.denominator.clone()));
        left.cmp(&right)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use proptest::prelude::*;

    fn reduced(numerator: Integer, denominator: Natural) -> Option<Rational> {
        let Ok(r) = Rational::from_reduced(numerator, denominator, &mut |_| {
            Ok::<(), std::convert::Infallible>(())
        });
        r
    }

    /// The previous gcd, kept as the reference for the Lehmer one.
    fn gcd_euclid(a: &Natural, b: &Natural) -> Natural {
        let (mut a, mut b) = (a.clone(), b.clone());
        while !b.is_zero() {
            let r = a.rem(&b).unwrap();
            a = std::mem::replace(&mut b, r);
        }
        a
    }

    fn limb_value() -> impl Strategy<Value = u64> {
        prop_oneof![
            4 => any::<u64>(),
            1 => Just(0u64),
            1 => Just(1u64),
            3 => Just(u64::MAX),
            1 => Just(u64::MAX - 1),
            2 => Just(1u64 << 63),
            1 => Just((1u64 << 63) - 1),
        ]
    }

    fn nat() -> impl Strategy<Value = Natural> {
        prop::collection::vec(limb_value(), 0..7).prop_map(Natural::from_limbs)
    }

    fn nonzero_nat() -> impl Strategy<Value = Natural> {
        nat().prop_filter("nonzero", |n| !n.is_zero())
    }

    /// A natural of two to six limbs with a top limb in 1..=3, so
    /// normalization shifts by about 62 bits.
    fn small_top_nat() -> impl Strategy<Value = Natural> {
        (prop::collection::vec(limb_value(), 1..6), 1u64..4).prop_map(|(mut v, top)| {
            v.push(top);
            Natural::from_limbs(v)
        })
    }

    fn divisor() -> impl Strategy<Value = Natural> {
        prop_oneof![nonzero_nat(), small_top_nat()]
    }

    fn int() -> impl Strategy<Value = Integer> {
        (any::<bool>(), nat()).prop_map(|(s, m)| Integer::from_sign_magnitude(s, m))
    }

    fn rat() -> impl Strategy<Value = Rational> {
        (int(), divisor()).prop_map(|(n, d)| Rational::new(n, d).unwrap())
    }

    fn nonzero_rat() -> impl Strategy<Value = Rational> {
        rat().prop_filter("nonzero", |x| !x.is_zero())
    }

    fn nat_u128(x: u128) -> Natural {
        Natural::from_limbs(vec![x as u64, (x >> 64) as u64])
    }

    fn to_u128(n: &Natural) -> Option<u128> {
        match n.limbs() {
            [] => Some(0),
            [a] => Some(u128::from(*a)),
            [a, b] => Some(u128::from(*a) | (u128::from(*b) << 64)),
            _ => None,
        }
    }

    fn to_i128(x: &Integer) -> Option<i128> {
        let m = i128::try_from(to_u128(x.magnitude())?).ok()?;
        Some(if x.is_negative() { -m } else { m })
    }

    #[test]
    fn arithmetic_crosses_the_inline_limb_boundary() {
        let one = Natural::one();
        let max_inline = Natural::from_u128(u128::MAX);
        let wide = max_inline.add(&one);
        for (value, bytes) in [(&max_inline, 16), (&wide, 17)] {
            let encoded = value.to_le_bytes();
            assert_eq!(encoded.len(), bytes);
            assert_eq!(Natural::from_le_bytes(&encoded).as_ref(), Some(value));
        }
        assert_eq!(wide.limbs(), [0, 0, 1]);
        assert_eq!(wide.checked_sub(&one), Some(max_inline));

        let base = Natural::from_u128(1u128 << u64::BITS);
        assert_eq!(base.mul(&base), wide);
        assert_eq!(wide.div_rem(&base), Some((base.clone(), Natural::zero())));
    }

    proptest! {
        #![proptest_config(ProptestConfig::with_cases(2000))]

        #[test]
        fn division_identity(a in nat(), b in divisor()) {
            let (q, r) = a.div_rem(&b).unwrap();
            prop_assert!(r < b);
            prop_assert_eq!(q.mul(&b).add(&r), a);
        }

        #[test]
        fn division_with_a_long_dividend(a in nat(), c in nat(), b in divisor()) {
            let a = a.mul(&c).add(&c);
            let (q, r) = a.div_rem(&b).unwrap();
            prop_assert!(r < b);
            prop_assert_eq!(q.mul(&b).add(&r), a);
        }

        #[test]
        fn product_divides_back(a in nat(), b in divisor()) {
            let (q, r) = a.mul(&b).div_rem(&b).unwrap();
            prop_assert_eq!(q, a);
            prop_assert!(r.is_zero());
        }

        #[test]
        fn add_then_subtract(a in nat(), b in nat()) {
            let sum = a.add(&b);
            prop_assert_eq!(sum.checked_sub(&b), Some(a.clone()));
            prop_assert_eq!(sum.checked_sub(&a), Some(b.clone()));
            if a < b {
                prop_assert_eq!(a.checked_sub(&b), None);
            }
        }

        #[test]
        fn gcd_divides_and_is_greatest(a in nat(), b in nat()) {
            let g = a.gcd(&b);
            if g.is_zero() {
                prop_assert!(a.is_zero() && b.is_zero());
            } else {
                let (qa, ra) = a.div_rem(&g).unwrap();
                let (qb, rb) = b.div_rem(&g).unwrap();
                prop_assert!(ra.is_zero() && rb.is_zero());
                prop_assert!(qa.gcd(&qb).is_one());
            }
            prop_assert_eq!(g, b.gcd(&a));
        }

        #[test]
        fn lehmer_gcd_matches_euclid(a in nat(), b in nat()) {
            prop_assert_eq!(a.gcd(&b), gcd_euclid(&a, &b));
        }

        #[test]
        fn lehmer_gcd_matches_euclid_on_long_operands(
            a in prop::collection::vec(limb_value(), 0..40).prop_map(Natural::from_limbs),
            b in prop::collection::vec(limb_value(), 0..40).prop_map(Natural::from_limbs),
            f in divisor(),
        ) {
            prop_assert_eq!(a.gcd(&b), gcd_euclid(&a, &b));
            let (fa, fb) = (a.mul(&f), b.mul(&f));
            prop_assert_eq!(fa.gcd(&fb), gcd_euclid(&fa, &fb));
        }

        #[test]
        fn lehmer_gcd_matches_euclid_on_skewed_sizes(a in small_top_nat(), b in small_top_nat(), c in nat()) {
            let big = a.mul(&b).mul(&c).add(&a);
            prop_assert_eq!(big.gcd(&b), gcd_euclid(&big, &b));
            prop_assert_eq!(b.gcd(&big), gcd_euclid(&b, &big));
        }

        #[test]
        fn gcd_finds_a_planted_factor(a in nonzero_nat(), b in nonzero_nat(), f in divisor()) {
            let g = a.mul(&f).gcd(&b.mul(&f));
            let (_, r) = g.div_rem(&f).unwrap();
            prop_assert!(r.is_zero());
        }

        #[test]
        fn byte_round_trip(a in nat()) {
            let bytes = a.to_le_bytes();
            prop_assert_eq!(Natural::from_le_bytes(&bytes), Some(a));
            let mut padded = bytes;
            padded.push(0);
            prop_assert_eq!(Natural::from_le_bytes(&padded), None);
        }

        #[test]
        fn rem_u64_matches_division(a in nat(), m in 1u64..) {
            let (_, r) = a.div_rem(&Natural::from_u64(m)).unwrap();
            prop_assert_eq!(Some(r), a.rem_u64(m).map(Natural::from_u64));
        }

        #[test]
        fn natural_matches_u128(a in any::<u128>(), b in any::<u128>(), c in any::<u64>(), d in any::<u64>()) {
            let (a2, b2) = (a / 2, b / 2);
            prop_assert_eq!(to_u128(&nat_u128(a2).add(&nat_u128(b2))), Some(a2 + b2));
            let prod = Natural::from_u64(c).mul(&Natural::from_u64(d));
            prop_assert_eq!(to_u128(&prod), Some(u128::from(c) * u128::from(d)));
            if b != 0 {
                let (q, r) = nat_u128(a).div_rem(&nat_u128(b)).unwrap();
                prop_assert_eq!(to_u128(&q), Some(a / b));
                prop_assert_eq!(to_u128(&r), Some(a % b));
            }
            prop_assert_eq!(nat_u128(a).cmp(&nat_u128(b)), a.cmp(&b));
            prop_assert_eq!(nat_u128(a).bit_len(), u64::from(128 - a.leading_zeros()));
        }

        #[test]
        fn integer_matches_i128(a in any::<i64>(), b in any::<i64>(), m in 1u64..) {
            let (x, y) = (Integer::from_i64(a), Integer::from_i64(b));
            let (wa, wb) = (i128::from(a), i128::from(b));
            prop_assert_eq!(to_i128(&x.add(&y)), Some(wa + wb));
            prop_assert_eq!(to_i128(&x.sub(&y)), Some(wa - wb));
            prop_assert_eq!(to_i128(&x.mul(&y)), Some(wa * wb));
            prop_assert_eq!(x.cmp(&y), a.cmp(&b));
            prop_assert_eq!(x.rem_euclid_u64(m), Some(wa.rem_euclid(i128::from(m)) as u64));
            if b != 0 {
                let exact = x.mul(&y).divide_exact(&y);
                prop_assert_eq!(exact, Some(x.clone()));
                prop_assert_eq!(x.divide_exact(&y).is_some(), wa % wb == 0);
            }
        }

        #[test]
        fn integer_ring_identities(a in int(), b in int(), c in int()) {
            prop_assert_eq!(a.sub(&b).add(&b), a.clone());
            prop_assert_eq!(a.add(&b), b.add(&a));
            prop_assert_eq!(a.add(&a.neg()), Integer::zero());
            prop_assert_eq!(a.mul(&b.add(&c)), a.mul(&b).add(&a.mul(&c)));
            prop_assert_eq!(a.neg().mul(&b), a.mul(&b).neg());
            prop_assert_eq!(a.sub(&b).is_negative(), a < b);
        }

        #[test]
        fn integer_bytes(a in int()) {
            let bytes = a.magnitude().to_le_bytes();
            prop_assert_eq!(Integer::from_sign_le_bytes(a.is_negative(), &bytes), Some(a));
        }

        #[test]
        fn rational_field_identities(x in nonzero_rat(), y in rat(), z in rat()) {
            let inv = x.inverse().unwrap();
            prop_assert!(x.mul(&inv).is_one());
            prop_assert_eq!(y.checked_div(&x).unwrap().mul(&x), y.clone());
            prop_assert_eq!(x.mul(&y.add(&z)), x.mul(&y).add(&x.mul(&z)));
            prop_assert_eq!(y.add(&z), z.add(&y));
            prop_assert_eq!(y.sub(&z).add(&z), y.clone());
            prop_assert_eq!(y.add(&y.neg()), Rational::zero());
            prop_assert_eq!(y.sub(&z).numerator().is_negative(), y < z);
        }

        #[test]
        fn partial_gcd_arithmetic_matches_full_normalization(x in rat(), y in rat(), k in divisor()) {
            // Sharing a denominator factor exercises the g > 1 branches.
            let y = Rational::new(
                y.numerator().clone(),
                y.denominator().mul(&k).mul(x.denominator()),
            ).unwrap();
            let cross = |l: &Rational, r: &Rational, sub: bool| {
                let a = l.numerator().mul(&Integer::from_natural(r.denominator().clone()));
                let b = r.numerator().mul(&Integer::from_natural(l.denominator().clone()));
                Rational::new(
                    if sub { a.sub(&b) } else { a.add(&b) },
                    l.denominator().mul(r.denominator()),
                ).unwrap()
            };
            for (l, r) in [(&x, &y), (&y, &x)] {
                for (got, sub) in [(l.add(r), false), (l.sub(r), true)] {
                    prop_assert_eq!(&got, &cross(l, r, sub));
                    prop_assert!(reduced(got.numerator().clone(), got.denominator().clone()).is_some());
                }
                let product = Rational::new(
                    l.numerator().mul(r.numerator()),
                    l.denominator().mul(r.denominator()),
                ).unwrap();
                prop_assert_eq!(l.mul(r), product);
            }
        }

        #[test]
        fn rational_is_canonical(n in int(), d in divisor(), k in divisor()) {
            let x = Rational::new(n.clone(), d.clone()).unwrap();
            let scaled = Rational::new(
                n.mul(&Integer::from_natural(k.clone())),
                d.mul(&k),
            ).unwrap();
            prop_assert_eq!(&scaled, &x);
            prop_assert_eq!(
                reduced(x.numerator().clone(), x.denominator().clone()),
                Some(x.clone())
            );
            prop_assert!(x.denominator().gcd(x.numerator().magnitude()).is_one() || x.is_zero());
        }
    }

    #[test]
    fn lehmer_gcd_on_adjacent_fibonacci_numbers() {
        let (mut f0, mut f1) = (Natural::zero(), Natural::one());
        for _ in 0..3000 {
            (f0, f1) = (f1.clone(), f0.add(&f1));
        }
        assert!(f0.gcd(&f1).is_one());
        assert_eq!(f1.gcd(&f0), gcd_euclid(&f1, &f0));
        let f = Natural::from_limbs(vec![u64::MAX, 7, 1 << 63]);
        let (g0, g1) = (f0.mul(&f), f1.mul(&f));
        assert_eq!(g0.gcd(&g1), f);
    }

    #[test]
    fn division_by_zero_is_none() {
        let a = Natural::from_limbs(vec![5, 6]);
        assert!(a.div_rem(&Natural::zero()).is_none());
        assert!(a.rem_u64(0).is_none());
        assert!(Rational::new(Integer::one(), Natural::zero()).is_none());
        assert!(Rational::zero().inverse().is_none());
        assert!(Rational::one().checked_div(&Rational::zero()).is_none());
        assert!(Integer::one().divide_exact(&Integer::zero()).is_none());
        assert!(
            Integer::from_i64(3)
                .divide_exact(&Integer::from_i64(2))
                .is_none()
        );
    }

    #[test]
    fn noncanonical_encodings_are_rejected() {
        assert_eq!(Natural::from_le_bytes(&[]), Some(Natural::zero()));
        assert_eq!(Natural::from_le_bytes(&[0]), None);
        assert_eq!(Natural::from_le_bytes(&[1, 0]), None);
        assert_eq!(
            Natural::from_le_bytes(&[0, 1]),
            Some(Natural::from_u64(256))
        );
        assert_eq!(Integer::from_sign_le_bytes(true, &[]), None);
        assert!(Integer::from_sign_le_bytes(false, &[]).unwrap().is_zero());
    }

    #[test]
    fn unreduced_rationals_are_rejected() {
        assert!(!Integer::from_i64(0).is_negative());
        let two = Integer::from_i64(2);
        let four = Natural::from_u64(4);
        assert!(reduced(two.clone(), four).is_none());
        assert!(reduced(Integer::zero(), Natural::from_u64(3)).is_none());
        assert!(reduced(two, Natural::zero()).is_none());
    }

    #[test]
    fn knuth_add_back_case() {
        // Found by search. The estimate qhat is one too large for the
        // second quotient digit, so the subtraction borrows and the
        // divisor is added back.
        let u = Natural::from_limbs(vec![
            u64::MAX,
            7633092352634391555,
            u64::MAX,
            u64::MAX,
            1 << 63,
        ]);
        let v = Natural::from_limbs(vec![u64::MAX - 1, u64::MAX, u64::MAX, 3]);
        let (q, r) = u.div_rem(&v).unwrap();
        assert!(r < v);
        assert_eq!(q.mul(&v).add(&r), u);
    }

    #[test]
    fn values_around_powers_of_the_base() {
        let base = Natural::from_limbs(vec![0, 1]);
        let below = Natural::from_u64(u64::MAX);
        assert_eq!(below.add(&Natural::one()), base);
        assert_eq!(base.checked_sub(&Natural::one()), Some(below.clone()));
        assert_eq!(
            below
                .mul(&below)
                .add(&below.add(&below))
                .add(&Natural::one()),
            base.mul(&base)
        );
        let (q, r) = base.mul(&base).div_rem(&base).unwrap();
        assert_eq!(q, base);
        assert!(r.is_zero());
        assert_eq!(base.bit_len(), 65);
        assert_eq!(Natural::zero().bit_len(), 0);
        assert_eq!(base.limb_len(), 2);
    }

    #[test]
    fn costs_follow_the_limb_lengths() {
        let a = Natural::from_limbs(vec![1, 2, 3]);
        let b = Natural::from_limbs(vec![1, 2]);
        assert_eq!(a.mul_cost(&b), 6);
        assert_eq!(a.add_cost(&b), 5);
        assert!(a.div_rem_cost(&b) >= 2);
    }

    #[test]
    fn gcd_charges_the_table_minimum_and_then_each_round() {
        let a = Natural::from_limbs(vec![0x1234_5678_9abc_def1, 0xfedc_ba98_7654_3211, 5]);
        let b = Natural::from_limbs(vec![0x0fed_cba9_8765_4321, 0x0123_4567_89ab_cdef, 3]);
        let mut charges = Vec::new();
        let g = a
            .gcd_with(&b, &mut |u| {
                charges.push(u);
                Ok::<(), ()>(())
            })
            .unwrap();
        assert_eq!(g, a.gcd(&b));
        assert_eq!(charges[0], 9);
        assert!(charges.len() >= 3, "a minimum, a round, a tail");
    }

    #[test]
    fn gcd_stops_at_the_first_refused_charge() {
        let a = Natural::from_limbs(vec![0x1234_5678_9abc_def1, 0xfedc_ba98_7654_3211, 5]);
        let b = Natural::from_limbs(vec![0x0fed_cba9_8765_4321, 0x0123_4567_89ab_cdef, 3]);
        for refuse_at in 0..4usize {
            let mut seen = 0usize;
            let r = a.gcd_with(&b, &mut |_| {
                seen += 1;
                if seen > refuse_at {
                    Err("stop")
                } else {
                    Ok(())
                }
            });
            assert_eq!(r, Err("stop"), "refused charge {refuse_at}");
            assert_eq!(seen, refuse_at + 1);
        }
    }

    #[test]
    fn a_division_costs_at_least_the_product_of_the_limb_counts() {
        for (a, b) in [(1usize, 1usize), (2, 2), (3, 3), (5, 2), (2, 5), (9, 9)] {
            let num = Natural::from_limbs(vec![u64::MAX; a]);
            let den = Natural::from_limbs(vec![u64::MAX - 1; b]);
            assert!(num.div_rem_cost(&den) >= (a * b) as u64, "{a} by {b}");
        }
        let b = Natural::from_limbs(vec![7, 7, 7, 7]);
        assert!(b.div_rem_cost(&b) > 3 * b.limb_len() as u64);
    }

    #[test]
    fn signed_costs_and_rational_charges() {
        let a = Natural::from_limbs(vec![1, 2, 3]);
        let (x, y) = (Integer::from_natural(a), Integer::from_u64(7));
        assert_eq!(x.mul_cost(&y), 3);
        assert_eq!(x.add_cost(&y), 4);
        assert!(x.divide_exact_cost(&y) >= 3);
        assert_eq!((x.limb_len(), x.bit_len()), (3, 130));
        let p = Rational::new(x, Natural::from_limbs(vec![5, 5])).unwrap();
        let q = Rational::from_integer(y);
        assert_eq!(p.limb_len(), 5);
        assert!(p.bit_len() > 128);
        let mut charged = 0u64;
        let r = p
            .mul_with(&q, &mut |u| {
                charged += u;
                Ok::<(), ()>(())
            })
            .unwrap();
        assert_eq!(r, p.mul(&q));
        assert!(charged > p.limb_len() as u64);
    }

    /// Run with `--ignored --nocapture` in release mode for the numbers.
    #[test]
    #[ignore]
    fn timing_of_2000_bit_rationals() {
        use std::time::Instant;
        fn next(state: &mut u64) -> u64 {
            *state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            *state ^ (*state >> 29)
        }
        let mut s = 0x1234_5678_9abc_def0u64;
        let mut big = |bits: usize| {
            let limbs = bits.div_ceil(64);
            let mut v: Vec<u64> = (0..limbs).map(|_| next(&mut s)).collect();
            if let Some(top) = v.last_mut() {
                *top |= 1 << 63;
            }
            Natural::from_limbs(v)
        };
        let x = Rational::new(Integer::from_natural(big(2000)), big(2000)).unwrap();
        let y = Rational::new(Integer::from_natural(big(2000)), big(2000)).unwrap();
        let (na, nb) = (big(2000), big(2000));
        let rounds = 2000u32;

        let t = Instant::now();
        let mut sink = 0u64;
        for _ in 0..rounds {
            sink ^= na.mul(&nb).limbs().first().copied().unwrap_or(0);
        }
        println!(
            "Natural::mul 2000x2000 bits: {:?} per call",
            t.elapsed() / rounds
        );

        let t = Instant::now();
        for _ in 0..rounds {
            sink ^= na.gcd(&nb).limbs().first().copied().unwrap_or(0);
        }
        println!(
            "Natural::gcd 2000 bits: {:?} per call",
            t.elapsed() / rounds
        );

        let t = Instant::now();
        for _ in 0..rounds {
            sink ^= x
                .mul(&y)
                .numerator()
                .magnitude()
                .limbs()
                .first()
                .copied()
                .unwrap_or(0);
        }
        println!(
            "Rational::mul with gcd normalization, 2000-bit parts: {:?} per call",
            t.elapsed() / rounds
        );

        let t = Instant::now();
        for _ in 0..rounds {
            sink ^= x
                .add(&y)
                .numerator()
                .magnitude()
                .limbs()
                .first()
                .copied()
                .unwrap_or(0);
        }
        println!(
            "Rational::add, 2000-bit parts: {:?} per call",
            t.elapsed() / rounds
        );
        println!("sink {sink}");
    }
}
