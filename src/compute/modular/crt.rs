//! The Chinese remainder accumulator of the multimodular driver.

use std::mem::size_of;

use num_bigint::BigInt;
use num_traits::One;

use super::check_space;
use crate::compute::{ComputeLimits, RunError};
use crate::poly::{Monomial, Polynomial, heap_exps_bytes};
use crate::ring::field::{Felt, residue};
use crate::ring::rational::limb_bytes;

type Residue = (Monomial, BigInt);

/// The residues of one basis element modulo the product of the folded
/// primes.
#[derive(Clone, Debug)]
struct Entry {
    /// One residue per monomial the folded runs carried, ascending under
    /// grevlex. A residue is in `[1, M)`; a monomial no run carried is
    /// absent and reads as zero.
    residues: Vec<Residue>,
}

/// The Chinese remainder accumulator over one category.
///
/// The accumulator holds one entry per basis element of the category, in
/// basis order. An absent monomial contributes zero modulo that prime.
/// A new monomial starts at zero modulo the previous product.
///
/// Runs fold in the order the prime sequence produced them, never in
/// completion order.
#[derive(Clone, Debug)]
pub(crate) struct Accumulator {
    /// The product of the folded primes.
    modulus: BigInt,
    entries: Vec<Entry>,
    folded: usize,
}

impl Accumulator {
    /// Allocate one empty row per leading monomial of the winning category.
    pub(crate) fn new(rows: usize, limits: &ComputeLimits) -> Result<Self, RunError> {
        let slots = size_of::<Entry>().saturating_mul(rows);
        check_space(limits.memory, slots.saturating_add(size_of::<u64>()))?;
        Ok(Accumulator {
            modulus: BigInt::one(),
            entries: vec![
                Entry {
                    residues: Vec::new()
                };
                rows
            ],
            folded: 0,
        })
    }

    /// The product of the folded primes.
    pub(crate) fn modulus(&self) -> &BigInt {
        &self.modulus
    }

    /// The number of folded runs.
    pub(crate) fn folded(&self) -> usize {
        self.folded
    }

    /// The residues of the basis element at `index`, ascending under
    /// grevlex.
    pub(crate) fn residues(
        &self,
        index: usize,
    ) -> impl ExactSizeIterator<Item = (&Monomial, &BigInt)> {
        self.entries[index]
            .residues
            .iter()
            .map(|(monomial, residue)| (monomial, residue))
    }

    /// The number of basis elements.
    pub(crate) fn len(&self) -> usize {
        self.entries.len()
    }

    /// Fold the run `basis` modulo `p` into the accumulator.
    ///
    /// The category fixes the leading monomial of each row. The fold
    /// updates rows in place. On error, discard the accumulator and
    /// rebuild from the retained runs before retrying.
    pub(crate) fn fold(
        &mut self,
        basis: &[Polynomial],
        p: u64,
        limits: &ComputeLimits,
    ) -> Result<(), RunError> {
        debug_assert_eq!(
            basis.len(),
            self.entries.len(),
            "the category fixes the shape"
        );
        let inverse = Felt::from_residue(residue(&self.modulus, p)).inv(p);
        let mut term = 0;
        let mut tick = || {
            if let Some(stop) = limits.stop_every(term) {
                return Err(stop);
            }
            term += 1;
            Ok(())
        };
        let mut room = limits.memory.map(|_| self.fold_space(basis, p));
        for (entry, element) in self.entries.iter_mut().zip(basis) {
            let count = if let Some((held, per_term)) = &mut room {
                let added = entry.additions(element, &mut tick)?;
                *held = held.saturating_add(added.saturating_mul(*per_term));
                let scratch = entry.merge_bytes(added);
                check_space(limits.memory, held.saturating_add(scratch))?;
                added
            } else {
                element.terms.len().saturating_sub(entry.residues.len())
            };
            entry.merge(element, count, &mut tick, |held, value| {
                step(held, value, p, &self.modulus, inverse)
            })?;
        }

        self.modulus *= p;
        self.folded += 1;
        Ok(())
    }

    /// Every residue and the product in `step` fit below the next modulus.
    fn fold_space(&self, basis: &[Polynomial], p: u64) -> (usize, usize) {
        let bits = self.modulus.bits() + u64::from(p.ilog2() + 1);
        let limbs = usize::try_from(bits.div_ceil(64))
            .unwrap_or(usize::MAX)
            .saturating_mul(8);
        let nvars = basis.first().map_or(0, |f| f.ring().nvars());
        let per_term = limbs.saturating_add(size_of::<Residue>() + heap_exps_bytes(nvars));
        let base = size_of::<Entry>()
            .saturating_mul(self.entries.capacity())
            .saturating_add(limbs.saturating_mul(2));
        let held = self.entries.iter().fold(base, |bytes, entry| {
            bytes.saturating_add(per_term.saturating_mul(entry.residues.capacity()))
        });
        (held, per_term)
    }

    /// The heap bytes the accumulator holds.
    pub(crate) fn heap_bytes(&self, nvars: usize) -> usize {
        let exps = heap_exps_bytes(nvars);
        let bytes = limb_bytes(&self.modulus)
            .saturating_add(self.entries.capacity().saturating_mul(size_of::<Entry>()));
        self.entries.iter().fold(bytes, |bytes, entry| {
            let slots = entry
                .residues
                .capacity()
                .saturating_mul(size_of::<Residue>());
            entry
                .residues
                .iter()
                .fold(bytes.saturating_add(slots), |bytes, (_, value)| {
                    bytes.saturating_add(exps).saturating_add(limb_bytes(value))
                })
        })
    }
}

impl Entry {
    /// A bounded fold reserves the exact number of new slots before the merge.
    fn additions(
        &self,
        element: &Polynomial,
        tick: &mut impl FnMut() -> Result<(), RunError>,
    ) -> Result<usize, RunError> {
        if self.residues.is_empty() {
            return Ok(element.terms.len());
        }
        let mut previous = self.residues.iter().peekable();
        let mut added = 0;
        for term in &element.terms {
            tick()?;
            while previous.next_if(|(m, _)| *m < term.mono).is_some() {
                tick()?;
            }
            added += usize::from(previous.next_if(|(m, _)| *m == term.mono).is_none());
        }
        Ok(added)
    }

    /// The first fold keeps the new buffer. Later merges move both buffers
    /// into one, reusing the coefficient and exponent allocations.
    fn merge_bytes(&self, added: usize) -> usize {
        if added == 0 || self.residues.is_empty() {
            return 0;
        }
        self.residues
            .len()
            .saturating_add(added)
            .saturating_mul(size_of::<Residue>())
    }

    /// Both supports ascend and end at the same lead. Only new monomials
    /// need extra slots while the existing row is borrowed.
    fn merge(
        &mut self,
        element: &Polynomial,
        capacity: usize,
        tick: &mut impl FnMut() -> Result<(), RunError>,
        combine: impl Fn(&mut BigInt, u64),
    ) -> Result<(), RunError> {
        debug_assert!(
            self.residues
                .last()
                .is_none_or(|(m, _)| Some(m) == element.lm())
        );
        let mut added = Vec::with_capacity(capacity);
        let mut previous = self.residues.iter_mut().peekable();
        for term in &element.terms {
            tick()?;
            while let Some((_, held)) = previous.next_if(|(m, _)| *m < term.mono) {
                tick()?;
                combine(held, 0);
            }
            let value = term.coeff.value();
            if let Some((_, held)) = previous.next_if(|(m, _)| *m == term.mono) {
                combine(held, value);
            } else {
                let mut new = BigInt::ZERO;
                combine(&mut new, value);
                added.push((term.mono.clone(), new));
            }
        }
        debug_assert!(previous.next().is_none());
        if self.residues.is_empty() {
            self.residues = added;
        } else if !added.is_empty() {
            self.merge_new(added, tick)?;
        }
        Ok(())
    }

    // A support change needs a new sorted row. Stable rows keep their allocation.
    fn merge_new(
        &mut self,
        added: Vec<Residue>,
        tick: &mut impl FnMut() -> Result<(), RunError>,
    ) -> Result<(), RunError> {
        let mut merged = Vec::with_capacity(self.residues.len() + added.len());
        let mut previous = self.residues.drain(..).peekable();
        for new in added {
            while let Some(old) = previous.next_if(|(mono, _)| *mono < new.0) {
                tick()?;
                merged.push(old);
            }
            tick()?;
            merged.push(new);
        }
        for old in previous {
            tick()?;
            merged.push(old);
        }
        self.residues = merged;
        Ok(())
    }
}

/// Extend a residue modulo `modulus` to the value `value` modulo `p`.
/// The primes are distinct, so `modulus` has an inverse modulo `p`.
pub(crate) fn step(held: &mut BigInt, value: u64, p: u64, modulus: &BigInt, inverse: Felt) {
    let old = Felt::from_residue(residue(held, p));
    let difference = Felt::from_residue(value).sub(old, p);
    if !difference.is_zero() {
        *held += modulus * difference.mul(inverse, p).value();
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ComputeError;
    use crate::ring::PolynomialRing;
    use num_traits::{Signed, ToPrimitive};

    /// The residue in `[0, M)` that is `residues[i]` modulo `primes[i]`,
    /// solved directly.
    fn direct(residues: &[u64], primes: &[u64]) -> BigInt {
        let modulus: BigInt = primes.iter().fold(BigInt::one(), |held, p| held * p);
        let mut value = BigInt::ZERO;
        for (&residue, &p) in residues.iter().zip(primes) {
            let rest = &modulus / p;
            let inverse = Felt::from_residue(
                (&rest % p)
                    .to_u64()
                    .expect("a residue below the modulus fits a u64"),
            )
            .inv(p);
            value += &rest * inverse.mul(Felt::from_residue(residue), p).value();
        }
        value % modulus
    }

    fn ring(p: u64) -> PolynomialRing {
        PolynomialRing::prime_field(p, ["x", "y"]).expect("the modulus is prime")
    }

    #[test]
    fn folding_agrees_with_a_direct_solve() {
        let primes = [10007u64, 10009, 10037];
        let coefficients = [7u64, 5000, 9001];
        let bases: Vec<Vec<Polynomial>> = primes
            .iter()
            .zip(coefficients)
            .map(|(&p, coeff)| {
                let ring = ring(p);
                vec![
                    ring.polynomial([(1i64, [2, 0]), (coeff as i64, [0, 1])])
                        .expect("the exponent vectors match the ring"),
                ]
            })
            .collect();
        let mut accumulator = Accumulator::new(1, &ComputeLimits::default()).unwrap();
        let limits = ComputeLimits::default();
        for (basis, &p) in bases.iter().zip(&primes) {
            accumulator
                .fold(basis, p, &limits)
                .expect("no limit stops it");
        }
        assert_eq!(accumulator.folded(), 3);
        let held: Vec<BigInt> = accumulator
            .residues(0)
            .map(|(_, residue)| residue.clone())
            .collect();
        // The monomials run ascending: y first, then x^2.
        assert_eq!(held[0], direct(&coefficients, &primes));
        assert_eq!(held[1], direct(&[1, 1, 1], &primes));
    }

    #[test]
    fn a_bounded_fold_reuses_slots_and_charges_for_new_support() {
        let mut limits = ComputeLimits {
            memory: Some(0),
            ..ComputeLimits::default()
        };
        let exhausted = RunError::Compute(ComputeError::MemoryLimitExceeded);
        assert_eq!(Accumulator::new(1, &limits).unwrap_err(), exhausted);
        let mut accumulator = Accumulator::new(1, &ComputeLimits::default()).unwrap();
        let first = ring(5).polynomial([(1, [1, 0])]).unwrap();
        assert_eq!(
            accumulator.fold(std::slice::from_ref(&first), 5, &limits),
            Err(exhausted)
        );
        accumulator
            .fold(&[first], 5, &ComputeLimits::default())
            .unwrap();

        // These primes keep the modulus and the temporary product in one limb.
        limits.memory = Some(accumulator.heap_bytes(2) + size_of::<u64>());
        let stable = ring(7).polynomial([(1, [1, 0])]).unwrap();
        accumulator.fold(&[stable], 7, &limits).unwrap();
        let changed = ring(11).polynomial([(1, [1, 0]), (2, [0, 1])]).unwrap();
        assert_eq!(accumulator.fold(&[changed], 11, &limits), Err(exhausted));
    }

    #[test]
    fn a_fold_checks_limits_at_its_first_term() {
        let p = 10007u64;
        let ring = ring(p);
        let element = ring
            .polynomial([(1, [1, 0])])
            .expect("the exponent vectors match the ring");
        let mut accumulator = Accumulator::new(1, &ComputeLimits::default()).unwrap();
        let limits = ComputeLimits {
            deadline: Some(std::time::Instant::now()),
            ..ComputeLimits::default()
        };

        assert_eq!(
            accumulator.fold(&[element], p, &limits),
            Err(RunError::Compute(crate::ComputeError::Timeout))
        );
    }

    #[test]
    fn a_monomial_missing_from_either_run_contributes_zero() {
        let primes = [10007u64, 10009];
        let first = ring(primes[0]);
        let second = ring(primes[1]);
        let bases = [
            vec![
                first
                    .polynomial([(1i64, [2, 0]), (7i64, [1, 0])])
                    .expect("the exponent vectors match the ring"),
            ],
            vec![
                second
                    .polynomial([(1i64, [2, 0]), (3i64, [0, 1])])
                    .expect("the exponent vectors match the ring"),
            ],
        ];
        let limits = ComputeLimits {
            memory: Some(usize::MAX),
            ..ComputeLimits::default()
        };
        let mut accumulator = Accumulator::new(1, &limits).unwrap();
        for (basis, &p) in bases.iter().zip(&primes) {
            accumulator
                .fold(basis, p, &limits)
                .expect("no limit stops it");
        }
        let held: Vec<BigInt> = accumulator
            .residues(0)
            .map(|(_, residue)| residue.clone())
            .collect();
        assert_eq!(held[0], direct(&[0, 3], &primes)); // y
        assert_eq!(held[1], direct(&[7, 0], &primes)); // x
        assert!(held.iter().all(|residue| residue.is_positive()));
        assert!(accumulator.heap_bytes(2) > 0);
    }
}
