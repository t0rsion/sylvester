//! Exact spectra over Q by reduction of an integer matrix.

use std::mem::size_of;

use num_bigint::BigInt;
use num_integer::Integer;
use num_rational::BigRational;
use num_traits::{One, Signed, Zero};

use crate::compute::modular::{crt, primes::Sequence};
use crate::compute::{ComputeError, TICK};
use crate::ring::field::{Felt, PrimeOps, residue};
use crate::ring::rational::limb_bytes;
use crate::ring::{PrimeField, Rationals};

use super::{CoordinateVector, Kind, QuotientBudget, SpectralOps};

type Column = CoordinateVector<Rationals>;

/// For B = A / content, the product of 1 + each column sum of |B| bounds
/// every coefficient of det(tI - B). Expanding the product allows all row
/// choices, including those repeated rows the determinant omits.
struct Bounds {
    content: BigRational,
    norm: BigInt,
    twice_bound: BigInt,
}

impl Bounds {
    fn of(columns: &[Column], meter: &mut QuotientBudget<'_>) -> Result<Self, ComputeError> {
        let content = content(columns, meter)?;
        let mut norm = BigInt::zero();
        let mut twice_bound = BigInt::from(2);
        meter.reserve(limb_bytes(&twice_bound))?;
        for column in columns {
            let sum = column_norm(column, &content, meter)?;
            let old = limb_bytes(&twice_bound).saturating_add(limb_bytes(&norm));
            let scratch = old.saturating_add(limb_bytes(&sum)).saturating_mul(4);
            meter.child(scratch)?;
            twice_bound *= &sum + 1u32;
            norm = norm.max(sum);
            let new = limb_bytes(&twice_bound).saturating_add(limb_bytes(&norm));
            meter.reserve(new.saturating_sub(old))?;
        }
        Ok(Self {
            content,
            norm,
            twice_bound,
        })
    }

    fn try_prime(
        &self,
        lift: &mut Lift,
        columns: &[Column],
        kind: Kind,
        scale: Felt,
        p: u64,
        meter: &QuotientBudget<'_>,
    ) -> Result<Option<Column>, ComputeError> {
        let n = columns.len();
        let mut work = lift.work(meter, n)?;
        let image = modular(columns, kind, scale, p, &mut work.child(0)?)?;
        if image.len() < lift.coefficients.len() {
            return Ok(None);
        }
        let live = work.child(image.capacity().saturating_mul(size_of::<Option<Felt>>()))?;
        lift.combine(&image, p, &live)?;
        drop(image);
        if self.sufficient(lift, n, &work)? {
            return lift.unscale(&self.content, &mut work).map(Some);
        }
        Ok(None)
    }

    fn sufficient(
        &self,
        lift: &Lift,
        dimension: usize,
        meter: &QuotientBudget<'_>,
    ) -> Result<bool, ComputeError> {
        // Full modular degree also proves that the unit is cyclic over Q.
        if lift.coefficients.len() == dimension + 1 {
            return Ok(lift.modulus > self.twice_bound);
        }
        // r(B)1 vanishes modulo M. The column norm bounds its 1-norm by
        // sum |r_i| ||B||^i. Below M, every coordinate must vanish in Z.
        meter.child(limb_bytes(&self.norm).saturating_mul(2))?;
        let mut bound = BigInt::zero();
        for coefficient in lift.coefficients.iter().rev() {
            meter.check()?;
            bound *= &self.norm;
            bound += lift.center(coefficient).abs();
            if bound >= lift.modulus && !self.norm.is_zero() {
                return Ok(false);
            }
        }
        Ok(bound < lift.modulus)
    }
}

/// Divide the matrix by the gcd of numerators over the lcm of denominators.
/// Every entry is reduced, so these two integers are coprime.
fn content(
    columns: &[Column],
    meter: &mut QuotientBudget<'_>,
) -> Result<BigRational, ComputeError> {
    let mut gcd = BigInt::zero();
    let mut lcm = BigInt::one();
    meter.reserve(limb_bytes(&lcm).saturating_mul(2))?;
    for (i, slot) in columns.iter().flatten().enumerate() {
        if i.is_multiple_of(TICK) {
            meter.check()?;
        }
        let Some(value) = slot else { continue };
        if !gcd.is_one() {
            update(&mut gcd, value.numer(), Integer::gcd, meter)?;
        }
        if !value.is_integer() {
            update(&mut lcm, value.denom(), Integer::lcm, meter)?;
        }
    }
    // The zero matrix has no denominator to clear.
    let gcd = gcd.max(BigInt::one());
    Ok(BigRational::new_raw(gcd, lcm))
}

fn update(
    held: &mut BigInt,
    next: &BigInt,
    combine: fn(&BigInt, &BigInt) -> BigInt,
    meter: &mut QuotientBudget<'_>,
) -> Result<(), ComputeError> {
    if held.magnitude() == next.magnitude() {
        return Ok(());
    }
    let old = limb_bytes(held);
    meter.child(old.saturating_add(limb_bytes(next)).saturating_mul(4))?;
    *held = combine(held, next);
    meter.release(old);
    meter.reserve(limb_bytes(held))
}

fn column_norm(
    column: &Column,
    content: &BigRational,
    meter: &QuotientBudget<'_>,
) -> Result<BigInt, ComputeError> {
    let mut sum = BigInt::zero();
    for (i, slot) in column.iter().enumerate() {
        if i.is_multiple_of(TICK) {
            meter.check()?;
        }
        if let Some(value) = slot {
            let growth = limb_bytes(content.denom()).saturating_add(limb_bytes(value.numer()));
            meter.child(growth.saturating_add(limb_bytes(&sum)).saturating_mul(4))?;
            let mut numerator = value.numer().abs();
            if !content.numer().is_one() {
                numerator /= content.numer();
            }
            sum += (content.denom() / value.denom()) * numerator;
        }
    }
    Ok(sum)
}

/// For the minimal polynomial, a prime can lower the rank of the Krylov
/// matrix. A nonzero minor modulo p is nonzero over Q, so the largest
/// degree seen is a lower bound. Discard residues of smaller degrees.
struct Lift {
    modulus: BigInt,
    coefficients: Vec<BigInt>,
}

impl Lift {
    // Each residue and the modulus grow by at most one limb per prime.
    // Reserve one row plus scratch for the current CRT step and norm test.
    fn work<'a>(
        &self,
        meter: &QuotientBudget<'a>,
        n: usize,
    ) -> Result<QuotientBudget<'a>, ComputeError> {
        let width = limb_bytes(&self.modulus).saturating_add(size_of::<u64>());
        meter.child((n + 12).saturating_mul(width))
    }

    fn combine(
        &mut self,
        image: &[Option<Felt>],
        p: u64,
        meter: &QuotientBudget<'_>,
    ) -> Result<(), ComputeError> {
        if self.coefficients.len() < image.len() {
            self.modulus = BigInt::one();
            self.coefficients.clear();
            self.coefficients.resize_with(image.len(), BigInt::zero);
        }
        let inverse = Felt::from_residue(residue(&self.modulus, p)).inv(p);
        for (i, (slot, fresh)) in self.coefficients.iter_mut().zip(image).enumerate() {
            if i.is_multiple_of(TICK) {
                meter.check()?;
            }
            crt::step(
                slot,
                fresh.map_or(0, Felt::value),
                p,
                &self.modulus,
                inverse,
            );
        }
        self.modulus *= p;
        Ok(())
    }

    fn center(&self, value: &BigInt) -> BigInt {
        if value + value > self.modulus {
            value - &self.modulus
        } else {
            value.clone()
        }
    }

    fn unscale(
        &self,
        content: &BigRational,
        meter: &mut QuotientBudget<'_>,
    ) -> Result<Column, ComputeError> {
        let mut numerator = BigInt::one();
        let mut denominator = BigInt::one();
        let count = self.coefficients.len();
        meter.reserve(count.saturating_mul(size_of::<Option<BigRational>>()))?;
        let mut result = Vec::with_capacity(count);
        let first = self
            .coefficients
            .iter()
            .position(|value| !value.is_zero())
            .expect("monic lift");
        // Multiply the coefficient of t^(d-i) by content^i. Stop at the
        // lowest nonzero coefficient to avoid forming unused large powers.
        let growth = limb_bytes(content.numer()).saturating_add(limb_bytes(content.denom()));
        for (i, value) in self.coefficients[first..].iter().rev().enumerate() {
            let width = limb_bytes(&numerator)
                .saturating_add(limb_bytes(&denominator))
                .saturating_add(growth)
                .saturating_add(limb_bytes(value));
            meter.child(width.saturating_mul(6))?;
            if i != 0 {
                numerator *= content.numer();
                denominator *= content.denom();
            }
            let entry = if value.is_zero() {
                None
            } else {
                let coefficient = rescale(self.center(value), &numerator, &denominator);
                meter.reserve(
                    limb_bytes(coefficient.numer()).saturating_add(limb_bytes(coefficient.denom())),
                )?;
                Some(coefficient)
            };
            result.push(entry);
        }
        result.resize_with(count, || None);
        result.reverse();
        Ok(result)
    }
}

fn rescale(value: BigInt, numerator: &BigInt, denominator: &BigInt) -> BigRational {
    if denominator.is_one() {
        return BigRational::from_integer(value * numerator);
    }
    // The powers of the content numerator and denominator remain coprime.
    let (top, bottom) = BigRational::new(value, denominator.clone()).into_raw();
    BigRational::new_raw(top * numerator, bottom)
}

pub(super) fn reconstruct(
    columns: &[Column],
    kind: Kind,
    mut meter: QuotientBudget<'_>,
) -> Result<Option<Column>, ComputeError> {
    let bounds = Bounds::of(columns, &mut meter)?;
    let mut primes = Sequence::new();
    let n = columns.len();
    meter.reserve((n + 1).saturating_mul(size_of::<BigInt>()))?;
    let mut lift = Lift {
        modulus: BigInt::one(),
        coefficients: Vec::with_capacity(n + 1),
    };
    while let Some(p) = primes
        .next_prime(meter.limits)
        .map_err(|stop| stop.reported())?
    {
        let numerator = Felt::from_residue(residue(bounds.content.numer(), p));
        let denominator = Felt::from_residue(residue(bounds.content.denom(), p));
        if numerator.is_zero() || denominator.is_zero() {
            continue;
        }
        let scale = denominator.div(numerator, p);
        if let Some(polynomial) = bounds.try_prime(&mut lift, columns, kind, scale, p, &meter)? {
            return Ok(Some(polynomial));
        }
    }
    Ok(None)
}

fn modular(
    columns: &[Column],
    kind: Kind,
    scale: Felt,
    p: u64,
    meter: &mut QuotientBudget<'_>,
) -> Result<CoordinateVector<PrimeField>, ComputeError> {
    let n = columns.len();
    let bytes = n
        .saturating_mul(size_of::<Option<Felt>>())
        .saturating_add(size_of::<CoordinateVector<PrimeField>>());
    meter.reserve(n.saturating_mul(bytes))?;
    let mut matrix = Vec::with_capacity(n);
    for column in columns {
        let mut values = Vec::with_capacity(n);
        for (i, slot) in column.iter().enumerate() {
            if i.is_multiple_of(TICK) {
                meter.check()?;
            }
            values.push(slot.as_ref().and_then(|value| image(value, scale, p)));
        }
        matrix.push(values);
    }
    PrimeOps::new(p).spectrum(&matrix, kind, meter)
}

fn image(value: &BigRational, scale: Felt, p: u64) -> Option<Felt> {
    let numerator = Felt::from_residue(residue(value.numer(), p));
    if numerator.is_zero() {
        return None;
    }
    let denominator = Felt::from_residue(residue(value.denom(), p));
    Some(numerator.mul(scale, p).div(denominator, p))
}
