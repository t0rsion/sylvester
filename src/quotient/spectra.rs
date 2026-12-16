//! Characteristic and minimal polynomials of finite quotient operators.

mod integral;

use std::fmt;
use std::mem::size_of;

use crate::compute::{ComputeError, TICK};
use crate::ring::{
    Domain, DomainOps, PolynomialRing, PrimeField, PrimeOps, RationalOps, Rationals,
};

use super::linear::{QuotientBudget, coefficient_payload};
use super::{
    CoordinateVector, FiniteQuotient, Parametrization, QuotientError, quotient_compute_error,
};

/// A polynomial in one indeterminate over a ring's coefficient field.
///
/// Coefficients are stored from the constant term upward. `None` represents
/// zero. Trailing zero coefficients are removed, and a zero polynomial keeps
/// one `None` entry so its coefficient slice is never empty.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct UnivariatePolynomial<D: Domain = PrimeField> {
    ring: PolynomialRing<D>,
    coefficients: Vec<Option<D::Coeff>>,
}

impl<D: Domain> UnivariatePolynomial<D> {
    fn from_coefficients(ring: PolynomialRing<D>, mut coefficients: Vec<Option<D::Coeff>>) -> Self {
        while coefficients.len() > 1 && matches!(coefficients.last(), Some(None)) {
            coefficients.pop();
        }
        if coefficients.is_empty() {
            coefficients.push(None);
        }
        Self { ring, coefficients }
    }

    /// The coefficient ring used by the polynomial.
    pub fn ring(&self) -> &PolynomialRing<D> {
        &self.ring
    }

    /// The coefficients from the constant term upward.
    pub fn coefficients(&self) -> &[Option<D::Coeff>] {
        &self.coefficients
    }

    /// Read the coefficient of `t^degree`, or `None` for zero.
    pub fn coefficient(&self, degree: usize) -> Option<&D::Coeff> {
        self.coefficients.get(degree).and_then(Option::as_ref)
    }

    /// The largest nonzero degree, or `None` for zero.
    pub fn degree(&self) -> Option<usize> {
        self.coefficients.iter().rposition(Option::is_some)
    }

    /// Report whether every coefficient is zero.
    pub fn is_zero(&self) -> bool {
        self.degree().is_none()
    }

    /// Take the low-first coefficients.
    pub fn into_coefficients(self) -> Vec<Option<D::Coeff>> {
        self.coefficients
    }

    /// Estimate heap bytes held by the coefficient vector and its values.
    ///
    /// Shared ring storage is excluded.
    pub fn estimated_heap_bytes(&self) -> usize {
        self.coefficients
            .capacity()
            .saturating_mul(size_of::<Option<D::Coeff>>())
            .saturating_add(coefficient_payload(self.ring.ops(), &self.coefficients))
    }
}

impl<D: Domain> fmt::Display for UnivariatePolynomial<D> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let ops = self.ring.ops();
        let mut first = true;
        for (degree, coefficient) in self.coefficients.iter().enumerate().rev() {
            let Some(coefficient) = coefficient else {
                continue;
            };
            write_univariate_term::<D>(f, ops, degree, coefficient, &mut first)?;
        }
        if first {
            f.write_str("0")?;
        }
        Ok(())
    }
}

fn write_univariate_term<D: Domain>(
    f: &mut fmt::Formatter<'_>,
    ops: &D::Ops,
    degree: usize,
    coefficient: &D::Coeff,
    first: &mut bool,
) -> fmt::Result {
    let negative = ops.is_negative(coefficient);
    write_univariate_sign(f, *first, negative)?;
    let magnitude = if negative {
        ops.neg(coefficient)
    } else {
        coefficient.clone()
    };
    let coefficient_written = !ops.is_one(&magnitude) || degree == 0;
    if coefficient_written {
        ops.write(&magnitude, f)?;
    }
    write_univariate_power(f, degree, coefficient_written)?;
    *first = false;
    Ok(())
}

fn write_univariate_sign(f: &mut fmt::Formatter<'_>, first: bool, negative: bool) -> fmt::Result {
    match (first, negative) {
        (true, true) => f.write_str("-"),
        (true, false) => Ok(()),
        (false, true) => f.write_str(" - "),
        (false, false) => f.write_str(" + "),
    }
}

fn write_univariate_power(
    f: &mut fmt::Formatter<'_>,
    degree: usize,
    coefficient_written: bool,
) -> fmt::Result {
    if degree == 0 {
        return Ok(());
    }
    if coefficient_written {
        f.write_str("*")?;
    }
    match degree {
        1 => f.write_str("t"),
        _ => write!(f, "t^{degree}"),
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub enum Kind {
    Characteristic,
    Minimal,
}

/// Pivots use the first nonzero coordinate. The weight is a polynomial in
/// the operator applied to this chain's seed, modulo all completed chains.
struct Pivot<D: Domain> {
    vector: CoordinateVector<D>,
    weight: CoordinateVector<D>,
    neg_inverse: D::Coeff,
}

struct Krylov<'a, 'b, D: Domain> {
    ops: &'a D::Ops,
    columns: &'a [CoordinateVector<D>],
    meter: &'a mut QuotientBudget<'b>,
}

pub(super) fn compute<D: Domain>(
    ring: &PolynomialRing<D>,
    columns: &[CoordinateVector<D>],
    kind: Kind,
    meter: &mut QuotientBudget<'_>,
) -> Result<UnivariatePolynomial<D>, ComputeError> {
    let coefficients = ring.ops().spectrum(columns, kind, meter)?;
    meter.check()?;
    Ok(UnivariatePolynomial::from_coefficients(
        ring.clone(),
        coefficients,
    ))
}

pub(super) fn parametrize<D: Domain>(
    quotient: &FiniteQuotient<D>,
    columns: &[CoordinateVector<D>],
    meter: &mut QuotientBudget<'_>,
) -> Result<Option<Parametrization<D>>, QuotientError> {
    let ring = quotient.ring();
    let n = columns.len();
    let mut krylov: Krylov<'_, '_, D> = Krylov {
        ops: ring.ops(),
        columns,
        meter,
    };
    let mut pivots = krylov.pivots().map_err(quotient_compute_error)?;
    // The first standard monomial is 1. Its first dependence has
    // degree n exactly when the parameter generates the algebra.
    let relation = if n == 0 {
        krylov.unit(1, 0)
    } else {
        krylov.cyclic_factor(&mut pivots, 0)
    }
    .map_err(quotient_compute_error)?;
    if relation.len() != n + 1 {
        return Ok(None);
    }
    let variables = krylov.variables(quotient, &pivots)?;
    krylov.meter.check().map_err(quotient_compute_error)?;
    Ok(Some(Parametrization {
        minimal_polynomial: UnivariatePolynomial::from_coefficients(ring.clone(), relation),
        variable_polynomials: variables,
    }))
}

pub trait SpectralOps: DomainOps {
    fn spectrum(
        &self,
        columns: &[Vec<Option<Self::Coeff>>],
        kind: Kind,
        meter: &mut QuotientBudget<'_>,
    ) -> Result<Vec<Option<Self::Coeff>>, ComputeError>;
}

impl SpectralOps for PrimeOps {
    fn spectrum(
        &self,
        columns: &[CoordinateVector<PrimeField>],
        kind: Kind,
        meter: &mut QuotientBudget<'_>,
    ) -> Result<CoordinateVector<PrimeField>, ComputeError> {
        Krylov::<PrimeField> {
            ops: self,
            columns,
            meter,
        }
        .polynomial(kind)
    }
}

impl SpectralOps for RationalOps {
    fn spectrum(
        &self,
        columns: &[CoordinateVector<Rationals>],
        kind: Kind,
        meter: &mut QuotientBudget<'_>,
    ) -> Result<CoordinateVector<Rationals>, ComputeError> {
        // A weighted shift needs no elimination before its last column.
        if columns.len() >= 8 && !is_shift(columns, meter)? {
            match integral::reconstruct(columns, kind, meter.child(0)?) {
                Ok(Some(coefficients)) => {
                    let slots = coefficients
                        .capacity()
                        .saturating_mul(size_of::<Option<Self::Coeff>>());
                    meter
                        .reserve(slots.saturating_add(coefficient_payload(self, &coefficients)))?;
                    return Ok(coefficients);
                }
                Ok(None) | Err(ComputeError::MemoryLimitExceeded) => (),
                Err(error) => return Err(error),
            }
        }
        Krylov::<Rationals> {
            ops: self,
            columns,
            meter,
        }
        .polynomial(kind)
    }
}

fn is_shift(
    columns: &[CoordinateVector<Rationals>],
    meter: &QuotientBudget<'_>,
) -> Result<bool, ComputeError> {
    for (i, column) in columns.iter().take(columns.len() - 1).enumerate() {
        meter.check()?;
        if column
            .iter()
            .enumerate()
            .any(|(j, x)| x.is_some() != (j == i + 1))
        {
            return Ok(false);
        }
    }
    Ok(true)
}

impl<D: Domain> Krylov<'_, '_, D> {
    fn pivots(&mut self) -> Result<Vec<Option<Pivot<D>>>, ComputeError> {
        let n = self.columns.len();
        self.meter
            .reserve(n.saturating_mul(size_of::<Option<Pivot<D>>>()))?;
        Ok((0..n).map(|_| None).collect())
    }

    fn variables(
        &mut self,
        quotient: &FiniteQuotient<D>,
        pivots: &[Option<Pivot<D>>],
    ) -> Result<Vec<UnivariatePolynomial<D>>, QuotientError> {
        let ring = quotient.ring();
        self.meter
            .reserve(
                ring.nvars()
                    .saturating_mul(size_of::<UnivariatePolynomial<D>>()),
            )
            .map_err(quotient_compute_error)?;
        let mut variables = Vec::with_capacity(ring.nvars());
        let held = quotient.retained_bytes();
        for index in 0..ring.nvars() {
            // The coordinate operation charges the quotient itself.
            let extra = self.meter.held().saturating_sub(held);
            let local = FiniteQuotient::<D>::nested_limits(self.meter.limits, extra)?;
            let variable = ring.generator(index).expect("index in ring order");
            let vector = quotient.coordinates_with_limits(&variable, &local)?;
            drop(variable);
            let weights = self
                .express(pivots, vector)
                .map_err(quotient_compute_error)?;
            variables.push(UnivariatePolynomial::from_coefficients(
                ring.clone(),
                weights,
            ));
        }
        Ok(variables)
    }

    fn polynomial(&mut self, kind: Kind) -> Result<CoordinateVector<D>, ComputeError> {
        let n = self.columns.len();
        let mut pivots = self.pivots()?;
        let mut product = self.unit(1, 0)?;
        for seed in 0..n {
            if pivots[seed].is_some() {
                continue;
            }
            let factor = self.cyclic_factor(&mut pivots, seed)?;
            // The first standard monomial is 1. If p(A)1 = p(a) = 0,
            // multiplication by p(a) kills the whole quotient.
            if matches!(kind, Kind::Minimal) {
                return Ok(factor);
            }
            product = self.multiply(product, factor)?;
            self.close_chain(&mut pivots)?;
        }
        Ok(product)
    }

    // Each chain spans an invariant subspace modulo its predecessors.
    // Its first monic relation gives the characteristic polynomial of
    // that cyclic block. The full determinant is the product of the factors.
    fn cyclic_factor(
        &mut self,
        pivots: &mut [Option<Pivot<D>>],
        seed: usize,
    ) -> Result<CoordinateVector<D>, ComputeError> {
        let mut vector = self.unit(pivots.len(), seed)?;
        let mut weight = self.unit(1, 0)?;
        while let Some(index) = self.reduce(pivots, &mut vector, &mut weight)? {
            let lead = vector[index].as_ref().expect("a pivot has a nonzero lead");
            let ops = self.ops;
            let neg_inverse = self.scalar(ops.heap_bytes(lead), || ops.neg(&ops.inv(lead)))?;
            let image = self.apply(&vector)?;
            let shifted = self.shift(&weight)?;
            pivots[index] = Some(Pivot {
                vector,
                weight,
                neg_inverse,
            });
            vector = image;
            weight = shifted;
        }
        self.discard(vector);
        Ok(weight)
    }

    fn reduce(
        &mut self,
        pivots: &[Option<Pivot<D>>],
        vector: &mut [Option<D::Coeff>],
        weight: &mut [Option<D::Coeff>],
    ) -> Result<Option<usize>, ComputeError> {
        let ops = self.ops;
        for (index, pivot) in pivots.iter().enumerate() {
            self.poll(index)?;
            let Some(lead) = &vector[index] else { continue };
            let Some(pivot) = pivot else {
                return Ok(Some(index));
            };
            let bytes = ops
                .heap_bytes(lead)
                .saturating_add(ops.heap_bytes(&pivot.neg_inverse));
            let scale = self.scalar(bytes, || ops.mul(lead, &pivot.neg_inverse))?;
            self.add_multiple(&mut vector[index..], &pivot.vector[index..], &scale)?;
            self.add_multiple(weight, &pivot.weight, &scale)?;
            self.meter.release(ops.heap_bytes(&scale));
        }
        Ok(None)
    }

    fn close_chain(&mut self, pivots: &mut [Option<Pivot<D>>]) -> Result<(), ComputeError> {
        // Completed pivots represent zero in the next cyclic quotient.
        for (i, slot) in pivots.iter_mut().enumerate() {
            self.poll(i)?;
            if let Some(pivot) = slot {
                self.discard(std::mem::take(&mut pivot.weight));
            }
        }
        Ok(())
    }

    fn apply(&mut self, vector: &[Option<D::Coeff>]) -> Result<CoordinateVector<D>, ComputeError> {
        let mut result = self.zeros(vector.len())?;
        for (i, value) in vector.iter().enumerate() {
            self.poll(i)?;
            if let Some(scale) = value {
                self.add_multiple(&mut result, &self.columns[i], scale)?;
            }
        }
        Ok(result)
    }

    fn multiply(
        &mut self,
        left: CoordinateVector<D>,
        right: CoordinateVector<D>,
    ) -> Result<CoordinateVector<D>, ComputeError> {
        let mut result = self.zeros(left.len() + right.len() - 1)?;
        for (i, coefficient) in right.iter().enumerate() {
            self.poll(i)?;
            if let Some(scale) = coefficient {
                self.add_multiple(&mut result[i..], &left, scale)?;
            }
        }
        self.discard(left);
        self.discard(right);
        Ok(result)
    }

    fn add_multiple(
        &mut self,
        result: &mut [Option<D::Coeff>],
        source: &[Option<D::Coeff>],
        factor: &D::Coeff,
    ) -> Result<(), ComputeError> {
        debug_assert!(result.len() >= source.len());
        let ops = self.ops;
        for (i, (slot, value)) in result.iter_mut().zip(source).enumerate() {
            self.poll(i)?;
            let Some(value) = value else { continue };
            let old = slot.as_ref().map_or(0, |x| ops.heap_bytes(x));
            let input = old
                .saturating_add(ops.heap_bytes(value))
                .saturating_add(ops.heap_bytes(factor));
            let bound = self.scratch(input)?;
            let product = ops.mul(factor, value);
            *slot = match slot {
                None => Some(product),
                Some(x) => ops.add(x, &product),
            };
            let actual = slot.as_ref().map_or(0, |x| ops.heap_bytes(x));
            self.settle(bound.saturating_add(old), actual)?;
        }
        Ok(())
    }

    // A pivot stores v = w(a). Reducing a variable vector to zero
    // accumulates a weight w with x_i + w(a) = 0.
    fn express(
        &mut self,
        pivots: &[Option<Pivot<D>>],
        mut vector: CoordinateVector<D>,
    ) -> Result<CoordinateVector<D>, ComputeError> {
        self.meter.reserve(self.vector_bytes(&vector))?;
        let mut weight = self.zeros(pivots.len().max(1))?;
        let remainder = self.reduce(pivots, &mut vector, &mut weight)?;
        debug_assert!(
            remainder.is_none(),
            "a spanning chain has a pivot in every column"
        );
        self.discard(vector);
        self.negate(&mut weight)?;
        Ok(weight)
    }

    fn negate(&mut self, vector: &mut [Option<D::Coeff>]) -> Result<(), ComputeError> {
        for (index, slot) in vector.iter_mut().enumerate() {
            self.poll(index)?;
            let Some(value) = slot else { continue };
            let old = self.ops.heap_bytes(value);
            let bound = self.scratch(old)?;
            let negated = self.ops.neg(value);
            let actual = self.ops.heap_bytes(&negated);
            *slot = Some(negated);
            self.settle(bound.saturating_add(old), actual)?;
        }
        Ok(())
    }

    fn scalar(
        &mut self,
        bytes: usize,
        f: impl FnOnce() -> D::Coeff,
    ) -> Result<D::Coeff, ComputeError> {
        let bound = self.scratch(bytes)?;
        let value = f();
        self.settle(bound, self.ops.heap_bytes(&value))?;
        Ok(value)
    }

    fn scratch(&mut self, bytes: usize) -> Result<usize, ComputeError> {
        // Rational products and sums can hold unreduced intermediates.
        let bound = bytes.saturating_mul(8);
        if bound != 0 {
            self.meter.reserve(bound)?;
        }
        Ok(bound)
    }

    fn settle(&mut self, reserved: usize, actual: usize) -> Result<(), ComputeError> {
        if actual > reserved {
            self.meter.reserve(actual - reserved)?;
        } else {
            self.meter.release(reserved - actual);
        }
        Ok(())
    }

    fn unit(&mut self, n: usize, index: usize) -> Result<CoordinateVector<D>, ComputeError> {
        let mut vector = self.zeros(n)?;
        let one = self.ops.one();
        self.meter.reserve(self.ops.heap_bytes(&one))?;
        vector[index] = Some(one);
        Ok(vector)
    }

    fn shift(&mut self, weight: &[Option<D::Coeff>]) -> Result<CoordinateVector<D>, ComputeError> {
        let mut result = self.zeros(weight.len() + 1)?;
        self.meter.reserve(coefficient_payload(self.ops, weight))?;
        result[1..].clone_from_slice(weight);
        Ok(result)
    }

    fn zeros(&mut self, len: usize) -> Result<CoordinateVector<D>, ComputeError> {
        self.meter
            .reserve(len.saturating_mul(size_of::<Option<D::Coeff>>()))?;
        Ok(vec![None; len])
    }

    fn vector_bytes(&self, vector: &CoordinateVector<D>) -> usize {
        vector
            .capacity()
            .saturating_mul(size_of::<Option<D::Coeff>>())
            .saturating_add(coefficient_payload(self.ops, vector))
    }

    fn discard(&mut self, vector: CoordinateVector<D>) {
        self.meter.release(self.vector_bytes(&vector));
    }

    fn poll(&self, index: usize) -> Result<(), ComputeError> {
        if index.is_multiple_of(TICK) {
            self.meter.check()?;
        }
        Ok(())
    }
}
