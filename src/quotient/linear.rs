//! Linear algebra over the coefficient field of a finite quotient.

use std::fmt;
use std::mem::size_of;

use crate::compute::{ComputeError, ComputeLimits, TICK};
use crate::poly::{Monomial, Polynomial};
use crate::ring::{Domain, DomainOps, PolynomialRing, PrimeField};

/// The resource meter shared by one finite quotient operation.
///
/// The caller charges the quotient basis before it constructs this meter.
/// Temporary vectors and matrices charge themselves through [`reserve`].
/// The count estimates live allocations and is not a process memory cap.
pub struct QuotientBudget<'a> {
    pub(super) limits: &'a ComputeLimits,
    held: usize,
}

impl<'a> QuotientBudget<'a> {
    /// Start a meter with bytes the caller already holds.
    pub(crate) fn new(limits: &'a ComputeLimits, held: usize) -> Result<Self, ComputeError> {
        let meter = QuotientBudget { limits, held };
        meter.check()?;
        Ok(meter)
    }

    pub(super) fn held(&self) -> usize {
        self.held
    }

    /// A nested operation starts with all outer allocations live.
    /// After it returns, the caller charges only the values it keeps.
    pub(super) fn child(&self, extra: usize) -> Result<Self, ComputeError> {
        Self::new(self.limits, self.held.saturating_add(extra))
    }

    /// Charge an allocation before it is made.
    pub(crate) fn reserve(&mut self, bytes: usize) -> Result<(), ComputeError> {
        self.check_stop()?;
        if let Some(limit) = self.limits.memory
            && self.held.saturating_add(bytes) > limit
        {
            return Err(ComputeError::MemoryLimitExceeded);
        }
        self.held = self.held.saturating_add(bytes);
        Ok(())
    }

    /// Release bytes after an allocation is dropped.
    pub(crate) fn release(&mut self, bytes: usize) {
        self.held = self.held.saturating_sub(bytes);
    }

    /// Check the deadline and the current memory estimate.
    pub(crate) fn check(&self) -> Result<(), ComputeError> {
        self.check_stop()?;
        if let Some(limit) = self.limits.memory
            && self.held > limit
        {
            return Err(ComputeError::MemoryLimitExceeded);
        }
        Ok(())
    }

    /// Check the deadline, including cancellation used by internal callers.
    fn check_stop(&self) -> Result<(), ComputeError> {
        match self.limits.stop() {
            Some(stop) => Err(stop.reported()),
            None => Ok(()),
        }
    }
}

/// A matrix for multiplication by one residue class.
///
/// The matrix is square. Its columns are the coordinates of multiplication
/// by the corresponding basis element, and its entries use row-major order.
/// `None` represents zero. The ring supplies the coefficient arithmetic and
/// the display format.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct MultiplicationMatrix<D: Domain = PrimeField> {
    ring: PolynomialRing<D>,
    dimension: usize,
    entries: Vec<Option<D::Coeff>>,
}

impl<D: Domain> MultiplicationMatrix<D> {
    pub(super) fn zero(
        ring: PolynomialRing<D>,
        dimension: usize,
        budget: &mut QuotientBudget<'_>,
    ) -> Result<Self, ComputeError> {
        let slots = dimension
            .checked_mul(dimension)
            .ok_or(ComputeError::MemoryLimitExceeded)?;
        budget.reserve(slots.saturating_mul(size_of::<Option<D::Coeff>>()))?;
        let mut entries = Vec::new();
        entries
            .try_reserve_exact(slots)
            .map_err(|_| ComputeError::MemoryLimitExceeded)?;
        for row in 0..dimension {
            if row.is_multiple_of(TICK) {
                budget.check()?;
            }
            entries.resize((row + 1) * dimension, None);
        }
        Ok(Self {
            ring,
            dimension,
            entries,
        })
    }

    pub(super) fn put(&mut self, row: usize, column: usize, value: D::Coeff) {
        self.entries[row * self.dimension + column] = Some(value);
    }

    /// The coefficient ring used by the matrix.
    pub fn ring(&self) -> &PolynomialRing<D> {
        &self.ring
    }

    /// The number of rows and columns.
    pub fn dimension(&self) -> usize {
        self.dimension
    }

    /// The entries in row-major order.
    pub fn entries(&self) -> &[Option<D::Coeff>] {
        &self.entries
    }

    /// Read one entry, or `None` for an out-of-range coordinate or zero.
    pub fn entry(&self, row: usize, column: usize) -> Option<&D::Coeff> {
        (row < self.dimension && column < self.dimension)
            .then(|| self.entries[row * self.dimension + column].as_ref())
            .flatten()
    }

    /// Take the row-major entries.
    pub fn into_entries(self) -> Vec<Option<D::Coeff>> {
        self.entries
    }
}

/// The residue owns the coefficients. Their storage stays live in the output.
pub(super) fn scatter<D: Domain>(
    residue: Polynomial<D>,
    meter: &mut QuotientBudget<'_>,
    mut write: impl FnMut(&Monomial, D::Coeff),
) -> Result<(), ComputeError> {
    meter.child(residue.retained_bytes())?;
    meter.reserve(residue.coefficient_bytes())?;
    for (i, term) in residue.terms.into_iter().enumerate() {
        if i.is_multiple_of(TICK) {
            meter.check()?;
        }
        write(&term.mono, term.coeff);
    }
    Ok(())
}

pub(super) fn coefficient_payload<O: DomainOps>(ops: &O, values: &[Option<O::Coeff>]) -> usize {
    values.iter().fold(0usize, |bytes, value| {
        bytes.saturating_add(
            value
                .as_ref()
                .map_or(0, |coefficient| ops.heap_bytes(coefficient)),
        )
    })
}

impl<D: Domain> fmt::Display for MultiplicationMatrix<D> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str("[")?;
        for row in 0..self.dimension {
            if row > 0 {
                f.write_str("; ")?;
            }
            self.write_row(row, f)?;
        }
        f.write_str("]")
    }
}

impl<D: Domain> MultiplicationMatrix<D> {
    fn write_row(&self, row: usize, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str("[")?;
        for column in 0..self.dimension {
            if column > 0 {
                f.write_str(", ")?;
            }
            self.write_entry(row, column, f)?;
        }
        f.write_str("]")
    }

    fn write_entry(&self, row: usize, column: usize, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self.entries[row * self.dimension + column].as_ref() {
            Some(coefficient) => self.ring.ops().write(coefficient, f),
            None => f.write_str("0"),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::compute::{Budget, ComputeLimits};
    use crate::ring::{Domain, DomainOps, Rationals};

    #[test]
    fn rational_matrix_payload_is_reserved_before_transfer() {
        let ring = PolynomialRing::<Rationals>::rationals(["x"]).expect("the rational ring builds");
        let source = ring
            .parse_polynomial("123456789012345678901234567890*x")
            .expect("the coefficient parses");
        let coefficient = source
            .leading_term()
            .expect("the source has a leading term")
            .0
            .clone();
        let payload = ring.ops().heap_bytes(&coefficient);
        assert!(payload > 0);
        let structural = size_of::<Option<<Rationals as Domain>::Coeff>>();
        let limits =
            ComputeLimits::of_budget(&Budget::new().memory_limit(structural + payload - 1));
        let mut budget = QuotientBudget::new(&limits, 0).expect("the empty meter fits");
        let mut matrix = MultiplicationMatrix::zero(ring, 1, &mut budget)
            .expect("the matrix slots fit without the payload");
        let error = scatter(source, &mut budget, |_, value| matrix.put(0, 0, value))
            .expect_err("the payload must fit before the matrix takes the coefficient");
        assert_eq!(matrix.entry(0, 0), None);
        assert_eq!(error, ComputeError::MemoryLimitExceeded);
    }
}
