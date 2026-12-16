//! Prime-field point sets from saved computation records.

use std::fmt;
use std::mem::size_of;

use super::equality::Parsed;
use super::{EnvelopeDomain, EnvelopeError, ResultEnvelope, check};
use crate::compute::{Budget, ComputeLimits};
use crate::{Felt, Polynomial, PrimeField};

/// The solutions shared by the input and basis in a bounded prime-field grid.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PrimePoints {
    grid_size: usize,
    points: Vec<Vec<u64>>,
}

impl PrimePoints {
    /// The default maximum number of assignments in a prime-field grid.
    pub const DEFAULT_MAX_POINTS: usize = 4096;

    /// Return the number of assignments checked in the grid.
    pub fn grid_size(&self) -> usize {
        self.grid_size
    }

    /// Return the solutions in variable order and lexicographic grid order.
    pub fn points(&self) -> &[Vec<u64>] {
        &self.points
    }

    /// Return the solutions and discard the grid size.
    pub fn into_points(self) -> Vec<Vec<u64>> {
        self.points
    }

    /// Estimate the heap storage retained by the point vectors.
    pub fn estimated_heap_bytes(&self) -> usize {
        let row = self.points.first().map_or(0, |p| size_of_val(p.as_slice()));
        self.storage(row)
    }

    // Each coordinate vector is copied from a slice of the same length.
    fn storage(&self, row: usize) -> usize {
        self.points
            .capacity()
            .saturating_mul(size_of::<Vec<u64>>())
            .saturating_add(self.points.len().saturating_mul(row))
    }

    fn push(
        &mut self,
        point: &[u64],
        held: usize,
        limits: &ComputeLimits,
    ) -> Result<(), EnvelopeError> {
        let row = size_of_val(point);
        let live = held.saturating_add(self.storage(row));
        if self.points.len() == self.points.capacity() {
            let growth = self.points.capacity().max(1);
            let slots = self
                .points
                .len()
                .saturating_add(growth)
                .saturating_mul(size_of::<Vec<u64>>());
            check(limits, live.saturating_add(slots))?;
            self.points
                .try_reserve_exact(growth)
                .map_err(|_| EnvelopeError::MemoryLimitExceeded)?;
        }
        check(
            limits,
            held.saturating_add(self.storage(row)).saturating_add(row),
        )?;
        self.points.push(point.to_vec());
        Ok(())
    }
}

/// Why a point set could not be extracted from a saved record.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum PointError {
    /// The record failed to parse or the budget stopped the operation.
    Record(EnvelopeError),
    /// Point sets require a prime-field record.
    Rationals,
    /// The complete grid exceeds the requested assignment limit.
    GridLimit {
        /// The maximum number of assignments allowed by the caller.
        limit: usize,
    },
    /// The input and basis disagree at this point, in variable order.
    SolutionMismatch(Vec<u64>),
}

impl From<EnvelopeError> for PointError {
    fn from(error: EnvelopeError) -> Self {
        Self::Record(error)
    }
}

impl fmt::Display for PointError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Record(error) => error.fmt(f),
            Self::Rationals => f.write_str("a point classification requires a prime field"),
            Self::GridLimit { limit } => {
                write!(
                    f,
                    "the prime-field grid exceeds the limit of {limit} points"
                )
            }
            Self::SolutionMismatch(point) => {
                write!(
                    f,
                    "the input and basis have different solutions at {point:?}"
                )
            }
        }
    }
}

impl std::error::Error for PointError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Record(error) => Some(error),
            Self::Rationals | Self::GridLimit { .. } | Self::SolutionMismatch(_) => None,
        }
    }
}

pub(super) struct PointGrid {
    pub(super) system: Parsed<PrimeField>,
    pub(super) size: usize,
}

impl PointGrid {
    /// The parsed system and the current assignment.
    pub(super) fn held(&self) -> usize {
        self.system
            .held
            .saturating_add(self.system.ring.nvars() * size_of::<u64>())
    }

    /// Visit every solution in lexicographic order. A mismatch aborts
    /// the computation before the caller can return a partial result.
    pub(super) fn visit(
        &self,
        limits: &ComputeLimits,
        mut visit: impl FnMut(&[u64]) -> Result<(), EnvelopeError>,
    ) -> Result<(), PointError> {
        let Parsed {
            input, basis, ring, ..
        } = &self.system;
        let p = ring.modulus();
        let mut point = vec![0; ring.nvars()];
        for index in 0..self.size {
            poll(limits, index)?;
            let solution = vanishes(input, &point, p, limits)?;
            if solution != vanishes(basis, &point, p, limits)? {
                return Err(PointError::SolutionMismatch(point));
            }
            if solution {
                visit(&point)?;
            }
            advance(&mut point, p);
        }
        check(limits, 0)?;
        Ok(())
    }
}

fn advance(point: &mut [u64], modulus: u64) {
    for coordinate in point.iter_mut().rev() {
        *coordinate += 1;
        if *coordinate < modulus {
            break;
        }
        *coordinate = 0;
    }
}

impl ResultEnvelope {
    pub(super) fn point_grid(
        &self,
        limit: usize,
        limits: &ComputeLimits,
    ) -> Result<PointGrid, PointError> {
        check(limits, 0)?;
        let EnvelopeDomain::PrimeField { modulus } = *self.domain() else {
            return Err(PointError::Rationals);
        };
        let size = usize::try_from(modulus)
            .ok()
            .and_then(|p| p.checked_pow(self.variables().len().try_into().ok()?))
            .filter(|&n| n <= limit)
            .ok_or(PointError::GridLimit { limit })?;
        let grid = PointGrid {
            system: self.parse_prime(limits)?,
            size,
        };
        check(limits, grid.held())?;
        Ok(grid)
    }

    /// Return the common solutions in a bounded prime-field grid.
    ///
    /// The input and basis are evaluated at every assignment. Equal point
    /// sets do not establish ideal equality or the Gröbner property.
    pub fn points(&self, max_points: usize, budget: Budget) -> Result<PrimePoints, PointError> {
        let limits = ComputeLimits::of_budget(&budget);
        let grid = self.point_grid(max_points, &limits)?;
        let mut result = PrimePoints {
            grid_size: grid.size,
            points: Vec::new(),
        };
        grid.visit(&limits, |point| result.push(point, grid.held(), &limits))?;
        Ok(result)
    }
}

fn poll(limits: &ComputeLimits, index: usize) -> Result<(), PointError> {
    if let Some(stop) = limits.stop_every(index) {
        return Err(PointError::Record(super::stopped(stop)));
    }
    Ok(())
}

fn vanishes(
    polynomials: &[Polynomial],
    point: &[u64],
    modulus: u64,
    limits: &ComputeLimits,
) -> Result<bool, PointError> {
    for (i, polynomial) in polynomials.iter().enumerate() {
        poll(limits, i)?;
        let mut sum = Felt::default();
        'terms: for (index, (coefficient, exponents)) in polynomial.terms().enumerate() {
            poll(limits, index + 1)?;
            let mut value = *coefficient;
            for (&exponent, &coordinate) in exponents.iter().zip(point) {
                if exponent == 0 {
                    continue;
                }
                match coordinate {
                    0 => continue 'terms,
                    1 => {}
                    _ => {
                        value = mul_power(value, Felt::from_residue(coordinate), exponent, modulus)
                    }
                }
            }
            sum = sum.add(value, modulus);
        }
        if !sum.is_zero() {
            return Ok(false);
        }
    }
    Ok(true)
}

fn mul_power(mut value: Felt, mut base: Felt, exponent: u16, modulus: u64) -> Felt {
    let mut exponent = u64::from(exponent);
    if exponent >= modulus {
        // Keep the exponent positive when reducing it modulo p - 1.
        exponent = 1 + (exponent - 1) % (modulus - 1);
    }
    while exponent > 1 {
        if exponent & 1 == 1 {
            value = value.mul(base, modulus);
        }
        base = base.mul(base, modulus);
        exponent >>= 1;
    }
    value.mul(base, modulus)
}
