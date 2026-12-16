//! Standard monomials of a finite monomial quotient.

use std::mem::size_of;

use crate::compute::TICK;
use crate::ideal::GroebnerBasis;
use crate::poly::{Monomial, Polynomial};
use crate::ring::Domain;

use super::{QuotientBudget, QuotientError, quotient_compute_error};

/// The standard monomials in ascending grevlex order.
#[derive(Clone, Debug, Default)]
pub(super) struct Staircase {
    pub(super) basis: Vec<Vec<u16>>,
    /// Exclusive end of each total degree in `basis`.
    ends: Vec<usize>,
}

impl Staircase {
    pub(super) fn index(&self, mono: &Monomial) -> usize {
        let degree = mono.deg as usize;
        let start = if degree == 0 {
            0
        } else {
            self.ends[degree - 1]
        };
        let rows = &self.basis[start..self.ends[degree]];
        start
            + rows
                .binary_search_by(|row| Monomial::cmp_same_degree(row, &mono.exps))
                .expect("each normal form term is a standard monomial")
    }

    pub(super) fn retained_bytes(&self, nvars: usize) -> usize {
        self.basis
            .capacity()
            .saturating_mul(size_of::<Vec<u16>>())
            .saturating_add(self.basis.len().saturating_mul(nvars * size_of::<u16>()))
            .saturating_add(self.ends.capacity().saturating_mul(size_of::<usize>()))
    }
}

/// Each nonconstant monomial has one parent. Remove the first variable
/// with a positive exponent. A standard monomial has a standard parent.
/// Appending variables in reverse order visits each degree in grevlex.
pub(super) fn build<D: Domain>(
    source: &GroebnerBasis<D>,
    meter: &mut QuotientBudget<'_>,
) -> Result<Staircase, QuotientError> {
    meter.check().map_err(quotient_compute_error)?;
    // The reduced basis of the unit ideal consists of 1 alone.
    if matches!(&source[..], [one] if one.degree() == Some(0)) {
        return Ok(Staircase::default());
    }
    let bounds = Bounds::of(source, meter)?;
    enumerate(&bounds, meter)
}

fn enumerate(
    bounds: &Bounds<'_>,
    meter: &mut QuotientBudget<'_>,
) -> Result<Staircase, QuotientError> {
    let mut staircase = Staircase::default();
    let nvars = bounds.powers.len();
    let rows = &mut staircase.basis;
    room_for_one(rows, meter)?;
    meter
        .reserve(nvars * size_of::<u16>())
        .map_err(quotient_compute_error)?;
    rows.push(vec![0; nvars]);
    let mut first = 0;
    while first < rows.len() {
        let end = rows.len();
        room_for_one(&mut staircase.ends, meter)?;
        staircase.ends.push(end);
        for parent in first..end {
            bounds.children(rows, parent, meter)?;
        }
        first = end;
    }
    meter.check().map_err(quotient_compute_error)?;
    Ok(staircase)
}

struct Bounds<'a> {
    powers: Vec<u16>,
    mixed: Vec<&'a Monomial>,
}

impl<'a> Bounds<'a> {
    fn of<D: Domain>(
        source: &'a GroebnerBasis<D>,
        meter: &mut QuotientBudget<'_>,
    ) -> Result<Self, QuotientError> {
        let n = source.ring().nvars();
        meter
            .reserve(n * size_of::<u16>())
            .map_err(quotient_compute_error)?;
        let mut powers = vec![0; n];
        let mut mixed = Vec::new();
        for lead in source.iter().filter_map(Polynomial::lm) {
            meter.check().map_err(quotient_compute_error)?;
            if let Some(variable) = lead.exps.iter().position(|&e| u32::from(e) == lead.deg) {
                powers[variable] = lead.exps[variable];
            } else {
                room_for_one(&mut mixed, meter)?;
                mixed.push(lead);
            }
        }
        if powers.contains(&0) {
            return Err(QuotientError::NotFinite);
        }
        Ok(Self { powers, mixed })
    }

    fn children(
        &self,
        rows: &mut Vec<Vec<u16>>,
        parent: usize,
        meter: &mut QuotientBudget<'_>,
    ) -> Result<(), QuotientError> {
        let row = &rows[parent];
        let stop = row
            .iter()
            .position(|&x| x != 0)
            .map_or(row.len(), |i| i + 1);
        meter.check().map_err(quotient_compute_error)?;
        for variable in (0..stop).rev() {
            let row = &rows[parent];
            // The parent exponent is below a pure power that fits in u16.
            let exponent = row[variable] + 1;
            if exponent == self.powers[variable] || self.blocked(row, variable, exponent, meter)? {
                continue;
            }
            room_for_one(rows, meter)?;
            meter
                .reserve(self.powers.len() * size_of::<u16>())
                .map_err(quotient_compute_error)?;
            let mut child = rows[parent].clone();
            child[variable] = exponent;
            rows.push(child);
        }
        Ok(())
    }

    fn blocked(
        &self,
        row: &[u16],
        variable: usize,
        exponent: u16,
        meter: &QuotientBudget<'_>,
    ) -> Result<bool, QuotientError> {
        for (i, chunk) in self.mixed.chunks(TICK).enumerate() {
            if i != 0 {
                meter.check().map_err(quotient_compute_error)?;
            }
            if chunk
                .iter()
                .any(|lead| blocks(lead, row, variable, exponent))
            {
                return Ok(true);
            }
        }
        Ok(false)
    }
}

// A lead that divides the child cannot divide its standard parent.
// It must therefore use the full exponent of the changed variable.
fn blocks(lead: &Monomial, parent: &[u16], variable: usize, exponent: u16) -> bool {
    lead.exps[variable] == exponent
        && lead
            .exps
            .iter()
            .zip(parent)
            .enumerate()
            .all(|(i, (a, b))| i == variable || a <= b)
}

fn room_for_one<T>(rows: &mut Vec<T>, meter: &mut QuotientBudget<'_>) -> Result<(), QuotientError> {
    let old = rows.capacity();
    if rows.len() == old {
        let extra = old.max(1);
        // During growth the old and new buffers can overlap.
        meter
            .child(old.saturating_add(extra).saturating_mul(size_of::<T>()))
            .map_err(quotient_compute_error)?;
        rows.try_reserve_exact(extra)
            .map_err(|_| QuotientError::MemoryLimitExceeded)?;
        meter
            .reserve((rows.capacity() - old).saturating_mul(size_of::<T>()))
            .map_err(quotient_compute_error)?;
    }
    Ok(())
}

/// A unit or a pure power of each variable makes the quotient finite.
pub(super) fn zero_dimensional<D: Domain>(source: &GroebnerBasis<D>) -> bool {
    (0..source.ring().nvars()).all(|variable| {
        source
            .iter()
            .filter_map(Polynomial::lm)
            .any(|m| m.deg == u32::from(m.exps[variable]))
    })
}

/// The cloned basis stores exactly one slot per polynomial.
/// The inline fields already count toward the size of the quotient.
pub(super) fn basis_heap_bytes<D: Domain>(source: &GroebnerBasis<D>) -> usize {
    crate::poly::polynomial_bytes(source, source.len())
}
