//! Congruences for a saved basis and a new polynomial.

use std::fmt;

use super::{EnvelopeError, LeanError, Output, Script, arguments, check, used_coordinates};
use crate::compute::ComputeLimits;
use crate::equality::{divide_with_quotients, polys_vec_bytes};
use crate::result::equality::{Parsed, residual_limits};
use crate::{DivisionResult, Domain, EqualityCheckError, Polynomial, PolynomialRing};

pub(super) fn parse_query<D: Domain>(
    ring: &PolynomialRing<D>,
    expr: &str,
    limits: &ComputeLimits,
    held: usize,
) -> Result<Polynomial<D>, LeanError> {
    let local = residual_limits(limits, held)?;
    ring.parse_polynomial_with_limits(expr, &local)
        .map_err(LeanError::Reduction)
}

pub(super) struct Reduction<D: Domain> {
    query: Polynomial<D>,
    row: DivisionResult<D>,
    powers: Vec<Power<D>>,
}

// Each step expresses x^n minus its remainder as a member of the ideal.
// The quotient row uses these identities after the original basis.
struct Power<D: Domain> {
    variable: usize,
    exponent: u16,
    factors: Option<(usize, usize)>,
    row: DivisionResult<D>,
}

impl<D: Domain> Reduction<D> {
    pub(super) fn for_query(
        parsed: &Parsed<D>,
        expr: &str,
        first: Option<Polynomial<D>>,
        limits: &ComputeLimits,
        output_bytes: usize,
    ) -> Result<(Self, usize), LeanError> {
        let local = residual_limits(limits, output_bytes)?;
        let query = match first {
            Some(query) => query,
            None => parse_query(&parsed.ring, expr, &local, parsed.held)?,
        };
        let mut held = parsed.held.saturating_add(query.retained_bytes());
        let reduction = Self::new(query, &parsed.basis, &local, &mut held)?;
        Ok((reduction, held))
    }

    fn new(
        query: Polynomial<D>,
        basis: &[Polynomial<D>],
        limits: &ComputeLimits,
        held: &mut usize,
    ) -> Result<Self, EnvelopeError> {
        let mut live = *held;
        let mut powers = power_chains(&query, basis, limits, &mut live)?;
        let direct = || {
            divide_with_quotients(&query, basis, limits, *held)
                .map_err(EnvelopeError::EqualityCheck)
        };
        let row = if powers.is_empty() {
            direct()?
        } else {
            match substitute(&query, basis, &powers, limits, live) {
                Ok(row) => {
                    *held = live;
                    row
                }
                // A power remainder can overflow another variable when multiplied
                // by the rest of a term. Ordinary division may cancel that term.
                Err(EnvelopeError::EqualityCheck(EqualityCheckError::ExponentLimit { .. })) => {
                    powers = Vec::new();
                    direct()?
                }
                Err(error) => return Err(error),
            }
        };
        *held = held.saturating_add(row_bytes(&row));
        check(limits, *held)?;
        Ok(Self { query, row, powers })
    }
}

fn row_bytes<D: Domain>(row: &DivisionResult<D>) -> usize {
    polys_vec_bytes(&row.quotients).saturating_add(row.remainder.retained_bytes())
}

const MIN_RATIO: u16 = 128;

// Build one addition chain per variable, ending at the largest requested
// exponent. Finishing that power modulo the basis avoids expanding a
// product of many remainders before the other variables can reduce.
fn power_chains<D: Domain>(
    query: &Polynomial<D>,
    basis: &[Polynomial<D>],
    limits: &ComputeLimits,
    held: &mut usize,
) -> Result<Vec<Power<D>>, EnvelopeError> {
    let mut powers = Vec::new();
    if query.lm().is_none_or(|lm| lm.deg < u32::from(MIN_RATIO)) {
        return Ok(powers);
    }
    let maxima = required_powers(query, basis, limits)?;
    for g in basis.iter().filter(|g| g.terms.len() > 1) {
        check(limits, *held)?;
        let lead = g.lm().expect("a basis element is nonzero");
        let Some(i) = lead.exps.iter().position(|&e| u32::from(e) == lead.deg) else {
            continue;
        };
        if maxima[i] / lead.exps[i] >= MIN_RATIO {
            add_chain(&mut powers, (i, maxima[i]), basis, limits, held)?;
        }
    }
    Ok(powers)
}

fn required_powers<D: Domain>(
    query: &Polynomial<D>,
    basis: &[Polynomial<D>],
    limits: &ComputeLimits,
) -> Result<[u16; crate::ring::MAX_VARIABLES], EnvelopeError> {
    let mut maxima = [0; crate::ring::MAX_VARIABLES];
    let monomials = basis.iter().filter(|g| g.terms.len() == 1);
    for (index, term) in query.terms.iter().enumerate() {
        if let Some(stop) = limits.stop_every(index) {
            return Err(super::super::stopped(stop));
        }
        // A single monomial divisor already cancels this term in one step.
        if term.mono.deg < u32::from(MIN_RATIO)
            || monomials
                .clone()
                .any(|g| g.terms[0].mono.divides(&term.mono))
        {
            continue;
        }
        for (m, &e) in maxima.iter_mut().zip(&term.mono.exps) {
            *m = (*m).max(e);
        }
    }
    Ok(maxima)
}

fn previous(n: u16) -> u16 {
    if n.is_multiple_of(2) { n / 2 } else { n - 1 }
}

fn add_chain<D: Domain>(
    powers: &mut Vec<Power<D>>,
    (variable, n): (usize, u16),
    basis: &[Polynomial<D>],
    limits: &ComputeLimits,
    held: &mut usize,
) -> Result<(), EnvelopeError> {
    let degrees =
        std::iter::successors(Some(n), |&k| (k > 1).then(|| previous(k))).collect::<Vec<_>>();
    let first = powers.len();
    *held = held.saturating_add(degrees.len() * size_of::<Power<D>>());
    check(limits, held.saturating_add(first * size_of::<Power<D>>()))?;
    powers.reserve_exact(degrees.len());
    for exponent in degrees.into_iter().rev() {
        let factors = (exponent > 1).then(|| {
            let prev = powers.len() - 1;
            (
                prev,
                if exponent.is_multiple_of(2) {
                    prev
                } else {
                    first
                },
            )
        });
        let target = if let Some((i, j)) = factors {
            powers[i]
                .row
                .remainder
                .try_mul_with_limits(&powers[j].row.remainder, &residual_limits(limits, *held)?)
                .map_err(EqualityCheckError::from)
                .map_err(EnvelopeError::EqualityCheck)?
        } else {
            basis[0].ring().generator(variable).expect("ring variable")
        };
        let live = held.saturating_add(target.retained_bytes());
        let row = divide_with_quotients(&target, basis, limits, live)
            .map_err(EnvelopeError::EqualityCheck)?;
        *held = held.saturating_add(row_bytes(&row));
        powers.push(Power {
            variable,
            exponent,
            factors,
            row,
        });
    }
    Ok(())
}

fn substitute<D: Domain>(
    query: &Polynomial<D>,
    basis: &[Polynomial<D>],
    powers: &[Power<D>],
    limits: &ComputeLimits,
    held: usize,
) -> Result<DivisionResult<D>, EnvelopeError> {
    let mut live = held.saturating_add(powers.len() * size_of::<Polynomial<D>>());
    check(limits, live)?;
    let mut divisors = Vec::with_capacity(powers.len());
    for power in powers.iter().rev() {
        let x = query
            .ring()
            .generator(power.variable)
            .expect("ring variable");
        let local = residual_limits(limits, live)?;
        let monomial = x
            .try_pow_with_limits(u32::from(power.exponent), &local)
            .map_err(EqualityCheckError::from)
            .map_err(EnvelopeError::EqualityCheck)?;
        drop(x);
        let rule = monomial
            .try_sub_with_limits(&power.row.remainder, &local)
            .map_err(EqualityCheckError::from)
            .map_err(EnvelopeError::EqualityCheck)?;
        live = live.saturating_add(rule.retained_bytes());
        divisors.push(rule);
    }
    let reduced = divide_with_quotients(query, &divisors, limits, live)
        .map_err(EnvelopeError::EqualityCheck)?;
    drop(divisors);
    let live = held.saturating_add(row_bytes(&reduced));
    let mut row = divide_with_quotients(&reduced.remainder, basis, limits, live)
        .map_err(EnvelopeError::EqualityCheck)?;
    check(
        limits,
        live.saturating_add(row_bytes(&row))
            .saturating_add((basis.len() + powers.len()) * size_of::<Polynomial<D>>()),
    )?;
    row.quotients.reserve_exact(powers.len());
    row.quotients.extend(reduced.quotients.into_iter().rev());
    Ok(row)
}

const MUL_STEP: &str =
    "private theorem mul_step {R : Type*} [CommRing R] {I : Ideal R} {x a b c : R} {m n : Nat}
    (f : x ^ m - a ∈ I) (g : x ^ n - b ∈ I) (h : a * b - c ∈ I) :
    x ^ (m + n) - c ∈ I := by
  rw [pow_add]
  exact by_combination (I.add_mem (I.add_mem (I.mul_mem_left (x ^ n) f)
    (I.mul_mem_left a g)) h) (by ring)";

impl Script<'_> {
    pub(super) fn reduction<D: Domain<Coeff: fmt::Display>>(
        &mut self,
        reduction: &Reduction<D>,
        [input, basis]: [&[Polynomial<D>]; 2],
        ring: &str,
        tactic: &str,
        number: Option<usize>,
    ) -> Output {
        let query = &reduction.query;
        let remainder = &reduction.row.remainder;
        if !reduction.powers.is_empty() && !self.mul_step_written {
            writeln!(self, "\n{MUL_STEP}")?;
            self.mul_step_written = true;
        }
        let xs = used_coordinates(
            query.ring().nvars(),
            input.iter().chain([query, remainder]),
            " ",
        );
        let args = arguments(&xs);
        let suffix = number.map_or_else(String::new, |index| format!("_{index}"));
        write!(
            self,
            "\ntheorem reduce_mem{suffix} {ring} (I : Ideal R){args} :\n    "
        )?;
        self.reduction_conclusion(input, reduction, " ∈ I", ") - (", ") ∈ I := by")?;
        self.reduction_proof(reduction, [input, basis], &xs, tactic)?;
        write!(self, "\ntheorem reduce_eq{suffix} {ring}{args} :\n    ")?;
        self.reduction_conclusion(input, reduction, " = (0 : R)", " : R) = (", " : R) := by")?;
        writeln!(
            self,
            "  simpa only [Ideal.mem_bot, sub_eq_zero] using reduce_mem{suffix} (⊥ : Ideal R) {xs}"
        )
    }

    fn reduction_proof<D: Domain<Coeff: fmt::Display>>(
        &mut self,
        reduction: &Reduction<D>,
        [input, basis]: [&[Polynomial<D>]; 2],
        xs: &str,
        tactic: &str,
    ) -> Output {
        if input != basis {
            writeln!(self, "  rw [mem_iff I {xs}]")?;
        }
        self.hypotheses(basis.len())?;
        self.power_steps(&reduction.powers, basis.len(), tactic)?;
        self.combination(&reduction.row.quotients, "", tactic)
    }

    fn reduction_conclusion<D: Domain<Coeff: fmt::Display>>(
        &mut self,
        input: &[Polynomial<D>],
        reduction: &Reduction<D>,
        suffix: &str,
        relation: &str,
        end: &str,
    ) -> Output {
        self.list(input, suffix)?;
        write!(self, " →\n    (")?;
        self.polynomial(&reduction.query)?;
        write!(self, "{relation}")?;
        self.polynomial(&reduction.row.remainder)?;
        writeln!(self, "{end}")
    }

    fn power_steps<D: Domain<Coeff: fmt::Display>>(
        &mut self,
        powers: &[Power<D>],
        count: usize,
        tactic: &str,
    ) -> Output {
        for (i, power) in powers.iter().enumerate() {
            let x = power.variable + 1;
            let n = power.exponent;
            write!(self, "    have h{} : x{x} ^ {n} - (", count + i + 1)?;
            self.polynomial(&power.row.remainder)?;
            writeln!(self, ") ∈ I := by")?;
            if let Some((a, b)) = power.factors {
                writeln!(
                    self,
                    "      apply mul_step h{} h{}",
                    count + a + 1,
                    count + b + 1
                )?;
            }
            self.combination(&power.row.quotients, "  ", tactic)?;
        }
        Ok(())
    }
}
