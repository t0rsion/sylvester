//! The exact tests T1 and T2 of a lifted basis over `Q`.

use crate::compute::{ComputeError, ComputeLimits, DEGREE_LIMIT, RunError};
use crate::normal_form::{DivisionStop, failed_pair, normal_form};
use crate::poly::Polynomial;
use crate::ring::Rationals;

/// Report whether `candidate` passes T1 and T2 over `Q`.
///
/// T1 reduces every generator modulo `candidate` and T2 reduces every
/// S-polynomial of `candidate` modulo itself, except for the pairs the
/// product and chain criteria remove. Both remainders must be
/// zero. Together they say that `candidate` is the reduced Gröbner basis
/// of an ideal that contains the ideal of `generators`. They do not say
/// that the two ideals are equal: the basis `{1}` passes both.
///
/// A nonzero remainder is `Ok(false)`, which is evidence about the
/// candidate. An exhausted budget or a monomial past the exponent width
/// stops the whole run and is reported as itself.
pub(crate) fn contains_input(
    generators: &[Polynomial<Rationals>],
    candidate: &[Polynomial<Rationals>],
    limits: &ComputeLimits,
) -> Result<bool, RunError> {
    let mut division = limits.clone();
    for generator in generators.iter().filter(|f| !f.is_zero()) {
        // The driver has already reserved the input that division charges.
        division.memory = limits
            .memory
            .map(|room| room.saturating_add(generator.retained_bytes()));
        if !normal_form(candidate, generator, &division)
            .map_err(stopped)?
            .is_zero()
        {
            return Ok(false);
        }
    }
    // The driver already charges its candidate against the shared limit.
    Ok(failed_pair(candidate, limits, 0)
        .map_err(stopped)?
        .is_none())
}

/// Map a division stop onto the report the driver passes on.
fn stopped(stop: DivisionStop) -> RunError {
    match stop {
        DivisionStop::Run(error) => error,
        DivisionStop::ExponentLimit => exponent_limit(),
    }
}

fn exponent_limit() -> RunError {
    RunError::Compute(ComputeError::ExponentLimit {
        limit: DEGREE_LIMIT,
    })
}
