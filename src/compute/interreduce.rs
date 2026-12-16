//! Interreduction of a Gröbner basis to the reduced basis.

use super::classic::{Track, Tracked, Untracked};
use super::{ComputeError, ComputeLimits, RunError};
use crate::cert::origin::Origin;
use crate::poly::{Polynomial, Term};
use crate::ring::{PolynomialRing, PrimeOps};

#[cfg(test)]
fn reduced_groebner_basis(ring: &PolynomialRing, basis: Vec<Polynomial>) -> Vec<Polynomial> {
    reduced_groebner_basis_checked(ring, basis, &ComputeLimits::default()).unwrap()
}

/// Reduce an existing Gröbner basis without keeping origin cofactors.
pub(super) fn reduced_groebner_basis_checked(
    ring: &PolynomialRing,
    basis: Vec<Polynomial>,
    limits: &ComputeLimits,
) -> Result<Vec<Polynomial>, RunError> {
    let origins = vec![(); basis.len()];
    interreduce::<Untracked>(ring, basis, origins, &[], limits).map(|(basis, _)| basis)
}

/// Reduce an existing Gröbner basis and keep the cofactors over `input`.
pub(super) fn reduced_groebner_basis_tracked(
    ring: &PolynomialRing,
    basis: Vec<Polynomial>,
    origins: Vec<Origin>,
    input: &[Polynomial],
    limits: &ComputeLimits,
) -> Result<(Vec<Polynomial>, Vec<Origin>), RunError> {
    interreduce::<Tracked>(ring, basis, origins, input, limits)
}

fn interreduce<T: Track>(
    ring: &PolynomialRing,
    basis: Vec<Polynomial>,
    origins: Vec<T::Origin>,
    input: &[Polynomial],
    limits: &ComputeLimits,
) -> Result<(Vec<Polynomial>, Vec<T::Origin>), RunError> {
    let ops = ring.ops();
    let (mut basis, mut origins) = minimal_basis::<T>(basis, origins, ops, limits)?;
    let mut held = 0;
    if let Some(limit) = limits.memory {
        held = std::mem::size_of_val(basis.as_slice()).saturating_add(T::bytes(&origins));
        for poly in &basis {
            held = held.saturating_add(poly.retained_bytes());
        }
        if held > limit {
            return Err(RunError::Compute(ComputeError::MemoryLimitExceeded));
        }
    }

    // The leads form an ascending antichain. Only a smaller lead can
    // divide a tail term. Descending traversal keeps every reducer intact.
    for index in (0..basis.len()).rev() {
        let (prefix, row) = basis.split_at_mut(index);
        let (sources, origin) = origins.split_at_mut(index);
        reduce_tail::<T>(
            prefix,
            &mut row[0],
            sources,
            &mut origin[0],
            limits,
            &mut held,
        )?;
        debug_assert!(T::holds(&origin[0], input, &row[0], ops));
    }
    if let Some(stop) = limits.stop() {
        return Err(stop);
    }
    basis.reverse();
    origins.reverse();
    Ok((basis, origins))
}

/// Stable order preserves the first origin among equal leads.
fn minimal_basis<T: Track>(
    basis: Vec<Polynomial>,
    origins: Vec<T::Origin>,
    ops: &PrimeOps,
    limits: &ComputeLimits,
) -> Result<(Vec<Polynomial>, Vec<T::Origin>), RunError> {
    debug_assert_eq!(basis.len(), origins.len());
    let mut rows: Vec<_> = basis.into_iter().zip(origins).collect();
    rows.retain(|(poly, _)| !poly.is_zero());
    rows.sort_by(|(a, _), (b, _)| a.lm().cmp(&b.lm()));
    let mut minimal: Vec<Polynomial> = Vec::with_capacity(rows.len());
    let mut kept = Vec::with_capacity(rows.len());
    'row: for (mut poly, mut origin) in rows {
        if let Some(stop) = limits.stop() {
            return Err(stop);
        }
        let lead = poly.lm().expect("zero polynomials were removed");
        for (index, g) in minimal.iter().enumerate() {
            if let Some(stop) = limits.stop_every(index) {
                return Err(stop);
            }
            if g.lm().unwrap().divides(lead) {
                continue 'row;
            }
        }
        if poly.lc().unwrap().value() != 1 {
            poly = T::monic(&mut origin, &poly, ops);
        }
        minimal.push(poly);
        kept.push(origin);
    }
    Ok((minimal, kept))
}

fn reduce_tail<T: Track>(
    prefix: &[Polynomial],
    work: &mut Polynomial,
    sources: &[T::Origin],
    origin: &mut T::Origin,
    limits: &ComputeLimits,
    held: &mut usize,
) -> Result<(), RunError> {
    if prefix.is_empty() {
        return Ok(());
    }
    // A cancellation changes only terms below the irreducible suffix.
    let mut scratch = Vec::new();
    let mut fixed = 1;
    while fixed < work.terms.len() {
        let index = work.terms.len() - fixed - 1;
        let term = &work.terms[index];
        let Some((i, factor)) = reducer(prefix, term, limits)? else {
            fixed += 1;
            continue;
        };
        let divisor = &prefix[i];
        let ops = divisor.ring().ops();
        if let Some(limit) = limits.memory {
            // The old buffers overlap the replacement row and its cofactors.
            let cofactors = T::origin_bytes(origin);
            let extra = work
                .sub_scaled_bytes(divisor, &factor.coeff, ops)
                .saturating_add(scratch.capacity().saturating_mul(size_of::<Term>()))
                .saturating_add(cofactors)
                .saturating_add(T::origin_bytes(&sources[i]));
            if held.saturating_add(extra) > limit {
                return Err(RunError::Compute(ComputeError::MemoryLimitExceeded));
            }
            *held -= work.retained_bytes() + cofactors;
        }
        work.cancel_term(index, divisor, &factor, &mut scratch)?;
        T::sub_scaled(origin, sources, i, factor.coeff, &factor.mono, ops)?;
        if limits.memory.is_some() {
            *held = held
                .saturating_add(work.retained_bytes())
                .saturating_add(T::origin_bytes(origin));
        }
    }
    Ok(())
}

fn reducer(
    prefix: &[Polynomial],
    term: &Term,
    limits: &ComputeLimits,
) -> Result<Option<(usize, Term)>, RunError> {
    for (i, divisor) in prefix.iter().enumerate() {
        if let Some(stop) = limits.stop_every(i) {
            return Err(stop);
        }
        let lead = divisor.lm().expect("the minimal basis has no zero row");
        if lead > &term.mono {
            break;
        }
        if let Some(mono) = term.mono.quotient(lead) {
            return Ok(Some((
                i,
                Term {
                    mono,
                    coeff: term.coeff,
                },
            )));
        }
    }
    Ok(None)
}

/// Report whether every S-polynomial of the basis reduces to zero over it.
#[cfg(test)]
pub(crate) fn is_groebner_basis(basis: &[Polynomial], ops: &PrimeOps) -> bool {
    for i in 0..basis.len() {
        for j in (i + 1)..basis.len() {
            let s = basis[i].s_polynomial_checked(&basis[j], ops).unwrap();
            if s.is_zero() {
                continue;
            }
            let r = crate::normal_form::normal_form(basis, &s, &ComputeLimits::default()).unwrap();
            if !r.is_zero() {
                return false;
            }
        }
    }
    true
}

/// Report whether the basis is the reduced Gröbner basis of its ideal.
#[cfg(test)]
pub(crate) fn is_reduced_basis(basis: &[Polynomial], ops: &PrimeOps) -> bool {
    for i in 0..basis.len() {
        let Some(lm_i) = basis[i].lm() else { continue };
        if basis[i].lc() != Some(&crate::ring::field::Felt::one()) {
            return false;
        }
        for j in 0..basis.len() {
            if i == j {
                continue;
            }
            let Some(lm_j) = basis[j].lm() else { continue };
            if lm_j.divides(lm_i) {
                return false;
            }
            for term in &basis[i].terms {
                if lm_j.divides(&term.mono) {
                    return false;
                }
            }
        }
    }

    is_groebner_basis(basis, ops)
}

#[cfg(test)]
mod tests {
    use super::{is_groebner_basis, is_reduced_basis, reduced_groebner_basis};
    use crate::compute::{ComputeLimits, RunError, classic};
    use crate::poly::Polynomial;
    use crate::ring::PolynomialRing;
    use std::mem::size_of;
    use std::time::{Duration, Instant};

    fn system(ring: &PolynomialRing, texts: &[&str]) -> Vec<Polynomial> {
        texts
            .iter()
            .map(|text| ring.parse_polynomial(text).expect("the text parses"))
            .collect()
    }

    #[test]
    fn interreduction_drops_a_redundant_leading_term() {
        let ring = PolynomialRing::prime_field(7, ["x"]).expect("7 is prime");
        let basis = system(&ring, &["x^2", "2*x"]);
        let reduced = reduced_groebner_basis(&ring, basis);
        assert_eq!(reduced.len(), 1);
        assert_eq!(
            reduced[0]
                .leading_term()
                .map(|(coeff, exps)| (coeff.value(), exps)),
            Some((1, [1u16].as_slice()))
        );
        assert!(is_groebner_basis(&reduced, ring.ops()));
    }

    #[test]
    fn a_reduction_below_an_irreducible_term_preserves_the_suffix() {
        let ring = PolynomialRing::prime_field(7, ["x", "y", "z"]).unwrap();
        let basis = system(&ring, &["x^3 + y^2 + z", "z + 1"]);
        let reduced = reduced_groebner_basis(&ring, basis);
        assert_eq!(reduced, system(&ring, &["x^3 + y^2 - 1", "z + 1"]));
    }

    #[test]
    fn a_replacement_row_must_fit_beside_the_basis() {
        let ring = PolynomialRing::prime_field(7, ["x", "y", "z"]).unwrap();
        let basis = system(&ring, &["x^3 + y^2", "y^2 + y + z + 1"]);
        let initial = std::mem::size_of_val(&basis[..])
            + basis.iter().map(Polynomial::retained_bytes).sum::<usize>();
        assert_eq!(
            super::reduced_groebner_basis_checked(&ring, basis, &limit(initial)),
            Err(RunError::Compute(super::ComputeError::MemoryLimitExceeded)),
        );
    }

    #[test]
    fn the_classic_backend_reduces_a_small_system() {
        let ring = PolynomialRing::prime_field(32003, ["x", "y"]).expect("32003 is prime");
        let gb = classic::solve(&ring, &system(&ring, &["x*y - 1", "y^2 - y"]));
        assert!(is_reduced_basis(&gb, ring.ops()));
    }

    #[test]
    fn the_classic_backend_reduces_cyclic_3() {
        let ring = PolynomialRing::prime_field(32003, ["x", "y", "z"]).expect("32003 is prime");
        let gb = classic::solve(
            &ring,
            &system(&ring, &["x + y + z", "x*y + y*z + z*x", "x*y*z - 1"]),
        );
        assert!(is_reduced_basis(&gb, ring.ops()));
    }

    #[test]
    fn the_classic_backend_reduces_cyclic_4() {
        let ring =
            PolynomialRing::prime_field(32003, ["x", "y", "z", "w"]).expect("32003 is prime");
        let gb = classic::solve(
            &ring,
            &system(
                &ring,
                &[
                    "x + y + z + w",
                    "x*y + y*z + z*w + w*x",
                    "x*y*z + y*z*w + z*w*x + w*x*y",
                    "x*y*z*w - 1",
                ],
            ),
        );
        assert!(is_reduced_basis(&gb, ring.ops()));
    }

    #[test]
    fn the_classic_backend_reduces_katsura_4() {
        let ring =
            PolynomialRing::prime_field(32003, ["a", "b", "c", "d", "e"]).expect("32003 is prime");
        let gb = classic::solve(
            &ring,
            &system(
                &ring,
                &[
                    "a + 2*b + 2*c + 2*d + 2*e - 1",
                    "2*a*b - b",
                    "2*a*c + b^2 - c",
                    "2*a*d + 2*b*c - d",
                    "2*a*e + 2*b*d + c^2 - e",
                ],
            ),
        );
        assert!(is_reduced_basis(&gb, ring.ops()));
    }

    #[test]
    fn an_exhausted_deadline_stops_the_interreduction() {
        let ring =
            PolynomialRing::prime_field(32003, ["x", "y", "z", "w"]).expect("32003 is prime");
        let basis = classic::solve(
            &ring,
            &system(
                &ring,
                &[
                    "x + y + z + w",
                    "x*y + y*z + z*w + w*x",
                    "x*y*z + y*z*w + z*w*x + w*x*y",
                    "x*y*z*w - 1",
                ],
            ),
        );
        let expired = ComputeLimits {
            deadline: Some(Instant::now() - Duration::from_secs(1)),
            ..ComputeLimits::default()
        };

        assert_eq!(
            super::reduced_groebner_basis_checked(&ring, basis.clone(), &expired),
            Err(RunError::Compute(super::ComputeError::Timeout)),
            "the untracked interreduction must report the exhausted budget"
        );

        // Reading the basis as its own input makes the unit cofactors the
        // true origins, so the identity holds going in.
        let origins: Vec<crate::cert::origin::Origin> = (0..basis.len())
            .map(|index| crate::cert::origin::unit(&ring, index, basis.len()))
            .collect();
        assert_eq!(
            super::reduced_groebner_basis_tracked(&ring, basis.clone(), origins, &basis, &expired),
            Err(RunError::Compute(super::ComputeError::Timeout)),
            "the tracked interreduction must report the exhausted budget"
        );
    }

    /// A ring past the inline exponent width holds every exponent vector
    /// on the heap. The memory meter counts those bytes: a meter that
    /// read `size_of::<Term>()` alone missed one allocation per term.
    #[test]
    fn the_memory_meter_counts_the_spilled_exponents() {
        use crate::poly::{Term, heap_exps_bytes};

        let nvars = 16;
        let names: Vec<String> = (0..nvars).map(|index| format!("x{index}")).collect();
        let ring = PolynomialRing::prime_field(32003, names).expect("32003 is prime");
        let mut square = vec![0u16; nvars];
        square[0] = 2;
        let mut single = vec![0u16; nvars];
        single[1] = 1;
        let basis = vec![
            ring.polynomial([(1i64, square)])
                .expect("the exponents fit"),
            ring.polynomial([(1i64, single)])
                .expect("the exponents fit"),
        ];

        let terms: usize = basis.iter().map(|poly| poly.terms.len()).sum();
        let inline_only = std::mem::size_of_val(&basis[..]) + terms * size_of::<Term>();
        let spilled = terms * heap_exps_bytes(nvars);
        assert!(spilled > 0, "16 variables do not fit the inline width");

        assert_eq!(
            super::reduced_groebner_basis_checked(&ring, basis.clone(), &limit(inline_only)),
            Err(RunError::Compute(super::ComputeError::MemoryLimitExceeded)),
            "the spilled exponents do not fit a limit that counts the terms alone"
        );
        assert!(
            super::reduced_groebner_basis_checked(&ring, basis, &limit(inline_only + spilled))
                .is_ok(),
            "the same basis fits a limit that counts them"
        );
    }

    /// Limits of `bytes` memory and nothing else.
    fn limit(bytes: usize) -> ComputeLimits {
        ComputeLimits {
            memory: Some(bytes),
            ..ComputeLimits::default()
        }
    }
}
