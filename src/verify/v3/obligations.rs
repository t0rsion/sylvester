//! The verifier obligations of section 6 of the v3 contract, after the
//! decode.

use std::cmp::Ordering;

use super::bigint::Rational;
use super::clear;
use super::meter::Meter;
use super::poly::{
    Cur, DivisionCaps, QPoly, QTerm, cmp_mono, copied, divide, mono_div, mono_lcm, shifted,
    sub_multiple,
};
use crate::verify::{
    BasisFault, BindingFault, Cap, Limits, Location, Mono, Poly, VerifiedGb, VerifyError,
    verify_with_limits,
};

/// The first eight bytes of a v2 certificate. The prime section allowlist
/// is exactly this magic. A v1 certificate has no work meter, so the verifier
/// rejects it before it parses any v1 byte.
const V2_MAGIC: [u8; 8] = [0x53, 0x59, 0x4c, 0x56, 0x47, 0x42, 0x02, 0x00];

/// Which list of reduced elements a check reads: the basis of a kind 0
/// certificate, the basis G of a kind 1 certificate, or its auxiliary
/// basis H.
#[derive(Clone, Copy)]
pub(super) enum Site {
    Basis,
    Auxiliary,
}

impl Site {
    fn fault(self, index: usize, fault: BasisFault) -> VerifyError {
        match self {
            Site::Basis => VerifyError::Basis { index, fault },
            Site::Auxiliary => VerifyError::Auxiliary { index, fault },
        }
    }

    fn membership_error(self) -> fn(usize) -> VerifyError {
        match self {
            Site::Basis => |input| VerifyError::MembershipRemainder { input },
            Site::Auxiliary => |input| VerifyError::AuxiliaryMembershipRemainder { input },
        }
    }

    fn location(self, index: usize) -> Location {
        match self {
            Site::Basis => Location::Basis(index),
            Site::Auxiliary => Location::Auxiliary(index),
        }
    }
}

/// Steps 2 to 7 of section 6: the kind 0 obligations on a list and a basis.
///
/// Return the prime of the prime section.
pub(super) fn kind0(
    m: &mut Meter,
    limits: &Limits,
    divisions: &mut Divisions,
    prime_section: &[u8],
    (input, basis, site): (&[QPoly], &[QPoly], Site),
    width: usize,
) -> Result<u64, VerifyError> {
    basis_shape(m, limits, basis, site)?;
    m.poll()?;
    homogeneity(m, input, basis, site)?;
    m.poll()?;
    let modulus = prime_steps(m, limits, prime_section, (input, basis, site), width)?;
    membership(m, divisions, input, basis, site.membership_error())?;
    m.poll()?;
    pairs(m, divisions, basis, site)?;
    m.poll()?;
    Ok(modulus)
}

/// Steps 4 and 5: the prime leg, the binding, and the divisibility check.
/// The prime-field result is dropped and its live bytes released before the
/// modulus returns.
fn prime_steps(
    m: &mut Meter,
    limits: &Limits,
    prime_section: &[u8],
    (input, basis, site): (&[QPoly], &[QPoly], Site),
    width: usize,
) -> Result<u64, VerifyError> {
    let live_mark = m.live();
    let prime = prime_leg(m, limits, prime_section, width)?;
    m.poll()?;
    binding(m, input, &prime)?;
    m.poll()?;
    divisibility(m, basis, &prime, site)?;
    m.poll()?;
    let modulus = prime.modulus();
    drop(prime);
    m.release_live_to(live_mark);
    Ok(modulus)
}

/// Step 2: the shape of the basis.
///
/// The pair count is checked against `max_pairs` before the quadratic
/// interreduction scan.
pub(super) fn basis_shape(
    m: &mut Meter,
    limits: &Limits,
    basis: &[QPoly],
    site: Site,
) -> Result<(), VerifyError> {
    let count = basis.len() as u128;
    let pairs = count * count.saturating_sub(1) / 2;
    if pairs > limits.max_pairs as u128 {
        return Err(VerifyError::CapExceeded {
            cap: Cap::Pairs,
            limit: limits.max_pairs,
        });
    }
    for index in 0..basis.len() {
        check_lead(m, basis, index, site)?;
    }
    for (index, g) in basis.iter().enumerate() {
        for (term, t) in g.terms.iter().enumerate() {
            check_term_irreducible(m, basis, (index, term, t), site)?;
        }
    }
    Ok(())
}

/// The first scan of step 2 for `basis[index]`: nonzero, monic, and
/// strictly below its predecessor.
fn check_lead(m: &mut Meter, basis: &[QPoly], index: usize, site: Site) -> Result<(), VerifyError> {
    m.charge(1)?;
    let Some(lead) = basis[index].terms.first() else {
        return Err(site.fault(index, BasisFault::Zero));
    };
    if !lead.coeff.is_one() {
        return Err(site.fault(index, BasisFault::LeadNotOne));
    }
    if let Some(previous) = index.checked_sub(1).and_then(|p| basis[p].lm()) {
        m.charge(m.mono_cost())?;
        if cmp_mono(previous, &lead.mono) != Ordering::Greater {
            return Err(site.fault(index, BasisFault::NotDescending));
        }
    }
    Ok(())
}

/// The second scan of step 2 for one term: no other leading monomial
/// divides it.
fn check_term_irreducible(
    m: &mut Meter,
    basis: &[QPoly],
    (index, term, t): (usize, usize, &QTerm),
    site: Site,
) -> Result<(), VerifyError> {
    for (other, h) in basis.iter().enumerate() {
        if other == index {
            continue;
        }
        m.charge(m.mono_cost())?;
        if h.lm().is_some_and(|lm| lm.divides(&t.mono)) {
            let fault = if term == 0 {
                BasisFault::LeadDivisible { by: other }
            } else {
                BasisFault::TailReducible { term, by: other }
            };
            return Err(site.fault(index, fault));
        }
    }
    Ok(())
}

/// Step 3: every input polynomial and every basis polynomial is
/// homogeneous.
pub(super) fn homogeneity(
    m: &mut Meter,
    input: &[QPoly],
    basis: &[QPoly],
    site: Site,
) -> Result<(), VerifyError> {
    let all = input
        .iter()
        .enumerate()
        .map(|(i, f)| (Location::Input(i), f))
        .chain(basis.iter().enumerate().map(|(i, g)| (site.location(i), g)));
    for (at, f) in all {
        let mut degree = None;
        for t in &f.terms {
            m.charge(1)?;
            let d = t.mono.degree();
            if degree.is_some_and(|first| first != d) {
                return Err(VerifyError::NotHomogeneous { at });
            }
            degree = Some(d);
        }
    }
    Ok(())
}

/// Step 4, first half: run the prime-field verifier on the prime section.
///
/// An exhaustion passes through as the prime-field verifier reports it. A
/// rejection is wrapped, so the error names the leg.
///
/// The prime-field verifier runs under the live and intermediate bytes the
/// outer meter has not charged (see [`Meter::remaining`] for what that
/// bounds).
pub(super) fn prime_leg(
    m: &mut Meter,
    limits: &Limits,
    section: &[u8],
    nvars: usize,
) -> Result<VerifiedGb, VerifyError> {
    if !section.starts_with(&V2_MAGIC) {
        return Err(VerifyError::PrimeSection {
            error: Box::new(VerifyError::Format {
                first: section.first().copied(),
            }),
        });
    }
    let verified = verify_with_limits(section, &m.remaining(limits)).map_err(|error| {
        if error.is_exhaustion() {
            error
        } else {
            VerifyError::PrimeSection {
                error: Box::new(error),
            }
        }
    })?;
    let terms: usize = verified
        .input()
        .iter()
        .chain(verified.basis())
        .map(|f| f.terms().len())
        .sum();
    m.hold_live(terms.saturating_mul(m.prime_term_price()))?;
    if verified.nvars() != nvars {
        return Err(VerifyError::Binding {
            fault: BindingFault::Nvars {
                prime: verified.nvars(),
                header: nvars,
            },
        });
    }
    Ok(verified)
}

/// Step 4, second half: the images of the cleared input equal the input
/// list of the prime section.
pub(super) fn binding(
    m: &mut Meter,
    input: &[QPoly],
    prime: &VerifiedGb,
) -> Result<(), VerifyError> {
    let live_mark = m.live();
    let images = cleared_images(m, input, prime.modulus())?;
    let carried = prime.input();
    if carried.len() != input.len() {
        return Err(VerifyError::Binding {
            fault: BindingFault::InputCount {
                prime: carried.len(),
                input: input.len(),
            },
        });
    }
    for (index, ((f, image), g)) in input.iter().zip(&images).zip(carried).enumerate() {
        m.charge(1 + image.len() as u64 * m.mono_cost())?;
        if !image_matches(f, image, g) {
            return Err(VerifyError::Binding {
                fault: BindingFault::InputImage { index },
            });
        }
    }
    drop(images);
    m.release_live_to(live_mark);
    Ok(())
}

/// The images of the cleared input modulo `p`, with their bytes held live.
fn cleared_images(
    m: &mut Meter,
    input: &[QPoly],
    p: u64,
) -> Result<Vec<Vec<(u64, usize)>>, VerifyError> {
    m.hold_live(input.len().saturating_mul(size_of::<Vec<(u64, usize)>>()))?;
    let mut images = Vec::with_capacity(input.len());
    for f in input {
        // `image` allocates one slot per term of `f`, and the charge
        // covers that capacity. The kept image is cut to its length.
        let bound = f.terms.len().saturating_mul(size_of::<(u64, usize)>());
        m.hold_live(bound)?;
        let mut image = clear::image(m, f, p)?;
        image.shrink_to_fit();
        m.release_live(
            bound.saturating_sub(image.capacity().saturating_mul(size_of::<(u64, usize)>())),
        );
        images.push(image);
    }
    Ok(images)
}

/// Whether `image` lists the terms of `g` with the monomials of `f`.
fn image_matches(f: &QPoly, image: &[(u64, usize)], g: &Poly) -> bool {
    image.len() == g.terms().len()
        && image
            .iter()
            .zip(g.terms())
            .all(|(&(coeff, at), t)| t.coeff() == coeff && *t.mono() == f.terms[at].mono)
}

/// Step 5: every leading monomial of the basis is a multiple of a leading
/// monomial of the prime-field basis.
pub(super) fn divisibility(
    m: &mut Meter,
    basis: &[QPoly],
    prime: &VerifiedGb,
    site: Site,
) -> Result<(), VerifyError> {
    for (index, g) in basis.iter().enumerate() {
        let Some(lm) = g.lm() else {
            continue;
        };
        let mut found = false;
        for h in prime.basis() {
            m.charge(m.mono_cost())?;
            if h.lm().is_some_and(|hm| hm.divides(lm)) {
                found = true;
                break;
            }
        }
        if !found {
            return Err(match site {
                Site::Basis => VerifyError::Divisibility { basis: index },
                Site::Auxiliary => VerifyError::AuxiliaryDivisibility { auxiliary: index },
            });
        }
    }
    Ok(())
}

/// The caps and the running total of division steps.
pub(super) struct Divisions {
    caps: DivisionCaps,
    total: usize,
}

impl Divisions {
    pub(super) fn new(limits: &Limits) -> Self {
        Divisions {
            caps: DivisionCaps {
                per_division: limits.max_division_steps,
                total: limits.max_total_division_steps,
            },
            total: 0,
        }
    }
}

/// Step 6 (T1): every input polynomial divides to zero by the basis.
pub(super) fn membership(
    m: &mut Meter,
    divisions: &mut Divisions,
    input: &[QPoly],
    basis: &[QPoly],
    fail: fn(usize) -> VerifyError,
) -> Result<(), VerifyError> {
    for (index, f) in input.iter().enumerate() {
        let start = copied(m, f)?;
        if !divide(m, &divisions.caps, &mut divisions.total, start, basis)? {
            return Err(fail(index));
        }
    }
    Ok(())
}

/// Report whether some `k` other than `i` and `j` chains the pair: `m_k`
/// divides `lcm`, and both `lcm(m_i, m_k)` and `lcm(m_k, m_j)` differ from
/// `lcm`. Section 4.4 of the contract states the criterion.
fn is_chained(
    m: &mut Meter,
    basis: &[QPoly],
    (i, j): (usize, usize),
    lcm: &Mono,
) -> Result<bool, VerifyError> {
    let (Some(mi), Some(mj)) = (basis[i].lm(), basis[j].lm()) else {
        return Ok(false);
    };
    for (k, g) in basis.iter().enumerate() {
        m.charge(m.mono_cost())?;
        let Some(mk) = g.lm() else {
            continue;
        };
        if k == i || k == j || !mk.divides(lcm) {
            continue;
        }
        if mono_lcm(m, mi, mk)? != *lcm && mono_lcm(m, mk, mj)? != *lcm {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Step 7 (T2): the S-polynomial of every pair that is neither coprime nor
/// chained divides to zero by the basis.
pub(super) fn pairs(
    m: &mut Meter,
    divisions: &mut Divisions,
    basis: &[QPoly],
    site: Site,
) -> Result<(), VerifyError> {
    let one = Rational::one();
    for i in 0..basis.len() {
        for j in (i + 1)..basis.len() {
            check_pair(m, divisions, basis, (i, j), (&one, site))?;
        }
    }
    Ok(())
}

/// The S-polynomial of `g` and `h`, from their leading monomials and lcm.
fn s_polynomial(
    m: &mut Meter,
    (g, h): (&QPoly, &QPoly),
    (mi, mj, lcm): (&Mono, &Mono, &Mono),
    one: &Rational,
) -> Result<Cur, VerifyError> {
    let left = mono_div(m, lcm, mi)?;
    let right = mono_div(m, lcm, mj)?;
    let first = shifted(m, g, &left)?;
    sub_multiple(m, first, one, &right, h)
}

/// Step 7 for the pair `(i, j)`: skip a coprime or chained pair, else
/// divide its S-polynomial by the basis.
fn check_pair(
    m: &mut Meter,
    divisions: &mut Divisions,
    basis: &[QPoly],
    (i, j): (usize, usize),
    (one, site): (&Rational, Site),
) -> Result<(), VerifyError> {
    let (g, h) = (&basis[i], &basis[j]);
    m.charge(m.mono_cost())?;
    let (Some(mi), Some(mj)) = (g.lm(), h.lm()) else {
        return Ok(());
    };
    if mi.is_coprime(mj) {
        return Ok(());
    }
    let lcm = mono_lcm(m, mi, mj)?;
    if is_chained(m, basis, (i, j), &lcm)? {
        return Ok(());
    }
    let spoly = s_polynomial(m, (g, h), (mi, mj, &lcm), one)?;
    if !divide(m, &divisions.caps, &mut divisions.total, spoly, basis)? {
        return Err(match site {
            Site::Basis => VerifyError::SpairRemainder { i, j },
            Site::Auxiliary => VerifyError::AuxiliarySpairRemainder { i, j },
        });
    }
    Ok(())
}
