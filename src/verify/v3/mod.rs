//! Independent verifier for the `sylv-gb-cert-v3` certificate contract over Q.
//!
//! The contract is `docs/certificate-v3.md`. A v3 certificate carries a
//! rational input list, the claimed reduced Gröbner basis over Q, and a v2
//! prime-field certificate for the images of the cleared input. Kind 0
//! covers homogeneous input. Kind 1 covers affine input through
//! homogenization and adds an auxiliary basis. The verifier checks the basis
//! over Q with exact arithmetic and uses the prime-field certificate to
//! bound dimensions, degree by degree. It rejects a v1 prime section before
//! it parses one byte, because v1 has no work meter.
//!
//! The module shares no code with the engines. It carries its own big
//! numbers, its own rational polynomial arithmetic, and its own decoder. It
//! reaches the prime-field verifier through one call, `verify_with_limits`.
//!
//! Acceptance proves that the input list and the basis generate the same
//! ideal of Q[x] and that the basis is the reduced Gröbner basis of that
//! ideal under grevlex. Acceptance says nothing about the producer of the
//! bytes.

mod affine;
mod bigint;
mod clear;
mod decode;
mod meter;
mod obligations;
mod poly;

use crate::verify::{Cap, Limits, Location, Mono, VerifyError};
use bigint::Rational;
use meter::Meter;
use obligations::Site;
use poly::QPoly;

/// A rational coefficient in lowest terms, in the canonical encoding of
/// section 5.5 of the contract.
///
/// The value is never zero. The magnitudes are little-endian byte strings
/// whose last byte is nonzero.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RationalCoeff {
    negative: bool,
    numerator: Vec<u8>,
    denominator: Vec<u8>,
}

impl RationalCoeff {
    /// Report whether the coefficient is below zero.
    pub fn is_negative(&self) -> bool {
        self.negative
    }

    /// The magnitude of the numerator, little-endian.
    pub fn numerator_le_bytes(&self) -> &[u8] {
        &self.numerator
    }

    /// The denominator, little-endian. It is at least 1.
    pub fn denominator_le_bytes(&self) -> &[u8] {
        &self.denominator
    }

    fn of(value: &Rational) -> Self {
        RationalCoeff {
            negative: value.numerator().is_negative(),
            numerator: value.numerator().magnitude().to_le_bytes(),
            denominator: value.denominator().to_le_bytes(),
        }
    }
}

/// A term of a rational polynomial: a nonzero coefficient and a monomial.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RationalTerm {
    coeff: RationalCoeff,
    mono: Mono,
}

impl RationalTerm {
    /// The coefficient.
    pub fn coeff(&self) -> &RationalCoeff {
        &self.coeff
    }

    /// The monomial.
    pub fn mono(&self) -> &Mono {
        &self.mono
    }
}

/// A polynomial over Q as a term list, sorted strictly descending under
/// grevlex.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct RationalPoly {
    terms: Vec<RationalTerm>,
}

impl RationalPoly {
    /// Report whether the polynomial is zero.
    pub fn is_zero(&self) -> bool {
        self.terms.is_empty()
    }

    /// The terms, sorted strictly descending under grevlex.
    pub fn terms(&self) -> &[RationalTerm] {
        &self.terms
    }

    /// The leading monomial, or `None` for the zero polynomial.
    pub fn lm(&self) -> Option<&Mono> {
        self.terms.first().map(|t| &t.mono)
    }
}

/// A rational basis that passed every obligation of the v3 contract, with
/// the data it was checked against.
///
/// The values come from the certificate, not from an engine.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct VerifiedRationalGb {
    prime: u64,
    nvars: usize,
    affine: bool,
    input: Vec<RationalPoly>,
    basis: Vec<RationalPoly>,
}

impl VerifiedRationalGb {
    /// The prime of the prime section. The prime-field verifier proved it
    /// prime.
    pub fn prime(&self) -> u64 {
        self.prime
    }

    /// The number of variables.
    pub fn nvars(&self) -> usize {
        self.nvars
    }

    /// Report whether the certificate is of kind 1, affine input. A kind 0
    /// certificate holds homogeneous input.
    pub fn is_affine(&self) -> bool {
        self.affine
    }

    /// The input polynomials, in certificate order, zero polynomials and
    /// duplicates included.
    pub fn input(&self) -> &[RationalPoly] {
        &self.input
    }

    /// The reduced basis, sorted strictly descending by leading monomial.
    pub fn basis(&self) -> &[RationalPoly] {
        &self.basis
    }

    /// Take the owned input and basis.
    pub fn into_parts(self) -> (Vec<RationalPoly>, Vec<RationalPoly>) {
        (self.input, self.basis)
    }
}

/// The decoded input and basis lists used to attribute a v3 rejection.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct DecodedRationalLists {
    nvars: usize,
    affine: bool,
    input: Vec<RationalPoly>,
    basis: Vec<RationalPoly>,
}

impl DecodedRationalLists {
    pub(crate) fn nvars(&self) -> usize {
        self.nvars
    }

    pub(crate) fn is_affine(&self) -> bool {
        self.affine
    }

    pub(crate) fn input(&self) -> &[RationalPoly] {
        &self.input
    }

    pub(crate) fn basis(&self) -> &[RationalPoly] {
        &self.basis
    }
}

/// Decode the kind, the variable count, the input list, and the basis list
/// under the caps of the verifier.
///
/// Before dropping the last coordinate of a kind 1 list, check that the
/// homogenizing exponent is zero in every term.
pub(crate) fn decode_lists(
    bytes: &[u8],
    limits: &Limits,
) -> Result<DecodedRationalLists, VerifyError> {
    let outcome = decode_lists_within(bytes, limits);
    if !matches!(&outcome, Err(error) if error.is_exhaustion()) {
        limits.check_deadline()?;
    }
    outcome
}

fn decode_lists_within(bytes: &[u8], limits: &Limits) -> Result<DecodedRationalLists, VerifyError> {
    if bytes.len() > limits.max_bytes {
        return Err(VerifyError::CapExceeded {
            cap: Cap::Bytes,
            limit: limits.max_bytes,
        });
    }
    let mut meter = Meter::new(limits);
    let header = decode::header(bytes, &mut meter)?;
    meter.set_nvars(header.width);
    meter.poll()?;
    let sections = decode::sections(bytes, &header, limits, &mut meter)?;
    let affine = header.kind == 1;
    if affine {
        affine::check_free_of_h(&mut meter, &sections.input, Location::Input)?;
        affine::check_free_of_h(&mut meter, &sections.basis, Location::Basis)?;
    }
    let (input, basis) = sections.into_lists(&mut meter);
    let input = convert(input, header.nvars, affine, &mut meter)?;
    let basis = convert(basis, header.nvars, affine, &mut meter)?;
    Ok(DecodedRationalLists {
        nvars: header.nvars,
        affine,
        input,
        basis,
    })
}

/// Verify v3 certificate bytes under caller-supplied caps.
pub(crate) fn verify_with_limits(
    bytes: &[u8],
    limits: &Limits,
) -> Result<VerifiedRationalGb, VerifyError> {
    let outcome = check(bytes, limits);
    // A passed deadline outranks acceptance and invalidity. A cap already
    // reported remains a cap because the verifier stopped at that boundary.
    if !matches!(&outcome, Err(error) if error.is_exhaustion()) {
        limits.check_deadline()?;
    }
    outcome
}

fn check(bytes: &[u8], limits: &Limits) -> Result<VerifiedRationalGb, VerifyError> {
    if bytes.len() > limits.max_bytes {
        return Err(VerifyError::CapExceeded {
            cap: Cap::Bytes,
            limit: limits.max_bytes,
        });
    }
    check_with(bytes, limits, &mut Meter::new(limits))
}

fn check_with(
    bytes: &[u8],
    limits: &Limits,
    meter: &mut Meter,
) -> Result<VerifiedRationalGb, VerifyError> {
    let header = decode::header(bytes, meter)?;
    meter.set_nvars(header.width);
    meter.poll()?;
    let sections = decode::sections(bytes, &header, limits, meter)?;

    let (start, end) = header.sections[4];
    let prime_section = &bytes[start..end];
    let mut divisions = obligations::Divisions::new(limits);
    let prime = if header.kind == 0 {
        obligations::kind0(
            meter,
            limits,
            &mut divisions,
            prime_section,
            (&sections.input, &sections.basis, Site::Basis),
            header.width,
        )?
    } else {
        affine(
            meter,
            limits,
            &mut divisions,
            prime_section,
            &sections,
            header.width,
        )?
    };

    let (input, basis) = sections.into_lists(meter);
    let affine = header.kind == 1;
    let verified = VerifiedRationalGb {
        prime,
        nvars: header.nvars,
        affine,
        input: convert(input, header.nvars, affine, meter)?,
        basis: convert(basis, header.nvars, affine, meter)?,
    };
    meter.poll()?;
    Ok(verified)
}

/// Kind 1, section 12.3 of the contract.
fn affine(
    m: &mut Meter,
    limits: &Limits,
    divisions: &mut obligations::Divisions,
    prime_section: &[u8],
    sections: &decode::Sections,
    width: usize,
) -> Result<u64, VerifyError> {
    let live_mark = m.live();
    let homogenized = affine::homogenize(m, &sections.input)?;
    let prime = obligations::kind0(
        m,
        limits,
        divisions,
        prime_section,
        (&homogenized, &sections.auxiliary, Site::Auxiliary),
        width,
    )?;
    drop(homogenized);
    m.release_live_to(live_mark);
    affine::check_free_of_h(m, &sections.basis, Location::Basis)?;
    obligations::basis_shape(m, limits, &sections.basis, Site::Basis)?;
    m.poll()?;
    affine_dehomogenized(m, divisions, sections)?;
    m.release_live_to(live_mark);
    Ok(prime)
}

/// The dehomogenized half of kind 1: membership of the dehomogenized
/// auxiliary basis in the basis, then coverage. Drops the dehomogenized
/// list before it returns.
fn affine_dehomogenized(
    m: &mut Meter,
    divisions: &mut obligations::Divisions,
    sections: &decode::Sections,
) -> Result<(), VerifyError> {
    let dehomogenized = affine::dehomogenize(m, &sections.auxiliary)?;
    obligations::membership(m, divisions, &sections.basis, &dehomogenized, |basis| {
        VerifyError::BasisMembership { basis }
    })?;
    m.poll()?;
    affine::coverage(m, &sections.basis, &dehomogenized)?;
    m.poll()
}

/// Convert decoded polynomials. A kind 1 monomial drops the last exponent,
/// which is zero.
fn convert(
    polys: Vec<QPoly>,
    nvars: usize,
    affine: bool,
    meter: &mut Meter,
) -> Result<Vec<RationalPoly>, VerifyError> {
    let source_bytes = polys.len().saturating_mul(size_of::<QPoly>());
    meter.hold_live(polys.len().saturating_mul(size_of::<RationalPoly>()))?;
    let mut out = Vec::with_capacity(polys.len());
    for f in polys {
        meter.charge(1)?;
        let mut price = 0usize;
        for t in &f.terms {
            meter.charge(1)?;
            price = price.saturating_add(meter.term_price(&t.coeff));
        }
        meter.hold_live(price)?;
        let mut terms = Vec::with_capacity(f.terms.len());
        for t in f.terms {
            meter.charge(t.coeff.limb_len() as u64 + meter.mono_cost())?;
            let mono = if affine {
                Mono::new(t.mono.exps()[..nvars].to_vec())
            } else {
                t.mono
            };
            terms.push(RationalTerm {
                coeff: RationalCoeff::of(&t.coeff),
                mono,
            });
        }
        meter.release_live(price);
        out.push(RationalPoly { terms });
    }
    meter.release_live(source_bytes);
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn fixture(name: &str) -> Vec<u8> {
        let text = std::fs::read_to_string(
            std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
                .join("tests/inputs/v3")
                .join(format!("{name}.hex")),
        )
        .expect("the fixture exists");
        let digits: Vec<u8> = text.bytes().filter(|b| !b.is_ascii_whitespace()).collect();
        digits
            .chunks(2)
            .map(|pair| u8::from_str_radix(std::str::from_utf8(pair).unwrap(), 16).unwrap())
            .collect()
    }

    /// The peak and the sum of the live charges of one accepted run.
    fn live_record(bytes: &[u8], limits: &Limits) -> (usize, usize) {
        let mut meter = Meter::new(limits);
        assert!(check_with(bytes, limits, &mut meter).is_ok());
        meter.record
    }

    #[test]
    fn the_least_passing_live_cap_is_sharp_and_below_the_summed_charges() {
        // The prime leg runs under the cap minus the outer live bytes, so
        // the least passing cap is at or above the outer peak.
        for name in ["affine", "twisted-cubic", "clearing"] {
            let bytes = fixture(name);
            let (peak, summed) = live_record(&bytes, &Limits::default());
            assert!(peak < summed, "{name}: the run releases live bytes");
            let with = |cap: usize| Limits {
                max_live_bytes: cap,
                ..Limits::default()
            };
            let (mut low, mut high) = (peak, Limits::default().max_live_bytes);
            assert!(check(&bytes, &with(high)).is_ok());
            while low < high {
                let mid = low + (high - low) / 2;
                if check(&bytes, &with(mid)).is_ok() {
                    high = mid;
                } else {
                    low = mid + 1;
                }
            }
            assert!(low >= peak, "{name}: the outer peak is a lower bound");
            assert!(
                check(&bytes, &with(low)).is_ok(),
                "{name}: the least cap passes"
            );
            assert!(
                matches!(
                    check(&bytes, &with(low - 1)),
                    Err(VerifyError::CapExceeded {
                        cap: Cap::LiveBytes,
                        ..
                    })
                ),
                "{name}: one byte under the least cap stops the run"
            );
        }
    }

    #[test]
    fn final_conversion_releases_decoded_storage() {
        let bytes = fixture("affine");
        let limits = Limits::default();
        let mut meter = Meter::new(&limits);
        let verified = check_with(&bytes, &limits, &mut meter).expect("fixture passes");
        let terms = verified
            .input
            .iter()
            .chain(&verified.basis)
            .flat_map(|poly| poly.terms.iter())
            .map(|term| {
                meter.term_price_of_bytes(term.coeff.numerator.len(), term.coeff.denominator.len())
            })
            .sum::<usize>();
        let expected = (verified.input.len() + verified.basis.len())
            .saturating_mul(size_of::<RationalPoly>())
            .saturating_add(terms);
        assert_eq!(meter.live(), expected);
    }
}
