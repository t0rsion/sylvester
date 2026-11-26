//! End-to-end tests for the `sylv-gb-cert-v3` verifier.
//!
//! No writer exists yet, so the file carries a small test-only encoder
//! written from `docs/certificate-v3.md`. It sorts the pool, orders the
//! terms, and writes canonical coefficients, so a test can change one field
//! of a valid certificate and keep every other byte canonical. Prime
//! sections come from `Ideal::groebner_basis_certified` over the cleared
//! images, which the encoder computes by the rule of section 4.3. The
//! encoder shares no code with the verifier.

use std::cmp::Ordering;
use std::time::{Duration, Instant};

use sylvester::verify::{
    BasisFault, BinaryFault, BindingFault, Cap, CoefficientFault, CoefficientPart, Limits,
    Location, PolyFault, PoolFault, VerifiedRationalGb, VerifyError, verify, verify_rational,
    verify_rational_with_limits,
};
use sylvester::{ComputeOptions, PolynomialRing};

/// The prime of the prime sections.
const P: u64 = 32003;

/// A term: numerator, positive denominator, and one exponent per variable.
type Term = (i64, u64, Vec<u32>);
type Terms = Vec<Term>;

fn t(num: i64, den: u64, exps: &[u32]) -> Term {
    (num, den, exps.to_vec())
}

fn gcd(a: u128, b: u128) -> u128 {
    if b == 0 { a } else { gcd(b, a % b) }
}

fn varint(out: &mut Vec<u8>, mut value: u64) {
    while value >= 0x80 {
        out.push((value as u8 & 0x7f) | 0x80);
        value >>= 7;
    }
    out.push(value as u8);
}

fn string(out: &mut Vec<u8>, text: &str) {
    varint(out, text.len() as u64);
    out.extend_from_slice(text.as_bytes());
}

fn le_bytes(mut value: u128) -> Vec<u8> {
    let mut out = Vec::new();
    while value > 0 {
        out.push(value as u8);
        value >>= 8;
    }
    out
}

/// The canonical bytes of a coefficient, section 5.5.
fn coefficient(num: i64, den: u64) -> Vec<u8> {
    let g = gcd(u128::from(num.unsigned_abs()), u128::from(den));
    let mut out = Vec::new();
    varint(&mut out, u64::from(num < 0));
    raw_magnitude(&mut out, &le_bytes(u128::from(num.unsigned_abs()) / g));
    raw_magnitude(&mut out, &le_bytes(u128::from(den) / g));
    out
}

fn raw_magnitude(out: &mut Vec<u8>, bytes: &[u8]) {
    varint(out, bytes.len() as u64);
    out.extend_from_slice(bytes);
}

/// A coefficient with every field written as given.
fn raw_coefficient(sign: u64, num: &[u8], den: &[u8]) -> Vec<u8> {
    let mut out = Vec::new();
    varint(&mut out, sign);
    raw_magnitude(&mut out, num);
    raw_magnitude(&mut out, den);
    out
}

/// Compare two dense monomials under grevlex.
fn grevlex(a: &[u32], b: &[u32]) -> Ordering {
    let (da, db): (u64, u64) = (
        a.iter().map(|&e| u64::from(e)).sum(),
        b.iter().map(|&e| u64::from(e)).sum(),
    );
    match da.cmp(&db) {
        Ordering::Equal => {
            for (x, y) in a.iter().zip(b).rev() {
                if x != y {
                    return y.cmp(x);
                }
            }
            Ordering::Equal
        }
        other => other,
    }
}

/// The section bytes of a certificate, before the lengths are computed.
#[derive(Clone)]
struct Parts {
    kind: u64,
    nvars: usize,
    pool: Vec<u8>,
    input: Vec<u8>,
    basis: Vec<u8>,
    auxiliary: Vec<u8>,
    prime: Vec<u8>,
}

impl Parts {
    fn bytes(&self) -> Vec<u8> {
        let mut out = vec![0x53, 0x59, 0x4c, 0x56, 0x51, 0x42, 0x03, 0x00];
        string(&mut out, "sylv-gb-cert-v3");
        string(&mut out, "grevlex-v1");
        varint(&mut out, self.kind);
        varint(&mut out, self.nvars as u64);
        let sections = [
            &self.pool,
            &self.input,
            &self.basis,
            &self.auxiliary,
            &self.prime,
        ];
        for section in sections {
            varint(&mut out, section.len() as u64);
        }
        for section in sections {
            out.extend_from_slice(section);
        }
        out
    }
}

/// Encode a pool from sorted ascending dense monomials.
fn encode_pool(monos: &[Vec<u32>]) -> Vec<u8> {
    let mut out = Vec::new();
    varint(&mut out, monos.len() as u64);
    for mono in monos {
        let support: Vec<(usize, u32)> = mono
            .iter()
            .copied()
            .enumerate()
            .filter(|&(_, e)| e > 0)
            .collect();
        varint(&mut out, support.len() as u64);
        for (variable, exponent) in support {
            varint(&mut out, variable as u64);
            varint(&mut out, u64::from(exponent));
        }
    }
    out
}

fn encode_polys(polys: &[Terms], pool: &[Vec<u32>]) -> Vec<u8> {
    let mut out = Vec::new();
    varint(&mut out, polys.len() as u64);
    for poly in polys {
        let mut terms: Vec<&Term> = poly.iter().collect();
        terms.sort_by(|a, b| grevlex(&b.2, &a.2));
        varint(&mut out, terms.len() as u64);
        for (num, den, exps) in terms {
            out.extend(coefficient(*num, *den));
            let index = pool
                .iter()
                .position(|m| m == exps)
                .expect("the pool holds every monomial");
            varint(&mut out, index as u64);
        }
    }
    out
}

/// The cleared integer polynomial of section 4.3, over `i128`.
fn cleared(poly: &Terms) -> Vec<(i64, Vec<u16>)> {
    if poly.is_empty() {
        return Vec::new();
    }
    let l = poly.iter().fold(1u128, |l, (_, d, _)| {
        l / gcd(l, u128::from(*d)) * u128::from(*d)
    });
    let scaled: Vec<i128> = poly
        .iter()
        .map(|(n, d, _)| i128::from(*n) * (l / u128::from(*d)) as i128)
        .collect();
    let c = scaled.iter().fold(0u128, |c, z| gcd(c, z.unsigned_abs())) as i128;
    poly.iter()
        .zip(scaled)
        .map(|((_, _, exps), z)| {
            (
                i64::try_from(z / c).expect("the test coefficients are small"),
                exps.iter().map(|&e| e as u16).collect(),
            )
        })
        .collect()
}

/// A prime section: the v2 certificate of the images of `input`.
fn prime_section(nvars: usize, input: &[Terms]) -> Vec<u8> {
    prime_section_with(nvars, input, ComputeOptions::new())
}

fn prime_section_with(nvars: usize, input: &[Terms], options: ComputeOptions) -> Vec<u8> {
    let names: Vec<String> = (0..nvars).map(|i| format!("x{i}")).collect();
    let ring = PolynomialRing::prime_field(P, names).expect("the modulus is prime");
    let generators: Vec<_> = input
        .iter()
        .map(|poly| {
            ring.polynomial(cleared(poly))
                .expect("the exponents fit the ring")
        })
        .collect();
    let ideal = ring.ideal(generators).expect("one ring");
    ideal
        .groebner_basis_certified(options)
        .expect("the engine certifies")
        .into_parts()
        .1
}

/// A v1 prime section, from the classic backend.
fn v1_prime_section(nvars: usize, input: &[Terms]) -> Vec<u8> {
    let classic = ComputeOptions::new().backend(sylvester::Backend::Classic);
    prime_section_with(nvars, input, classic)
}

/// The rejection of a prime section that starts with `{`.
fn v1_rejection() -> VerifyError {
    VerifyError::PrimeSection {
        error: Box::new(VerifyError::Format { first: Some(b'{') }),
    }
}

/// A certificate described by its polynomials.
#[derive(Clone)]
struct Spec {
    kind: u64,
    nvars: usize,
    input: Vec<Terms>,
    basis: Vec<Terms>,
    auxiliary: Vec<Terms>,
}

impl Spec {
    fn new(nvars: usize, input: Vec<Terms>, basis: Vec<Terms>) -> Spec {
        Spec {
            kind: 0,
            nvars,
            input,
            basis,
            auxiliary: Vec::new(),
        }
    }

    /// A kind 1 spec. The terms hold `nvars + 1` exponents, `h` last.
    fn affine(nvars: usize, input: Vec<Terms>, basis: Vec<Terms>, auxiliary: Vec<Terms>) -> Spec {
        Spec {
            kind: 1,
            nvars,
            input,
            basis,
            auxiliary,
        }
    }

    fn prime_input(&self) -> Vec<Terms> {
        if self.kind == 0 {
            self.input.clone()
        } else {
            self.input.iter().map(homogenize).collect()
        }
    }

    fn pool(&self) -> Vec<Vec<u32>> {
        let mut monos: Vec<Vec<u32>> = self
            .input
            .iter()
            .chain(&self.basis)
            .chain(&self.auxiliary)
            .flatten()
            .map(|term| term.2.clone())
            .collect();
        monos.sort_by(|a, b| grevlex(a, b));
        monos.dedup();
        monos
    }

    /// The parts, with `prime` as the prime section.
    fn parts_with(&self, prime: Vec<u8>) -> Parts {
        let pool = self.pool();
        let auxiliary = if self.kind == 0 {
            Vec::new()
        } else {
            encode_polys(&self.auxiliary, &pool)
        };
        Parts {
            kind: self.kind,
            nvars: self.nvars,
            pool: encode_pool(&pool),
            input: encode_polys(&self.input, &pool),
            basis: encode_polys(&self.basis, &pool),
            auxiliary,
            prime,
        }
    }

    fn parts(&self) -> Parts {
        let width = self.nvars + self.kind as usize;
        self.parts_with(prime_section(width, &self.prime_input()))
    }

    fn bytes(&self) -> Vec<u8> {
        self.parts().bytes()
    }
}

/// The homogenization of a polynomial with `h` as the last variable.
fn homogenize(poly: &Terms) -> Terms {
    let degree = poly
        .iter()
        .map(|(_, _, exps)| exps.iter().sum::<u32>())
        .max()
        .unwrap_or(0);
    poly.iter()
        .map(|(n, d, exps)| {
            let mut exps = exps.clone();
            let last = exps.len() - 1;
            exps[last] = degree - exps.iter().sum::<u32>();
            (*n, *d, exps)
        })
        .collect()
}

fn twisted_cubic() -> Spec {
    // Variables a, b, c, d.
    let f0 = vec![t(1, 1, &[1, 0, 1, 0]), t(-1, 1, &[0, 2, 0, 0])];
    let f1 = vec![t(1, 1, &[1, 0, 0, 1]), t(-1, 1, &[0, 1, 1, 0])];
    let f2 = vec![t(1, 1, &[0, 1, 0, 1]), t(-1, 1, &[0, 0, 2, 0])];
    let g0 = vec![t(1, 1, &[0, 2, 0, 0]), t(-1, 1, &[1, 0, 1, 0])];
    let g1 = vec![t(1, 1, &[0, 1, 1, 0]), t(-1, 1, &[1, 0, 0, 1])];
    let g2 = vec![t(1, 1, &[0, 0, 2, 0]), t(-1, 1, &[0, 1, 0, 1])];
    Spec::new(4, vec![f0, f1, f2], vec![g0, g1, g2])
}

fn accepted(bytes: &[u8]) -> VerifiedRationalGb {
    verify_rational(bytes).unwrap_or_else(|error| panic!("the verifier rejected: {error}"))
}

fn rejected(bytes: &[u8]) -> VerifyError {
    verify_rational(bytes).expect_err("the verifier rejects")
}

#[test]
fn accepts_the_twisted_cubic() {
    let verified = accepted(&twisted_cubic().bytes());
    assert_eq!(verified.nvars(), 4);
    assert_eq!(verified.prime(), P);
    assert_eq!(verified.input().len(), 3);
    assert_eq!(verified.basis().len(), 3);
    let (input, basis) = verified.into_parts();
    assert_eq!((input.len(), basis.len()), (3, 3));
}

#[test]
fn the_accepted_polynomials_expose_canonical_coefficients() {
    let verified = accepted(&twisted_cubic().bytes());
    let lead = &verified.input()[0].terms()[0];
    assert!(lead.coeff().is_negative());
    assert_eq!(lead.coeff().numerator_le_bytes(), &[1]);
    assert_eq!(lead.coeff().denominator_le_bytes(), &[1]);
    assert_eq!(lead.mono().exps(), &[0, 2, 0, 0]);
    let g0 = &verified.basis()[0];
    assert_eq!(g0.lm().expect("nonzero").exps(), &[0, 2, 0, 0]);
    assert!(!g0.terms()[0].coeff().is_negative());
    assert!(g0.terms()[1].coeff().is_negative());
}

#[test]
fn rejects_a_v1_prime_section() {
    let spec = twisted_cubic();
    let prime = v1_prime_section(4, &spec.input);
    assert_eq!(prime[0], b'{');
    assert_eq!(rejected(&spec.parts_with(prime).bytes()), v1_rejection());
}

#[test]
fn rejects_a_large_v1_prime_section_before_parsing_it() {
    // The section is not valid v1. A v1 parse would report another error,
    // so the allowlist rejection shows that no v1 byte was read.
    let mut prime = b"{\"basis\":[".to_vec();
    for i in 0..5000 {
        if i > 0 {
            prime.push(b',');
        }
        prime.extend_from_slice(b"[[1,[1,0]]]");
    }
    prime.extend_from_slice(b"]}");
    let spec = twisted_cubic();
    let start = Instant::now();
    assert_eq!(rejected(&spec.parts_with(prime).bytes()), v1_rejection());
    assert!(start.elapsed() < Duration::from_secs(5));
}

#[test]
fn the_generic_verifier_rejects_v3_bytes() {
    let error = verify(&twisted_cubic().bytes()).expect_err("v3 is not routed");
    assert!(matches!(error, VerifyError::MalformedBinary { .. }));
}

#[test]
fn accepts_a_rational_input_with_content() {
    // h = 6*x^2 - 4*x*y clears to 3*x^2 - 2*x*y. G is the monic multiple.
    let input = vec![vec![t(6, 1, &[2, 0]), t(-4, 1, &[1, 1])]];
    let basis = vec![vec![t(1, 1, &[2, 0]), t(-2, 3, &[1, 1])]];
    let verified = accepted(&Spec::new(2, input, basis).bytes());
    let tail = &verified.basis()[0].terms()[1].coeff();
    assert!(tail.is_negative());
    assert_eq!(tail.numerator_le_bytes(), &[2]);
    assert_eq!(tail.denominator_le_bytes(), &[3]);
}

#[test]
fn accepts_rational_coefficients_with_a_common_denominator() {
    // g = (1/2) x^2 - (1/2) x*y clears to x^2 - x*y.
    let input = vec![vec![t(1, 2, &[2, 0]), t(-1, 2, &[1, 1])]];
    let basis = vec![vec![t(1, 1, &[2, 0]), t(-1, 1, &[1, 1])]];
    accepted(&Spec::new(2, input, basis).bytes());
}

#[test]
fn accepts_swapped_input_order_and_preserves_it() {
    let mut spec = twisted_cubic();
    spec.input.swap(0, 1);
    let verified = accepted(&spec.bytes());
    assert_eq!(verified.input()[0].terms()[0].mono().exps(), &[0, 1, 1, 0]);
}

#[test]
fn rejects_swapped_input_order_against_the_prime_section() {
    let spec = twisted_cubic();
    let prime = prime_section(4, &spec.input);
    let mut swapped = spec.clone();
    swapped.input.swap(0, 1);
    let error = rejected(&swapped.parts_with(prime).bytes());
    assert_eq!(
        error,
        VerifyError::Binding {
            fault: BindingFault::InputImage { index: 0 }
        }
    );
}

#[test]
fn rejects_a_prime_section_for_different_generators() {
    let spec = twisted_cubic();
    let mut other = spec.input.clone();
    other[2] = vec![t(1, 1, &[0, 1, 0, 1]), t(1, 1, &[0, 0, 2, 0])];
    let error = rejected(&spec.parts_with(prime_section(4, &other)).bytes());
    assert_eq!(
        error,
        VerifyError::Binding {
            fault: BindingFault::InputImage { index: 2 }
        }
    );
}

#[test]
fn rejects_a_prime_section_with_another_input_count() {
    let spec = twisted_cubic();
    let two = spec.input[..2].to_vec();
    let error = rejected(&spec.parts_with(prime_section(4, &two)).bytes());
    assert_eq!(
        error,
        VerifyError::Binding {
            fault: BindingFault::InputCount { prime: 2, input: 3 }
        }
    );
}

#[test]
fn rejects_a_variable_count_that_differs_from_the_prime_section() {
    // The header declares four variables. The prime section is over five.
    let spec = twisted_cubic();
    let wide: Vec<Terms> = spec
        .input
        .iter()
        .map(|poly| {
            poly.iter()
                .map(|(n, d, exps)| {
                    let mut exps = exps.clone();
                    exps.push(0);
                    (*n, *d, exps)
                })
                .collect()
        })
        .collect();
    let error = rejected(&spec.parts_with(prime_section(5, &wide)).bytes());
    assert_eq!(
        error,
        VerifyError::Binding {
            fault: BindingFault::Nvars {
                prime: 5,
                header: 4
            }
        }
    );
}

#[test]
fn rejects_a_candidate_that_fails_the_divisibility_check() {
    // The key soundness case. Shape, T1, and T2 would pass for the
    // candidate {a, b, c, d} only if the ideal were the maximal ideal. The
    // prime section is genuine for the twisted cubic, so the divisibility
    // step must reject.
    let mut spec = twisted_cubic();
    spec.basis = vec![
        vec![t(1, 1, &[1, 0, 0, 0])],
        vec![t(1, 1, &[0, 1, 0, 0])],
        vec![t(1, 1, &[0, 0, 1, 0])],
        vec![t(1, 1, &[0, 0, 0, 1])],
    ];
    assert_eq!(
        rejected(&spec.bytes()),
        VerifyError::Divisibility { basis: 0 }
    );
}

#[test]
fn rejects_the_unit_candidate_for_a_proper_ideal() {
    let spec = Spec::new(
        2,
        vec![vec![t(1, 1, &[2, 0])]],
        vec![vec![t(1, 1, &[0, 0])]],
    );
    assert_eq!(
        rejected(&spec.bytes()),
        VerifyError::Divisibility { basis: 0 }
    );
}

#[test]
fn rejects_a_failed_membership_division() {
    let mut spec = twisted_cubic();
    spec.basis.pop();
    assert_eq!(
        rejected(&spec.bytes()),
        VerifyError::MembershipRemainder { input: 2 }
    );
}

#[test]
fn rejects_a_failed_s_polynomial_division() {
    // F = G = {x*y - z^2, y^2 - x*z}. The S-polynomial leads with x^2*z.
    let g0 = vec![t(1, 1, &[1, 1, 0]), t(-1, 1, &[0, 0, 2])];
    let g1 = vec![t(1, 1, &[0, 2, 0]), t(-1, 1, &[1, 0, 1])];
    let spec = Spec::new(3, vec![g0.clone(), g1.clone()], vec![g0, g1]);
    assert_eq!(
        rejected(&spec.bytes()),
        VerifyError::SpairRemainder { i: 0, j: 1 }
    );
}

#[test]
fn rejects_a_non_monic_basis() {
    let mut spec = twisted_cubic();
    spec.basis[0] = vec![t(2, 1, &[0, 2, 0, 0]), t(-2, 1, &[1, 0, 1, 0])];
    assert_eq!(
        rejected(&spec.bytes()),
        VerifyError::Basis {
            index: 0,
            fault: BasisFault::LeadNotOne
        }
    );
}

#[test]
fn rejects_an_unsorted_basis() {
    let mut spec = twisted_cubic();
    spec.basis.swap(0, 1);
    assert_eq!(
        rejected(&spec.bytes()),
        VerifyError::Basis {
            index: 1,
            fault: BasisFault::NotDescending
        }
    );
}

#[test]
fn rejects_a_zero_basis_element() {
    let mut spec = twisted_cubic();
    spec.basis.push(Vec::new());
    assert_eq!(
        rejected(&spec.bytes()),
        VerifyError::Basis {
            index: 3,
            fault: BasisFault::Zero
        }
    );
}

#[test]
fn rejects_a_basis_that_is_not_interreduced() {
    let tail = Spec::new(
        2,
        vec![vec![t(1, 1, &[2, 0])]],
        vec![
            vec![t(1, 1, &[2, 0]), t(1, 1, &[1, 1])],
            vec![t(1, 1, &[1, 1]), t(1, 1, &[0, 2])],
        ],
    );
    assert_eq!(
        rejected(&tail.bytes()),
        VerifyError::Basis {
            index: 0,
            fault: BasisFault::TailReducible { term: 1, by: 1 }
        }
    );
    let lead = Spec::new(
        2,
        vec![vec![t(1, 1, &[2, 0])]],
        vec![vec![t(1, 1, &[2, 0])], vec![t(1, 1, &[1, 0])]],
    );
    assert_eq!(
        rejected(&lead.bytes()),
        VerifyError::Basis {
            index: 0,
            fault: BasisFault::LeadDivisible { by: 1 }
        }
    );
}

#[test]
fn rejects_a_nonhomogeneous_input_and_basis() {
    let input = Spec::new(
        2,
        vec![vec![t(1, 1, &[1, 0]), t(1, 1, &[0, 0])]],
        vec![vec![t(1, 1, &[0, 0])]],
    );
    assert_eq!(
        rejected(&input.bytes()),
        VerifyError::NotHomogeneous {
            at: Location::Input(0)
        }
    );
    let basis = Spec::new(
        2,
        vec![vec![t(1, 1, &[2, 0])]],
        vec![vec![t(1, 1, &[2, 0]), t(1, 1, &[1, 0])]],
    );
    assert_eq!(
        rejected(&basis.bytes()),
        VerifyError::NotHomogeneous {
            at: Location::Basis(0)
        }
    );
}

#[test]
fn rejects_a_prime_section_that_is_a_v3_certificate() {
    let inner = twisted_cubic().bytes();
    let outer = twisted_cubic().parts_with(inner).bytes();
    assert!(matches!(rejected(&outer), VerifyError::PrimeSection { .. }));
}

#[test]
fn rejects_an_invalid_prime_section_as_a_prime_section_error() {
    let spec = twisted_cubic();
    let mut prime = prime_section(4, &spec.input);
    let last = prime.len() - 1;
    prime[last] ^= 0xff;
    let error = rejected(&spec.parts_with(prime).bytes());
    assert!(
        matches!(error, VerifyError::PrimeSection { .. }),
        "{error:?}"
    );
    let error = rejected(&spec.parts_with(Vec::new()).bytes());
    assert!(matches!(error, VerifyError::PrimeSection { .. }));
}

#[test]
fn accepts_zero_and_duplicate_generators() {
    let x2 = vec![t(1, 1, &[2, 0])];
    let spec = Spec::new(
        2,
        vec![x2.clone(), Vec::new(), x2.clone()],
        vec![x2.clone()],
    );
    let verified = accepted(&spec.bytes());
    assert_eq!(verified.input().len(), 3);
    assert!(verified.input()[1].is_zero());
    assert_eq!(verified.input()[0], verified.input()[2]);
}

#[test]
fn accepts_an_empty_basis_for_an_all_zero_input() {
    let zero = Spec::new(2, vec![Vec::new()], Vec::new());
    let verified = accepted(&zero.bytes());
    assert!(verified.basis().is_empty());
    assert!(verified.input()[0].is_zero());
    let empty = Spec::new(2, Vec::new(), Vec::new());
    accepted(&empty.bytes());
}

#[test]
fn accepts_the_unit_ideal() {
    let unit = Spec::new(
        2,
        vec![vec![t(1, 1, &[1, 0])], vec![t(3, 5, &[0, 0])]],
        vec![vec![t(1, 1, &[0, 0])]],
    );
    accepted(&unit.bytes());
    let constant = Spec::new(
        2,
        vec![vec![t(-7, 3, &[0, 0])]],
        vec![vec![t(1, 1, &[0, 0])]],
    );
    accepted(&constant.bytes());
}

#[test]
fn a_false_claim_that_passes_65535_in_a_division_is_a_membership_rejection() {
    // F = [x*y^65535, x, y], G = [x - y]. The first division multiplies
    // x - y by y^65535 and forms y^65536. The intermediate exponent is
    // legal, and the remainder y^65536 is nonzero.
    let input = vec![
        vec![t(1, 1, &[1, 65535])],
        vec![t(1, 1, &[1, 0])],
        vec![t(1, 1, &[0, 1])],
    ];
    let basis = vec![vec![t(1, 1, &[1, 0]), t(-1, 1, &[0, 1])]];
    let error = rejected(&Spec::new(2, input, basis).bytes());
    assert_eq!(error, VerifyError::MembershipRemainder { input: 0 });
}

#[test]
fn a_true_claim_with_an_intermediate_exponent_past_65535_is_accepted() {
    // Variables x, y, z. F = [x*y^65535*z^2, x*y^2 - p*y^3, z^2] and
    // G = [x*y^2 - p*y^3, z^2], with p the prime of the prime section. The
    // image of the second generator modulo p is x*y^2, so the prime-field
    // engine never forms an exponent past 65535. Over Q the first division
    // forms y^65533 * y^3 = y^65536, leaves p*y^65536*z^2, and reduces it
    // by z^2 to zero. Every pool exponent is at most 65535.
    let p = i64::try_from(P).expect("small");
    let a = vec![t(1, 1, &[1, 2, 0]), t(-p, 1, &[0, 3, 0])];
    let input = vec![
        vec![t(1, 1, &[1, 65535, 2])],
        a.clone(),
        monomial(&[0, 0, 2]),
    ];
    let basis = vec![a, monomial(&[0, 0, 2])];
    let verified = accepted(&Spec::new(3, input, basis).bytes());
    assert_eq!(verified.basis().len(), 2);
}

fn monomial(exps: &[u32]) -> Terms {
    vec![t(1, 1, exps)]
}

#[test]
fn accepts_a_basis_with_a_strictly_chained_pair() {
    // The leading monomials are x^2*y, y*z^2, and x*z. The pair (0, 1) has
    // lcm x^2*y*z^2. The element x*z divides it, and both of its lcms with
    // the pair members are proper divisors, so the pair is skipped.
    let g = vec![
        monomial(&[2, 1, 0]),
        monomial(&[0, 1, 2]),
        monomial(&[1, 0, 1]),
    ];
    accepted(&Spec::new(3, g.clone(), g).bytes());
}

#[test]
fn a_chain_that_is_not_strict_does_not_skip_the_pair() {
    // G = {x*y - z^2, x*z, y*z}. For the pair (0, 1) the only other
    // element is y*z, and lcm(x*y, y*z) equals the pair lcm x*y*z, so the
    // pair is not chained. Its S-polynomial leaves -z^3. A verifier that
    // skipped it would report the pair (0, 2) instead.
    let g = vec![
        vec![t(1, 1, &[1, 1, 0]), t(-1, 1, &[0, 0, 2])],
        monomial(&[1, 0, 1]),
        monomial(&[0, 1, 1]),
    ];
    let error = rejected(&Spec::new(3, g.clone(), g).bytes());
    assert_eq!(error, VerifyError::SpairRemainder { i: 0, j: 1 });
}

#[test]
fn a_term_that_vanishes_modulo_the_prime_is_dropped_from_the_image() {
    // The image of x^2 + 32003*x*y is x^2, so the prime section holds x^2.
    let f0 = vec![
        t(1, 1, &[2, 0]),
        t(i64::try_from(P).expect("small"), 1, &[1, 1]),
    ];
    let g = vec![f0.clone(), monomial(&[0, 2])];
    accepted(&Spec::new(2, g.clone(), g).bytes());
}

#[test]
fn accepts_coefficients_past_64_bits() {
    let big = raw_coefficient(0, &[0, 0, 0, 0, 0, 0, 0, 0, 0x40], &[1]);
    let bytes = tiny_with(|parts| parts.input = section(&[&[(big, 0)]]));
    accepted(&bytes);
    let small = raw_coefficient(0, &[3], &[0, 0, 0, 0, 0, 0, 0, 0, 1]);
    let bytes = tiny_with(|parts| parts.input = section(&[&[(small, 0)]]));
    accepted(&bytes);
}

/// Pad terms with zero exponents of `h`.
fn with_h(poly: &Terms) -> Terms {
    poly.iter()
        .map(|(n, d, exps)| {
            let mut exps = exps.clone();
            exps.push(0);
            (*n, *d, exps)
        })
        .collect()
}

/// The affine example of the contract: `x^2 + y - 1` and `x*y - 2`. G comes
/// from the rational driver over Q[x, y]. H comes from the driver over
/// Q[x, y, h] on the homogenized generators.
fn affine_example() -> Spec {
    let ring = sylvester::PolynomialRing::rationals(["x", "y"]).expect("names");
    let texts = ["x^2 + y - 1", "x*y - 2"];
    let polys: Vec<_> = texts
        .iter()
        .map(|text| ring.parse_polynomial(text).expect("the syntax holds"))
        .collect();
    let input: Vec<Terms> = polys.iter().map(|p| with_h(&terms_of(p))).collect();
    let g = ring
        .ideal(polys)
        .expect("one ring")
        .groebner_basis(sylvester::RationalOptions::new())
        .expect("the driver finishes");
    let basis: Vec<Terms> = g.iter().map(|p| with_h(&terms_of(p))).collect();

    let wide = sylvester::PolynomialRing::rationals(["x", "y", "h"]).expect("names");
    let homogenized: Vec<_> = ["x^2 + y*h - h^2", "x*y - 2*h^2"]
        .iter()
        .map(|text| wide.parse_polynomial(text).expect("the syntax holds"))
        .collect();
    let h = wide
        .ideal(homogenized)
        .expect("one ring")
        .groebner_basis(sylvester::RationalOptions::new())
        .expect("the driver finishes");
    let auxiliary: Vec<Terms> = h.iter().map(terms_of).collect();
    Spec::affine(2, input, basis, auxiliary)
}

#[test]
fn accepts_an_affine_system() {
    let verified = accepted(&affine_example().bytes());
    assert!(verified.is_affine());
    assert_eq!(verified.nvars(), 2);
    assert_eq!(verified.input().len(), 2);
    assert_eq!(verified.input()[0].terms()[0].mono().exps().len(), 2);
    assert_eq!(verified.basis()[0].lm().expect("nonzero").exps().len(), 2);
}

/// F = x^2, x^2 + x over Q[x] with h as the second variable.
fn dehomogenized_not_reduced() -> Spec {
    let x2 = vec![t(1, 1, &[2, 0])];
    let x2_x = vec![t(1, 1, &[2, 0]), t(1, 1, &[1, 0])];
    let g = vec![vec![t(1, 1, &[1, 0])]];
    let xh = vec![t(1, 1, &[1, 1])];
    Spec::affine(1, vec![x2.clone(), x2_x], g, vec![x2, xh])
}

#[test]
fn accepts_when_the_dehomogenized_auxiliary_basis_is_not_reduced() {
    // H = x^2, x*h dehomogenizes to x^2, x, which is not reduced. G = x.
    accepted(&dehomogenized_not_reduced().bytes());
}

#[test]
fn rejects_a_basis_that_fails_membership_in_the_dehomogenized_auxiliary_basis() {
    let mut spec = dehomogenized_not_reduced();
    spec.basis = vec![vec![t(1, 1, &[1, 0]), t(1, 1, &[0, 0])]];
    assert_eq!(
        rejected(&spec.bytes()),
        VerifyError::BasisMembership { basis: 0 }
    );
}

#[test]
fn rejects_a_basis_that_fails_coverage() {
    // G = x^2 lies in the ideal, but the leading monomial x of the second
    // dehomogenized auxiliary element is not a multiple of x^2.
    let mut spec = dehomogenized_not_reduced();
    spec.basis = vec![vec![t(1, 1, &[2, 0])]];
    assert_eq!(
        rejected(&spec.bytes()),
        VerifyError::Coverage { auxiliary: 1 }
    );
}

#[test]
fn rejects_an_exponent_of_h_in_the_input_or_the_basis() {
    let mut spec = dehomogenized_not_reduced();
    spec.input[1] = vec![t(1, 1, &[2, 0]), t(1, 1, &[1, 1])];
    let prime = prime_section(2, &dehomogenized_not_reduced().prime_input());
    assert_eq!(
        rejected(&spec.parts_with(prime).bytes()),
        VerifyError::HomogenizingExponent {
            at: Location::Input(1)
        }
    );
    let mut spec = dehomogenized_not_reduced();
    spec.basis = vec![vec![t(1, 1, &[1, 1])]];
    assert_eq!(
        rejected(&spec.bytes()),
        VerifyError::HomogenizingExponent {
            at: Location::Basis(0)
        }
    );
}

#[test]
fn rejects_an_input_of_total_degree_above_65535() {
    let big = vec![t(1, 1, &[65535, 1, 0])];
    let spec = Spec::affine(2, vec![big.clone()], vec![big.clone()], vec![big]);
    assert_eq!(
        rejected(&spec.parts_with(Vec::new()).bytes()),
        VerifyError::DegreeTooLarge { input: 0 }
    );
}

#[test]
fn an_affine_certificate_holds_at_most_255_variables() {
    let mut parts = tiny().parts();
    parts.kind = 1;
    parts.nvars = 256;
    assert_eq!(
        rejected(&parts.bytes()),
        VerifyError::Nvars {
            found: 256,
            max: 255
        }
    );
}

fn tiny() -> Spec {
    Spec::new(
        2,
        vec![vec![t(1, 1, &[1, 0])]],
        vec![vec![t(1, 1, &[1, 0])]],
    )
}

/// The assembled bytes of the tiny certificate with some sections replaced.
fn tiny_with(change: impl FnOnce(&mut Parts)) -> Vec<u8> {
    let mut parts = tiny().parts();
    change(&mut parts);
    parts.bytes()
}

fn malformed(error: VerifyError) -> BinaryFault {
    match error {
        VerifyError::MalformedBinary { reason, .. } => reason,
        other => panic!("expected a malformed encoding, found {other:?}"),
    }
}

#[test]
fn rejects_a_wrong_magic_and_a_wrong_version() {
    let mut bytes = tiny().bytes();
    bytes[2] = b'X';
    assert_eq!(malformed(rejected(&bytes)), BinaryFault::RationalMagic);
    let mut bytes = tiny().bytes();
    bytes[6] = 4;
    assert_eq!(
        malformed(rejected(&bytes)),
        BinaryFault::RationalVersion {
            format: 4,
            revision: 0
        }
    );
    let mut bytes = tiny().bytes();
    bytes[7] = 1;
    assert_eq!(
        malformed(rejected(&bytes)),
        BinaryFault::RationalVersion {
            format: 3,
            revision: 1
        }
    );
    // The v2 magic is not the v3 magic.
    let mut bytes = tiny().bytes();
    bytes[4] = b'G';
    bytes[6] = 2;
    assert_eq!(malformed(rejected(&bytes)), BinaryFault::RationalMagic);
}

#[test]
fn rejects_a_wrong_schema_and_a_wrong_order() {
    let mut bytes = tiny().bytes();
    bytes[8 + 1 + 14] = b'2';
    assert!(matches!(
        rejected(&bytes),
        VerifyError::Contract { what: "schema", .. }
    ));
    let mut bytes = tiny().bytes();
    bytes[8 + 16 + 1] = b'X';
    assert!(matches!(
        rejected(&bytes),
        VerifyError::Contract { what: "order", .. }
    ));
}

#[test]
fn rejects_an_unknown_kind_and_a_nonempty_auxiliary_section() {
    let mut parts = tiny().parts();
    parts.kind = 2;
    assert_eq!(rejected(&parts.bytes()), VerifyError::Kind { found: 2 });
    let mut parts = tiny().parts();
    parts.auxiliary = vec![0];
    assert_eq!(
        malformed(rejected(&parts.bytes())),
        BinaryFault::AuxiliaryLength
    );
}

#[test]
fn rejects_more_than_256_variables() {
    let mut parts = tiny().parts();
    parts.nvars = 257;
    assert_eq!(
        rejected(&parts.bytes()),
        VerifyError::Nvars {
            found: 257,
            max: 256
        }
    );
}

#[test]
fn rejects_trailing_bytes_and_a_lying_section_length() {
    let mut bytes = tiny().bytes();
    bytes.push(0);
    assert_eq!(malformed(rejected(&bytes)), BinaryFault::SectionLengths);
    let mut bytes = tiny().bytes();
    bytes.pop();
    assert_eq!(malformed(rejected(&bytes)), BinaryFault::SectionLengths);
}

#[test]
fn rejects_a_section_that_leaves_bytes_unread() {
    let bytes = tiny_with(|parts| parts.input.push(0));
    assert_eq!(malformed(rejected(&bytes)), BinaryFault::SectionNotConsumed);
    let bytes = tiny_with(|parts| parts.basis.push(0));
    assert_eq!(malformed(rejected(&bytes)), BinaryFault::SectionNotConsumed);
    let bytes = tiny_with(|parts| parts.pool.push(0));
    assert_eq!(malformed(rejected(&bytes)), BinaryFault::SectionNotConsumed);
}

#[test]
fn rejects_a_varint_that_is_not_canonical() {
    let bytes = tiny_with(|parts| {
        // The input count 1 as 0x81 0x00.
        parts.input.splice(0..1, [0x81, 0x00]);
    });
    assert_eq!(malformed(rejected(&bytes)), BinaryFault::NonMinimalVarint);
    let bytes = tiny_with(|parts| {
        parts.input.splice(
            0..1,
            [
                0x81, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x00,
            ],
        );
    });
    assert_eq!(malformed(rejected(&bytes)), BinaryFault::VarintTooLong);
    let bytes = tiny_with(|parts| {
        parts.input.splice(
            0..1,
            [0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0x02],
        );
    });
    assert_eq!(malformed(rejected(&bytes)), BinaryFault::VarintOverflow);
}

#[test]
fn rejects_a_varint_that_crosses_a_section_boundary() {
    let bytes = tiny_with(|parts| parts.input = vec![0x81]);
    assert_eq!(malformed(rejected(&bytes)), BinaryFault::Truncated);
}

/// A pool section from sparse supports.
fn pool_of(monos: &[&[(u64, u64)]]) -> Vec<u8> {
    let mut out = Vec::new();
    varint(&mut out, monos.len() as u64);
    for mono in monos {
        varint(&mut out, mono.len() as u64);
        for &(variable, exponent) in *mono {
            varint(&mut out, variable);
            varint(&mut out, exponent);
        }
    }
    out
}

/// A section of one polynomial per entry: a term count, then terms of one
/// coefficient and one pool index each.
fn section(polys: &[&[(Vec<u8>, u64)]]) -> Vec<u8> {
    let mut out = Vec::new();
    varint(&mut out, polys.len() as u64);
    for poly in polys {
        varint(&mut out, poly.len() as u64);
        for (coeff, index) in *poly {
            out.extend_from_slice(coeff);
            varint(&mut out, *index);
        }
    }
    out
}

fn one() -> Vec<u8> {
    raw_coefficient(0, &[1], &[1])
}

fn pool_fault(error: VerifyError) -> (usize, PoolFault) {
    match error {
        VerifyError::Pool { index, fault } => (index, fault),
        other => panic!("expected a pool fault, found {other:?}"),
    }
}

#[test]
fn rejects_each_pool_rule() {
    // Entries 0 and 1 are x and y. Both are referenced by the input.
    let referenced = section(&[&[(one(), 1), (one(), 0)]]);
    let with_pool = |pool: Vec<u8>| {
        tiny_with(|parts| {
            parts.pool = pool;
            parts.input = referenced.clone();
            parts.basis = section(&[]);
        })
    };
    let x: &[(u64, u64)] = &[(0, 1)];
    let y: &[(u64, u64)] = &[(1, 1)];
    // y < x in grevlex, so the ascending pool is [y, x].
    accepted_decode(&with_pool(pool_of(&[y, x])));
    assert_eq!(
        pool_fault(rejected(&with_pool(pool_of(&[x, y])))),
        (1, PoolFault::NotAscending)
    );
    assert_eq!(
        pool_fault(rejected(&with_pool(pool_of(&[x, x])))),
        (1, PoolFault::NotAscending)
    );
    assert_eq!(
        pool_fault(rejected(&with_pool(pool_of(&[&[(0, 0)], x])))),
        (0, PoolFault::ExponentZero)
    );
    assert_eq!(
        pool_fault(rejected(&with_pool(pool_of(&[&[(0, 65536)], x])))),
        (0, PoolFault::ExponentTooLarge { exponent: 65536 })
    );
    assert_eq!(
        pool_fault(rejected(&with_pool(pool_of(&[&[(2, 1)], x])))),
        (0, PoolFault::VariableOutOfRange { variable: 2 })
    );
    assert_eq!(
        pool_fault(rejected(&with_pool(pool_of(&[&[(1, 1), (0, 1)], x])))),
        (0, PoolFault::VariableNotIncreasing)
    );
    assert_eq!(
        pool_fault(rejected(&with_pool(pool_of(&[
            &[(0, 1), (1, 1), (1, 2)],
            x
        ])))),
        (0, PoolFault::SupportTooLarge { found: 3, max: 2 })
    );
}

/// Assert that the decode accepts the bytes. The prime section is the one of
/// the tiny certificate, so the later steps reject. Any error after the
/// decode proves the decode passed.
fn accepted_decode(bytes: &[u8]) {
    match verify_rational(bytes) {
        Ok(_) => {}
        Err(VerifyError::MalformedBinary { .. } | VerifyError::Pool { .. }) => {
            panic!("the decode rejected the bytes")
        }
        Err(_) => {}
    }
}

#[test]
fn rejects_an_unreferenced_pool_entry() {
    let bytes = tiny_with(|parts| {
        parts.pool = pool_of(&[&[(1, 1)], &[(0, 1)]]);
        parts.input = section(&[&[(one(), 1)]]);
        parts.basis = section(&[&[(one(), 1)]]);
    });
    assert_eq!(pool_fault(rejected(&bytes)), (0, PoolFault::Unreferenced));
}

fn polynomial_fault(error: VerifyError) -> PolyFault {
    match error {
        VerifyError::Polynomial { fault, .. } => fault,
        other => panic!("expected a polynomial fault, found {other:?}"),
    }
}

#[test]
fn rejects_term_indices_that_do_not_strictly_descend() {
    let bytes = tiny_with(|parts| {
        parts.pool = pool_of(&[&[(1, 1)], &[(0, 1)]]);
        parts.input = section(&[&[(one(), 0), (one(), 1)]]);
        parts.basis = section(&[&[(one(), 1)]]);
    });
    assert_eq!(
        polynomial_fault(rejected(&bytes)),
        PolyFault::NotDescending { term: 1 }
    );
    let bytes = tiny_with(|parts| {
        parts.pool = pool_of(&[&[(1, 1)], &[(0, 1)]]);
        parts.input = section(&[&[(one(), 1), (one(), 1)]]);
        parts.basis = section(&[&[(one(), 0)]]);
    });
    assert_eq!(
        polynomial_fault(rejected(&bytes)),
        PolyFault::NotDescending { term: 1 }
    );
}

#[test]
fn rejects_a_pool_index_out_of_range() {
    let bytes = tiny_with(|parts| parts.input = section(&[&[(one(), 7)]]));
    assert_eq!(
        rejected(&bytes),
        VerifyError::IndexOutOfRange {
            what: "pool index",
            index: 7,
            bound: 1
        }
    );
}

/// The coefficient fault of an input term with this raw coefficient.
fn coefficient_fault(raw: Vec<u8>) -> VerifyError {
    let bytes = tiny_with(|parts| parts.input = section(&[&[(raw, 0)]]));
    rejected(&bytes)
}

fn coefficient_error(fault: CoefficientFault) -> VerifyError {
    VerifyError::Coefficient {
        at: Location::Input(0),
        term: 0,
        fault,
    }
}

#[test]
fn rejects_each_coefficient_rule() {
    use CoefficientFault::{HighZeroByte, LengthZero, NotLowestTerms, Sign, Zero};
    use CoefficientPart::{Denominator, Numerator};
    let cases = [
        (raw_coefficient(2, &[1], &[1]), Sign { found: 2 }),
        (
            raw_coefficient(0, &[], &[1]),
            LengthZero { part: Numerator },
        ),
        (
            raw_coefficient(0, &[1], &[]),
            LengthZero { part: Denominator },
        ),
        (
            raw_coefficient(0, &[1, 0], &[1]),
            HighZeroByte { part: Numerator },
        ),
        (
            raw_coefficient(0, &[1], &[3, 0]),
            HighZeroByte { part: Denominator },
        ),
        (raw_coefficient(0, &[0], &[1]), Zero { part: Numerator }),
        (raw_coefficient(1, &[0], &[1]), Zero { part: Numerator }),
        (raw_coefficient(0, &[1], &[0]), Zero { part: Denominator }),
        (raw_coefficient(0, &[2], &[4]), NotLowestTerms),
        (raw_coefficient(1, &[6], &[9]), NotLowestTerms),
    ];
    for (raw, fault) in cases {
        assert_eq!(coefficient_fault(raw), coefficient_error(fault));
    }
}

#[test]
fn a_magnitude_longer_than_its_section_is_truncation() {
    let mut raw = vec![0, 5, 1];
    raw.extend([1, 1]);
    assert_eq!(malformed(coefficient_fault(raw)), BinaryFault::Truncated);
}

#[test]
fn a_coefficient_past_the_cap_is_exhaustion() {
    // The declared length is checked before any byte is read, so the
    // section does not need to hold the bytes.
    let mut raw = vec![0];
    varint(&mut raw, 1 << 30);
    let error = coefficient_fault(raw);
    assert!(error.is_exhaustion());
    assert_eq!(
        error,
        VerifyError::CapExceeded {
            cap: Cap::CoefficientBytes,
            limit: 1 << 20
        }
    );
    let limits = Limits {
        max_coefficient_bytes: 1,
        ..Limits::default()
    };
    let bytes = tiny_with(|parts| {
        parts.input = section(&[&[(raw_coefficient(0, &[0, 1], &[1]), 0)]]);
    });
    assert_eq!(
        verify_rational_with_limits(&bytes, &limits),
        Err(VerifyError::CapExceeded {
            cap: Cap::CoefficientBytes,
            limit: 1
        })
    );
}

#[test]
fn an_arithmetic_result_past_the_cap_is_exhaustion() {
    // Every coefficient has one byte, so the decode passes. The product
    // bound of the clearing is two bytes.
    let limits = Limits {
        max_coefficient_bytes: 1,
        ..Limits::default()
    };
    let error = verify_rational_with_limits(&twisted_cubic().bytes(), &limits)
        .expect_err("the clearing needs two bytes");
    assert_eq!(
        error,
        VerifyError::CapExceeded {
            cap: Cap::CoefficientBytes,
            limit: 1
        }
    );
}

#[test]
fn a_deadline_in_the_past_is_exhaustion() {
    let limits = Limits {
        deadline: Some(Instant::now() - Duration::from_secs(1)),
        ..Limits::default()
    };
    let bytes = twisted_cubic().bytes();
    assert_eq!(
        verify_rational_with_limits(&bytes, &limits),
        Err(VerifyError::DeadlineExceeded)
    );
    // A passed deadline outranks a finding in the bytes.
    let mut broken = bytes.clone();
    broken[2] = b'X';
    assert_eq!(
        verify_rational_with_limits(&broken, &limits),
        Err(VerifyError::DeadlineExceeded)
    );
}

#[test]
fn cap_exhaustion_is_not_a_verdict() {
    let bytes = twisted_cubic().bytes();
    let limits = Limits {
        max_bytes: 16,
        ..Limits::default()
    };
    let error = verify_rational_with_limits(&bytes, &limits).expect_err("the cap holds");
    assert_eq!(
        error,
        VerifyError::CapExceeded {
            cap: Cap::Bytes,
            limit: 16
        }
    );
    let limits = Limits {
        max_work_units: 100,
        ..Limits::default()
    };
    let error = verify_rational_with_limits(&bytes, &limits).expect_err("the budget holds");
    assert!(error.is_exhaustion());
    let limits = Limits {
        max_pairs: 2,
        ..Limits::default()
    };
    assert_eq!(
        verify_rational_with_limits(&bytes, &limits),
        Err(VerifyError::CapExceeded {
            cap: Cap::Pairs,
            limit: 2
        })
    );
    let limits = Limits {
        max_total_division_steps: 1,
        ..Limits::default()
    };
    assert_eq!(
        verify_rational_with_limits(&bytes, &limits),
        Err(VerifyError::CapExceeded {
            cap: Cap::TotalDivisionSteps,
            limit: 1
        })
    );
}

#[test]
fn the_division_step_cap_counts_moves_to_the_remainder() {
    // F = [x^2 + x*y + y^2] and G = [x^3]. No term of F is divisible by
    // x^3, so the division makes 3 moves to the remainder and 0 reducer
    // steps. A zero remainder has no moves, so no accepted certificate
    // exercises this count: the nearest true variant is that the cap at 3
    // lets the division finish with the membership finding, and the cap at
    // 2 stops it first.
    let input = vec![vec![t(1, 1, &[2, 0]), t(1, 1, &[1, 1]), t(1, 1, &[0, 2])]];
    let basis = vec![vec![t(1, 1, &[3, 0])]];
    let bytes = Spec::new(2, input, basis).bytes();
    let capped = |max_division_steps| Limits {
        max_division_steps,
        ..Limits::default()
    };
    assert_eq!(
        verify_rational_with_limits(&bytes, &capped(2)),
        Err(VerifyError::CapExceeded {
            cap: Cap::DivisionSteps,
            limit: 2
        })
    );
    assert_eq!(
        verify_rational_with_limits(&bytes, &capped(3)),
        Err(VerifyError::MembershipRemainder { input: 0 })
    );
}

#[test]
fn every_truncation_is_a_typed_rejection() {
    let bytes = twisted_cubic().bytes();
    for cut in 0..bytes.len() {
        let result = verify_rational(&bytes[..cut]);
        assert!(result.is_err(), "the prefix of {cut} bytes is accepted");
    }
}

/// A small deterministic generator for the mutation sweep.
struct Xorshift(u64);

impl Xorshift {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }

    fn below(&mut self, bound: usize) -> usize {
        (self.next() % bound as u64) as usize
    }
}

/// Mutate a valid certificate at random and check that no change before the
/// prime section is accepted, and that an accepted change keeps the claim.
fn mutation_sweep(parts: &Parts, seed: u64, rounds: usize) {
    let bytes = parts.bytes();
    let prime_start = bytes.len() - parts.prime.len();
    let original = accepted(&bytes);
    let limits = Limits {
        max_work_units: 200_000_000,
        ..Limits::default()
    };
    let mut rng = Xorshift(seed);
    let mut same = 0usize;
    for _ in 0..rounds {
        let mut mutated = bytes.clone();
        match rng.below(5) {
            0 => {
                let at = rng.below(mutated.len());
                mutated[at] = rng.next() as u8;
            }
            1 => {
                let at = rng.below(mutated.len());
                mutated[at] ^= 1 << rng.below(8);
            }
            2 => {
                let at = rng.below(mutated.len());
                mutated.remove(at);
            }
            3 => {
                let at = rng.below(mutated.len() + 1);
                mutated.insert(at, rng.next() as u8);
            }
            _ => {
                let (a, b) = (rng.below(mutated.len()), rng.below(mutated.len()));
                mutated.swap(a, b);
            }
        }
        if mutated == bytes {
            continue;
        }
        let first_change = bytes.iter().zip(&mutated).position(|(a, b)| a != b);
        let before_prime = first_change.is_some_and(|at| at < prime_start);
        if let Ok(verified) = verify_rational_with_limits(&mutated, &limits) {
            assert!(
                !before_prime,
                "a change before the prime section was accepted"
            );
            assert_eq!(verified, original, "a mutation changed the accepted claim");
            same += 1;
        }
    }
    // A changed prime section can still prove the same claim with other
    // witnesses, so only the claim is compared there.
    assert!(
        same < rounds / 40,
        "{same} changed byte strings were accepted"
    );
}

#[test]
fn a_mutation_sweep_never_accepts_a_different_claim() {
    mutation_sweep(&twisted_cubic().parts(), 0x9e37_79b9_7f4a_7c15, 4000);
}

#[test]
fn an_affine_mutation_sweep_never_accepts_a_different_claim() {
    mutation_sweep(&affine_example().parts(), 0x2545_f491_4f6c_dd1d, 2000);
}

fn terms_of(poly: &sylvester::Polynomial<sylvester::Rationals>) -> Terms {
    poly.terms()
        .map(|(coeff, exps)| {
            let text = coeff.to_string();
            let (num, den) = match text.split_once('/') {
                Some((n, d)) => (n.parse::<i64>(), d.parse::<u64>()),
                None => (text.parse::<i64>(), Ok(1)),
            };
            (
                num.expect("a small numerator"),
                den.expect("a small denominator"),
                exps.iter().map(|&e| u32::from(e)).collect(),
            )
        })
        .collect()
}

/// The engine's own rational basis of a homogeneous system verifies.
#[test]
fn accepts_the_bases_the_rational_driver_computes() {
    let systems: [(&[&str], &[&str]); 3] = [
        (
            &["a", "b", "c", "d"],
            &["a*c - b^2", "a*d - b*c", "b*d - c^2"],
        ),
        (
            &["x", "y", "z"],
            &["x^2 - 1/2*y*z", "y^2 + 3/4*x*z", "z^2 - 5/7*x*y"],
        ),
        (
            &["x", "y", "z"],
            &[
                "x*y - 2/3*z^2",
                "3/2*x^3 - y^2*z + 1/5*z^3",
                "6*x*z - 4*y*z",
            ],
        ),
    ];
    for (names, texts) in systems {
        let ring = sylvester::PolynomialRing::rationals(names.iter().copied())
            .expect("the names are variable names");
        let polys: Vec<_> = texts
            .iter()
            .map(|text| ring.parse_polynomial(text).expect("the syntax holds"))
            .collect();
        let input: Vec<Terms> = polys.iter().map(terms_of).collect();
        let ideal = ring.ideal(polys).expect("one ring");
        let basis = ideal
            .groebner_basis(sylvester::RationalOptions::new())
            .expect("the driver finishes");
        let basis: Vec<Terms> = basis.iter().map(terms_of).collect();
        let spec = Spec::new(names.len(), input, basis);
        accepted(&spec.bytes());
    }
}

fn x_h() -> Terms {
    vec![t(1, 1, &[1, 0])]
}

fn affine_prime(spec: &Spec) -> Vec<u8> {
    prime_section(spec.nvars + 1, &spec.prime_input())
}

#[test]
fn accepts_the_affine_unit_ideal() {
    // n = 1, F = [x, 1], G = H = [1].
    let one = vec![t(1, 1, &[0, 0])];
    let spec = Spec::affine(1, vec![x_h(), one.clone()], vec![one.clone()], vec![one]);
    let verified = accepted(&spec.bytes());
    assert!(verified.is_affine());
    assert_eq!(verified.basis().len(), 1);
}

#[test]
fn accepts_an_affine_empty_basis_for_a_zero_input() {
    let spec = Spec::affine(1, vec![Vec::new()], Vec::new(), Vec::new());
    let verified = accepted(&spec.bytes());
    assert!(verified.basis().is_empty());
    assert!(verified.input()[0].is_zero());
}

#[test]
fn accepts_affine_zero_and_duplicate_inputs() {
    let spec = Spec::affine(1, vec![x_h(), Vec::new(), x_h()], vec![x_h()], vec![x_h()]);
    let verified = accepted(&spec.bytes());
    assert_eq!(verified.input().len(), 3);
    assert!(verified.input()[1].is_zero());
    assert_eq!(verified.input()[0], verified.input()[2]);
}

#[test]
fn rejects_an_affine_binding_failure() {
    let spec = Spec::affine(1, vec![x_h()], vec![x_h()], vec![x_h()]);
    let other = Spec::affine(1, vec![vec![t(1, 1, &[2, 0])]], Vec::new(), Vec::new());
    let bytes = spec.parts_with(affine_prime(&other)).bytes();
    assert_eq!(
        rejected(&bytes),
        VerifyError::Binding {
            fault: BindingFault::InputImage { index: 0 }
        }
    );
}

#[test]
fn rejects_an_affine_certificate_with_a_v1_prime_section() {
    let spec = affine_example();
    let prime = v1_prime_section(3, &spec.prime_input());
    assert_eq!(prime[0], b'{');
    assert_eq!(rejected(&spec.parts_with(prime).bytes()), v1_rejection());
}

#[test]
fn an_affine_divisibility_failure_names_the_auxiliary_element() {
    // F = [x], H = [h] has a leading monomial no prime-field leading
    // monomial divides. The error indexes H, not G.
    let mut spec = Spec::affine(1, vec![x_h()], vec![x_h()], vec![vec![t(1, 1, &[0, 1])]]);
    let prime = affine_prime(&spec);
    assert_eq!(
        rejected(&spec.parts_with(prime.clone()).bytes()),
        VerifyError::AuxiliaryDivisibility { auxiliary: 0 }
    );
    spec.auxiliary = vec![x_h()];
    accepted(&spec.parts_with(prime).bytes());
}

#[test]
fn an_affine_pair_failure_names_the_auxiliary_pair() {
    // F = [x^2, x*y + y^2] is homogeneous, and H = F is not a basis: the
    // S-polynomial of the pair leaves y^3.
    let f = vec![
        vec![t(1, 1, &[2, 0, 0])],
        vec![t(1, 1, &[1, 1, 0]), t(1, 1, &[0, 2, 0])],
    ];
    let spec = Spec::affine(2, f.clone(), f.clone(), f);
    assert_eq!(
        rejected(&spec.bytes()),
        VerifyError::AuxiliarySpairRemainder { i: 0, j: 1 }
    );
}

#[test]
fn an_affine_membership_failure_names_the_auxiliary_basis() {
    // F = [x^2, x*y + y^2, y^3] and H = [x^2, x*y + y^2]: y^3 has a nonzero
    // remainder by H. The kind 0 variant stays for the basis of kind 0.
    let x2 = vec![t(1, 1, &[2, 0, 0])];
    let xy_y2 = vec![t(1, 1, &[1, 1, 0]), t(1, 1, &[0, 2, 0])];
    let y3 = vec![t(1, 1, &[0, 3, 0])];
    let h = vec![x2.clone(), xy_y2.clone()];
    let spec = Spec::affine(2, vec![x2, xy_y2, y3], h.clone(), h);
    let error = rejected(&spec.bytes());
    assert_eq!(
        error,
        VerifyError::AuxiliaryMembershipRemainder { input: 2 }
    );
    assert_eq!(
        error.to_string(),
        "input polynomial 2, homogenized, has a nonzero remainder by the auxiliary basis"
    );
}

#[test]
fn accepts_zero_variables_in_both_kinds() {
    let one = vec![t(1, 1, &[])];
    let spec = Spec::new(0, vec![one.clone()], vec![one]);
    assert_eq!(accepted(&spec.bytes()).nvars(), 0);
    let zero = Spec::new(0, vec![Vec::new()], Vec::new());
    accepted(&zero.bytes());

    let one_h = vec![t(1, 1, &[0])];
    let spec = Spec::affine(0, vec![one_h.clone()], vec![one_h.clone()], vec![one_h]);
    let verified = accepted(&spec.bytes());
    assert!(verified.is_affine());
    assert_eq!(verified.nvars(), 0);
    let zero = Spec::affine(0, vec![Vec::new()], Vec::new(), Vec::new());
    accepted(&zero.bytes());
}

#[test]
fn a_prime_dividing_a_leading_coefficient_is_accepted() {
    // F = [p*x + y, x] has the image [y, x] modulo p, and G = [x, y].
    let p = i64::try_from(P).expect("small");
    let f0 = vec![t(p, 1, &[1, 0]), t(1, 1, &[0, 1])];
    let g = vec![vec![t(1, 1, &[1, 0])], vec![t(1, 1, &[0, 1])]];
    let spec = Spec::new(2, vec![f0, vec![t(1, 1, &[1, 0])]], g);
    accepted(&spec.bytes());
}

#[test]
fn a_prime_dividing_a_leading_coefficient_can_fail_divisibility() {
    // F = [p*x + y, y] generates (x, y) over Q, so G = [x, y] is true. The
    // images modulo p are [y, y], and x is no multiple of y. The prime
    // fails, and the rejection says nothing about G.
    let p = i64::try_from(P).expect("small");
    let f0 = vec![t(p, 1, &[1, 0]), t(1, 1, &[0, 1])];
    let g = vec![vec![t(1, 1, &[1, 0])], vec![t(1, 1, &[0, 1])]];
    let spec = Spec::new(2, vec![f0, vec![t(1, 1, &[0, 1])]], g);
    assert_eq!(
        rejected(&spec.bytes()),
        VerifyError::Divisibility { basis: 0 }
    );
}

#[test]
fn rejects_a_v1_prime_section_with_a_zero_generator() {
    let spec = Spec::new(2, vec![x_h(), Vec::new()], vec![x_h()]);
    let prime = v1_prime_section(2, &spec.input);
    assert_eq!(prime[0], b'{');
    assert_eq!(rejected(&spec.parts_with(prime).bytes()), v1_rejection());
}

#[test]
fn a_strict_chain_hides_the_first_pair_and_the_error_names_a_later_pair() {
    // The leading monomials are x^2*y, y*z^2, and x*z. The element x*z
    // strictly chains the pair (0, 1). Without g2, the pair (0, 1) is the
    // first failure. With g2 the verifier skips it by the criterion and
    // reports (0, 2). A verifier without the chain criterion reports
    // (0, 1) for both.
    let g0 = vec![t(1, 1, &[2, 1, 0]), t(1, 1, &[0, 3, 0])];
    let g1 = vec![t(1, 1, &[0, 1, 2]), t(1, 1, &[0, 0, 3])];
    let g2 = vec![t(1, 1, &[1, 0, 1]), t(1, 1, &[0, 1, 1])];
    let pair = vec![g0.clone(), g1.clone()];
    assert_eq!(
        rejected(&Spec::new(3, pair.clone(), pair).bytes()),
        VerifyError::SpairRemainder { i: 0, j: 1 }
    );
    let all = vec![g0, g1, g2];
    assert_eq!(
        rejected(&Spec::new(3, all.clone(), all).bytes()),
        VerifyError::SpairRemainder { i: 0, j: 2 }
    );
}

#[test]
fn the_error_order_of_section_6_holds_for_a_certificate_with_several_defects() {
    let p = |polys: &[Terms]| prime_section(2, polys);
    let x = vec![t(1, 1, &[1, 0])];
    let y = vec![t(1, 1, &[0, 1])];
    let x2 = vec![t(1, 1, &[2, 0])];
    let nonmonic = vec![t(2, 1, &[1, 0])];
    let inhomogeneous = vec![t(1, 1, &[1, 0]), t(1, 1, &[0, 0])];

    // Shape (step 2) outranks homogeneity, binding, divisibility, and
    // membership.
    let spec = Spec::new(2, vec![inhomogeneous.clone()], vec![nonmonic]);
    let bytes = spec.parts_with(p(std::slice::from_ref(&y))).bytes();
    assert_eq!(
        rejected(&bytes),
        VerifyError::Basis {
            index: 0,
            fault: BasisFault::LeadNotOne
        }
    );
    // Homogeneity (step 3) outranks binding.
    let spec = Spec::new(2, vec![inhomogeneous], vec![y.clone()]);
    let bytes = spec.parts_with(p(std::slice::from_ref(&y))).bytes();
    assert_eq!(
        rejected(&bytes),
        VerifyError::NotHomogeneous {
            at: Location::Input(0)
        }
    );
    // Binding (step 4) outranks divisibility and membership.
    let spec = Spec::new(2, vec![x.clone()], vec![y.clone()]);
    let bytes = spec.parts_with(p(std::slice::from_ref(&x2))).bytes();
    assert_eq!(
        rejected(&bytes),
        VerifyError::Binding {
            fault: BindingFault::InputImage { index: 0 }
        }
    );
    // Divisibility (step 5) outranks membership.
    assert_eq!(
        rejected(&spec.bytes()),
        VerifyError::Divisibility { basis: 0 }
    );
    // Membership (step 6) outranks the pairs.
    let xy_y2 = vec![t(1, 1, &[1, 1]), t(1, 1, &[0, 2])];
    let y3 = vec![t(1, 1, &[0, 3])];
    let basis = vec![x2.clone(), xy_y2.clone()];
    let mut spec = Spec::new(2, vec![x2, xy_y2, y3], basis);
    assert_eq!(
        rejected(&spec.bytes()),
        VerifyError::MembershipRemainder { input: 2 }
    );
    spec.input.pop();
    assert_eq!(
        rejected(&spec.bytes()),
        VerifyError::SpairRemainder { i: 0, j: 1 }
    );
}
