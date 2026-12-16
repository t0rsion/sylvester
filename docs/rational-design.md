# Rational coefficients, CLI, and Python design

## Implementation notes

The [architecture guide](architecture.md) traces ownership, retries, and
trust boundaries across the library, verifiers, CLI, and Python bindings.

**Coefficient domains.** `PolynomialRing<D>`, `Polynomial<D>`, `Ideal<D>`,
and `GroebnerBasis<D>` default to `D = PrimeField`. The crate seals both
`Domain` and `DomainOps`. The parser accepts fractions in both domains and
uses `BigInt` before conversion. A zero denominator produces
`ParseError::ZeroDenominator` with its position in the input.

**Limits.** The public `Budget` carries a timeout, a memory limit, and
a cancellation token. Nested calls share an absolute deadline through
the private `ComputeLimits`. Both cancellation and deadline exhaustion
surface as `ComputeError::Timeout` during basis computation.

**Normal form and the checked basis.**
`GroebnerBasis::normal_form` and `GroebnerBasis::contains` take a `Budget`.
Each domain has its own `GroebnerBasis::from_polynomials` constructor.
Section 5 lists the variants of `NormalFormError` and `BasisError`.
`Monomial::checked_mul`,
`Polynomial::scale_monomial_checked`, and `Polynomial::cancel_lead`
provide checked paths for exponent growth. The constructor uses the
checked S-polynomial and division paths. Engine hot loops keep unchecked
products where their degree bounds prove that the products fit. The
ordered Buchberger check skips coprime pairs and pairs covered by the
strict-chain criterion. Over `Q`, the fraction-free check can also skip
equal-lcm pairs as described in section 3.7. F4's pair manager applies the product,
M, F, and B criteria. Classic F5 applies signature and syzygy criteria.

**Multimodular engine.** The driver keeps all consumed runs in prime
order, even when their category loses the vote. It starts at most 256
prime runs at once. Each prime uses one engine thread.
`ComputeReport::modular_concurrency` reports the largest number of
concurrent prime runs the driver started.

**Hilbert series.** Section 6.1 gives the API. The series coefficients
give the first differences of the affine Hilbert function. The worklist
in section 6.2 computes the numerator, Krull dimension, and multiplicity
together. The tests compare these values with Singular and with
inclusion-exclusion on small monomial ideals.

**CLI.** The commands are `gb` (alias `basis`), `certify`, `normal-form`
(alias `nf`), `member`, `hilbert`, `dim`, `quotient`, `verify`, and `lean`.
The first two can write a [computation record](result-format.md).
The five queries support [JSON reports](https://github.com/t0rsion/sylvester/blob/main/crates/sylvester-cli/README.md#json-query-reports).
The `lean` command turns a saved record into [Lean source](lean-receipts.md).

`--certificate` implies `--certified`. Over `Q` certification uses the
[version 3 verifier](certificate-v3.md). `--report` writes counters to
standard error and conflicts with `--certified`. Queries on a fresh
rational lift report what the lift established. Queries on a supplied
basis ignore saved provenance. With `--check-equality` they compare
the basis with the original generators in the record. With
`--verify-certificate` they verify the attachment and match both lists.

**Python.** The binding uses pyo3 `=0.23.5` and `abi3-py310`. It depends
directly on `num-bigint` and `num-rational` to convert exact fractions.
Section 9 describes Python exceptions and the difference between sequence
membership and ideal membership.

**Benchmark harness.** Rational comparison inputs use names such as
`cyclic-4-q.sylq`. The `GBBENCH_INSTANCES` filter takes the instance
name without the extension. msolve clears denominators and divides out
integer content. The comparison uses `monic_q` in `canon.py` to make
each polynomial monic before comparing bases.

The [F4 engine](f4-design.md) runs over a prime field. Over `Q`, the
multimodular driver uses prime-field bases to propose a candidate. Its
stopping rules establish at most containment of the input ideal. An exact
library check or an accepted [v3 certificate](certificate-v3.md) can
establish equality. Neither verifies the driver's decisions.

## 1. Goals, scope, and the gate

### 1.1 What the design adds

1. A coefficient parameter. `PolynomialRing<D>` carries a sealed domain
   `D`, either `PrimeField` or `Rationals`, and `Polynomial<D>`,
   `Ideal<D>`, and `GroebnerBasis<D>` follow it.
2. A multimodular rational engine: clear denominators, compute modulo
   many 31-bit primes with the existing F4 engine, combine by the Chinese
   remainder theorem, and lift by rational reconstruction.
3. Normal form and ideal membership against a computed basis, in both
   domains, and a checked public constructor for a basis the caller
   brings.
4. The Hilbert series of the quotient by the leading monomial ideal, and
   the Krull dimension read off it.
5. The `sylv` CLI for computation, saved results, certificate verification,
   and Lean export.
6. The `sylvester` Python package, built with pyo3 and maturin.

### 1.2 The gate

The rational comparison checks the full canonical basis, including
coefficients. Section 11.4 lists the reference tools. The differential
suite checks small systems against an exact Buchberger oracle over
`BigRational`. A comparison at a fresh prime exercises larger systems
but leaves the rational result heuristic.

The workspace suite includes the hand-checked prime-field regressions
in `tests/known_defects.rs`, the certificate fixtures, and the CLI golden
tests. The Python suite runs against the built extension.

The [release comparison](https://github.com/t0rsion/sylvester/blob/main/benchmarks/gb-comparison/REPORT.md) records
rational timings under the same protocol as the prime-field cells.
The speed gate applies only to the prime-field cells. The
[paired timings](https://github.com/t0rsion/sylvester/blob/main/benchmarks/gb-comparison/records/2026-12-13-paired/REPORT.md)
compare two Sylvester builds. The candidate includes the layout reuse
of section 3.9 for eligible prime images.

### 1.3 Non-goals

This design covers grevlex over a prime field or `Q`. It excludes
elimination orders, FGLM, radical and saturation algorithms, general
solving, number fields, and modules. The layout cache of section 3.9
does not carry cofactor representations.

### 1.4 Reference implementations

The table names the implementations that informed the design. The
[benchmark report](https://github.com/t0rsion/sylvester/blob/main/benchmarks/gb-comparison/REPORT.md) gives the
versions used for each comparison.

| system | what the design takes |
|---|---|
| Singular `modStd` (`modstd.lib`), 4.4.1 | the prevalence vote over leading monomial sets (section 3.3), Farey rational reconstruction, and the shape of the two exact tests over `Q` (section 3.7) |
| msolve 0.10.1 | the pipeline shape: clear denominators, run many primes, CRT, and reconstruct. Its coefficient and cofactor traces are outside this design |
| Groebner.jl 0.10.3 | the shape of a confirmation step against a prime the lift did not use, in a deterministic form (section 3.7) |

For general inhomogeneous input, none of the three proves its rational
output in its default mode. Singular's `modStd` and Groebner.jl's
`certify=true` document a guarantee for homogeneous input under their own
hypotheses. Section 4 explains why a per-prime certificate cannot certify
a lift. Sylvester can certify a finished rational basis for homogeneous
and affine input under the [v3 contract](certificate-v3.md).

## 2. The coefficient parameter

### 2.1 A sealed type parameter, not a runtime tag

The coefficient parameter is a type parameter, sealed to two domains
inside the crate.

```rust
// src/ring.rs
pub trait Domain: sealed::Sealed + Clone + Debug + Eq + Hash + Send + Sync + 'static {
    type Coeff: Clone + Debug + Eq + Hash + Send + Sync;
    type Ops: DomainOps<Coeff = Self::Coeff> + Clone + Debug + Eq + Hash + Send + Sync;
    /// What a basis of this domain records about its own origin.
    type BasisMeta: Clone + Debug + Eq + Send + Sync;
}

pub struct PrimeField;   // Coeff = Felt, Ops = PrimeOps, BasisMeta = ()
pub struct Rationals;    // Coeff = BigRational, Ops = RationalOps,
                         // BasisMeta = RationalMeta
```

`DomainOps` is the one trait the shared polynomial code calls. It is held
by value in the ring, and it replaces the `p: u64` argument that every
helper in `src/poly.rs` takes today. The name says "domain operations"
and not "arithmetic", because it also carries the conversion and the
formatting the generic parser and `Display` need:

```rust
pub trait DomainOps {
    type Coeff;
    fn one(&self) -> Self::Coeff;
    fn is_one(&self, a: &Self::Coeff) -> bool;
    fn add(&self, a: &Self::Coeff, b: &Self::Coeff) -> Option<Self::Coeff>;  // None is zero
    fn sub(&self, a: &Self::Coeff, b: &Self::Coeff) -> Option<Self::Coeff>;
    fn neg(&self, a: &Self::Coeff) -> Self::Coeff;
    fn mul(&self, a: &Self::Coeff, b: &Self::Coeff) -> Self::Coeff;
    fn inv(&self, a: &Self::Coeff) -> Self::Coeff;       // a is nonzero by the invariant
    fn convert(&self, value: &Coefficient) -> Result<Option<Self::Coeff>, RingError>;
    fn write(&self, a: &Self::Coeff, f: &mut fmt::Formatter<'_>) -> fmt::Result;
    fn is_negative(&self, a: &Self::Coeff) -> bool;
    fn heap_bytes(&self, a: &Self::Coeff) -> usize;
}
```

No stored coefficient is zero, so zero is `None` rather than a value:
`add` and `sub` return `None` when the result cancels, and `convert`
returns `Ok(None)` for an input that reduces to zero, which is what the
merge loops and constructors in `src/poly.rs` already branch on. `write`
and `is_negative` are what generic `Display` needs; over `F_p`
`is_negative` is always false, so the sign path is dead there and the
prime-field output is unchanged. `PrimeOps` and `RationalOps` are public types
with private fields, because a public trait's associated types cannot be
private.

`BasisMeta` is a crate-private field of `GroebnerBasis<D>`, read through
one accessor per domain rather than a generic one:
`GroebnerBasis<PrimeField>` has none, since `()` says nothing, and
`GroebnerBasis<Rationals>::lift` returns `Option<&ModularLift>` (section
4.2).

A runtime tag on the ring, with an enum of term storages, was the first
draft. The type parameter wins on three points.

1. It removes runtime errors that have no reason to exist.
   `Ideal<PrimeField>` and `Ideal<Rationals>` each have an inherent
   `groebner_basis_certified` with its own return type, so a prime-field
   certificate over `Q` is a compile error, not a `CertifyError` variant.
   The first draft had no certified path over `Q`. The v3 contract added
   one.
   `PolynomialRing::modulus` stays `u64` on the prime-field ring
   instead of becoming `Option<u64>` for every caller.
2. The engines keep concrete types. `src/compute/classic.rs`,
   `src/cert/**`, and `src/compute/f4/**` take `Polynomial<PrimeField>`
   and go on using `Felt` and `p` directly. A runtime tag would put a
   domain match, or a debug assertion, on every one of those paths.
3. One generic kernel serves both domains for the shared work: parsing,
   `Display`, term merging, division, and interreduction. The alternative
   was two copies.

The cost lands in two places. Generic code gets a `D: Domain` bound in
every signature, and code that learns the domain at run time, which is
the CLI and the Python bindings, holds an enum over the two
instantiations and branches once per entry point (sections 8.1 and 9.2).

### 2.2 Shared and domain-specific code

| Code | Scope |
|---|---|
| `src/ring.rs`, `src/poly.rs` | Ring identity, generic terms, exponent checks, and coefficient operations. |
| `src/ring/field.rs` | Prime-field residues and `PrimeOps`. |
| `src/ring/rational.rs` | `RationalOps`, clearing denominators, removing content, and taking images modulo a prime. |
| `src/ideal.rs` | Domain-specific computation and certification methods on `Ideal<D>`. |
| `src/normal_form.rs`, `src/equality.rs` | Division, basis checks, and exact ideal equality over either domain. |
| `src/compute/classic.rs`, `src/compute/f4/` | Prime-field engines. Each modular worker runs one engine on one thread. |
| `src/compute/modular/` | The rational driver, its vote, and reconstruction. |
| `src/verify/` | Independent certificate checks. The rational verifier has its own integer arithmetic. |

Both domains use the sealed `grevlex-v1` order. A ring has at most 256
variables. A single exponent is at most 65,535.

### 2.3 Invariants

- Terms are sorted strictly ascending under grevlex, so the last term is
  the leading term. This remains unchanged in both domains.
- No stored coefficient is zero. A `Felt` is a reduced residue in
  `[1, p)`. A `BigRational` is in lowest terms with a positive
  denominator, which `num_rational::BigRational` maintains; the crate
  checks nonzero.
- Two rings are equal when they hold the same `D::Ops` value (the
  prime, or nothing) and the same variables in the same order.
  `PolynomialRing<D>` keeps content equality and gains a content `Hash`,
  which the Python bindings need (section 9.2). Two separate
  constructions of one ring stay equal and hash equally.
- `GroebnerBasis<D>` compares the ring and the ordered polynomial list.
  `D::BasisMeta` is not part of equality, so two computations of one
  basis with different prime counts stay equal. `PartialEq` is written by
  hand for that reason, and section 3.7 compares this algebraic value
  when it asks whether a lift changed.
- Memory accounting counts coefficients. `DomainOps::heap_bytes` returns 0
  for `Felt` and, for a `BigRational`, a documented estimate from the
  used bits of the numerator and the denominator rounded up to limbs.
  `num-bigint` does not expose its allocated capacity, so the number is a
  logical estimate and the docstring says so.

`Polynomial::estimated_heap_bytes` counts term storage, exponent vectors
that spill out of inline storage, and coefficient limbs. Section 3.8
describes how the rational driver charges its retained runs.

### 2.4 Construction, text, and the term API

`PolynomialRing::rationals(variables)` mirrors `prime_field`: the same
name rules, the same 256-variable cap, the same `RingError` variants for
the name checks, and no modulus check. Both are inherent methods on
distinct instantiations, so `PolynomialRing::prime_field(32003, ["x"])`
infers `D = PrimeField` with no turbofish.

One input type serves both domains, and the ring converts it:

```rust
pub enum Coefficient {
    Small(i64),
    Integer(BigInt),
    Fraction { numerator: BigInt, denominator: BigInt },
    Rational(BigRational),
}
// From<i8, i16, i32, i64, i128, isize, u8, u16, u32, u64, u128, usize,
//      BigInt, BigRational>
```

Every ordinary integer width has an impl so that
`ring.polynomial([(1, [2, 0])])` compiles: an unsuffixed literal defaults
to `i32`, and inference does not pick `i64` out of a set of candidate
`Into<Coefficient>` impls. `From<u64>` and the wider integers use
`Small` when the value fits an `i64` and `Integer` otherwise.

`Fraction` is the raw pair, unnormalized, because `From` cannot fail and
a zero denominator must not panic. There is no `From<(i64, i64)>`; a
caller writes `Coefficient::Fraction { .. }` or builds a `BigRational`
itself.

`DomainOps::convert` normalizes before it does anything else, in both
domains: a zero denominator is `RingError::ZeroDenominator`, and
otherwise the fraction is reduced by the greatest common divisor and
given a positive denominator. Only then does the prime-field arm test the
denominator. Without that order, `3/3` over `F_3` would be rejected as
noninvertible while the equal value `1` is accepted. Named tests: `3/3`,
`0/3`, and `3/6` over `F_3`.

Over `F_p` a normalized integer reduces mod `p`, and a normalized
fraction becomes `a * b^{-1} mod p` unless `p` divides `b`, which is
`RingError::CoefficientNotInvertible { denominator: BigInt }`. Over `Q`
the normalized value is kept.

The text grammar gains one production and nothing else:

```text
term        := coefficient [ "*" powers ] | powers
coefficient := integer [ "/" integer ]
```

The denominator is a positive decimal integer with no sign and no
surrounding whitespace. A zero denominator is
`ParseError::ZeroDenominator`. `Display` writes `a/b` over `Q` when
`b > 1` and `a` otherwise, and separates terms with ` + ` or ` - ` by the
sign, printing the absolute value after a ` - `. A proptest asserts that
parse and `Display` round trip in both domains, over the coefficients
`1`, `-1`, `1/2`, `-1/2`, and a bare constant.

The term accessors keep their shape, with the coefficient type following
the domain:

```rust
impl<D: Domain> Polynomial<D> {
    pub fn terms(&self) -> impl ExactSizeIterator<Item = (&D::Coeff, &[u16])>;
    pub fn leading_term(&self) -> Option<(&D::Coeff, &[u16])>;
}
```

One slice iterator, no enum, no allocation, no per-term match.
`Felt::value() -> u64` recovers the residue a caller previously read directly.

## 3. The multimodular rational engine

### 3.1 The pipeline

`src/compute/modular/mod.rs` holds the driver. One run over the input
list `F` of rational polynomials:

1. **Normalize.** Drop the zero generators. An empty list after that is
   the zero ideal, whose reduced basis is empty; return it without
   running anything. Multiply each remaining generator by the least
   common multiple of its denominators, then divide by the greatest
   common divisor of the resulting integer coefficients. Scaling one
   generator by a nonzero rational leaves the ideal alone, so the step is
   exact and needs no record.
2. **Take the next prime** in the sequence of section 3.2 and reduce
   every generator modulo it. A prime that divides the leading
   coefficient of a cleared generator is skipped before any run starts,
   and counted.
3. **Run the backend** the options name over `F_p`, on one thread,
   getting `G_p`. Section 3.5 says what happens when the run fails.
4. **Vote** on the leading monomial set and pick the prevalent category
   (section 3.3).
5. **Combine** the runs of the prevalent category by CRT over the union
   of the monomials that occur (section 3.4).
6. **Lift** each combined residue to a rational number (section 3.6). A
   coefficient that does not lift sends the loop back to step 2.
7. **Stop** when the state machine of section 3.7 says so.

The result is monic, interreduced, and sorted descending by leading
monomial, the same shape a prime-field basis has.

### 3.2 Prime selection

Primes come from one deterministic descending sequence of odd primes,
starting at `2^31 - 1` and walking down the odd numbers. The prime 2 is
not in the sequence. Each prime of the range contributes about 31 bits to
the modulus and 2 contributes one, so including it would cost a full F4
run for one bit.

The sequence is a function of its position and nothing else, so two runs
over one input use the same primes in the same order at any thread count.

The sequence is finite. Exhausting it is
`ComputeError::PrimesExhausted`, a typed limit next to `DegreeLimit` and
`TableFull`. The variant exists because silently reusing a prime, or
silently returning an unlifted basis, is worse than a report that is
rarely seen.

The 31-bit bound is the one `PolynomialRing::prime_field` accepts, so
every modular image is a ring this crate can build and every prime run
uses the F4 field kernel as it stands. A rational ring has no such
bound of its own. Larger primes would cut the number of
runs and would need a wider kernel. That trade is outside this design.

Determinism has a price. The sequence is public, so an adversary who
picks the input knows which primes the confirmation of section 3.7 will
use. A seeded random sequence with a reported seed would trade
reproducibility across seeds for a probability statement. That alternative
is outside this design.

### 3.3 Unlucky primes and the prevalence vote

Start from what is true. For all but finitely many primes, the reduction
of the rational reduced basis modulo `p` is the reduced basis of the
modular ideal, so all but finitely many primes agree on the leading
monomial set. That is the whole justification for a vote.

What is not true, and what an earlier draft of this document claimed, is
that the input's leading coefficients identify the exceptions, or that a
strict containment between two observed leading ideals convicts one of
them. Both directions of failure occur. Take
`F = { x + y, x + (p + 1) y }` in `Q[x, y]` under grevlex. Both
generators are primitive with leading coefficient 1, so no leading
coefficient test skips `p`. Over `Q` the ideal is `(x, y)` and the
leading ideal is `(x, y)`. Modulo `p` the two generators coincide, the
ideal is `(x + y)`, and the leading ideal is `(x)`, strictly smaller. The
prime is unlucky, and it hides in a cofactor denominator that the input
does not show.

So the rule is a heuristic, named as one:

1. Group the consumed runs into categories by their leading monomial
   set. Every run is retained with its prime and its basis.
2. The prevalent category is the one with the most runs. A tie is broken
   by the lexicographically smallest sorted list of leading monomials.
   The tie break makes the choice deterministic and nothing more.
3. CRT accumulates only the runs of the prevalent category, in prime
   order.

Consuming one run is four steps, in this order, so two implementations
cannot disagree about a run that changes the winner:

1. Retain the result and add one to its category's count.
2. Recompute prevalence.
3. If the prevalent category changed, drop the accumulator, rebuild it
   from the retained runs of the new category in prime order, discard the
   held candidate, and reset the confirmation counter of section 3.7.
   The run just consumed is then already folded, or not, by the rebuild.
4. Otherwise fold the run if it is in the prevalent category, and
   otherwise leave it retained and unfolded.

A category can lose prevalence and win it back. Each transition is one
rebuild from what is retained, and the counter starts again at zero. No
further rule covers that case.

Retention costs the sum of every consumed modular output, over every
category, plus one accumulator. A speculative run discarded under section
3.8 is not retained, because it was never consumed. There is no
constant-factor bound relative to the accumulator: a run of `k` primes
retains `k` modular
bases whatever the vote does with them, and the term vectors and monomial
lists around them are counted too. The ledger of section
3.8 charges all of it.

Monomials below the leading monomial take no part in the vote. A basis
coefficient divisible by `p` makes a monomial vanish in one run, which is
not evidence against that prime. Section 3.4 reads a missing monomial as
zero.

### 3.4 CRT

The accumulator holds one entry per basis element of the prevalent
category, keyed by the element's leading monomial, which the category
fixes. Each entry stores a sorted `Vec<(Monomial, BigInt)>` of residues
modulo `M`, the product of the folded primes. A monomial first seen in a
later run is merged into that row in sorted order. Existing supports keep
their allocation, while a support change reserves one merged row.

Folding a run extends `M` by one prime and updates each residue with the
standard incremental step. A monomial the run does not carry contributes
residue 0. A monomial the accumulator has not seen starts at residue 0
for the whole previous modulus, which is the correct value: the earlier
runs did say that coefficient was zero.

Runs are folded strictly in the order the prime sequence produced them,
never in completion order.

### 3.5 When a prime run fails

A prime run can stop with any `ComputeError`. The policy is fixed here,
because "unlucky prime, try another" is not a safe default for any of
them.

- `Timeout` stops the whole rational run and is returned as it is. The
  deadline is shared, so another prime would only spend what is gone.
- `MemoryLimitExceeded` under a per-run share is not global exhaustion.
  Section 3.8 says what the driver does before it reports it.
- `DegreeLimit`, `ExponentLimit`, and `TableFull` stop the whole rational
  run and are returned as they are. This is a policy, not an algebraic
  fact: these limits depend on the modular basis, on the pairs the run
  generates, and on its symbolic tables, so another prime can behave
  differently. The policy exists because the alternative is an unbounded
  retry loop that reports a structural limit as an unlucky prime, and
  because a run that reaches a structural limit says more about the
  ideal than about the prime, and nothing here measures how often the
  next prime would clear it.
  Section 13, item 5 offers a bounded retry as the alternative.

No error class is evidence about the prime. A prime is discarded only by
the vote of section 3.3, and the counts of skipped and discarded primes
are reported separately.

### 3.6 Rational reconstruction

For a residue `r` modulo `M`, find the unique reduced fraction `a / b`
with `b > 0`, `gcd(a, b) = 1`, `gcd(b, M) = 1`, `a ≡ r b (mod M)`,
`|a| <= A`, and `b <= B`, where `A = B = floor(sqrt((M - 1) / 2))`, so
`2 A B < M`. Uniqueness holds among reduced fractions inside those
bounds, and it needs `gcd(a, b) = 1` stated: without it, `0/1` and `0/2`
both satisfy the rest.

The search is the extended Euclidean algorithm on `(M, r)`, stopped at
the first remainder at or below `A`, taking the numerator from the
remainder and the denominator from the matching cofactor. The
implementation then verifies the result against every condition above,
including the reduction and the congruence, and returns "no lift" rather
than an unverified pair. `r = 0`, `b = 1`, and a negative numerator are
named cases in the tests.

`src/compute/modular/reconstruct.rs` owns this and nothing else. It is a
pure function over `num-bigint`, tested directly.

A lift that succeeds is the right answer only if `M` is large enough for
the true coefficients. Nothing inside the lift can know that. Section 3.7
is where it is addressed, and it does not settle it either.

### 3.7 Stopping: the state machine, and what it establishes

```rust
pub enum RationalStop {
    /// Stop when `extra` further primes of the prevalent category leave
    /// the lift unchanged. A heuristic. It establishes nothing about the
    /// ideal.
    Unchanged { extra: NonZeroUsize },        // the default, extra = 2
    /// Also run T1 and T2. The basis is then the reduced Gröbner basis
    /// of an ideal that contains the input ideal.
    ContainsInput { extra: NonZeroUsize },
}
```

`extra` is a `NonZeroUsize` because zero confirming primes is a stopping
rule that observes nothing, and a public field cannot be validated by a
builder.

The stopping state consists of retained runs and their category counts,
the prevalent category, the accumulator, a candidate, its confirmation
counter, and the `rejected` flag. Every step consumes the next prime of
the sequence, runs it, and applies the transition of section 3.3. The
driver cannot choose a prime by the category it will produce.

1. Consume runs until the prevalent category has at least two retained
   runs. Category counts use the ordered leading monomial list. A run in
   a losing category remains retained, but does not fold or change the
   confirmation counter. A change of prevalence rebuilds the accumulator
   from all retained runs in the new category and clears the candidate.
2. Build a candidate from the prevalent category by CRT and rational
   reconstruction. Clear `rejected`. A failed lift clears the candidate
   and waits for the next successful lift.
3. Consume further primes. For a run in the prevalent category, fold it
   and compare its residues with the held candidate. An agreeing run
   increments the counter. Otherwise reconstruct the candidate. An equal
   rational basis increments the counter. A different basis replaces the
   candidate, clears `rejected`, and sets the counter to zero. A failed
   lift clears the candidate and sets the counter to zero.
4. A change of prevalent category returns to step 2. Candidates from two
   categories are never compared because their leading monomial lists
   differ.
5. When the counter reaches `extra`, `RationalStop::Unchanged` returns
   the candidate. `RationalStop::ContainsInput` first clears the
   accumulator and runs T1 and T2. A nonzero remainder marks the
   candidate `rejected`; a later run must produce a changed candidate
   before the driver can stop. The exact tests do not run again for the
   same rejected candidate.
6. An exhausted budget, an exponent limit, or any other `ComputeError`
   raised inside T1 or T2 is not a rejection. It stops the whole rational
   run and is returned as itself. Only a nonzero remainder is evidence
   about the candidate.

For a nonzero input, a stop takes at least `extra + 2` runs of one
category. A confirming prime `q` gives a basis consistent with the
earlier lift modulo `q`. Singular's `pTest_std` and Groebner.jl use a
fresh random prime for a related check. Sylvester's sequence is fixed
and public. No probability statement follows. If every generator is zero,
the driver returns the empty basis without starting a prime run.

T1 and T2 are exact tests over `Q` on the lifted basis `G`. Before they start,
the driver joins every outstanding prime run and releases the accumulator.
Both tests share the run's deadline, residual memory allowance, and
cancellation flag.

- **T1.** Every generator in `F` reduces to zero modulo `G`. Then
  `<F>` is contained in `<G>`.
- **T2.** For every pair in `G`, the S-polynomial reduces to zero modulo
  `G`. Then `G` is a Gröbner basis of `<G>`, and being monic and
  interreduced, the reduced one.

Together T1 and T2 establish that `G` is the reduced Gröbner basis of an
ideal containing `<F>`. They do not test the reverse inclusion. For
example, `G = {1}` passes both tests for every input.
`Ideal::check_basis_equality` supplies the missing inclusion through
cofactors. The v3 verifier uses a different argument (section 4).

T2 first tries fraction-free reduction in `src/normal_form/rational.rs`.
It clears denominators in each basis polynomial and forms S-polynomials
with integer coefficients. To cancel a lead of coefficient `c` using a
shifted reducer with leading coefficient `d`, it sets `g = gcd(c,d)`.
It multiplies the row by `d/g` and subtracts `c/g` times the reducer.
This is a rational reduction up to a nonzero scalar. A zero row proves
a standard representation.

For a fixed list, order the pairs `i < j` by `(degree(L), i, j)`, where
`L` is the lcm of the two leading monomials. A third lead dividing `L`
gives a chain if both child pairs precede the parent. A proper divisor
has lower degree. At equal lcm, the sorted pair on `i,k` precedes the
parent exactly when `k < j`. The pair on `j,k` needs `k < i`.
By induction each child S-polynomial is a sum of basis multiples whose
leading monomials lie strictly below its lcm. Scale each sum by the
quotient of `L` by that child lcm. Every product remains strictly below
`L`. Adding the sums with the appropriate signs gives the parent
S-polynomial. This argument does not depend on the order of the visits.

The check collects the monomials of the remaining S-polynomials. For
each reducible monomial it records one reducer and the monomials of its
shifted tail. It repeats this step for newly introduced monomials. Some
coefficients cancel before their rule runs. If the table grows past
its column or memory limit, the check falls back to ordered division.

The table orders its columns by descending grevlex. Every shifted tail
points strictly forward because multiplication preserves the order.
The least active bit therefore selects the next leading monomial.
Rescaling visits all active coefficients, including those in the
current word. Workers share the table and the cleared basis. Each takes
one pair at a time and keeps its own coefficients and active bits.
The available workspace bounds the number of workers.

Only a complete proof of T2 skips the ordered division check in
section 5. The caller first checks the deadline and cancellation again.

### 3.8 Limits, threads, cancellation, determinism

**One absolute deadline.** `Budget::timeout` stores a duration. Each public
entry point converts it to `ComputeLimits` once, which records one absolute
deadline. The rational driver keeps that value while it searches for
primes, runs modular computations, folds CRT rows, and reconstructs
coefficients. Nested calls receive the same deadline with a residual
memory allowance. A prime cannot restart the timeout for the whole run.

Prime search, modular images, CRT folding, reconstruction, and candidate
agreement poll the deadline. State transitions check it before consuming
a run. An individual big-integer operation can run past the deadline.

**Cancellation.** `ComputeLimits` carries optional `Arc<AtomicBool>` flags.
The classic and F4 backends poll them. `Deadline::fork` passes the flags
to F4 workers.

A private wave flag is never reset. Each speculative wave gets a fresh
`Arc<AtomicBool>`. Exact tests use the caller's cancellation flag. A wave
flag therefore cannot cancel later work, and a worker cannot clear a flag
used by a later phase.

Cancellation stays below the public error boundary. The backends return
crate-private `RunError::{Compute(ComputeError), Cancelled}`. Public entry
points map `Cancelled` to `ComputeError::Timeout`.

**Threads.** `ComputeOptions::threads(n)` sets an upper bound on the
number of simultaneous prime runs. Each uses one thread. Failure to
spawn a worker leaves its prime and memory share for the calling thread.
The same count bounds the T2 check after the prime runs join.
Section 3.9 describes the optional layout cache.

**Speculation.** The driver consumes results in prime order. Once it
stops consuming a wave, it sets the wave flag and joins every outstanding
worker. Discarded results contribute no votes. Their primes remain
available for a later wave.

**The ledger.** The driver charges the input, cleared generators,
retained modular bases, category lists, prime sequence, CRT accumulator,
and candidate. The fold and reconstruction builders account for temporary
buffers before allocating them. The estimate for the Euclidean algorithm
uses the current modulus width. These estimates do not cap process memory.

Each worker gets a share of the residual for its ring, generator images,
engine, and output. `unjoined_bytes` reserves the shares for unfinished
workers and results awaiting consumption. As the driver consumes each
result, it replaces the share with the basis storage estimate. It records
the vote before folding the run.

If a worker runs out of space, the driver joins the wave and retries that
prime alone. A serial run can release the accumulator and retry once. If a
fold runs out of space while other shares are outstanding, the driver joins
the wave and rebuilds from retained runs. The last run already has a vote.
Folding it twice would repeat a prime in the modulus.

The driver releases the accumulator before T1 and T2. If the check rejects
a candidate, the next fold rebuilds the accumulator in prime order.

**Determinism, with its condition.** When the run succeeds, the basis and
every counter in `ModularLift` are identical at 1, 2, 8, and 16 threads,
because the prime sequence, the consumption order, the vote, the fold
order, and the lift are all deterministic and speculative results are
discarded. Whether a run succeeds is not thread-count independent: the
per-run memory share of `n` concurrent runs is smaller than of one, so a
thread count can be the difference between a completed run and
`MemoryLimitExceeded`. The report carries the concurrency, and the test
asserts equality across thread counts for runs that succeed.

### 3.9 Coefficient-free layout reuse

Unbounded F4 runs can reuse a prefix of symbolic batch layouts across
primes. A worker records a plan while the other workers in that wave
compute independently. Later waves borrow the plan. The cache has a fixed
size limit. Runs with a memory cap and certificate writers use no plan.

Each image modulo a prime can lose terms but cannot gain them. Before
recording or reusing a plan, the driver compares each image's term count
with that of its cleared generator. Equal counts fix the supports and
initial packing width. F4 also checks the ordered generator indices
after monic deduplication.

These checks give the same indexed monomials and initial pair queue.
Each worker selects its own pairs. A matching layout skips symbolic
preprocessing and matrix construction. Elimination uses the worker's
own coefficients. Before reusing another batch, F4 checks the ordered
supports of all new pivots. Equal supports give the same basis supports
and pair queue for the next batch. A mismatch keeps the computed pivots
and disables the remaining suffix. A lane restart or a smaller batch
also disables reuse.

This induction concerns the F4 run at one prime. The plan carries no
cofactors or certificate trace. The stopping rule over `Q` remains
heuristic.

## 4. Certification over Q

### 4.1 Scope of a certificate

A prime-field certificate establishes a result for its own input in
`F_p`. Even if every prime image has an accepted certificate, the vote,
CRT, and reconstruction still need justification over `Q`.

The [v3 verifier](certificate-v3.md) checks the proposed rational basis
over `Q` and uses an embedded v2 certificate for a dimension bound.
It accepts a basis independently of how the producer obtained it.
`Ideal<Rationals>::groebner_basis_certified` computes and certifies a
basis. `certify_basis` takes an existing candidate. Both methods return
`CertifiedRationalBasis` on success.

### 4.2 The stopping rule

Every basis carries what its domain records about its own origin, through
`D::BasisMeta`:

```rust
pub enum RationalMeta {
    /// The multimodular driver produced it.
    Lifted(ModularLift),
    /// The caller supplied it and `from_polynomials` checked it
    /// (section 5). No modular run produced it.
    Checked,
}

impl GroebnerBasis<Rationals> { pub fn lift(&self) -> Option<&ModularLift>; }
```

The lift itself is counters and one proposition:

```rust
pub struct ModularLift {
    pub primes_consumed: usize,     // runs that finished and were consumed
    pub primes_skipped: usize,      // divided a leading coefficient, never run
    pub primes_folded: usize,       // in the final accumulator
    pub primes_discarded: usize,    // consumed but not in the final accumulator
    pub confirming_primes: usize,   // the counter of section 3.7 at the stop
    pub modulus_bits: u64,
    pub established: Established,
}
```

```rust
pub enum Established {
    /// The lift did not change over the confirming primes. Nothing about
    /// the ideal follows.
    Unchanged,
    /// Also T1 and T2 of section 3.7. The basis is the reduced Gröbner
    /// basis of an ideal that contains the input ideal. Equality is not
    /// established; the basis {1} passes both tests.
    ContainsInput,
}
```

Over `PrimeField`, `BasisMeta` is `()`. Over `Rationals`, `lift` returns
`None` for a supplied, checked basis.

The driver counts consumed runs in prime order. Speculative runs in
a discarded suffix contribute nothing. At the stop,
`primes_folded + primes_discarded = primes_consumed`. A run in a category
that lost the vote counts as discarded. The separate `primes_skipped`
counter covers primes rejected before a run.

### 4.3 Exact cofactors

The library can also check ideal equality without a v3 certificate.
For each candidate element `g`, it finds cofactors in the original
generator order and checks `g = sum_i h_i f_i` by exact multiplication.
It also checks the candidate basis and reduces every input generator
against it.

Cofactors need not be unique. Different primes can select different
reduction paths. Their coefficients may have no common rational target
for CRT. The [exact check](../src/equality.rs) instead works directly
in the coefficient domain of the input. Once the tracked leading
monomials cover every candidate lead, the check can try the identities
without completing all critical pairs. Unused generators keep zero
cofactors in their original positions.

[Lean export](lean-receipts.md) can use these identities and the reverse
reductions to prove ideal equality. That theorem makes no claim about
the monomial order or the Gröbner property.

## 5. Normal form, membership, and a basis the caller brings

The division in `src/normal_form.rs` is generic over `D: Domain`.
It serves `GroebnerBasis::normal_form`, T1, the ordered T2 check, the
checked constructor below, and the CLI's `normal-form` subcommand.
The verifiers keep their own division. `tests/isolation.rs` checks
the module boundary.

```rust
pub struct Budget { timeout: Option<Duration>, memory_limit: Option<usize> }

impl Budget {
    pub fn new() -> Self;                              // no deadline, no limit
    pub fn timeout(self, timeout: Duration) -> Self;
    pub fn memory_limit(self, bytes: usize) -> Self;
}
impl ComputeOptions { pub fn budget(self, budget: Budget) -> Self; }

impl<D: Domain> GroebnerBasis<D> {
    pub fn normal_form(&self, f: &Polynomial<D>, budget: Budget)
        -> Result<Polynomial<D>, NormalFormError>;
    pub fn contains(&self, f: &Polynomial<D>, budget: Budget)
        -> Result<bool, NormalFormError>;
}
```

The checked constructor is one inherent method per domain, over one
private generic checker:

```rust
impl GroebnerBasis<PrimeField> {
    pub fn from_polynomials(ring: &PolynomialRing<PrimeField>,
        polynomials: Vec<Polynomial<PrimeField>>, budget: Budget)
        -> Result<Self, BasisError>;          // meta: ()
}
impl GroebnerBasis<Rationals> {
    pub fn from_polynomials(ring: &PolynomialRing<Rationals>,
        polynomials: Vec<Polynomial<Rationals>>, budget: Budget)
        -> Result<Self, BasisError>;          // meta: RationalMeta::Checked
}
```

The constructor is one per domain because `Domain` offers no way to build
a `D::BasisMeta`, and adding a `Default` bound to invent one would say
that every domain has a meaningful empty provenance. The checking work is
a private generic function both call.

`ComputeOptions::timeout` and `memory_limit` stay as setters that write
into the held `Budget`, so the common call is unchanged and the values
live in one place. `Budget` holds a duration; the deadline starts when
the call that receives it starts. `ComputeLimits` (section 3.8) is the
absolute form, and only the crate builds it. The budget charges the
working polynomial, the remainder, and any temporary the division holds,
by the same meter as section 2.3.

`contains` is `normal_form(...)?.is_zero()`, and it is a separate method
because that is the question callers ask.

The algorithm is full division: while the largest monomial of the working
polynomial is divisible by the leading monomial of some basis element,
subtract the matching multiple; a monomial no basis element divides moves
to the remainder. The basis is a Gröbner basis, so the remainder is the
unique normal form whatever order the divisors are picked in. The
implementation takes the first divisor in basis order, which makes it
deterministic as well as unique. Over `Q` the coefficients are exact and
can grow, which is what the budget is for.

`from_polynomials` is what the CLI and the Python bindings need to act on
a basis a user supplies. `GroebnerBasis::new` is crate-private because a
`GroebnerBasis` that is not one would make every method on it
meaningless. The constructor therefore checks, under the budget, that
the list holds no zero polynomial and is monic, sorted strictly
descending by leading monomial, duplicate-free, and interreduced. It
also applies the Buchberger criterion. Over `Q` it first tries the
fraction-free check of section 3.7. The ordered check skips coprime
pairs and pairs covered by the strict-chain criterion.

```rust
pub enum BasisError {
    RingMismatch,
    ZeroPolynomial { index: usize },
    NotMonic { index: usize },
    NotSorted { index: usize },
    NotInterreduced { index: usize },
    NotGroebner { left: usize, right: usize },
    ExponentLimit { limit: u32 },
    Timeout,
    MemoryLimitExceeded,
}
```

`NotGroebner { left, right }` names the first tested pair with a nonzero
remainder. The checker visits pairs in lexicographic order of the caller's
indices. A skipped pair cannot be the reported pair.

A checked basis over `Q` records `RationalMeta::Checked`, so `lift()`
returns `None`. To check equality with an input ideal, use
`Ideal::check_basis_equality` or request independent certification with
`Ideal<Rationals>::certify_basis`.

`NormalFormError` has four variants: `RingMismatch`,
`ExponentLimit { limit }`, `Timeout`, and `MemoryLimitExceeded`.

Both errors can report `ExponentLimit`. For example, divide
`x^65535 * y` by `x^65535 + y^65535`. The quotient monomial is `y`,
and the tail multiple needs `y^65536`. The input exponents fit in
`u16`. The intermediate exponent exceeds that width.
`Polynomial::s_polynomial_checked` checks the scaled terms of each
S-polynomial. `Polynomial::cancel_lead` checks tail products in division.

## 6. Hilbert series and dimension

### 6.1 What is computed, and what it equals

From the leading monomial ideal `L = <lm(g) : g in G>`, `src/hilbert.rs`
computes the Hilbert series of `k[x] / L` as a rational function

    N(t) / (1 - t)^n,     n = nvars,

with `N` a polynomial over `Z`. The claim is exact for `k[x] / L`. For
the ideal `I` the caller asked about, two statements hold and a third
does not.

- If `I` is homogeneous, the series of `k[x] / L` is the Hilbert series
  of `k[x] / I`.
- For any `I`, grevlex is a graded order, so the coefficient of `t^d` is
  the first difference of the affine Hilbert function of `I`, that is
  `H(d) - H(d - 1)` with `H(d) = dim_k R_{<=d} / (I ∩ R_{<=d})` and
  `H(-1) = 0`. The coefficients are not the affine Hilbert function
  itself. For the zero ideal in one variable they are 1 in every degree
  while `H(d) = d + 1`.
- The Krull dimension of `k[x] / I` equals the dimension read off this
  series. Passing to an initial ideal preserves dimension, and that is a
  theorem, so `krull_dimension` does not overclaim.

```rust
pub struct HilbertSeries { numerator: Vec<BigInt>, denominator_power: usize }

impl HilbertSeries {
    pub fn numerator(&self) -> &[BigInt];        // dense, low degree first
    pub fn denominator_power(&self) -> usize;    // n, before cancellation
    pub fn dimension(&self) -> Option<usize>;
    pub fn multiplicity(&self) -> Option<BigInt>;
    pub fn coefficient(&self, degree: u32) -> BigInt;  // dim of one graded piece
}
```

The basis is where a caller reaches it:

```rust
impl<D: Domain> GroebnerBasis<D> {
    pub fn hilbert_series(&self, budget: Budget) -> Result<HilbertSeries, HilbertError>;
    pub fn krull_dimension(&self, budget: Budget) -> Result<Option<usize>, HilbertError>;
    pub fn is_homogeneous(&self) -> bool;
}
impl<D: Domain> Ideal<D> { pub fn has_homogeneous_generators(&self) -> bool; }
```

The unit ideal gives the zero ring, with numerator zero.
`dimension` and `multiplicity` both return `None` for that ring.
Otherwise, write `N(t) = (1 - t)^k M(t)` with `M(1) ≠ 0`. The Krull
dimension is `n - k` and the multiplicity is `M(1)`. The series stores
these values together.

The two homogeneity methods are named for what they check.
`Ideal::has_homogeneous_generators` looks at the generators, which is
sufficient and not necessary: a homogeneous ideal can be given by
inhomogeneous generators. `GroebnerBasis::is_homogeneous` decides it,
because under a graded order an ideal is homogeneous exactly when its
reduced Gröbner basis is.

The series reads leading monomials only, so it is the same over `F_p` and
over `Q` for a basis of the same ideal, and the implementation is one
generic function with no coefficient arithmetic in it.

### 6.2 The algorithm

The recursion on the minimal generators of the leading monomial ideal
`L` uses the exact sequence of multiplication by a power of a variable
(Bigatti, Bayer and Stillman). For any positive `r` it gives

    0 -> (R / (L : x_j^r))(-r) --*x_j^r--> R / L -> R / (L + (x_j^r)) -> 0,
    N(L) = N(L + (x_j^r)) + t^r N(L : x_j^r).

If the supports are pairwise disjoint, the generators form a regular
sequence unless one equals 1. The unit ideal gives numerator zero.
Otherwise the numerator is the product of `1 - t^d` over the generator
degrees `d`. Each factor lowers the dimension by one and multiplies the
multiplicity by `d`. The empty product gives dimension `n` and
multiplicity one. The product uses one dense vector. Each factor
subtracts a shifted copy in descending index order. Only multiples of
the gcd of the previous degrees can have nonzero coefficients.

If supports overlap, choose a variable from a mixed generator.
Prefer the variable that occurs in the most generators. Break ties by
the smallest variable index. Let `r` be its least positive exponent
among the generators. The left branch replaces every generator divisible
by `x_j` with the single generator `x_j^r`. The right branch divides
every such generator by `x_j^r`. Division preserves nondivisibility
within that group. Only unchanged generators can become redundant.

The sum of the minimal generator degrees decreases in each branch.
The left branch replaces at least one mixed generator of degree
greater than `r`. The right branch removes at least `r` from the sum.
For example, `(x^65535, x^65534*y)` splits once at `x^65534`.

The worklist stores the pending branch and the shift `r`. It uses
ascending grevlex lists of minimal generators as memo keys. On return
from the second branch it adds the shifted numerator to the first.
The factor `t^r` evaluates to one at `t = 1`. The larger pole order
gives the dimension. At equal orders the positive multiplicities add,
so their leading terms cannot cancel.

The work can grow with the number of subproblems. The budget covers
live generator sets, the worklist, the memo table, and dense coefficient
vectors. Coefficients use `BigInt` with the size estimate in section 2.3.
Exhaustion returns `HilbertError::Timeout` or
`HilbertError::MemoryLimitExceeded`.

## 7. Public API

A ring fixes the coefficient type. `Polynomial::terms` yields
`(&D::Coeff, &[u16])`. For a prime field, `Felt::value` returns the
residue. For the rationals, the coefficient is a `BigRational`.

Both domains provide `Ideal::check_basis_equality`. The resulting
`EqualityCheck<D>` carries the input, the basis, and cofactors expressing
each basis element in the generators. The caller can also request
independent certification. `Ideal<PrimeField>::groebner_basis_certified`
returns a `CertifiedGroebnerBasis`. The rational method returns a
`CertifiedRationalBasis`, as does `Ideal<Rationals>::certify_basis` on a
supplied candidate.

`RationalOptions` pairs compute options with a stopping rule.

```rust
pub struct RationalOptions { compute: ComputeOptions, stop: RationalStop }
impl RationalOptions {
    pub fn new() -> Self;                                  // stop: Unchanged { extra: 2 }
    pub fn compute(self, options: ComputeOptions) -> Self;
    pub fn stop(self, stop: RationalStop) -> Self;
}
impl Ideal<Rationals> {
    pub fn groebner_basis(&self, options: RationalOptions)
        -> Result<GroebnerBasis<Rationals>, ComputeError>;
    pub fn groebner_basis_with_report(&self, options: RationalOptions)
        -> Result<(GroebnerBasis<Rationals>, ComputeReport), ComputeError>;
}
```

`ComputeOptions` keeps the backend, the threads, and the budget, and
gains no rational field. `ComputeReport` gains
`modular: Option<ModularLift>` and `modular_concurrency: Option<usize>`,
and both fields are defined on both paths:

| field | prime-field path | rational path |
|---|---|---|
| `counters` | `Some(F4Counters)` under F4, `None` under classic | `None`: the counters describe one F4 run, a rational run has many, and summing them would name a run that never happened |
| `threads_used` | the engine pool the run had | 1, the thread count of each prime run |
| `modular` | `None` | `Some(ModularLift)` |
| `modular_concurrency` | `None` | the number of prime runs the driver ran at once |

`ComputeReport` stays `Copy`, so `ModularLift`, `Established`, and
`RationalMeta` derive `Copy` too; every field of all three is a counter
or a unit variant. Per-prime counters are not reported; the
harness reads what `ModularLift` carries.

## 8. The CLI

### 8.1 Boundary and commands

`crates/sylvester-cli` builds the `sylv` binary. It resolves the input ring
once into `AnyRing`, then dispatches to the typed prime-field or rational
implementation. The public command set is `gb`, `certify`, `normal-form`,
`member`, `hilbert`, `dim`, `quotient`, `lean`, and `verify`.
`gb` also has the `basis` alias, `normal-form` has `nf`, and
`quotient` has `standard-monomials`.

The [CLI README](https://github.com/t0rsion/sylvester/blob/main/crates/sylvester-cli/README.md) is the canonical flag
reference. It contains examples for human use and an agent workflow. The
command reads `FILE` or `-` for standard input. `--timeout` covers
reading, parsing, computation, verification, and output. `--memory` covers
the command's estimated live data.

### 8.2 Ring and format resolution

The CLI reads `ms`, `syl` (also `sylq`), `text`, and `json`.
`ms` and `text` can name the ring. `syl` and `sylq` carry coefficient
and exponent data without ring names. `json` is a
`sylv-result-v1` computation record. If a source names a ring, all other
sources must agree with it. If no source names a ring, exactly one of
`--modulus` and `--rationals` is required. A command rejects
rational-only options on a prime-field ring.

`gb` and `certify` write basis records with `--out-format json`.
Query commands use `--json` for a separate report schema. The five query
commands are `normal-form`, `member`, `quotient`, `dim`, and
`hilbert`. Their reports use exact coefficient strings and state the
domain, variables, and query schema. The
[result-format document](result-format.md) defines computation records. The
CLI README defines query report fields.

`normal-form` and `member` take a basis plus either `--poly` or
`--poly-file`. The latter contains one polynomial. At most one source reads
standard input. Use an attached value for an expression beginning with a
minus sign, such as `--poly=-x` or `--reduce=-x`.

`gb --check-equality` checks a rational result against its generators.
The five query commands accept the option over either domain. A supplied
basis must come from a JSON record with the original generators. A command
that computes a basis checks it against the input of that computation.
The exact check emits no certificate.

`--verify-certificate` checks the attached certificate of a supplied basis.
`quotient`, `dim`, and `hilbert` require `--from-basis` with this option.
The verifier applies its default caps as well as the command's time and
memory limits. The option conflicts with `--check-equality`.

### 8.3 Certificates and Lean receipts

`gb --certified` computes a basis and accepts it with the independent
verifier before printing it. `--certificate PATH` also writes the accepted
certificate and implies `--certified`. Prime-field certificates use v1 for
the classic backend and v2 for F4. Rational certificates use v3.
`certify` can certify a supplied rational basis with `--basis`.

`verify` accepts raw certificate bytes or a JSON record with an attached
certificate. It verifies the bytes and matches the record's ordered input
and basis. `--against INPUT` compares the certificate's ordered input
with another source. Zero and duplicate generators retain their positions.
The comparison uses the coefficient domain and variable positions.
Raw certificates carry no variable names. `--max-bytes`, `--max-work-units`, and `--timeout` bound
verification. A work cap gives no verdict. `--quiet` suppresses standard
output and status messages. It honors `--output`. `--json` writes a `sylv-verify-v1`
report after all requested checks pass.

`lean` reads a saved JSON result and emits Lean source on demand.
Computation does not require Lean. The default `ideal` claim writes
polynomial identity proofs. `--claim points` enumerates a bounded
prime-field grid. `--reduce` adds a normal-form statement. The point
claim's optional `--max-points` defaults to 4096 and applies only to that
claim. Generated source must be compiled in Lean. A receipt does not prove
that a list is a Gröbner basis.

### 8.4 Exit status

The binary reserves status codes for scripts.

| code | meaning |
|---|---|
| 0 | operation completed |
| 1 | certificate rejection, verification mismatch, a refuted certification candidate, or a receipt claim rejected during export |
| 2 | usage, input, or unsupported operation error |
| 3 | timeout, memory exhaustion, structural limit, or verifier cap |
| 4 | internal certificate or emitter defect |
| 5 | file, output, or broken-pipe failure |
| 6 | inconclusive rational certification |

## 9. Python bindings

### 9.1 Package and build

`crates/sylvester-py` builds the `sylvester` extension with maturin.
The binding pins pyo3 to `=0.23.5` and uses `abi3-py310`. The package
keeps the Python shim, type stubs, and `py.typed` marker under
`python/sylvester`. The distribution remains a GitHub release artifact
while its private classifier is present. The
[Python README](https://github.com/t0rsion/sylvester/blob/main/crates/sylvester-py/README.md) is the canonical API
reference.

For a checkout, build and test with:

```
cd crates/sylvester-py
maturin develop --release
python -m pytest tests
```

### 9.2 Typed surface and provenance

`PolynomialRing.prime_field(p, variables)` and
`PolynomialRing.rationals(variables)` create immutable rings.
`ring.ideal` creates an ideal over that ring. Polynomial operators use the
default unbounded budget. Methods such as `add`, `mul`, `pow`,
`normal_form`, and `divide` accept `timeout` and `memory_limit`
keywords. Coefficients cross as `int` over `F_p` and
`fractions.Fraction` over `Q`.

`Ideal.groebner_basis` accepts `backend`, `threads`, `timeout`, and
`memory_limit`. Rational calls also accept `stop` and `extra_primes`.
`stop` defaults to `"contains_input"`. `groebner_basis_with_report`
returns the basis and a typed report. `GroebnerBasis.from_polynomials`
validates a supplied reduced basis. Membership uses `basis.contains(f)`.
Python's sequence membership remains a polynomial-list lookup.

Over `F_p`, `groebner_basis_certified` returns a
`CertifiedGroebnerBasis`. Over `Q`, it returns a
`CertifiedRationalBasis`. `Ideal.certify_basis` certifies a supplied
rational candidate. The certificate is accepted by the isolated verifier
before the value is returned. The verifier establishes the certificate's
statement for its own ordered lists. It does not certify the heuristic
driver.

`Ideal.check_basis_equality` performs the exact library check over either
domain and returns an `EqualityCheck`.
`ResultEnvelope.from_checked_rational` records the successful rational
equality claim. `ResultEnvelope.from_prime`, `from_rational`,
`from_certified`, `from_certified_rational`, `from_json`, and
`to_json` support saved computations. Loading a record keeps its
provenance claim untrusted. `check_prime`, `check_rational`,
`verify_prime`, and `verify_rational` recheck the relevant data.
Verifier caps include bytes, work units, intermediate bytes, and live bytes.

`ResultEnvelope.lean_receipt` turns a saved computation into Lean source
on demand. `claim="ideal"` proves ideal equality,
`claim="points"` emits a bounded prime-field classification, and
`reduce` adds a reduction theorem. The proof agent or mathematician
compiles the source separately.

### 9.3 Errors, cancellation, and the GIL

All named exceptions inherit `SylvesterError`. Bad rings, parsed input,
basis shape, records, and invalid certificates map to `ValueError`
subclasses. `Timeout` and `MemoryLimitExceeded` inherit
`BudgetExhausted`. Structural and verifier caps map to
`LimitExceeded`. `Inconclusive` reports a rational candidate that no
tried prime confirmed or an auxiliary basis that failed.
`InternalDefect` reports a contradiction in the writer, verifier
boundary, or engine. `BasisError` carries the failing index or
critical-pair positions when available. Limit and exhaustion errors say
nothing about ideal equality.

Budgeted calls release the GIL around Rust work. Main-thread calls poll
pending Python signals and turn Ctrl-C into cancellation before joining the
worker. Background-thread calls still enforce supplied budgets, but signal
polling is a no-op. Rust ring, polynomial, ideal, and basis values remain
`Send + Sync`, and the binding checks those bounds at compile time.


## 10. Workspace, module tree, dependencies

The root package is the Rust library. The workspace also contains
`crates/sylvester-cli` and `crates/sylvester-py`. The benchmark runner
in `benchmarks/gb-comparison/runner` is excluded from the workspace so
it keeps its own `Cargo.lock`.

The rational driver lives in `src/compute/modular/`.

| File | Responsibility |
| --- | --- |
| `mod.rs` | Prime waves, votes, and stopping rules. |
| `primes.rs` | Deterministic descending sequence of usable primes. |
| `crt.rs` | Sorted residues for the winning category. |
| `reconstruct.rs` | Rational reconstruction under the bounds of section 3.6. |
| `check.rs` | T1 and T2 of section 3.7. |

The engines use `num-bigint`, `num-integer`, `num-rational`, and
`num-traits`. The verifier imports none of them. `tests/isolation.rs`
checks the boundary in both directions.

## 11. Tests and benchmarks

### 11.1 Rationals

[Reconstruction tests](../src/compute/modular/reconstruct.rs) check
reducedness, both bounds, and congruence. A fraction inside the bounds
must return unchanged. [CRT tests](../src/compute/modular/crt.rs) compare
folds with a direct solution and check terms missing at one prime.

[Integration tests](../tests/rational.rs) use the first prime `p` of
the production sequence. The system `{x + y, x + (p + 1) y}` loses a
leading monomial modulo `p`. The vote changes as later primes arrive.
A separate test uses a leading coefficient divisible by `p` and checks
that the driver skips the prime before running F4.

The same suite checks the exact Buchberger oracle, reference bases from
Singular, a fresh prime, and the retry after a worker exhausts its share.
It compares the printed basis and `ModularLift` counters at 1, 2, 8, and
16 threads. [Equality tests](../tests/rational_equality.rs) include a
proper ideal with the false candidate `{1}`.

### 11.2 Normal form, membership, and Hilbert series

[Normal form tests](../tests/normal_form.rs) cover idempotence,
membership, and rejection of invalid bases. Dividing `x^65535*y` by
`x^65535 + y^65535` needs the tail term `y^65536`. The division returns
`NormalFormError::ExponentLimit`. [Division tests](../tests/division_oracle.rs)
check explicit quotients and rebuild the dividend over both domains.

[Hilbert tests](../tests/hilbert.rs) compare coefficients with direct
counts of standard monomials in three and four variables. They cover
the pivot case `(x, y z)`, the zero and unit ideals, and the distinction
between homogeneous and affine Hilbert functions.

### 11.3 CLI and Python

[CLI tests](https://github.com/t0rsion/sylvester/blob/main/crates/sylvester-cli/tests/cli.rs) invoke the built
binary. They cover both kinds of v3 certification, input matching,
rejection of corrupted certificates, saved queries, and output failures.
The [Python suite](https://github.com/t0rsion/sylvester/tree/main/crates/sylvester-py/tests) checks the extension,
type stubs, exceptions, and GIL release. The optional
[Lean check](../scripts/check-lean.sh) compiles receipts, inspects theorem
axioms, and checks that Lean rejects altered conclusions.

### 11.4 Benchmarks

The [comparison harness](https://github.com/t0rsion/sylvester/blob/main/benchmarks/gb-comparison/REPORT.md) compares
rational results with Singular, msolve, and Groebner.jl. The
[paired protocol](https://github.com/t0rsion/sylvester/blob/main/benchmarks/gb-comparison/records/2026-12-13-paired/PROTOCOL.md)
compares Sylvester revisions and separates computation time from CLI
wall time. The rational lift and the lift with an exact equality check
have separate rows.

## Design corrections

Several claims in early drafts were false and are excluded from this design.

- A modular leading ideal need not contain the rational leading ideal. The
  counterexample in section 3.3 explains why the driver votes on observed
  leading monomial sets instead of classifying a prime from input
  coefficients.
- Rational reconstruction requires a reduced fraction with
  `gcd(a, b) = 1` and `gcd(b, M) = 1`. The bounds and congruence alone do not
  define the reconstructed value.
- The Hilbert numerator follows the exact sequence in section 6.2. The
  identity `L = (L : x_j) ∩ (L + (x_j))` is false, so it is not used as a
  proof. The pivot rule makes both recursive branches smaller.
- T1 and T2 establish that a lifted basis generates an ideal containing the
  input ideal. They do not establish the reverse containment. In particular,
  `{1}` passes both tests for every input.
