# Changelog

This file follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/).
Versions follow [semantic versioning](https://semver.org/).

## 0.5.0 (2026-11-26)

Certified rational bases: the `sylv-gb-cert-v3` certificate, its isolated
verifier, and certification in the library, the command line, and the
Python bindings. The `Limits` field and the changed Python and CLI results
below can break existing callers. There is no compatibility alias.

### Added

- `sylv-gb-cert-v3` and its contract, `docs/certificate-v3.md`. A v3
  certificate carries the rational input, the rational basis, and an
  embedded v2 prime-field certificate. The verifier rejects a v1 prime
  section before it parses any v1 byte. Kind 0 covers homogeneous
  input. Kind 1 covers affine input: it adds the reduced basis `H` of the
  homogenized input and checks the basis against `H` at `h = 1`. An
  accepted certificate establishes that the input list in the certificate
  and the basis generate the same ideal over `Q`, and that the basis is the
  reduced Gröbner basis of that ideal under `grevlex-v1`. It says nothing
  about the engine that produced the basis, and the input list belongs to
  the certificate, so the caller compares it with its own list.
- An isolated v3 verifier, reached through `verify::verify_rational` and
  `verify::verify_rational_with_limits`. It returns `VerifiedRationalGb`,
  with `RationalPoly`, `RationalTerm`, and `RationalCoeff`. It carries its
  own big integers and rational arithmetic and depends on no `num-*`
  crate. `verify::verify` does not read v3 bytes.
- `Limits::max_coefficient_bytes` and `Cap::CoefficientBytes`, which cap one
  numerator or denominator, including every intermediate value. New
  `VerifyError` variants name v3 faults, among them `Contract`, `Kind`,
  `Binding`, `PrimeSection`, `Coefficient`, `NotHomogeneous`,
  `Divisibility`, `SpairRemainder`, `MembershipRemainder`, `Coverage`, and
  the `Auxiliary` variants for findings about `H`.
- `Ideal<Rationals>::certify_basis`, `groebner_basis_certified`,
  `CertifiedRationalBasis`, and `RationalCertifyError`. `certify_basis`
  certifies a basis the caller holds. `groebner_basis_certified` computes
  the basis with the multimodular driver and then certifies it. Both write
  a v3 certificate and run the isolated verifier on it before they return.
  `RationalCertifyError::Inconclusive` (no tried prime confirmed the
  candidate) and `AuxiliaryRejected` (the verifier rejected `H`) are not
  refutations of the candidate. `Rejected` carries only findings that
  refute the candidate, and only after the call decoded the certificate
  again and found its lists equal to the caller's. `Defect` carries a
  verifier rejection that only a defect of the writer or the prime leg
  explains, including a certificate that encodes other lists than the
  caller's and any `AuxiliaryDivisibility` finding.
- `ResultEnvelope::from_certified_rational` and
  `ResultEnvelope::verify_rational`, which store a v3 certificate in a
  computation record and check it against the record.
- CLI: `sylv certify --rationals` writes a v3 certificate with
  `--certificate`, and `sylv certify --basis FILE` certifies a supplied
  basis. `sylv verify` reads v3 certificates and computation records that
  hold one. `sylv verify --max-work-units N` raises the verifier's work
  cap, which a large certificate can pass at the default. `sylv gb
  --certified` runs the same path over `Q`.
- Python: `Ideal.groebner_basis_certified` and `Ideal.certify_basis` over
  `Q`, `CertifiedRationalBasis`, `verify_rational`,
  `ResultEnvelope.from_certified_rational`, `ResultEnvelope.verify_rational`,
  and the `Inconclusive` exception. `Inconclusive` has a `reason`
  attribute, `"primes"` or `"auxiliary"`. `LimitExceeded` has a `cap`
  attribute that names the verifier cap on a cap stop. `CertificateInvalid`
  reports a refuting finding, and `InternalDefect` reports a `Defect`.
- CLI exit code 6 for an inconclusive result (`Inconclusive` and
  `AuxiliaryRejected`). Exit code 4 reports a `Defect`.

### Changed

- The S-pair test behind `GroebnerBasis::from_polynomials` and the
  `ContainsInput` stopping rule skips a pair whose leading monomials are
  coprime or strictly chained. A pair is strictly chained when the leading
  monomial of a third element divides their lcm, and its lcm with either
  end differs from that lcm. The set of accepted bases does not change.
  `docs/certificate-v3.md` section 4.4 states the lemma.
- `verify::Limits` gains the field `max_coefficient_bytes`. A struct
  literal that names every field of `Limits` no longer compiles without
  it. A struct-update literal (`..Limits::default()`) still compiles.
- Python `Ideal.groebner_basis_certified` over `Q` returns a
  `CertifiedRationalBasis` instead of raising `ValueError`.
- CLI `certify` and `gb --certified` over `Q` run the certified path
  instead of exiting with a usage error.
- CLI `sylv verify --out-format json` exits 2 before it reads the bytes,
  with or without `--quiet`.
- CLI `sylv certify --out-format json` prints the acceptance line and
  writes the certificate only after the record re-verification succeeds.

## 0.4.0 (2026-10-03)

Finite quotient algebras, polynomial arithmetic, budgeted expressions,
division with quotients, saved computation records, and cancellation.

### Added

- `GroebnerBasis::is_zero_dimensional` and `finite_quotient` in both
  coefficient domains. `FiniteQuotient` retains its source basis and
  enumerates standard monomials in ascending grevlex order.
- Quotient reduction, residue coordinates, addition, multiplication, and
  powers. Multiplication matrices are computed on request. Characteristic
  polynomials use division-free arithmetic; minimal polynomials use the
  first dependence among powers of a residue. These operations have no
  independent certificate contract.
- `Polynomial::try_add`, `try_sub`, `try_mul`, `try_neg`, `try_pow`, and
  `try_scale`, each under a `Budget`. Ring mismatches, exponent overflow,
  and exhausted budgets are typed errors.
- Ring generators and `parse_polynomial_with_budget`, with parentheses,
  unary signs, exact numeric fractions, and `^` or `**` powers.
- `GroebnerBasis::divide` and `DivisionResult`. Each quotient belongs to
  a divisor in the basis, in basis order. The identity is
  `f = sum_i q_i g_i + r`; it is not an origin witness in the input generators.
- `ResultEnvelope`, storing the ring, input, basis, an untrusted provenance
  claim, and optional certificate bytes. `verify_prime` independently
  verifies the certificate and matches its full input and basis to the
  record. Loading JSON alone establishes no mathematical claim.
- `CancellationToken` and `Budget::cancellation`. Independent verifier
  limits accept a shared stop flag. Cancellation reports exhaustion through
  the existing timeout errors.
- `Ideal<Rationals>::check_basis_equality`, an explicit exact check with
  origins in the input generators. It checks both ideal inclusions and
  the candidate basis properties. It is expensive and has no independent
  certificate contract. The existing rational stopping rules stay unchanged.
- `ResultEnvelope::check_rational`, which checks a saved rational statement
  under one budget. A saved `equals_input` claim alone establishes nothing.
- Python polynomial operators, finite quotient operations, division,
  saved records, and an optional structured SymPy adapter. A notebook
  demonstrates characteristic and minimal polynomials of a residue.
- CLI `quotient`, JSON computation records, division quotients, memory units,
  and phase messages on standard error.
- Standalone CLI archives and Python wheels for Linux, macOS, and Windows,
  on x86-64 and ARM64. Python artifacts remain GitHub release downloads.

### Changed

- `Budget` implements `Clone` but no longer implements `Copy`, because a
  budget can hold a shared cancellation token.
- Verifier exhaustion distinguishes `Cap::LiveBytes` from
  `Cap::IntermediateBytes`, matching the separate caller limits.
- The v2 verifier merges owned polynomial buffers, retains pool indices,
  and checks leading products without allocating temporary polynomials.

### Fixed

- Python operations release the GIL while waiting for work. For calls on
  the Python main thread, an interrupt cancels the worker and joins it
  before raising `KeyboardInterrupt`.
- Polynomial arithmetic, division, parsing, and quotient operations account
  for retained buffers before allocating intermediate values.
- Verification observes cancellation during tail merges and conversion of
  accepted v2 data to public result types.
- CLI reads share the command deadline and memory allowance. File outputs
  use a temporary file and rename; certificate and result paths must differ.

## 0.3.0 (2026-09-04)

A coefficient parameter, a multimodular rational engine, normal form and
membership, Hilbert series and dimension, a command line interface, and
Python bindings. Every item under "Changed" is a breaking change. There
is no compatibility alias.

### Added

- A sealed coefficient domain, `Domain`, with two implementations:
  `PrimeField` (the default type parameter of `PolynomialRing`,
  `Polynomial`, `Ideal`, and `GroebnerBasis`) and `Rationals`. `DomainOps`
  is the arithmetic each domain supplies; `PrimeOps` and `RationalOps`
  are its two implementations, both public with private fields.
- `PolynomialRing::rationals`, building a ring over `Q`. `Coefficient`
  and its `From` impls for every integer width, `BigInt`, and
  `BigRational` let one call build a polynomial in either domain.
- A `/` production in the text grammar: `1/2*x` parses in both domains,
  reduced modulo the prime over `F_p` and kept exact over `Q`.
  `ParseError::ZeroDenominator` and `RingError::{ZeroDenominator,
  CoefficientNotInvertible}` report a bad or unreadable fraction.
- `Felt`, public again, with `Felt::value` returning the residue as a
  `u64`.
- A multimodular rational engine: `Ideal::<Rationals>::groebner_basis`
  and `groebner_basis_with_report` clear denominators, run the chosen
  backend modulo a descending sequence of 31-bit primes, combine the
  runs by the Chinese remainder theorem, and lift the result by rational
  reconstruction. `RationalOptions` and `RationalStop::{Unchanged,
  ContainsInput}` control it. `GroebnerBasis::<Rationals>::lift` returns
  the `ModularLift` counters and `Established`, which names what the
  stopping rule observed: `Unchanged` establishes nothing about the
  ideal, `ContainsInput` establishes that the basis is the reduced
  Gröbner basis of an ideal containing the input, and neither
  establishes equality. `ComputeError::PrimesExhausted` reports a run
  that walked the whole prime sequence without stopping.
  `ComputeReport` gains `modular: Option<ModularLift>` and
  `modular_concurrency: Option<usize>`, filled on the rational path and
  `None` on the prime-field path.
- Normal form and ideal membership in both domains:
  `GroebnerBasis::normal_form` and `GroebnerBasis::contains`, under a new
  `Budget` type (`timeout`, `memory_limit`) and reporting
  `NormalFormError`. `ComputeOptions::budget` takes a `Budget` directly.
- A checked basis constructor, `GroebnerBasis::from_polynomials`, one
  method per domain, which accepts a caller-supplied list only after
  checking it is monic, sorted, interreduced, and a Gröbner basis of its
  own ideal, reporting `BasisError` for the first check that fails. This
  is a check, not a certificate.
- The Hilbert series of the quotient by the leading monomial ideal:
  `HilbertSeries`, `HilbertError`, `GroebnerBasis::hilbert_series`,
  `GroebnerBasis::krull_dimension` (`None` for the unit ideal), and
  `GroebnerBasis::is_homogeneous`. `Ideal::has_homogeneous_generators`
  tests the generators, which is sufficient and not necessary. The
  series, the dimension, and `contains` are about the ideal the basis
  generates; over `Q` what relates that ideal to the input is what
  `Established` says, and each docstring states it.
- The `sylvester-cli` crate, binary `sylv`: seven subcommands (`gb`,
  aliased `basis`; `certify`; `normal-form`, aliased `nf`; `member`;
  `hilbert`; `dim`; `verify`) over three input formats (`ms`, `syl`, and
  the crate's own `text`, plus `.sylq` for a rational `syl` instance),
  with `--certified` refused over `Q` and six exit codes for success,
  a rejected certificate, usage, a resource or structural limit, an
  internal defect, and an I/O failure. `--report` writes counters to
  standard error so the basis on standard output stays parseable.
  `hilbert` and `dim` over `Q` write an `# established:` comment above
  their output, because the value is of the ideal the lifted basis
  generates.
- The `sylvester-py` crate: Python bindings over pyo3 `=0.23.5`
  (abi3-py310), exposing the ring, the polynomial, the ideal, the basis,
  Hilbert series, certification, and `sylvester.verify`. Every exception
  subclasses `sylvester.SylvesterError` and a matching standard
  exception (`ValueError` for bad input, `RuntimeError` for an exhausted
  budget or a defect).
- `sylvester-cli` and `sylvester-py` as new workspace members. The CLI is
  publishable. The Python crate remains private and produces release
  artifacts.
- New dependencies of the library: `num-bigint`, `num-integer`,
  `num-rational`, `num-traits`. New dependencies of the new crates:
  `clap` (`sylvester-cli`) and `pyo3` (`sylvester-py`). The verifier
  gains none.
- CI checks Rust 1.88 and 1.92, the three supported operating systems,
  the slow oracle sweeps, the extracted source crate, and installed
  Python wheels and source distributions. `CITATION.cff` names the
  software citation.
- The CLI and Python binding default to the `ContainsInput` rational stop.
  Rust keeps `RationalStop::Unchanged` as its explicit low-cost default.

### Changed

- README files no longer name a release version. The changelog owns release
  numbers, while manifests and benchmark provenance retain machine versions.
- The F4 and rational design records use subject names instead of release
  numbers. Frozen benchmark directories use dates and subjects.
- The minimum Rust version is 1.88. The engine uses let chains, which
  stabilized in that release.
- `PolynomialRing`, `Polynomial`, `Ideal`, and `GroebnerBasis` take a
  sealed domain parameter `D: Domain`, defaulting to `PrimeField`, so a
  prime-field signature names no domain.
- `Polynomial::terms` yields `(&D::Coeff, &[u16])` instead of
  `(u64, &[u16])`. Over `PrimeField`, `Felt::value()` recovers the `u64`.
- `PolynomialRing::polynomial` takes `impl Into<Coefficient>` in place of
  `i64`, so every integer width still converts with no annotation.
- `ComputeOptions::timeout` and `memory_limit` now write into a `Budget`
  value the options hold; the setters are unchanged at the call site.
- `Ideal::groebner_basis_certified` is defined on `Ideal<PrimeField>`
  alone, and `CertifiedGroebnerBasis::basis` returns
  `&GroebnerBasis<PrimeField>`: certification over `Q` is a compile
  error, not a runtime one, because no isolated verifier checks the
  vote, the Chinese remainder step, or the rational reconstruction.
- The crate description reads "Gröbner bases over prime fields and the
  rationals: an F4 engine, a multimodular rational driver, a classic F5
  oracle, and independent certificate verifiers."

### Fixed

- The rational differential property now samples monomials of total
  degree at most 2. Its old per-variable bound admitted total degree 6,
  outside the scope the test states.
- The source crate excludes the benchmark records and carries its own
  `eco-9` stack-test fixture. Tests from the extracted crate no longer
  depend on the repository tree.
- With `GBBENCH_RESULTS` set, `report.py` writes its CSV next to that JSON
  file. A benchmark smoke run no longer overwrites the recorded CSV.

### Removed

Nothing beyond the signature changes above. `Backend`, `F4Counters`,
`verify::verify`, and both certificate contracts are untouched.

## 0.2.0 (2026-08-27)

New F4 engine, made the default backend, with a new binary certificate
format for it. The `sylv-gb-cert-v1` classic path stays.

### Added

- `Backend::F4`, now the default. It batches critical pairs by degree and
  reduces sparse matrices over interned monomials.
- `sylv-gb-cert-v2`, a binary trace certificate for F4. The frozen format is
  in `docs/certificate-v2.md`.
- An independent v2 verifier under `src/verify/v2`. It shares only public
  result and limit types with the v1 verifier.
- Certificate dispatch in `verify::verify` and `verify::verify_with_limits`.
  A leading `{` selects v1 JSON. The `SYLVGB` magic selects v2 binary.
- `ComputeOptions::threads`. Zero uses Rayon's global pool. One uses the
  calling thread. Certified runs use one thread.
- `Ideal::groebner_basis_with_report`, `ComputeReport`, and `F4Counters`.
- `ComputeError::ExponentLimit` for an F4 exponent above 65,535.
- `ComputeError::TableFull` for an exhausted F4 monomial table.
- `CertifyError::CapExceeded`, `CertificateCap`, and `TraceFault` for v2
  writer limits and defects.
- CI gates for the MSRV, extracted package, slow differential sweeps,
  cyclomatic complexity, dependency policy, rustdoc, Clippy, and rustfmt.

### Changed

- F4 replaces the signature-based matrix backend. Classic F5 remains an
  independent oracle and the v1 certificate backend.
- `Ideal::groebner_basis_certified` follows the selected backend. Classic
  writes v1. F4 writes v2.
- Rayon is an unconditional dependency. F4 uses parallel row reduction when
  a batch passes its internal work threshold.
- The memory budget charges F4 tables, matrices, worker accumulators, trace
  nodes, v2 input storage, and division traces before allocation.
- Deadline checks cover pair management, symbolic preprocessing, matrix
  construction, elimination, certificate writing, and verification.
- A passed verification deadline outranks acceptance and invalidity. A cap
  already reported remains a cap.
- Internal Rust functions now have cyclomatic complexity at most 10 under
  Lizard 1.24.0. Clippy uses a cognitive-complexity threshold of 10.
- Private F4 inspection methods compile only for tests. Unused private
  interfaces are removed.
- The one-thread F4 release gate passes against msolve at a 1.13x geometric
  mean and a 1.48x worst cell. All compared complete bases agree.

### Removed

- `Backend::Matrix` and `src/compute/matrix.rs`.
- The `parallel` Cargo feature. The crate has no feature flags.
- `CertifyError::NotCertifiable`, which named no reachable state.

## 0.1.0 (2026-08-21)

The first public alpha replaced the incorrect extraction preserved in
`main-local` history.

### Added

- `PolynomialRing` as the construction root for polynomials and ideals over
  `F_p`, with `2 <= p <= 2^31 - 1` and at most 256 variables.
- A sealed grevlex order over the ring's variable order.
- `Ideal::groebner_basis` with the repaired classic and matrix backends.
- `Ideal::groebner_basis_certified` for the classic backend.
- The canonical JSON contract `sylv-gb-cert-v1` and its independent verifier.
- Typed ring, parse, compute, certificate, and verification errors.
- Deadlines and memory budgets for computation, certificate writing, and
  verification.

### Fixed

- Non-regular critical pairs no longer record inflated syzygy signatures.
- Sig-redundant insertion stops duplicate leading-term and signature loops.
- Rewriter substitution replaces unsound pair deletion in the old matrix
  backend.
- Final interreduction runs under the computation budget.
- A critical pair past the exponent width returns `DegreeLimit`.
- `ComputeOptions::timeout(Duration::MAX)` no longer overflows an `Instant`.
- Classic runs `eco-9` on a 1 MiB test stack without stack exhaustion.

`KNOWN_ISSUES.md` gives the counterexamples, root causes, proof argument, and
evidence limits.
