# Known issues

This file records correctness defects, their repairs, and the limits of the
evidence. The first commit in `main-local` preserves the incorrect extraction.
The current tree contains the repairs.

## Status

Both prime-field engines are empirically checked. Neither engine is proven
correct. An accepted certificate establishes the result through an independent
verifier. Neither verifier is machine-checked.

The F4 engine replaced the matrix engine. The classic F5 engine remains
an independent oracle. The matrix defects below remain part of the record.

## Counterexamples

`tests/known_defects.rs` asserts both expected bases. Its checker is independent
of the engines. An output-only check would accept `{1}` and would miss the first
failure.

### Classic F5 returned a basis of the wrong ideal

Let the field be \(\mathbb F_2\), with variables \(x > y\) in grevlex:

\[
f_1=x^3+y^3,\qquad
f_2=x+x^2+x^2y,\qquad
f_3=y+x^2.
\]

The archived engine returned

\[
\{y^2,\ x+y\}.
\]

This set is a reduced Gröbner basis, but not for the input ideal. The normal
form of \(f_2\) is \(y\). The correct reduced basis is \(\{x,y\}\).

### Matrix F5 returned a non-Gröbner basis

Let the field be \(\mathbb F_3\), with variables \(x > y > z\) in grevlex:

\[
f_1=x^2+y^2,\qquad
f_2=xz+xy,\qquad
f_3=y+xy.
\]

The archived engine returned

\[
\{x^2+2yz,\ xy+y,\ y^2+yz,\ xz+2y\}.
\]

The S-polynomial of the first two elements has normal form \(y+yz^2\). The
correct reduced basis also contains \(yz^2+y\).

The archived internal check only proved that the output was reduced for the
ideal it generated. It did not prove equality with the input ideal.

## Root causes and repairs

### Inflated signatures from non-regular pairs

Both old engines constructed a pair when its component signatures were equal.
The common module monomial is not a trusted signature for the S-polynomial. If
the polynomial reduced to zero, the engine recorded an inflated syzygy
signature. That rule could then discard a necessary pair.

The repair rejects non-regular pairs at construction. Only regular pairs enter
the signature computation.

### Signature-blocked rows were dropped

The matrix engine dropped a surviving pivot row when an existing leading
monomial divided its leading monomial. Signature-safe elimination may forbid
that reduction. Such a row can therefore contain required information.

The repair completed every legal regular reduction. It dropped a result only
when an existing basis element divided both its signature and leading
monomial. The matrix engine was later removed.

### Duplicate insertions could prevent termination

The classic engine could repeatedly insert one signature and leading monomial.
Equal-signature reduction blocked each copy, while each copy created more
pairs.

The repair applies the same divisibility test before insertion. Fix one input
index. The accepted pairs

\[
(\operatorname{sig}(g),\operatorname{lm}(g))\in\mathbb N^{2n}
\]

form a Dickson-bad sequence: no earlier pair divides a later pair component by
component. Dickson's lemma makes this sequence finite. There are finitely many
input indices, so the basis and pair queue are finite. This is a paper proof,
not a machine proof.

### Rewriter pair deletion was order-dependent

The matrix engine processed pairs by least-common-multiple degree, not by
signature. Deleting a pair because a later element rewrote its signature could
remove a necessary S-polynomial.

The repair substituted the canonical rewriter's multiple. The replacement had
the same signature monomial. The matrix engine was later removed.

### The product criterion lacked a signature proof

The matrix engine used Buchberger's product criterion inside a signature
algorithm. No proof connected that deletion to the engine's signature coverage
argument. The repair removed the criterion. The classic engine never used it.

## Current limits

### The rational path is a heuristic

`Ideal::<Rationals>::groebner_basis` clears denominators, runs the chosen
backend modulo a descending sequence of 31-bit primes, combines the runs
by the Chinese remainder theorem, and lifts the result by rational
reconstruction (`src/compute/modular`). No isolated verifier checks the
vote over leading monomial sets, the combination, or the lift.
`certify_basis` and `groebner_basis_certified` on `Ideal<Rationals>` check
the finished result, not the computation, and the next entry states their
limits. `GroebnerBasis::<Rationals>::lift` reports what
the stopping rule established, through `Established`. The default rule,
`RationalStop::Unchanged`, establishes nothing about the ideal: it stops
once the lifted basis agrees with itself over a fixed number of further
confirming primes, and agreement with itself is not agreement with the
input. `RationalStop::ContainsInput` adds two exact tests over `Q` (every
generator reduces to zero modulo the basis, and every S-polynomial of the
basis does too) and establishes that the returned basis is the reduced
Gröbner basis of an ideal that *contains* the input ideal. It does not
establish equality: the basis `{1}` passes both tests, the same failure
mode `tests/known_defects.rs` exists to block on the certified path. The
memory ledger of a rational run also carries an estimate, not a measured
figure: `DomainOps::heap_bytes` over `Rationals` reports the used bits of
a `BigRational`'s numerator and denominator rounded up to limbs, because
`num-bigint` does not expose its allocated capacity (`src/ring/rational.rs`).

### Rational certification has limits

`Ideal::<Rationals>::certify_basis` and `groebner_basis_certified` write a
`sylv-gb-cert-v3` certificate, and an isolated verifier must accept it
before the call returns. Acceptance establishes that the input list in the
certificate and the basis generate the same ideal over `Q`, and that the
basis is the reduced Gröbner basis of that ideal. It does not certify the
heuristic driver.

- An affine input is certified through homogenization. The call needs the
  reduced basis `H` of the homogenized input, and the heuristic driver
  computes `H`. If the driver computes a wrong `H`, the call ends in
  `AuxiliaryRejected` or `Inconclusive` even when the basis is correct. `H`
  can be larger than the basis. In the probe record, the `H` of affine
  cyclic-5 has 2.32 times the terms of `G` (Table 4 of
  `benchmarks/gb-comparison/records/2026-11-25-homogeneous-probe/REPORT.md`).
- `RationalCertifyError::Inconclusive` and `AuxiliaryRejected` are not
  refutations. A candidate can be correct and still end `Inconclusive`,
  and an `AuxiliaryRejected` finding is about `H`, not the candidate.
- A correct basis can be uncertifiable within the tried primes. The call
  tries at most three primes. If at each one the leading monomials of the
  prime-field basis fail to divide those of the candidate, the call reports
  `Inconclusive`. For an affine input (kind 1) the test runs against the
  auxiliary basis `H`, not `G`. A caller cannot raise the number of primes.
- The verifier caps one numerator or denominator at
  `Limits::max_coefficient_bytes`. The certifying calls keep the default of
  1 MiB. A coefficient above it ends the call in `VerifierExhausted`. The
  bytes were written in memory and are discarded, so no certificate is
  returned.
- The certifying calls run the verifier with no work cap. A standalone
  verifier at default `Limits` stops at `max_work_units` (4000000000) on a
  large certificate, which carries no verdict. In the certification record
  this happens for katsura-7-q (532508 bytes) and eco-9-q (1673346 bytes)
  (`benchmarks/gb-comparison/records/2026-11-26-rational-certification/REPORT.md`).
  `sylv verify --max-work-units` and the `max_work_units` field of `Limits`
  raise the cap.
- The verifier is trusted, unproven code. Its tests include malformed
  data, cap boundaries, deadline boundaries, and fixed byte vectors. It is
  not machine-checked.

### Hilbert series has no work bound

`GroebnerBasis::hilbert_series` computes the numerator of \(N(t)/(1-t)^n\)
by a recursion on the minimal generators of a leading monomial ideal
(`src/hilbert.rs`). This release offers no proof that bounds how far it
branches. The call takes a `Budget` and reports
`HilbertError::Timeout` or `HilbertError::MemoryLimitExceeded`. The
recursion runs on a heap-allocated worklist that the budget charges, so a
deep chain of colon ideals costs memory the budget sees, not calling
stack the process cannot report: the basis `[x^65535*y, z]` reaches
65,535 nodes.

### Performance

In the initial record, sylvester was far slower than msolve and Groebner.jl.
It did not finish instances they finished quickly.
`benchmarks/gb-comparison/records/2026-07-25-archive/REPORT.md` holds the
July record, and
`benchmarks/gb-comparison/records/2026-08-18-optimizations.md` holds
the per-commit optimization log behind those numbers. The gap was
structural: msolve and Groebner.jl ran F4 with dense block linear algebra,
while the Macaulay-matrix backend here did sparse elimination without that
block structure, under a signature discipline that additionally forbade
some reductions. The F4 engine described above replaced that backend.
The [one-thread comparison](https://github.com/t0rsion/sylvester/blob/main/benchmarks/gb-comparison/records/2026-12-16-gate/REPORT.md)
reports the F4 and msolve timings on the same inputs.

## F4 termination

The F4 engine accepts a nonunit candidate only if its leading monomial is
outside the current leading-monomial ideal. Each insertion therefore gives a
strict chain

\[
L_0\subsetneq L_1\subsetneq L_2\subsetneq\cdots
\]

of monomial ideals in \(\mathbb F_p[x_1,\ldots,x_n]\). The ascending chain
condition makes the number of insertions finite. Each insertion creates
finitely many pairs. A batch can restart each lane at most twice. Thus the F4
run terminates unless a typed resource or representation limit stops it.

This argument proves termination. It does not prove partial correctness.

## Resource defects

### Unbounded CSR memory

The old CSR matrix path allocated until the operating system killed the
process on `cyclic-7`. The plain sparse path did not show the same growth. The
repair removed the CSR path. The F4 replacement removes the whole matrix
engine. The crate has no feature flags.

The July comparison record preserves the measurements:
`benchmarks/gb-comparison/records/2026-07-25-archive/REPORT.md`.

### Classic stack exhaustion

The old classic engine exhausted the default stack on `eco-9`. The current
engine finishes or returns `ComputeError::Timeout` on a 1 MiB worker stack.
`tests/stack_depth.rs` asserts this property.

No isolated patch explains the repair. The API rebuild replaced the affected
control flow before a debugger identified one routine.

### Certified writer deadline classification

The 2026-09-18 benchmark refresh reached the typed
`CertifyError::WriterExhausted(ComputeError::Timeout)` result on four certified cells.
The measured runner mapped engine timeouts and verifier exhaustion to DNF, but
classified a writer-wrapped timeout as `ERROR`. The release runner now maps
this typed timeout to DNF. The measured record preserves its raw status. These
cells have no basis output and cause no correctness mismatch. They are resource
ceilings, not engine defects.

## Other fixed defects

- `SparseMatrix::image_basis` returned a basis of the row space, not the
  column space, and `SparseMatrix::row_echelon_form` inverted the pivot
  coefficient 1 once per eliminated row and cloned the pivot row once per
  eliminated row. `src/linalg.rs` is deleted; the matrix backend carried
  its own elimination until the F4 replacement removed the backend itself.
- `Felt` was a bare public `u64` whose `add`, `sub`, and `neg` assumed
  reduced operands with nothing to enforce it. The type lives in
  `src/ring/field.rs`, `Felt::new` reduces its argument, and
  `Felt::from_residue` states that its argument is already reduced. Every
  arithmetic method is crate-private. The current API exports the type as the
  coefficient a term of a prime-field polynomial carries, with
  `Felt::value` its only public method.
- The final interreduction ran outside every limit check. Both backends of
  that time called `reduced_groebner_basis_checked` or
  `reduced_groebner_basis_tracked` in `src/compute/interreduce.rs`, which
  tested the deadline and the memory budget as they worked. The F4 replacement
  removed the matrix backend; the classic backend still calls those functions,
  and the F4 engine runs its own final interreduction under the same limits, in
  `src/compute/f4/kernel.rs`.
- With the `csr` feature enabled, the `parallel` option was silently
  ignored. The `csr` feature is gone.
- A critical pair whose leading monomials had a least common multiple past
  exponent 65535 panicked inside `Monomial::mul`. Both backends of that
  time checked the pair's degree in `push_pair` before they built it and
  returned `ComputeError::DegreeLimit` instead (`src/compute/classic.rs`,
  `src/compute/matrix.rs`). This is a limit report on the input's degree,
  not exhaustion of a budget. The F4 replacement removed `src/compute/matrix.rs`; the
  classic backend still checks the pair's degree the same way, and the F4
  backend checks each exponent separately, since it holds exponents apart
  instead of one combined degree, and returns `ComputeError::ExponentLimit`.
- An exhausted F4 monomial table returns `ComputeError::TableFull`.
- The crate contains no unsafe code.

## Evidence

The default differential suite compares both engines with a criterion-free
Buchberger oracle. It checks:

- 100 deterministic systems over each of \(\mathbb F_2\), \(\mathbb F_3\),
  and \(\mathbb F_5\);
- 25 larger systems over \(\mathbb F_7\);
- 25 systems over \(\mathbb F_{32003}\);
- both counterexamples in every generator order;
- the mutation-derived rewriter regression.

The ignored release suite adds all \(55^3=166{,}375\) ordered triples of
small monomials and binomials over \(\mathbb F_2\), plus 1,000 degree-reversal
systems over \(\mathbb F_3\). `tests/f4_engine.rs` also compares F4 with
classic on the `eco-8` family under the benchmark modulus.

These tests compare complete reduced bases, including coefficients. They
are evidence, not a proof.

The comparison harness checks complete bases against Singular, msolve, and
Groebner.jl. The [CLI comparison](https://github.com/t0rsion/sylvester/blob/main/benchmarks/gb-comparison/records/2026-12-13-cli/REPORT.md)
covers Sylvester, Singular, and msolve over both coefficient domains.

## Certification boundary

Classic writes `sylv-gb-cert-v1`. F4 writes `sylv-gb-cert-v2`. Rational
certification writes `sylv-gb-cert-v3`. Each verifier implements its own
arithmetic, monomials, polynomials, decoder, and checks. Engine code does
not enter a verifier tree.

Acceptance establishes input membership, basis membership, Buchberger's
criterion, and reduced canonical form. It therefore establishes the unique
reduced Gröbner basis of the input ideal under `grevlex-v1`.

The verifier is trusted code. Its tests include malformed data, cap boundaries,
deadline boundaries, truncation, and byte mutation. It is not machine-checked.

## Open limits

- Engine correctness is empirical and theory-backed, not proven.
- Verifier correctness is not machine-checked.
- Memory budgets charge explicit data structures. They do not cap allocator
  metadata, fragmentation, thread stacks, or process RSS.
- Verification caps bound work and memory estimates. A deadline bounds wall
  time with fixed polling intervals.
- F4 certification costs more than raw F4 computation because the verifier
  uses isolated arithmetic. The benchmark record measures that cost.
- Performance claims apply only to the recorded inputs, tools, limits, and
  machine.
- Input may be inhomogeneous. The differential suite includes inhomogeneous
  systems. This remains empirical coverage.

## Extraction note

The archived artifact is source-diff comparable with the old workspace. Lock
file updates make it not byte-identical.
