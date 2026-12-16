# State and trust boundaries

A computation can produce a basis, an exact equality check, a certificate,
or a Lean module. Each has a different consumer and a different claim.

| Value | What the consumer can conclude |
| --- | --- |
| Prime-field engine output | The engine returned a candidate. Tests compare both engines with independent oracles. |
| Rational lift, `Unchanged` | The candidate stopped changing. This establishes nothing about the input ideal. |
| Rational lift, `ContainsInput` | The reduced basis generates an ideal containing the input ideal. |
| `EqualityCheck<D>` | The library checked the reduced basis and both ideal inclusions. |
| Accepted v1, v2, or v3 certificate | The isolated verifier checked the reduced basis and ideal equality for the ordered input in the bytes. |
| Loaded `ResultEnvelope` | The schema and ring metadata passed validation. The polynomial strings and provenance are still claims. |
| Lean module accepted by Lean | The named theorems hold. None of the receipts proves the Gröbner property. |

## Prime-field engines

[Classic F5](../src/compute/classic.rs) orders critical pairs by signature.
Zero reductions add syzygy rules. The engine discards signature-redundant
rows and inserts the remaining nonzero rows.
`Track` selects whether reductions carry origin cofactors. Both paths use
the same pair decisions. Interreduction preserves the origins when a v1
certificate needs them.

An [F4 run](../src/compute/f4/mod.rs) selects a lane width, interns the
generators, and normalizes the seeds. The ordered seed sources preserve
the original generator indices across zeros and duplicates. The trace
uses that mapping too.

1. Select pairs of lowest degree. Close the symbolic rows under reduction.
2. Build the column order and reduce the matrix. Install pivots in the
   prescribed order, including after parallel row reduction.
3. Insert the surviving pivots and update the pair queue. Stop on a unit
   or an empty queue. Return the unit or empty basis directly. Otherwise
   interreduce the live basis before conversion.

A batch can split before insertion. If reduction has already emitted trace
events, the writer cannot roll them back. A lane overflow discards the run
and restarts from the generators at a wider width. Exhausting the public
exponent width returns a limit error. See the [F4 design](f4-design.md).

Two invariants rely on local ownership. A `MonomialId` indexes one table.
Clearing a batch table invalidates its IDs. The basis table lasts for one
lane attempt. Matrix rows borrow coefficients from a basis element until a
reduction changes them. The basis must remain live through output conversion.

## Recording and replay

The [v2 recorder](../src/cert/v2/record.rs) depends on the order of
[trace callbacks](../src/compute/f4/trace.rs). The trait does not encode
that order.

1. `seeded` normalizes the selected inputs in input order, then binds
   their nodes in basis insertion order.
2. `rows` binds the current batch. `start` opens a row. Each `step`
   adds a scaled pivot, and `scale` sets the final normalization.
3. `end(None)` discards a zero row. `end(Some(slot))` binds the new
   node to the pivot slot. Sorting pivots changes the slot map.
4. `returned` resolves the output nodes in basis order. The first
   recording fault stops further recording and survives a lane restart.

The [verifier](../src/verify/v2/replay.rs) reads the resulting graph
independently. A source must precede its consumer. A node's declared
use count goes down with each reference. Reaching zero releases its
value. An extra reference or an unused count rejects the trace.

## Rational lifting

The [driver](../src/compute/modular/mod.rs) clears denominators and runs a
wave of primes. A worker can finish early. Only the next prime in sequence
can change the vote. A private cancellation flag stops the discarded
suffix of a wave. Those primes contribute no votes. Caller cancellation
stops the computation and maps to `ComputeError::Timeout` at the Rust API.

| Transition | State retained |
| --- | --- |
| Consume a prime | Its basis and the vote for its ordered list of leading monomials. |
| Change the winning list | Keep all votes. Drop the candidate and rebuild the CRT accumulator from matching runs in prime order. |
| Confirm a candidate | A prior bounded lift that agrees modulo the new prime has the same unique reconstruction. Otherwise attempt a fresh lift. |
| Exhaust a worker's share | Join the wave, then retry that prime alone. |
| Exhaust the fold budget with outstanding workers | Join the wave and rebuild from the recorded votes. The last prime already has a vote. |
| Reach the requested confirmation count | Return under `Unchanged`, or check T1 and T2 under `ContainsInput`. A failed check marks the candidate rejected. |

The retained runs suffice to rebuild an evicted accumulator. A retry must
distinguish a failed worker from a failed fold. Repeating a successful fold
would multiply the CRT modulus by the same prime twice.

The candidate and accumulator have separate lifetimes. A rejected
candidate can outlive the accumulator. An agreeing prime can increment
its confirmation count, but the driver cannot return that candidate.
A different lift starts a new count. Retaining losing runs allows a
category to regain the lead. It also makes their memory cost grow with
the number of primes consumed.

An [F4 schedule](../src/compute/f4/schedule.rs) belongs to one cleared
system. Each prime image can lose terms but cannot gain them. Reuse
requires full support, matching normalized seed sources, and matching
ordered pivot supports for the preceding batches. A mismatch disables
reuse for the remaining batches. The schedule carries no independent
identity for the ring or the system. It stays inside one driver run.
Memory-limited runs and certificate writers do not use it.

## Checking an answer

The [exact check](../src/equality.rs) validates the proposed basis and
reduces the original generators against it. It then tracks origins while
building a basis from the generators. If a prefix covers all candidate
leading monomials, it can skip the remaining origin rows. Cofactor
columns still follow the full input list, including zeros and duplicates.
The check multiplies the cofactors back out before accepting.

Certificate verification follows a separate path.

- [v1](certificate-v1.md) checks explicit cofactor identities.
- [v2](certificate-v2.md) replays a trace and checks pair witnesses.
  A chain witness depends on two other pairs. The verifier
  checks dependencies first and rejects a cycle.
- [v3](certificate-v3.md) checks rational obligations and calls the
  prime-field verifier on the embedded v2 bytes. Affine input requires a
  homogeneous auxiliary basis. A failed auxiliary check can leave the
  original question open.

A fresh certified value retains its matched input. Saving that value
reuses the match. Crossing a file boundary loses that evidence. The
[record verifier](../src/result/verification.rs) checks the bytes again
and compares both decoded lists, including generator order and zeros.
Raw certificates encode variable positions. Only a record or a separate
system supplies their names. Use `sylv verify CERT --against INPUT` to check the
certificate input against another file.

[Lean export](lean-receipts.md) starts from the saved polynomials. A point
claim compares solution sets on the full finite grid. An ideal claim
reconstructs both sets of cofactors. A reduction also records a congruence
modulo the ideal. Large powers can use a chain of small reductions.
Checking the emitted module is a separate operation.

## Derived quantities

The [Hilbert recursion](../src/hilbert.rs) uses an explicit stack.
`Step::Down` expands a minimal monomial ideal or reuses a memoized series.
`Step::Up` resumes a pending parent. The left branch retains a colon
ideal. The right branch retains the first series. The stack and memo
table both contribute to the memory estimate.

A [finite quotient](finite-quotient.md) orders its standard monomials
once. Every coordinate vector and multiplication column uses that order.
The [spectral routines](../src/quotient/spectra.rs) build cyclic subspaces
from the columns. Over the rationals, the integral path clears the matrix
content and reconstructs coefficients under explicit bounds. Its stopping
test is independent of the heuristic used for rational Gröbner bases.

The [quotient budget](../src/quotient/linear.rs) counts each nested
operation against the parent's live bytes. A child can release its
temporary vectors. Its caller must still charge any returned values it
keeps. For example, scattering a remainder into a coordinate vector
moves its coefficients. Their storage stays live until the vector drops.

## Resource and output boundaries

- A nested computation inherits the deadline and cancellation flags.
  Its memory allowance excludes data the parent still holds. An output
  buffer counts while its source remains live. Transferring ownership
  requires transferring that charge once.
- The estimates cover tracked allocations. Classic charges some vectors
  by length. The v2 recorder charges nodes and steps, and its index maps
  can grow separately. Spare capacity in those buffers and integer limbs
  can exceed the estimates. Allocator metadata, thread stacks, and
  process memory have no combined cap. A verifier cap stop leaves the
  certificate undecided.
- The [CLI](https://github.com/t0rsion/sylvester/blob/main/crates/sylvester-cli/src/format/mod.rs) selects
  `List::Input` or `List::Basis` from one owned record. An equality check
  takes ownership of the record. A plain basis query checks the supplied
  basis in its own ring.
- [File output](https://github.com/t0rsion/sylvester/blob/main/crates/sylvester-cli/src/output.rs) stages both files
  before publishing a certificate and its result. Each rename is atomic.
  Failure of the second rename can leave the certificate published.
  A stream can contain a prefix after a write error. Deadline checks
  between chunks cannot interrupt a blocked system call.
- The [Python worker](https://github.com/t0rsion/sylvester/blob/main/crates/sylvester-py/src/lib.rs) releases the GIL
  while the caller waits. A Python signal requests cancellation. The
  caller waits for the worker to stop before propagating the signal.
