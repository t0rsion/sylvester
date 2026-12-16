# Computation record format

`sylv-result-v1` stores a polynomial system and its computed basis as JSON.
Verification requires a separate certificate check.

| Field | Meaning |
|---|---|
| `schema` | `sylv-result-v1` |
| `order` | `grevlex-v1` |
| `domain` | `{"kind":"prime_field","modulus":p}` or `{"kind":"rationals"}` |
| `variables` | Variable names in ring order |
| `input` | Original input polynomials as strings |
| `basis` | Claimed basis polynomials as strings |
| `claimed_provenance` | The producer's statement about the computation |
| `certificate` | Optional array of certificate bytes |

The provenance values are `unverified`, `supplied_basis`, `unchanged`,
`contains_input`, `equals_input`, and `certified`. Every value is an
untrusted claim on loading. Changing this field cannot establish a fact.

`unchanged`, `contains_input`, and `equals_input` apply to rational records.
`certified` requires attached certificate bytes. The prime-field verifier
accepts the `sylv-gb-cert-v1` and `sylv-gb-cert-v2` formats. The loader
leaves those bytes unchecked. For a rational record, the loader checks
that any attachment starts with the `sylv-gb-cert-v3` marker (`SYLVQB`,
then format 3). That marker establishes no claim about the polynomials.

`unchanged` establishes nothing about the input ideal. `contains_input`
claims a reduced Gröbner basis of an ideal containing the input ideal.
It does not claim equality. `equals_input` claims that the producer checked
equality. None of these values constitutes independent certification.

To recover prime-field certification, verify the attached bytes and compare
the certificate's modulus, variable count, input, and basis with the record.
Variable names are local labels; their order fixes the coordinates.
`ResultEnvelope::verify_prime` performs the verification and comparison.
It applies both the caller's verifier caps and the operation budget.

For a rational record, `ResultEnvelope::verify_rational` runs the isolated
`sylv-gb-cert-v3` verifier and compares the certificate's variable count,
input, and basis with the record, term by term. It applies the same caps and
budget. Acceptance establishes that the certificate's input and basis
generate the same ideal over `Q` and that the basis is its reduced Gröbner
basis. The comparison shows that the record states those lists. For affine
input, `docs/certificate-v3.md` section 12 gives the statement. Variable names
are local labels, as for prime-field records.

To query a verified basis in Rust, pass the verifier's result and a
`Budget` to `PolynomialRing::import_verified`. The ring supplies names by
position. Its variable count and, over a prime field, its modulus must
match. The method returns the ordered input as an `Ideal` and the reduced
`GroebnerBasis`. A rational basis imported this way has no lift report.
In Python, `record.verify_prime().basis` and
`record.verify_rational().basis` support the same basis queries.

`ResultEnvelope::from_prime` attaches optional raw bytes with an
`unverified` claim. `from_certified` and `from_certified_rational` compare
the supplied generators with the input retained by the certified value.
The order, duplicates, and zero polynomials must match. The constructors
reuse the independent verification that produced that value. Reading
the resulting JSON grants no such verification.

An exact library check tests the reduced basis conditions and both ideal
inclusions. `ResultEnvelope::check_prime` and `check_rational` return the
input, basis, and origin cofactors in an `EqualityCheck<D>`. `from_checked_rational`
records those two polynomial lists with an `equals_input` claim.
Neither check produces an independent certificate.

The [query reports](https://github.com/t0rsion/sylvester/blob/main/crates/sylvester-cli/README.md#json-query-reports)
omit the original system. A query on a supplied basis describes the ideal it
generates. Use `--check-equality` to check equality with the input ideal or
`--verify-certificate` to establish it from the attached certificate. The
`points` report compares both lists on every assignment
over the prime field. Equal solution sets do not establish ideal equality.
For an [on-demand Lean proof](lean-receipts.md), save a `sylv-result-v1`
record with `sylv gb SYSTEM -o result.json`.

Loading checks the schema, monomial order, and ring metadata. Polynomial
strings remain data until a caller parses them under a budget. Checking a
loaded basis with `GroebnerBasis::from_polynomials` establishes properties
of the ideal it generates. That check alone leaves equality with the
original input ideal open.

The record and its domain must be JSON objects with named fields. The
reader rejects unknown or duplicate fields, including a `modulus` on a
rational domain. Read and write operations take a budget. The codec reads
and writes bounded chunks. It polls cancellation and the deadline between
chunks. The deadline covers accounting, codec work, and header checks.
Memory estimates cover JSON storage. They do not cap process memory.
