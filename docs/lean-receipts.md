# From a computation to a Lean proof

Save the computation once with `sylv gb system.ms -o result.json`.
A mathematician or a proof agent can request a Lean module later with
`sylv lean`. The JSON record carries the equations, the variable order,
and the basis. Ordinary computations require no Lean installation.

Sylvester accepts up to 256 variables and individual exponents up to
65,535. For a prime field, the modulus must be a prime at most `2^31 - 1`.
Point classification has a separate limit on the number of assignments.

To build `sylv` from a checkout, run
`cargo install --locked --path crates/sylvester-cli` in the repository root.

## Choose a statement

| Request | Theorems under `Sylvester.NAME` | Scope |
| --- | --- | --- |
| `--claim points` | `solutions_iff`, `basis_solutions_iff` | The input and basis each have exactly the listed solutions in `Fin p`. |
| `--claim ideal` (default) | `mem_iff`, `span_eq`, `solutions_iff` | The two lists generate the same ideal and have the same solutions. |
| `--reduce EXPR` | All ideal theorems, plus `reduce_mem` and `reduce_eq` | The expression agrees with its remainder modulo any ideal containing the input, hence on every solution. |

The point claim enumerates all `p^n` assignments in a prime field. The
default `--max-points 4096` limits the grid size, including nonsolutions.
Equal point sets can come from different ideals. For instance, `x` and
`x^2` vanish at the same points over a field.

The ideal claim checks both inclusions and computes exact cofactors from
the saved polynomials. This can cost more than computing the basis. A
heuristic rational candidate can fail the check. Use `--reduce` with
the ideal claim.

The ideal and reduction theorems apply in any commutative ring of
characteristic `p` for prime-field records, or any commutative
`ℚ`-algebra for rational records. For these claims the Rust exporter
checks that the saved basis is a reduced Gröbner basis. A nonzero
remainder alone gives no Lean proof of nonmembership.

Loading checks the record header and the v3 marker on any attached rational
certificate. The exporter builds the proof from the saved polynomials.
It does not use the provenance claim or the certificate as evidence.
**Run Lean only after export succeeds.** A failed export can leave
an older proof at the output path. Keep the JSON record and the export command
with the proof so an agent can regenerate it.

The generated theorems do not prove the Gröbner property. To check
a Gröbner basis certificate against the original system, save a certified
record and run `sylv verify result.json --against system.ms`.

`--timeout` and `--memory` bound the export. Large proofs may exceed
Lean's separate elaboration budget. For a heartbeat or recursion depth
error, adjust `set_option maxHeartbeats` or `set_option maxRecDepth` in
the generated module and check it again.

## Prove a classification and a consequence

Over the field with five elements, suppose `x + y = 3` and `x*y = 2`.
Which ordered pairs solve the system? What is `x^3 + y^3` on those pairs?

In a Mathlib project, save the system in msolve format and compute the
basis. The second line of the file gives the characteristic.

```sh
printf 'x,y\n5\nx+y-3,x*y-2\n' > pairs.ms
sylv gb pairs.ms -o pairs.json
sylv points pairs.json --json
sylv normal-form --basis pairs.json --poly 'x^3+y^3' --check-equality --json
```

The `sylv-points-v1` report lists `[[1,2],[2,1]]` in `points`. The
`variables` array names the coordinates in order. The query checks the
input and basis on the whole grid and rejects any disagreement.

The division returns a `sylv-normal-form-v1` report. An agent can check
`equality_checked` and read the exact remainder from `remainder`. Here the
values are `true` and `"4"`. Request the classification and the reduction
from the same record.

```sh
sylv lean pairs.json --claim points --namespace Pairs -o Pairs.lean
sylv lean pairs.json --reduce 'x^3+y^3' --namespace Cubes -o Cubes.lean
```

Use a different namespace for each receipt imported into a proof. The
default is `Sylvester.Receipt`. The name after `--namespace` starts with
an ASCII letter and contains only ASCII letters, digits, and underscores.
The formal arguments `x1`, `x2`, ... follow the record's variable order.
An unused argument keeps its position and takes a name such as `_x2`.

Save this proof as `UsePairs.lean`. The input equations in the receipts
use residues between zero and four. The first two rewrites put the
hypotheses in that form.

```lean
import Pairs
import Cubes
import Mathlib.Data.ZMod.Basic

#check Sylvester.Pairs.solutions_iff
#check Sylvester.Cubes.reduce_eq

theorem classify_and_evaluate (x y : ZMod 5)
    (hsum : x + y = 3) (hprod : x * y = 2) :
    ((x, y) = (1, 2) ∨ (x, y) = (2, 1)) ∧ x ^ 3 + y ^ 3 = 4 := by
  have h : x + y + 2 = 0 ∧ x * y + 3 = 0 := by
    constructor
    · rw [hsum]
      decide
    · rw [hprod]
      decide
  constructor
  · have hp := (Sylvester.Pairs.solutions_iff x y).mp h
    simpa only [Sylvester.Pairs.solutions, List.mem_cons, List.not_mem_nil,
      or_false] using! hp
  · exact Sylvester.Cubes.reduce_eq (R := ZMod 5) x y h

#print axioms classify_and_evaluate
```

Compile both modules and check the proof from the same directory.

```sh
lake env sh -c '
  set -eu
  export LEAN_PATH="$PWD${LEAN_PATH:+:$LEAN_PATH}"
  lean -DwarningAsError=true -o Pairs.olean Pairs.lean
  lean -DwarningAsError=true -o Cubes.olean Cubes.lean
  lean -DwarningAsError=true UsePairs.lean
'
```

The point receipt alone uses Lean's `Init` library. The ideal receipt and
the example above require Mathlib. The examples were checked with Lean
`4.36.0` and Mathlib commit `fc4f59e577feb1a4956671bc04ac18aaaf8cd842`.

## Reuse the ideal proof

To prove several consequences of the same computation, repeat `--reduce`.
The exporter checks ideal equality once and writes one module.

```sh
sylv lean pairs.json --namespace Sums -o Sums.lean \
  --reduce 'x^2+y^2' --reduce 'x^3+y^3'
```

The first expression gives `Sylvester.Sums.reduce_mem_1` and
`Sylvester.Sums.reduce_eq_1`. The second gives `reduce_mem_2` and
`reduce_eq_2`. A single expression keeps the unnumbered names.
In Python use `record.lean_receipt(namespace="Sums", reduce=["x^2+y^2", "x^3+y^3"])`.
In Rust use `LeanClaim::Reductions(&["x^2+y^2", "x^3+y^3"])`.

Pass coordinates positionally, in the record's variable order. An unused
coordinate keeps its position. Its binder can be `_x2` in one theorem
and `x2` in another.

For large powers, the exporter can prove intermediate identities by
repeated squaring modulo the basis. For example, with generators
`x - 1` and `y - 2` over `F_7`, the query `x^65535 * y^65534` gives
remainder `4`. The proof uses both power calculations. Large intermediate
remainders can still exhaust the export budget.

## Use the record from Python or Rust

```python
from pathlib import Path

from sylvester import ResultEnvelope

record = ResultEnvelope.from_json(Path("pairs.json").read_bytes())
source = record.lean_receipt(namespace="Cubes", reduce="x^3+y^3")
Path("Cubes.lean").write_text(source, encoding="utf-8")
```

The Rust API produces the same module.

```rust
use std::fs;
use sylvester::{Budget, LeanClaim, LeanOptions, ResultEnvelope};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let bytes = fs::read("pairs.json")?;
    let record = ResultEnvelope::from_json(&bytes, Budget::new())?;
    let options = LeanOptions {
        namespace: "Cubes",
        claim: LeanClaim::Reductions(&["x^3+y^3"]),
    };
    fs::write("Cubes.lean", record.lean_receipt(options, Budget::new())?)?;
    Ok(())
}
```

## Reuse a rational calculation

Rational receipts express coefficients by scalar multiplication. To use
ordinary fractions in a characteristic-zero field, import
`Mathlib.Algebra.Algebra.Rat` and simplify with `Algebra.smul_def`.

```sh
printf 'x,y\n0\n3/5*x+3/5*y,-7/11*y\n' > linear.ms
sylv gb linear.ms -o linear.json
sylv lean linear.json --namespace Linear -o Linear.lean
```

After compiling `Linear.lean`, import it in the proof.

```lean
import Linear
import Mathlib.Algebra.Algebra.Rat

example {K : Type*} [Field K] [CharZero K] (x y : K)
    (h : 3/5*x + 3/5*y = 0) (k : -(7/11)*y = 0) : x = 0 := by
  have result : (3/5*x + 3/5*y = 0 ∧ -(7/11)*y = 0) ↔ (x = 0 ∧ y = 0) := by
    simpa [Algebra.smul_def] using Sylvester.Linear.solutions_iff x y
  exact (result.mp ⟨h, k⟩).1
```
