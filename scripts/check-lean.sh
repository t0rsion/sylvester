#!/usr/bin/env bash
# Run with Lean and Mathlib on the search path. Pass the sylv binary as $1.
set -euo pipefail
sylv=${1:-sylv}
work=$(mktemp -d)
trap 'rm -r -- "$work"' EXIT
export LEAN_PATH="$work${LEAN_PATH:+:$LEAN_PATH}"

receipt() {
    local name=$1 claim=$2
    shift 2
    "$sylv" gb --in-format ms --threads 1 --out-format json |
        "$sylv" lean --claim "$claim" --namespace "$name" "$@" -o "$work/$name.lean"
    lean -DwarningAsError=true --root="$work" -o "$work/$name.olean" "$work/$name.lean"
}

receipt Circle points <<'EOF'
x,y
7
x^2+y^2+1,x*y+1
EOF
receipt Linear ideal --reduce 'x^2+y+1/3' <<'EOF'
x,y
0
3/5*x+3/5*y,-7/11*y
EOF

# A caller can choose a namespace that matches a generated theorem.
receipt span_eq ideal '--reduce=-1/2*x+2/3*y+1/7' <<'EOF'
x,y
0
3/5*x+3/5*y,-7/11*y
EOF

receipt UnitPoints points --max-points 9 <<'EOF'
x,y
3
1
EOF

receipt Large ideal --reduce 'x*y+1' <<'EOF'
x,y
2147483647
x^2+y^2+1,x*y+1
EOF

receipt Powers ideal --reduce 'x^2048-1' --reduce 'x^4096-1' <<'EOF'
x
7
x-1
EOF

receipt Product ideal --reduce 'x^65535*y^65534' <<'EOF'
x,y
7
x-1,y-2
EOF

cat > "$work/Reuse.lean" <<'EOF'
import Circle
import Linear
import Large
import Powers
import Product
import Mathlib.Algebra.Algebra.Rat
import Lean.Util.CollectAxioms

open Sylvester

example : ((2 : Fin 7) ^ 2 + 3 ^ 2 + 1 = 0 ∧ (2 : Fin 7) * 3 + 1 = 0) := by
  rw [Circle.solutions_iff]
  decide

example {K : Type*} [Field K] [CharZero K] (x y : K)
    (h : 3/5*x + 3/5*y = 0) (k : -(7/11)*y = 0) : x = 0 := by
  have result : (3/5*x + 3/5*y = 0 ∧ -(7/11)*y = 0) ↔ (x = 0 ∧ y = 0) := by
    simpa [Algebra.smul_def] using Linear.solutions_iff x y
  exact (result.mp ⟨h, k⟩).1

example (x y : ℚ) (h : 3/5*x + 3/5*y = 0) (k : -(7/11)*y = 0) :
    x ^ 2 + y + 1/3 = 1/3 := by
  simpa [Algebra.smul_def, h, k] using Linear.reduce_eq x y

example {R : Type*} [CommRing R] [CharP R 7] (x : R) (h : x + 6 = 0) :
    x ^ 2048 + 6 = 0 :=
  Powers.reduce_eq_1 x h

example {R : Type*} [CommRing R] [CharP R 7] (x : R) (h : x + 6 = 0) :
    x ^ 4096 + 6 = 0 :=
  Powers.reduce_eq_2 x h

example {R : Type*} [CommRing R] [CharP R 7] (x y : R)
    (h : x + 6 = 0 ∧ y + 5 = 0) : x ^ 65535 * y ^ 65534 = 4 :=
  Product.reduce_eq x y h

run_cmd do
  for decl in [``Circle.solutions_iff, ``Circle.basis_solutions_iff,
               ``Linear.span_eq, ``Linear.reduce_eq, ``Linear.solutions_iff,
               ``Large.span_eq, ``Large.reduce_eq,
               ``Powers.reduce_eq_1, ``Powers.reduce_eq_2, ``Product.reduce_eq] do
    let axioms ← Lean.collectAxioms decl
    Lean.logInfo m!"{decl} depends on {axioms}"
    for ax in axioms do
      unless [``propext, ``Classical.choice, ``Quot.sound].contains ax do
        throwError "{decl} uses an unexpected axiom {ax}"
EOF
lean -DwarningAsError=true --root="$work" "$work/Reuse.lean"

sed 's/(2, 3)/(2, 4)/' "$work/Circle.lean" > "$work/Wrong.lean"
if lean --root="$work" "$work/Wrong.lean" > "$work/rejection" 2>&1; then
    echo "Lean accepted a changed list of solutions" >&2
    exit 1
fi
grep -q "decide" "$work/rejection" || { cat "$work/rejection" >&2; exit 1; }

sed '/^theorem reduce_eq /,$s/= (0 : R) := by/= (1 : R) := by/' "$work/Large.lean" > "$work/Wrong.lean"
if lean --root="$work" "$work/Wrong.lean" > "$work/rejection" 2>&1; then
    echo "Lean accepted a changed remainder" >&2
    exit 1
fi
grep -qi "type mismatch" "$work/rejection" || { cat "$work/rejection" >&2; exit 1; }
