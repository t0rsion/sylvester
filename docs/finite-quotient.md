# Finite quotient algebras

A reduced Gröbner basis defines a finite quotient when its leading monomial
ideal contains a pure power of every variable. `GroebnerBasis.finite_quotient`
checks this condition and stores the standard monomials.

`FiniteQuotient.standard_monomials` lists exponent vectors in ascending
grevlex order. `FiniteQuotient.dimension` counts those vectors.
The quotient also reduces residues, returns their coordinates, and builds
multiplication matrices. Operations that compute or allocate accept
`timeout` and `memory_limit` keywords.

## A verified quotient over a prime field

The certificate path is available over `F_p`. This example uses the
structured SymPy adapter to build the input. The adapter keeps the explicit
generator order and the exact `GF(p)` domain. If SymPy is missing, run
`python -m pip install 'sympy>=1.14,<2'` in the Sylvester environment.

```python
import sympy as sp
import sylvester
from sylvester.sympy import from_sympy, to_sympy

p = 101
ring = sylvester.PolynomialRing.prime_field(p, ["x", "y"])
x_sym, y_sym = sp.symbols("x y")


def prime(expr):
    return from_sympy(sp.Poly(expr, x_sym, y_sym, modulus=p), ring)


x = prime(x_sym)
y = prime(y_sym)
ideal = ring.ideal([prime(x_sym**2), prime(y_sym**2)])

certified = ideal.groebner_basis_certified()
basis = certified.basis
verified = sylvester.verify(certified.certificate)
assert verified.modulus == p
assert to_sympy(x) == sp.Poly(x_sym, x_sym, y_sym, modulus=p)

quotient = basis.finite_quotient()
assert quotient.dimension == 4
assert {tuple(exponents) for exponents in quotient.standard_monomials} == {
    (0, 0),
    (1, 0),
    (0, 1),
    (1, 1),
}
```

The four standard monomials are `1`, `y`, `x`, and `x*y`. The quotient
relation `x^2 = y^2 = 0` reduces higher powers. `reduce` returns a polynomial
residue, and `coordinates` follows the standard monomial list.

```python
residue = quotient.reduce(prime(x_sym**3 + x_sym*y_sym + 1))
assert residue == prime(x_sym*y_sym + 1)
coordinates = quotient.coordinates(residue)
assert len(coordinates) == quotient.dimension
```

## Nilpotents separate characteristic and minimal polynomials

The multiplication operator for `x` acts on a four-dimensional space. It is
nilpotent and satisfies `x^2 = 0`, while `x` itself is nonzero. Its minimal
polynomial is therefore `t^2`. The characteristic polynomial records the
whole four-dimensional operator and is `t^4`.

```python
matrix = quotient.multiplication_matrix(x)
assert matrix.dimension == 4

characteristic = quotient.characteristic_polynomial(x)
minimal = quotient.minimal_polynomial(x)
assert str(characteristic) == "t^4"
assert str(minimal) == "t^2"
```

The matrix columns follow `quotient.standard_monomials`. `characteristic_polynomial`
and `minimal_polynomial` take the residue class represented by a polynomial.

## Rational computations carry a caveat

The rational driver is multimodular and heuristic. Its result carries no
certificate unless you certify it with `certify_basis` or
`groebner_basis_certified`. A `contains_input` lift record establishes that the returned basis is
the reduced Gröbner basis of an ideal containing the input ideal. It does not
establish equality with the input ideal.

The following small system has an exact rational minimal polynomial for
multiplication by `x`.

```python
qring = sylvester.PolynomialRing.rationals(["x", "y"])
qx_sym, qy_sym = sp.symbols("x y")


def rational(expr):
    return from_sympy(sp.Poly(expr, qx_sym, qy_sym, domain=sp.QQ), qring)


qideal = qring.ideal(
    [
        rational(qx_sym**2 + qy_sym**2 - 1),
        rational(4*qx_sym*qy_sym - 1),
    ]
)
qbasis = qideal.groebner_basis(stop="contains_input")
qquotient = qbasis.finite_quotient()
qminimal = qquotient.minimal_polynomial(rational(qx_sym))

assert str(qminimal) == "t^4 - t^2 + 1/16"
assert qbasis.lift()["established"] == "contains_input"

checked = qideal.check_basis_equality(
    qbasis,
    timeout=10.0,
    memory_limit=64 * 1024 * 1024,
)
assert checked.input.generators == qideal.generators
assert [str(value) for value in checked.basis] == [str(value) for value in qbasis]
```

`ideal.check_basis_equality(basis, timeout=..., memory_limit=...)`
checks both ideal inclusions over either coefficient domain. The returned
`EqualityCheck` retains the input, basis, and origin cofactors.
Independent certificates use a separate verifier for each contract.

## Express all variables in one parameter

For a quotient of dimension `n`, `parametrize(a)` tests whether
`1, a, ..., a^(n-1)` span the quotient. If they do, the result gives
the minimal polynomial of `a` and one polynomial per variable, in ring
order. Each coefficient list starts with the constant term.

```python
import sylvester

ring = sylvester.PolynomialRing.prime_field(5, ["x", "y"])
x, y = ring.gens
basis = ring.ideal([x + y - 3, x * y - 2]).groebner_basis()
quotient = basis.finite_quotient()
shape = quotient.parametrize(x)
assert shape.minimal_polynomial.coefficients == [2, 2, 1]
assert [p.coefficients for p in shape.variable_polynomials] == [[0, 1], [3, 4]]
assert quotient.parametrize(x + y) is None
```

Here `x = t`, `y = 3 - t`, and `t^2 + 2*t + 2 = 0` over `F_5`.
The powers of the constant `x + y` span only the constants.
For the [saved example](../README.md), verify the certificate with
`sylv quotient pairs.json --from-basis --verify-certificate --parametrize x --json`.

The computation uses exact linear algebra on the successive powers of
the parameter. Its dense working space can grow quadratically in `n`.
It works over prime fields and the rationals, including quotients with
nilpotents. It computes no roots. The identities hold modulo the supplied
basis. To relate them to the input ideal, check ideal equality.

## SymPy conversion limits

`from_sympy` accepts a `sympy.Poly` over `QQ`, `ZZ`, or a prime `GF(p)`.
`ZZ` maps to exact rational coefficients. A rational coefficient can map to
an explicit prime ring when its denominator has an inverse modulo that prime.
The adapter rejects inexact, expression, composite finite-field, and
extension domains.

The SymPy generator list gives the variable order. With an explicit Sylvester
ring, names and order must match exactly. Symbols with assumptions are
rejected because Sylvester variables carry names only. The adapter converts
terms and coefficients directly. It does not evaluate expression strings or
translate Gröbner orders.
