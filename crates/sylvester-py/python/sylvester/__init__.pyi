from collections.abc import Iterator, Sequence
from fractions import Fraction
from typing import Literal, overload

__version__: str

Coefficient = int | Fraction
CoefficientInput = Coefficient | tuple[int, int]
TermInput = tuple[CoefficientInput, Sequence[int]]
Backend = Literal["f4", "classic"]
Stop = Literal["unchanged", "contains_input"]

class SylvesterError(Exception): ...
class RingError(SylvesterError, ValueError): ...
class ParseError(SylvesterError, ValueError): ...

class BasisError(SylvesterError, ValueError):
    """A list the checked constructor rejected.

    Every instance carries all three attributes. `index` names the one
    element that failed a shape check, and `left` and `right` name the
    index pair whose S-polynomial did not reduce to zero. The attributes
    the failure does not name are None.
    """

    index: int | None
    left: int | None
    right: int | None

class CertificateInvalid(SylvesterError, ValueError):
    """The verifier rejected certificate bytes.

    Over Q, `Ideal.certify_basis` raises it when the verifier rejects the
    certificate written for the candidate on a finding that refutes it: the
    candidate is not the reduced Gröbner basis of the ideal. A rejection
    that only a defect of sylvester explains raises `InternalDefect`.
    """

class BudgetExhausted(SylvesterError, RuntimeError): ...
class Timeout(BudgetExhausted): ...
class MemoryLimitExceeded(BudgetExhausted): ...

class LimitExceeded(SylvesterError, RuntimeError):
    """The computation reached a limit of this release.

    `Timeout` and `MemoryLimitExceeded` report exhaustion. This class
    reports a limit: an exponent or degree width, a full monomial table, an
    exhausted prime sequence, or a verifier cap. `limit` carries the bound
    where the limit names one. A certificate cap stop also sets `cap`, the
    name of the cap. The writer and the verifier both raise such a stop, so
    `cap` does not say which one stopped. Both are None when the limit does
    not name them.
    """

    limit: int | None
    cap: str | None

class InternalDefect(SylvesterError, RuntimeError): ...

class Inconclusive(SylvesterError, RuntimeError):
    """The call could not confirm the candidate. This is not a refutation.

    `reason` is "primes" when no tried prime confirmed the candidate, and
    `primes` lists the primes the call tried, in order. `reason` is
    "auxiliary" when the verifier rejected the auxiliary basis the call
    computed for a kind 1 certificate, and `primes` is empty.
    """

    reason: Literal["primes", "auxiliary"]
    primes: list[int]

class PolynomialRing:
    @staticmethod
    def prime_field(p: int, variables: Sequence[str]) -> PolynomialRing: ...
    @staticmethod
    def rationals(variables: Sequence[str]) -> PolynomialRing: ...
    @property
    def modulus(self) -> int | None: ...
    @property
    def variables(self) -> list[str]: ...
    @property
    def gens(self) -> list[Polynomial]: ...
    @property
    def zero(self) -> Polynomial: ...
    @property
    def one(self) -> Polynomial: ...
    def parse(
        self,
        text: str,
        *,
        timeout: float | None = None,
        memory_limit: int | None = None,
    ) -> Polynomial: ...
    def polynomial(self, terms: Sequence[TermInput]) -> Polynomial: ...
    def ideal(self, generators: Sequence[Polynomial]) -> Ideal: ...
    def __eq__(self, other: object) -> bool: ...
    def __hash__(self) -> int: ...

class Polynomial:
    def terms(self) -> list[tuple[Coefficient, list[int]]]: ...
    def degree(self) -> int | None: ...
    def is_zero(self) -> bool: ...
    @property
    def ring(self) -> PolynomialRing: ...
    def __str__(self) -> str: ...
    def __eq__(self, other: object) -> bool: ...
    def __hash__(self) -> int: ...
    def add(
        self,
        other: Polynomial | CoefficientInput,
        *,
        timeout: float | None = None,
        memory_limit: int | None = None,
    ) -> Polynomial: ...
    def sub(
        self,
        other: Polynomial | CoefficientInput,
        *,
        timeout: float | None = None,
        memory_limit: int | None = None,
    ) -> Polynomial: ...
    def mul(
        self,
        other: Polynomial | CoefficientInput,
        *,
        timeout: float | None = None,
        memory_limit: int | None = None,
    ) -> Polynomial: ...
    def neg(
        self,
        *,
        timeout: float | None = None,
        memory_limit: int | None = None,
    ) -> Polynomial: ...
    def pow(
        self,
        exponent: int,
        *,
        timeout: float | None = None,
        memory_limit: int | None = None,
    ) -> Polynomial: ...
    def __add__(self, other: Polynomial | CoefficientInput) -> Polynomial: ...
    def __radd__(self, other: CoefficientInput) -> Polynomial: ...
    def __sub__(self, other: Polynomial | CoefficientInput) -> Polynomial: ...
    def __rsub__(self, other: CoefficientInput) -> Polynomial: ...
    def __mul__(self, other: Polynomial | CoefficientInput) -> Polynomial: ...
    def __rmul__(self, other: CoefficientInput) -> Polynomial: ...
    def __neg__(self) -> Polynomial: ...
    def __pow__(self, exponent: int, modulo: object = None) -> Polynomial: ...

class Ideal:
    @property
    def generators(self) -> list[Polynomial]: ...
    @property
    def ring(self) -> PolynomialRing: ...
    def has_homogeneous_generators(self) -> bool: ...
    def groebner_basis(
        self,
        *,
        backend: Backend | None = None,
        timeout: float | None = None,
        memory_limit: int | None = None,
        threads: int | None = None,
        stop: Stop | None = None,
        extra_primes: int | None = None,
    ) -> GroebnerBasis: ...
    def groebner_basis_with_report(
        self,
        *,
        backend: Backend | None = None,
        timeout: float | None = None,
        memory_limit: int | None = None,
        threads: int | None = None,
        stop: Stop | None = None,
        extra_primes: int | None = None,
    ) -> tuple[GroebnerBasis, ComputeReport]: ...
    def groebner_basis_certified(
        self,
        *,
        backend: Backend | None = None,
        timeout: float | None = None,
        memory_limit: int | None = None,
        threads: int | None = None,
        stop: Stop | None = None,
        extra_primes: int | None = None,
    ) -> CertifiedGroebnerBasis | CertifiedRationalBasis:
        """Compute and certify the reduced basis.

        A prime-field ideal returns a `CertifiedGroebnerBasis` and a
        rational ideal returns a `CertifiedRationalBasis` with a
        `sylv-gb-cert-v3` certificate. Over Q the multimodular driver is a
        heuristic, and the call certifies its output. `stop` and
        `extra_primes` configure that driver and raise ValueError over a
        prime field.
        """
    def certify_basis(
        self,
        basis: GroebnerBasis,
        *,
        backend: Backend | None = None,
        timeout: float | None = None,
        memory_limit: int | None = None,
        threads: int | None = None,
        stop: Stop | None = None,
        extra_primes: int | None = None,
    ) -> CertifiedRationalBasis:
        """Certify that a rational candidate is the reduced basis.

        The isolated verifier accepts a certificate that establishes the
        generators and the candidate generate the same ideal of
        Q[x_1, ..., x_n], and the candidate is the reduced Gröbner basis of
        that ideal under grevlex. The call does not certify the engine that
        produced the candidate. `Inconclusive` does not show the candidate
        is wrong. For kind 1, the divisibility check at each prime runs
        against the auxiliary basis of the homogenized generators, and
        `Inconclusive` also reports a rejected auxiliary basis.
        `CertificateInvalid` shows the candidate is not the reduced basis.
        `InternalDefect` reports a rejection that only a defect of the
        writer or the prime leg explains. `Timeout` and
        `MemoryLimitExceeded` report exhaustion. `LimitExceeded` reports a
        limit, including a verifier cap stop. Prime-field ideals raise
        ValueError.
        """
    def check_basis_equality(
        self,
        basis: GroebnerBasis,
        *,
        timeout: float | None = None,
        memory_limit: int | None = None,
    ) -> RationalEqualityCheck: ...

class GroebnerBasis:
    """A reduced Gröbner basis under grevlex.

    The value is a sequence: `len`, indexing with negative indices and
    slices, and iteration all work on it. There is no `__contains__`, so
    `f in basis` iterates and compares: it asks whether `f` is one of the
    listed polynomials. `basis.contains(f)` is the ideal membership test.
    """

    @staticmethod
    def from_polynomials(
        ring: PolynomialRing,
        polynomials: Sequence[Polynomial],
        *,
        timeout: float | None = None,
        memory_limit: int | None = None,
    ) -> GroebnerBasis: ...
    @property
    def ring(self) -> PolynomialRing: ...
    def normal_form(
        self,
        f: Polynomial,
        *,
        timeout: float | None = None,
        memory_limit: int | None = None,
    ) -> Polynomial: ...
    def is_zero_dimensional(self) -> bool: ...
    def finite_quotient(
        self, *, timeout: float | None = None, memory_limit: int | None = None
    ) -> FiniteQuotient: ...
    def divide(
        self,
        f: Polynomial,
        *,
        timeout: float | None = None,
        memory_limit: int | None = None,
    ) -> tuple[list[Polynomial], Polynomial]: ...
    def divmod(
        self,
        f: Polynomial,
        *,
        timeout: float | None = None,
        memory_limit: int | None = None,
    ) -> tuple[list[Polynomial], Polynomial]: ...
    def contains(
        self,
        f: Polynomial,
        *,
        timeout: float | None = None,
        memory_limit: int | None = None,
    ) -> bool:
        """Report whether f belongs to the ideal this basis generates.

        The answer is about the ideal this basis generates, which is not
        always the ideal the caller started from. Over Q,
        lift()["established"] says what relates the two. Under
        "unchanged" neither answer is established for the input ideal.
        Under "contains_input" the ideal of this basis contains the input
        ideal, so False holds for the input ideal as well, and True does
        not.
        """
    def hilbert_series(
        self, *, timeout: float | None = None, memory_limit: int | None = None
    ) -> HilbertSeries:
        """The Hilbert series of the quotient by the leading monomial ideal
        of this basis.

        Over Q the series is of the ideal this basis generates. Under
        "unchanged" nothing relates that ideal to the input; under
        "contains_input" it contains the input ideal.
        """
    def krull_dimension(
        self, *, timeout: float | None = None, memory_limit: int | None = None
    ) -> int | None:
        """The Krull dimension of the quotient by the ideal this basis
        generates, or None for the unit ideal.

        Over Q, under "contains_input" the value is at most the Krull
        dimension of the quotient by the input ideal; under "unchanged"
        nothing follows.
        """
    def is_homogeneous(self) -> bool: ...
    def lift(self) -> dict[str, int | str] | None: ...
    def __len__(self) -> int: ...
    @overload
    def __getitem__(self, index: int) -> Polynomial: ...
    @overload
    def __getitem__(self, index: slice) -> list[Polynomial]: ...
    def __iter__(self) -> Iterator[Polynomial]: ...

class CertifiedGroebnerBasis:
    @property
    def basis(self) -> GroebnerBasis: ...
    @property
    def certificate(self) -> bytes: ...

class CertifiedRationalBasis:
    """A rational basis and the `sylv-gb-cert-v3` certificate the isolated
    verifier accepted for it.

    Acceptance establishes that the generators in the certificate and the
    basis generate the same ideal of Q[x_1, ..., x_n], and that the basis
    is the reduced Gröbner basis of that ideal under grevlex. The verifier
    is the trust boundary.
    """

    @property
    def basis(self) -> GroebnerBasis: ...
    @property
    def certificate(self) -> bytes: ...
    @property
    def is_affine(self) -> bool:
        """True for a kind 1 certificate, False for kind 0 (homogeneous)."""

class HilbertSeries:
    @property
    def numerator(self) -> list[int]: ...
    @property
    def denominator_power(self) -> int: ...
    def dimension(self) -> int | None: ...
    def multiplicity(self) -> int | None: ...
    def coefficient(self, degree: int) -> int: ...
    def __str__(self) -> str: ...

class ComputeReport:
    @property
    def backend(self) -> Backend: ...
    @property
    def counters(self) -> dict[str, int] | None: ...
    @property
    def elapsed(self) -> float: ...
    @property
    def threads_used(self) -> int: ...
    @property
    def modular(self) -> dict[str, int | str] | None: ...
    @property
    def modular_concurrency(self) -> int | None: ...

class FiniteQuotient:
    @property
    def ring(self) -> PolynomialRing: ...
    @property
    def source_basis(self) -> GroebnerBasis: ...
    @property
    def basis(self) -> list[list[int]]: ...
    @property
    def standard_monomials(self) -> list[list[int]]: ...
    @property
    def dimension(self) -> int: ...
    def vector_space_dimension(self) -> int: ...
    def reduce(
        self,
        polynomial: Polynomial,
        *,
        timeout: float | None = None,
        memory_limit: int | None = None,
    ) -> Polynomial: ...
    def coordinates(
        self,
        polynomial: Polynomial,
        *,
        timeout: float | None = None,
        memory_limit: int | None = None,
    ) -> list[Coefficient]: ...
    def add(
        self,
        left: Polynomial,
        right: Polynomial,
        *,
        timeout: float | None = None,
        memory_limit: int | None = None,
    ) -> Polynomial: ...
    def multiply(
        self,
        left: Polynomial,
        right: Polynomial,
        *,
        timeout: float | None = None,
        memory_limit: int | None = None,
    ) -> Polynomial: ...
    def pow(
        self,
        polynomial: Polynomial,
        exponent: int,
        *,
        timeout: float | None = None,
        memory_limit: int | None = None,
    ) -> Polynomial: ...
    def multiplication_matrix(
        self,
        polynomial: Polynomial,
        *,
        timeout: float | None = None,
        memory_limit: int | None = None,
    ) -> MultiplicationMatrix: ...
    def characteristic_polynomial(
        self,
        polynomial: Polynomial,
        *,
        timeout: float | None = None,
        memory_limit: int | None = None,
    ) -> UnivariatePolynomial: ...
    def minimal_polynomial(
        self,
        polynomial: Polynomial,
        *,
        timeout: float | None = None,
        memory_limit: int | None = None,
    ) -> UnivariatePolynomial: ...

class MultiplicationMatrix:
    @property
    def ring(self) -> PolynomialRing: ...
    @property
    def dimension(self) -> int: ...
    @property
    def entries(self) -> list[list[Coefficient]]: ...
    @property
    def flat_entries(self) -> list[Coefficient]: ...
    def entry(self, row: int, column: int) -> int | Fraction | None: ...

class UnivariatePolynomial:
    @property
    def ring(self) -> PolynomialRing: ...
    @property
    def coefficients(self) -> list[Coefficient]: ...
    def coefficient(self, degree: int) -> int | Fraction | None: ...
    @property
    def degree(self) -> int | None: ...
    @property
    def is_zero(self) -> bool: ...
    def __str__(self) -> str: ...

class ResultEnvelope:
    @staticmethod
    def from_prime(
        ideal: Ideal,
        basis: GroebnerBasis,
        certificate: bytes | None = None,
        *,
        timeout: float | None = None,
        memory_limit: int | None = None,
    ) -> ResultEnvelope: ...
    @staticmethod
    def from_certified(
        ideal: Ideal,
        certified: CertifiedGroebnerBasis,
        *,
        timeout: float | None = None,
        memory_limit: int | None = None,
    ) -> ResultEnvelope: ...
    @staticmethod
    def from_rational(
        ideal: Ideal,
        basis: GroebnerBasis,
        *,
        timeout: float | None = None,
        memory_limit: int | None = None,
    ) -> ResultEnvelope: ...
    @staticmethod
    def from_checked_rational(
        checked: RationalEqualityCheck,
        *,
        timeout: float | None = None,
        memory_limit: int | None = None,
    ) -> ResultEnvelope: ...
    @staticmethod
    def from_certified_rational(
        ideal: Ideal,
        certified: CertifiedRationalBasis,
        *,
        timeout: float | None = None,
        memory_limit: int | None = None,
    ) -> ResultEnvelope: ...
    def check_rational(
        self,
        *,
        timeout: float | None = None,
        memory_limit: int | None = None,
    ) -> RationalEqualityCheck: ...
    @staticmethod
    def from_json(
        data: bytes,
        *,
        timeout: float | None = None,
        memory_limit: int | None = None,
    ) -> ResultEnvelope: ...
    def to_json(
        self, *, timeout: float | None = None, memory_limit: int | None = None
    ) -> bytes: ...
    @property
    def domain(self) -> dict[str, int | str]: ...
    @property
    def variables(self) -> list[str]: ...
    @property
    def input(self) -> list[str]: ...
    @property
    def basis(self) -> list[str]: ...
    @property
    def claimed_provenance(self) -> str: ...
    @property
    def certificate(self) -> bytes | None: ...
    def verify_prime(
        self,
        *,
        timeout: float | None = None,
        max_bytes: int | None = None,
        max_work_units: int | None = None,
        max_intermediate_bytes: int | None = None,
        max_live_bytes: int | None = None,
    ) -> VerifiedGroebnerBasis: ...
    def verify_rational(
        self,
        *,
        timeout: float | None = None,
        max_bytes: int | None = None,
        max_work_units: int | None = None,
        max_intermediate_bytes: int | None = None,
        max_live_bytes: int | None = None,
    ) -> VerifiedRationalBasis: ...

class RationalEqualityCheck:
    @property
    def input(self) -> Ideal: ...
    @property
    def basis(self) -> GroebnerBasis: ...
    @property
    def origins(self) -> list[list[Polynomial]]: ...
    @property
    def metrics(self) -> dict[str, int]: ...

class VerifiedGroebnerBasis:
    @property
    def modulus(self) -> int: ...
    @property
    def nvars(self) -> int: ...
    @property
    def input(self) -> list[Polynomial]: ...
    @property
    def basis(self) -> list[Polynomial]: ...

def verify(
    data: bytes,
    *,
    timeout: float | None = None,
    max_bytes: int | None = None,
    max_work_units: int | None = None,
    max_intermediate_bytes: int | None = None,
    max_live_bytes: int | None = None,
) -> VerifiedGroebnerBasis: ...

class VerifiedRationalBasis:
    """A rational basis the isolated verifier accepted.

    The certificate carries no variable names, so the polynomials print
    under the synthetic names x1 .. xn.
    """

    @property
    def prime(self) -> int: ...
    @property
    def nvars(self) -> int: ...
    @property
    def is_affine(self) -> bool: ...
    @property
    def input(self) -> list[Polynomial]: ...
    @property
    def basis(self) -> list[Polynomial]: ...

def verify_rational(
    data: bytes,
    *,
    timeout: float | None = None,
    max_bytes: int | None = None,
    max_work_units: int | None = None,
    max_intermediate_bytes: int | None = None,
    max_live_bytes: int | None = None,
) -> VerifiedRationalBasis:
    """Check `sylv-gb-cert-v3` bytes with the isolated verifier.

    The input list is the one in the certificate, so the caller compares it
    with its own list. Exhaustion says nothing about the certificate.
    """
