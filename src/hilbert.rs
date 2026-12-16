//! The Hilbert series of the quotient by a leading monomial ideal.
//!
//! The series reads the leading monomials of a Gröbner basis and nothing
//! else, so one function serves both domains and no coefficient arithmetic
//! runs here. [`GroebnerBasis::hilbert_series`] is where a caller reaches
//! it.
//!
//! [`GroebnerBasis::hilbert_series`]: crate::GroebnerBasis::hilbert_series

use std::fmt;
use std::mem::size_of;

use num_bigint::BigInt;
use num_integer::Integer;
use num_traits::{One, Signed, Zero};
use rustc_hash::FxHashMap;

use crate::compute::{ComputeError, ComputeLimits, RunError};
use crate::poly::{Monomial, Polynomial, heap_exps_bytes};
use crate::ring::Domain;
use crate::ring::rational::limb_bytes;

/// The Hilbert series of `k[x] / L` as a rational function.
///
/// `L` is the ideal the leading monomials of a Gröbner basis `G` generate.
/// The value is `N(t) / (1 - t)^n`, with `N` a polynomial over `Z` and `n`
/// the number of variables. The coefficient of `t^d` in the power series
/// is the dimension over `k` of the degree `d` piece of `k[x] / L`, which
/// [`HilbertSeries::coefficient`] returns.
///
/// Three statements relate the value to the ideal `I` the basis
/// generates.
///
/// - If `I` is homogeneous, which [`GroebnerBasis::is_homogeneous`]
///   decides, the series of `k[x] / L` is the Hilbert series of
///   `k[x] / I`.
/// - For any `I`, grevlex is a graded order, so the coefficient of `t^d`
///   is the first difference `H(d) - H(d - 1)` of the affine Hilbert
///   function `H(d) = dim_k R_{<=d} / (I ∩ R_{<=d})`, with `H(-1) = 0`.
///   The affine Hilbert function itself is the running sum of the
///   coefficients. The coefficients are not that function: for the zero
///   ideal in one variable they are 1 in every degree, while
///   `H(d) = d + 1`.
/// - The Krull dimension of `k[x] / I` is the dimension
///   [`HilbertSeries::dimension`] reads off the series. Passing to an
///   initial ideal keeps the dimension, so the value is the dimension of
///   the ideal the caller asked about.
///
/// `Display` writes the numerator in parentheses over the denominator,
/// for example `(1 - 2*t^2 + t^3)/(1 - t)^2`.
///
/// [`GroebnerBasis::is_homogeneous`]: crate::GroebnerBasis::is_homogeneous
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct HilbertSeries {
    numerator: Vec<BigInt>,
    denominator_power: usize,
    invariants: Option<(usize, BigInt)>,
}

impl HilbertSeries {
    /// The numerator, dense and lowest degree first.
    ///
    /// The last coefficient is nonzero, and the zero polynomial is the
    /// empty slice. That case is the unit ideal, whose quotient ring is
    /// zero.
    pub fn numerator(&self) -> &[BigInt] {
        &self.numerator
    }

    /// The power of `1 - t` in the denominator, which is the number of
    /// variables.
    ///
    /// It is the power before any cancellation. The numerator can hold
    /// factors of `1 - t`, and [`HilbertSeries::dimension`] is what counts
    /// them.
    pub fn denominator_power(&self) -> usize {
        self.denominator_power
    }

    /// The Krull dimension of the quotient ring, or `None` for the zero
    /// ring.
    ///
    /// The value is `n - k`, with `k` the number of times `1 - t` divides
    /// the numerator exactly. A zero numerator is the unit ideal: the
    /// quotient ring is zero and its dimension is -1 by the usual
    /// convention, which `None` reports because the return type counts up
    /// from 0.
    pub fn dimension(&self) -> Option<usize> {
        self.invariants.as_ref().map(|(dimension, _)| *dimension)
    }

    /// The multiplicity of the quotient ring, or `None` for the zero ring.
    ///
    /// It is the value at `t = 1` of the numerator after every factor of
    /// `1 - t` is cancelled. For a quotient of dimension 0 it is the
    /// dimension of the whole quotient over `k`, which is the number of
    /// solutions with multiplicity.
    pub fn multiplicity(&self) -> Option<BigInt> {
        self.invariants.as_ref().map(|(_, value)| value.clone())
    }

    /// Estimate heap bytes retained by the numerator and multiplicity.
    pub fn estimated_heap_bytes(&self) -> usize {
        let vector = dense_bytes(self.numerator.capacity());
        let total = self.numerator.iter().fold(vector, |bytes, coeff| {
            bytes.saturating_add(limb_bytes(coeff))
        });
        total.saturating_add(
            self.invariants
                .as_ref()
                .map_or(0, |(_, value)| limb_bytes(value)),
        )
    }

    /// The dimension over `k` of the piece of degree `degree`.
    ///
    /// It is the coefficient of `t^degree` in the power series, which is
    /// the number of monomials of that degree no leading monomial
    /// divides.
    pub fn coefficient(&self, degree: u32) -> BigInt {
        let degree = degree as usize;
        if self.denominator_power == 0 {
            return self
                .numerator
                .get(degree)
                .cloned()
                .unwrap_or_else(BigInt::zero);
        }
        let rank = self.denominator_power - 1;
        self.numerator
            .iter()
            .take(degree + 1)
            .enumerate()
            .filter(|(_, coeff)| !coeff.is_zero())
            .map(|(index, coeff)| coeff * binomial(degree - index + rank, rank))
            .sum()
    }
}

impl fmt::Display for HilbertSeries {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str("(")?;
        if self.numerator.is_empty() {
            f.write_str("0")?;
        } else {
            write_numerator(f, &self.numerator)?;
        }
        write!(f, ")/(1 - t)^{}", self.denominator_power)
    }
}

fn write_numerator(f: &mut fmt::Formatter<'_>, numerator: &[BigInt]) -> fmt::Result {
    let mut first = true;
    for (degree, coefficient) in numerator.iter().enumerate() {
        if coefficient.is_zero() {
            continue;
        }
        write_sign(f, coefficient.is_negative(), first)?;
        write_magnitude(f, coefficient.abs(), degree)?;
        first = false;
    }
    Ok(())
}

fn write_sign(f: &mut fmt::Formatter<'_>, negative: bool, first: bool) -> fmt::Result {
    match (first, negative) {
        (true, true) => f.write_str("-"),
        (true, false) => Ok(()),
        (false, true) => f.write_str(" - "),
        (false, false) => f.write_str(" + "),
    }
}

fn write_magnitude(f: &mut fmt::Formatter<'_>, magnitude: BigInt, degree: usize) -> fmt::Result {
    let coefficient_written = !magnitude.is_one() || degree == 0;
    if coefficient_written {
        write!(f, "{magnitude}")?;
    }
    if degree == 0 {
        return Ok(());
    }
    if coefficient_written {
        f.write_str("*")?;
    }
    if degree == 1 {
        f.write_str("t")
    } else {
        write!(f, "t^{degree}")
    }
}

/// Why a Hilbert series is not computed.
///
/// Both variants report an exhausted budget. The recursion of the
/// numerator branches, and this release offers no bound on its work, so
/// the partiality is typed like every other in the crate. Neither variant
/// says anything about the ideal.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum HilbertError {
    /// The deadline passed.
    Timeout,
    /// The live data of the recursion passed the memory limit.
    MemoryLimitExceeded,
}

impl fmt::Display for HilbertError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            HilbertError::Timeout => f.write_str("the Hilbert series passed its deadline"),
            HilbertError::MemoryLimitExceeded => {
                f.write_str("the Hilbert series passed its memory limit")
            }
        }
    }
}

impl std::error::Error for HilbertError {}

impl From<RunError> for HilbertError {
    fn from(stop: RunError) -> Self {
        match stop.reported() {
            ComputeError::MemoryLimitExceeded => HilbertError::MemoryLimitExceeded,
            _ => HilbertError::Timeout,
        }
    }
}

/// The Hilbert series of the quotient by the leading monomial ideal of
/// `basis`.
pub(crate) fn hilbert_series<D: Domain>(
    basis: &[Polynomial<D>],
    nvars: usize,
    limits: &ComputeLimits,
) -> Result<HilbertSeries, HilbertError> {
    let recursion = Recursion {
        limits,
        nvars,
        memo: FxHashMap::default(),
        stack: Vec::new(),
        held: 0,
    };
    // A reduced basis already has pairwise nondividing leading monomials.
    // The order in every memo key is ascending.
    recursion.charge(generators_bytes(basis.len(), nvars))?;
    let mut leading = Vec::with_capacity(basis.len());
    for (index, polynomial) in basis.iter().rev().enumerate() {
        if let Some(stop) = limits.stop_every(index) {
            return Err(stop.into());
        }
        if let Some(lm) = polynomial.lm() {
            leading.push(lm.clone());
        }
    }
    recursion.compute(leading)
}

/// Report whether every polynomial holds terms of one degree.
///
/// The zero polynomial is homogeneous, so an empty list is too.
pub(crate) fn all_homogeneous<D: Domain>(polynomials: &[Polynomial<D>]) -> bool {
    polynomials.iter().all(|f| {
        let mut degrees = f.terms.iter().map(|term| term.mono.deg);
        let first = degrees.next();
        degrees.all(|degree| Some(degree) == first)
    })
}

/// Each node holds one minimal, sorted list of generators as its memo key.
struct Recursion<'a> {
    limits: &'a ComputeLimits,
    nvars: usize,
    memo: FxHashMap<Vec<Monomial>, HilbertSeries>,
    stack: Vec<Pending>,
    /// The heap storage of the memo entries and suspended branches.
    held: usize,
}

struct Pending {
    key: Vec<Monomial>,
    shift: usize,
    waiting: Waiting,
}

enum Waiting {
    Left { colon: Vec<Monomial> },
    Right { left: HilbertSeries },
}

enum Step {
    Down(Vec<Monomial>),
    Up(HilbertSeries),
}

impl Recursion<'_> {
    fn compute(mut self, generators: Vec<Monomial>) -> Result<HilbertSeries, HilbertError> {
        let mut step = Step::Down(generators);
        loop {
            step = match step {
                Step::Down(key) => self.expand(key)?,
                Step::Up(series) => match self.stack.pop() {
                    Some(parent) => self.resume(parent, series)?,
                    None => return Ok(series),
                },
            };
        }
    }

    fn resume(&mut self, parent: Pending, series: HilbertSeries) -> Result<Step, HilbertError> {
        let Pending {
            key,
            shift,
            waiting,
        } = parent;
        match waiting {
            Waiting::Left { colon } => {
                self.held -= set_bytes(&colon, self.nvars);
                self.held = self.held.saturating_add(series.estimated_heap_bytes());
                self.stack.push(Pending {
                    key,
                    shift,
                    waiting: Waiting::Right { left: series },
                });
                Ok(Step::Down(colon))
            }
            Waiting::Right { left } => {
                let held = left
                    .estimated_heap_bytes()
                    .saturating_add(set_bytes(&key, self.nvars));
                let length = series.numerator.len() + shift;
                let resize = if left.numerator.capacity() < length {
                    dense_bytes(length)
                } else {
                    0
                };
                self.charge(series.estimated_heap_bytes().saturating_add(resize))?;
                let sum = add_shifted(left, series, shift, self.limits)?;
                self.held -= held;
                self.finish(key, sum)
            }
        }
    }

    fn expand(&mut self, key: Vec<Monomial>) -> Result<Step, HilbertError> {
        let bytes = set_bytes(&key, self.nvars);
        self.charge(bytes)?;
        if let Some(known) = self.memo.get(&key) {
            self.charge(bytes.saturating_add(known.estimated_heap_bytes()))?;
            return Ok(Step::Up(known.clone()));
        }
        if disjoint(&key, self.nvars) {
            let base = self.product(&key, bytes)?;
            return self.finish(key, base);
        }
        let pivot = pivot(&key, self.nvars);
        // Every generator that uses this variable is divisible by the pivot power.
        let power = key
            .iter()
            .map(|m| m.exps[pivot])
            .filter(|&exp| exp > 0)
            .min()
            .expect("the pivot occurs in a generator");
        let stack_growth = if self.stack.len() == self.stack.capacity() {
            self.stack
                .capacity()
                .saturating_mul(2)
                .max(4)
                .saturating_mul(size_of::<Pending>())
        } else {
            0
        };
        self.charge(bytes.saturating_mul(3).saturating_add(stack_growth))?;
        let (plus, colon) = split(&key, pivot, power, self.nvars, self.limits)?;
        debug_assert!(degree_sum(&plus) < degree_sum(&key));
        debug_assert!(degree_sum(&colon) < degree_sum(&key));
        self.held = self
            .held
            .saturating_add(bytes)
            .saturating_add(set_bytes(&colon, self.nvars));
        self.stack.push(Pending {
            key,
            shift: usize::from(power),
            waiting: Waiting::Left { colon },
        });
        Ok(Step::Down(plus))
    }

    fn finish(&mut self, key: Vec<Monomial>, series: HilbertSeries) -> Result<Step, HilbertError> {
        let bytes = set_bytes(&key, self.nvars).saturating_add(series.estimated_heap_bytes());
        // Only a descendant can be reached again.
        if !self.stack.is_empty() {
            self.held = self.held.saturating_add(bytes);
            let growth = if self.memo.len() == self.memo.capacity() {
                memo_bytes(self.memo.capacity().saturating_mul(2).max(3))
            } else {
                0
            };
            self.charge(series.estimated_heap_bytes().saturating_add(growth))?;
            self.memo
                .try_reserve(1)
                .map_err(|_| HilbertError::MemoryLimitExceeded)?;
            self.memo.insert(key, series.clone());
        } else {
            self.charge(bytes)?;
        }
        Ok(Step::Up(series))
    }

    fn charge(&self, extra: usize) -> Result<(), HilbertError> {
        if let Some(stop) = self.limits.stop() {
            return Err(stop.into());
        }
        let stack = self.stack.capacity().saturating_mul(size_of::<Pending>());
        let total = self
            .held
            .saturating_add(stack)
            .saturating_add(memo_bytes(self.memo.capacity()))
            .saturating_add(extra);
        if self.limits.memory.is_some_and(|limit| total > limit) {
            return Err(HilbertError::MemoryLimitExceeded);
        }
        Ok(())
    }

    /// Disjoint supports give a regular sequence. Each factor 1 - t^d
    /// removes one pole at t = 1 and multiplies the multiplicity by d.
    fn product(&self, generators: &[Monomial], held: usize) -> Result<HilbertSeries, HilbertError> {
        if generators.iter().any(|m| m.deg == 0) {
            return Ok(HilbertSeries {
                numerator: Vec::new(),
                denominator_power: self.nvars,
                invariants: None,
            });
        }
        // Each variable contributes at most one u16 exponent to the sum.
        let length = degree_sum(generators) as usize + 1;
        self.charge(held.saturating_add(dense_bytes(length)))?;
        let mut numerator = vec![BigInt::zero(); length];
        numerator[0] = BigInt::one();
        let mut degree = 0;
        let mut stride = 0usize;
        let mut multiplicity = BigInt::one();
        let mut bytes = held
            .saturating_add(dense_bytes(length))
            .saturating_add(limb_bytes(&numerator[0]));
        for generator in generators {
            let shift = generator.deg as usize;
            multiplicity *= shift;
            // All source exponents are multiples of the old gcd.
            for (step, i) in (0..degree + 1).step_by(stride.max(1)).rev().enumerate() {
                if let Some(stop) = self.limits.stop_every(step) {
                    return Err(stop.into());
                }
                let (before, after) = numerator.split_at_mut(i + shift);
                let (target, source) = (&mut after[0], &before[i]);
                if self.limits.memory.is_some() {
                    let old = limb_bytes(target);
                    let growth = limb_bytes(source).saturating_sub(old).saturating_add(8);
                    self.charge(
                        bytes
                            .saturating_add(growth)
                            .saturating_add(limb_bytes(&multiplicity)),
                    )?;
                    *target -= source;
                    bytes = bytes.saturating_sub(old).saturating_add(limb_bytes(target));
                } else {
                    *target -= source;
                }
            }
            stride = stride.gcd(&shift);
            degree += shift;
        }
        Ok(HilbertSeries {
            numerator,
            denominator_power: self.nvars,
            invariants: Some((self.nvars - generators.len(), multiplicity)),
        })
    }
}

/// The variable to split on.
///
/// It comes from a generator that is not a pure power, and among those
/// variables it is one that appears in the most generators, the smallest
/// index winning a tie. The restriction to a generator that is not a pure
/// power is what makes the recursion terminate: a pivot without it can
/// return the parent problem, as `x` does for `(x, y*z)`. The tie break
/// changes neither the value nor the termination, only which subproblems
/// the recursion walks.
fn pivot(generators: &[Monomial], nvars: usize) -> usize {
    let mut counts = vec![0usize; nvars];
    let mut candidate = vec![false; nvars];
    for m in generators {
        let mixed = pure_power(m).is_none();
        for (index, &exp) in m.exps.iter().enumerate() {
            if exp == 0 {
                continue;
            }
            counts[index] += 1;
            candidate[index] |= mixed;
        }
    }
    let mut best: Option<usize> = None;
    for index in 0..nvars {
        if !candidate[index] {
            continue;
        }
        match best {
            Some(current) if counts[current] >= counts[index] => {}
            _ => best = Some(index),
        }
    }
    best.expect("a generator that is not a pure power holds a variable")
}

/// The variable of a pure power, or `None` for every other monomial.
fn pure_power(m: &Monomial) -> Option<usize> {
    let mut variable = None;
    for (index, &exp) in m.exps.iter().enumerate() {
        if exp == 0 {
            continue;
        }
        if variable.is_some() {
            return None;
        }
        variable = Some(index);
    }
    variable
}

fn disjoint(generators: &[Monomial], nvars: usize) -> bool {
    let mut seen = vec![false; nvars];
    for m in generators {
        for (i, &exp) in m.exps.iter().enumerate() {
            if exp > 0 && std::mem::replace(&mut seen[i], true) {
                return false;
            }
        }
    }
    true
}

/// The minimal generators of L + (x^r) and L : x^r for the least positive
/// pivot exponent r. Dividing every x-multiple by x^r preserves their
/// mutual nondivisibility. Only the unchanged generators can become redundant.
fn split(
    generators: &[Monomial],
    pivot: usize,
    power: u16,
    nvars: usize,
    limits: &ComputeLimits,
) -> Result<(Vec<Monomial>, Vec<Monomial>), HilbertError> {
    let mut plus = Vec::with_capacity(generators.len());
    let mut colon = Vec::with_capacity(generators.len());
    for (i, m) in generators.iter().enumerate() {
        if let Some(stop) = limits.stop_every(i) {
            return Err(stop.into());
        }
        if m.exps[pivot] == 0 {
            plus.push(m.clone());
        } else {
            let mut quotient = m.clone();
            quotient.exps[pivot] -= power;
            quotient.deg -= u32::from(power);
            colon.push(quotient);
        }
    }
    let divided = colon.len();
    for m in &plus {
        if !has_divisor(&colon[..divided], m, limits)? {
            colon.push(m.clone());
        }
    }
    let mut variable = Monomial::one(nvars);
    variable.exps[pivot] = power;
    variable.deg = u32::from(power);
    plus.insert(plus.partition_point(|m| m < &variable), variable);
    colon.sort_unstable();
    Ok((plus, colon))
}

fn has_divisor(
    rows: &[Monomial],
    m: &Monomial,
    limits: &ComputeLimits,
) -> Result<bool, HilbertError> {
    for (i, row) in rows.iter().enumerate() {
        if let Some(stop) = limits.stop_every(i) {
            return Err(stop.into());
        }
        if row.divides(m) {
            return Ok(true);
        }
    }
    Ok(false)
}

/// The termination measure: the sum of the degrees of the minimal
/// generators.
fn degree_sum(generators: &[Monomial]) -> u64 {
    generators.iter().map(|m| u64::from(m.deg)).sum()
}

/// In H_left + t^shift H_right the larger pole order determines the
/// dimension. At equal orders the positive leading coefficients add,
/// since the shift evaluates to one at t = 1.
fn add_shifted(
    mut left: HilbertSeries,
    right: HilbertSeries,
    shift: usize,
    limits: &ComputeLimits,
) -> Result<HilbertSeries, HilbertError> {
    match left.dimension().cmp(&right.dimension()) {
        std::cmp::Ordering::Less => left.invariants = right.invariants,
        std::cmp::Ordering::Equal => {
            if let (Some((_, a)), Some((_, b))) = (&mut left.invariants, right.invariants) {
                *a += b;
            }
        }
        std::cmp::Ordering::Greater => {}
    }
    let length = right.numerator.len() + shift;
    if left.numerator.len() < length {
        left.numerator.reserve_exact(length - left.numerator.len());
        left.numerator.resize_with(length, BigInt::zero);
    }
    for (index, coeff) in right.numerator.into_iter().enumerate() {
        if let Some(stop) = limits.stop_every(index) {
            return Err(stop.into());
        }
        left.numerator[index + shift] += coeff;
    }
    left.numerator = trim(left.numerator);
    Ok(left)
}

/// Drop the trailing zero coefficients, so one polynomial has one vector.
fn trim(mut coefficients: Vec<BigInt>) -> Vec<BigInt> {
    while coefficients.last().is_some_and(BigInt::is_zero) {
        coefficients.pop();
    }
    coefficients
}

/// The binomial coefficient `a` over `b`.
fn binomial(a: usize, b: usize) -> BigInt {
    if b > a {
        return BigInt::zero();
    }
    let b = b.min(a - b);
    let mut value = BigInt::one();
    for step in 1..=b {
        // C(a - b + step, step) is an integer at every step, so the
        // division leaves no remainder.
        value = value * BigInt::from(a - b + step) / BigInt::from(step);
    }
    value
}

fn generators_bytes(count: usize, nvars: usize) -> usize {
    count.saturating_mul(size_of::<Monomial>().saturating_add(heap_exps_bytes(nvars)))
}

fn set_bytes(generators: &Vec<Monomial>, nvars: usize) -> usize {
    generators
        .capacity()
        .saturating_mul(size_of::<Monomial>())
        .saturating_add(generators.len().saturating_mul(heap_exps_bytes(nvars)))
}

fn memo_bytes(capacity: usize) -> usize {
    capacity.saturating_mul(size_of::<(Vec<Monomial>, HilbertSeries)>())
}

fn dense_bytes(length: usize) -> usize {
    length.saturating_mul(size_of::<BigInt>())
}
