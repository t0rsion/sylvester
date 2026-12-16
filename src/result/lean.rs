//! Lean source for a saved computation.

use std::fmt;
use std::io::Write;

mod reduction;

use super::equality::Parsed;
use super::points::{PointError, PointGrid, PrimePoints};
use super::{BudgetWriter, EnvelopeDomain, EnvelopeError, ResultEnvelope, check};
use crate::compute::{Budget, ComputeLimits};
use crate::equality::{Identities, Retain, check_identities};
use crate::{Domain, Polynomial};
use reduction::{Reduction, parse_query};

/// The statement that the Lean module proves.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum LeanClaim<'a> {
    /// Classify solutions in the prime field by an explicit list.
    Points {
        /// Maximum number of assignments, including nonsolutions.
        max_points: usize,
    },
    /// Prove ideal equality by cofactor identities in both directions.
    Ideal,
    /// Also prove that each expression agrees with its remainder on solutions.
    ///
    /// An empty slice requests ideal equality alone.
    Reductions(&'a [&'a str]),
}

impl<'a> LeanClaim<'a> {
    /// Parse the claim and reductions used by the CLI and Python.
    pub fn parse(
        claim: &str,
        reduce: &'a [&'a str],
        max_points: Option<usize>,
    ) -> Result<Self, &'static str> {
        if claim == "ideal" && max_points.is_some() {
            return Err("a grid limit requires the 'points' claim");
        }
        match (claim, reduce) {
            ("ideal", []) => Ok(Self::Ideal),
            ("ideal", _) => Ok(Self::Reductions(reduce)),
            ("points", []) => Ok(Self::Points {
                max_points: max_points.unwrap_or(PrimePoints::DEFAULT_MAX_POINTS),
            }),
            ("points", _) => Err("a reduction requires the 'ideal' claim"),
            _ => Err("the Lean claim must be 'points' or 'ideal'"),
        }
    }
}

/// Options for [`ResultEnvelope::lean_receipt`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct LeanOptions<'a> {
    /// One ASCII identifier under `Sylvester`. Defaults to `Receipt`.
    pub namespace: &'a str,
    /// The statement to prove. Defaults to ideal equality.
    pub claim: LeanClaim<'a>,
}

impl Default for LeanOptions<'_> {
    fn default() -> Self {
        Self {
            namespace: "Receipt",
            claim: LeanClaim::Ideal,
        }
    }
}

/// Why a saved computation could not be exported as Lean source.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum LeanError {
    /// The record failed to parse, failed an exact check, or exceeded the budget.
    Record(EnvelopeError),
    /// The requested reduction expression is invalid or exceeds its budget.
    Reduction(crate::ExpressionError),
    /// The namespace is empty or contains an invalid character.
    Namespace,
    /// Point enumeration failed.
    Points(PointError),
}

impl From<EnvelopeError> for LeanError {
    fn from(error: EnvelopeError) -> Self {
        Self::Record(error)
    }
}

impl fmt::Display for LeanError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Record(error) => error.fmt(f),
            Self::Reduction(error) => write!(f, "reduction expression: {error}"),
            Self::Namespace => f.write_str("a Lean namespace starts with an ASCII letter and contains only ASCII letters, digits, and underscores"),
            Self::Points(error) => error.fmt(f),
        }
    }
}

impl std::error::Error for LeanError {}

impl ResultEnvelope {
    /// Generate a Lean module from the saved input and basis.
    ///
    /// A point receipt uses Lean's `Init`. The theorems `solutions_iff` and
    /// `basis_solutions_iff` classify the two systems on `Fin p`.
    ///
    /// An ideal receipt requires a reduced Gröbner basis and Mathlib.
    /// It proves `mem_iff`, `span_eq`, and `solutions_iff`
    /// by exact cofactor identities in both directions. Over a prime
    /// field, the theorems apply to commutative rings of characteristic
    /// `p`. Over the rationals, they apply to commutative `ℚ`-algebras.
    ///
    /// One reduction adds `reduce_mem` and `reduce_eq`. With several
    /// reductions, each pair of names ends with its one-based position,
    /// as in `reduce_mem_1` and `reduce_eq_1`. The first theorem in each
    /// pair proves congruence modulo any ideal containing the input. The
    /// second proves equality on solutions. The Lean proofs do not
    /// establish the Gröbner property or nonmembership for a nonzero
    /// remainder.
    ///
    /// The exporter ignores provenance and attached certificates. It does
    /// not run Lean. Checking the file in Lean checks its statements.
    pub fn lean_receipt(
        &self,
        options: LeanOptions<'_>,
        budget: Budget,
    ) -> Result<String, LeanError> {
        let limits = ComputeLimits::of_budget(&budget);
        check(&limits, 0)?;
        let name = options.namespace;
        if !name.starts_with(|c: char| c.is_ascii_alphabetic())
            || !name
                .bytes()
                .all(|c| c.is_ascii_alphanumeric() || b"_".contains(&c))
        {
            return Err(LeanError::Namespace);
        }
        let mut script = self.receipt_script(options, &limits)?;
        writeln!(script, "\nend «{name}»\nend Sylvester")?;
        check(&limits, script.writer.capacity())?;
        Ok(String::from_utf8(script.writer.into_inner()).expect("formatting writes UTF-8"))
    }
}

impl ResultEnvelope {
    fn receipt_script<'a>(
        &self,
        options: LeanOptions<'_>,
        limits: &'a ComputeLimits,
    ) -> Result<Script<'a>, LeanError> {
        let reduce = match options.claim {
            LeanClaim::Points { max_points } => {
                return self.finite_receipt(options.namespace, max_points, limits);
            }
            LeanClaim::Ideal => &[],
            LeanClaim::Reductions(exprs) => exprs,
        };
        let name = options.namespace;
        match *self.domain() {
            EnvelopeDomain::PrimeField { .. } => {
                self.ideal_receipt(self.parse_prime(limits)?, name, reduce, limits)
            }
            EnvelopeDomain::Rationals => {
                self.ideal_receipt(self.parse_rational(limits)?, name, reduce, limits)
            }
        }
    }

    fn finite_receipt<'a>(
        &self,
        name: &str,
        limit: usize,
        limits: &'a ComputeLimits,
    ) -> Result<Script<'a>, LeanError> {
        let grid = self.point_grid(limit, limits).map_err(lean_point_error)?;
        let Parsed {
            ring, input, basis, ..
        } = &grid.system;
        let (n, p) = (ring.nvars(), ring.modulus());
        let mut out = Script::new(limits, grid.held(), "import Init", name, self.variables())?;
        let ty = out.grid(n, p)?;
        out.point_list(&grid, limits)?;
        out.point_theorems(&ty, input, basis, n, p)?;
        Ok(out)
    }

    fn ideal_context(&self) -> (&'static str, String, &'static str) {
        let (import, class, tactic) = match *self.domain() {
            EnvelopeDomain::PrimeField { modulus } => (
                "Mathlib.Algebra.CharP.Basic",
                format!("CharP R {modulus}"),
                "grind only",
            ),
            EnvelopeDomain::Rationals => (
                "Mathlib.Tactic.Algebra.Basic",
                "Algebra ℚ R".to_owned(),
                "algebra with ℚ",
            ),
        };
        let binder = format!("{{R : Type*}} [CommRing R] [{class}]");
        (import, binder, tactic)
    }

    fn ideal_receipt<'a, D: Domain<Coeff: fmt::Display>>(
        &self,
        parsed: Parsed<D>,
        name: &str,
        reduce: &[&str],
        limits: &'a ComputeLimits,
    ) -> Result<Script<'a>, LeanError> {
        let (ring, held) = (&parsed.ring, parsed.held);
        let [input, basis] = [parsed.input.as_slice(), parsed.basis.as_slice()];
        let mut first_query = reduce
            .first()
            .map(|&expr| parse_query(ring, expr, limits, held))
            .transpose()?;
        let first_query_bytes = first_query.as_ref().map_or(0, Polynomial::retained_bytes);
        let check_held = held.saturating_add(first_query_bytes);
        let proof = check_identities(ring, input, basis, limits, check_held, Retain::Both)
            .map_err(EnvelopeError::EqualityCheck)?;
        let (import, binder, tactic) = self.ideal_context();
        let mut out = Script::new(
            limits,
            check_held.saturating_add(proof.bytes()),
            &format!("{IDEAL_IMPORT}\nimport {import}"),
            name,
            self.variables(),
        )?;
        out.ideal_theorems(
            self.variables().len(),
            [input, basis],
            &proof,
            !reduce.is_empty(),
            &binder,
            tactic,
        )?;
        drop(proof);
        for (index, &expr) in reduce.iter().enumerate() {
            let (reduction, reduction_held) = Reduction::for_query(
                &parsed,
                expr,
                first_query.take(),
                limits,
                out.writer.capacity(),
            )?;
            out.writer.set_base_bytes(reduction_held);
            let number = (reduce.len() > 1).then_some(index + 1);
            out.reduction(&reduction, [input, basis], &binder, tactic, number)?;
        }
        out.writer.set_base_bytes(held);
        Ok(out)
    }
}

const IDEAL_IMPORT: &str = "import Mathlib.RingTheory.Ideal.Operations";

const COMBINATION: &str =
    "private theorem by_combination {R : Type*} [CommRing R] {I : Ideal R} {a b : R}
    (h : b ∈ I) (e : a = b) : a ∈ I := e.symm ▸ h";

// Only parsed coefficients and exponent vectors enter the expressions.
// Coordinates use positions, even for variable names that are Lean keywords.
struct Script<'a> {
    writer: BudgetWriter<'a>,
    mul_step_written: bool,
}

type Output = Result<(), EnvelopeError>;

impl<'a> Script<'a> {
    fn new(
        limits: &'a ComputeLimits,
        held: usize,
        imports: &str,
        name: &str,
        variables: &[String],
    ) -> Result<Self, EnvelopeError> {
        let mut out = Self {
            writer: BudgetWriter::new(limits, held),
            mul_step_written: false,
        };
        writeln!(
            out,
            "{imports}\n\nnamespace Sylvester\nnamespace «{name}»\n"
        )?;
        for (i, var) in variables.iter().enumerate() {
            writeln!(out, "-- x{} = {var}", i + 1)?;
        }
        writeln!(out)?;
        Ok(out)
    }

    fn write_fmt(&mut self, args: fmt::Arguments<'_>) -> Output {
        self.writer.write_fmt(args).map_err(|_| {
            self.writer
                .take_stop()
                .expect("the writer only fails at a limit")
        })
    }

    fn polynomial<D: Domain<Coeff: fmt::Display>>(&mut self, poly: &Polynomial<D>) -> Output {
        if poly.is_zero() {
            return write!(self, "0");
        }
        for (index, (coeff, exps)) in poly.terms().enumerate() {
            let signed = coeff.to_string();
            match (index, signed.starts_with('-')) {
                (0, false) => {}
                (0, true) => write!(self, "-")?,
                (_, true) => write!(self, " - ")?,
                (_, false) => write!(self, " + ")?,
            }
            self.monomial(signed.trim_start_matches('-'), exps)?;
        }
        Ok(())
    }

    fn monomial(&mut self, value: &str, exps: &[u16]) -> Output {
        let mut factor = value != "1" || exps.iter().all(|&e| e == 0);
        if value.contains('/') {
            write!(self, "(({value} : ℚ) • (1 : R))")?;
        } else if factor {
            write!(self, "{value}")?;
        }
        exps.iter()
            .enumerate()
            .filter(|(_, e)| **e != 0)
            .try_for_each(|(i, &e)| {
                let sep = if factor { " * " } else { "" };
                factor = true;
                write!(self, "{sep}x{}", i + 1)?;
                if e == 1 {
                    Ok(())
                } else {
                    write!(self, " ^ {e}")
                }
            })
    }

    fn list<D: Domain<Coeff: fmt::Display>>(
        &mut self,
        polys: &[Polynomial<D>],
        suffix: &str,
    ) -> Output {
        let (open, sep, close, empty) = if suffix.is_empty() {
            ("{", ", ", "}", "∅")
        } else {
            ("(", " ∧\n     ", ")", "True")
        };
        if polys.is_empty() {
            return write!(self, "{empty}");
        }
        write!(self, "{open}")?;
        for (i, poly) in polys.iter().enumerate() {
            if i != 0 {
                write!(self, "{sep}")?;
            }
            self.polynomial(poly)?;
            write!(self, "{suffix}")?;
        }
        write!(self, "{close}")
    }

    fn grid(&mut self, n: usize, p: u64) -> Result<String, EnvelopeError> {
        let ty = if n == 0 {
            "Unit".to_owned()
        } else {
            vec![format!("Fin {p}"); n].join(" × ")
        };
        writeln!(
            self,
            "-- The list classifies solutions over Fin {p} only.\n\
             set_option maxHeartbeats 2000000\n\
             set_option maxRecDepth 16384\n\
             set_option synthInstance.maxSize 32768\n\n\
             private def grid : List ({ty}) :="
        )?;
        match n {
            0 => writeln!(self, "  [()]")?,
            1 => writeln!(self, "  List.finRange {p}")?,
            _ => {
                for i in 1..n {
                    writeln!(self, "  (List.finRange {p}).flatMap fun x{i} =>")?;
                }
                writeln!(
                    self,
                    "  (List.finRange {p}).map fun x{n} => ({})",
                    coordinates(n, ", ")
                )?;
            }
        }
        write!(self, "\ndef solutions : List ({ty}) := ")?;
        Ok(ty)
    }

    fn point_list(&mut self, grid: &PointGrid, limits: &ComputeLimits) -> Result<(), LeanError> {
        let Parsed { input, basis, .. } = &grid.system;
        if input.iter().chain(basis).all(Polynomial::is_zero) {
            return writeln!(self, "grid").map_err(LeanError::from);
        }
        writeln!(self, "[")?;
        let mut separator = "";
        grid.visit(limits, |point| {
            write!(self, "{separator}  (")?;
            for (index, coordinate) in point.iter().enumerate() {
                if index != 0 {
                    write!(self, ", ")?;
                }
                write!(self, "{coordinate}")?;
            }
            write!(self, ")")?;
            separator = ",\n";
            Ok(())
        })
        .map_err(lean_point_error)?;
        writeln!(self, "\n]").map_err(LeanError::from)
    }

    fn point_theorems(
        &mut self,
        ty: &str,
        input: &[Polynomial],
        basis: &[Polynomial],
        n: usize,
        p: u64,
    ) -> Output {
        self.point_theorem(ty, input, n, p, "input", "solutions_iff")?;
        if input == basis {
            writeln!(self, "\nabbrev basis_solutions_iff := @solutions_iff")
        } else {
            self.point_theorem(ty, basis, n, p, "basis", "basis_solutions_iff")
        }
    }

    fn point_theorem(
        &mut self,
        ty: &str,
        rows: &[Polynomial],
        n: usize,
        p: u64,
        name: &str,
        theorem: &str,
    ) -> Output {
        let pattern = used_coordinates(n, rows.iter(), ", ");
        let suffix = format!(" = (0 : Fin {p})");
        write!(
            self,
            "\nprivate def {name}Holds : {ty} → Bool :=\n  fun ({pattern}) => decide "
        )?;
        self.list(rows, &suffix)?;
        writeln!(
            self,
            "\n\nprivate theorem {name}Check : grid.filter {name}Holds = solutions := by decide"
        )?;
        write!(self, "\ntheorem {theorem}")?;
        if n != 0 {
            write!(self, " ({} : Fin {p})", coordinates(n, " "))?;
        }
        write!(self, " :\n    ")?;
        self.list(rows, &suffix)?;
        let mem = if n == 0 { "" } else { ", List.mem_finRange" };
        writeln!(
            self,
            " ↔\n    ({}) ∈ solutions := by\n  rw [← {name}Check]\n  simp [{name}Holds, grid{mem}]",
            coordinates(n, ", ")
        )
    }

    fn ideal_theorems<D: Domain<Coeff: fmt::Display>>(
        &mut self,
        n: usize,
        systems: [&[Polynomial<D>]; 2],
        proof: &Identities<D>,
        has_reductions: bool,
        ring: &str,
        tactic: &str,
    ) -> Output {
        let [input, basis] = systems;
        let xs = used_coordinates(n, input.iter().chain(basis), " ");
        let args = arguments(&xs);
        // The caller's namespace may match a theorem name. Only Mathlib
        // receipts load the duplicate namespace linter.
        writeln!(
            self,
            "-- The identities prove ideal equality. They do not establish the Gröbner property.\n\
             set_option linter.dupNamespace false\n\
             set_option maxHeartbeats 2000000\n\
             set_option maxRecDepth 4096\n"
        )?;
        let same = input == basis;
        if !same || has_reductions {
            writeln!(self, "{COMBINATION}\n")?;
        }
        self.mem_iff(systems, same, ring, &args, proof, tactic)?;
        self.span_eq(systems, same, ring, &args, &xs)?;
        self.zero_iff(systems, same, ring, &args, &xs)
    }

    fn mem_iff<D: Domain<Coeff: fmt::Display>>(
        &mut self,
        [input, basis]: [&[Polynomial<D>]; 2],
        same: bool,
        ring: &str,
        args: &str,
        proof: &Identities<D>,
        tactic: &str,
    ) -> Output {
        let ideal = if input.is_empty() { "_I" } else { "I" };
        write!(
            self,
            "theorem mem_iff {ring} ({ideal} : Ideal R){args} :\n    "
        )?;
        self.equivalence(input, basis, " ∈ I")?;
        if same {
            return writeln!(self, " := Iff.rfl");
        }
        writeln!(self, " := by\n  constructor")?;
        self.direction(input.len(), &proof.forward, tactic)?;
        self.direction(basis.len(), &proof.reverse, tactic)
    }

    fn span_eq<D: Domain<Coeff: fmt::Display>>(
        &mut self,
        [input, basis]: [&[Polynomial<D>]; 2],
        same: bool,
        ring: &str,
        args: &str,
        xs: &str,
    ) -> Output {
        write!(self, "\ntheorem span_eq {ring}{args} :\n    Ideal.span (")?;
        self.list(input, "")?;
        write!(self, " : Set R) =\n    Ideal.span (")?;
        self.list(basis, "")?;
        if same {
            return writeln!(self, " : Set R) := rfl");
        }
        let insert = if input.len().max(basis.len()) > 1 {
            ", Set.insert_subset_iff"
        } else {
            ""
        };
        let empty = if input.is_empty() || basis.is_empty() {
            ", Set.empty_subset"
        } else {
            ""
        };
        writeln!(
            self,
            " : Set R) := by\n  apply eq_of_forall_ge_iff\n  intro I\n  \
             simpa only [Ideal.span_le{insert}, Set.singleton_subset_iff{empty}] using! mem_iff I {xs}"
        )
    }

    fn zero_iff<D: Domain<Coeff: fmt::Display>>(
        &mut self,
        [input, basis]: [&[Polynomial<D>]; 2],
        same: bool,
        ring: &str,
        args: &str,
        xs: &str,
    ) -> Output {
        write!(self, "\ntheorem solutions_iff {ring}{args} :\n    ")?;
        self.equivalence(input, basis, " = (0 : R)")?;
        match (same, basis.is_empty()) {
            (true, _) => writeln!(self, " := Iff.rfl"),
            (false, true) => writeln!(self, " := by simp"),
            (false, false) => writeln!(
                self,
                " := by\n  simpa only [Ideal.mem_bot] using mem_iff (⊥ : Ideal R) {xs}"
            ),
        }
    }

    fn equivalence<D: Domain<Coeff: fmt::Display>>(
        &mut self,
        input: &[Polynomial<D>],
        basis: &[Polynomial<D>],
        suffix: &str,
    ) -> Output {
        self.list(input, suffix)?;
        write!(self, " ↔\n    ")?;
        self.list(basis, suffix)
    }

    fn direction<D: Domain<Coeff: fmt::Display>>(
        &mut self,
        n: usize,
        rows: &[Vec<Polynomial<D>>],
        tactic: &str,
    ) -> Output {
        self.hypotheses(n)?;
        match rows {
            [] => writeln!(self, "    trivial"),
            [row] => self.combination(row, "", tactic),
            _ => {
                write!(self, "    refine ⟨?_")?;
                (1..rows.len()).try_for_each(|_| write!(self, ", ?_"))?;
                writeln!(self, "⟩")?;
                rows.iter()
                    .try_for_each(|row| self.combination(row, "· ", tactic))
            }
        }
    }

    fn hypotheses(&mut self, n: usize) -> Output {
        match n {
            0 => writeln!(self, "  · intro _"),
            1 => writeln!(self, "  · intro h1"),
            _ => {
                write!(self, "  · rintro ⟨h1")?;
                for i in 2..=n {
                    write!(self, ", h{i}")?;
                }
                writeln!(self, "⟩")
            }
        }
    }

    fn combination<D: Domain<Coeff: fmt::Display>>(
        &mut self,
        row: &[Polynomial<D>],
        bullet: &str,
        tactic: &str,
    ) -> Output {
        write!(self, "    {bullet}exact by_combination (")?;
        let mut terms = row
            .iter()
            .enumerate()
            .filter(|(_, p)| !p.is_zero())
            .peekable();
        if terms.peek().is_none() {
            write!(self, "I.zero_mem")?;
        }
        let mut depth = 0;
        while let Some((i, poly)) = terms.next() {
            let (open, close) = if terms.peek().is_some() {
                depth += 1;
                ("I.add_mem (", ") (")
            } else {
                ("", "")
            };
            write!(self, "{open}I.mul_mem_left (")?;
            self.polynomial(poly)?;
            write!(self, ") h{}{close}", i + 1)?;
        }
        (0..depth).try_for_each(|_| write!(self, ")"))?;
        writeln!(self, ") (by {tactic})")
    }
}

fn arguments(xs: &str) -> String {
    if xs.is_empty() {
        String::new()
    } else {
        format!(" ({xs} : R)")
    }
}

fn coordinates(n: usize, sep: &str) -> String {
    (1..=n)
        .map(|i| format!("x{i}"))
        .collect::<Vec<_>>()
        .join(sep)
}

fn used_coordinates<'a, D: Domain + 'a>(
    n: usize,
    polys: impl Iterator<Item = &'a Polynomial<D>> + Clone,
    sep: &str,
) -> String {
    (0..n)
        .map(|i| {
            let used = polys
                .clone()
                .any(|p| p.terms().any(|(_, exps)| exps[i] != 0));
            format!("{}x{}", if used { "" } else { "_" }, i + 1)
        })
        .collect::<Vec<_>>()
        .join(sep)
}

fn lean_point_error(error: PointError) -> LeanError {
    match error {
        PointError::Record(error) => LeanError::Record(error),
        error => LeanError::Points(error),
    }
}
