//! The finite quotient algebra command.

use std::{
    io::{self, Write},
    time::Instant,
};

use clap::Args;
use serde::Serialize;
use sylvester::{
    Budget, Domain, Established, FiniteQuotient, GroebnerBasis, Parametrization, Polynomial,
    QuotientError, UnivariatePolynomial,
};

use super::{
    AnyRing, CliDomain, Fault, Format, Inspection, InspectionArgs, OutputArgs,
    basis_memory_estimate, of_expression, polynomial_memory_estimate, qualification, query,
};

/// Arguments for the finite quotient algebra command.
#[derive(Args)]
pub(super) struct QuotientArgs {
    #[command(flatten)]
    inspection: InspectionArgs,
    #[command(flatten)]
    out: OutputArgs,
    /// Write a JSON report.
    #[arg(long)]
    json: bool,
    /// Print the standard monomial staircase.
    #[arg(long)]
    standard_monomials: bool,
    /// Print the vector-space dimension.
    #[arg(long)]
    dimension: bool,
    /// Print the multiplication matrix of a polynomial.
    #[arg(long, visible_alias = "multiplication-matrix", value_name = "POLY")]
    matrix: Option<String>,
    /// Print the characteristic polynomial of multiplication by a polynomial.
    #[arg(long, visible_alias = "characteristic-polynomial", value_name = "POLY")]
    characteristic: Option<String>,
    /// Print the minimal polynomial of multiplication by a polynomial.
    #[arg(long, visible_alias = "minimal-polynomial", value_name = "POLY")]
    minimal: Option<String>,
    /// Express the variables as polynomials in EXPR if its powers span the quotient.
    /// For a leading minus sign, use --parametrize=-x.
    #[arg(long, value_name = "EXPR")]
    parametrize: Option<String>,
}

pub(super) fn command(started: Instant, args: QuotientArgs) -> Result<(), Fault> {
    if args.out.out_format != Format::Text {
        return Err(Fault::usage(
            "finite quotient results use labeled text output with --out-format text. Use --json for a JSON report",
        ));
    }
    let held = [
        &args.matrix,
        &args.characteristic,
        &args.minimal,
        &args.parametrize,
    ]
    .into_iter()
    .flatten()
    .fold(0usize, |bytes, text| bytes.saturating_add(text.capacity()));
    let mut inspection =
        Inspection::read(started, &args.inspection, args.out.output.as_deref(), held)?;
    match inspection.ring()? {
        AnyRing::Prime(ring) => {
            let basis = inspection.basis(ring)?;
            write_quotient(basis, &args, &inspection, None)
        }
        AnyRing::Rational(ring) => {
            let basis = inspection.basis(ring)?;
            let established = basis.lift().map(|lift| lift.established);
            write_quotient(basis, &args, &inspection, established)
        }
    }
}

enum ElementOperation {
    Matrix,
    Characteristic,
    Minimal,
}

impl ElementOperation {
    fn append<D: CliDomain>(
        self,
        output: &mut Report<'_>,
        quotient: &FiniteQuotient<D>,
        polynomial: &Polynomial<D>,
        budget: Budget,
        held: impl FnOnce(&[Option<D::Coeff>], usize) -> Result<Option<usize>, Fault>,
    ) -> Result<(), Fault> {
        let (name, value) = match self {
            Self::Matrix => {
                let value = quotient
                    .multiplication_matrix(polynomial, budget)
                    .map_err(of_quotient)?;
                return output.matrix(polynomial, value, held);
            }
            Self::Characteristic => (
                "characteristic_polynomial",
                quotient
                    .characteristic_polynomial(polynomial, budget)
                    .map_err(of_quotient)?,
            ),
            Self::Minimal => (
                "minimal_polynomial",
                quotient
                    .minimal_polynomial(polynomial, budget)
                    .map_err(of_quotient)?,
            ),
        };
        match output {
            Report::Text(text) => {
                let coefficients = value.coefficients();
                text.set_memory(held(coefficients, coefficients.len())?)?;
                append_line(text, name, value)
            }
            Report::Json(report) => {
                let coefficients = value.into_coefficients();
                report.set_memory(held(&coefficients, coefficients.capacity())?)?;
                report.field(
                    name,
                    &Spectrum {
                        element: query::Exact(polynomial),
                        coefficients: query::Sequence(coefficients.iter().map(query::Coefficient)),
                    },
                )
            }
        }
    }
}

#[derive(Serialize)]
struct Matrix<E, R> {
    element: E,
    rows: R,
}

#[derive(Serialize)]
struct Spectrum<E, C> {
    element: E,
    coefficients: C,
}

#[derive(Serialize)]
struct ParametrizationReport<P, M, V> {
    parameter: P,
    spans: bool,
    #[serde(skip_serializing_if = "Option::is_none")]
    minimal_polynomial: Option<M>,
    #[serde(skip_serializing_if = "Option::is_none")]
    variable_polynomials: Option<V>,
}

enum Report<'a> {
    Text(query::Report<'a>),
    Json(query::Report<'a>),
}

impl<'a> Report<'a> {
    fn start(
        args: &QuotientArgs,
        inspection: &'a Inspection<'_>,
        established: Option<Established>,
        held: usize,
    ) -> Result<Self, Fault> {
        if args.json {
            return inspection
                .report(query::Schema::Quotient, established, || held)
                .map(Self::Json);
        }
        let prefix = qualification(established, args.inspection.evidence.selected());
        let memory = inspection.report_memory(|| held.saturating_add(prefix.capacity()))?;
        let mut text = query::Report::empty(&inspection.deadline, memory);
        text.write_all(prefix.as_bytes())
            .map_err(query::output_fault)?;
        drop(prefix);
        text.set_memory(inspection.report_memory(|| held)?)?;
        Ok(Self::Text(text))
    }

    fn capacity(&self) -> usize {
        match self {
            Self::Text(report) | Self::Json(report) => report.capacity(),
        }
    }

    fn matrix<D: CliDomain>(
        &mut self,
        polynomial: &Polynomial<D>,
        value: sylvester::MultiplicationMatrix<D>,
        held: impl FnOnce(&[Option<D::Coeff>], usize) -> Result<Option<usize>, Fault>,
    ) -> Result<(), Fault> {
        match self {
            Self::Text(text) => {
                let entries = value.entries();
                text.set_memory(held(entries, entries.len())?)?;
                append_line(text, "matrix", value)
            }
            Self::Json(report) => {
                let width = value.dimension().max(1);
                let entries = value.into_entries();
                report.set_memory(held(&entries, entries.capacity())?)?;
                let rows = query::Sequence(
                    entries
                        .chunks(width)
                        .map(|row| query::Sequence(row.iter().map(query::Coefficient))),
                );
                report.field(
                    "matrix",
                    &Matrix {
                        element: query::Exact(polynomial),
                        rows,
                    },
                )
            }
        }
    }

    fn parametrization<D: CliDomain>(
        &mut self,
        parameter: &Polynomial<D>,
        value: Option<&Parametrization<D>>,
        memory: Option<usize>,
    ) -> Result<(), Fault> {
        match self {
            Self::Text(text) => {
                text.set_memory(memory)?;
                write_parametrization(text, parameter, value)
            }
            Self::Json(report) => {
                report.set_memory(memory)?;
                report.field(
                    "parametrization",
                    &ParametrizationReport {
                        parameter: query::Exact(parameter),
                        spans: value.is_some(),
                        minimal_polynomial: value
                            .map(|value| coefficients(value.minimal_polynomial())),
                        variable_polynomials: value.map(|value| {
                            query::Sequence(
                                value.variable_polynomials().iter().map(coefficients::<D>),
                            )
                        }),
                    },
                )
            }
        }
    }

    fn finish(
        self,
        args: &QuotientArgs,
        inspection: &Inspection<'_>,
        held: usize,
    ) -> Result<(), Fault> {
        let path = args.out.output.as_deref();
        match self {
            Report::Text(text) => text.publish(path, inspection.reporter),
            Report::Json(mut report) => {
                report.set_memory(inspection.report_memory(|| held)?)?;
                report.finish(path, inspection.reporter)
            }
        }
    }
}

fn append_line(
    text: &mut query::Report<'_>,
    name: &str,
    value: impl std::fmt::Display,
) -> Result<(), Fault> {
    writeln!(text, "{name}: {value}").map_err(query::output_fault)
}

fn coefficients<D: CliDomain>(polynomial: &UnivariatePolynomial<D>) -> impl Serialize + '_ {
    query::Sequence(polynomial.coefficients().iter().map(query::Coefficient))
}

fn write_parametrization<D: CliDomain>(
    text: &mut query::Report<'_>,
    parameter: &Polynomial<D>,
    value: Option<&Parametrization<D>>,
) -> Result<(), Fault> {
    append_line(text, "parameter", parameter)?;
    append_line(text, "spans", value.is_some())?;
    let Some(value) = value else { return Ok(()) };
    append_line(
        text,
        "parameter_minimal_polynomial(t)",
        value.minimal_polynomial(),
    )?;
    for (name, polynomial) in parameter
        .ring()
        .variables()
        .iter()
        .zip(value.variable_polynomials())
    {
        writeln!(text, "variable[{name}](t): {polynomial}").map_err(query::output_fault)?;
    }
    Ok(())
}

fn write_quotient<D: CliDomain>(
    basis: GroebnerBasis<D>,
    args: &QuotientArgs,
    inspection: &Inspection<'_>,
    established: Option<Established>,
) -> Result<(), Fault> {
    inspection.reporter.phase("quotient");
    let quotient = basis
        .finite_quotient(inspection.budget(basis_memory_estimate(&basis))?)
        .map_err(of_quotient)?;
    drop(basis);
    let held = inspection.limits.memory.map_or(0, |_| {
        size_of::<FiniteQuotient<D>>().saturating_add(quotient.estimated_heap_bytes())
    });
    let mut output = Report::start(args, inspection, established, held)?;
    append_elements(&mut output, &quotient, args, inspection, held)?;
    if let Some(expression) = &args.parametrize {
        append_parametrization(&mut output, &quotient, inspection, held, expression)?;
    }
    output.finish(args, inspection, held)
}

fn append_elements<D: CliDomain>(
    output: &mut Report<'_>,
    quotient: &FiniteQuotient<D>,
    args: &QuotientArgs,
    inspection: &Inspection<'_>,
    held: usize,
) -> Result<(), Fault> {
    let operations = [
        (args.matrix.as_deref(), "--matrix", ElementOperation::Matrix),
        (
            args.characteristic.as_deref(),
            "--characteristic",
            ElementOperation::Characteristic,
        ),
        (
            args.minimal.as_deref(),
            "--minimal",
            ElementOperation::Minimal,
        ),
    ];
    let has_operations =
        args.parametrize.is_some() || operations.iter().any(|(element, _, _)| element.is_some());
    append_basic_values(output, quotient, args, has_operations)?;
    for (element, flag, operation) in operations {
        let Some(element) = element else { continue };
        let capacity = output.capacity();
        let polynomial = parse_element(
            quotient,
            element,
            flag,
            inspection.budget(held.saturating_add(capacity))?,
        )?;
        // Each operator charges the quotient and the polynomial. After
        // it returns, those values stay live while the result is encoded.
        let budget = inspection.budget(capacity)?;
        operation.append(
            output,
            quotient,
            &polynomial,
            budget,
            |coefficients, slots| {
                inspection.report_memory(|| {
                    held.saturating_add(polynomial_memory_estimate(&polynomial))
                        .saturating_add(query::polynomial_scratch(&polynomial))
                        .saturating_add(query::coefficient_memory::<D>(coefficients, slots))
                })
            },
        )?;
    }
    Ok(())
}

fn parse_element<D: Domain>(
    quotient: &FiniteQuotient<D>,
    expression: &str,
    flag: &str,
    budget: Budget,
) -> Result<Polynomial<D>, Fault> {
    quotient
        .ring()
        .parse_polynomial_with_budget(expression, budget)
        .map_err(|error| {
            let fault = of_expression(error);
            Fault {
                message: format!("{flag}: {}", fault.message),
                ..fault
            }
        })
}

fn append_parametrization<D: CliDomain>(
    output: &mut Report<'_>,
    quotient: &FiniteQuotient<D>,
    inspection: &Inspection<'_>,
    held: usize,
    expression: &str,
) -> Result<(), Fault> {
    let capacity = output.capacity();
    let parameter = parse_element(
        quotient,
        expression,
        "--parametrize",
        inspection.budget(held.saturating_add(capacity))?,
    )?;
    let value = quotient
        .parametrize(&parameter, inspection.budget(capacity)?)
        .map_err(of_quotient)?;
    let memory = inspection.report_memory(|| {
        held.saturating_add(parametrization_memory(&parameter, value.as_ref()))
    })?;
    output.parametrization(&parameter, value.as_ref(), memory)
}

fn parametrization_memory<D: CliDomain>(
    parameter: &Polynomial<D>,
    value: Option<&Parametrization<D>>,
) -> usize {
    let held = polynomial_memory_estimate(parameter);
    let scratch = query::polynomial_scratch(parameter);
    let Some(value) = value else {
        return held.saturating_add(scratch);
    };
    let largest = std::iter::once(value.minimal_polynomial())
        .chain(value.variable_polynomials())
        .flat_map(|polynomial| polynomial.coefficients().iter().flatten())
        .map(D::coefficient_bytes)
        .max()
        .unwrap_or(0);
    held.saturating_add(size_of::<Parametrization<D>>())
        .saturating_add(value.estimated_heap_bytes())
        .saturating_add(scratch.max(query::decimal_scratch(largest)))
}

fn append_basic_values<D: Domain>(
    report: &mut Report<'_>,
    quotient: &FiniteQuotient<D>,
    args: &QuotientArgs,
    has_operations: bool,
) -> Result<(), Fault> {
    let default_output = !args.dimension && !args.standard_monomials && !has_operations;
    if args.dimension || default_output {
        let dimension = quotient.vector_space_dimension();
        match report {
            Report::Json(json) => json.field("vector_space_dimension", &dimension)?,
            Report::Text(text) => append_line(text, "dimension", dimension)?,
        }
    }
    if args.standard_monomials || default_output {
        return append_monomials(report, quotient);
    }
    Ok(())
}

fn append_monomials<D: Domain>(
    report: &mut Report<'_>,
    quotient: &FiniteQuotient<D>,
) -> Result<(), Fault> {
    match report {
        Report::Json(json) => json.field("standard_monomials", &quotient.standard_monomials()),
        Report::Text(text) => write_monomials(text, quotient).map_err(query::output_fault),
    }
}

fn write_monomials<D: Domain>(
    text: &mut query::Report<'_>,
    quotient: &FiniteQuotient<D>,
) -> io::Result<()> {
    text.write_all(b"standard_monomials: ")?;
    let monomials = quotient.standard_monomials();
    if monomials.is_empty() {
        text.write_all(b"[]")?;
    }
    for (index, exponents) in monomials.iter().enumerate() {
        if index > 0 {
            text.write_all(b", ")?;
        }
        write_monomial(text, exponents, quotient.ring().variables())?;
    }
    text.write_all(b"\n")
}

fn write_monomial(
    text: &mut query::Report<'_>,
    exponents: &[u16],
    names: &[String],
) -> io::Result<()> {
    let mut written = false;
    for (name, &exponent) in names.iter().zip(exponents).filter(|(_, exp)| **exp != 0) {
        if written {
            text.write_all(b"*")?;
        }
        text.write_all(name.as_bytes())?;
        if exponent > 1 {
            write!(text, "^{exponent}")?;
        }
        written = true;
    }
    if !written {
        text.write_all(b"1")?;
    }
    Ok(())
}

fn of_quotient(error: QuotientError) -> Fault {
    match error {
        QuotientError::RingMismatch => Fault::usage(error.to_string()),
        QuotientError::NotFinite
        | QuotientError::ExponentLimit { .. }
        | QuotientError::Timeout
        | QuotientError::MemoryLimitExceeded => Fault::limit(error.to_string()),
    }
}
