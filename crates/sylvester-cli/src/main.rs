//! `sylv`, the command line interface of the sylvester crate.
//!
//! The binary reads a polynomial system in one of four formats and
//! resolves one ring for the command. The domain is a type parameter in
//! the library, so every subcommand matches [`AnyRing`] once and branches
//! no further.
//!
//! `docs/rational-design.md` section 8 fixes the subcommands, the formats, the
//! ring resolution rules, and the exit codes.

#[path = "io.rs"]
mod bounded_io;
mod format;
mod output;
mod parse;
mod progress;
mod query;
mod quotient;
mod verify_input;

use output::{emit, write_text};
use std::io::{self, Read, Write};
use std::mem::size_of;
use std::num::NonZeroUsize;
use std::path::{Path, PathBuf};
use std::process::ExitCode;
use std::time::{Duration, Instant};

use clap::{ArgGroup, Args, Parser, Subcommand, ValueEnum};

use format::{DomainClaim, Format, Header, List, Reading, Rendered};
use sylvester::{
    Backend, BasisError, Budget, CertifyError, ComputeError, ComputeOptions, ComputeReport, Domain,
    EnvelopeError, EqualityCheck, EqualityCheckError, Established, ExpressionError, GroebnerBasis,
    HilbertError, HilbertSeries, LeanClaim, LeanError, LeanOptions, NormalFormError, PointError,
    Polynomial, PolynomialRing, PrimeField, PrimePoints, RationalCertifyError, RationalOptions,
    RationalStop, Rationals, ResultEnvelope, RingError, verify,
};

fn main() -> ExitCode {
    let started = Instant::now();
    let cli = Cli::parse();
    match run(started, cli) {
        Ok(()) => ExitCode::SUCCESS,
        Err(fault) => {
            if !fault.silent {
                eprintln!("sylv: {}", fault.message);
            }
            ExitCode::from(fault.code)
        }
    }
}

/// Why a command stopped, and the exit code that reports it.
///
/// The codes are the ones `docs/rational-design.md` section 8.4 lists: 1 for
/// certificate bytes the verifier rejected, 2 for usage and input, 3 for a
/// resource or structural limit, 4 for a defect in this crate, 5 for a
/// file that cannot be read or written, and 6 for an inconclusive outcome.
struct Fault {
    code: u8,
    message: String,
    /// A closed pipe gets no message. Every other fault writes one to
    /// standard error.
    silent: bool,
}

impl Fault {
    /// A certificate, an input comparison, or a Lean claim failed.
    fn rejected(message: impl Into<String>) -> Fault {
        Fault {
            code: 1,
            message: message.into(),
            silent: false,
        }
    }

    /// The command line, the input, or an operation the domain does not
    /// offer.
    fn usage(message: impl Into<String>) -> Fault {
        Fault {
            code: 2,
            message: message.into(),
            silent: false,
        }
    }

    /// A resource or structural limit.
    fn limit(message: impl Into<String>) -> Fault {
        Fault {
            code: 3,
            message: message.into(),
            silent: false,
        }
    }

    /// A defect in this crate.
    fn internal(message: impl Into<String>) -> Fault {
        Fault {
            code: 4,
            message: message.into(),
            silent: false,
        }
    }

    /// Certification could not confirm the candidate and did not refute it.
    fn inconclusive(message: impl Into<String>) -> Fault {
        Fault {
            code: 6,
            message: message.into(),
            silent: false,
        }
    }

    /// A file that cannot be read or written.
    fn io(message: impl Into<String>) -> Fault {
        Fault {
            code: 5,
            message: message.into(),
            silent: false,
        }
    }

    /// A reader of the output stopped. The code reports it and nothing is
    /// printed, so `sylv gb system.ms | head` stays quiet.
    fn broken_pipe() -> Fault {
        Fault {
            code: 5,
            message: "the reader of the output closed the pipe".to_string(),
            silent: true,
        }
    }

    /// Map an I/O error. A broken pipe is silent.
    fn of_io(context: &str, error: &io::Error) -> Fault {
        if error.kind() == io::ErrorKind::BrokenPipe {
            return Fault::broken_pipe();
        }
        Fault::io(format!("{context}: {error}"))
    }
}

#[derive(Parser)]
#[command(
    name = "sylv",
    version,
    about = "Gröbner bases and finite quotient algebras over prime fields and rationals",
    long_about = "Compute Gröbner bases and inspect finite quotient algebras under the grevlex order.\n\
        Certify bases, verify certificates, and export saved results to Lean.\n\n\
        A system is read from a file or from standard input in one of four formats:\n\
        ms (msolve), syl (the benchmark format), text (the crate's own syntax),\n\
        and json (a sylv-result-v1 computation record).\n\
        The ring comes from the input when the format carries one, and from\n\
        --modulus or --rationals when it does not."
)]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    /// Compute the reduced Gröbner basis of an ideal.
    #[command(alias = "basis")]
    Gb(GbArgs),
    /// Certify a computed or supplied basis.
    ///
    /// Save the accepted certificate with --certificate or JSON output.
    Certify(CertifyArgs),
    /// Reduce a polynomial modulo a basis and print the remainder.
    ///
    /// Select text, ms, or syl with --out-format. With --quotients, use
    /// the default text output or --json.
    #[command(name = "normal-form", alias = "nf")]
    NormalForm(NormalFormArgs),
    /// Report whether a polynomial belongs to the ideal a basis generates.
    Member(MemberArgs),
    /// Print the Hilbert series of the quotient by the leading monomial
    /// ideal.
    Hilbert(HilbertArgs),
    /// Print the Krull dimension of the quotient by an ideal.
    Dim(HilbertArgs),
    /// Inspect a finite-dimensional quotient algebra.
    ///
    /// Use the default labeled text output or --json.
    #[command(alias = "standard-monomials")]
    Quotient(quotient::QuotientArgs),
    /// Export a saved JSON result as Lean source.
    ///
    /// With --claim points, Lean checks the solutions of the input and
    /// basis over Fin p. With --claim ideal, Mathlib checks ideal equality
    /// from polynomial identities. Neither proves the Gröbner property.
    /// Save a record with 'sylv gb SYSTEM -o result.json'. Run Lean on the
    /// exported file to check the proof.
    Lean(LeanArgs),
    /// List the prime-field points of a saved JSON result.
    ///
    /// Check the input and basis at every assignment. Equal point sets
    /// do not imply equal ideals. Use --json for ordered coordinates.
    Points(PointsArgs),
    /// Check a raw certificate or one attached to a JSON record.
    Verify(VerifyArgs),
}

/// The input system, the ring flags, and the limits of one computation.
#[derive(Args)]
struct SystemArgs {
    /// The file to read, or `-` for standard input.
    #[arg(value_name = "FILE", default_value = "-")]
    input: String,
    /// The format of FILE. The default is the extension of FILE, or text
    /// on standard input.
    #[arg(long, value_name = "F")]
    in_format: Option<Format>,
    #[command(flatten)]
    ring: RingArgs,
    #[command(flatten)]
    engine: EngineArgs,
    #[command(flatten)]
    limits: LimitArgs,
    #[command(flatten)]
    progress: progress::ProgressArgs,
}

/// Where a polynomial system goes.
#[derive(Args)]
struct OutputArgs {
    /// The format of the output.
    #[arg(long, value_name = "F", default_value_t = Format::Text, conflicts_with = "json", hide_possible_values = true)]
    out_format: Format,
    /// Write to this file instead of standard output.
    #[arg(short = 'o', long, value_name = "PATH")]
    output: Option<PathBuf>,
}

/// Where a computation result goes.
#[derive(Args)]
struct BasisOutputArgs {
    /// The output format. It defaults to the format of the file extension
    /// when recognized, or text.
    #[arg(long, value_name = "F")]
    out_format: Option<Format>,
    /// Write to this file instead of standard output.
    #[arg(short = 'o', long, value_name = "PATH")]
    output: Option<PathBuf>,
}

impl BasisOutputArgs {
    fn resolve(self) -> OutputArgs {
        let out_format = self
            .out_format
            .or_else(|| self.output.as_deref().and_then(Format::of_path))
            .unwrap_or(Format::Text);
        OutputArgs {
            out_format,
            output: self.output,
        }
    }
}

/// The coefficient domain, when no source names one.
#[derive(Args)]
struct RingArgs {
    /// The prime field modulus.
    #[arg(long, value_name = "P", conflicts_with = "rationals")]
    modulus: Option<u64>,
    /// Compute over the rational numbers.
    #[arg(long)]
    rationals: bool,
}

/// What the engine does.
#[derive(Args)]
struct EngineArgs {
    /// The backend of the computation. The default is f4.
    #[arg(long)]
    backend: Option<BackendArg>,
    /// Compute on this many threads. The default is the rayon global pool.
    #[arg(long, value_name = "N")]
    threads: Option<usize>,
    /// The stopping rule of the rational engine. The default is contains-input.
    #[arg(long)]
    stop: Option<StopArg>,
    /// The number of further primes the stopping rule observes. The
    /// default is 2.
    #[arg(long, value_name = "N")]
    extra_primes: Option<NonZeroUsize>,
}

/// The deadline and the memory limit of the whole command.
#[derive(Args, Clone, Copy)]
struct LimitArgs {
    /// Stop the command after this many seconds.
    #[arg(long, value_name = "SECS")]
    timeout: Option<f64>,
    /// Stop the command once the live data passes this many bytes.
    #[arg(
        long,
        alias = "memory-limit",
        value_name = "BYTES",
        value_parser = parse::bytes
    )]
    memory: Option<usize>,
}

impl LimitArgs {
    fn reserve(&mut self, held: usize) -> Result<(), Fault> {
        if let Some(memory) = &mut self.memory {
            *memory = memory.checked_sub(held).ok_or_else(parse_memory_fault)?;
        }
        Ok(())
    }
}

#[derive(Args)]
struct GbArgs {
    #[command(flatten)]
    system: SystemArgs,
    #[command(flatten)]
    out: BasisOutputArgs,
    /// Run the certified path: an isolated verifier accepts the basis
    /// before it is printed.
    #[arg(long)]
    certified: bool,
    /// Write the accepted certificate to this file. It implies
    /// --certified.
    #[arg(long, value_name = "PATH")]
    certificate: Option<PathBuf>,
    /// Write the counters of the run to standard error.
    #[arg(long)]
    report: bool,
    /// Run the exact rational ideal equality check after computing a basis.
    #[arg(long)]
    check_equality: bool,
}

#[derive(Args)]
struct CertifyArgs {
    #[command(flatten)]
    system: SystemArgs,
    #[command(flatten)]
    out: BasisOutputArgs,
    /// Write the accepted certificate to this file.
    #[arg(long, value_name = "PATH")]
    certificate: Option<PathBuf>,
    /// Certify the basis in this file instead of computing one. The
    /// system must be over the rational numbers.
    #[arg(long, value_name = "BASIS_FILE")]
    basis: Option<String>,
    /// The format of the basis file. The default is the extension, or text
    /// on standard input.
    #[arg(long, value_name = "F", requires = "basis")]
    basis_format: Option<Format>,
}

/// A basis and one polynomial, from two sources.
#[derive(Args)]
#[command(group(ArgGroup::new("expression").required(true).args(["poly", "poly_file"])))]
struct DivideArgs {
    /// The file the basis comes from.
    #[arg(long, value_name = "BASIS_FILE")]
    basis: String,
    /// The format of the basis file. The default is the extension, or text
    /// on standard input.
    #[arg(long, value_name = "F")]
    basis_format: Option<Format>,
    #[command(flatten)]
    evidence: QueryCheckArgs,
    /// The polynomial in the ring. For a leading minus sign, use --poly=-x.
    #[arg(long, value_name = "TEXT")]
    poly: Option<String>,
    /// A file with exactly one polynomial. JSON supplies its saved basis.
    #[arg(long, value_name = "FILE")]
    poly_file: Option<String>,
    /// The format of the polynomial file. The default is the extension, or
    /// text on standard input.
    #[arg(long, value_name = "F")]
    in_format: Option<Format>,
    #[command(flatten)]
    ring: RingArgs,
    #[command(flatten)]
    limits: LimitArgs,
    #[command(flatten)]
    progress: progress::ProgressArgs,
    /// Write a JSON report.
    #[arg(long)]
    json: bool,
}

#[derive(Args)]
struct NormalFormArgs {
    #[command(flatten)]
    divide: DivideArgs,
    #[command(flatten)]
    out: OutputArgs,
    /// Print each division quotient together with the remainder.
    #[arg(long)]
    quotients: bool,
}

#[derive(Args)]
struct MemberArgs {
    #[command(flatten)]
    divide: DivideArgs,
    /// Write to this file instead of standard output.
    #[arg(short = 'o', long, value_name = "PATH")]
    output: Option<PathBuf>,
}

#[derive(Args)]
struct InspectionArgs {
    #[command(flatten)]
    system: SystemArgs,
    /// Read and check a basis. Omit --backend, --threads, --stop, and --extra-primes.
    #[arg(long)]
    from_basis: bool,
    #[command(flatten)]
    evidence: QueryCheckArgs,
}

#[derive(Args)]
struct QueryCheckArgs {
    /// Check ideal equality with the original generators. A saved basis
    /// must be a JSON record with its input.
    #[arg(long)]
    check_equality: bool,
    /// Verify the attached certificate and match the input and basis to
    /// the JSON record. Use with --basis or --from-basis.
    #[arg(long, conflicts_with = "check_equality")]
    verify_certificate: bool,
    /// Limit the certificate bytes passed to the verifier.
    #[arg(long, requires = "verify_certificate", value_name = "N", value_parser = parse::bytes)]
    max_bytes: Option<usize>,
    /// Limit the verifier's charged work units.
    #[arg(long, requires = "verify_certificate", value_name = "N")]
    max_work_units: Option<u64>,
}

impl QueryCheckArgs {
    fn selected(&self) -> Option<query::InputCheck> {
        if self.verify_certificate {
            Some(query::InputCheck::Certificate {
                max_bytes: self.max_bytes,
                max_work_units: self.max_work_units,
            })
        } else {
            self.check_equality.then_some(query::InputCheck::Exact)
        }
    }
}

#[derive(Args)]
struct HilbertArgs {
    #[command(flatten)]
    inspection: InspectionArgs,
    /// Write to this file instead of standard output.
    #[arg(short = 'o', long, value_name = "PATH")]
    output: Option<PathBuf>,
    /// Write a JSON report.
    #[arg(long)]
    json: bool,
}

#[derive(Args)]
struct RecordArgs {
    /// The JSON record, or `-` for standard input.
    #[arg(value_name = "RECORD", default_value = "-")]
    input: String,
    /// Write to PATH instead of standard output.
    #[arg(short = 'o', long, value_name = "PATH")]
    output: Option<PathBuf>,
    #[command(flatten)]
    limits: LimitArgs,
    #[command(flatten)]
    progress: progress::ProgressArgs,
}

#[derive(Args)]
struct LeanArgs {
    #[command(flatten)]
    record: RecordArgs,
    /// Place the theorems under Sylvester.NAME.
    #[arg(long, value_name = "NAME", default_value = LeanOptions::default().namespace)]
    namespace: String,
    /// Prove ideal equality for a reduced basis, or list prime-field solutions.
    #[arg(long, value_name = "ideal|points", default_value = "ideal")]
    claim: String,
    /// Prove that EXPR equals its remainder on solutions of the input.
    /// Repeat for several expressions. For a leading minus sign, use --reduce=-x.
    #[arg(long, value_name = "EXPR")]
    reduce: Vec<String>,
    /// With --claim points, cap the grid p^n, including nonsolutions.
    /// The default is 4096.
    #[arg(long)]
    max_points: Option<usize>,
}

#[derive(Args)]
struct PointsArgs {
    #[command(flatten)]
    record: RecordArgs,
    /// Write a `sylv-points-v1` JSON report.
    #[arg(long)]
    json: bool,
    /// Cap the grid p^n, including nonsolutions.
    #[arg(long, default_value_t = PrimePoints::DEFAULT_MAX_POINTS)]
    max_points: usize,
}

#[derive(Args)]
struct VerifyArgs {
    /// A raw certificate or JSON record with an attached certificate.
    /// Use `-` for standard input.
    #[arg(value_name = "CERT")]
    certificate: String,
    /// Compare the verified input with this file, or `-` for standard input.
    #[arg(long, value_name = "INPUT")]
    against: Option<String>,
    /// The format of INPUT. The default is the extension, or text on standard input.
    #[arg(long, value_name = "F", requires = "against")]
    against_format: Option<Format>,
    #[command(flatten)]
    ring: RingArgs,
    /// Limit the bytes read, including any JSON wrapper.
    #[arg(long, value_name = "N", value_parser = parse::bytes)]
    max_bytes: Option<usize>,
    /// Stop the verifier after it charges this many work units. The
    /// default is the verifier's default cap. A stop on this cap carries no
    /// verdict.
    #[arg(long, value_name = "N")]
    max_work_units: Option<u64>,
    /// Stop the verifier after this many seconds.
    #[arg(long, value_name = "SECS")]
    timeout: Option<f64>,
    /// Print the basis in text, ms, or syl format.
    #[arg(long, value_name = "F", default_value_t = Format::Text, hide_possible_values = true)]
    out_format: Format,
    /// Write to this file instead of standard output.
    #[arg(short = 'o', long, value_name = "PATH")]
    output: Option<PathBuf>,
    /// Write a JSON verification report instead of printing the basis.
    #[arg(long, conflicts_with_all = ["quiet", "out_format"])]
    json: bool,
    /// Suppress standard output, progress, and acceptance messages. Honor --output.
    #[arg(long)]
    quiet: bool,
    #[command(flatten)]
    progress: progress::ProgressArgs,
}

#[derive(Clone, Copy, ValueEnum)]
enum BackendArg {
    /// The F4 engine, which writes `sylv-gb-cert-v2`.
    F4,
    /// The classic F5 oracle, which writes `sylv-gb-cert-v1`.
    Classic,
}

impl From<BackendArg> for Backend {
    fn from(backend: BackendArg) -> Backend {
        match backend {
            BackendArg::F4 => Backend::F4,
            BackendArg::Classic => Backend::Classic,
        }
    }
}

#[derive(Clone, Copy, ValueEnum)]
enum StopArg {
    /// Stop when the lift is unchanged over the extra primes.
    Unchanged,
    /// Check that the unchanged lift is the reduced basis of an ideal containing the input.
    ContainsInput,
}

fn run(started: Instant, cli: Cli) -> Result<(), Fault> {
    match cli.command {
        Command::Gb(args) => {
            let certified = args.certified || args.certificate.is_some();
            if args.report && certified {
                return Err(Fault::usage(
                    "the certified path reports no counters, so --report does not apply with --certified",
                ));
            }
            if args.check_equality && certified {
                return Err(Fault::usage(
                    "--check-equality does not apply with --certified, because the certificate is the check",
                ));
            }
            basis_command(
                started,
                args.system,
                args.out.resolve(),
                BasisRequest {
                    certified,
                    certificate: args.certificate,
                    report: args.report,
                    check_equality: args.check_equality,
                    basis: None,
                },
            )
        }
        Command::Certify(args) => basis_command(
            started,
            args.system,
            args.out.resolve(),
            BasisRequest {
                certified: true,
                certificate: args.certificate,
                report: false,
                check_equality: false,
                basis: args.basis.map(|path| BasisFile {
                    path,
                    format: args.basis_format,
                }),
            },
        ),
        Command::NormalForm(args) => divide_command(
            started,
            args.divide,
            if args.quotients {
                Divide::Quotients(args.out)
            } else {
                Divide::Remainder(args.out)
            },
        ),
        Command::Member(args) => divide_command(started, args.divide, Divide::Member(args.output)),
        Command::Hilbert(args) => hilbert_command(started, args, Report::Series),
        Command::Dim(args) => hilbert_command(started, args, Report::Dimension),
        Command::Quotient(args) => quotient::command(started, args),
        Command::Lean(args) => lean_command(started, args),
        Command::Points(args) => points_command(started, args),
        Command::Verify(args) => verify_command(started, args),
    }
}

/// The deadline of the whole command.
///
/// The binary takes one instant at start and hands the remaining time to
/// every library call.
struct Deadline {
    started: Instant,
    timeout: Option<Duration>,
}

impl Deadline {
    fn new(started: Instant, seconds: Option<f64>) -> Result<Deadline, Fault> {
        let timeout = match seconds {
            None => None,
            // try_from_secs_f64 rejects a negative, an infinite, a NaN,
            // and a value past what a duration holds. from_secs_f64
            // panics on each of them.
            Some(seconds) => match Duration::try_from_secs_f64(seconds) {
                Ok(timeout) => Some(timeout),
                Err(_) => {
                    return Err(Fault::usage(
                        "--timeout takes a count of seconds that is zero or more and fits a duration",
                    ));
                }
            },
        };
        Ok(Deadline { started, timeout })
    }

    /// The time the command has left, or an exhausted deadline.
    fn remaining(&self) -> Result<Option<Duration>, Fault> {
        match self.timeout {
            None => Ok(None),
            Some(timeout) => timeout
                .checked_sub(self.started.elapsed())
                .filter(|left| !left.is_zero())
                .map(Some)
                .ok_or_else(|| Fault::limit("the command passed its deadline")),
        }
    }

    /// The budget of one library call.
    fn budget(&self, limits: &LimitArgs) -> Result<Budget, Fault> {
        let mut budget = self.timed_budget()?;
        if let Some(bytes) = limits.memory {
            budget = budget.memory_limit(bytes);
        }
        Ok(budget)
    }

    fn timed_budget(&self) -> Result<Budget, Fault> {
        let mut budget = Budget::new();
        if let Some(remaining) = self.remaining()? {
            budget = budget.timeout(remaining);
        }
        Ok(budget)
    }

    fn absolute(&self) -> Option<Instant> {
        self.timeout
            .and_then(|timeout| self.started.checked_add(timeout))
    }
}

/// One ring over the two domains.
///
/// The binary learns the domain at run time, so every subcommand matches
/// this enum once.
enum AnyRing {
    Prime(PolynomialRing<PrimeField>),
    Rational(PolynomialRing<Rationals>),
}

trait CliDomain: Domain<Coeff: std::fmt::Display> {
    fn coefficient_bytes(value: &Self::Coeff) -> usize;

    fn checked_basis(
        ring: &PolynomialRing<Self>,
        polynomials: Vec<Polynomial<Self>>,
        budget: Budget,
    ) -> Result<GroebnerBasis<Self>, BasisError>;

    fn checked_record_basis(
        record: &ResultEnvelope,
        budget: Budget,
    ) -> Result<GroebnerBasis<Self>, EnvelopeError>;

    fn verified_record_basis(
        record: ResultEnvelope,
        names: &[String],
        caps: &verify::Limits,
        budget: impl Fn() -> Result<Budget, Fault>,
    ) -> Result<GroebnerBasis<Self>, Fault>;

    fn compute_basis(
        ideal: &sylvester::Ideal<Self>,
        engine: &EngineArgs,
        budget: Budget,
    ) -> Result<GroebnerBasis<Self>, Fault>;
}

impl CliDomain for PrimeField {
    fn coefficient_bytes(_: &Self::Coeff) -> usize {
        0
    }

    fn checked_basis(
        ring: &PolynomialRing<Self>,
        polynomials: Vec<Polynomial<Self>>,
        budget: Budget,
    ) -> Result<GroebnerBasis<Self>, BasisError> {
        GroebnerBasis::<PrimeField>::from_polynomials(ring, polynomials, budget)
    }

    fn checked_record_basis(
        record: &ResultEnvelope,
        budget: Budget,
    ) -> Result<GroebnerBasis<Self>, EnvelopeError> {
        record.check_prime(budget).map(EqualityCheck::into_basis)
    }

    fn verified_record_basis(
        record: ResultEnvelope,
        names: &[String],
        caps: &verify::Limits,
        budget: impl Fn() -> Result<Budget, Fault>,
    ) -> Result<GroebnerBasis<Self>, Fault> {
        let verified = record
            .verify_prime(caps, budget()?)
            .map_err(of_record_verification)?;
        drop(record);
        let ring = PolynomialRing::prime_field(verified.modulus(), names).map_err(of_ring)?;
        ring.import_verified(&verified, budget()?)
            .map(|(_, basis)| basis)
            .map_err(of_basis)
    }

    fn compute_basis(
        ideal: &sylvester::Ideal<Self>,
        engine: &EngineArgs,
        budget: Budget,
    ) -> Result<GroebnerBasis<Self>, Fault> {
        ideal
            .groebner_basis(compute_options_with_budget(engine, budget)?)
            .map_err(of_compute)
    }
}

impl CliDomain for Rationals {
    fn coefficient_bytes(value: &Self::Coeff) -> usize {
        query::integer_bytes(value.numer().bits())
            .saturating_add(query::integer_bytes(value.denom().bits()))
    }

    fn checked_basis(
        ring: &PolynomialRing<Self>,
        polynomials: Vec<Polynomial<Self>>,
        budget: Budget,
    ) -> Result<GroebnerBasis<Self>, BasisError> {
        GroebnerBasis::<Rationals>::from_polynomials(ring, polynomials, budget)
    }

    fn checked_record_basis(
        record: &ResultEnvelope,
        budget: Budget,
    ) -> Result<GroebnerBasis<Self>, EnvelopeError> {
        record.check_rational(budget).map(EqualityCheck::into_basis)
    }

    fn verified_record_basis(
        record: ResultEnvelope,
        names: &[String],
        caps: &verify::Limits,
        budget: impl Fn() -> Result<Budget, Fault>,
    ) -> Result<GroebnerBasis<Self>, Fault> {
        let verified = record
            .verify_rational(caps, budget()?)
            .map_err(of_record_verification)?;
        drop(record);
        let ring = PolynomialRing::rationals(names).map_err(of_ring)?;
        ring.import_verified(&verified, budget()?)
            .map(|(_, basis)| basis)
            .map_err(of_basis)
    }

    fn compute_basis(
        ideal: &sylvester::Ideal<Self>,
        engine: &EngineArgs,
        budget: Budget,
    ) -> Result<GroebnerBasis<Self>, Fault> {
        let compute = compute_options_with_budget(engine, budget)?;
        ideal
            .groebner_basis(rational_options_with_compute(engine, compute)?)
            .map_err(of_compute)
    }
}

/// A source and what it holds.
struct Source {
    origin: String,
    reading: Reading,
}

/// The ring one command computes in.
struct Resolved {
    names: Vec<String>,
    domain: DomainClaim,
}

fn validate_paths(
    first: &str,
    second: Option<&str>,
    output: Option<&Path>,
    certificate: Option<&Path>,
) -> Result<(), Fault> {
    if first == "-" && second == Some("-") {
        return Err(Fault::usage(
            "two sources read standard input, one stream carries one input",
        ));
    }
    if let (Some(cert), Some(out)) = (certificate, output)
        && bounded_io::same_target(cert, out)
    {
        return Err(Fault::usage(
            "the certificate and result output must use different paths",
        ));
    }
    for path in [output, certificate].into_iter().flatten() {
        for input in std::iter::once(first).chain(second) {
            if input != "-" && bounded_io::same_target(Path::new(input), path) {
                return Err(Fault::usage(format!(
                    "input {input} and output {} must use different paths",
                    path.display()
                )));
            }
        }
    }
    Ok(())
}

fn load(
    input: &str,
    declared: Option<Format>,
    budget: Budget,
    memory: Option<usize>,
    deadline: &Deadline,
    held: usize,
) -> Result<Source, Fault> {
    let read_memory = memory.map(|limit| limit.saturating_sub(held));
    let (origin, text, format) = if input == "-" {
        let text = read_source_text(
            io::stdin(),
            "standard input",
            read_memory,
            deadline.absolute(),
        )?;
        (
            "standard input".to_string(),
            text,
            declared.unwrap_or(Format::Text),
        )
    } else {
        let path = Path::new(input);
        let format = match declared {
            Some(format) => format,
            None => Format::of_path(path).ok_or_else(|| {
                Fault::usage(format!(
                    "{input} has no format extension, name the format with a format option"
                ))
            })?,
        };
        let text = bounded_io::read_path_text(
            path,
            bounded_io::ReadLimits::new(deadline.absolute(), read_memory, None),
        )
        .map_err(|error| of_source_read(input, error))?;
        (input.to_string(), text, format)
    };
    let reading_budget =
        budget_for_held_source(budget, held.saturating_add(text.capacity()), memory);
    let reading = format::read_with_budget(format, &origin, &text, reading_budget)
        .map_err(|error| of_format_read(&origin, error))?;
    Ok(Source { origin, reading })
}

fn budget_for_held_source(budget: Budget, held: usize, memory: Option<usize>) -> Budget {
    match memory {
        Some(limit) => budget.memory_limit(limit.saturating_sub(held)),
        None => budget,
    }
}

fn read_source_text<R: Read>(
    reader: R,
    origin: &str,
    memory: Option<usize>,
    deadline: Option<Instant>,
) -> Result<String, Fault> {
    bounded_io::read_text(reader, bounded_io::ReadLimits::new(deadline, memory, None))
        .map_err(|error| of_source_read(origin, error))
}

/// Resolve the one ring of a command.
///
/// Three rules, in order. Every source that names a part of the ring must
/// name the same one. If a source names the coefficient domain, `--modulus`
/// and `--rationals` do not apply. If no source names one, exactly one of
/// the two is required.
///
/// A source that names no variables takes the names of a source that does,
/// and `x1 .. xn` when no source names any.
fn resolve(sources: &[&Source], ring: &RingArgs) -> Result<Resolved, Fault> {
    let names = resolve_names(sources)?;
    let claimed = resolve_claimed_domain(sources)?;
    let domain = select_domain(claimed, ring)?;
    let names = match names {
        Some(names) => names,
        None => resolve_counted_names(sources)?,
    };
    validate_variable_counts(sources, names.len())?;
    Ok(Resolved { names, domain })
}

fn resolve_names(sources: &[&Source]) -> Result<Option<Vec<String>>, Fault> {
    let mut named: Option<(&str, &[String])> = None;
    for source in sources {
        let Some(names) = source.reading.names() else {
            continue;
        };
        match named {
            None => named = Some((&source.origin, names)),
            Some((first, first_names)) if first_names != names => {
                return Err(Fault::usage(format!(
                    "{first} and {} name different variables",
                    source.origin
                )));
            }
            Some(_) => {}
        }
    }
    Ok(named.map(|(_, names)| names.to_vec()))
}

fn resolve_claimed_domain<'a>(
    sources: &'a [&'a Source],
) -> Result<Option<(&'a str, DomainClaim)>, Fault> {
    let mut claimed: Option<(&str, DomainClaim)> = None;
    for source in sources {
        let Some(domain) = source.reading.domain else {
            continue;
        };
        match claimed {
            None => claimed = Some((&source.origin, domain)),
            Some((first, first_domain)) if first_domain != domain => {
                return Err(Fault::usage(format!(
                    "{first} names {first_domain}, and {} names {domain}",
                    source.origin
                )));
            }
            Some(_) => {}
        }
    }
    Ok(claimed)
}

fn select_domain(
    claimed: Option<(&str, DomainClaim)>,
    ring: &RingArgs,
) -> Result<DomainClaim, Fault> {
    let flag = match (ring.modulus, ring.rationals) {
        (Some(modulus), _) => Some(DomainClaim::Prime(modulus)),
        (None, true) => Some(DomainClaim::Rationals),
        (None, false) => None,
    };
    match (claimed, flag) {
        (Some((origin, _)), Some(_)) => Err(Fault::usage(format!(
            "{origin} names the coefficient domain, so --modulus and --rationals do not apply"
        ))),
        (Some((_, domain)), None) => Ok(domain),
        (None, Some(flag)) => Ok(flag),
        (None, None) => Err(Fault::usage(
            "no source names a coefficient domain, so --modulus or --rationals is required",
        )),
    }
}

fn resolve_counted_names(sources: &[&Source]) -> Result<Vec<String>, Fault> {
    let mut counted: Option<(&str, usize)> = None;
    for source in sources {
        let Some(count) = source.reading.nvars else {
            continue;
        };
        match counted {
            None => counted = Some((&source.origin, count)),
            Some((first, first_count)) if first_count != count => {
                return Err(Fault::usage(format!(
                    "{first} names {first_count} variables, and {} names {count}",
                    source.origin
                )));
            }
            Some(_) => {}
        }
    }
    let (_, count) = counted.ok_or_else(|| {
        Fault::usage(
            "no source names the variables, a text source names them in a \"# vars:\" line",
        )
    })?;
    Ok((1..=count).map(|index| format!("x{index}")).collect())
}

fn validate_variable_counts(sources: &[&Source], ring_count: usize) -> Result<(), Fault> {
    for source in sources {
        if let Some(count) = source.reading.nvars
            && count != ring_count
        {
            return Err(Fault::usage(format!(
                "{} names {count} variables, the ring has {}",
                source.origin, ring_count
            )));
        }
    }
    Ok(())
}

/// Build the ring the command computes in.
fn build_ring(resolved: &Resolved) -> Result<AnyRing, Fault> {
    match resolved.domain {
        DomainClaim::Prime(modulus) => PolynomialRing::prime_field(modulus, &resolved.names)
            .map(AnyRing::Prime)
            .map_err(of_ring),
        DomainClaim::Rationals => PolynomialRing::rationals(&resolved.names)
            .map(AnyRing::Rational)
            .map_err(of_ring),
    }
}

/// Parse the polynomials of one source in the command's ring.
fn parse<D: Domain>(
    ring: &PolynomialRing<D>,
    source: &Source,
    list: List,
    deadline: &Deadline,
    limits: &LimitArgs,
) -> Result<Vec<Polynomial<D>>, Fault> {
    parse_with_held(ring, source, list, deadline, limits, 0)
}

fn parse_with_held<D: Domain>(
    ring: &PolynomialRing<D>,
    source: &Source,
    list: List,
    deadline: &Deadline,
    limits: &LimitArgs,
    extra_held: usize,
) -> Result<Vec<Polynomial<D>>, Fault> {
    let values = source.reading.body.select(list);
    let count = values.len();
    let mut retained = source_memory_estimate(source).saturating_add(extra_held);
    retained = retained.saturating_add(count.saturating_mul(size_of::<Polynomial<D>>()));
    check_parse_memory(limits.memory, retained)?;
    let mut polynomials = Vec::with_capacity(count);
    for index in 0..count {
        let expression = values
            .expression(&source.origin, index, ring.variables())
            .map_err(Fault::usage)?;
        let transient_bytes = match &expression {
            std::borrow::Cow::Borrowed(_) => 0,
            std::borrow::Cow::Owned(value) => value.capacity(),
        };
        let expression_budget = parse_budget(deadline, limits, retained, transient_bytes)?;
        let polynomial =
            parse_source_polynomial(ring, source, index, &expression, expression_budget)?;
        retained = retained.saturating_add(polynomial_memory_estimate(&polynomial));
        check_parse_memory(limits.memory, retained)?;
        polynomials.push(polynomial);
    }
    Ok(polynomials)
}

fn parse_source_polynomial<D: Domain>(
    ring: &PolynomialRing<D>,
    source: &Source,
    index: usize,
    expression: &str,
    budget: Budget,
) -> Result<Polynomial<D>, Fault> {
    ring.parse_polynomial_with_budget(expression, budget)
        .map_err(|error| {
            let fault = of_expression(error);
            Fault {
                message: format!(
                    "{} polynomial {}: {}",
                    source.origin,
                    index + 1,
                    fault.message
                ),
                ..fault
            }
        })
}

fn parse_budget(
    deadline: &Deadline,
    limits: &LimitArgs,
    retained: usize,
    expression_bytes: usize,
) -> Result<Budget, Fault> {
    let mut budget = deadline.budget(limits)?;
    if let Some(limit) = limits.memory {
        let held = retained.saturating_add(expression_bytes);
        let available = limit.checked_sub(held).ok_or_else(parse_memory_fault)?;
        budget = budget.memory_limit(available);
    }
    Ok(budget)
}

fn check_parse_memory(limit: Option<usize>, retained: usize) -> Result<(), Fault> {
    if limit.is_some_and(|limit| retained > limit) {
        Err(parse_memory_fault())
    } else {
        Ok(())
    }
}

fn parse_memory_fault() -> Fault {
    Fault::limit("the parsed input passed its memory limit")
}

fn names_memory(names: &Vec<String>) -> usize {
    names.iter().fold(
        names.capacity().saturating_mul(size_of::<String>()),
        |bytes, name| bytes.saturating_add(name.capacity()),
    )
}

fn source_memory_estimate(source: &Source) -> usize {
    let mut bytes = size_of::<Source>().saturating_add(source.origin.capacity());
    if let Some(names) = &source.reading.names {
        bytes = bytes.saturating_add(names_memory(names));
    }
    match &source.reading.body {
        format::Body::Expressions(expressions) => bytes
            .saturating_add(expressions.capacity().saturating_mul(size_of::<String>()))
            .saturating_add(expressions.iter().fold(0, |bytes, expression| {
                bytes.saturating_add(expression.capacity())
            })),
        format::Body::Terms(polynomials) => bytes
            .saturating_add(
                polynomials
                    .capacity()
                    .saturating_mul(size_of::<Vec<format::Term>>()),
            )
            .saturating_add(polynomials.iter().fold(0, |bytes, terms| {
                bytes
                    .saturating_add(terms.capacity().saturating_mul(size_of::<format::Term>()))
                    .saturating_add(terms.iter().fold(0, |bytes, term| {
                        bytes
                            .saturating_add(term.coefficient.capacity())
                            .saturating_add(
                                term.exponents.capacity().saturating_mul(size_of::<u16>()),
                            )
                    }))
            })),
        format::Body::Record(record) => bytes
            .saturating_add(size_of::<ResultEnvelope>())
            .saturating_add(record.estimated_heap_bytes()),
    }
}

fn polynomial_memory_estimate<D: Domain>(polynomial: &Polynomial<D>) -> usize {
    polynomial.estimated_heap_bytes()
}

fn polynomials_memory_estimate<D: Domain>(polynomials: &[Polynomial<D>]) -> usize {
    size_of::<Vec<Polynomial<D>>>()
        .saturating_add(polynomials.len().saturating_mul(size_of::<Polynomial<D>>()))
        .saturating_add(polynomials.iter().fold(0, |bytes, polynomial| {
            bytes.saturating_add(polynomial_memory_estimate(polynomial))
        }))
}

fn ideal_memory_estimate<D: Domain>(ideal: &sylvester::Ideal<D>) -> usize {
    size_of::<sylvester::Ideal<D>>().saturating_add(polynomials_memory_estimate(ideal.generators()))
}

fn basis_memory_estimate<D: Domain>(basis: &GroebnerBasis<D>) -> usize {
    size_of::<GroebnerBasis<D>>().saturating_add(polynomials_memory_estimate(basis))
}

fn budget_after_sources_with_held(
    deadline: &Deadline,
    limits: &LimitArgs,
    sources: &[&Source],
    extra_held: usize,
) -> Result<Budget, Fault> {
    let mut budget = deadline.budget(limits)?;
    if let Some(limit) = limits.memory {
        let held = total_held(sources, extra_held);
        budget = budget.memory_limit(limit.checked_sub(held).ok_or_else(parse_memory_fault)?);
    }
    Ok(budget)
}

fn total_held(sources: &[&Source], extra_held: usize) -> usize {
    sources.iter().fold(extra_held, |bytes, source| {
        bytes.saturating_add(source_memory_estimate(source))
    })
}

fn query_memory(
    limits: &LimitArgs,
    sources: &[&Source],
    extra_held: impl FnOnce() -> usize,
) -> Result<Option<usize>, Fault> {
    limits
        .memory
        .map(|limit| {
            limit
                .checked_sub(total_held(sources, extra_held()))
                .ok_or_else(|| Fault::limit("the query report passed its memory limit"))
        })
        .transpose()
}

fn compute_options_after_sources_with_held(
    engine: &EngineArgs,
    limits: &LimitArgs,
    deadline: &Deadline,
    sources: &[&Source],
    extra_held: usize,
) -> Result<ComputeOptions, Fault> {
    compute_options_with_budget(
        engine,
        budget_after_sources_with_held(deadline, limits, sources, extra_held)?,
    )
}

fn compute_options_with_budget(
    engine: &EngineArgs,
    budget: Budget,
) -> Result<ComputeOptions, Fault> {
    let mut options = ComputeOptions::new().budget(budget);
    if let Some(backend) = engine.backend {
        options = options.backend(backend.into());
    }
    if let Some(threads) = engine.threads {
        options = options.threads(threads);
    }
    Ok(options)
}

fn rational_options_after_sources_with_held(
    engine: &EngineArgs,
    limits: &LimitArgs,
    deadline: &Deadline,
    sources: &[&Source],
    extra_held: usize,
) -> Result<RationalOptions, Fault> {
    rational_options_with_compute(
        engine,
        compute_options_after_sources_with_held(engine, limits, deadline, sources, extra_held)?,
    )
}

fn rational_options_with_compute(
    engine: &EngineArgs,
    compute: ComputeOptions,
) -> Result<RationalOptions, Fault> {
    let extra = engine
        .extra_primes
        .unwrap_or(NonZeroUsize::new(2).expect("2 is not zero"));
    let stop = match engine.stop {
        Some(StopArg::Unchanged) => RationalStop::Unchanged { extra },
        None | Some(StopArg::ContainsInput) => RationalStop::ContainsInput { extra },
    };
    Ok(RationalOptions::new().compute(compute).stop(stop))
}

/// Report the options that describe a computation the command does not run.
fn reject_engine_options(engine: &EngineArgs, why: &str) -> Result<(), Fault> {
    let named = [
        ("--backend", engine.backend.is_some()),
        ("--threads", engine.threads.is_some()),
        ("--stop", engine.stop.is_some()),
        ("--extra-primes", engine.extra_primes.is_some()),
    ];
    for (option, given) in named {
        if given {
            return Err(Fault::usage(format!("{option} {why}")));
        }
    }
    Ok(())
}

/// Report the rational options on a prime-field ring.
fn reject_rational_options(engine: &EngineArgs) -> Result<(), Fault> {
    for (option, given) in [
        ("--stop", engine.stop.is_some()),
        ("--extra-primes", engine.extra_primes.is_some()),
    ] {
        if given {
            return Err(Fault::usage(format!(
                "{option} describes the rational engine, and the ring is a prime field"
            )));
        }
    }
    Ok(())
}

/// A basis the command certifies instead of computing.
struct BasisFile {
    path: String,
    format: Option<Format>,
}

/// What `gb` and `certify` ask of one run.
struct BasisRequest {
    certified: bool,
    certificate: Option<PathBuf>,
    report: bool,
    check_equality: bool,
    basis: Option<BasisFile>,
}

fn basis_command(
    started: Instant,
    system: SystemArgs,
    out: OutputArgs,
    request: BasisRequest,
) -> Result<(), Fault> {
    let BasisRequest {
        certified,
        certificate,
        report,
        check_equality,
        basis,
    } = request;
    validate_paths(
        &system.input,
        basis.as_ref().map(|file| file.path.as_str()),
        out.output.as_deref(),
        certificate.as_deref(),
    )?;
    let reporter = system.progress.reporter();
    reporter.phase("read");
    let deadline = Deadline::new(started, system.limits.timeout)?;
    let source = load(
        &system.input,
        system.in_format,
        deadline.budget(&system.limits)?,
        system.limits.memory,
        &deadline,
        0,
    )?;
    let basis_source = if let Some(file) = basis {
        Some(load(
            &file.path,
            file.format,
            deadline.budget(&system.limits)?,
            system.limits.memory,
            &deadline,
            source_memory_estimate(&source),
        )?)
    } else {
        None
    };
    let mut sources = vec![&source];
    sources.extend(basis_source.as_ref());
    let resolved = resolve(&sources, &system.ring)?;
    let header = Header {
        names: &resolved.names,
        domain: resolved.domain,
    };
    let command = BasisCommand {
        source: &source,
        basis_source: basis_source.as_ref(),
        system: &system,
        deadline: &deadline,
        out: &out,
        header: &header,
        certified,
        certificate: certificate.as_deref(),
        report,
        check_equality,
        reporter,
    };
    run_basis_command(&resolved, command)
}

fn run_basis_command(resolved: &Resolved, command: BasisCommand<'_>) -> Result<(), Fault> {
    match build_ring(resolved)? {
        AnyRing::Prime(ring) => prime_basis_command(ring, command),
        AnyRing::Rational(ring) => rational_basis_command(ring, command),
    }
}

struct BasisCommand<'a> {
    source: &'a Source,
    basis_source: Option<&'a Source>,
    system: &'a SystemArgs,
    deadline: &'a Deadline,
    out: &'a OutputArgs,
    header: &'a Header<'a>,
    certified: bool,
    certificate: Option<&'a Path>,
    report: bool,
    check_equality: bool,
    reporter: progress::Reporter,
}

impl BasisCommand<'_> {
    fn sources(&self) -> Vec<&Source> {
        let mut sources = vec![self.source];
        sources.extend(self.basis_source);
        sources
    }
}

fn prime_basis_command(
    ring: PolynomialRing<PrimeField>,
    command: BasisCommand<'_>,
) -> Result<(), Fault> {
    command.reporter.phase("parse");
    if command.basis_source.is_some() {
        return Err(Fault::usage(
            "--basis applies only to the rational numbers, the one domain with a certificate for a supplied basis",
        ));
    }
    if command.check_equality {
        return Err(Fault::usage(
            "--check-equality applies only to the rational numbers",
        ));
    }
    reject_rational_options(&command.system.engine)?;
    let generators = parse(
        &ring,
        command.source,
        List::Input,
        command.deadline,
        &command.system.limits,
    )?;
    let parsed_held = polynomials_memory_estimate(&generators);
    let ideal = ring.ideal(generators).map_err(of_ring)?;
    let options = compute_options_after_sources_with_held(
        &command.system.engine,
        &command.system.limits,
        command.deadline,
        &command.sources(),
        parsed_held,
    )?;
    if command.certified {
        command.reporter.phase("compute");
        return write_certified_basis(ideal, options, command);
    }
    if command.report {
        command.reporter.phase("compute");
        return write_reported_basis(ideal, options, command);
    }
    command.reporter.phase("compute");
    let basis = ideal.groebner_basis(options).map_err(of_compute)?;
    command.reporter.phase("output");
    write_prime_result(&ideal, &basis, &command, None)
}

fn write_certified_basis(
    ideal: sylvester::Ideal<PrimeField>,
    options: ComputeOptions,
    command: BasisCommand<'_>,
) -> Result<(), Fault> {
    let accepted = ideal
        .groebner_basis_certified(options)
        .map_err(of_certify)?;
    command.reporter.phase("output");
    write_prime_result(&ideal, accepted.basis(), &command, Some(&accepted))
}

fn write_reported_basis(
    ideal: sylvester::Ideal<PrimeField>,
    options: ComputeOptions,
    command: BasisCommand<'_>,
) -> Result<(), Fault> {
    let (basis, counters) = ideal
        .groebner_basis_with_report(options)
        .map_err(of_compute)?;
    command.reporter.phase("output");
    write_prime_result(&ideal, &basis, &command, None)?;
    write_report(&counters, false)
}

fn rational_basis_command(
    ring: PolynomialRing<Rationals>,
    command: BasisCommand<'_>,
) -> Result<(), Fault> {
    command.reporter.phase("parse");
    let generators = parse(
        &ring,
        command.source,
        List::Input,
        command.deadline,
        &command.system.limits,
    )?;
    let parsed_held = polynomials_memory_estimate(&generators);
    let ideal = ring.ideal(generators).map_err(of_ring)?;
    if command.certified {
        return rational_certified(&ring, &ideal, parsed_held, &command);
    }
    rational_computed(&ideal, parsed_held, &command)
}

fn rational_computed(
    ideal: &sylvester::Ideal<Rationals>,
    parsed_held: usize,
    command: &BasisCommand<'_>,
) -> Result<(), Fault> {
    let options = rational_options_after_sources_with_held(
        &command.system.engine,
        &command.system.limits,
        command.deadline,
        &command.sources(),
        parsed_held,
    )?;
    command.reporter.phase("compute");
    let (basis, report) = rational_computation(ideal, options, command.report)?;
    let equality = rational_equality(ideal, &basis, command)?;
    command.reporter.phase("output");
    write_rational_result(ideal, &basis, command, equality.as_ref(), None)?;
    if let Some(report) = report {
        write_report(&report, equality.is_some())
    } else {
        Ok(())
    }
}

/// Certify over `Q`: compute a basis, or take the one in `--basis`.
fn rational_certified(
    ring: &PolynomialRing<Rationals>,
    ideal: &sylvester::Ideal<Rationals>,
    parsed_held: usize,
    command: &BasisCommand<'_>,
) -> Result<(), Fault> {
    let supplied = match command.basis_source {
        Some(source) => Some(supplied_rational_basis(ring, source, parsed_held, command)?),
        None => None,
    };
    let held = parsed_held.saturating_add(supplied.as_ref().map_or(0, basis_memory_estimate));
    let options = rational_options_after_sources_with_held(
        &command.system.engine,
        &command.system.limits,
        command.deadline,
        &command.sources(),
        held,
    )?;
    command.reporter.phase("compute");
    let accepted = match &supplied {
        Some(basis) => ideal.certify_basis(basis, options),
        None => ideal.groebner_basis_certified(options),
    }
    .map_err(|error| of_rational_certify(error, supplied.is_some()))?;
    command.reporter.phase("output");
    write_rational_result(ideal, accepted.basis(), command, None, Some(&accepted))?;
    eprintln!("{}", certified_statement(&accepted));
    Ok(())
}

/// Parse and validate the `--basis` file over `Q`.
fn supplied_rational_basis(
    ring: &PolynomialRing<Rationals>,
    source: &Source,
    parsed_held: usize,
    command: &BasisCommand<'_>,
) -> Result<GroebnerBasis<Rationals>, Fault> {
    let polynomials = parse_with_held(
        ring,
        source,
        List::Basis,
        command.deadline,
        &command.system.limits,
        source_memory_estimate(command.source).saturating_add(parsed_held),
    )?;
    let held = parsed_held.saturating_add(polynomials_memory_estimate(&polynomials));
    let budget = budget_after_sources_with_held(
        command.deadline,
        &command.system.limits,
        &command.sources(),
        held,
    )?;
    GroebnerBasis::<Rationals>::from_polynomials(ring, polynomials, budget).map_err(of_basis)
}

/// What the isolated verifier's acceptance establishes, for a person.
fn certified_statement(accepted: &sylvester::CertifiedRationalBasis) -> String {
    let kind = if accepted.is_affine() {
        "affine input, certified through homogenization"
    } else {
        "homogeneous input"
    };
    format!(
        "sylv: an isolated verifier accepted a sylv-gb-cert-v3 certificate ({kind}). \
         The input and the basis generate the same ideal over Q, and the basis is its reduced Gröbner basis."
    )
}

fn rational_computation(
    ideal: &sylvester::Ideal<Rationals>,
    options: RationalOptions,
    report: bool,
) -> Result<(GroebnerBasis<Rationals>, Option<ComputeReport>), Fault> {
    if report {
        let (basis, report) = ideal
            .groebner_basis_with_report(options)
            .map_err(of_compute)?;
        Ok((basis, Some(report)))
    } else {
        Ok((ideal.groebner_basis(options).map_err(of_compute)?, None))
    }
}

fn rational_equality(
    ideal: &sylvester::Ideal<Rationals>,
    basis: &GroebnerBasis<Rationals>,
    command: &BasisCommand<'_>,
) -> Result<Option<EqualityCheck<Rationals>>, Fault> {
    if !command.check_equality {
        return Ok(None);
    }
    command.reporter.phase("equality-check");
    ideal
        .check_basis_equality(
            basis,
            budget_after_sources_with_held(
                command.deadline,
                &command.system.limits,
                &command.sources(),
                0,
            )?,
        )
        .map(Some)
        .map_err(of_equality)
}

/// What a division command prints.
enum Divide {
    /// The remainder, as a polynomial system.
    Remainder(OutputArgs),
    /// Every quotient and the remainder, as labeled text lines.
    Quotients(OutputArgs),
    /// The membership verdict, as `true` or `false`.
    Member(Option<PathBuf>),
}

impl Divide {
    fn validate_format(&self) -> Result<(), Fault> {
        match self {
            Self::Remainder(out) if out.out_format == Format::Json => Err(Fault::usage(
                "JSON output is available with --json. --out-format accepts text, ms, or syl",
            )),
            Self::Quotients(out) if out.out_format != Format::Text => Err(Fault::usage(
                "--quotients uses the labeled text output, so --out-format text is required",
            )),
            _ => Ok(()),
        }
    }
}

impl DivideArgs {
    fn validate(&self, print: &Divide) -> Result<(), Fault> {
        if self.poly.is_some() && self.in_format.is_some() {
            return Err(Fault::usage(
                "--in-format applies to --poly-file, not to --poly",
            ));
        }
        let output = match print {
            Divide::Member(path) => path,
            Divide::Remainder(out) | Divide::Quotients(out) => &out.output,
        };
        validate_paths(
            &self.basis,
            self.poly_file.as_deref(),
            output.as_deref(),
            None,
        )?;
        print.validate_format()
    }
}

fn divide_command(started: Instant, mut divide: DivideArgs, print: Divide) -> Result<(), Fault> {
    divide.validate(&print)?;
    let reporter = divide.progress.reporter();
    reporter.phase("read");
    let deadline = Deadline::new(started, divide.limits.timeout)?;
    divide
        .limits
        .reserve(divide.poly.as_ref().map_or(0, String::capacity))?;
    let (basis_source, poly_source, resolved) = divide_sources(&divide, &deadline)?;
    divide.limits.reserve(names_memory(&resolved.names))?;
    let header = Header {
        names: &resolved.names,
        domain: resolved.domain,
    };
    let command = DivideCommand {
        basis_source,
        poly_source: poly_source.as_ref(),
        deadline: &deadline,
        args: &divide,
        header: &header,
        print,
        reporter,
    };
    match build_ring(&resolved)? {
        AnyRing::Prime(ring) => divide_in_ring(ring, command),
        AnyRing::Rational(ring) => divide_in_ring(ring, command),
    }
}

fn divide_sources(
    divide: &DivideArgs,
    deadline: &Deadline,
) -> Result<(Source, Option<Source>, Resolved), Fault> {
    let basis_source = load(
        &divide.basis,
        divide.basis_format,
        deadline.budget(&divide.limits)?,
        divide.limits.memory,
        deadline,
        0,
    )?;
    if !matches!(basis_source.reading.body, format::Body::Record(_)) {
        if divide.evidence.check_equality {
            return Err(Fault::usage(
                "--check-equality requires a JSON record in --basis with the original generators",
            ));
        }
        if divide.evidence.verify_certificate {
            return Err(Fault::usage(
                "--verify-certificate requires a JSON record in --basis",
            ));
        }
    }
    let poly_source =
        load_polynomial_source(divide, deadline, source_memory_estimate(&basis_source))?;
    let mut sources = vec![&basis_source];
    if let Some(source) = &poly_source {
        sources.push(source);
    }
    let resolved = resolve(&sources, &divide.ring)?;
    Ok((basis_source, poly_source, resolved))
}

fn load_polynomial_source(
    divide: &DivideArgs,
    deadline: &Deadline,
    held: usize,
) -> Result<Option<Source>, Fault> {
    let Some(path) = &divide.poly_file else {
        return Ok(None);
    };
    let source = load(
        path,
        divide.in_format,
        deadline.budget(&divide.limits)?,
        divide.limits.memory,
        deadline,
        held,
    )?;
    let count = source.reading.body.select(List::Basis).len();
    if count != 1 {
        return Err(Fault::usage(format!(
            "{} holds {} polynomials, --poly-file holds exactly one",
            source.origin, count
        )));
    }
    Ok(Some(source))
}

struct DivideCommand<'a> {
    basis_source: Source,
    poly_source: Option<&'a Source>,
    deadline: &'a Deadline,
    args: &'a DivideArgs,
    header: &'a Header<'a>,
    print: Divide,
    reporter: progress::Reporter,
}

impl DivideCommand<'_> {
    fn sources(&self) -> Vec<&Source> {
        let mut sources = vec![&self.basis_source];
        sources.extend(self.poly_source);
        sources
    }

    fn report<D: CliDomain>(
        &self,
        schema: query::Schema,
        f: &Polynomial<D>,
        held: impl FnOnce() -> usize,
    ) -> Result<query::Report<'_>, Fault> {
        let memory = query_memory(&self.args.limits, &self.sources(), || {
            held()
                .saturating_add(polynomial_memory_estimate(f))
                .saturating_add(query::polynomial_scratch(f))
        })?;
        let mut report = query::Report::new(
            schema,
            self.header,
            None,
            self.args.evidence.selected(),
            self.deadline,
            memory,
        )?;
        report.field("polynomial", &query::Exact(f))?;
        Ok(report)
    }
}

fn divide_budget_with_held(
    command: &DivideCommand<'_>,
    extra_held: usize,
) -> Result<Budget, Fault> {
    budget_after_sources_with_held(
        command.deadline,
        &command.args.limits,
        &command.sources(),
        extra_held,
    )
}

fn divide_in_ring<D: CliDomain>(
    ring: PolynomialRing<D>,
    mut command: DivideCommand<'_>,
) -> Result<(), Fault> {
    command.reporter.phase("parse");
    let basis = division_basis(ring, &mut command)?;
    let basis_held = basis_memory_estimate(&basis);
    let polynomial = one_polynomial(
        basis.ring(),
        command.args,
        command.poly_source,
        command.deadline,
        basis_held.saturating_add(source_memory_estimate(&command.basis_source)),
        divide_budget_with_held(&command, basis_held)?,
    )?;
    command.reporter.phase("compute");
    divide_output(&basis, &polynomial, &command, basis_held)
}

fn division_basis<D: CliDomain>(
    ring: PolynomialRing<D>,
    command: &mut DivideCommand<'_>,
) -> Result<GroebnerBasis<D>, Fault> {
    if let Some(check) = command.args.evidence.selected() {
        let record = command
            .basis_source
            .reading
            .take_record()
            .expect("division sources checked that the basis has a record");
        drop(ring);
        return saved_basis(
            *record,
            command.header.names,
            check,
            command.deadline,
            command.reporter,
            || divide_budget_with_held(command, 0),
        );
    }
    let basis_extra = command
        .poly_source
        .map(source_memory_estimate)
        .unwrap_or_default();
    let polynomials = parse_with_held(
        &ring,
        &command.basis_source,
        List::Basis,
        command.deadline,
        &command.args.limits,
        basis_extra,
    )?;
    let held = polynomials_memory_estimate(&polynomials);
    D::checked_basis(&ring, polynomials, divide_budget_with_held(command, held)?).map_err(of_basis)
}

/// The polynomial `normal-form` and `member` divide.
fn one_polynomial<D: Domain>(
    ring: &PolynomialRing<D>,
    divide: &DivideArgs,
    source: Option<&Source>,
    deadline: &Deadline,
    extra_held: usize,
    budget: Budget,
) -> Result<Polynomial<D>, Fault> {
    match (source, &divide.poly) {
        (Some(source), _) => {
            let mut polynomials = parse_with_held(
                ring,
                source,
                List::Basis,
                deadline,
                &divide.limits,
                extra_held,
            )?;
            Ok(polynomials.remove(0))
        }
        (None, Some(text)) => ring
            .parse_polynomial_with_budget(text, budget)
            .map_err(|error| {
                let fault = of_expression(error);
                Fault {
                    message: format!("--poly: {}", fault.message),
                    ..fault
                }
            }),
        (None, None) => Err(Fault::usage(
            "name the polynomial with --poly or --poly-file",
        )),
    }
}

/// Print the remainder, or the membership verdict.
fn divide_output<D: CliDomain>(
    basis: &GroebnerBasis<D>,
    f: &Polynomial<D>,
    command: &DivideCommand<'_>,
    held: usize,
) -> Result<(), Fault> {
    let budget = divide_budget_with_held(command, held)?;
    let (out, remainder, quotients) = match &command.print {
        Divide::Member(path) => {
            let member = basis.contains(f, budget).map_err(of_normal_form)?;
            return write_membership(command, path.as_deref(), f, member, held);
        }
        Divide::Remainder(out) => {
            let remainder = basis.normal_form(f, budget).map_err(of_normal_form)?;
            (out, remainder, None)
        }
        Divide::Quotients(out) => {
            let result = basis.divide(f, budget).map_err(of_normal_form)?;
            (out, result.remainder, Some(result.quotients))
        }
    };
    if command.args.json {
        return write_normal_form_report(
            command,
            out.output.as_deref(),
            f,
            &remainder,
            quotients,
            held,
        );
    }
    command.reporter.phase("output");
    let Some(quotients) = quotients else {
        return write_system(
            out,
            command.header,
            std::iter::once_with(|| format::render(&remainder)),
            command.deadline,
        );
    };
    emit(out.output.as_deref(), command.deadline, None, |writer| {
        for (index, quotient) in quotients.iter().enumerate() {
            writeln!(writer, "quotient[{index}]: {quotient}")?;
        }
        writeln!(writer, "remainder: {remainder}")
    })
}

fn write_membership<D: CliDomain>(
    command: &DivideCommand<'_>,
    path: Option<&Path>,
    f: &Polynomial<D>,
    member: bool,
    held: usize,
) -> Result<(), Fault> {
    if command.args.json {
        let mut report = command.report(query::Schema::Member, f, || held)?;
        report.field("member", &member)?;
        return report.finish(path, command.reporter);
    }
    command.reporter.phase("output");
    write_text(
        path,
        command.deadline,
        if member { "true\n" } else { "false\n" },
    )
}

fn write_normal_form_report<D: CliDomain>(
    command: &DivideCommand<'_>,
    path: Option<&Path>,
    f: &Polynomial<D>,
    remainder: &Polynomial<D>,
    quotients: Option<Vec<Polynomial<D>>>,
    held: usize,
) -> Result<(), Fault> {
    let mut report = command.report(query::Schema::NormalForm, f, || {
        let mut scratch = query::polynomial_scratch(remainder);
        let mut bytes = held.saturating_add(polynomial_memory_estimate(remainder));
        if let Some(rows) = &quotients {
            for quotient in rows {
                scratch = scratch.max(query::polynomial_scratch(quotient));
            }
            bytes = bytes
                .saturating_add(polynomials_memory_estimate(rows))
                .saturating_add(
                    (rows.capacity() - rows.len()).saturating_mul(size_of::<Polynomial<D>>()),
                );
        }
        bytes.saturating_add(scratch)
    })?;
    report.field("remainder", &query::Exact(remainder))?;
    if let Some(quotients) = quotients {
        report.field(
            "quotients",
            &query::Sequence(quotients.iter().map(query::Exact)),
        )?;
    }
    report.finish(path, command.reporter)
}

/// What a Hilbert command prints.
enum Report {
    Series,
    Dimension,
}

fn hilbert_command(started: Instant, args: HilbertArgs, report: Report) -> Result<(), Fault> {
    let mut inspection = Inspection::read(started, &args.inspection, args.output.as_deref(), 0)?;
    let (series, established) = match inspection.ring()? {
        AnyRing::Prime(ring) => {
            let basis = inspection.basis(ring)?;
            (hilbert_series(&basis, &inspection)?, None)
        }
        AnyRing::Rational(ring) => {
            let basis = inspection.basis(ring)?;
            let established = basis.lift().map(|lift| lift.established);
            (hilbert_series(&basis, &inspection)?, established)
        }
    };
    if args.json {
        return write_hilbert_report(
            &inspection,
            args.output.as_deref(),
            report,
            &series,
            established,
        );
    }
    let text = match report {
        Report::Series => hilbert_text(&series),
        Report::Dimension => dimension_line(&series),
    };
    inspection.reporter.phase("output");
    write_text(
        args.output.as_deref(),
        &inspection.deadline,
        &format!(
            "{}{text}",
            qualification(established, args.inspection.evidence.selected())
        ),
    )
}

fn write_hilbert_report(
    inspection: &Inspection<'_>,
    path: Option<&Path>,
    report: Report,
    series: &HilbertSeries,
    established: Option<Established>,
) -> Result<(), Fault> {
    let (schema, multiplicity) = match report {
        Report::Series => (query::Schema::Hilbert, series.multiplicity()),
        Report::Dimension => (query::Schema::Dimension, None),
    };
    let dimension = series.dimension();
    let mut json = inspection.report(schema, established, || {
        let held = size_of::<HilbertSeries>().saturating_add(series.estimated_heap_bytes());
        if matches!(report, Report::Dimension) {
            return held;
        }
        let largest = series
            .numerator()
            .iter()
            .chain(&multiplicity)
            .map(|c| c.bits())
            .max()
            .unwrap_or(0);
        let copy = multiplicity
            .as_ref()
            .map_or(0, |m| query::integer_bytes(m.bits()));
        held.saturating_add(copy)
            .saturating_add(query::decimal_scratch(query::integer_bytes(largest)))
    })?;
    json.field("krull_dimension", &dimension)?;
    if let Report::Series = report {
        json.field(
            "numerator",
            &query::Sequence(series.numerator().iter().map(query::Exact)),
        )?;
        json.field("denominator_power", &series.denominator_power())?;
        json.field("multiplicity", &multiplicity.as_ref().map(query::Exact))?;
    }
    json.finish(path, inspection.reporter)
}

fn hilbert_series<D: Domain>(
    basis: &GroebnerBasis<D>,
    inspection: &Inspection<'_>,
) -> Result<HilbertSeries, Fault> {
    basis
        .hilbert_series(inspection.budget(basis_memory_estimate(basis))?)
        .map_err(of_hilbert)
}

struct Inspection<'a> {
    args: &'a InspectionArgs,
    limits: LimitArgs,
    source: Source,
    resolved: Resolved,
    deadline: Deadline,
    reporter: progress::Reporter,
}

impl InspectionArgs {
    fn validate(&self, output: Option<&Path>) -> Result<(), Fault> {
        validate_paths(&self.system.input, None, output, None)?;
        if self.from_basis {
            reject_engine_options(
                &self.system.engine,
                "describes a computation, and --from-basis runs none",
            )?;
        } else if self.evidence.verify_certificate {
            return Err(Fault::usage("--verify-certificate requires --from-basis"));
        }
        Ok(())
    }
}

impl<'a> Inspection<'a> {
    fn read(
        started: Instant,
        args: &'a InspectionArgs,
        output: Option<&Path>,
        held: usize,
    ) -> Result<Self, Fault> {
        let system = &args.system;
        args.validate(output)?;
        let mut limits = system.limits;
        limits.reserve(held)?;
        let reporter = system.progress.reporter();
        reporter.phase("read");
        let deadline = Deadline::new(started, system.limits.timeout)?;
        let source = load(
            &system.input,
            system.in_format,
            deadline.budget(&limits)?,
            limits.memory,
            &deadline,
            0,
        )?;
        let resolved = resolve(&[&source], &system.ring)?;
        limits.reserve(names_memory(&resolved.names))?;
        Ok(Self {
            args,
            limits,
            source,
            resolved,
            deadline,
            reporter,
        })
    }

    fn ring(&self) -> Result<AnyRing, Fault> {
        let ring = build_ring(&self.resolved)?;
        if matches!(ring, AnyRing::Prime(_)) {
            reject_rational_options(&self.args.system.engine)?;
        }
        Ok(ring)
    }

    fn budget(&self, extra_held: usize) -> Result<Budget, Fault> {
        budget_after_sources_with_held(&self.deadline, &self.limits, &[&self.source], extra_held)
    }

    fn report_memory(&self, held: impl FnOnce() -> usize) -> Result<Option<usize>, Fault> {
        query_memory(&self.limits, &[&self.source], held)
    }

    fn report(
        &self,
        schema: query::Schema,
        established: Option<Established>,
        held: impl FnOnce() -> usize,
    ) -> Result<query::Report<'_>, Fault> {
        query::Report::new(
            schema,
            &Header {
                names: &self.resolved.names,
                domain: self.resolved.domain,
            },
            established,
            self.args.evidence.selected(),
            &self.deadline,
            self.report_memory(held)?,
        )
    }

    fn parse<D: Domain>(&self, ring: &PolynomialRing<D>) -> Result<Vec<Polynomial<D>>, Fault> {
        self.reporter.phase("parse");
        parse(
            ring,
            &self.source,
            if self.args.from_basis {
                List::Basis
            } else {
                List::Input
            },
            &self.deadline,
            &self.limits,
        )
    }

    fn basis<D: CliDomain>(&mut self, ring: PolynomialRing<D>) -> Result<GroebnerBasis<D>, Fault> {
        if self.args.from_basis
            && let Some(check) = self.args.evidence.selected()
        {
            drop(ring);
            let record = self
                .source
                .reading
                .take_record()
                .ok_or_else(|| check.missing_record())?;
            return saved_basis(
                *record,
                &self.resolved.names,
                check,
                &self.deadline,
                self.reporter,
                || self.budget(0),
            );
        }

        let polynomials = self.parse(&ring)?;
        let budget = self.budget(polynomials_memory_estimate(&polynomials))?;
        self.reporter.phase("compute");
        if self.args.from_basis {
            return D::checked_basis(&ring, polynomials, budget).map_err(of_basis);
        }
        self.compute(ring.ideal(polynomials).map_err(of_ring)?, budget)
    }

    fn compute<D: CliDomain>(
        &self,
        ideal: sylvester::Ideal<D>,
        budget: Budget,
    ) -> Result<GroebnerBasis<D>, Fault> {
        let basis = D::compute_basis(&ideal, &self.args.system.engine, budget)?;
        if self.args.evidence.check_equality {
            self.reporter.phase("equality-check");
            // The equality check charges both arguments.
            ideal
                .check_basis_equality(&basis, self.budget(0)?)
                .map_err(of_equality)?;
        }
        Ok(basis)
    }
}

fn established_name(established: Established) -> &'static str {
    match established {
        Established::Unchanged => "unchanged",
        Established::ContainsInput => "contains-input",
    }
}

fn saved_basis<D: CliDomain>(
    record: ResultEnvelope,
    names: &[String],
    check: query::InputCheck,
    deadline: &Deadline,
    reporter: progress::Reporter,
    budget: impl Fn() -> Result<Budget, Fault>,
) -> Result<GroebnerBasis<D>, Fault> {
    // The check charges the record to its own budget.
    match check {
        query::InputCheck::Certificate {
            max_bytes,
            max_work_units,
        } => {
            reporter.phase("verify");
            let caps = verify_limits(max_bytes, max_work_units, deadline);
            D::verified_record_basis(record, names, &caps, budget)
        }
        query::InputCheck::Exact => {
            reporter.phase("equality-check");
            D::checked_record_basis(&record, budget()?).map_err(of_envelope)
        }
    }
}

fn qualification(established: Option<Established>, check: Option<query::InputCheck>) -> String {
    let mut text = String::new();
    match check {
        None => {}
        Some(query::InputCheck::Exact) => text.push_str("# equality_check: passed\n"),
        Some(query::InputCheck::Certificate { .. }) => {
            text.push_str("# certificate_verified: true\n")
        }
    }
    if let Some(established) = established {
        text.push_str(&format!(
            "# established: {}\n",
            established_name(established)
        ));
        if check.is_none() {
            text.push_str(match established {
                Established::Unchanged => "# ideal equality to the input is unconfirmed\n",
                Established::ContainsInput => {
                    "# the value describes an ideal that contains the input ideal\n"
                }
            });
        }
    }
    text
}

/// The `hilbert` output schema.
fn hilbert_text(series: &HilbertSeries) -> String {
    let numerator: Vec<String> = if series.numerator().is_empty() {
        // The unit ideal has the zero numerator, which holds no
        // coefficient. The line states the zero polynomial instead of
        // nothing.
        vec!["0".to_string()]
    } else {
        series.numerator().iter().map(ToString::to_string).collect()
    };
    let multiplicity = match series.multiplicity() {
        Some(value) => value.to_string(),
        None => "none".to_string(),
    };
    format!(
        "series: {}\ndenominator_power: {}\n{}multiplicity: {multiplicity}\n",
        numerator.join(", "),
        series.denominator_power(),
        dimension_line(series),
    )
}

/// The `dimension:` line, which is `none` for the unit ideal.
fn dimension_line(series: &HilbertSeries) -> String {
    match series.dimension() {
        Some(dimension) => format!("dimension: {dimension}\n"),
        None => "dimension: none\n".to_string(),
    }
}

impl RecordArgs {
    fn read(
        &self,
        started: Instant,
    ) -> Result<(Deadline, Box<ResultEnvelope>, DomainClaim), Fault> {
        validate_paths(&self.input, None, self.output.as_deref(), None)?;
        let deadline = Deadline::new(started, self.limits.timeout)?;
        self.progress.reporter().phase("read");
        let mut source = load(
            &self.input,
            Some(Format::Json),
            deadline.budget(&self.limits)?,
            self.limits.memory,
            &deadline,
            0,
        )?;
        let domain = source
            .reading
            .domain
            .expect("a JSON record specifies its domain");
        let record = source
            .reading
            .take_record()
            .expect("the JSON reader returns a record");
        Ok((deadline, record, domain))
    }
}

fn lean_command(started: Instant, args: LeanArgs) -> Result<(), Fault> {
    let queries = args.reduce.iter().map(String::as_str).collect::<Vec<_>>();
    let claim = LeanClaim::parse(&args.claim, &queries, args.max_points).map_err(|reason| {
        let flag = match args.claim.as_str() {
            "ideal" => "--max-points",
            "points" => "--reduce",
            _ => "--claim",
        };
        Fault::usage(format!("{flag}: {reason}"))
    })?;
    let (deadline, record, _) = args.record.read(started)?;
    let reporter = args.record.progress.reporter();
    reporter.phase("export");
    let options = LeanOptions {
        namespace: &args.namespace,
        claim,
    };
    let source = record
        .lean_receipt(options, deadline.budget(&args.record.limits)?)
        .map_err(|error| lean_error(&args.record.input, error))?;
    reporter.phase("output");
    write_text(args.record.output.as_deref(), &deadline, &source)
}

fn points_command(started: Instant, args: PointsArgs) -> Result<(), Fault> {
    let (deadline, record, domain) = args.record.read(started)?;
    let reporter = args.record.progress.reporter();
    reporter.phase("points");
    let points = record
        .points(args.max_points, deadline.budget(&args.record.limits)?)
        .map_err(|error| point_error(&args.record.input, error))?;
    let header = Header {
        names: record.variables(),
        domain,
    };
    if args.json {
        return write_points_report(&args.record, &deadline, reporter, &record, &header, &points);
    }
    reporter.phase("output");
    write_points_text(args.record.output.as_deref(), &deadline, &header, &points)
}

fn point_report_memory(
    args: &RecordArgs,
    record: &ResultEnvelope,
    points: &PrimePoints,
) -> Result<Option<usize>, Fault> {
    args.limits
        .memory
        .map(|limit| {
            let held = size_of::<ResultEnvelope>()
                .saturating_add(record.estimated_heap_bytes())
                .saturating_add(points.estimated_heap_bytes());
            limit
                .checked_sub(held)
                .ok_or_else(|| Fault::limit("the point report passed its memory limit"))
        })
        .transpose()
}

fn write_points_report(
    args: &RecordArgs,
    deadline: &Deadline,
    reporter: progress::Reporter,
    record: &ResultEnvelope,
    header: &Header<'_>,
    points: &PrimePoints,
) -> Result<(), Fault> {
    let memory = point_report_memory(args, record, points)?;
    let mut report = query::Report::header("sylv-points-v1", header, deadline, memory)?;
    report.field("claim_scope", &"prime_field_points")?;
    report.field("equality_checked", &false)?;
    report.field("grid_size", &points.grid_size())?;
    report.field("point_count", &points.points().len())?;
    report.field("points", &points.points())?;
    report.finish(args.output.as_deref(), reporter)
}

fn write_points_text(
    path: Option<&Path>,
    deadline: &Deadline,
    header: &Header<'_>,
    points: &PrimePoints,
) -> Result<(), Fault> {
    emit(path, deadline, None, |writer| {
        writeln!(writer, "order: grevlex-v1\ndomain: {}", header.domain)?;
        write!(writer, "variables: ")?;
        write_list(writer, header.names)?;
        writeln!(
            writer,
            "\ngrid_size: {}\npoint_count: {}",
            points.grid_size(),
            points.points().len()
        )?;
        writeln!(
            writer,
            "point_sets: input and basis agree over this prime field\nideal_equality: unchecked\npoints:"
        )?;
        for point in points.points() {
            write!(writer, "(")?;
            write_list(writer, point)?;
            writeln!(writer, ")")?;
        }
        Ok(())
    })
}

fn write_list(writer: &mut dyn Write, items: &[impl std::fmt::Display]) -> io::Result<()> {
    let mut separator = "";
    for item in items {
        write!(writer, "{separator}{item}")?;
        separator = ", ";
    }
    Ok(())
}

fn lean_error(input: &str, error: LeanError) -> Fault {
    match error {
        LeanError::Record(EnvelopeError::EqualityCheck(reason)) => {
            let fault = of_equality(reason);
            if fault.code == 2 {
                Fault::rejected(fault.message)
            } else {
                fault
            }
        }
        LeanError::Record(inner) => of_format_read(input, format::ReadError::Envelope(inner)),
        LeanError::Reduction(inner) => {
            let fault = of_expression(inner);
            Fault {
                message: format!("--reduce: {}", fault.message),
                ..fault
            }
        }
        LeanError::Namespace => Fault::usage(error.to_string()),
        LeanError::Points(inner) => point_error(input, inner),
    }
}

fn point_error(input: &str, error: PointError) -> Fault {
    match error {
        PointError::Record(inner) => of_format_read(input, format::ReadError::Envelope(inner)),
        PointError::Rationals => Fault::usage("a point classification requires a prime field"),
        PointError::GridLimit { limit } => Fault::limit(format!(
            "the prime-field grid exceeds --max-points {limit}; raise the limit or use a smaller grid"
        )),
        PointError::SolutionMismatch(_) => Fault::rejected(error.to_string()),
    }
}

impl VerifyArgs {
    fn validate(&self) -> Result<(), Fault> {
        validate_system_format(self.out_format)?;
        validate_paths(
            &self.certificate,
            self.against.as_deref(),
            self.output.as_deref(),
            None,
        )?;
        if self.against.is_none() && (self.ring.modulus.is_some() || self.ring.rationals) {
            return Err(Fault::usage("--modulus and --rationals require --against"));
        }
        Ok(())
    }
}

fn verify_command(started: Instant, args: VerifyArgs) -> Result<(), Fault> {
    args.validate()?;
    let reporter = if args.quiet {
        progress::ProgressArgs::default().reporter()
    } else {
        args.progress.reporter()
    };

    reporter.phase("read");
    let deadline = Deadline::new(started, args.timeout)?;
    let limits = verify_limits(args.max_bytes, args.max_work_units, &deadline);
    let bytes = read_capped(&args.certificate, limits.max_bytes, &deadline)?;
    reporter.phase("verify");
    let accepted = verify_record_or_certificate(&bytes, &limits, &deadline)?;
    drop(bytes);
    let input_names = if let Some(input) = &args.against {
        reporter.phase("compare-input");
        verify_input::compare(&accepted, input, args.against_format, &args.ring, &deadline)?
    } else {
        None
    };
    if args.quiet && args.output.is_none() {
        return Ok(());
    }
    print_verified(accepted, input_names, args, reporter, &deadline)
}

fn verify_limits(
    max_bytes: Option<usize>,
    max_work_units: Option<u64>,
    deadline: &Deadline,
) -> verify::Limits {
    let mut limits = verify::Limits {
        deadline: deadline.absolute(),
        ..verify::Limits::default()
    };
    if let Some(max_bytes) = max_bytes {
        limits.max_bytes = max_bytes;
    }
    if let Some(max_work_units) = max_work_units {
        limits.max_work_units = max_work_units;
    }
    limits
}

struct Accepted {
    contract: &'static str,
    basis: VerifiedBasis,
    record_names: Option<Vec<String>>,
}

enum VerifiedBasis {
    Prime(verify::VerifiedGb),
    Rational(verify::VerifiedRationalGb),
}

impl VerifiedBasis {
    fn report_counts(&self, report: &mut query::Report<'_>) -> Result<(), Fault> {
        let (input, basis) = match self {
            VerifiedBasis::Prime(v) => (v.input().len(), v.basis().len()),
            VerifiedBasis::Rational(v) => {
                report.field("auxiliary_prime", &v.prime())?;
                report.field(
                    "input_kind",
                    &if v.is_affine() {
                        "affine"
                    } else {
                        "homogeneous"
                    },
                )?;
                (v.input().len(), v.basis().len())
            }
        };
        report.field("input_count", &input)?;
        report.field("basis_count", &basis)?;
        Ok(())
    }

    fn domain(&self) -> DomainClaim {
        match self {
            Self::Prime(verified) => DomainClaim::Prime(verified.modulus()),
            Self::Rational(_) => DomainClaim::Rationals,
        }
    }

    fn nvars(&self) -> usize {
        match self {
            Self::Prime(verified) => verified.nvars(),
            Self::Rational(verified) => verified.nvars(),
        }
    }
}

/// The first seven bytes of a `sylv-gb-cert-v3` certificate: `SYLVQB`, then
/// format 3. The verifier checks the revision.
const V3_MAGIC: &[u8] = b"SYLVQB\x03";

/// The verifier has already checked the version and encoding.
fn accepted_schema(bytes: &[u8]) -> &'static str {
    if bytes.starts_with(V3_MAGIC) {
        "sylv-gb-cert-v3"
    } else if bytes.starts_with(b"{") {
        "sylv-gb-cert-v1"
    } else {
        "sylv-gb-cert-v2"
    }
}

fn synthetic_names(count: usize) -> Vec<String> {
    (1..=count).map(|index| format!("x{index}")).collect()
}

fn verify_record_or_certificate(
    bytes: &[u8],
    limits: &verify::Limits,
    deadline: &Deadline,
) -> Result<Accepted, Fault> {
    // v1 requires this exact first field and no whitespace. Other JSON
    // goes to the record reader, which can report the failing field.
    const V1_PREFIX: &[u8] = br#"{"schema":"sylv-gb-cert-v1""#;
    if matches!(
        bytes.first(),
        Some(b'{' | b'[' | b' ' | b'\t' | b'\r' | b'\n')
    ) && !bytes.starts_with(V1_PREFIX)
    {
        let record = ResultEnvelope::from_json(bytes, deadline.timed_budget()?)
            .map_err(of_record_verification)?;
        return verify_record(&record, limits, deadline);
    }
    deadline.remaining()?;
    let basis = if bytes.starts_with(V3_MAGIC) {
        VerifiedBasis::Rational(
            verify::verify_rational_with_limits(bytes, limits).map_err(of_verifier_error)?,
        )
    } else {
        VerifiedBasis::Prime(verify::verify_with_limits(bytes, limits).map_err(of_verifier_error)?)
    };
    Ok(Accepted {
        contract: accepted_schema(bytes),
        basis,
        record_names: None,
    })
}

fn verify_record(
    record: &ResultEnvelope,
    limits: &verify::Limits,
    deadline: &Deadline,
) -> Result<Accepted, Fault> {
    let basis = if matches!(record.domain(), sylvester::EnvelopeDomain::Rationals) {
        VerifiedBasis::Rational(
            record
                .verify_rational(limits, deadline.timed_budget()?)
                .map_err(of_record_verification)?,
        )
    } else {
        VerifiedBasis::Prime(
            record
                .verify_prime(limits, deadline.timed_budget()?)
                .map_err(of_record_verification)?,
        )
    };
    Ok(Accepted {
        contract: accepted_schema(
            record
                .certificate()
                .expect("an accepted record has a certificate"),
        ),
        basis,
        record_names: Some(record.variables().to_vec()),
    })
}

fn of_verifier_error(error: verify::VerifyError) -> Fault {
    if error.is_exhaustion() {
        Fault::limit(format!("the verifier stopped: {error}"))
    } else {
        Fault::rejected(format!("the verifier rejected the certificate: {error}"))
    }
}

#[derive(Clone, Copy, PartialEq, Eq, serde::Serialize)]
#[serde(rename_all = "lowercase")]
enum NameSource {
    Record,
    Against,
    Synthetic,
}

fn print_verified(
    accepted: Accepted,
    input_names: Option<Vec<String>>,
    args: VerifyArgs,
    reporter: progress::Reporter,
    deadline: &Deadline,
) -> Result<(), Fault> {
    let compared = args.against.is_some();
    let (source, names) = match (accepted.record_names, input_names) {
        (Some(names), _) => (NameSource::Record, names),
        (_, Some(names)) => (NameSource::Against, names),
        _ => (
            NameSource::Synthetic,
            synthetic_names(accepted.basis.nvars()),
        ),
    };
    let header = Header {
        names: &names,
        domain: accepted.basis.domain(),
    };
    if args.json {
        let mut report = query::Report::header("sylv-verify-v1", &header, deadline, None)?;
        report.field("accepted", &true)?;
        report.field("certificate_schema", &accepted.contract)?;
        report.field("variable_names_from", &source)?;
        report.field("record_checked", &(source == NameSource::Record))?;
        report.field("against_checked", &compared)?;
        accepted.basis.report_counts(&mut report)?;
        return report.finish(args.output.as_deref(), reporter);
    }
    print_verified_basis(accepted.basis, header, args, reporter, source, deadline)
}

fn print_verified_basis(
    basis: VerifiedBasis,
    header: Header<'_>,
    args: VerifyArgs,
    reporter: progress::Reporter,
    source: NameSource,
    deadline: &Deadline,
) -> Result<(), Fault> {
    let compared = args.against.is_some();
    let names = header.names;
    let out = OutputArgs {
        out_format: args.out_format,
        output: args.output,
    };
    reporter.phase("output");
    match &basis {
        VerifiedBasis::Prime(verified) => write_system(
            &out,
            &header,
            verified.basis().iter().map(format::render_verified),
            deadline,
        )?,
        VerifiedBasis::Rational(verified) => write_system(
            &out,
            &header,
            verified
                .basis()
                .iter()
                .map(format::render_verified_rational),
            deadline,
        )?,
    }
    if args.quiet {
        return Ok(());
    }

    if let VerifiedBasis::Rational(verified) = &basis {
        print_rational_acceptance(verified, source == NameSource::Record, compared);
    }
    if compared {
        eprintln!("sylv: the supplied input matches the certificate's input list in order");
    }
    if source == NameSource::Synthetic && !names.is_empty() {
        eprintln!(
            "sylv: the certificate carries no variable names, so the basis prints under the synthetic names x1 to x{}",
            names.len()
        );
    }
    Ok(())
}

fn print_rational_acceptance(verified: &verify::VerifiedRationalGb, record: bool, compared: bool) {
    let kind = if verified.is_affine() {
        "affine input, verified through homogenization"
    } else {
        "homogeneous input"
    };
    let scope = if record {
        " The record states the same input list and basis as the certificate."
    } else if !compared {
        " Use --against to compare the certificate's input with a system."
    } else {
        ""
    };
    eprintln!(
        "sylv: accepted a sylv-gb-cert-v3 certificate ({kind}, prime {}). \
         The input list in the certificate and the basis generate the same ideal over Q, \
         and the basis is its reduced Gröbner basis.{scope}",
        verified.prime()
    );
}

/// Read a certificate under its byte cap and command deadline.
fn read_capped(input: &str, max_bytes: usize, deadline: &Deadline) -> Result<Vec<u8>, Fault> {
    let limits = bounded_io::ReadLimits::new(deadline.absolute(), None, Some(max_bytes));
    let result = if input == "-" {
        bounded_io::read_bytes(io::stdin(), limits)
    } else {
        bounded_io::read_path_bytes(Path::new(input), limits)
    };
    result.map_err(|error| of_bounded_read(input, error))
}

fn write_prime_result(
    ideal: &sylvester::Ideal<PrimeField>,
    basis: &GroebnerBasis<PrimeField>,
    command: &BasisCommand<'_>,
    certified: Option<&sylvester::CertifiedGroebnerBasis>,
) -> Result<(), Fault> {
    write_basis_result(
        ideal,
        basis,
        command,
        certified.map(|value| value.certificate()),
        0,
        |budget| {
            match certified {
                Some(value) => ResultEnvelope::from_certified(ideal, value, budget),
                None => ResultEnvelope::from_prime(ideal, basis, None, budget),
            }
            .map_err(of_envelope)
        },
    )
}

fn write_rational_result(
    ideal: &sylvester::Ideal<Rationals>,
    basis: &GroebnerBasis<Rationals>,
    command: &BasisCommand<'_>,
    equality: Option<&EqualityCheck<Rationals>>,
    certified: Option<&sylvester::CertifiedRationalBasis>,
) -> Result<(), Fault> {
    write_basis_result(
        ideal,
        basis,
        command,
        certified.map(|value| value.certificate()),
        equality.map_or(0, equality_memory_estimate),
        |budget| rational_record(ideal, basis, equality, certified, budget),
    )
}

fn write_basis_result<D: CliDomain>(
    ideal: &sylvester::Ideal<D>,
    basis: &GroebnerBasis<D>,
    command: &BasisCommand<'_>,
    certificate: Option<&[u8]>,
    extra_held: usize,
    make_record: impl FnOnce(Budget) -> Result<ResultEnvelope, Fault>,
) -> Result<(), Fault> {
    let path = command.out.output.as_deref();
    let sidecar = command.certificate.zip(certificate);
    let format = command.out.out_format;
    if format == Format::Json {
        // The record constructor charges the input, basis, and certificate.
        let record = make_record(budget_after_sources_with_held(
            command.deadline,
            &command.system.limits,
            &command.sources(),
            extra_held,
        )?)?;
        let held = extra_held.saturating_add(certificate.map_or(0, <[u8]>::len));
        let bytes = record
            .to_json(result_budget(command, ideal, basis, held)?)
            .map_err(of_envelope)?;
        return emit(path, command.deadline, sidecar, |writer| {
            writer.write_all(&bytes)?;
            writer.write_all(b"\n")
        });
    }
    emit(path, command.deadline, sidecar, |writer| {
        if command.check_equality && format == Format::Text {
            writeln!(writer, "# equality_check: passed")?;
        }
        format::write(
            format,
            command.header,
            basis.iter().map(format::render),
            writer,
        )
    })
}

fn rational_record(
    ideal: &sylvester::Ideal<Rationals>,
    basis: &GroebnerBasis<Rationals>,
    equality: Option<&EqualityCheck<Rationals>>,
    certified: Option<&sylvester::CertifiedRationalBasis>,
    budget: Budget,
) -> Result<ResultEnvelope, Fault> {
    match (certified, equality) {
        (Some(certified), _) => ResultEnvelope::from_certified_rational(ideal, certified, budget),
        (None, Some(equality)) => ResultEnvelope::from_checked_rational(equality, budget),
        (None, None) => ResultEnvelope::from_rational(ideal, basis, budget),
    }
    .map_err(of_envelope)
}

fn equality_memory_estimate(check: &EqualityCheck<Rationals>) -> usize {
    // The check shares its input with the caller.
    basis_memory_estimate(check.basis()).saturating_add(check.origins().iter().fold(
        0usize,
        |bytes, row| {
            bytes
                .saturating_add(polynomials_memory_estimate(row))
                .saturating_add(
                    row.capacity()
                        .saturating_sub(row.len())
                        .saturating_mul(size_of::<Polynomial<Rationals>>()),
                )
        },
    ))
}

fn result_budget<D: Domain>(
    command: &BasisCommand<'_>,
    ideal: &sylvester::Ideal<D>,
    basis: &GroebnerBasis<D>,
    extra_held: usize,
) -> Result<Budget, Fault> {
    budget_after_sources_with_held(
        command.deadline,
        &command.system.limits,
        &command.sources(),
        ideal_memory_estimate(ideal)
            .saturating_add(basis_memory_estimate(basis))
            .saturating_add(extra_held),
    )
}

fn validate_system_format(format: Format) -> Result<(), Fault> {
    if format == Format::Json {
        return Err(Fault::usage(
            "JSON output is available through gb and certify. Use text, ms, or syl here",
        ));
    }
    Ok(())
}

fn write_system(
    out: &OutputArgs,
    header: &Header<'_>,
    polynomials: impl ExactSizeIterator<Item = Rendered>,
    deadline: &Deadline,
) -> Result<(), Fault> {
    validate_system_format(out.out_format)?;
    emit(out.output.as_deref(), deadline, None, |writer| {
        format::write(out.out_format, header, polynomials, writer)
    })
}

/// Write the counters of a run to standard error, one per line.
fn write_report(report: &ComputeReport, equality_checked: bool) -> Result<(), Fault> {
    let mut lines = vec![
        format!(
            "backend: {}",
            match report.backend {
                Backend::F4 => "f4",
                Backend::Classic => "classic",
            }
        ),
        format!("elapsed_seconds: {}", report.elapsed.as_secs_f64()),
        format!("threads_used: {}", report.threads_used),
    ];
    if let Some(counters) = report.counters {
        lines.extend([
            format!("batches: {}", counters.batches),
            format!("matrix_rows: {}", counters.matrix_rows),
            format!("matrix_columns: {}", counters.matrix_columns),
            format!("matrix_nonzeros: {}", counters.matrix_nonzeros),
            format!("zero_rows: {}", counters.zero_rows),
            format!("new_pivots: {}", counters.new_pivots),
            format!("lane_restarts: {}", counters.lane_restarts),
            format!("batch_retries: {}", counters.batch_retries),
            format!("basis_monomials: {}", counters.basis_monomials),
            format!("pairs_generated: {}", counters.pairs_generated),
            format!(
                "pairs_discarded_product: {}",
                counters.pairs_discarded_product
            ),
            format!("pairs_discarded_b: {}", counters.pairs_discarded_b),
            format!("pairs_discarded_m: {}", counters.pairs_discarded_m),
            format!("pairs_discarded_f: {}", counters.pairs_discarded_f),
        ]);
    }
    if let Some(concurrency) = report.modular_concurrency {
        lines.push(format!("modular_concurrency: {concurrency}"));
    }
    if let Some(lift) = report.modular {
        lines.extend([
            format!("primes_consumed: {}", lift.primes_consumed),
            format!("primes_skipped: {}", lift.primes_skipped),
            format!("primes_folded: {}", lift.primes_folded),
            format!("primes_discarded: {}", lift.primes_discarded),
            format!("confirming_primes: {}", lift.confirming_primes),
            format!("modulus_bits: {}", lift.modulus_bits),
            format!("established: {}", established_name(lift.established)),
        ]);
    }
    if equality_checked {
        lines.push("equality_check: passed".to_string());
    }
    let stderr = io::stderr();
    let mut handle = stderr.lock();
    for line in lines {
        writeln!(handle, "{line}")
            .map_err(|error| Fault::of_io("cannot write standard error", &error))?;
    }
    Ok(())
}

fn of_expression(error: ExpressionError) -> Fault {
    match error {
        ExpressionError::Timeout
        | ExpressionError::MemoryLimitExceeded
        | ExpressionError::ExponentLimit { .. }
        | ExpressionError::Compute(ComputeError::Timeout)
        | ExpressionError::Compute(ComputeError::MemoryLimitExceeded)
        | ExpressionError::Compute(ComputeError::DegreeLimit { .. })
        | ExpressionError::Compute(ComputeError::ExponentLimit { .. })
        | ExpressionError::Compute(ComputeError::TableFull)
        | ExpressionError::Compute(ComputeError::IndexLimit)
        | ExpressionError::Compute(ComputeError::PrimesExhausted) => {
            Fault::limit(error.to_string())
        }
        ExpressionError::Parse(_)
        | ExpressionError::Ring(_)
        | ExpressionError::NestingLimit { .. }
        | ExpressionError::Arithmetic(_) => Fault::usage(error.to_string()),
    }
}

fn of_format_read(origin: &str, error: format::ReadError) -> Fault {
    match error {
        format::ReadError::Format(message) => Fault::usage(message),
        format::ReadError::Envelope(error) => {
            let fault = match error {
                EnvelopeError::Ring(_) | EnvelopeError::RingMismatch | EnvelopeError::Format(_) => {
                    Fault::usage(error.to_string())
                }
                error => of_envelope(error),
            };
            Fault {
                message: format!("{origin}: {}", fault.message),
                ..fault
            }
        }
    }
}

fn of_source_read(origin: &str, error: bounded_io::ReadError) -> Fault {
    of_bounded_read(origin, error)
}

fn of_bounded_read(origin: &str, error: bounded_io::ReadError) -> Fault {
    match error {
        bounded_io::ReadError::Io(error) => Fault::of_io(&format!("cannot read {origin}"), &error),
        bounded_io::ReadError::Timeout | bounded_io::ReadError::MemoryLimitExceeded => {
            Fault::limit(format!("{origin}: {error}"))
        }
        bounded_io::ReadError::TooLong { limit } => {
            Fault::limit(format!("{origin} is longer than {limit} bytes"))
        }
        bounded_io::ReadError::InvalidUtf8 => Fault::usage(format!("{origin} is not valid UTF-8")),
    }
}

fn of_envelope(error: EnvelopeError) -> Fault {
    match error {
        EnvelopeError::Timeout | EnvelopeError::MemoryLimitExceeded => {
            Fault::limit(error.to_string())
        }
        EnvelopeError::Expression(error) => of_expression(error),
        EnvelopeError::EqualityCheck(error) => of_equality(error),
        EnvelopeError::Verification(error) => {
            if error.is_exhaustion() {
                Fault::limit(error.to_string())
            } else {
                Fault::rejected(error.to_string())
            }
        }
        EnvelopeError::CertificateMismatch => Fault::rejected(error.to_string()),
        EnvelopeError::RingMismatch | EnvelopeError::Format(_) | EnvelopeError::Ring(_) => {
            Fault::internal(error.to_string())
        }
    }
}

fn of_equality(error: EqualityCheckError) -> Fault {
    match error {
        EqualityCheckError::Candidate(error) => {
            let fault = of_basis(error);
            Fault {
                message: format!("the equality check failed: {}", fault.message),
                ..fault
            }
        }
        EqualityCheckError::IdentityMismatch { .. } => Fault::internal(error.to_string()),
        EqualityCheckError::RingMismatch
        | EqualityCheckError::ReverseMembership { .. }
        | EqualityCheckError::ForwardMembership { .. } => {
            Fault::usage(format!("the equality check failed: {error}"))
        }
        EqualityCheckError::ExponentLimit { .. }
        | EqualityCheckError::Timeout
        | EqualityCheckError::MemoryLimitExceeded => {
            Fault::limit(format!("the equality check stopped: {error}"))
        }
    }
}

fn of_record_verification(error: EnvelopeError) -> Fault {
    match error {
        EnvelopeError::Timeout | EnvelopeError::MemoryLimitExceeded => {
            Fault::limit(error.to_string())
        }
        EnvelopeError::Verification(error) => of_verifier_error(error),
        EnvelopeError::CertificateMismatch => Fault::rejected(error.to_string()),
        EnvelopeError::Expression(error) => {
            let fault = of_expression(error);
            if fault.code == 3 {
                fault
            } else {
                Fault::rejected(format!(
                    "the result record is not verified: {}",
                    fault.message
                ))
            }
        }
        EnvelopeError::EqualityCheck(_)
        | EnvelopeError::Format(_)
        | EnvelopeError::RingMismatch
        | EnvelopeError::Ring(_) => {
            Fault::rejected(format!("the result record is not verified: {error}"))
        }
    }
}

fn of_ring(error: RingError) -> Fault {
    Fault::usage(error.to_string())
}

fn of_compute(error: ComputeError) -> Fault {
    Fault::limit(error.to_string())
}

fn of_hilbert(error: HilbertError) -> Fault {
    Fault::limit(error.to_string())
}

fn of_normal_form(error: NormalFormError) -> Fault {
    match error {
        NormalFormError::RingMismatch => Fault::usage(error.to_string()),
        _ => Fault::limit(error.to_string()),
    }
}

fn of_basis(error: BasisError) -> Fault {
    match error {
        BasisError::ExponentLimit { .. }
        | BasisError::Timeout
        | BasisError::MemoryLimitExceeded => Fault::limit(error.to_string()),
        _ => Fault::usage(error.to_string()),
    }
}

/// Map a rational certification failure.
///
/// `supplied` is true when the basis came from `--basis`.
fn of_rational_certify(error: RationalCertifyError, supplied: bool) -> Fault {
    let candidate = if supplied {
        "the supplied basis"
    } else {
        "the computed basis"
    };
    match error {
        RationalCertifyError::RingMismatch | RationalCertifyError::InputMismatch => {
            Fault::internal(error.to_string())
        }
        RationalCertifyError::TooManyVariables
        | RationalCertifyError::Driver(_)
        | RationalCertifyError::Auxiliary(_)
        | RationalCertifyError::VerifierExhausted(_)
        | RationalCertifyError::DegreeLimit { .. }
        | RationalCertifyError::ExponentLimit { .. }
        | RationalCertifyError::Timeout
        | RationalCertifyError::MemoryLimitExceeded => Fault::limit(error.to_string()),
        RationalCertifyError::PrimeField(error) => of_certify(error),
        RationalCertifyError::Inconclusive { primes } => Fault::inconclusive(format!(
            "no tried prime confirmed {candidate} (tried {primes:?}). The result is inconclusive: \
             it does not show that the basis is wrong, and it does not show that the basis is right. \
             For an affine input, the divisibility check at each prime runs against the auxiliary \
             basis H of the homogenized generators, so a wrong H also gives this result"
        )),
        RationalCertifyError::AuxiliaryRejected(error) => Fault::inconclusive(format!(
            "the verifier rejected the auxiliary basis computed for the homogenized generators: {error}. \
             The result is inconclusive: this does not show that {candidate} is wrong"
        )),
        RationalCertifyError::Rejected(error) => Fault::rejected(format!(
            "the verifier rejected the certificate written for {candidate}: {error}. \
             {candidate} is not the reduced Gröbner basis of the ideal of the input"
        )),
        RationalCertifyError::Defect(error) => Fault::internal(format!(
            "the verifier rejected the certificate that sylvester wrote for {candidate}: {error}. \
             This is a defect of sylvester and says nothing about {candidate}"
        )),
    }
}

fn of_certify(error: CertifyError) -> Fault {
    match error {
        CertifyError::Engine(_)
        | CertifyError::WriterExhausted(_)
        | CertifyError::VerifierExhausted(_)
        | CertifyError::CapExceeded { .. } => Fault::limit(error.to_string()),
        CertifyError::Emitter(_) | CertifyError::InputMismatch | CertifyError::Rejected(_) => {
            Fault::internal(error.to_string())
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_rejected_auxiliary_basis_exits_as_inconclusive() {
        let error = RationalCertifyError::AuxiliaryRejected(
            sylvester::verify::VerifyError::AuxiliaryMembershipRemainder { input: 0 },
        );
        let fault = of_rational_certify(error, true);
        assert_eq!(fault.code, 6);
        assert!(
            fault.message.contains("auxiliary basis"),
            "{}",
            fault.message
        );
        assert!(
            fault
                .message
                .contains("does not show that the supplied basis is wrong"),
            "{}",
            fault.message
        );
    }

    #[test]
    fn each_rejection_class_has_its_own_exit_code() {
        use sylvester::verify::VerifyError;
        let refuted = RationalCertifyError::Rejected(VerifyError::BasisMembership { basis: 0 });
        assert_eq!(of_rational_certify(refuted, true).code, 1);
        let defect = RationalCertifyError::Defect(VerifyError::Divisibility { basis: 0 });
        let fault = of_rational_certify(defect, true);
        assert_eq!(fault.code, 4);
        assert!(
            fault.message.contains("defect of sylvester"),
            "{}",
            fault.message
        );
        let inconclusive = RationalCertifyError::Inconclusive { primes: vec![7] };
        assert_eq!(of_rational_certify(inconclusive, false).code, 6);
    }
}
