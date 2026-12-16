//! Golden tests for the `sylv` binary.
//!
//! Each test runs the built binary through `CARGO_BIN_EXE_sylv` on a
//! committed input under `tests/inputs`, and asserts the standard output
//! and the exit code. The codes are the ones `docs/rational-design.md` section
//! 8.4 lists.

#[path = "cli/parametrization.rs"]
mod parametrization;

use std::env;
use std::fs;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

use serde_json::{Value, json};

/// What one run of `sylv` printed.
struct Run {
    code: i32,
    out: String,
    err: String,
}

/// Run `sylv` with no standard input.
fn sylv(args: &[&str]) -> Run {
    run(args, None)
}

/// Run `sylv` on text it reads from standard input.
fn sylv_stdin(args: &[&str], input: &str) -> Run {
    run(args, Some(input.as_bytes()))
}

fn run(args: &[&str], input: Option<&[u8]>) -> Run {
    let mut child = Command::new(env!("CARGO_BIN_EXE_sylv"))
        .args(args)
        .stdin(if input.is_some() {
            Stdio::piped()
        } else {
            Stdio::null()
        })
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("the binary starts");
    let write = input.map(|bytes| {
        child
            .stdin
            .take()
            .expect("a pipe on standard input")
            .write_all(bytes)
    });
    let output = child.wait_with_output().expect("the binary exits");
    let code = output.status.code().expect("the binary exits with a code");
    // A usage error can close the pipe before the parent writes to it.
    if let Some(Err(error)) = write {
        assert!(
            code == 2 && error.kind() == std::io::ErrorKind::BrokenPipe,
            "stdin write failed with exit code {code}: {error}"
        );
    }
    Run {
        code,
        out: String::from_utf8(output.stdout).expect("UTF-8 on standard output"),
        err: String::from_utf8(output.stderr).expect("UTF-8 on standard error"),
    }
}

/// A committed input.
fn input(name: &str) -> String {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/inputs")
        .join(name)
        .to_str()
        .expect("the path is UTF-8")
        .to_string()
}

/// A file this test writes. Every test names its own.
fn scratch(name: &str) -> PathBuf {
    let directory = env::temp_dir().join("sylv-cli-tests");
    fs::create_dir_all(&directory).expect("the scratch directory");
    let path = directory.join(name);
    let _ = fs::remove_file(&path);
    path
}

/// The path as the command line takes it.
fn text_of(path: &Path) -> String {
    path.to_str().expect("the path is UTF-8").to_string()
}

/// The reduced basis of cyclic-3 over `F_32003`, in the ring of
/// `cyclic3.text`.
const CYCLIC3: &str = "\
# vars: x, y, z
# modulus: 32003
z^3 + 32002
y^2 + y*z + z^2
x + y + z
";

/// The reduced basis of cyclic-3 over `Q`.
const CYCLIC3_Q: &str = "\
# vars: x, y, z
# coefficients: rationals
z^3 - 1
y^2 + y*z + z^2
x + y + z
";

/// The reduced basis of cyclic-3 over `F_32003`, in the ring the `ms` and
/// `syl` inputs name.
const CYCLIC3_SYNTHETIC: &str = "\
# vars: x1, x2, x3
# modulus: 32003
x3^3 + 32002
x2^2 + x2*x3 + x3^2
x1 + x2 + x3
";

#[test]
fn gb_reads_a_text_system() {
    let run = sylv(&["gb", &input("cyclic3.text")]);
    assert_eq!(run.code, 0, "{}", run.err);
    assert_eq!(run.out, CYCLIC3);
}

#[test]
fn gb_reads_a_text_system_over_the_rationals() {
    let run = sylv(&["gb", &input("cyclic3-q.text")]);
    assert_eq!(run.code, 0, "{}", run.err);
    assert_eq!(run.out, CYCLIC3_Q);
}

#[test]
fn gb_reads_an_ms_system() {
    let run = sylv(&["gb", &input("cyclic3.ms")]);
    assert_eq!(run.code, 0, "{}", run.err);
    assert_eq!(run.out, CYCLIC3_SYNTHETIC);
}

#[test]
fn gb_reads_an_ms_system_over_the_rationals() {
    let run = sylv(&["gb", &input("cyclic3-q.ms")]);
    assert_eq!(run.code, 0, "{}", run.err);
    assert_eq!(
        run.out,
        "\
# vars: x1, x2, x3
# coefficients: rationals
x3^3 - 1
x2^2 + x2*x3 + x3^2
x1 + x2 + x3
"
    );
}

#[test]
fn gb_reads_a_syl_system_under_a_named_modulus() {
    let run = sylv(&["gb", &input("cyclic3.syl"), "--modulus", "32003"]);
    assert_eq!(run.code, 0, "{}", run.err);
    assert_eq!(run.out, CYCLIC3_SYNTHETIC);
}

#[test]
fn gb_reads_a_benchmark_syl_input() {
    let run = sylv(&["gb", &input("cyclic4.syl"), "--modulus", "32003"]);
    assert_eq!(run.code, 0, "{}", run.err);
    let lines: Vec<&str> = run.out.lines().collect();
    assert_eq!(lines[0], "# vars: x1, x2, x3, x4");
    assert_eq!(lines[1], "# modulus: 32003");
    assert_eq!(lines.len(), 9, "cyclic-4 has 7 basis elements");
}

#[test]
fn gb_reads_standard_input_as_text() {
    let run = sylv_stdin(&["gb"], CYCLIC3);
    assert_eq!(run.code, 0, "{}", run.err);
    assert_eq!(run.out, CYCLIC3, "the basis of a basis is the basis");
}

#[test]
fn gb_writes_the_ms_format() {
    let run = sylv(&["gb", &input("cyclic3.text"), "--out-format", "ms"]);
    assert_eq!(run.code, 0, "{}", run.err);
    assert_eq!(
        run.out,
        "\
x,y,z
32003
z^3+32002,
y^2+y*z+z^2,
x+y+z
"
    );
}

#[test]
fn gb_writes_the_syl_format() {
    let run = sylv(&["gb", &input("cyclic3.text"), "--out-format", "syl"]);
    assert_eq!(run.code, 0, "{}", run.err);
    assert_eq!(
        run.out,
        "\
3
1,0,0,3;32002,0,0,0
1,0,2,0;1,0,1,1;1,0,0,2
1,1,0,0;1,0,1,0;1,0,0,1
"
    );
}

#[test]
fn gb_writes_rational_coefficients_in_the_syl_format() {
    let run = sylv(&["gb", &input("halves.text"), "--out-format", "syl"]);
    assert_eq!(run.code, 0, "{}", run.err);
    assert_eq!(
        run.out,
        "\
2
1,2,0;-2,0,1
1,1,1;-1/3,0,0
1,0,2;-1/6,1,0
"
    );
}

#[test]
fn ms_output_reads_back_as_the_same_basis() {
    let path = scratch("round-trip.ms");
    let run = sylv(&[
        "gb",
        &input("cyclic3.text"),
        "--out-format",
        "ms",
        "-o",
        &text_of(&path),
    ]);
    assert_eq!(run.code, 0, "{}", run.err);
    let back = sylv(&["gb", &text_of(&path)]);
    assert_eq!(back.code, 0, "{}", back.err);
    assert_eq!(back.out, CYCLIC3);
}

#[test]
fn a_zero_variable_basis_round_trips_through_polynomial_formats() {
    for (domain, syl_flags, expected) in [
        (
            r#"{"kind":"prime_field","modulus":7}"#,
            &["--modulus", "7"][..],
            "# vars: \n# modulus: 7\n1\n",
        ),
        (
            r#"{"kind":"rationals"}"#,
            &["--rationals"][..],
            "# vars: \n# coefficients: rationals\n1\n",
        ),
    ] {
        let record = format!(
            r#"{{
                "schema":"sylv-result-v1",
                "order":"grevlex-v1",
                "domain":{domain},
                "variables":[],
                "input":["1"],
                "basis":["1"],
                "claimed_provenance":"unverified"
            }}"#
        );
        for format in ["text", "ms", "syl"] {
            let written = sylv_stdin(
                &["gb", "--in-format", "json", "--out-format", format],
                &record,
            );
            assert_eq!(written.code, 0, "{format}: {}", written.err);
            let mut args = vec!["gb", "--in-format", format];
            if format == "syl" {
                args.extend_from_slice(syl_flags);
            }
            let read = sylv_stdin(&args, &written.out);
            assert_eq!(read.code, 0, "{format}: {}", read.err);
            assert_eq!(read.out, expected, "{format}");
        }
    }
}

#[test]
fn an_explicit_output_format_overrides_the_extension() {
    let path = scratch("explicit.json");
    let input = input("quotient.text");
    let expected = sylv(&["gb", &input]);
    let run = sylv(&["gb", &input, "--out-format", "text", "-o", &text_of(&path)]);
    assert_eq!(run.code, 0, "{}", run.err);
    assert_eq!(fs::read_to_string(&path).unwrap(), expected.out);
    fs::remove_file(path).unwrap();
}

#[test]
fn json_output_preserves_the_ring_input_and_basis() {
    let path = scratch("result.json");
    let run = sylv(&["gb", &input("quotient.text"), "-o", &text_of(&path)]);
    assert_eq!(run.code, 0, "{}", run.err);
    let record = fs::read_to_string(&path).expect("the JSON record");
    assert!(record.contains("sylv-result-v1"));
    assert!(record.contains("\"input\""));
    assert!(record.contains("\"basis\""));

    let back = sylv(&[
        "gb",
        &text_of(&path),
        "--in-format",
        "json",
        "--out-format",
        "text",
    ]);
    assert_eq!(back.code, 0, "{}", back.err);
    assert_eq!(back.out, "# vars: x, y\n# modulus: 7\nx^2\ny^2\n");
}

#[test]
fn gb_json_source_uses_the_saved_input() {
    let record = division_record(r#"{"kind":"prime_field","modulus":7}"#, "1");
    let run = sylv_stdin(
        &["gb", "--in-format", "json", "--out-format", "text"],
        &record,
    );
    assert_eq!(run.code, 0, "{}", run.err);
    assert_eq!(run.out, "# vars: x\n# modulus: 7\nx\n");
}

#[test]
fn certificate_and_result_paths_cannot_collide() {
    let path = scratch("same-output-path");
    let run = sylv(&[
        "certify",
        &input("quotient.text"),
        "--certificate",
        &text_of(&path),
        "-o",
        &text_of(&path),
    ]);
    assert_eq!(run.code, 2, "{}", run.err);
    assert!(run.err.contains("different paths"), "{}", run.err);
    assert!(!path.exists());
}

#[test]
fn output_paths_must_differ_from_every_input() {
    let source = scratch("protected.text");
    fs::copy(input("quotient.text"), &source).unwrap();
    let original = fs::read(&source).unwrap();
    let certificate = text_of(&scratch("protected.cert"));
    let source = text_of(&source);
    let made = sylv(&["certify", &source, "--certificate", &certificate]);
    assert_eq!(made.code, 0, "{}", made.err);
    let bytes = fs::read(&certificate).unwrap();

    for args in [
        vec!["verify", &certificate, "--json", "-o", &certificate],
        vec!["verify", &certificate, "--against", &source, "-o", &source],
        vec!["normal-form", "--basis", &source, "--poly=x", "-o", &source],
        vec![
            "member",
            "--basis",
            &source,
            "--poly-file",
            &certificate,
            "-o",
            &certificate,
        ],
        vec!["certify", &source, "--certificate", &source],
        vec!["dim", &source, "-o", &source],
        vec!["quotient", &source, "--json", "-o", &source],
    ] {
        let run = sylv(&args);
        assert_eq!(run.code, 2, "{args:?} {}", run.err);
        assert!(run.err.contains("different paths"), "{args:?} {}", run.err);
        assert_eq!(fs::read(&source).unwrap(), original);
        assert_eq!(fs::read(&certificate).unwrap(), bytes);
    }
    let output = scratch("quiet-output.text");
    let quiet = sylv(&[
        "verify",
        &certificate,
        "--against",
        &source,
        "--quiet",
        "-o",
        &text_of(&output),
    ]);
    assert_eq!(quiet.code, 0, "{}", quiet.err);
    assert!(quiet.err.is_empty() && quiet.out.is_empty());
    assert_eq!(fs::read_to_string(output).unwrap(), made.out);
}

#[cfg(unix)]
#[test]
fn output_cannot_alias_an_input() {
    use std::os::unix::fs::symlink;

    let source = scratch("protected-alias.text");
    fs::copy(input("quotient.text"), &source).unwrap();
    let alias = scratch("protected-output.json");
    for link in [fs::hard_link::<&PathBuf, &PathBuf>, symlink] {
        link(&source, &alias).unwrap();
        let run = sylv(&["gb", &text_of(&source), "-o", &text_of(&alias)]);
        assert_eq!(run.code, 2, "{}", run.err);
        assert_eq!(fs::read(&alias).unwrap(), fs::read(&source).unwrap());
        fs::remove_file(&alias).unwrap();
    }
}

#[test]
fn a_missing_result_directory_preserves_the_previous_certificate() {
    let certificate = scratch("publication.cert");
    fs::write(&certificate, b"old certificate").unwrap();
    for extension in ["text", "json"] {
        let result = scratch("no-output-parent").join(format!("result.{extension}"));
        let run = sylv(&[
            "certify",
            &input("quotient-q.text"),
            "--certificate",
            &text_of(&certificate),
            "-o",
            &text_of(&result),
        ]);
        assert_eq!(run.code, 5, "{}", run.err);
        assert!(
            !run.err.contains("an isolated verifier accepted"),
            "{}",
            run.err
        );
        assert_eq!(fs::read(&certificate).unwrap(), b"old certificate");
    }
}

#[test]
fn a_certified_json_encoding_failure_preserves_both_files() {
    for (domain, source, memory) in [
        ("prime", include_str!("inputs/quotient.text"), "2560"),
        ("rational", include_str!("inputs/quotient-q.text"), "5KiB"),
    ] {
        let certificate = scratch(&format!("encoding-failure-{domain}.cert"));
        let result = scratch(&format!("encoding-failure-{domain}.json"));
        fs::write(&certificate, b"previous certificate").unwrap();
        fs::write(&result, b"previous result").unwrap();
        let run = sylv_stdin(
            &[
                "certify",
                "--threads",
                "1",
                "--progress",
                "--memory",
                memory,
                "--certificate",
                &text_of(&certificate),
                "-o",
                &text_of(&result),
            ],
            source,
        );
        assert!(run.err.contains("phase: output"), "{domain}: {}", run.err);
        assert_eq!(run.code, 3, "{domain}: {}", run.err);
        assert!(
            run.err
                .contains("the computation record passed its memory limit"),
            "{domain}: {}",
            run.err
        );
        assert!(
            !run.err.contains("an isolated verifier accepted"),
            "{}",
            run.err
        );
        assert_eq!(fs::read(&certificate).unwrap(), b"previous certificate");
        assert_eq!(fs::read(&result).unwrap(), b"previous result");
        fs::remove_file(certificate).unwrap();
        fs::remove_file(result).unwrap();
    }
}

#[test]
fn rational_equality_check_is_explicit_in_text_and_json() {
    let text = sylv(&["gb", &input("quotient-q.text"), "--check-equality"]);
    assert_eq!(text.code, 0, "{}", text.err);
    assert!(
        text.out.starts_with("# equality_check: passed\n"),
        "{}",
        text.out
    );
    assert!(
        text.out.contains("# coefficients: rationals\n"),
        "{}",
        text.out
    );

    let path = scratch("checked-rational-result.json");
    let json = sylv(&[
        "gb",
        &input("quotient-q.text"),
        "--check-equality",
        "--out-format",
        "json",
        "-o",
        &text_of(&path),
    ]);
    assert_eq!(json.code, 0, "{}", json.err);
    let record = fs::read_to_string(path).expect("the JSON record");
    assert!(record.contains("\"claimed_provenance\": \"equals_input\""));
}

#[test]
fn a_rational_record_rechecks_input_before_a_quotient() {
    let path = scratch("checked-rational-quotient.json");
    let saved = sylv(&[
        "gb",
        &input("quotient-q.text"),
        "--check-equality",
        "--out-format",
        "json",
        "-o",
        &text_of(&path),
    ]);
    assert_eq!(saved.code, 0, "{}", saved.err);

    let quotient = sylv(&[
        "quotient",
        &text_of(&path),
        "--in-format",
        "json",
        "--from-basis",
        "--check-equality",
        "--dimension",
    ]);
    assert_eq!(quotient.code, 0, "{}", quotient.err);
    assert!(quotient.out.starts_with("# equality_check: passed\n"));
    assert!(quotient.out.ends_with("dimension: 4\n"));

    let tampered = scratch("tampered-rational-quotient.json");
    let record = fs::read_to_string(&path).expect("the JSON record");
    fs::write(&tampered, record.replacen("\"x^2\"", "\"x\"", 1)).expect("the tampered JSON record");
    let rejected = sylv(&[
        "quotient",
        &text_of(&tampered),
        "--in-format",
        "json",
        "--from-basis",
        "--check-equality",
        "--dimension",
    ]);
    assert_eq!(rejected.code, 2, "{}", rejected.err);
    assert!(rejected.err.contains("equality check"), "{}", rejected.err);
}

#[test]
fn json_certificates_are_data_until_their_record_is_reverified() {
    let path = scratch("certified-result.json");
    let run = sylv(&["certify", &input("quotient.text"), "-o", &text_of(&path)]);
    assert_eq!(run.code, 0, "{}", run.err);
    let record = fs::read_to_string(&path).expect("the JSON record");
    assert!(record.contains("\"certificate\""));
    assert!(record.contains("\"claimed_provenance\": \"certified\""));

    let verified = sylv(&["verify", &text_of(&path)]);
    assert_eq!(verified.code, 0, "{}", verified.err);
    assert_eq!(verified.out, "# vars: x, y\n# modulus: 7\nx^2\ny^2\n");
    assert!(verified.err.is_empty(), "{}", verified.err);

    let tampered = scratch("tampered-result.json");
    fs::write(&tampered, record.replacen("\"x^2\"", "\"1\"", 1)).expect("the tampered JSON record");
    let rejected = sylv(&["verify", &text_of(&tampered)]);
    assert_eq!(rejected.code, 1, "{}", rejected.err);
    assert!(rejected.err.contains("does not match"), "{}", rejected.err);

    fs::write(&tampered, record.replacen("\"x^2\"", "\"x^65536\"", 1))
        .expect("the record with an exponent beyond the parser limit");
    let limited = sylv(&["verify", &text_of(&tampered)]);
    assert_eq!(limited.code, 3, "{}", limited.err);
    assert!(limited.out.is_empty());
    assert!(limited.err.contains("exponent"), "{}", limited.err);

    let back = sylv(&[
        "quotient",
        &text_of(&path),
        "--in-format",
        "json",
        "--from-basis",
    ]);
    assert_eq!(back.code, 0, "{}", back.err);
    assert!(!back.out.contains("established:"), "{}", back.out);
}

#[test]
fn gb_reports_the_counters_on_standard_error() {
    let run = sylv(&["gb", &input("cyclic3.text"), "--report"]);
    assert_eq!(run.code, 0, "{}", run.err);
    assert_eq!(run.out, CYCLIC3);
    assert!(run.err.contains("backend: f4"), "{}", run.err);
    assert!(run.err.contains("pairs_generated: "), "{}", run.err);
}

#[test]
fn progress_reports_named_phases_without_percentages() {
    let run = sylv(&["gb", &input("quotient.text"), "--progress"]);
    assert_eq!(run.code, 0, "{}", run.err);
    assert!(run.err.contains("phase: read"), "{}", run.err);
    assert!(run.err.contains("phase: compute"), "{}", run.err);
    assert!(run.err.contains("phase: output"), "{}", run.err);
    assert!(!run.err.contains('%'), "{}", run.err);
}

#[test]
fn memory_limits_accept_binary_byte_suffixes() {
    let run = sylv(&["gb", &input("quotient.text"), "--memory", "512KiB"]);
    assert_eq!(run.code, 0, "{}", run.err);
    assert_eq!(run.out, "# vars: x, y\n# modulus: 7\nx^2\ny^2\n");
}

#[test]
fn gb_reports_the_lift_over_the_rationals() {
    let run = sylv(&["gb", &input("cyclic3-q.text"), "--report"]);
    assert_eq!(run.code, 0, "{}", run.err);
    assert_eq!(run.out, CYCLIC3_Q);
    assert!(
        run.err.contains("established: contains-input"),
        "{}",
        run.err
    );
}

#[test]
fn gb_runs_the_classic_backend() {
    let run = sylv(&["gb", &input("cyclic3.text"), "--backend", "classic"]);
    assert_eq!(run.code, 0, "{}", run.err);
    assert_eq!(run.out, CYCLIC3);
}

#[test]
fn certify_writes_a_certificate_the_verifier_accepts() {
    let path = scratch("f4.cert");
    let run = sylv(&[
        "certify",
        &input("cyclic3.text"),
        "--certificate",
        &text_of(&path),
    ]);
    assert_eq!(run.code, 0, "{}", run.err);
    assert_eq!(run.out, CYCLIC3);
    let bytes = fs::read(&path).expect("the certificate file");
    assert_eq!(bytes[0], b'S', "the F4 backend writes sylv-gb-cert-v2");

    let verified = sylv(&["verify", &text_of(&path)]);
    assert_eq!(verified.code, 0, "{}", verified.err);
    assert_eq!(verified.out, CYCLIC3_SYNTHETIC);
    assert!(
        verified.err.contains("synthetic names x1 to x3"),
        "{}",
        verified.err
    );
}

#[test]
fn certify_writes_a_v1_certificate_under_the_classic_backend() {
    let path = scratch("classic.cert");
    let run = sylv(&[
        "certify",
        &input("cyclic3.text"),
        "--backend",
        "classic",
        "--certificate",
        &text_of(&path),
    ]);
    assert_eq!(run.code, 0, "{}", run.err);
    assert_eq!(run.out, CYCLIC3);
    let bytes = fs::read(&path).expect("the certificate file");
    assert_eq!(bytes[0], b'{', "the classic backend writes sylv-gb-cert-v1");

    let verified = sylv(&["verify", &text_of(&path)]);
    assert_eq!(verified.code, 0, "{}", verified.err);
    assert_eq!(verified.out, CYCLIC3_SYNTHETIC);
}

#[test]
fn verify_against_preserves_input_positions_in_both_prime_schemas() {
    let source = "# vars: x, y\n# modulus: 7\n2*x^2\n0\ny\n2*x^2\n";
    for (backend, filename) in [("classic", "against-v1.cert"), ("f4", "against-v2.cert")] {
        let certificate = text_of(&scratch(filename));
        let certified = sylv_stdin(
            &[
                "certify",
                "--backend",
                backend,
                "--certificate",
                &certificate,
            ],
            source,
        );
        assert_eq!(certified.code, 0, "{backend}: {}", certified.err);
        let args = ["verify", &certificate, "--against", "-"];
        let renamed = sylv_stdin(&args, "# vars: u, v\n# modulus: 7\n-5*u^2\n7\nv\n2*u^2\n");
        assert_eq!(renamed.code, 0, "{backend}: {}", renamed.err);
        assert_eq!(renamed.out, "# vars: u, v\n# modulus: 7\nu^2\nv\n");
        assert!(renamed.err.contains("matches the certificate's input list"));

        for (source, diagnostic) in [
            (
                source.replace("modulus: 7", "modulus: 11"),
                "prime field of 7",
            ),
            (
                source.replace("# modulus: 7", "# coefficients: rationals"),
                "prime field of 7",
            ),
            (source.replace("x, y", "x, y, z"), "certificate has 2"),
            (source.replace("x, y", "y, x"), "polynomial 1 differs"),
            (
                source.replace("2*x^2\n0", "0\n2*x^2"),
                "polynomial 1 differs",
            ),
            (source.replacen("2*x^2", "x^2", 1), "polynomial 1 differs"),
            (source.replace("0\n", ""), "certificate holds 4"),
            (
                source.trim_end_matches("2*x^2\n").to_string(),
                "certificate holds 4",
            ),
        ] {
            let rejected = sylv_stdin(&args, &source);
            assert_eq!(rejected.code, 1, "{backend}: {}", rejected.err);
            assert!(rejected.out.is_empty(), "{backend}: {}", rejected.out);
            assert!(
                rejected.err.contains(diagnostic),
                "{backend}: expected {diagnostic:?} in {}",
                rejected.err
            );
        }
    }
}

#[test]
fn verify_against_compares_exact_rationals_in_both_v3_kinds() {
    for (filename, polynomial, kind) in [
        (
            "against-v3-homogeneous.cert",
            "-2/3*x^2",
            "homogeneous input",
        ),
        ("against-v3-affine.cert", "x^2 -2/3", "affine input"),
    ] {
        let certificate = text_of(&scratch(filename));
        let source =
            format!("# vars: x, y\n# coefficients: rationals\n{polynomial}\n0\ny\n{polynomial}\n");
        let certified = sylv_stdin(&["certify", "--certificate", &certificate], &source);
        assert_eq!(certified.code, 0, "{}", certified.err);
        let args = ["verify", &certificate, "--against", "-"];
        let equivalent = sylv_stdin(&args, &source.replace("-2/3", "-4/6"));
        assert_eq!(equivalent.code, 0, "{}", equivalent.err);
        assert_eq!(equivalent.out, certified.out);
        assert!(equivalent.err.contains(kind), "{}", equivalent.err);
        assert!(
            equivalent
                .err
                .contains("matches the certificate's input list")
        );

        let wrong_sign = sylv_stdin(&args, &source.replacen("-2/3", "+2/3", 1));
        assert_eq!(wrong_sign.code, 1, "{}", wrong_sign.err);
        assert!(wrong_sign.out.is_empty());
        assert!(
            wrong_sign.err.contains("polynomial 1 differs"),
            "{}",
            wrong_sign.err
        );

        let output = scratch("against-v3-mismatch-output.text");
        fs::write(&output, "old output").expect("the previous output");
        let rejected = sylv_stdin(
            &[
                "verify",
                &certificate,
                "--against",
                "-",
                "-o",
                &text_of(&output),
                "--quiet",
            ],
            &source.replace("0\n", ""),
        );
        assert_eq!(rejected.code, 1, "{}", rejected.err);
        assert!(rejected.out.is_empty());
        assert_eq!(
            fs::read_to_string(output).expect("the previous output"),
            "old output"
        );
    }
}

#[test]
fn verify_against_uses_a_records_ordered_names_and_saved_input() {
    let record = text_of(&scratch("against-certified-record.json"));
    let original = "# vars: x, y\n# modulus: 7\n2*x^2\n0\ny\n";
    let certified = sylv_stdin(
        &["certify", "--out-format", "json", "-o", &record],
        original,
    );
    assert_eq!(certified.code, 0, "{}", certified.err);
    let input = text_of(&scratch("against-input-record.json"));
    let saved = sylv_stdin(&["gb", "--out-format", "json", "-o", &input], original);
    assert_eq!(saved.code, 0, "{}", saved.err);

    let matched = sylv(&["verify", &record, "--against", &input]);
    assert_eq!(matched.code, 0, "{}", matched.err);
    assert_eq!(matched.out, "# vars: x, y\n# modulus: 7\nx^2\ny\n");

    let reordered_names = sylv_stdin(
        &["verify", &record, "--against", "-"],
        "# vars: y, x\n# modulus: 7\n2*y^2\n0\nx\n",
    );
    assert_eq!(reordered_names.code, 1, "{}", reordered_names.err);
    assert!(reordered_names.out.is_empty());
    assert!(
        reordered_names.err.contains("in variable order"),
        "{}",
        reordered_names.err
    );
}

#[test]
fn verify_against_can_read_either_source_from_stdin() {
    let certificate = text_of(&scratch("against-stdin.cert"));
    let source = input("quotient.text");
    let certified = sylv(&["certify", &source, "--certificate", &certificate]);
    assert_eq!(certified.code, 0, "{}", certified.err);
    let bytes = fs::read(&certificate).expect("the certificate");
    let checked = run(
        &["verify", "-", "--against", &source, "--quiet", "--progress"],
        Some(&bytes),
    );
    assert_eq!(checked.code, 0, "{}", checked.err);
    assert!(checked.out.is_empty());
    assert!(checked.err.is_empty());

    let syl = "2\n1,2,0\n1,0,2\n";
    let missing_domain = sylv_stdin(
        &[
            "verify",
            &certificate,
            "--against",
            "-",
            "--against-format",
            "syl",
        ],
        syl,
    );
    assert_eq!(missing_domain.code, 2, "{}", missing_domain.err);
    assert!(missing_domain.err.contains("--modulus"));
    let matched = sylv_stdin(
        &[
            "verify",
            &certificate,
            "--against",
            "-",
            "--against-format",
            "syl",
            "--modulus",
            "7",
        ],
        syl,
    );
    assert_eq!(matched.code, 0, "{}", matched.err);
    assert_eq!(matched.out, "# vars: x1, x2\n# modulus: 7\nx1^2\nx2^2\n");

    let conflict = sylv(&["verify", "-", "--against", "-"]);
    assert_eq!(conflict.code, 2, "{}", conflict.err);
    assert!(conflict.err.contains("two sources read standard input"));
}

#[test]
fn verify_against_compares_a_zero_variable_ring() {
    let certificate = scratch("against-zero-variables.cert");
    fs::write(
        &certificate,
        concat!(
            r#"{"schema":"sylv-gb-cert-v1","order":"grevlex-v1","modulus":7,"nvars":0,"#,
            r#""input":[[]],"basis":[],"origin":[],"membership":[[]],"spairs":[]}"#,
        ),
    )
    .expect("the zero-variable certificate");
    let record = r#"{
        "schema": "sylv-result-v1",
        "order": "grevlex-v1",
        "domain": {"kind": "prime_field", "modulus": 7},
        "variables": [],
        "input": ["0"],
        "basis": [],
        "claimed_provenance": "unverified"
    }"#;
    let accepted = sylv_stdin(
        &[
            "verify",
            &text_of(&certificate),
            "--against",
            "-",
            "--against-format",
            "json",
        ],
        record,
    );
    assert_eq!(accepted.code, 0, "{}", accepted.err);
    assert_eq!(accepted.out, "# vars: \n# modulus: 7\n");
}

#[test]
fn gb_certified_writes_no_file() {
    let run = sylv(&["gb", &input("cyclic3.text"), "--certified"]);
    assert_eq!(run.code, 0, "{}", run.err);
    assert_eq!(run.out, CYCLIC3);
}

#[test]
fn verify_reports_a_truncated_record_as_json() {
    for source in [r#"{"schema":"sylv-result-v1","#, " \n{\n  \"order\":"] {
        let run = sylv_stdin(&["verify", "-", "--json"], source);
        assert_eq!(run.code, 1, "{}", run.err);
        assert!(run.out.is_empty());
        assert!(
            run.err.contains("invalid computation record"),
            "{}",
            run.err
        );
    }
}

#[test]
fn verify_rejects_a_flipped_byte() {
    let path = scratch("flipped.cert");
    let run = sylv(&[
        "certify",
        &input("cyclic3.text"),
        "--certificate",
        &text_of(&path),
    ]);
    assert_eq!(run.code, 0, "{}", run.err);
    let mut bytes = fs::read(&path).expect("the certificate file");
    let last = bytes.len() - 5;
    bytes[last] ^= 1;
    fs::write(&path, &bytes).expect("the flipped certificate");

    let verified = sylv(&["verify", &text_of(&path)]);
    assert_eq!(verified.code, 1, "{}", verified.err);
    assert!(verified.out.is_empty());
    assert!(verified.err.contains("rejected"), "{}", verified.err);
}

#[test]
fn verify_prints_nothing_when_quiet() {
    let path = scratch("quiet.cert");
    let run = sylv(&[
        "certify",
        &input("cyclic3.text"),
        "--certificate",
        &text_of(&path),
    ]);
    assert_eq!(run.code, 0, "{}", run.err);
    let verified = sylv(&["verify", &text_of(&path), "--quiet", "--progress"]);
    assert_eq!(verified.code, 0, "{}", verified.err);
    assert!(verified.out.is_empty());
    assert!(verified.err.is_empty());
}

#[test]
fn verify_rejects_a_file_past_the_byte_cap() {
    let path = scratch("capped.cert");
    let run = sylv(&[
        "certify",
        &input("cyclic3.text"),
        "--certificate",
        &text_of(&path),
    ]);
    assert_eq!(run.code, 0, "{}", run.err);
    let verified = sylv(&["verify", &text_of(&path), "--max-bytes", "10"]);
    assert_eq!(verified.code, 3, "{}", verified.err);
}

#[test]
fn verify_stops_at_the_work_cap_and_accepts_under_a_larger_one() {
    let path = scratch("work-capped.cert");
    let run = sylv(&[
        "certify",
        &input("twisted-cubic-q.text"),
        "--certificate",
        &text_of(&path),
    ]);
    assert_eq!(run.code, 0, "{}", run.err);
    let stopped = sylv(&["verify", &text_of(&path), "--max-work-units", "10"]);
    assert_eq!(stopped.code, 3, "{}", stopped.err);
    let accepted = sylv(&["verify", &text_of(&path), "--max-work-units", "1000000000"]);
    assert_eq!(accepted.code, 0, "{}", accepted.err);
}

/// The reduced basis of the twisted cubic over `Q`.
const TWISTED_CUBIC_Q: &str = "\
# vars: x, y, z, w
# coefficients: rationals
y^2 - x*z
y*z - x*w
z^2 - y*w
";

/// The reduced basis of `x^2 + y - 1, x*y - 2` over `Q`.
const AFFINE_Q: &str = "\
# vars: x, y
# coefficients: rationals
x^2 + y - 1
x*y - 2
y^2 + 2*x - y
";

#[test]
fn certify_over_the_rationals_certifies_a_homogeneous_system() {
    let path = scratch("twisted-cubic.cert");
    let run = sylv(&[
        "certify",
        &input("twisted-cubic-q.text"),
        "--certificate",
        &text_of(&path),
    ]);
    assert_eq!(run.code, 0, "{}", run.err);
    assert_eq!(run.out, TWISTED_CUBIC_Q);
    assert!(
        run.err.contains("isolated verifier accepted"),
        "{}",
        run.err
    );
    assert!(run.err.contains("homogeneous input"), "{}", run.err);
    let bytes = fs::read(&path).expect("the certificate file");
    assert_eq!(&bytes[..7], b"SYLVQB\x03");

    let verified = sylv(&["verify", &text_of(&path)]);
    assert_eq!(verified.code, 0, "{}", verified.err);
    assert!(verified.out.contains("x2^2 - x1*x3"), "{}", verified.out);
    assert!(
        verified.err.contains("homogeneous input"),
        "{}",
        verified.err
    );
    assert!(verified.err.contains("prime "), "{}", verified.err);
    assert!(
        verified.err.contains("reduced Gröbner basis"),
        "{}",
        verified.err
    );
}

#[test]
fn certify_over_the_rationals_certifies_an_affine_system() {
    let path = scratch("affine.cert");
    let run = sylv(&[
        "certify",
        &input("affine-q.text"),
        "--certificate",
        &text_of(&path),
    ]);
    assert_eq!(run.code, 0, "{}", run.err);
    assert_eq!(run.out, AFFINE_Q);
    assert!(run.err.contains("affine input"), "{}", run.err);
    assert!(run.err.contains("homogenization"), "{}", run.err);

    let verified = sylv(&["verify", &text_of(&path)]);
    assert_eq!(verified.code, 0, "{}", verified.err);
    assert!(verified.err.contains("affine input"), "{}", verified.err);
}

const AFFINE_FRACTIONS_VERIFIED: &str = "\
# vars: x1, x2
# coefficients: rationals
x1^2 + 1/2*x2 - 1/2
x1*x2 - 2/3
x2^2 + 4/3*x1 - x2
";

#[test]
fn verify_prints_exactly_the_affine_basis_under_synthetic_names() {
    let path = scratch("affine-fractions.cert");
    let run = sylv(&[
        "certify",
        &input("affine-fractions-q.text"),
        "--certificate",
        &text_of(&path),
    ]);
    assert_eq!(run.code, 0, "{}", run.err);
    let verified = sylv(&["verify", &text_of(&path)]);
    assert_eq!(verified.code, 0, "{}", verified.err);
    assert_eq!(verified.out, AFFINE_FRACTIONS_VERIFIED);
}

#[test]
fn verify_refuses_json_output_before_it_reads_the_bytes() {
    for quiet in [false, true] {
        let mut args = vec!["verify", "no-such-certificate", "--out-format", "json"];
        if quiet {
            args.push("--quiet");
        }
        let run = sylv(&args);
        assert_eq!(run.code, 2, "quiet {quiet}: {}", run.err);
        assert!(run.out.is_empty(), "{}", run.out);
        assert!(
            run.err.contains("JSON output is available"),
            "quiet {quiet}: {}",
            run.err
        );
    }
}

#[test]
fn gb_certified_works_over_the_rationals() {
    let run = sylv(&["gb", &input("twisted-cubic-q.text"), "--certified"]);
    assert_eq!(run.code, 0, "{}", run.err);
    assert_eq!(run.out, TWISTED_CUBIC_Q);
}

#[test]
fn certify_takes_a_correct_basis_over_the_rationals() {
    let path = scratch("supplied.cert");
    let run = sylv(&[
        "certify",
        &input("twisted-cubic-q.text"),
        "--basis",
        &input("twisted-cubic-basis-q.text"),
        "--certificate",
        &text_of(&path),
    ]);
    assert_eq!(run.code, 0, "{}", run.err);
    assert_eq!(run.out, TWISTED_CUBIC_Q);
    let verified = sylv(&["verify", &text_of(&path)]);
    assert_eq!(verified.code, 0, "{}", verified.err);
}

#[test]
fn certify_rejects_a_wrong_basis_over_the_rationals() {
    let run = sylv(&[
        "certify",
        &input("twisted-cubic-q.text"),
        "--basis",
        &input("twisted-cubic-wrong-basis-q.text"),
    ]);
    assert_eq!(run.code, 1, "{}", run.err);
    assert!(run.out.is_empty(), "{}", run.out);
    assert!(run.err.contains("rejected"), "{}", run.err);
    assert!(run.err.contains("supplied basis"), "{}", run.err);
}

#[test]
fn certify_reports_an_inconclusive_basis_without_calling_it_wrong() {
    let run = sylv(&[
        "certify",
        &input("twisted-cubic-q.text"),
        "--basis",
        &input("twisted-cubic-larger-basis-q.text"),
    ]);
    assert_eq!(run.code, 6, "{}", run.err);
    assert!(run.out.is_empty(), "{}", run.out);
    assert!(run.err.contains("inconclusive"), "{}", run.err);
    assert!(
        run.err.contains("does not show that the basis is wrong"),
        "{}",
        run.err
    );
}

#[test]
fn certify_basis_over_a_prime_field_is_a_usage_error() {
    let run = sylv(&[
        "certify",
        &input("cyclic3.text"),
        "--basis",
        &input("cyclic3-basis.text"),
    ]);
    assert_eq!(run.code, 2, "{}", run.err);
    assert!(run.err.contains("--basis"), "{}", run.err);
}

#[test]
fn verify_refuses_a_truncated_rational_certificate() {
    let path = scratch("truncated-q.cert");
    let run = sylv(&[
        "certify",
        &input("twisted-cubic-q.text"),
        "--certificate",
        &text_of(&path),
    ]);
    assert_eq!(run.code, 0, "{}", run.err);
    let bytes = fs::read(&path).expect("the certificate file");
    fs::write(&path, &bytes[..bytes.len() / 2]).expect("the truncated certificate");

    let verified = sylv(&["verify", &text_of(&path)]);
    assert_eq!(verified.code, 1, "{}", verified.err);
    assert!(verified.out.is_empty());
    assert!(verified.err.contains("rejected"), "{}", verified.err);
}

#[test]
fn a_rational_json_record_carries_a_certificate_verify_accepts() {
    let path = scratch("rational-record.json");
    let run = sylv(&[
        "certify",
        &input("affine-q.text"),
        "--out-format",
        "json",
        "-o",
        &text_of(&path),
    ]);
    assert_eq!(run.code, 0, "{}", run.err);
    let record = fs::read_to_string(&path).expect("the record");
    assert!(record.contains("\"certificate\""));
    assert!(record.contains("\"claimed_provenance\": \"certified\""));

    let verified = sylv(&["verify", &text_of(&path)]);
    assert_eq!(verified.code, 0, "{}", verified.err);
    assert_eq!(verified.out, AFFINE_Q);
    assert!(
        verified.err.contains("The record states"),
        "{}",
        verified.err
    );
}

#[test]
fn normal_form_prints_the_remainder() {
    let run = sylv(&[
        "normal-form",
        "--basis",
        &input("cyclic3-basis.text"),
        "--poly",
        "x^2",
    ]);
    assert_eq!(run.code, 0, "{}", run.err);
    assert_eq!(run.out, "# vars: x, y, z\n# modulus: 32003\ny*z\n");
}

#[test]
fn a_zero_remainder_round_trips_through_syl() {
    let basis = input("quotient.text");
    let written = sylv(&[
        "normal-form",
        "--basis",
        &basis,
        "--poly",
        "x^2",
        "--out-format",
        "syl",
    ]);
    assert_eq!(written.code, 0, "{}", written.err);
    assert_eq!(written.out, "2\n0,0,0\n");

    let read = sylv_stdin(
        &[
            "normal-form",
            "--basis",
            &basis,
            "--poly-file",
            "-",
            "--in-format",
            "syl",
        ],
        &written.out,
    );
    assert_eq!(read.code, 0, "{}", read.err);
    assert_eq!(read.out, "# vars: x, y\n# modulus: 7\n0\n");
}

#[test]
fn normal_form_prints_the_remainder_over_the_rationals() {
    let run = sylv(&[
        "nf",
        "--basis",
        &input("cyclic3-basis-q.text"),
        "--poly",
        "x^2",
    ]);
    assert_eq!(run.code, 0, "{}", run.err);
    assert_eq!(run.out, "# vars: x, y, z\n# coefficients: rationals\ny*z\n");
}

#[test]
fn normal_form_can_print_quotients_and_remainder() {
    let run = sylv(&[
        "normal-form",
        "--basis",
        &input("quotient.text"),
        "--poly",
        "x^3 + y",
        "--quotients",
    ]);
    assert_eq!(run.code, 0, "{}", run.err);
    assert_eq!(run.out, "quotient[0]: x\nquotient[1]: 0\nremainder: y\n");
}

#[test]
fn normal_form_accepts_parenthesized_polynomials() {
    let run = sylv(&[
        "normal-form",
        "--basis",
        &input("quotient.text"),
        "--poly",
        "(x + y)^2",
    ]);
    assert_eq!(run.code, 0, "{}", run.err);
    assert_eq!(run.out, "# vars: x, y\n# modulus: 7\n2*x*y\n");
}

fn division_record(domain: &str, basis: &str) -> String {
    format!(
        r#"{{
        "schema": "sylv-result-v1",
        "order": "grevlex-v1",
        "domain": {domain},
        "variables": ["x"],
        "input": ["x^2", "x^2 - 2*x"],
        "basis": ["{basis}"],
        "claimed_provenance": "unverified"
    }}"#
    )
}

fn query_saved_basis(options: &[&str], record: &str) -> Run {
    let args = [
        options,
        &[
            "--basis",
            "-",
            "--basis-format",
            "json",
            "--poly",
            "x^2 + 1",
        ],
    ]
    .concat();
    sylv_stdin(&args, record)
}

fn query_json(run: Run) -> Value {
    assert_eq!(run.code, 0, "{}", run.err);
    serde_json::from_str(&run.out).expect("a JSON query report")
}

#[test]
fn division_json_uses_the_checked_basis_scope() {
    let report = query_json(sylv(&[
        "normal-form",
        "--basis",
        &input("quotient.text"),
        "--poly",
        "x^3+y",
        "--quotients",
        "--json",
    ]));
    assert_eq!(
        report,
        json!({
            "schema": "sylv-normal-form-v1",
            "order": "grevlex-v1",
            "domain": {"kind": "prime_field", "modulus": 7},
            "variables": ["x", "y"],
            "ideal_scope": "basis",
            "equality_checked": false,
            "polynomial": "x^3 + y",
            "remainder": "y",
            "quotients": ["x", "0"]
        })
    );

    let domain = r#"{"kind":"rationals"}"#;
    let claimed = division_record(domain, "1").replace("unverified", "equals_input");
    let report = query_json(query_saved_basis(&["member", "--json"], &claimed));
    assert_eq!(report["schema"], "sylv-member-v1");
    assert_eq!(report["equality_checked"], false);
    assert_eq!(report["member"], true);

    let checked = division_record(domain, "x");
    let report = query_json(query_saved_basis(
        &["member", "--json", "--check-equality"],
        &checked,
    ));
    assert_eq!(report["equality_checked"], true);
    assert_eq!(report["member"], false);
}

#[test]
fn division_checks_equality_with_saved_generators_in_both_fields() {
    for (domain, header) in [
        (r#"{"kind":"prime_field","modulus":7}"#, "# modulus: 7"),
        (r#"{"kind":"rationals"}"#, "# coefficients: rationals"),
    ] {
        let record = division_record(domain, "x");
        let remainder = format!("# vars: x\n{header}\n1\n");
        for (options, expected) in [
            (&["member", "--check-equality"][..], "false\n"),
            (&["normal-form", "--check-equality"], remainder.as_str()),
            (
                &["normal-form", "--quotients", "--check-equality"],
                "quotient[0]: x\nremainder: 1\n",
            ),
        ] {
            let run = query_saved_basis(options, &record);
            assert_eq!(run.code, 0, "{}", run.err);
            assert_eq!(run.out, expected);
        }
    }
}

#[test]
fn division_rejects_failed_equality_checks_before_printing() {
    for domain in [
        r#"{"kind":"prime_field","modulus":7}"#,
        r#"{"kind":"rationals"}"#,
    ] {
        let unit = division_record(domain, "1");
        let unchecked = query_saved_basis(&["member"], &unit);
        assert_eq!(unchecked.code, 0, "{}", unchecked.err);
        assert_eq!(unchecked.out, "true\n");

        for (basis, message) in [
            ("1", "basis element 0 is outside the input ideal"),
            ("x^2", "generator 1 is outside the candidate ideal"),
            ("2*x", "has a leading coefficient other than 1"),
        ] {
            let record = division_record(domain, basis);
            for options in [
                &["member", "--check-equality"][..],
                &["member", "--check-equality", "--json"],
                &["normal-form", "--check-equality"],
                &["normal-form", "--quotients", "--check-equality"],
            ] {
                let run = query_saved_basis(options, &record);
                assert_eq!(run.code, 2, "{}", run.err);
                assert!(run.out.is_empty(), "{}", run.out);
                assert!(run.err.contains(message), "{}", run.err);
            }
        }
    }
}

#[test]
fn division_equality_check_requires_a_record() {
    let run = sylv(&[
        "member",
        "--basis",
        &input("quotient.text"),
        "--poly",
        "x",
        "--check-equality",
    ]);
    assert_eq!(run.code, 2, "{}", run.err);
    assert!(run.out.is_empty());
    assert!(run.err.contains("original generators"), "{}", run.err);
}

#[test]
fn queries_use_an_accepted_basis_from_each_certificate_schema() {
    for (fixture, backend) in [
        ("quotient.text", "classic"),
        ("quotient.text", "f4"),
        ("quotient-q.text", "f4"),
    ] {
        let certified = sylv(&[
            "certify",
            &input(fixture),
            "--backend",
            backend,
            "--out-format",
            "json",
        ]);
        assert_eq!(certified.code, 0, "{}", certified.err);
        let mut record: Value = serde_json::from_str(&certified.out).unwrap();
        record["claimed_provenance"] = json!("unverified");
        let record = record.to_string();

        let report = query_json(query_saved_basis(
            &[
                "normal-form",
                "--verify-certificate",
                "--quotients",
                "--json",
            ],
            &record,
        ));
        assert_eq!(report["certificate_verified"], true);
        assert_eq!(report["equality_checked"], true);
        assert_eq!(report["remainder"], "1");
        assert_eq!(report["quotients"], json!(["1", "0"]));
        let report = query_json(query_saved_basis(
            &["member", "--verify-certificate", "--json"],
            &record,
        ));
        assert_eq!(report["certificate_verified"], true);
        assert_eq!(report["equality_checked"], true);
        assert_eq!(report["member"], false);

        for (command, key, expected) in [
            ("dim", "krull_dimension", 0),
            ("hilbert", "krull_dimension", 0),
            ("quotient", "vector_space_dimension", 4),
        ] {
            let report = query_json(sylv_stdin(
                &[
                    command,
                    "--from-basis",
                    "--in-format",
                    "json",
                    "--verify-certificate",
                    "--json",
                ],
                &record,
            ));
            assert_eq!(report["certificate_verified"], true);
            assert_eq!(report["equality_checked"], true);
            assert!(report.get("established").is_none());
            assert_eq!(report[key], expected);
        }
    }
}

#[test]
fn certificate_queries_reject_unmatched_or_missing_evidence_before_output() {
    let certified = sylv(&["certify", &input("quotient.text"), "--out-format", "json"]);
    assert_eq!(certified.code, 0, "{}", certified.err);
    let record: Value = serde_json::from_str(&certified.out).unwrap();
    for field in ["input", "basis", "certificate"] {
        let mut tampered = record.clone();
        if field == "certificate" {
            tampered[field].as_array_mut().unwrap().pop();
        } else {
            tampered[field][0] = json!("1");
        }
        let run = query_saved_basis(
            &["member", "--verify-certificate", "--progress"],
            &tampered.to_string(),
        );
        assert_eq!(run.code, 1, "{field}: {}", run.err);
        assert!(run.out.is_empty());
        assert!(run.err.contains("phase: verify"), "{}", run.err);
        assert!(!run.err.contains("phase: compute"), "{}", run.err);
    }
    let record = division_record(r#"{"kind":"prime_field","modulus":7}"#, "x");
    let run = query_saved_basis(&["member", "--verify-certificate"], &record);
    assert_eq!(run.code, 1, "{}", run.err);
    assert!(run.out.is_empty());
    assert!(
        run.err.contains("the record has no certificate"),
        "{}",
        run.err
    );
}

#[test]
fn certificate_queries_require_a_saved_basis_and_exclude_the_exact_check() {
    for args in [
        &["dim", "--verify-certificate"][..],
        &[
            "dim",
            "--from-basis",
            "--verify-certificate",
            "--check-equality",
        ],
        &[
            "member",
            "--basis",
            "missing.json",
            "--poly",
            "x",
            "--verify-certificate",
            "--check-equality",
        ],
    ] {
        let run = sylv(args);
        assert_eq!(run.code, 2, "{args:?}: {}", run.err);
        assert!(run.out.is_empty());
        assert!(
            run.err.contains("--from-basis") || run.err.contains("--check-equality"),
            "{}",
            run.err
        );
    }
    let run = sylv(&[
        "dim",
        &input("quotient.text"),
        "--from-basis",
        "--verify-certificate",
    ]);
    assert_eq!(run.code, 2, "{}", run.err);
    assert!(run.out.is_empty());
    assert!(run.err.contains("requires a JSON record"), "{}", run.err);
}

#[test]
fn certificate_queries_charge_record_matching_to_the_memory_limit() {
    let certified = sylv(&["certify", &input("quotient.text"), "--out-format", "json"]);
    assert_eq!(certified.code, 0, "{}", certified.err);
    let mut record: Value = serde_json::from_str(&certified.out).unwrap();
    record["input"][0] = json!("(x+y)^200 - (x+y)^200 + x^2");
    let record = record.to_string();
    let query = [
        "dim",
        "--from-basis",
        "--in-format",
        "json",
        "--verify-certificate",
        "--progress",
    ];
    let stopped = sylv_stdin(&[&query[..], &["--memory", "32KiB"]].concat(), &record);
    assert_eq!(stopped.code, 3, "{}", stopped.err);
    assert!(stopped.out.is_empty());
    assert!(stopped.err.contains("phase: verify"), "{}", stopped.err);
    assert!(stopped.err.contains("memory limit"), "{}", stopped.err);

    let accepted = sylv_stdin(&[&query[..], &["--memory", "1MiB"]].concat(), &record);
    assert_eq!(accepted.code, 0, "{}", accepted.err);
    assert_eq!(accepted.out, "# certificate_verified: true\ndimension: 0\n");
}

#[test]
fn direct_polynomial_rejects_an_input_format_option() {
    let run = sylv(&[
        "member",
        "--basis",
        &input("quotient.text"),
        "--poly",
        "x",
        "--in-format",
        "text",
    ]);
    assert_eq!(run.code, 2, "{}", run.err);
    assert!(run.err.contains("--poly-file"), "{}", run.err);
}

#[test]
fn invalid_utf8_is_an_input_failure() {
    let path = scratch("invalid-utf8.text");
    fs::write(&path, [0xff]).expect("the invalid source");
    let run = sylv(&["gb", &text_of(&path)]);
    assert_eq!(run.code, 2, "{}", run.err);
    assert!(run.err.contains("UTF-8"), "{}", run.err);
}

#[test]
fn a_source_past_the_memory_cap_is_a_limit() {
    let run = sylv(&["gb", &input("cyclic3.text"), "--memory", "8"]);
    assert_eq!(run.code, 3, "{}", run.err);
    assert!(run.err.contains("memory"), "{}", run.err);
}

#[test]
fn quotient_reports_standard_monomials_and_dimension() {
    let run = sylv(&["quotient", &input("quotient.text")]);
    assert_eq!(run.code, 0, "{}", run.err);
    assert_eq!(run.out, "dimension: 4\nstandard_monomials: 1, y, x, x*y\n");
}

#[test]
fn quotient_json_writes_exact_coefficients_and_preserves_staircase_order() {
    let report = query_json(sylv(&[
        "quotient",
        &input("quotient-q.text"),
        "--from-basis",
        "--dimension",
        "--standard-monomials",
        "--matrix",
        "1/2*x",
        "--characteristic",
        "x",
        "--minimal",
        "x",
        "--json",
    ]));
    assert_eq!(report["schema"], "sylv-quotient-v1");
    assert_eq!(report["vector_space_dimension"], 4);
    assert_eq!(
        report["standard_monomials"],
        json!([[0, 0], [0, 1], [1, 0], [1, 1]])
    );
    assert_eq!(
        report["matrix"],
        json!({
            "element": "1/2*x",
            "rows": [
                ["0", "0", "0", "0"],
                ["0", "0", "0", "0"],
                ["1/2", "0", "0", "0"],
                ["0", "1/2", "0", "0"]
            ]
        })
    );
    assert_eq!(
        report["characteristic_polynomial"],
        json!({
            "element": "x", "coefficients": ["0", "0", "0", "0", "1"]
        })
    );
    assert_eq!(
        report["minimal_polynomial"],
        json!({
            "element": "x", "coefficients": ["0", "0", "1"]
        })
    );
}

#[test]
fn a_late_query_failure_keeps_the_output_file() {
    let path = scratch("query-report-failure.json");
    fs::write(&path, "existing").expect("the existing file");
    let run = sylv(&[
        "quotient",
        &input("quotient.text"),
        "--from-basis",
        "--matrix",
        "x",
        "--minimal",
        "?",
        "--json",
        "-o",
        &text_of(&path),
    ]);
    assert_eq!(run.code, 2, "{}", run.err);
    assert!(run.err.contains("--minimal"), "{}", run.err);
    assert!(run.out.is_empty(), "{}", run.out);
    assert_eq!(fs::read_to_string(path).unwrap(), "existing");
}

#[test]
fn quotient_reports_matrix_and_element_polynomials() {
    let run = sylv(&[
        "quotient",
        &input("quotient.text"),
        "--matrix",
        "x",
        "--characteristic",
        "x",
        "--minimal",
        "x",
    ]);
    assert_eq!(run.code, 0, "{}", run.err);
    assert_eq!(
        run.out,
        "matrix: [[0, 0, 0, 0]; [0, 0, 0, 0]; [1, 0, 0, 0]; [0, 1, 0, 0]]\ncharacteristic_polynomial: t^4\nminimal_polynomial: t^2\n"
    );
}

#[test]
fn quotient_equality_check_qualifies_rational_values() {
    let run = sylv(&[
        "quotient",
        &input("quotient-q.text"),
        "--check-equality",
        "--dimension",
    ]);
    assert_eq!(run.code, 0, "{}", run.err);
    assert!(
        run.out.starts_with("# equality_check: passed\n"),
        "{}",
        run.out
    );
    assert!(
        run.out.contains("# established: contains-input\n"),
        "{}",
        run.out
    );
    assert!(run.out.ends_with("dimension: 4\n"), "{}", run.out);
}

#[test]
fn exact_quotient_equality_sets_the_scope_after_an_unchanged_lift() {
    let run = sylv(&[
        "quotient",
        &input("quotient-q.text"),
        "--stop",
        "unchanged",
        "--check-equality",
        "--dimension",
    ]);
    assert_eq!(run.code, 0, "{}", run.err);
    assert_eq!(
        run.out,
        "# equality_check: passed\n# established: unchanged\ndimension: 4\n"
    );
}

#[test]
fn equality_check_requires_original_generators_for_a_supplied_basis() {
    let run = sylv(&[
        "quotient",
        &input("cyclic3-basis-q.text"),
        "--from-basis",
        "--check-equality",
    ]);
    assert_eq!(run.code, 2, "{}", run.err);
    assert!(run.err.contains("original input"), "{}", run.err);
}

#[test]
fn quotient_rejects_a_positive_dimensional_ideal_as_nonfinite() {
    let run = sylv(&["quotient", &input("positive-dimensional.text")]);
    assert_eq!(run.code, 3, "{}", run.err);
    assert!(run.err.contains("not zero-dimensional"), "{}", run.err);
}

#[test]
fn normal_form_takes_the_ring_from_the_source_that_names_it() {
    let run = sylv(&[
        "normal-form",
        "--basis",
        &input("cyclic3-basis.syl"),
        "--poly-file",
        &input("poly.text"),
    ]);
    assert_eq!(run.code, 0, "{}", run.err);
    assert_eq!(
        run.out, "# vars: x, y, z\n# modulus: 32003\ny*z\n",
        "the syl basis takes the names and the modulus of the text polynomial"
    );
}

#[test]
fn two_sources_must_name_one_ring() {
    let run = sylv(&[
        "normal-form",
        "--basis",
        &input("cyclic3-basis.text"),
        "--poly-file",
        &input("poly-q.text"),
    ]);
    assert_eq!(run.code, 2);
    assert!(run.err.contains("names"), "{}", run.err);
}

#[test]
fn a_named_ring_rules_out_the_ring_options() {
    let run = sylv(&["gb", &input("cyclic3.text"), "--modulus", "7"]);
    assert_eq!(run.code, 2);
    assert!(run.err.contains("do not apply"), "{}", run.err);
}

#[test]
fn a_syl_source_needs_a_named_ring() {
    let run = sylv(&["gb", &input("cyclic3.syl")]);
    assert_eq!(run.code, 2);
    assert!(run.err.contains("--modulus"), "{}", run.err);
}

#[test]
fn only_one_source_reads_standard_input() {
    let run = sylv_stdin(
        &["normal-form", "--basis", "-", "--poly-file", "-"],
        CYCLIC3,
    );
    assert_eq!(run.code, 2);
    assert!(run.err.contains("standard input"), "{}", run.err);
}

#[test]
fn two_stdin_sources_are_rejected_before_decoding() {
    for args in [
        &["certify", "--in-format", "ms", "--basis", "-"][..],
        &[
            "normal-form",
            "--basis",
            "-",
            "--basis-format",
            "ms",
            "--poly-file",
            "-",
        ],
    ] {
        let run = sylv(args);
        assert_eq!(run.code, 2);
        assert!(
            run.err.contains("two sources read standard input"),
            "{}",
            run.err
        );
    }
}

#[test]
fn a_polynomial_file_holds_one_polynomial() {
    let run = sylv(&[
        "normal-form",
        "--basis",
        &input("cyclic3-basis.text"),
        "--poly-file",
        &input("cyclic3.text"),
    ]);
    assert_eq!(run.code, 2);
    assert!(run.err.contains("exactly one"), "{}", run.err);
}

#[test]
fn member_reports_a_member() {
    let run = sylv(&[
        "member",
        "--basis",
        &input("cyclic3-basis.text"),
        "--poly",
        "x*y*z - 1",
    ]);
    assert_eq!(run.code, 0, "{}", run.err);
    assert_eq!(run.out, "true\n");
}

#[test]
fn member_reports_a_polynomial_outside_the_ideal() {
    let run = sylv(&[
        "member",
        "--basis",
        &input("cyclic3-basis.text"),
        "--poly",
        "x",
    ]);
    assert_eq!(run.code, 0, "{}", run.err);
    assert_eq!(run.out, "false\n");
}

#[test]
fn member_reports_a_member_over_the_rationals() {
    let run = sylv(&[
        "member",
        "--basis",
        &input("cyclic3-basis-q.text"),
        "--poly",
        "x*y*z - 1",
    ]);
    assert_eq!(run.code, 0, "{}", run.err);
    assert_eq!(run.out, "true\n");
}

#[test]
fn member_rejects_a_list_that_is_not_a_basis() {
    let run = sylv(&["member", "--basis", &input("cyclic3.text"), "--poly", "x"]);
    assert_eq!(run.code, 2, "a supplied basis that fails a check is input");
}

#[test]
fn hilbert_prints_the_series() {
    let run = sylv(&["hilbert", &input("cyclic3.text")]);
    assert_eq!(run.code, 0, "{}", run.err);
    assert_eq!(
        run.out,
        "\
series: 1, -1, -1, 0, 1, 1, -1
denominator_power: 3
dimension: 0
multiplicity: 6
"
    );
}

#[test]
fn hilbert_reads_the_same_series_over_the_rationals() {
    let run = sylv(&["hilbert", &input("cyclic3-q.text")]);
    assert_eq!(run.code, 0, "{}", run.err);
    assert!(
        run.out.contains("series: 1, -1, -1, 0, 1, 1, -1\n"),
        "{}",
        run.out
    );
}

/// A value the rational driver produced carries what the run
/// established. A basis the command reads is the caller's own, so it
/// carries no such line.
#[test]
fn a_rational_hilbert_value_states_what_the_run_established() {
    let default = sylv(&["hilbert", &input("cyclic3-q.text")]);
    assert_eq!(default.code, 0, "{}", default.err);
    assert!(
        default.out.starts_with("# established: contains-input\n"),
        "{}",
        default.out
    );

    let unchanged = sylv(&["dim", &input("cyclic3-q.text"), "--stop", "unchanged"]);
    assert_eq!(unchanged.code, 0, "{}", unchanged.err);
    assert!(
        unchanged.out.starts_with("# established: unchanged\n"),
        "{}",
        unchanged.out
    );

    let from_basis = sylv(&["dim", &input("cyclic3-basis-q.text"), "--from-basis"]);
    assert_eq!(from_basis.code, 0, "{}", from_basis.err);
    assert_eq!(from_basis.out, "dimension: 0\n");
}

#[test]
fn hilbert_reads_a_basis() {
    let run = sylv(&["hilbert", &input("cyclic3-basis.text"), "--from-basis"]);
    assert_eq!(run.code, 0, "{}", run.err);
    assert!(run.out.contains("dimension: 0"), "{}", run.out);
}

#[test]
fn hilbert_from_a_basis_runs_no_computation() {
    let run = sylv(&[
        "hilbert",
        &input("cyclic3-basis.text"),
        "--from-basis",
        "--backend",
        "classic",
    ]);
    assert_eq!(run.code, 2);
    assert!(run.err.contains("--backend"), "{}", run.err);
}

#[test]
fn hilbert_charges_the_dense_numerator_of_a_high_degree_basis() {
    let path = input("deep-chain.text");
    let run = sylv(&["hilbert", &path, "--from-basis", "--memory", "67108864"]);
    assert_eq!(run.code, 0, "{}", run.err);
    assert!(run.out.starts_with("series: 1, -1, 0, "));
    assert!(
        run.out
            .ends_with(", -1, 1\ndenominator_power: 3\ndimension: 1\nmultiplicity: 65536\n")
    );
    let run = sylv(&["hilbert", &path, "--from-basis", "--memory", "1MiB"]);
    assert_eq!(run.code, 3, "{}", run.err);
    assert!(run.err.contains("memory limit"), "{}", run.err);
}

#[test]
fn inspections_check_saved_input_in_both_domains() {
    for domain in [
        r#"{"kind":"prime_field","modulus":7}"#,
        r#"{"kind":"rationals"}"#,
    ] {
        for command in ["dim", "hilbert", "quotient"] {
            let args = [
                command,
                "--from-basis",
                "--in-format",
                "json",
                "--check-equality",
                "--json",
            ];
            let report = query_json(sylv_stdin(&args, &division_record(domain, "x")));
            assert_eq!(report["equality_checked"], true);
            assert!(report.get("established").is_none());
            if command == "quotient" {
                assert_eq!(report["vector_space_dimension"], 1);
            } else {
                assert_eq!(report["krull_dimension"], 0);
            }
            let run = sylv_stdin(&args, &division_record(domain, "1"));
            assert_eq!(run.code, 2, "{}", run.err);
            assert!(run.out.is_empty());
            assert!(run.err.contains("outside the input ideal"), "{}", run.err);
        }
    }
}

#[test]
fn dim_prints_the_dimension() {
    let run = sylv(&["dim", &input("cyclic3.text")]);
    assert_eq!(run.code, 0, "{}", run.err);
    assert_eq!(run.out, "dimension: 0\n");
}

#[test]
fn dim_of_the_unit_ideal_is_none() {
    let run = sylv(&["dim", &input("unit.text")]);
    assert_eq!(run.code, 0, "{}", run.err);
    assert_eq!(run.out, "dimension: none\n");
}

#[test]
fn hilbert_and_dim_json_encode_the_unit_ideal_and_rational_lift() {
    let series = query_json(sylv(&["hilbert", &input("unit.text"), "--json"]));
    assert_eq!(series["schema"], "sylv-hilbert-v1");
    assert_eq!(series["numerator"], json!([]));
    assert_eq!(series["denominator_power"], 2);
    assert_eq!(series.get("krull_dimension"), Some(&Value::Null));
    assert_eq!(series.get("multiplicity"), Some(&Value::Null));

    let dim = query_json(sylv(&[
        "dim",
        &input("cyclic3-q.text"),
        "--stop",
        "unchanged",
        "--json",
    ]));
    assert_eq!(dim["schema"], "sylv-dim-v1");
    assert_eq!(dim["krull_dimension"], 0);
    assert_eq!(dim["established"], "unchanged");
    assert_eq!(dim["equality_checked"], false);
}

#[test]
fn hilbert_of_the_unit_ideal_states_the_zero_numerator() {
    let run = sylv(&["hilbert", &input("unit.text")]);
    assert_eq!(run.code, 0, "{}", run.err);
    assert_eq!(
        run.out,
        "series: 0\ndenominator_power: 2\ndimension: none\nmultiplicity: none\n"
    );
}

#[test]
fn a_polynomial_that_does_not_parse_is_input() {
    let run = sylv(&["gb", &input("broken.text")]);
    assert_eq!(run.code, 2);
    assert!(run.err.contains("unexpected character"), "{}", run.err);
}

#[test]
fn an_unknown_extension_is_a_usage_error() {
    let path = scratch("system.unknown");
    fs::write(&path, CYCLIC3).expect("the input file");
    let run = sylv(&["gb", &text_of(&path)]);
    assert_eq!(run.code, 2);
    assert!(run.err.contains("format"), "{}", run.err);
}

#[test]
fn a_deadline_that_is_out_stops_the_command() {
    let run = sylv(&[
        "gb",
        &input("cyclic4.syl"),
        "--modulus",
        "32003",
        "--timeout",
        "0",
    ]);
    assert_eq!(run.code, 3);
    assert!(run.err.contains("deadline"), "{}", run.err);
}

#[test]
fn a_memory_limit_that_is_out_stops_the_command() {
    let run = sylv(&[
        "gb",
        &input("cyclic4.syl"),
        "--modulus",
        "32003",
        "--memory",
        "1",
    ]);
    assert_eq!(run.code, 3);
}

/// A timeout no duration holds is a usage error, not a panic inside the
/// conversion.
#[test]
fn a_timeout_past_what_a_duration_holds_is_a_usage_error() {
    let run = sylv(&["gb", &input("cyclic3.text"), "--timeout", "1e300"]);
    assert_eq!(run.code, 2, "{}", run.err);
    assert!(run.err.contains("--timeout"), "{}", run.err);
}

/// A `syl` header naming more variables than a ring holds is a usage
/// error. The count is checked before the reader reserves for it.
#[test]
fn a_syl_variable_count_past_the_ring_is_a_usage_error() {
    let path = scratch("wide.syl");
    fs::write(
        &path,
        "18446744073709551615
1,0
",
    )
    .expect("the input file");
    let run = sylv(&["gb", &text_of(&path), "--modulus", "32003"]);
    assert_eq!(run.code, 2, "{}", run.err);
    assert!(run.err.contains("largest supported count"), "{}", run.err);
}

#[test]
fn a_rational_option_on_a_prime_field_is_a_usage_error() {
    let run = sylv(&["gb", &input("cyclic3.text"), "--stop", "contains-input"]);
    assert_eq!(run.code, 2);
    assert!(run.err.contains("--stop"), "{}", run.err);
}

#[test]
fn the_rational_stopping_rule_runs() {
    let run = sylv(&[
        "gb",
        &input("cyclic3-q.text"),
        "--stop",
        "contains-input",
        "--extra-primes",
        "1",
        "--report",
    ]);
    assert_eq!(run.code, 0, "{}", run.err);
    assert_eq!(run.out, CYCLIC3_Q);
    assert!(
        run.err.contains("established: contains-input"),
        "{}",
        run.err
    );
}

#[test]
fn invalid_modes_are_rejected_before_opening_input() {
    let missing = input("absent.text");
    for (args, diagnostic) in [
        (
            &[
                "normal-form",
                "--basis",
                &missing,
                "--poly",
                "x",
                "--out-format",
                "json",
            ][..],
            "JSON output is available",
        ),
        (
            &[
                "normal-form",
                "--basis",
                &missing,
                "--poly",
                "x",
                "--quotients",
                "--out-format",
                "ms",
            ],
            "--quotients uses the labeled text output",
        ),
        (
            &["quotient", &missing, "--out-format", "json"],
            "labeled text output",
        ),
        (
            &["quotient", &missing, "--from-basis", "--threads", "2"],
            "--threads describes a computation",
        ),
        (
            &["hilbert", &missing, "--from-basis", "--backend", "classic"],
            "--backend describes a computation",
        ),
        (
            &["gb", &missing, "--certified", "--check-equality"],
            "--check-equality does not apply",
        ),
    ] {
        let run = sylv(args);
        assert_eq!(run.code, 2, "{args:?}: {}", run.err);
        assert!(run.out.is_empty());
        assert!(run.err.contains(diagnostic), "{args:?}: {}", run.err);
    }
}

#[test]
fn progress_stops_at_the_phase_that_failed() {
    let hilbert = sylv(&["hilbert", &input("broken.text"), "--progress"]);
    assert_eq!(hilbert.code, 2);
    assert!(hilbert.err.contains("phase: parse"));
    assert!(!hilbert.err.contains("phase: compute"));

    let division = sylv(&[
        "normal-form",
        "--basis",
        &input("cyclic3-basis.text"),
        "--poly",
        "missing",
        "--progress",
    ]);
    assert_eq!(division.code, 2);
    assert!(division.err.contains("--poly:"));
    assert!(!division.err.contains("phase: compute"));

    let quotient = sylv(&[
        "quotient",
        &input("quotient.text"),
        "--matrix",
        "x",
        "--minimal",
        "missing",
        "--progress",
    ]);
    assert_eq!(quotient.code, 2);
    assert!(quotient.out.is_empty());
    assert!(quotient.err.contains("--minimal:"));
    for run in [&hilbert, &division, &quotient] {
        assert!(!run.err.contains("phase: output"), "{}", run.err);
    }
}

#[test]
fn a_file_that_cannot_be_read_is_an_input_failure() {
    let run = sylv(&["gb", &input("absent.text")]);
    assert_eq!(run.code, 5);
    assert!(run.err.contains("cannot read"), "{}", run.err);
}

#[test]
fn a_file_that_cannot_be_written_is_an_output_failure() {
    let run = sylv(&[
        "gb",
        &input("cyclic3.text"),
        "-o",
        "/nonexistent-directory/basis.text",
    ]);
    assert_eq!(run.code, 5);
    assert!(run.err.contains("cannot write"), "{}", run.err);
}

#[test]
fn help_names_every_subcommand() {
    let run = sylv(&["--help"]);
    assert_eq!(run.code, 0, "{}", run.err);
    for name in [
        "gb",
        "certify",
        "normal-form",
        "member",
        "hilbert",
        "dim",
        "quotient",
        "lean",
        "verify",
    ] {
        assert!(run.out.contains(name), "--help names {name}: {}", run.out);
    }
}

#[test]
fn a_division_command_names_its_polynomial() {
    let run = sylv(&["member", "--basis", &input("cyclic3-basis.text")]);
    assert_eq!(run.code, 2);
    assert!(run.err.contains("--poly"), "{}", run.err);
}

#[test]
fn lean_exports_a_saved_result_and_preserves_the_record() {
    let record = sylv_stdin(
        &[
            "gb",
            "--in-format",
            "ms",
            "--out-format",
            "json",
            "--threads",
            "1",
        ],
        "x,y\n7\nx^2+y^2+1,x*y+1\n",
    );
    assert_eq!(record.code, 0, "{}", record.err);
    let path = scratch("circle.json");
    fs::write(&path, &record.out).unwrap();
    let input = text_of(&path);
    let ideal = sylv(&["lean", &input]);
    assert_eq!(ideal.code, 0, "{}", ideal.err);
    assert!(ideal.out.contains("theorem span_eq"));
    let receipt = sylv(&["lean", &input, "--claim", "points", "--namespace", "Circle"]);
    assert_eq!(receipt.code, 0, "{}", receipt.err);
    assert!(receipt.out.contains("namespace «Circle»"));
    assert!(receipt.out.contains("(2, 3)"));
    assert!(receipt.out.contains("theorem solutions_iff"));
    let pipe = sylv_stdin(
        &["lean", "--claim", "points", "--namespace", "Circle"],
        &record.out,
    );
    assert_eq!(receipt.out, pipe.out);
    assert_eq!(sylv(&["lean", &input, "-o", &input]).code, 2);
    assert_eq!(fs::read_to_string(path).unwrap(), record.out);

    let limited = sylv(&["lean", &input, "--claim", "points", "--max-points", "48"]);
    assert_eq!(limited.code, 3);
    assert!(limited.out.is_empty());
    assert!(limited.err.contains("--max-points"));
}

#[test]
fn lean_checks_the_saved_input_before_replacing_an_output() {
    let record = r#"{"schema":"sylv-result-v1","order":"grevlex-v1","domain":{"kind":"prime_field","modulus":5},"variables":["x"],"input":["x"],"basis":["1"],"claimed_provenance":"unverified"}"#;
    let path = scratch("retained.lean");
    fs::write(&path, "previous proof").unwrap();
    let rejected = sylv_stdin(
        &["lean", "--claim", "points", "-o", &text_of(&path)],
        record,
    );
    assert_eq!(rejected.code, 1, "{}", rejected.err);
    assert!(rejected.err.contains("[0]"));
    assert_eq!(fs::read_to_string(path).unwrap(), "previous proof");
}

#[test]
fn lean_reduces_an_expression_against_a_saved_basis() {
    let record = division_record(r#"{"kind":"rationals"}"#, "x");
    let proof = sylv_stdin(&["lean", "--reduce", "x^3-1"], &record);
    assert_eq!(proof.code, 0, "{}", proof.err);
    assert!(proof.out.contains("theorem reduce_eq"));
    assert!(proof.out.contains("(x1 ^ 3 - 1 : R) = (-1 : R)"));

    let invalid = sylv_stdin(&["lean", "--reduce", "y"], &record);
    assert_eq!(invalid.code, 2, "{}", invalid.err);
    assert!(invalid.err.contains("--reduce"), "{}", invalid.err);
    assert!(invalid.out.is_empty());
    let conflict = sylv(&["lean", "--claim", "points", "--reduce", "x", "missing.json"]);
    assert_eq!(conflict.code, 2);
    assert!(conflict.err.contains("requires the 'ideal' claim"));
}

#[test]
fn lean_reduces_multiple_expressions_in_order() {
    let record = division_record(r#"{"kind":"rationals"}"#, "x");
    let proof = sylv_stdin(&["lean", "--reduce", "x^3-1", "--reduce=x^2+2"], &record);
    assert_eq!(proof.code, 0, "{}", proof.err);
    let (_, reductions) = proof.out.split_once("\ntheorem reduce_eq_1 ").unwrap();
    let (first, second) = reductions.split_once("\ntheorem reduce_eq_2 ").unwrap();
    assert!(first.contains("(x1 ^ 3 - 1 : R) = (-1 : R)"));
    assert!(second.contains("(x1 ^ 2 + 2 : R) = (2 : R)"));
}

#[test]
fn lean_preserves_the_output_when_a_later_reduction_fails() {
    let record = division_record(r#"{"kind":"rationals"}"#, "x");
    let path = scratch("retained-batch.lean");
    fs::write(&path, b"previous proof").unwrap();
    let rejected = sylv_stdin(
        &[
            "lean",
            "--reduce=x",
            "--reduce=missing",
            "-o",
            &text_of(&path),
        ],
        &record,
    );
    assert_eq!(rejected.code, 2, "{}", rejected.err);
    assert!(rejected.err.contains("--reduce"), "{}", rejected.err);
    assert!(rejected.err.contains("missing"), "{}", rejected.err);
    assert!(rejected.out.is_empty());
    assert_eq!(fs::read(path).unwrap(), b"previous proof");
}

#[test]
fn a_missing_expression_cannot_consume_the_next_option() {
    for (command, flag, option) in [
        ("member", "--poly", "--json"),
        ("lean", "--reduce", "--progress"),
        ("quotient", "--matrix", "--minimal"),
        ("quotient", "--characteristic", "--json"),
        ("quotient", "--minimal", "--from-basis"),
    ] {
        let run = sylv(&[command, flag, option]);
        assert_eq!(run.code, 2, "{command} {flag}: {}", run.err);
        assert!(run.err.contains(flag), "{}", run.err);
    }
    let unused = sylv(&["lean", "missing.json", "--max-points", "25"]);
    assert_eq!(unused.code, 2);
    assert!(unused.err.contains("--max-points"), "{}", unused.err);
}

#[test]
fn attached_expressions_accept_a_leading_minus_sign() {
    let basis = input("quotient.text");
    let run = sylv(&["normal-form", "--basis", &basis, "--poly=-x"]);
    assert_eq!(run.code, 0, "{}", run.err);
    assert!(run.out.contains("6*x"), "{}", run.out);
    let run = sylv(&[
        "quotient",
        &basis,
        "--from-basis",
        "--matrix=-x",
        "--minimal=-x",
        "--characteristic=-x",
    ]);
    assert_eq!(run.code, 0, "{}", run.err);
    assert!(run.out.contains("minimal_polynomial: t^2"), "{}", run.out);
    let record = sylv(&["gb", &basis, "--out-format", "json"]);
    let run = sylv_stdin(&["lean", "--reduce=-x"], &record.out);
    assert_eq!(run.code, 0, "{}", run.err);
    assert!(run.out.contains("theorem"), "{}", run.out);
}

#[test]
fn verification_json_reports_only_completed_checks() {
    for (backend, contract) in [("classic", "sylv-gb-cert-v1"), ("f4", "sylv-gb-cert-v2")] {
        let file = text_of(&scratch(&format!("report-{backend}.cert")));
        let input = "# vars: u\n# modulus: 7\n2*u\n0\nu\n";
        let output = sylv_stdin(
            &[
                "gb",
                "--backend",
                backend,
                "--certificate",
                &file,
                "--out-format",
                "json",
            ],
            input,
        );
        assert_eq!(output.code, 0, "{}", output.err);
        let raw = query_json(sylv(&["verify", &file, "--json"]));
        assert_eq!(
            raw,
            json!({
                "schema":"sylv-verify-v1","order":"grevlex-v1","domain":{"kind":"prime_field","modulus":7},
                "accepted":true,"certificate_schema":contract,"variables":["x1"],"variable_names_from":"synthetic",
                "record_checked":false,"against_checked":false,"input_count":3,"basis_count":1
            })
        );
        let matched = query_json(sylv_stdin(
            &["verify", &file, "--against", "-", "--json"],
            input,
        ));
        assert_eq!(matched["variables"], json!(["u"]));
        assert_eq!(matched["variable_names_from"], "against");
        assert_eq!(matched["against_checked"], true);
        let record = query_json(sylv_stdin(&["verify", "-", "--json"], &output.out));
        assert_eq!(record["record_checked"], true);
        assert_eq!(record["certificate_schema"], contract);
        assert_eq!(record["variable_names_from"], "record");
        let bad = sylv_stdin(
            &["verify", &file, "--against", "-", "--json"],
            &input.replace("2*u", "u"),
        );
        assert_eq!(bad.code, 1, "{}", bad.err);
        assert!(bad.out.is_empty());
    }
}

#[test]
fn rational_verification_json_carries_the_kind_and_prime() {
    let source = "# vars: x\n# coefficients: rationals\nx - 1/2\n";
    let output = sylv_stdin(&["certify", "--out-format", "json"], source);
    assert_eq!(output.code, 0, "{}", output.err);
    let report = query_json(sylv_stdin(&["verify", "-", "--json"], &output.out));
    assert_eq!(report["certificate_schema"], "sylv-gb-cert-v3");
    assert_eq!(report["input_kind"], "affine");
    assert!(report["auxiliary_prime"].as_u64().is_some());
}

const POINTS: &str = r#"{
  "schema":"sylv-result-v1",
  "order":"grevlex-v1",
  "domain":{"kind":"prime_field","modulus":3},
  "variables":["x"],
  "input":["x"],
  "basis":["x"],
  "claimed_provenance":"unverified"
}"#;

#[test]
fn points_json_reports_the_common_set() {
    let run = sylv_stdin(&["points", "--json"], POINTS);
    assert_eq!(run.code, 0, "{}", run.err);
    let report: Value = serde_json::from_str(&run.out).expect("valid JSON report");
    assert_eq!(report["schema"], "sylv-points-v1");
    assert_eq!(report["claim_scope"], "prime_field_points");
    assert_eq!(report["equality_checked"], false);
    assert_eq!(report["grid_size"], 3);
    assert_eq!(report["point_count"], 1);
    assert_eq!(report["points"], serde_json::json!([[0]]));
}

#[test]
fn points_text_names_the_ring_and_count() {
    let run = sylv_stdin(&["points"], POINTS);
    assert_eq!(run.code, 0, "{}", run.err);
    assert!(run.out.contains("order: grevlex-v1"));
    assert!(run.out.contains("domain: the prime field of 3"));
    assert!(run.out.contains("point_count: 1"));
    assert!(run.out.contains("ideal_equality: unchecked"));
    assert!(run.out.contains("(0)"));
}

#[test]
fn points_reject_a_grid_over_the_limit() {
    let run = sylv_stdin(&["points", "--max-points", "2"], POINTS);
    assert_eq!(run.code, 3);
    assert!(run.err.contains("--max-points"), "{}", run.err);
}

#[test]
fn points_reject_different_solution_sets() {
    let record = POINTS.replace("\"basis\":[\"x\"]", "\"basis\":[\"x+1\"]");
    let run = sylv_stdin(&["points"], &record);
    assert_eq!(run.code, 1);
    assert!(
        run.err.contains("different solutions at [0]"),
        "{}",
        run.err
    );
}

#[test]
fn points_reject_rational_records() {
    let record = POINTS.replace(
        "\"domain\":{\"kind\":\"prime_field\",\"modulus\":3}",
        "\"domain\":{\"kind\":\"rationals\"}",
    );
    let run = sylv_stdin(&["points"], &record);
    assert_eq!(run.code, 2);
    assert!(run.err.contains("prime field"), "{}", run.err);
}

#[test]
fn points_reject_an_output_that_aliases_the_record() {
    let path = scratch("points-collision.json");
    fs::write(&path, POINTS).expect("the record");
    let before = fs::read(&path).expect("the record bytes");
    let path_text = text_of(&path);
    let run = sylv(&["points", &path_text, "--json", "-o", &path_text]);
    assert_eq!(run.code, 2, "{}", run.err);
    assert!(run.err.contains("different paths"), "{}", run.err);
    assert_eq!(fs::read(path).expect("the record bytes"), before);
}

#[cfg(target_os = "linux")]
#[test]
fn failed_stdout_preserves_the_previous_certificate() {
    let certificate = scratch("before-stdout-failure.cert");
    fs::write(&certificate, b"old").unwrap();
    let full = fs::OpenOptions::new()
        .write(true)
        .open("/dev/full")
        .unwrap();
    let run = Command::new(env!("CARGO_BIN_EXE_sylv"))
        .args([
            "certify",
            &input("cyclic3.text"),
            "--certificate",
            &text_of(&certificate),
        ])
        .stdout(full)
        .output()
        .unwrap();
    assert!(!run.status.success());
    assert!(String::from_utf8_lossy(&run.stderr).contains("standard output"));
    assert_eq!(fs::read(certificate).unwrap(), b"old");
}

#[test]
fn certificate_query_caps_apply_to_the_attachment() {
    let result = sylv(&["certify", &input("quotient.text"), "--out-format", "json"]);
    assert_eq!(result.code, 0, "{}", result.err);
    for flag in ["--max-bytes", "--max-work-units"] {
        let denied = query_saved_basis(&["member", flag, "1"], &result.out);
        assert_eq!(denied.code, 2, "{}", denied.err);
        assert!(denied.err.contains("--verify-certificate"));
        let limited =
            query_saved_basis(&["member", "--verify-certificate", flag, "1"], &result.out);
        assert_eq!(limited.code, 3, "{}", limited.err);
        assert!(limited.out.is_empty());
        let accepted = sylv_stdin(
            &[
                "dim",
                "--in-format",
                "json",
                "--from-basis",
                "--verify-certificate",
                flag,
                "1048576",
            ],
            &result.out,
        );
        assert_eq!(accepted.code, 0, "{}", accepted.err);
    }
}
