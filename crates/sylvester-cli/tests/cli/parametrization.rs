use super::{Run, Value, json, sylv_stdin};

const RATIONAL: &str = "# vars: x, t\n# coefficients: rationals\nt^2 - 2\nx - 1/2*t\n";
const NONSPANNING: &str = "# vars: x, y\n# modulus: 7\nx^2\ny^2\n";

fn quotient(args: &[&str], basis: &str) -> Run {
    sylv_stdin(&[&["quotient", "--from-basis"][..], args].concat(), basis)
}

fn report(args: &[&str], basis: &str) -> Value {
    let run = quotient(args, basis);
    assert_eq!(run.code, 0, "{}", run.err);
    serde_json::from_str(&run.out).unwrap()
}

#[test]
fn parametrization_lists_exact_coefficients_in_variable_order() {
    let report = report(
        &[
            "--json",
            "--parametrize=-t",
            "--dimension",
            "--minimal",
            "t",
        ],
        RATIONAL,
    );
    assert_eq!(report["variables"], json!(["x", "t"]));
    assert_eq!(report["vector_space_dimension"], 2);
    assert_eq!(
        report["minimal_polynomial"],
        json!({"element": "t", "coefficients": ["-2", "0", "1"]})
    );
    assert_eq!(
        report["parametrization"],
        json!({
            "parameter": "-t",
            "spans": true,
            "minimal_polynomial": ["-2", "0", "1"],
            "variable_polynomials": [["0", "-1/2"], ["0", "-1"]]
        })
    );
}

#[test]
fn text_parametrization_names_the_univariate_indeterminate() {
    let run = quotient(&["--parametrize=-t"], RATIONAL);
    assert_eq!(run.code, 0, "{}", run.err);
    assert_eq!(
        run.out,
        "parameter: -t\nspans: true\nparameter_minimal_polynomial(t): t^2 - 2\nvariable[x](t): -1/2*t\nvariable[t](t): -t\n"
    );
}

#[test]
fn a_nonspanning_parameter_returns_a_verdict_without_polynomials() {
    let report = report(&["--json", "--parametrize", "x"], NONSPANNING);
    assert_eq!(
        report["parametrization"],
        json!({ "parameter": "x", "spans": false })
    );
    assert!(report.get("vector_space_dimension").is_none());
    assert!(report.get("standard_monomials").is_none());
    let run = quotient(&["--parametrize", "x"], NONSPANNING);
    assert_eq!(run.code, 0, "{}", run.err);
    assert_eq!(run.out, "parameter: x\nspans: false\n");
}

#[test]
fn unit_and_zero_variable_quotients_have_parametrizations() {
    let unit = report(
        &["--json", "--parametrize", "0"],
        "# vars: x\n# modulus: 7\n1\n",
    );
    assert_eq!(
        unit["parametrization"],
        json!({"parameter": "0", "spans": true, "minimal_polynomial": ["1"], "variable_polynomials": [["0"]]})
    );
    let scalar = report(&["--json", "--parametrize", "0"], "# vars:\n# modulus: 7\n");
    assert_eq!(
        scalar["parametrization"],
        json!({"parameter": "0", "spans": true, "minimal_polynomial": ["0", "1"], "variable_polynomials": []})
    );
}

#[test]
fn a_bad_parameter_writes_no_report() {
    let run = quotient(&["--dimension", "--json", "--parametrize", "z"], RATIONAL);
    assert_eq!(run.code, 2);
    assert!(run.out.is_empty());
    assert!(run.err.contains("--parametrize"));
}

#[test]
fn rendered_parametrization_respects_the_memory_limit() {
    let names = (0..32)
        .map(|index| format!("x{index}{}", "x".repeat(2048)))
        .collect::<Vec<_>>()
        .join(",");
    let basis = format!("# vars: {names}\n# modulus: 7\n1\n");
    let run = quotient(&["--parametrize", "0", "--memory", "176KiB"], &basis);
    assert_eq!(run.code, 3);
    assert!(run.out.is_empty());
    assert!(run.err.contains("the query report passed its memory limit"));
}
