use std::fs;
use std::process::Command;

#[test]
fn text_quotient_reports_charge_rendered_monomials() {
    let directory =
        std::env::temp_dir().join(format!("sylv-quotient-output-{}", std::process::id()));
    fs::create_dir_all(&directory).unwrap();
    let input = directory.join("basis.text");
    let destination = directory.join("report.text");
    let name = "x".repeat(8192);
    fs::write(
        &input,
        format!("# vars: {name}\n# modulus: 5\n{name}^1000\n"),
    )
    .unwrap();
    fs::write(&destination, "previous report\n").unwrap();

    let command = || {
        let mut command = Command::new(env!("CARGO_BIN_EXE_sylv"));
        command.arg("quotient").arg(&input).args([
            "--from-basis",
            "--standard-monomials",
            "--memory",
            "512KiB",
        ]);
        command
    };
    let json = command().arg("--json").output().unwrap();
    let text = command().arg("-o").arg(&destination).output().unwrap();
    let retained = fs::read(&destination).unwrap();
    fs::remove_dir_all(&directory).unwrap();

    assert!(
        json.status.success(),
        "{}",
        String::from_utf8_lossy(&json.stderr)
    );
    let json: serde_json::Value = serde_json::from_slice(&json.stdout).unwrap();
    assert_eq!(json["standard_monomials"].as_array().unwrap().len(), 1000);
    let message = String::from_utf8_lossy(&text.stderr);
    assert_eq!(text.status.code(), Some(3), "{message}");
    assert!(
        message.contains("the query report passed its memory limit"),
        "{message}"
    );
    assert!(text.stdout.is_empty());
    assert_eq!(retained, b"previous report\n");
}
