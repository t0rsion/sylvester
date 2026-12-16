//! The module import isolation scan.
//!
//! Both verifier trees are code-isolated from the engines. The scan reads
//! every file under `src/verify` and fails on an import the isolation
//! rule forbids. The certificate specifications state the rule.
//!
//! The scan holds two more rules, both from `docs/rational-design.md`. The
//! verifier gains no dependency (section 10): `crate::ring::rational` and
//! `crate::compute::modular` read rational coefficients through
//! `num-bigint` and `num-rational`, and no file under `src/verify` names
//! either crate. The verifiers keep their own division (section 5): none
//! of them calls `crate::normal_form`. Nothing in them reads a leading
//! monomial ideal through `crate::hilbert` either.
//!
//! The v3 verifier under `src/verify/v3` has a stricter rule. It reaches
//! the prime-field verifier through `crate::verify::verify_with_limits` and
//! shares only the public types of section 1 of `docs/certificate-v3.md`.
//! It names no v1 or v2 internals.

use std::path::{Path, PathBuf};

const FORBIDDEN: [&str; 22] = [
    "crate::ring",
    "crate::poly",
    "crate::compute",
    "crate::cert",
    "crate::ideal",
    "crate::normal_form",
    "crate::hilbert",
    "crate::arithmetic",
    "crate::quotient",
    "crate::result",
    "crate::rational_check",
    "crate::equality",
    "crate::rational_certify",
    "crate::prime_leg",
    "crate::compute::modular",
    "crate::compute::f4::schedule",
    "use super::super",
    "serde",
    "num_bigint",
    "num_rational",
    "num_integer",
    "num_traits",
];

/// The engine types the crate root re-exports. A v3 file reaches none of
/// them, so a root path such as `crate::Polynomial` is forbidden.
const ENGINE_ROOT_TYPES: [&str; 31] = [
    "crate::Polynomial",
    "crate::PolynomialRing",
    "crate::Ideal",
    "crate::GroebnerBasis",
    "crate::Felt",
    "crate::PrimeField",
    "crate::Rationals",
    "crate::Domain",
    "crate::Backend",
    "crate::Budget",
    "crate::ComputeOptions",
    "crate::ComputeError",
    "crate::RationalOptions",
    "crate::CancellationToken",
    "crate::CertifiedGroebnerBasis",
    "crate::CertifiedRationalBasis",
    "crate::HilbertSeries",
    "crate::FiniteQuotient",
    "crate::Parametrization",
    "crate::ResultEnvelope",
    "crate::PrimePoints",
    "crate::PointError",
    "crate::EqualityCheck",
    "crate::EqualityCheckError",
    "crate::EqualityMetrics",
    "crate::LeanClaim",
    "crate::LeanOptions",
    "crate::LeanError",
    "crate::DivisionResult",
    "crate::BasisError",
    "crate::NormalFormError",
];

const V3_FORBIDDEN: [&str; 21] = [
    "crate::{",
    "super::super::super",
    "use crate as",
    "algebra::",
    "json::",
    "checks::",
    "v2::",
    "limits::",
    "error::",
    "crate::verify::v2",
    "crate::verify::json",
    "crate::verify::checks",
    "crate::verify::algebra",
    "crate::verify::limits",
    "crate::verify::error",
    "super::v2",
    "super::json",
    "super::checks",
    "super::algebra",
    "super::limits",
    "super::error",
];

/// Every file under a directory, recursively.
fn files_under(root: &Path) -> Vec<PathBuf> {
    let mut files = Vec::new();
    let mut stack = vec![root.to_path_buf()];
    while let Some(path) = stack.pop() {
        for entry in std::fs::read_dir(&path).expect("the verifier directory is readable") {
            let entry = entry.expect("the directory entry is readable").path();
            if entry.is_dir() {
                stack.push(entry);
            } else {
                files.push(entry);
            }
        }
    }
    files
}

fn assert_free_of(file: &Path, text: &str, needles: &[&str]) {
    for needle in needles {
        assert!(!text.contains(needle), "{} holds {needle}", file.display());
    }
}

#[test]
fn the_verifier_shares_no_code_with_the_engines() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("src/verify");
    let files = files_under(&root);
    let in_dir = |dir: &str| {
        let dir = root.join(dir);
        files.iter().filter(|f| f.parent() == Some(&dir)).count()
    };
    for file in &files {
        let text = std::fs::read_to_string(file).expect("the file is readable");
        assert_free_of(file, &text, &FORBIDDEN);
        if file.parent() == Some(root.join("v3").as_path()) {
            assert_free_of(file, &text, &V3_FORBIDDEN);
            assert_free_of(file, &text, &ENGINE_ROOT_TYPES);
        }
    }
    assert!(
        files.len() >= 5,
        "expected the verifier module tree, found {} files",
        files.len()
    );
    assert!(
        in_dir("v2") >= 5,
        "expected the v2 verifier files in the scan, found {}",
        in_dir("v2")
    );
    assert!(
        in_dir("v3") >= 6,
        "expected the v3 verifier files in the scan, found {}",
        in_dir("v3")
    );
}
