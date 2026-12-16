//! On-demand Lean source from saved results.

use sylvester::{
    Budget, CancellationToken, EnvelopeError, EqualityCheckError, LeanClaim, LeanError,
    LeanOptions, PointError, PrimePoints, ResultEnvelope,
};

fn record(domain: serde_json::Value, input: &[&str], basis: &[&str]) -> ResultEnvelope {
    let json = serde_json::json!({
        "schema": "sylv-result-v1", "order": "grevlex-v1", "domain": domain,
        "variables": ["end"], "input": input, "basis": basis, "claimed_provenance": "unverified",
    });
    ResultEnvelope::from_json(&serde_json::to_vec(&json).unwrap(), Budget::new()).unwrap()
}

fn prime(p: u64, input: &[&str], basis: &[&str]) -> ResultEnvelope {
    record(
        serde_json::json!({"kind": "prime_field", "modulus": p}),
        input,
        basis,
    )
}

fn points() -> LeanOptions<'static> {
    LeanOptions {
        claim: LeanClaim::Points {
            max_points: PrimePoints::DEFAULT_MAX_POINTS,
        },
        ..LeanOptions::default()
    }
}

fn reductions<'a>(expressions: &'a [&'a str]) -> LeanOptions<'a> {
    LeanOptions {
        claim: LeanClaim::Reductions(expressions),
        ..LeanOptions::default()
    }
}

#[test]
fn equal_points_can_generate_different_ideals() {
    let result = prime(5, &["end^2"], &["end"]);
    let points = result.lean_receipt(points(), Budget::new()).unwrap();
    assert!(points.contains("theorem solutions_iff"));
    assert!(points.contains("theorem basis_solutions_iff"));
    assert!(!points.contains("theorem span_eq"));
    assert_eq!(
        result.lean_receipt(LeanOptions::default(), Budget::new()),
        Err(LeanError::Record(EnvelopeError::EqualityCheck(
            EqualityCheckError::ForwardMembership { basis: 0 }
        )))
    );
}

#[test]
fn an_invalid_query_stops_before_the_ideal_check() {
    let result = prime(5, &["end^2"], &["end"]);
    let options = reductions(&["missing", "end"]);
    assert!(matches!(
        result.lean_receipt(options, Budget::new()),
        Err(LeanError::Reduction(sylvester::ExpressionError::Parse(_)))
    ));
}

#[test]
fn large_characteristic_uses_identities_without_enumeration() {
    let result = prime(2147483647, &["2*end"], &["end"]);
    assert!(matches!(
        result.lean_receipt(points(), Budget::new()),
        Err(LeanError::Points(PointError::GridLimit { .. }))
    ));
    let source = result
        .lean_receipt(LeanOptions::default(), Budget::new())
        .unwrap();
    assert!(source.contains("[CharP R 2147483647]"));
    assert!(source.contains("theorem span_eq"));
    assert!(source.contains("-- x1 = end"));
    assert!(!source.contains("List (Fin"));
}

#[test]
fn a_rational_receipt_checks_both_inclusions() {
    let domain = serde_json::json!({"kind": "rationals"});
    let invalid = record(domain.clone(), &["end"], &["end^2"]);
    assert_eq!(
        invalid.lean_receipt(LeanOptions::default(), Budget::new()),
        Err(LeanError::Record(EnvelopeError::EqualityCheck(
            EqualityCheckError::ReverseMembership { generator: 0 }
        )))
    );
    let result = record(domain, &["1/3*end"], &["end"]);
    let options = points();
    assert_eq!(
        result.lean_receipt(options, Budget::new()),
        Err(LeanError::Points(PointError::Rationals))
    );
    let source = result
        .lean_receipt(LeanOptions::default(), Budget::new())
        .unwrap();
    assert!(source.contains("[Algebra ℚ R]"));
}

#[test]
fn generation_respects_cancellation_and_memory() {
    let result = prime(7, &["end"], &["end"]);
    let token = CancellationToken::new();
    token.cancel();
    for options in [
        points(),
        LeanOptions::default(),
        reductions(&["end^2", "end+1"]),
    ] {
        assert_eq!(
            result.lean_receipt(options, Budget::new().cancellation(token.clone())),
            Err(LeanError::Record(EnvelopeError::Timeout))
        );
        assert_eq!(
            result.lean_receipt(options, Budget::new().memory_limit(1)),
            Err(LeanError::Record(EnvelopeError::MemoryLimitExceeded))
        );
    }
}

#[test]
fn a_reduction_needs_the_original_ideal_even_when_points_agree() {
    let options = reductions(&["end^2+1"]);
    let invalid = prime(5, &["end^2"], &["end"]);
    let mismatch = EnvelopeError::EqualityCheck(EqualityCheckError::ForwardMembership { basis: 0 });
    assert_eq!(invalid.check_prime(Budget::new()).unwrap_err(), mismatch);
    assert_eq!(
        invalid.lean_receipt(options, Budget::new()),
        Err(LeanError::Record(mismatch))
    );
    let valid = prime(5, &["2*end-2"], &["end-1"]);
    let proof = valid.lean_receipt(options, Budget::new()).unwrap();
    assert!(proof.contains("theorem reduce_mem "));
    assert!(proof.contains("theorem reduce_eq "));
    assert!(proof.contains("(x1 ^ 2 + 1 : R) = (2 : R)"));
}

#[test]
fn a_power_receipt_fits_without_the_expanded_quotient() {
    let result = prime(7, &["end - 1"], &["end - 1"]);
    let source = result
        .lean_receipt(
            reductions(&["3*end^65535-3"]),
            Budget::new().memory_limit(1 << 16),
        )
        .unwrap();
    assert!(source.contains("(3 * x1 ^ 65535 + 4 : R) = (0 : R)"));
    assert!(source.contains("theorem reduce_mem"));
}

#[test]
fn only_the_ideal_claim_accepts_reductions() {
    let expressions = ["end^2048-1", "end^4096+2"];
    let claim = LeanClaim::parse("ideal", &expressions, None).unwrap();
    assert_eq!(claim, LeanClaim::Reductions(&expressions));
    assert_eq!(LeanClaim::parse("ideal", &[], None), Ok(LeanClaim::Ideal));
    assert!(LeanClaim::parse("points", &expressions, None).is_err());
}

#[test]
fn several_reductions_share_the_ideal_and_power_proofs() {
    let result = prime(7, &["2*end-2"], &["end-1"]);
    let source = result
        .lean_receipt(reductions(&["end^2048-1", "end^4096+2"]), Budget::new())
        .unwrap();
    assert_eq!(source.matches("theorem span_eq ").count(), 1);
    assert_eq!(source.matches("private theorem mul_step ").count(), 1);
    assert_eq!(source.matches("private theorem by_combination ").count(), 1);
    let (first, second) = source.split_once("theorem reduce_mem_2 ").unwrap();
    for expected in [
        "theorem reduce_mem_1 ",
        "theorem reduce_eq_1 ",
        "using reduce_mem_1 ",
        "(x1 ^ 2048 + 6 : R) = (0 : R)",
    ] {
        assert!(first.contains(expected), "missing {expected}");
    }
    for expected in [
        "theorem reduce_eq_2 ",
        "using reduce_mem_2 ",
        "(x1 ^ 4096 + 2 : R) = (3 : R)",
    ] {
        assert!(second.contains(expected), "missing {expected}");
    }
}

#[test]
fn an_invalid_later_query_fails_the_receipt() {
    let result = prime(7, &["end"], &["end"]);
    assert!(matches!(
        result.lean_receipt(reductions(&["end^2", "missing"]), Budget::new()),
        Err(LeanError::Reduction(sylvester::ExpressionError::Parse(_)))
    ));
}

#[test]
fn the_memory_limit_covers_the_accumulated_lean_source() {
    let result = prime(7, &["end"], &["end"]);
    let expressions = ["end^2+1"; 32];
    let options = reductions(&expressions);
    let source = result.lean_receipt(options, Budget::new()).unwrap();
    let cap = source.len() / 2;
    assert!(
        result
            .lean_receipt(
                reductions(&expressions[..1]),
                Budget::new().memory_limit(cap)
            )
            .is_ok()
    );
    assert!(matches!(
        result.lean_receipt(options, Budget::new().memory_limit(cap)),
        Err(LeanError::Record(
            EnvelopeError::MemoryLimitExceeded
                | EnvelopeError::EqualityCheck(EqualityCheckError::MemoryLimitExceeded)
        ) | LeanError::Reduction(sylvester::ExpressionError::MemoryLimitExceeded))
    ));
}

fn prime_system(names: &[&str], basis: &[&str]) -> ResultEnvelope {
    let json = serde_json::json!({
        "schema": "sylv-result-v1", "order": "grevlex-v1",
        "domain": {"kind": "prime_field", "modulus": 7},
        "variables": names, "input": basis, "basis": basis, "claimed_provenance": "unverified",
    });
    ResultEnvelope::from_json(&serde_json::to_vec(&json).unwrap(), Budget::new()).unwrap()
}

#[test]
fn compact_powers_cover_sums_products_and_lower_terms() {
    let result = prime_system(&["x", "y"], &["x - 1", "y - 2"]);
    for (expr, expected) in [
        ("x^65535 + y^65534", 5),
        ("x^65535 * y^65534", 4),
        ("x^65535 + x^65534", 2),
    ] {
        let text = result
            .lean_receipt(reductions(&[expr]), Budget::new().memory_limit(1 << 16))
            .unwrap();
        assert!(text.contains(&format!(": R) = ({expected} : R)")));
    }
    let result = prime_system(&["x", "y"], &["y - 2"]);
    let text = result
        .lean_receipt(
            reductions(&["x^65535 + y^65534"]),
            Budget::new().memory_limit(1 << 16),
        )
        .unwrap();
    assert!(text.contains(": R) = (x1 ^ 65535 + 4 : R)"));
}

#[test]
fn compact_powers_cannot_force_an_avoidable_exponent_overflow() {
    let result = prime_system(&["x", "y", "z"], &["x*z^4", "y^3 - x"]);
    let text = result
        .lean_receipt(
            reductions(&["x^65535*y^2048*z^4"]),
            Budget::new().memory_limit(1 << 16),
        )
        .unwrap();
    assert!(text.contains(": R) = (0 : R)"));
}

#[test]
fn a_monomial_divisor_avoids_expanding_an_unrelated_power() {
    let record = prime_system(&["x", "y", "z"], &["y*z", "x-y-1"]);
    let text = record
        .lean_receipt(
            reductions(&["x^65535*y*z"]),
            Budget::new().memory_limit(1 << 16),
        )
        .unwrap();
    assert!(text.contains(": R) = (0 : R)"));
}
