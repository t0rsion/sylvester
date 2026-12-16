//! Prime-field point classification from saved records.

use std::time::Duration;

use sylvester::{
    Budget, CancellationToken, EnvelopeError, PointError, PrimePoints, ResultEnvelope,
};

fn record(
    variables: &[&str],
    domain: serde_json::Value,
    input: &[&str],
    basis: &[&str],
) -> ResultEnvelope {
    let value = serde_json::json!({
        "schema": "sylv-result-v1",
        "order": "grevlex-v1",
        "domain": domain,
        "variables": variables,
        "input": input,
        "basis": basis,
        "claimed_provenance": "unverified",
    });
    ResultEnvelope::from_json(
        &serde_json::to_vec(&value).expect("the record serializes"),
        Budget::new(),
    )
    .expect("the record header is valid")
}

fn prime(variables: &[&str], modulus: u64, input: &[&str], basis: &[&str]) -> ResultEnvelope {
    record(
        variables,
        serde_json::json!({"kind": "prime_field", "modulus": modulus}),
        input,
        basis,
    )
}

#[test]
fn points_are_common_solutions_in_lexicographic_order() {
    let result = prime(&["x", "y"], 3, &["x^2 - x", "y - 1"], &["x^2 - x", "y - 1"]);
    let points = result
        .points(PrimePoints::DEFAULT_MAX_POINTS, Budget::new())
        .expect("the grid fits");
    assert_eq!(points.grid_size(), 9);
    assert_eq!(points.points(), &[vec![0, 1], vec![1, 1]]);
    assert_eq!(points.into_points(), vec![vec![0, 1], vec![1, 1]]);
}

#[test]
fn point_classification_does_not_trust_provenance() {
    let result = prime(&["x"], 5, &["x^2"], &["x"]);
    let points = result
        .points(PrimePoints::DEFAULT_MAX_POINTS, Budget::new())
        .expect("the input and basis have the same points");
    assert_eq!(points.points(), &[vec![0]]);
}

#[test]
fn high_powers_match_their_reductions_on_the_grid() {
    let result = prime(
        &["x", "y"],
        7,
        &["x^65535 - x", "y^65532 - y^2"],
        &["x^3 - x", "y^6 - y^2"],
    );
    let points = result.points(49, Budget::new()).expect("the grid fits");
    let roots = [0, 1, 6];
    let expected: Vec<_> = roots
        .into_iter()
        .flat_map(|x| roots.map(|y| vec![x, y]))
        .collect();
    assert_eq!(points.points(), &expected);
}

#[test]
fn a_solution_mismatch_reports_the_first_assignment() {
    let result = prime(&["x"], 3, &["x"], &["x - 1"]);
    assert_eq!(
        result.points(PrimePoints::DEFAULT_MAX_POINTS, Budget::new()),
        Err(PointError::SolutionMismatch(vec![0]))
    );
}

#[test]
fn empty_rows_use_the_record_variable_count() {
    let result = prime(&["x", "y"], 2, &[], &[]);
    let points = result
        .points(4, Budget::new())
        .expect("the complete two-variable grid fits");
    assert_eq!(points.grid_size(), 4);
    assert_eq!(
        points.points(),
        &[vec![0, 0], vec![0, 1], vec![1, 0], vec![1, 1]]
    );
}

#[test]
fn a_zero_variable_empty_record_has_one_assignment() {
    let result = prime(&[], 7, &[], &[]);
    let points = result.points(1, Budget::new()).expect("the unit grid fits");
    assert_eq!(points.grid_size(), 1);
    assert_eq!(points.points(), &[Vec::<u64>::new()]);
}

#[test]
fn the_grid_limit_is_checked_before_parsing() {
    let result = prime(&["x", "y"], 5, &["x@"], &["x@"]);
    assert_eq!(
        result.points(24, Budget::new()),
        Err(PointError::GridLimit { limit: 24 })
    );
}

#[test]
fn rational_records_are_rejected() {
    let result = record(
        &["x"],
        serde_json::json!({"kind": "rationals"}),
        &["x"],
        &["x"],
    );
    assert_eq!(
        result.points(PrimePoints::DEFAULT_MAX_POINTS, Budget::new()),
        Err(PointError::Rationals)
    );
}

#[test]
fn malformed_rows_and_budget_stops_remain_typed() {
    let malformed = prime(&["x"], 5, &["x@"], &["x"]);
    assert!(matches!(
        malformed.points(PrimePoints::DEFAULT_MAX_POINTS, Budget::new()),
        Err(PointError::Record(EnvelopeError::Expression(_)))
    ));

    let valid = prime(&["x"], 5, &["x"], &["x"]);
    let token = CancellationToken::new();
    token.cancel();
    assert_eq!(
        valid.points(
            PrimePoints::DEFAULT_MAX_POINTS,
            Budget::new().cancellation(token)
        ),
        Err(PointError::Record(EnvelopeError::Timeout))
    );
    assert_eq!(
        valid.points(
            PrimePoints::DEFAULT_MAX_POINTS,
            Budget::new().timeout(Duration::ZERO)
        ),
        Err(PointError::Record(EnvelopeError::Timeout))
    );
    assert_eq!(
        valid.points(
            PrimePoints::DEFAULT_MAX_POINTS,
            Budget::new().memory_limit(1)
        ),
        Err(PointError::Record(EnvelopeError::MemoryLimitExceeded))
    );
}

#[test]
fn retained_points_are_counted_in_the_memory_budget() {
    let result = prime(&["x", "y", "z"], 5, &[], &[]);
    let unlimited = result
        .points(125, Budget::new())
        .expect("the complete grid fits without a memory limit");
    let record_bytes = result.estimated_heap_bytes();
    let point_bytes = unlimited.estimated_heap_bytes();
    let limit = record_bytes.saturating_add(point_bytes / 2);
    assert_eq!(
        result.points(125, Budget::new().memory_limit(limit)),
        Err(PointError::Record(EnvelopeError::MemoryLimitExceeded))
    );
}
