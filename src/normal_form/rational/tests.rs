use super::*;
use crate::compute::Budget;
use crate::ring::PolynomialRing;

fn basis(polys: &[&str]) -> Vec<Polynomial<Rationals>> {
    let ring = PolynomialRing::rationals(["x", "y", "z"]).unwrap();
    polys
        .iter()
        .map(|p| ring.parse_polynomial(p).unwrap())
        .collect()
}

#[test]
fn three_equal_lcms_keep_a_spanning_tree() {
    let gs = basis(&["x*y - 1", "x*z", "y*z"]);
    let limits = ComputeLimits::default();
    assert!(needed(&gs, 0, 1, &limits).unwrap());
    assert!(needed(&gs, 0, 2, &limits).unwrap());
    assert!(!needed(&gs, 1, 2, &limits).unwrap());
    assert!(!all_zero(&gs, &limits, 0));
}

#[test]
fn a_failed_shortcut_keeps_the_first_ordered_witness() {
    let gs = basis(&["x^2*y^2", "x*z", "y*z - 1"]);
    let limits = ComputeLimits::default();
    assert!(!needed(&gs, 0, 2, &limits).unwrap());
    assert!(!all_zero(&gs, &limits, 0));
    assert_eq!(super::super::failed_pair(&gs, &limits, 0), Ok(Some((0, 2))));
}

#[test]
fn parallel_pairs_keep_the_ordered_result() {
    let ring = PolynomialRing::rationals(["x", "y", "z"]).unwrap();
    let mut gs: Vec<_> = (0..40)
        .rev()
        .map(|i| format!("x^{i}*(y - 1/3)^{}", 39 - i))
        .map(|s| {
            ring.parse_polynomial_with_budget(&s, Budget::new())
                .unwrap()
        })
        .collect();
    let limits = ComputeLimits {
        threads: Some(4),
        ..ComputeLimits::default()
    };
    let mut plan = Plan::new(CACHE_BYTES, 3);
    let rows = plan.clear(&gs, &limits).unwrap();
    let layout = plan.compile(&gs, &rows, &limits).unwrap();
    assert!(!layout.rules.is_empty());
    assert!(parallel_check(&layout, &rows, &limits, 2));
    assert!(all_zero(&gs, &limits, 0));
    gs[0] = gs[0].ring().parse_polynomial("x^39 - 1").unwrap();
    assert!(!all_zero(&gs, &limits, 0));
    assert_eq!(super::super::failed_pair(&gs, &limits, 0), Ok(Some((0, 1))));
}

#[test]
fn integer_reductions_agree_with_all_rational_pairs() {
    let ring = PolynomialRing::rationals(["x", "y", "z"]).unwrap();
    let limits = ComputeLimits::default();
    let mut successes = 0;
    for a in -3..=3 {
        for b in -3..=3 {
            for c in -2..=2 {
                // (x-a/6, y-b/6)^2 has a shared denominator in both tails.
                let gs = [
                    format!("x^2 - {a}/3*x + {}/36", a * a),
                    format!("x*y - {a}/6*y - {b}/6*x + {}/36", a * b + c),
                    format!("y^2 - {b}/3*y + {}/36", b * b),
                ]
                .map(|s| ring.parse_polynomial_with_limits(&s, &limits).unwrap());
                let mut zero = true;
                for (i, f) in gs.iter().enumerate() {
                    for g in &gs[i + 1..] {
                        let s = f.s_polynomial_checked(g, ring.ops()).unwrap();
                        zero &= super::super::normal_form(&gs, &s, &limits)
                            .unwrap()
                            .is_zero();
                    }
                }
                assert_eq!(all_zero(&gs, &limits, 0), zero, "{gs:?}");
                successes += usize::from(zero);
            }
        }
    }
    assert_eq!(successes, 49);
}

#[test]
fn shortcut_declines_when_its_workspace_does_not_fit() {
    let gs = basis(&["x^2 - 1/3*x", "x*y - 1/3*y", "y^2"]);
    let limits = ComputeLimits::of_budget(&Budget::new().memory_limit(16 << 20));
    assert!(all_zero(&gs, &limits, 0));
    assert!(!all_zero(&gs, &limits, 16 << 20));
    let wide = basis(&["x^65535 + y^65535", "x*y"]);
    assert!(!all_zero(&wide, &limits, 0));
}

#[test]
fn a_reused_product_can_change_sign_and_width() {
    let mut work = Work::new(2);
    let index = 1;
    let wide = -(BigInt::one() << 191usize) + 7;
    let small = BigInt::from(-11);
    let mut sum = BigInt::zero();
    for (a, b) in [
        (&small, &small),
        (&wide, &small),
        (&small, &wide),
        (&wide, &wide),
    ] {
        work.add_product(index, a, b).unwrap();
        sum += a * b;
        assert_eq!(work.pending[index].as_ref(), Some(&sum));
    }
    assert_eq!(work.active, [2]);
}

#[test]
fn rejected_or_capped_plans_leave_the_ordered_result() {
    let limits = ComputeLimits::default();
    let rejected = basis(&["x^2*y^2", "x*z", "y*z - 1"]);
    let mut plan = Plan::new(CACHE_BYTES, 3);
    plan.clear(&rejected, &limits).unwrap();
    let room = CACHE_BYTES - plan.room;
    let small = ComputeLimits {
        memory: Some(room),
        ..limits
    };
    assert!(!all_zero(&rejected, &small, 0));
    assert_eq!(
        super::super::failed_pair(&rejected, &small, 0),
        Ok(Some((0, 2)))
    );

    let accepted = basis(&["x^2 - 1/3*x", "x*y - 1/3*y", "y^2"]);
    assert!(all_zero(&accepted, &ComputeLimits::default(), 0));
    assert!(!all_zero(&accepted, &small, 0));
    assert_eq!(super::super::failed_pair(&accepted, &small, 0), Ok(None));
}

#[test]
fn ranked_reduction_rescales_and_visits_later_words() {
    let gs = basis(&["x^2 - x", "x*y - y", "y^2 - 1/2*y", "z - 2"]);
    let limits = ComputeLimits::default();
    let mut plan = Plan::new(CACHE_BYTES, 3);
    let mut rows = plan.clear(&gs, &limits).unwrap();
    let pair = Pair {
        left: 0,
        right: 1,
        tail: vec![0, 129],
    };
    let mut rules: Vec<_> = (0..130).map(|_| None).collect();
    rules[0] = Some(Rule {
        divisor: 2,
        tail: vec![65],
    });
    rules[65] = Some(Rule {
        divisor: 3,
        tail: vec![129],
    });
    let mut work = Work::new(rules.len());
    assert!(work.check(&pair, &rules, &rows, &limits).is_some());
    rows[3][0].0 += BigInt::one();
    assert!(work.check(&pair, &rules, &rows, &limits).is_none());
}

#[test]
fn early_cancellation_can_make_symbolic_closure_too_large() {
    let ring = PolynomialRing::rationals(["x", "y", "a", "z", "u", "v"]).unwrap();
    let gs = [
        "x*a^42 + x*z^40",
        "y*a^42 + y*z^40",
        "x*y*z^40 - x*y*z^39*u - x*y*z^39*v",
    ]
    .map(|s| ring.parse_polynomial(s).unwrap());
    let limits = ComputeLimits::default();
    // The S-polynomial of the first and last rows reduces to zero in
    // three steps. Symbolic reduction of x*y*z^80 branches at every degree.
    assert!(!all_zero(&gs, &limits, 0));
    assert_eq!(super::super::failed_pair(&gs, &limits, 0), Ok(None));
}
