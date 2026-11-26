//! The accepted test vectors of `docs/certificate-v3.md` section 10.
//!
//! Each vector is a hex fixture under `tests/inputs/v3/`. The writer must
//! reproduce it byte for byte, and the verifier must accept it. Set
//! `SYLV_WRITE_V3_VECTORS=1` to rewrite the fixtures from the writer.

use std::fs;
use std::path::PathBuf;

use sylvester::verify::verify_rational;
use sylvester::{Budget, GroebnerBasis, PolynomialRing, RationalOptions, Rationals};

struct Vector {
    name: &'static str,
    variables: &'static [&'static str],
    input: &'static [&'static str],
    /// The listed basis, or the basis the driver computes when `None`.
    basis: Option<&'static [&'static str]>,
    affine: bool,
}

const VECTORS: &[Vector] = &[
    Vector {
        name: "clearing",
        variables: &["x", "y"],
        input: &["6*x^2 - 4*x*y"],
        basis: Some(&["x^2 - 2/3*x*y"]),
        affine: false,
    },
    Vector {
        name: "empty-basis",
        variables: &["x", "y"],
        input: &["0"],
        basis: Some(&[]),
        affine: false,
    },
    Vector {
        name: "unit-ideal",
        variables: &["x", "y"],
        input: &["3"],
        basis: Some(&["1"]),
        affine: false,
    },
    Vector {
        name: "twisted-cubic",
        variables: &["a", "b", "c", "d"],
        input: &["a*c - b^2", "a*d - b*c", "b*d - c^2"],
        basis: Some(&["b^2 - a*c", "b*c - a*d", "c^2 - b*d"]),
        affine: false,
    },
    Vector {
        name: "twisted-cubic-swapped",
        variables: &["a", "b", "c", "d"],
        input: &["b*d - c^2", "a*d - b*c", "a*c - b^2"],
        basis: Some(&["b^2 - a*c", "b*c - a*d", "c^2 - b*d"]),
        affine: false,
    },
    Vector {
        name: "intermediate-exponent",
        variables: &["x", "y", "z"],
        input: &["x*y^65535*z^2", "x*y^2 - 2147483647*y^3", "z^2"],
        basis: Some(&["x*y^2 - 2147483647*y^3", "z^2"]),
        affine: false,
    },
    Vector {
        name: "affine",
        variables: &["x", "y"],
        input: &["x^2 + y - 1", "x*y - 2"],
        basis: None,
        affine: true,
    },
];

fn directory() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/inputs/v3")
}

fn encode(bytes: &[u8]) -> String {
    let hex: String = bytes.iter().map(|byte| format!("{byte:02x}")).collect();
    let mut text = String::new();
    for line in hex.as_bytes().chunks(64) {
        text.push_str(std::str::from_utf8(line).expect("hex is ASCII"));
        text.push('\n');
    }
    text
}

fn decode(text: &str) -> Vec<u8> {
    let digits: Vec<u8> = text
        .bytes()
        .filter(|byte| !byte.is_ascii_whitespace())
        .collect();
    assert_eq!(digits.len() % 2, 0, "an odd number of hex digits");
    digits
        .chunks(2)
        .map(|pair| {
            let pair = std::str::from_utf8(pair).expect("hex is ASCII");
            u8::from_str_radix(pair, 16).expect("a hex digit pair")
        })
        .collect()
}

fn written(vector: &Vector) -> Vec<u8> {
    let ring = PolynomialRing::<Rationals>::rationals(vector.variables.iter().copied())
        .expect("the names are variable names");
    let parse = |texts: &[&str]| {
        texts
            .iter()
            .map(|text| ring.parse_polynomial(text).expect("the syntax holds"))
            .collect::<Vec<_>>()
    };
    let ideal = ring
        .ideal(parse(vector.input))
        .expect("the generators share the ring");
    let basis = match vector.basis {
        Some(texts) => {
            GroebnerBasis::<Rationals>::from_polynomials(&ring, parse(texts), Budget::new())
                .expect("the list is a reduced Groebner basis")
        }
        None => ideal
            .groebner_basis(RationalOptions::new())
            .expect("the driver finishes"),
    };
    let certified = ideal
        .certify_basis(&basis, RationalOptions::new())
        .expect("the basis is correct");
    assert_eq!(certified.is_affine(), vector.affine, "{}", vector.name);
    certified.into_parts().1
}

#[test]
fn the_writer_reproduces_each_vector_and_the_verifier_accepts_it() {
    let rewrite = std::env::var_os("SYLV_WRITE_V3_VECTORS").is_some();
    for vector in VECTORS {
        let bytes = written(vector);
        let path = directory().join(format!("{}.hex", vector.name));
        if rewrite {
            fs::create_dir_all(directory()).expect("the directory is writable");
            fs::write(&path, encode(&bytes)).expect("the fixture is writable");
        }
        let text =
            fs::read_to_string(&path).unwrap_or_else(|error| panic!("{}: {error}", path.display()));
        let fixture = decode(&text);
        assert_eq!(bytes, fixture, "{}: the writer output differs", vector.name);
        let verified = verify_rational(&fixture)
            .unwrap_or_else(|error| panic!("{}: the verifier rejected: {error}", vector.name));
        if vector.name == "intermediate-exponent" {
            // The coefficient is the prime of the prime section, so the
            // image of the second generator loses a term.
            assert_eq!(verified.prime(), 2_147_483_647);
        }
        assert_eq!(verified.is_affine(), vector.affine, "{}", vector.name);
        assert_eq!(
            verified.input().len(),
            vector.input.len(),
            "{}",
            vector.name
        );
        if let Some(texts) = vector.basis {
            assert_eq!(verified.basis().len(), texts.len(), "{}", vector.name);
        }
    }
}
