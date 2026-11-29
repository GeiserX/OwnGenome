use og_dev::python_gate::scan_text;
use pycompat::json::{Value, loads};

// Main's observed findings on the 38 cases in the gate regression corpus.
// The detached Rust literal duplicates its constructor, so both represent
// one use. Keep the raw count and the explicit duplicate in the fixture.
const CORPUS: &str = include_str!("../../../../tests/rust/vectors/python-gate-main.json");

#[test]
fn the_gate_preserves_mains_detections() {
    preserves_mains_detections(CORPUS, 38);
}

#[test]
fn the_gate_preserves_mains_review_three_detections() {
    let corpus = include_str!("../../../../tests/rust/vectors/python-gate-review3.json");
    preserves_mains_detections(corpus, 39);
}

fn preserves_mains_detections(source: &str, case_count: usize) {
    let Value::Object(corpus) = loads(source).unwrap() else {
        panic!("expected an object with the recorded main detections");
    };
    let Value::Array(cases) = &corpus["cases"] else {
        panic!("expected recorded detection cases");
    };
    assert_eq!(cases.len(), case_count);

    let mut lost = Vec::new();
    for case in cases {
        let Value::Array(row) = case else {
            panic!("expected a case row");
        };
        let [
            Value::Str(path),
            Value::Int(recorded),
            Value::Int(duplicates),
            Value::Str(source),
        ] = row.as_slice()
        else {
            panic!("expected a path, main detection count, duplicate count, and source");
        };
        let mut minimum = usize::try_from(recorded - duplicates).unwrap();
        // Both old scanners missed the substitution after an ambiguous comment.
        if path == "shell/18-case-comment.sh" {
            minimum = 1;
        }
        let actual = scan_text(path, source).len();
        if actual < minimum {
            lost.push(format!(
                "{path}: main detected {minimum} uses, head detected {actual}"
            ));
        }
    }
    assert!(
        lost.is_empty(),
        "Lost main detections:\n{}",
        lost.join("\n")
    );
}
