//! A heteroplasmic MT-RNR1 allele reaches PharmCAT (issue #411, pgx-04 and
//! pgx-32; floor D10).
//!
//! CPIC defines no heteroplasmy level at which aminoglycosides become safe,
//! and follows the homoplasmic guidance for any detected MT-RNR1 variant. So
//! a PASS named allele at AF 0.05 or more is the call, whatever its
//! heteroplasmy, and the log carries the level. Below 0.05 it is not called,
//! the log says it is below the detection floor, and no `Reference` is
//! passed either: the gene is not called absent.

use std::collections::HashMap;

use og_filters::mito::{
    Alleles, MIN_AF, Other, Rec, decide, decide_or_unclear, parse_alleles, unclear,
};

const INC: &str = "Increased risk of aminoglycoside-induced hearing loss";

fn alleles() -> Alleles {
    let json = r#"{"namedAlleles": [
        {"name": "Reference", "functionValue": "Normal risk of aminoglycoside-induced hearing loss"},
        {"name": "m.827A>G", "functionValue": "Normal risk of aminoglycoside-induced hearing loss"},
        {"name": "m.1494C>T", "functionValue": "Increased risk of aminoglycoside-induced hearing loss"},
        {"name": "m.1555A>G", "functionValue": "Increased risk of aminoglycoside-induced hearing loss"}]}"#;
    parse_alleles(&pycompat::json::loads(json).unwrap(), "pharmcat.jar").unwrap()
}

fn rec(pos: i128, r: &str, alt: &str, af: f64) -> Rec {
    Rec {
        pos,
        ref_: r.into(),
        alt: alt.into(),
        filter: "PASS".into(),
        af: Some(af),
    }
}

/// Two homoplasmic background records and `extra`, with the default floor
/// and depth 500 at every named position.
fn run(extra: &[Rec]) -> (Option<String>, Vec<String>) {
    let mut recs = vec![rec(263, "A", "G", 0.998), rec(750, "A", "G", 0.999)];
    recs.extend_from_slice(extra);
    let depth: HashMap<i128, i128> = (648..=1601).map(|p| (p, 500)).collect();
    let n = recs.len();
    decide(&recs, n, &alleles(), MIN_AF, Some(&depth), 20)
}

#[test]
fn the_default_floor_is_af_0_05() {
    assert!((MIN_AF - 0.05).abs() < f64::EPSILON, "MIN_AF is {MIN_AF}");
}

#[test]
fn red_first_m1555_at_af_0_40_is_the_call() {
    let (call, lines) = run(&[rec(1555, "A", "G", 0.40)]);
    assert_eq!(call.as_deref(), Some("m.1555A>G"), "{lines:?}");
    assert_eq!(
        lines[0],
        format!(
            "MT-RNR1 m.1555A>G passed to PharmCAT as an outside call (heteroplasmic, chrM:1555 A>G AF 0.400; {INC}); CPIC sets no heteroplasmy level at which aminoglycosides are safe, so the homoplasmic guidance applies"
        )
    );
}

#[test]
fn red_first_m1494_from_0_06_to_0_94_is_the_call() {
    for af in [0.05, 0.06, 0.10, 0.50, 0.94, 0.949] {
        let (call, lines) = run(&[rec(1494, "C", "T", af)]);
        assert_eq!(call.as_deref(), Some("m.1494C>T"), "AF {af}: {lines:?}");
        assert!(
            lines[0].contains("(heteroplasmic, chrM:1494 C>T AF "),
            "{lines:?}"
        );
    }
}

#[test]
fn af_0_95_and_above_still_reads_homoplasmic() {
    let (call, lines) = run(&[rec(1555, "A", "G", 0.95)]);
    assert_eq!(call.as_deref(), Some("m.1555A>G"));
    assert_eq!(
        lines[0],
        format!(
            "MT-RNR1 m.1555A>G passed to PharmCAT as an outside call (homoplasmic, chrM:1555 A>G AF 0.950; {INC})"
        )
    );
}

#[test]
fn red_first_af_0_03_is_below_the_floor_not_absent() {
    let (call, lines) = run(&[rec(1555, "A", "G", 0.03)]);
    assert_eq!(call, None, "neither the allele nor Reference: {lines:?}");
    assert_eq!(
        lines,
        [
            "held back: m.1555A>G (chrM:1555 A>G AF 0.030) is below the detection floor (AF below 0.05): not called, and not absent either",
            "no MT-RNR1 call passed to PharmCAT: it stays No Result; read the records above in the chrM call set",
        ]
    );
}

#[test]
fn red_first_a_heteroplasmic_increased_risk_allele_beats_a_homoplasmic_normal_one() {
    let (call, lines) = run(&[rec(827, "A", "G", 1.0), rec(1555, "A", "G", 0.20)]);
    assert_eq!(call.as_deref(), Some("m.1555A>G"), "{lines:?}");
    assert!(lines[0].contains("(heteroplasmic, chrM:1555 A>G AF 0.200; "));
    assert_eq!(
        lines[1],
        "also homoplasmic, not passed (PharmCAT takes one MT-RNR1 allele): m.827A>G (chrM:827 A>G AF 1.000; Normal risk of aminoglycoside-induced hearing loss)"
    );
}

#[test]
fn red_first_a_heteroplasmic_unnamed_change_at_a_named_position_holds_reference_back() {
    let (call, lines) = run(&[rec(1555, "A", "C", 0.30)]);
    assert_eq!(call, None, "{lines:?}");
    assert_eq!(
        lines[0],
        "held back: chrM:1555 A>C AF 0.300: a change at an MT-RNR1 position that PharmCAT does not name"
    );
    // Below the floor it is noise, as any other record below it.
    let (call, _) = run(&[rec(1555, "A", "C", 0.03)]);
    assert_eq!(call.as_deref(), Some("Reference"));
}

#[test]
fn red_first_a_nan_af_is_no_af_not_a_call() {
    let (call, lines) = run(&[rec(1555, "A", "G", f64::NAN)]);
    assert_eq!(call, None, "{lines:?}");
    assert_eq!(
        lines[0],
        "held back: m.1555A>G (chrM:1555 A>G AF nan) has no allele fraction"
    );
}

#[test]
fn a_named_allele_below_the_floor_does_not_hide_a_call() {
    let (call, lines) = run(&[rec(827, "A", "G", 0.03), rec(1555, "A", "G", 0.99)]);
    assert_eq!(call.as_deref(), Some("m.1555A>G"), "{lines:?}");
    assert_eq!(
        lines,
        [
            format!(
                "MT-RNR1 m.1555A>G passed to PharmCAT as an outside call (homoplasmic, chrM:1555 A>G AF 0.990; {INC})"
            ),
            "not passed: m.827A>G (chrM:827 A>G AF 0.030) is below the detection floor (AF below 0.05): not called, and not absent either".to_owned(),
        ]
    );
}

#[test]
fn increased_risk_survives_uncertainty_at_another_site() {
    let mut filtered = rec(1494, "C", "T", 0.50);
    filtered.filter = "strand_bias".into();
    let (call, lines) = run(&[filtered.clone(), rec(1555, "A", "G", 0.99)]);
    assert_eq!(call.as_deref(), Some("m.1555A>G"), "{lines:?}");
    assert!(lines.iter().any(|l| {
        l.starts_with("not passed: m.1494C>T") && l.contains("is filtered (strand_bias)")
    }));

    let (call, lines) = run(&[filtered, rec(827, "A", "G", 0.99)]);
    assert_eq!(
        call, None,
        "incomplete coverage cannot establish normal risk: {lines:?}"
    );

    let (call, lines) = run(&[rec(1494, "C", "T", 0.03), rec(827, "A", "G", 0.99)]);
    assert_eq!(
        call, None,
        "below-floor evidence cannot establish normal risk: {lines:?}"
    );
}

#[test]
fn conflicting_evidence_at_the_same_site_still_withholds_the_call() {
    for conflict in [rec(1555, "A", "C", 0.30), rec(1554, "AA", "GT", 0.30)] {
        let (call, lines) = run(&[conflict, rec(1555, "A", "G", 0.50)]);
        assert_eq!(call, None, "{lines:?}");
        assert!(lines.iter().any(|l| l.starts_with("held back:")));
    }
}

/// The calls of one multi-allelic chrM record, read from a file: `alts` with
/// each ALT's own filter status and AF.
fn site(pos: i128, r: &str, alts: &str, status: &str, af: &str) -> Vec<Rec> {
    let dir = std::env::temp_dir().join(format!(
        "og-mtrnr1-site-{}-{pos}-{}",
        std::process::id(),
        format!("{alts}{status}{af}").replace(|c: char| !c.is_ascii_alphanumeric(), "_")
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("chrM.vcf");
    std::fs::write(
        &path,
        format!(
            "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n\
             chrM\t{pos}\t.\t{r}\t{alts}\t.\tPASS\tAS_FilterStatus={status}\tGT:AF\t0/1/2:{af}\n"
        ),
    )
    .unwrap();
    let (recs, _) = og_filters::mito::read_chrm(path.to_str().unwrap()).unwrap();
    std::fs::remove_dir_all(&dir).unwrap();
    recs
}

#[test]
fn a_filtered_trace_at_its_site_does_not_hide_an_increased_risk_allele() {
    // Before and after the named allele in the record, at both sites, and
    // just under the floor.
    for (pos, r, alts, status, af, name, other) in [
        (
            1555,
            "A",
            "C,G",
            "weak_evidence|SITE",
            "0.01,0.98",
            "m.1555A>G",
            "A>C AF 0.010",
        ),
        (
            1555,
            "A",
            "G,C",
            "SITE|weak_evidence",
            "0.98,0.01",
            "m.1555A>G",
            "A>C AF 0.010",
        ),
        (
            1555,
            "A",
            "G,C",
            "SITE|weak_evidence",
            "0.60,0.049",
            "m.1555A>G",
            "A>C AF 0.049",
        ),
        (
            1494,
            "C",
            "A,T",
            "weak_evidence|SITE",
            "0.01,0.98",
            "m.1494C>T",
            "C>A AF 0.010",
        ),
        (
            1494,
            "C",
            "T,A",
            "SITE|weak_evidence",
            "0.98,0.01",
            "m.1494C>T",
            "C>A AF 0.010",
        ),
    ] {
        let (call, lines) = run(&site(pos, r, alts, status, af));
        assert_eq!(call.as_deref(), Some(name), "{alts} {af}: {lines:?}");
        assert!(
            lines[0].starts_with(&format!(
                "MT-RNR1 {name} passed to PharmCAT as an outside call"
            )),
            "{lines:?}"
        );
        // The log still names the filtered change.
        assert_eq!(
            lines[1..],
            [format!(
                "not passed: unnamed MT-RNR1 change (chrM:{pos} {other}) is filtered (weak_evidence)"
            )],
            "{alts} {af}"
        );
    }
    // The same two changes as two records, in either order.
    let mut filtered = rec(1555, "A", "C", 0.01);
    filtered.filter = "weak_evidence".into();
    let named = rec(1555, "A", "G", 0.98);
    for recs in [[filtered.clone(), named.clone()], [named, filtered]] {
        let (call, lines) = run(&recs);
        assert_eq!(call.as_deref(), Some("m.1555A>G"), "{lines:?}");
    }
}

#[test]
fn a_filtered_change_at_the_floor_or_without_an_af_holds_the_allele_back_and_says_so() {
    for (af, shown) in [
        ("0.98,0.05", "A>C AF 0.050"),
        ("0.60,0.30", "A>C AF 0.300"),
        ("0.98,.", "A>C (no AF)"),
        ("0.98,nan", "A>C AF nan"),
    ] {
        let (call, lines) = run(&site(1555, "A", "G,C", "SITE|weak_evidence", af));
        assert_eq!(call, None, "{af}: {lines:?}");
        assert_eq!(
            lines[0],
            format!(
                "m.1555A>G passed but is held back: unnamed MT-RNR1 change (chrM:1555 {shown}) is filtered (weak_evidence)"
            ),
            "{af}"
        );
    }
}

#[test]
fn a_filtered_trace_lets_nothing_else_through() {
    // The named allele itself filtered, unresolved, below the floor or
    // without an AF is no call, as without the filtered change beside it.
    for (status, af, why) in [
        (
            "weak_evidence|base_qual",
            "0.01,0.60",
            "is filtered (base_qual)",
        ),
        (
            "weak_evidence|",
            "0.01,0.60",
            "has an unresolved allele filter status",
        ),
        (
            "weak_evidence|SITE",
            "0.01,0.04",
            "is below the detection floor",
        ),
        ("weak_evidence|SITE", "0.01,.", "has no allele fraction"),
    ] {
        let (call, lines) = run(&site(1555, "A", "C,G", status, af));
        assert_eq!(call, None, "{status} {af}: {lines:?}");
        assert!(
            lines
                .iter()
                .any(|l| l.starts_with("held back: m.1555A>G") && l.contains(why)),
            "{status} {af}: {lines:?}"
        );
        assert!(!lines.iter().any(|l| l.contains("passed but is held back")));
    }
    // An unnamed change that passed, or whose own status is unknown, still
    // conflicts with the named allele at its site.
    for status in ["SITE|SITE", "|SITE"] {
        let (call, lines) = run(&site(1555, "A", "C,G", status, "0.30,0.60"));
        assert_eq!(call, None, "{status}: {lines:?}");
        assert!(
            lines[0].starts_with("m.1555A>G passed but is held back: "),
            "{lines:?}"
        );
    }
    // A third change that passed blocks too, and only it is the reason.
    let (call, lines) = run(&site(
        1555,
        "A",
        "C,G,T",
        "weak_evidence|SITE|SITE",
        "0.01,0.60,0.20",
    ));
    assert_eq!(call, None, "{lines:?}");
    assert!(
        lines[0].contains("chrM:1555 A>T") && !lines[0].contains("A>C"),
        "{lines:?}"
    );
    // A named allele that is not increased-risk, and Reference, still need
    // every position settled.
    let (call, lines) = run(&site(827, "A", "C,G", "weak_evidence|SITE", "0.01,0.99"));
    assert_eq!(call, None, "{lines:?}");
    assert!(
        lines[0].starts_with("m.827A>G passed but is held back: "),
        "{lines:?}"
    );
    let (call, lines) = run(&site(1555, "A", "C", "weak_evidence", "0.01"));
    assert_eq!(call, None, "{lines:?}");
}

#[test]
fn an_unclear_result_names_the_allele_and_the_reason() {
    let ask = |recs: &[Rec]| {
        let (call, held_back, lines) =
            decide_or_unclear(recs, recs.len(), &alleles(), MIN_AF, None, 20);
        assert_eq!(call, None, "{lines:?}");
        assert_eq!(
            lines.iter().any(|l| l.contains("as an unclear result for")),
            held_back.is_some(),
            "{lines:?}"
        );
        held_back
    };
    for (pos, r, alt, other, name) in [
        (1555, "A", "G", "C", "m.1555A>G"),
        (1494, "C", "T", "A", "m.1494C>T"),
    ] {
        for (filter, why) in [
            ("PASS", Other::Passed),
            ("weak_evidence", Other::Filtered),
            ("unresolved_allele_filter", Other::Unresolved),
        ] {
            let mut second = rec(pos, r, other, 0.30);
            second.filter = filter.into();
            let got = ask(&[second, rec(pos, r, alt, 0.60)]);
            assert_eq!(got, Some((name.to_owned(), why)), "{filter}");
            assert!(unclear(name, why).starts_with(&format!(
                "Result unclear. {name} was called and passed the checks, but "
            )));
        }
    }
    // An allele without an increased risk stays No Result.
    assert_eq!(
        ask(&[rec(827, "A", "C", 0.30), rec(827, "A", "G", 0.60)]),
        None
    );
}
