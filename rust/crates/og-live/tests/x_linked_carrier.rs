//! One changed copy of an X-linked gene is not the result of an autosomal
//! recessive carrier. The report and the live page give it the same status, in
//! the same words, for a woman, a man and a person whose sex is not declared.
//! Every call here is made up.

use og_live::results::build;
use og_render::model::Summary;
use og_render::sections::carrier::{self, X_LINKED_CARRIER, X_LINKED_HET_MALE, X_LINKED_UNREAD};
use pycompat::json::{Value, loads};

fn field<'a>(v: &'a Value, key: &str) -> &'a Value {
    match v {
        Value::Object(map) => map.get(key).unwrap_or(&Value::Null),
        _ => &Value::Null,
    }
}

fn list(v: &Value) -> &[Value] {
    match v {
        Value::Array(items) => items,
        _ => &[],
    }
}

fn text(v: &Value) -> &str {
    match v {
        Value::Str(s) => s,
        _ => "",
    }
}

struct Said {
    report: String,
    /// The page's count of carrier findings, and its finding.
    count: String,
    level: String,
    title: String,
    page: String,
    /// The row of the page's carrier table.
    table: String,
}

fn said(sex: Option<&str>, filed: &str, inheritance: &str, genotype: &str) -> Said {
    said_of(sex, filed, inheritance, "", genotype)
}

/// `dominant`: the gene's cell of the list's dominant column.
fn said_of(
    sex: Option<&str>,
    filed: &str,
    inheritance: &str,
    dominant: &str,
    genotype: &str,
) -> Said {
    // The collector saves its assessment with each call on the only X, and
    // files it apart. An older row has none.
    let assessment = if filed == "hom_or_hemizygous" {
        r#","clinical_assessment":{"version":5,"outcome":"hemi","witness":["chrX:38367300 G>A"]}"#
    } else {
        ""
    };
    let row = format!(
        r#"{{"gene":"OTC","variant":"chrX:38367300 G>A","genotype":"{genotype}",
        "inheritance":"{inheritance}","dominant":"{dominant}","significance":"Pathogenic","stars":2,
        "condition":"Ornithine transcarbamylase deficiency","low_confidence":false{assessment}}}"#
    );
    said_row(sex, filed, &row)
}

/// What both say of one carrier row.
fn said_row(sex: Option<&str>, filed: &str, row: &str) -> Said {
    let lists = ["carriers", "x_dominant_het", "hom_or_hemizygous"]
        .map(|name| format!(r#""{name}":[{}]"#, if name == filed { row } else { "" }));
    let sex = sex.map_or("null".to_owned(), |sex| format!(r#""{sex}""#));
    let json = format!(
        r#"{{"run":{{"declared_sex":{sex}}},"sections":{{"carrier":{{"state":"ok",
        "data":{{"genes_on_list":3,"set_aside":[],{}}}}}}}}}"#,
        lists.join(",")
    );
    let summary = Summary::parse(&json).expect("valid summary");
    let report = carrier::text(&summary).expect("the report").join("\n");
    let html = format!("{:?}", carrier::html(&summary).expect("the HTML report"));
    let doc = build("S", &loads(&json).unwrap(), None).expect("build results");
    let card = list(field(&doc, "chapters"))
        .iter()
        .flat_map(|chapter| list(field(chapter, "sections")))
        .find(|c| text(field(c, "id")) == "carrier-list")
        .expect("the carrier card");
    let count = list(field(card, "facts"))
        .iter()
        .find(|f| text(&list(f)[0]) == "Carrier findings")
        .map(|f| text(&list(f)[1]).to_owned())
        .expect("the count");
    let [finding] = list(field(&doc, "findings")) else {
        panic!("one finding: {doc:?}")
    };
    let sons = "gives each son a 1 in 2 chance";
    for words in [X_LINKED_CARRIER, X_LINKED_HET_MALE, X_LINKED_UNREAD, sons] {
        assert_eq!(report.contains(words), html.contains(words), "{html}");
    }
    Said {
        report,
        count,
        level: text(field(finding, "level")).to_owned(),
        title: text(field(finding, "title")).to_owned(),
        page: text(field(finding, "text")).to_owned(),
        table: format!("{card:?}"),
    }
}

/// Older rows can write the genotype in full.
const HETS: [(&str, &str); 4] = [
    ("XL", "het"),
    ("XLR", "het"),
    ("XL", "heterozygous"),
    ("XLR", "heterozygous"),
];

#[test]
fn a_woman_or_an_undeclared_sex_reads_as_an_x_linked_carrier_on_both() {
    for sex in [None, Some("female")] {
        for (inheritance, genotype) in HETS {
            let got = said(sex, "carriers", inheritance, genotype);
            assert!(
                got.report.contains("genes): 1 finding(s)"),
                "{}",
                got.report
            );
            assert_eq!(got.count, "1");
            assert_eq!(got.level, "review");
            assert_eq!(got.title, "OTC: X-linked carrier");
            for text in [&got.report, &got.page, &got.table] {
                assert!(text.contains(X_LINKED_CARRIER), "{sex:?}: {text}");
                assert!(text.contains("X-linked carrier"), "{sex:?}: {text}");
                assert!(!text.contains(X_LINKED_HET_MALE), "{sex:?}: {text}");
            }
            assert!(
                !got.page.contains("heterozygous carrier finding"),
                "{}",
                got.page
            );
        }
    }
}

#[test]
fn a_het_call_in_a_declared_male_is_for_review_on_both() {
    for (inheritance, genotype) in HETS {
        let got = said(Some("male"), "carriers", inheritance, genotype);
        assert!(
            got.report
                .contains("genes): 0 finding(s), 1 requiring confirmation"),
            "{}",
            got.report
        );
        assert_eq!(got.count, "0");
        assert_eq!(got.level, "review");
        assert!(!got.title.contains("carrier"), "{}", got.title);
        for text in [&got.report, &got.page, &got.table] {
            assert!(text.contains(X_LINKED_HET_MALE), "{text}");
            assert!(!text.contains(X_LINKED_CARRIER), "{text}");
        }
    }
}

#[test]
fn a_hemizygous_or_x_linked_dominant_call_is_never_a_carrier() {
    for sex in [None, Some("female"), Some("male")] {
        for (filed, inheritance, genotype, level) in [
            ("hom_or_hemizygous", "XL", "hemi", "act"),
            ("x_dominant_het", "XLD", "het", "review"),
            // An older summary files the dominant one under `carriers`.
            ("carriers", "XLD", "het", "review"),
            ("carriers", "XLD", "heterozygous", "review"),
            // And a call on the only X, with no assessment of it.
            ("carriers", "XL", "hemi", "review"),
            ("carriers", "XLR", "hemi", "review"),
            ("carriers", "XL", "hemizygous", "review"),
        ] {
            let got = said(sex, filed, inheritance, genotype);
            let name = format!("{sex:?} {filed} {inheritance} {genotype}");
            assert_eq!(got.count, "0", "{name}");
            assert_eq!(got.level, level, "{name}");
            for text in [&got.report, &got.page] {
                assert!(!text.contains(X_LINKED_CARRIER), "{name}: {text}");
                assert!(!text.contains(X_LINKED_HET_MALE), "{name}: {text}");
            }
            assert!(
                got.report.contains("0 carrier finding(s)")
                    || got.report.contains("genes): 0 finding(s)"),
                "{name}: {}",
                got.report
            );
        }
    }
}

/// Nothing says how many copies such a call changed, so neither says that it
/// is one, nor what a carrier passes on.
#[test]
fn a_call_with_no_known_genotype_is_never_a_carrier() {
    for sex in [None, Some("female"), Some("male")] {
        for inheritance in ["XL", "XLR", "XLD"] {
            for genotype in ["unknown", ""] {
                let got = said(sex, "carriers", inheritance, genotype);
                let name = format!("{sex:?} {inheritance} {genotype:?}");
                assert!(
                    got.report
                        .contains("genes): 0 finding(s), 1 requiring confirmation"),
                    "{name}: {}",
                    got.report
                );
                assert_eq!(got.count, "0", "{name}");
                assert_eq!(got.level, "review", "{name}");
                assert_eq!(got.title, "OTC: X-linked variant", "{name}");
                for text in [&got.report, &got.page, &got.table] {
                    assert!(text.contains(X_LINKED_UNREAD), "{name}: {text}");
                    assert!(!text.contains(X_LINKED_CARRIER), "{name}: {text}");
                    assert!(!text.contains(X_LINKED_HET_MALE), "{name}: {text}");
                }
                assert!(
                    !got.page.contains("one changed copy"),
                    "{name}: {}",
                    got.page
                );
            }
        }
    }
}

/// An X-linked gene that also has a dominant disorder: a man's one changed
/// copy beside an unchanged one is as unexpected there.
#[test]
fn a_man_reads_the_one_x_note_beside_a_dominant_disorder_too() {
    for genotype in ["het", "heterozygous"] {
        for (sex, note) in [(None, false), (Some("female"), false), (Some("male"), true)] {
            let got = said_of(sex, "carriers", "XL", "XLD", genotype);
            let name = format!("{sex:?} {genotype}");
            assert_eq!(got.count, "0", "{name}");
            assert_eq!(got.level, "review", "{name}");
            assert!(got.page.contains("X-linked dominant"), "{}", got.page);
            for text in [&got.report, &got.page, &got.table] {
                assert_eq!(text.contains(X_LINKED_HET_MALE), note, "{name}: {text}");
                assert!(!text.contains(X_LINKED_CARRIER), "{name}: {text}");
            }
        }
    }
}

/// A saved phase assessment or an open question about the call has a text of
/// its own. After it a man reads the one X note, and a woman what a carrier
/// passes on, as in the report. Nothing else changes.
#[test]
fn a_man_and_a_woman_read_their_x_linked_note_after_an_assessment_or_a_call_question_too() {
    let unphased = r#""clinical_assessment":{"version":6,"outcome":"unphased","witness":["chrX:1000 G>A","chrX:2000 G>A"]}"#;
    let unclear = r#""clinical_assessment":{"version":4,"outcome":"unclear","witness":[]}"#;
    let doubted = r#""call_evidence":"The reads do not settle this call""#;
    for gene in ["OTC", "DMD"] {
        for (inheritance, genotype) in HETS {
            for (more, says) in [
                // A saved pair counts only on a row that says `het`.
                if genotype == "het" {
                    (unphased, "phase not determined")
                } else {
                    (unphased, "result unclear")
                },
                (unclear, "result unclear"),
                (doubted, "do not settle"),
            ] {
                let row = format!(
                    r#"{{"gene":"{gene}","variant":"chrX:1000 G>A","genotype":"{genotype}",
                    "inheritance":"{inheritance}","dominant":"","significance":"Pathogenic","stars":2,
                    "condition":"A made-up condition","low_confidence":false,{more}}}"#
                );
                let name = format!("{gene} {inheritance} {genotype} {more}");
                let [other, woman, man] =
                    [None, Some("female"), Some("male")].map(|sex| said_row(sex, "carriers", &row));
                assert!(other.page.contains(says), "{name}: {}", other.page);
                for (got, note) in [(&woman, X_LINKED_CARRIER), (&man, X_LINKED_HET_MALE)] {
                    assert_eq!(got.page, format!("{} {note}.", other.page), "{name}");
                    assert!(got.report.contains(note), "{name}");
                }
                assert!(!other.page.contains(X_LINKED_CARRIER), "{name}");
                assert_eq!(
                    (&man.level, &man.title),
                    (&woman.level, &woman.title),
                    "{name}"
                );
                for text in [&woman.report, &woman.page] {
                    assert!(!text.contains(X_LINKED_HET_MALE), "{name}: {text}");
                }
            }
        }
    }
}

/// One changed copy is not what a woman has with a change on each copy. Nor is
/// she told of a carrier where the condition is not the list's, or where one
/// changed copy can cause signs by itself.
#[test]
fn a_woman_reads_no_carrier_note_where_the_result_is_not_a_carrier() {
    let doubted = r#""call_evidence":"The reads do not settle this call""#;
    let trans = r#""clinical_assessment":{"version":8,"outcome":"trans","witness":["chrX:1000 G>A","chrX:2000 G>A"]}"#;
    for (dominant, more, says) in [
        ("", trans.to_owned(), "two pathogenic alleles"),
        (
            "",
            r#""carrier_condition_mismatch":true"#.to_owned(),
            "could not be matched",
        ),
        ("XLD", doubted.to_owned(), "do not settle"),
        (
            "",
            format!(r#"{doubted},"clinvar_condition":"Made-up syndrome, autosomal dominant""#),
            "do not settle",
        ),
    ] {
        let row = format!(
            r#"{{"gene":"OTC","variant":"chrX:1000 G>A","genotype":"het",
            "inheritance":"XL","dominant":"{dominant}","significance":"Pathogenic","stars":2,
            "condition":"A made-up condition","low_confidence":false,{more}}}"#
        );
        let [other, woman] = [None, Some("female")].map(|sex| said_row(sex, "carriers", &row));
        assert_eq!(woman.page, other.page, "{more}");
        assert!(!woman.page.contains(X_LINKED_CARRIER), "{more}");
        assert!(woman.page.contains(says), "{more}: {}", woman.page);
    }
}

/// The report and the page's table leave the carrier sentence out as well when
/// both copies are changed or the condition is not the list's. The rest of the
/// row stays, a man's note too, and one changed copy keeps the sentence.
#[test]
fn no_report_calls_two_changed_copies_or_another_condition_a_carrier() {
    const SONS: &str = "gives each son a 1 in 2 chance";
    let trans = r#","clinical_assessment":{"version":8,"outcome":"trans","witness":["chrX:1000 G>A","chrX:2000 G>A"]}"#;
    let mismatch = r#","carrier_condition_mismatch":true"#;
    let held = r#","call_evidence":"The reads do not settle this call""#;
    let row = |inheritance: &str, dominant: &str, more: &str| {
        format!(
            r#"{{"gene":"OTC","variant":"chrX:1000 G>A","genotype":"het",
            "inheritance":"{inheritance}","dominant":"{dominant}","significance":"Pathogenic","stars":2,
            "condition":"A made-up condition","low_confidence":false{more}}}"#
        )
    };
    for sex in [None, Some("female")] {
        for inheritance in ["XL", "XLR"] {
            for dominant in ["", "XLD"] {
                for more in ["", held] {
                    let got = said_row(sex, "carriers", &row(inheritance, dominant, more));
                    for text in [&got.report, &got.table] {
                        assert!(text.contains(SONS), "{sex:?} {dominant} {more}: {text}");
                    }
                }
                for (result, says) in [
                    (trans, "two pathogenic alleles"),
                    (mismatch, "could not be matched"),
                ] {
                    for more in [result.to_owned(), format!("{result}{held}")] {
                        // The collector files both copies changed apart.
                        for filed in ["carriers", "hom_or_hemizygous"] {
                            let got = said_row(sex, filed, &row(inheritance, dominant, &more));
                            assert!(got.report.contains(says), "{more}: {}", got.report);
                            let mode = format!("; {inheritance}");
                            assert!(got.report.contains(&mode), "{more}: {}", got.report);
                            for text in [&got.report, &got.page, &got.table] {
                                assert!(!text.contains(SONS), "{sex:?} {filed} {more}: {text}");
                            }
                        }
                    }
                }
            }
        }
    }
    for more in [trans, mismatch] {
        let got = said_row(Some("male"), "carriers", &row("XL", "", more));
        for text in [&got.report, &got.page, &got.table] {
            assert!(text.contains(X_LINKED_HET_MALE), "{more}: {text}");
        }
    }
}

/// The follow-up of a DMD variant is for a man as much as for a woman.
#[test]
fn a_man_with_a_het_dmd_call_reads_the_follow_up_too() {
    for gene in ["DMD", "OTC"] {
        for (inheritance, genotype) in HETS {
            let row = format!(
                r#"{{"gene":"{gene}","variant":"chrX:1000 G>A","genotype":"{genotype}",
                "inheritance":"{inheritance}","dominant":"","significance":"Pathogenic","stars":2,
                "condition":"A made-up condition","low_confidence":false}}"#
            );
            for sex in [None, Some("female"), Some("male")] {
                let got = said_row(sex, "carriers", &row);
                assert_eq!(
                    got.page.contains("cardiac assessment"),
                    gene == "DMD",
                    "{gene} {sex:?} {inheritance} {genotype}: {}",
                    got.page
                );
                assert_eq!(
                    got.page.contains(X_LINKED_HET_MALE),
                    sex == Some("male"),
                    "{gene} {sex:?} {inheritance} {genotype}: {}",
                    got.page
                );
            }
        }
    }
}
