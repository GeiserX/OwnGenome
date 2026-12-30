//! Step 39's FXN rows that the counts alone would hide reach the live
//! couple card: unresolved-only calls, listed for review and not counted
//! as a change, and a one-partner row whose other partner has no FXN
//! estimate.
use og_summary::collect::{Group, Input, post};
use pycompat::json::{Dump, Value, dumps};
use std::{fs, path::Path};

const REPO: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../../..");

const HEADER: &str = "gene\tinheritance\tlists\tcondition\tresult\toffspring_risk\tpartner_a\tfindings_a\tpartner_b\tfindings_b\texplanation\tgenotype_model\n";

/// B's live results, from B's copy of the couple table.
fn live(name: &str, table: &str) -> Value {
    let top = std::env::temp_dir().join(format!("og-live-{name}-{}", std::process::id()));
    let _ = fs::remove_dir_all(&top);
    // A results folder of its own: the folders beside a sample decide on its family results.
    let root = top.join("B");
    let file = root.join("couple/B_couple_carrier.tsv");
    fs::create_dir_all(file.parent().unwrap()).unwrap();
    fs::write(&file, table).unwrap();
    let repo = Path::new(REPO);
    let summary = post::collect(&Input {
        sample: "B".into(),
        sample_dir: root.display().to_string(),
        declared_sex: None,
        assets: repo.join("assets").display().to_string(),
        group: Group::All,
        tables: repo.join("bin").display().to_string(),
    })
    .unwrap();
    let live = og_live::results::build("B", &summary, None).unwrap();
    let _ = fs::remove_dir_all(&top);
    live
}

/// The couple card and the findings as JSON, apart: what one shows is not
/// read through the other.
fn card_and_findings(live: &Value) -> (String, String) {
    let Some(Value::Array(chapters)) = field(live, "chapters") else {
        panic!("no chapters")
    };
    let card = chapters
        .iter()
        .filter_map(|c| match field(c, "sections") {
            Some(Value::Array(s)) => Some(s),
            _ => None,
        })
        .flatten()
        .find(|c| matches!(field(c, "id"), Some(Value::Str(id)) if id == "couple"))
        .expect("a couple card");
    (
        dumps(card, &Dump::default()).unwrap(),
        dumps(field(live, "findings").unwrap(), &Dump::default()).unwrap(),
    )
}

/// `v[k]` of an object.
fn field<'a>(v: &'a Value, k: &str) -> Option<&'a Value> {
    match v {
        Value::Object(o) => o.get(k),
        _ => None,
    }
}

fn has(what: &str, json: &str, want: &[&str]) {
    for w in want {
        assert!(json.contains(w), "{w:?} not in the {what} {json}");
    }
}

#[test]
fn the_live_couple_card_lists_unresolved_only_fxn_calls_for_review() {
    let why = "The FXN call of A and B is unresolved: no allele has the evidence to count as changed, so it is neither counted as a change nor ruled out; a clinical test resolves it.";
    let live = live(
        "couple-fxn-unresolved",
        &format!(
            "{HEADER}FXN\t.\tACMG\tCondition-specific review\tunresolved\tcondition-specific review\tA\ta-unresolved\t\
             B\tb-unresolved\t{why}\t.\n"
        ),
    );
    let (card, findings) = card_and_findings(&live);
    has(
        "card",
        &card,
        &[
            "Unresolved, not counted as a change",
            &format!("FXN, unresolved, not counted as a change: {why}"),
            r#"["Genes with unresolved findings, not counted as a change", "1"]"#,
        ],
    );
    has(
        "findings",
        &findings,
        &[why, "Unresolved finding in FXN, not counted as a change"],
    );
    // Both partners called: no gap on any surface.
    assert!(!card.contains("not fully assessed"), "{card}");
    assert!(!findings.contains("not fully assessed"), "{findings}");
    assert!(
        !findings.contains("Both partners have findings in FXN"),
        "{findings}"
    );
}

#[test]
fn the_live_couple_card_lists_a_one_partner_fxn_row_whose_partner_was_not_called() {
    let gap = "FXN was not fully assessed for B: no FXN record in the ExpansionHunter VCF (step 09). This is not \
               evidence that B carries no FXN change; a change there could make this a shared gene.";
    let live = live(
        "couple-fxn-gap",
        &format!(
            "{HEADER}FXN\tAR\tACMG\tFriedreich ataxia\tone_partner\tone partner with a finding; the other partner \
             not fully assessed\tA\ta-expansion\tB\t.\tA has a finding for Friedreich ataxia. {gap}\t.\n\
             GJB2\tAR\tACMG\tGJB2 disease\tone_partner\tone partner with a finding\tA\ta-only\tB\t.\tx\t.\n"
        ),
    );
    let (card, findings) = card_and_findings(&live);
    has(
        "card",
        &card,
        &[
            "One partner, the other not fully assessed",
            &format!(
                "FXN, one partner, the other not fully assessed: A has a finding for Friedreich ataxia. {gap}"
            ),
            r#"["Genes with findings in one partner", "1"]"#,
            r#"["Genes with findings in one partner, the other not fully assessed", "1"]"#,
        ],
    );
    has(
        "findings",
        &findings,
        &[
            gap,
            "One partner has a finding in FXN, the other was not fully assessed",
        ],
    );
    assert!(
        !findings.contains("One partner has a finding in GJB2"),
        "{findings}"
    );
}

/// An unresolved FXN call in A beside a B with no FXN estimate: the card
/// and the finding each give the gap (the control without a gap is the
/// first test).
#[test]
fn the_live_couple_card_gives_the_partner_gap_of_an_unresolved_fxn_row() {
    let gap = "FXN was not fully assessed for B: no FXN record in the ExpansionHunter VCF (step 09). This is not \
               evidence that B carries no FXN change; a change there could make this a shared gene.";
    let live = live(
        "couple-fxn-unresolved-gap",
        &format!(
            "{HEADER}FXN\t.\tACMG\tCondition-specific review\tunresolved\tcondition-specific review; the other \
             partner not fully assessed\tA\ta-unresolved\tB\t.\tThe FXN call of A is unresolved. {gap}\t.\n"
        ),
    );
    let (card, findings) = card_and_findings(&live);
    has(
        "card",
        &card,
        &[&format!(
            "FXN, unresolved, not counted as a change: The FXN call of A is unresolved. {gap}"
        )],
    );
    has("findings", &findings, &[gap]);
}

/// The couple headline of B's summary, from B's copy of the couple table.
fn couple_headline(name: &str, table: &str) -> String {
    let top = std::env::temp_dir().join(format!("og-live-{name}-{}", std::process::id()));
    let _ = fs::remove_dir_all(&top);
    // A results folder of its own: the folders beside a sample decide on its family results.
    let root = top.join("B");
    let file = root.join("couple/B_couple_carrier.tsv");
    fs::create_dir_all(file.parent().unwrap()).unwrap();
    fs::write(&file, table).unwrap();
    let repo = Path::new(REPO);
    let value = post::collect(&Input {
        sample: "B".into(),
        sample_dir: root.display().to_string(),
        declared_sex: None,
        assets: repo.join("assets").display().to_string(),
        group: Group::All,
        tables: repo.join("bin").display().to_string(),
    })
    .unwrap();
    let _ = fs::remove_dir_all(&top);
    let summary =
        og_render::model::Summary::parse(&dumps(&value, &Dump::default()).unwrap()).unwrap();
    let section = field(field(&value, "sections").unwrap(), "couple").unwrap();
    og_live::state::headline("couple", Some(section), &summary)
        .expect("a couple headline")
        .0
}

/// The activity wire's line for each headline: assets/live/live.js's own
/// `sentence()`, run in node. `None` when node is not on the PATH (outside
/// CI only).
fn wire(headlines: &[String]) -> Option<Vec<String>> {
    if std::process::Command::new("node")
        .arg("--version")
        .output()
        .is_err()
    {
        assert!(
            std::env::var_os("CI").is_none(),
            "node is not on the PATH, and CI needs it for this check"
        );
        eprintln!("note: node is not on the PATH, so the wire's sentence() is not run");
        return None;
    }
    let prog = "const src=require('fs').readFileSync(process.argv[1],'utf8');\
        const v=/var WIRE_SHOWN = \\d+, WIRE_CHARS = \\d+;/.exec(src);\
        const f=/function sentence\\(t\\) \\{[\\s\\S]*?\\n  \\}/.exec(src);\
        if(!v||!f){console.error('no sentence() in live.js');process.exit(2);}\
        const sentence=new Function(v[0]+f[0]+'; return sentence;')();\
        console.log(JSON.stringify(JSON.parse(process.argv[2]).map(sentence)));";
    let list = Value::Array(headlines.iter().map(|h| Value::Str(h.clone())).collect());
    let out = std::process::Command::new("node")
        .args(["-e", prog, &format!("{REPO}/assets/live/live.js")])
        .arg(dumps(&list, &Dump::default()).unwrap())
        .output()
        .expect("node runs");
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let Value::Array(got) =
        pycompat::json::loads(String::from_utf8(out.stdout).unwrap().trim()).unwrap()
    else {
        panic!("node gave no list")
    };
    Some(
        got.into_iter()
            .map(|v| match v {
                Value::Str(s) => s,
                other => panic!("{other:?}"),
            })
            .collect(),
    )
}

/// The activity wire shows a headline's first sentence only: a gene whose
/// other partner was not fully assessed, or one with unresolved findings
/// only, is that sentence, not "Partner: A." alone. A fully assessed
/// couple (the control) keeps the partner first and no warning.
#[test]
fn the_activity_wire_says_a_partner_gap_or_an_unresolved_gene_first() {
    let gap =
        "FXN was not fully assessed for B: no FXN record in the ExpansionHunter VCF (step 09).";
    let gjb2 = "GJB2\tAR\tACMG\tGJB2 disease\tone_partner\tone partner with a finding\tA\ta-only\tB\t.\tx\t.\n";
    let heads = [
        couple_headline(
            "wire-gap",
            &format!(
                "{HEADER}FXN\tAR\tACMG\tFriedreich ataxia\tone_partner\tone partner with a finding; the other \
                 partner not fully assessed\tA\ta-expansion\tB\t.\tA has a finding. {gap}\t.\n{gjb2}"
            ),
        ),
        couple_headline(
            "wire-unresolved",
            &format!(
                "{HEADER}FXN\t.\tACMG\tCondition-specific review\tunresolved\tcondition-specific review\tA\t\
                 a-unresolved\tB\tb-unresolved\tThe FXN call of A and B is unresolved.\t.\n"
            ),
        ),
        couple_headline("wire-plain", &format!("{HEADER}{gjb2}")),
    ];
    assert!(heads[2].starts_with("Partner: A."), "{}", heads[2]);
    let Some(lines) = wire(&heads) else { return };
    assert_eq!(
        lines,
        [
            "Review: 1 gene where the other partner was not fully assessed.",
            "Review: 1 gene with unresolved findings, not counted as a change.",
            "Partner: A.",
        ],
        "{heads:?}"
    );
}

#[test]
fn the_activity_wire_counts_a_gap_on_an_unresolved_row_too() {
    let mut headlines = Vec::new();
    for (label, tail, other) in [
        (
            "combined",
            "; the other partner not fully assessed",
            "FXN was not fully assessed for B",
        ),
        ("assessed", "", ""),
    ] {
        let row = format!(
            "{HEADER}FXN\t.\tACMG\tCondition-specific review\tunresolved\tcondition-specific review{tail}\tA\ta-unresolved\tB\t.\tThe FXN call of A is unresolved. {other}\t.\n"
        );
        let h = couple_headline(label, &row);
        assert!(h.contains("only one partner carries a change: 0"));
        headlines.push(h);
    }
    let Some(lines) = wire(&headlines) else {
        return;
    };
    assert_eq!(
        lines,
        [
            "Review: 1 gene where the other partner was not fully assessed and 1 gene with unresolved findings, not counted as a change.",
            "Review: 1 gene with unresolved findings, not counted as a change.",
        ]
    );
}
