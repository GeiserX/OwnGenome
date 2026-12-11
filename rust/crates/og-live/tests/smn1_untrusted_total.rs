//! An SMN1 psCN that Parascopy reads on an SMN1+SMN2 total it did not trust
//! (agCN LowQual) is no copy number: the live card and its widget say why,
//! the journal makes no Parascopy carrier finding from it, and a Paraphase
//! call of one SMN1 copy still makes its own finding.
use og_summary::collect::{Group, Input, collect};
use pycompat::json::{Value, dumps};
use std::{fs, path::PathBuf};

const PARASCOPY_HEAD: &str = "chrom\tstart\tend\tlocus\tagCN_filter\tagCN\tagCN_qual\tpsCN_filter\tpsCN\tpsCN_qual\thomologous_regions\n";
const UNCERTAIN: &str = "the total copy number it rests on is uncertain";
const CARRIER: &str = "Spinal muscular atrophy carrier (SMN1)";

struct Scratch(PathBuf);

impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn get<'a>(v: &'a Value, path: &[&str]) -> &'a Value {
    path.iter().fold(v, |node, key| match node {
        Value::Object(o) => o.get(*key).unwrap_or(&Value::Null),
        _ => &Value::Null,
    })
}

fn list(v: &Value) -> &[Value] {
    match v {
        Value::Array(items) => items,
        _ => &[],
    }
}

fn text(v: &Value) -> String {
    match v {
        Value::Str(s) => s.clone(),
        other => dumps(other, &Default::default()).unwrap(),
    }
}

/// The live results of sample S, with Parascopy's one-copy psCN on an
/// untrusted total and, when given, Paraphase's SMN1 copy number.
fn live(name: &str, paraphase: Option<&str>) -> Value {
    let root = std::env::temp_dir().join(format!("og-smn1-agcn-{}-{name}", std::process::id()));
    let _scratch = Scratch(root.clone());
    let paralogs = root.join("S/paralogs");
    fs::create_dir_all(&paralogs).unwrap();
    fs::write(
        paralogs.join("S_smn_copy_number.tsv"),
        format!(
            "{PARASCOPY_HEAD}chr5\t70925000\t70953000\tSMN1\tLowQual\t3\t12\tPASS\t1,2\t45,40\tchr5:70049000-70077000:-\n"
        ),
    )
    .unwrap();
    if let Some(cn) = paraphase {
        fs::write(
            paralogs.join("S_paraphase_copy_number.tsv"),
            format!(
                "region\tgene\tcopy_number\tstatus\tdetail\ttotal_cn\tregion_depth\tgenome_depth\n\
                 smn1\tSMN1\t{cn}\tcalled\t.\t3\t120\t31.5\n"
            ),
        )
        .unwrap();
    }
    let summary = collect(&Input {
        sample: "S".into(),
        sample_dir: root.join("S").to_string_lossy().into_owned(),
        declared_sex: None,
        assets: concat!(env!("CARGO_MANIFEST_DIR"), "/../../../assets").into(),
        group: Group::C,
        tables: concat!(env!("CARGO_MANIFEST_DIR"), "/../../../bin").into(),
    })
    .unwrap()
    .to_json();
    let parascopy = get(&summary, &["sections", "parascopy", "data", "smn1"]);
    assert_eq!(get(parascopy, &["cn"]), &Value::Null, "{parascopy:?}");
    og_live::results::build("S", &summary, None).unwrap()
}

fn paralogs_card(doc: &Value) -> &Value {
    list(get(doc, &["chapters"]))
        .iter()
        .flat_map(|chapter| list(get(chapter, &["sections"])))
        .find(|card| text(get(card, &["id"])) == "paralogs")
        .expect("a paralogs card")
}

/// The evidence of each SMN1 carrier finding.
fn carrier_findings(doc: &Value) -> Vec<String> {
    list(get(doc, &["findings"]))
        .iter()
        .filter(|f| text(get(f, &["title"])) == CARRIER)
        .map(|f| text(get(f, &["evidence"])))
        .collect()
}

#[test]
fn a_live_smn1_pscn_on_an_untrusted_total_is_uncertain_and_no_carrier() {
    let doc = live("parascopy", None);
    let card = paralogs_card(&doc);
    let lines = list(get(card, &["lines"]));
    assert!(
        lines.iter().any(|l| text(l).contains(UNCERTAIN)),
        "the card says why SMN1 is not resolved: {lines:?}"
    );
    let dot = list(get(card, &["widget", "genes"]))
        .iter()
        .find(|g| text(get(g, &["gene"])) == "SMN1 (Parascopy)")
        .expect("the Parascopy SMN1 dot");
    assert_eq!(get(dot, &["copies"]), &Value::Null, "{dot:?}");
    assert!(text(get(dot, &["status"])).contains(UNCERTAIN), "{dot:?}");
    assert_eq!(
        carrier_findings(&doc),
        Vec::<String>::new(),
        "no carrier finding from an untrusted Parascopy psCN"
    );
}

#[test]
fn a_paraphase_single_smn1_copy_keeps_its_carrier_finding_beside_it() {
    let doc = live("paraphase", Some("1"));
    let found = carrier_findings(&doc);
    assert_eq!(found.len(), 1, "{found:?}");
    assert!(
        found[0].contains(r#"["Called by", "Paraphase"]"#),
        "{found:?}"
    );
    let lines = list(get(paralogs_card(&doc), &["lines"]));
    assert!(
        lines.iter().any(|l| text(l).contains(UNCERTAIN)),
        "{lines:?}"
    );
}
