//! The veil tags on a synthetic person (`tests/data/facts`): an act finding
//! with a position, a second one beside it, a gene-only act finding, and
//! the APOE result an adult's page keeps behind its warning, with rows of a
//! source layer over and beside each. Every row over a closable finding
//! carries its id, and no row beside one does.

use og_map::facts::{self, Findings};
use og_map::findings::{self, Placed};
use og_map::reference::{Reference, chrom_index};
use og_map::veil::{self, Span};
use std::fs;
use std::path::{Path, PathBuf};

fn data() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/facts")
}

fn assets() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../../assets")
}

/// A GENOME_DIR with the synthetic run and the public GENCODE slice.
pub fn genome_dir(name: &str) -> PathBuf {
    let root = std::env::temp_dir().join(format!("og-map-{name}-{}", std::process::id()));
    let _ = fs::remove_dir_all(&root);
    fs::create_dir_all(root.join("DEMO-005")).unwrap();
    fs::create_dir_all(root.join("reference")).unwrap();
    fs::copy(
        data().join("DEMO-005/DEMO-005_sex_check.tsv"),
        root.join("DEMO-005/DEMO-005_sex_check.tsv"),
    )
    .unwrap();
    let slice = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../../tests/fixtures/map/gencode-slice/reference");
    for f in ["gencode.v50.basic.genes.gtf", "gencode.v50.basic.exons.bed"] {
        fs::copy(slice.join(f), root.join("reference").join(f)).unwrap();
    }
    root
}

struct Row {
    chrom: usize,
    s: u64,
    e: u64,
    want: Option<String>,
}

impl Span for Row {
    fn chrom(&self) -> usize {
        self.chrom
    }
    fn span(&self) -> (u64, u64) {
        (self.s, self.e)
    }
}

fn rows() -> Vec<Row> {
    fs::read_to_string(data().join("rows.tsv"))
        .unwrap()
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            Row {
                chrom: chrom_index(f[0]).unwrap(),
                s: f[1].parse().unwrap(),
                e: f[2].parse().unwrap(),
                want: (f[3] != "-").then(|| f[3].to_owned()),
            }
        })
        .collect()
}

fn placed(root: &Path, reference: &Reference) -> Placed {
    let stdin = fs::read(data().join("DEMO-005.json")).unwrap();
    let f = facts::parse(&stdin).unwrap();
    assert!(matches!(f.findings, Findings::Read(_)));
    findings::read(&f, root, "DEMO-005", reference, f.sex)
}

#[test]
fn every_row_over_a_closable_finding_carries_its_id() {
    let root = genome_dir("veil");
    let reference = Reference::load(&assets()).unwrap();
    let p = placed(&root, &reference);

    // The gated APOE first, then the three act findings with a place in
    // the page's order. The act finding with no place veils nothing and is
    // not listed.
    assert_eq!(
        p.veil.ids,
        [
            "apoe",
            "sf-brca2-c-1a-g",
            "cpsr-brca2-c-2c-t",
            "two-hits-cftr"
        ]
    );

    let rows = rows();
    assert_eq!(rows.len(), 11);
    let tags = p.veil.tags(&rows);
    for (r, t) in rows.iter().zip(&tags) {
        let got = t.map(|k| p.veil.ids[k as usize].as_str());
        assert_eq!(
            got,
            r.want.as_deref(),
            "row {}:{}-{}",
            og_map::reference::CHROMS[r.chrom],
            r.s,
            r.e
        );
    }

    assert_eq!(veil::untagged(&tags), 5);

    fs::remove_dir_all(&root).unwrap();
}

#[test]
fn a_review_finding_that_closes_with_act_is_veiled_and_stays_review() {
    // An unconfirmed class 5 deletion is Review, but its page closes it with
    // the act results: it veils its span, is in no count, and the document
    // carries the flag beside its own level.
    let root = genome_dir("close-with-act");
    let build = |flag: &str| {
        let stdin = format!(
            r#"{{"results":{{"findings":[
                {{"id":"sv-del","level":"review","title":"Class 5 deletion",
                  "viewer":"chr2:1001-2000","evidence":[]{flag}}},
                {{"id":"clinvar-in-it","level":"review","title":"Open change",
                  "viewer":"chr2:1500","evidence":[]}},
                {{"id":"no-place","level":"review","title":"No place"{flag}}}]}}}}"#
        );
        let req = og_map::Request {
            root: &root,
            run: "DEMO-005",
            assets: &assets(),
            made_by: "test",
            stdin: stdin.as_bytes(),
        };
        let m = og_map::build_person(&req).unwrap();
        let doc = og_map::doc::to_value(&m);
        let at = |path: &[&str]| {
            path.iter().fold(&doc, |v, k| match v {
                pycompat::json::Value::Object(o) => &o[*k],
                _ => panic!("not an object at {k}"),
            })
        };
        let text = |path: &[&str]| pycompat::json::dumps(at(path), &Default::default()).unwrap();
        [
            text(&["dict", "veil"]),
            text(&["per", "DEMO-005", "findings", "level"]),
            text(&["per", "DEMO-005", "findings", "close_with_act"]),
            text(&["per", "DEMO-005", "findings", "veil"]),
            text(&["layers", "findings", "totals"]),
        ]
    };
    let closed = build(r#","close_with_act":true"#);
    // Without the flag, or with one that is not true, the same rows are open.
    let open = [build(""), build(r#","close_with_act":"yes""#)];
    fs::remove_dir_all(&root).unwrap();
    assert_eq!(
        closed,
        [
            r#"["sv-del"]"#,
            r#"["review", "review"]"#,
            "[true, false]",
            "[0, 0]",
            r#"{"all": 0, "kept": 0}"#,
        ]
    );
    for o in open {
        assert_eq!(
            o,
            [
                "[]",
                r#"["review", "review"]"#,
                "[false, false]",
                "[-1, -1]",
                r#"{"all": 3, "kept": 2}"#,
            ]
        );
    }
}

#[test]
fn apoe_is_closable_on_an_adult_page() {
    // DEMO-005 is an adult with no family: nothing about the page closes
    // its act findings, but the APOE result is still tagged, because the
    // page keeps it behind its warning on every page.
    let root = genome_dir("apoe");
    let reference = Reference::load(&assets()).unwrap();
    let p = placed(&root, &reference);
    let apoe = p
        .rows
        .iter()
        .find(|r| r.finding.id == "apoe")
        .expect("APOE is on the map");
    assert!(veil::closable(&apoe.finding));
    assert_eq!(apoe.finding.gate.as_deref(), Some("apoe"));
    // On the APOE gene of the slice (GTF 44903787-44909396).
    assert_eq!(
        (og_map::reference::CHROMS[apoe.chrom], apoe.s, apoe.e),
        ("chr19", 44_903_786, 44_909_396)
    );
    assert_eq!(apoe.zyg, "unknown");
    assert_eq!(p.veil.tag(apoe.chrom, (44_905_000, 44_905_001)), Some(0));
    fs::remove_dir_all(&root).unwrap();
}
