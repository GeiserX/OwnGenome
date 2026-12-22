//! What the report's Clinical chapter shows is on the live page too, open or
//! closed: the chapter is read from the report's own writers, so a row that a
//! later change moves or adds there is checked without a change here.

mod util;

use og_browser::{Browser, chrome_or_skip, js_str};
use og_render::chapters::{CHAPTERS, writer};
use og_render::model::{Card, Cell, Colour, Inline, Line, Summary};
use og_render::sections::clinical_flags;
use pycompat::json::{Value, dumps, loads};
use std::collections::BTreeSet;

fn get<'a>(v: &'a Value, key: &str) -> &'a Value {
    match v {
        Value::Object(o) => o.get(key).unwrap_or(&Value::Null),
        _ => &Value::Null,
    }
}

fn items(v: &Value) -> &[Value] {
    match v {
        Value::Array(a) => a,
        _ => &[],
    }
}

fn text(v: &Value) -> &str {
    match v {
        Value::Str(t) => t,
        _ => "",
    }
}

/// Every text of `v`, one after another.
fn texts(v: &Value, out: &mut String) {
    match v {
        Value::Str(t) => {
            out.push_str(t);
            out.push('\n');
        }
        Value::Int(n) => out.push_str(&format!("{n}\n")),
        Value::Array(a) => a.iter().for_each(|x| texts(x, out)),
        Value::Object(o) => o.values().for_each(|x| texts(x, out)),
        _ => {}
    }
}

fn cell(c: &Cell) -> String {
    match c {
        Cell::Text(t) | Cell::Badge(t, _) => t.clone(),
        Cell::Sub(a, b) => format!("{a} {b}"),
        Cell::Parts(p) => p.iter().map(inline).collect::<Vec<_>>().join(" "),
        Cell::Viewer(v) => v.clone().unwrap_or_default(),
    }
}

fn inline(i: &Inline) -> String {
    match i {
        Inline::Text(t) | Inline::Badge(t, _) | Inline::Quiet(t) | Inline::Small(t) => t.clone(),
        Inline::Fixed(t) => (*t).to_owned(),
        Inline::Break => " ".to_owned(),
        #[allow(unreachable_patterns)]
        _ => String::new(),
    }
}

/// What a card shows as a result: each table row by its cells, and each
/// other line that names a gene of the summary or a place, or carries a
/// yellow or red badge.
fn results_of(cards: &[Card], genes: &BTreeSet<String>) -> Vec<Vec<String>> {
    let mut out = Vec::new();
    let mut line = |t: &str| {
        let named: Vec<String> = t
            .split(|c: char| !c.is_ascii_alphanumeric())
            .filter(|w| genes.contains(*w))
            .map(str::to_owned)
            .collect();
        if named.is_empty() && !places(t).is_empty() {
            out.push(vec![String::new(), t.to_owned()]);
        }
        out.extend(named.into_iter().map(|gene| vec![gene, t.to_owned()]));
    };
    let mut tables = Vec::new();
    let mut badges = Vec::new();
    for l in cards.iter().flat_map(|c| &c.body) {
        match l {
            Line::Table(t) | Line::Folded(_, t) => tables.extend(
                t.rows
                    .iter()
                    // A link to the reads names no result of its own.
                    .map(|r| {
                        r.iter()
                            .filter(|c| !matches!(c, Cell::Viewer(_)))
                            .map(cell)
                            .collect::<Vec<_>>()
                    })
                    // A locus the step did not look at.
                    .filter(|r| r.get(1).is_none_or(|c| c != "not in output")),
            ),
            Line::Stat(label, Inline::Badge(t, Colour::Red | Colour::Yellow)) => {
                badges.push(vec![t.clone(), label.clone()]);
            }
            Line::Stat(_, v) => line(&inline(v)),
            Line::Note(t) | Line::Para(t) | Line::Warn(t) => line(t),
            Line::List(items) => items.iter().for_each(|t| line(t)),
            _ => {}
        }
    }
    out.extend(tables);
    out.extend(badges);
    out
}

/// Every value of a key `gene` in `v`.
fn genes_of(v: &Value, out: &mut BTreeSet<String>) {
    match v {
        Value::Array(a) => a.iter().for_each(|x| genes_of(x, out)),
        Value::Object(o) => {
            for (key, x) in o {
                match x {
                    Value::Str(t) if key == "gene" => {
                        out.insert(t.clone());
                    }
                    _ => genes_of(x, out),
                }
            }
        }
        _ => {}
    }
}

/// The places in the genome that `t` names.
fn places(t: &str) -> Vec<String> {
    t.split_whitespace()
        .map(|w| w.trim_matches(|c: char| !c.is_ascii_alphanumeric()))
        .filter(|w| {
            w.split_once(':').is_some_and(|(chrom, at)| {
                let chrom = chrom.strip_prefix("chr").unwrap_or(chrom);
                (matches!(chrom, "X" | "Y" | "M" | "MT") || chrom.parse::<u8>().is_ok())
                    && at.starts_with(|c: char| c.is_ascii_digit())
            })
        })
        .map(str::to_owned)
        .collect()
}

/// What names a row: its places in the genome, and its first cell.
fn names(row: &[String]) -> Vec<String> {
    let mut out: Vec<String> = row.iter().flat_map(|c| places(c)).collect();
    out.extend(row.first().filter(|c| !c.is_empty()).cloned());
    out
}

fn words(t: &str) -> String {
    t.replace("**", "")
        .split_whitespace()
        .collect::<Vec<_>>()
        .join(" ")
}

/// The text of the live page: each card it shows, and each finding filed
/// under a card it shows.
fn live(doc: &Value) -> String {
    let mut out = String::new();
    let mut shown = Vec::new();
    for card in items(get(doc, "chapters"))
        .iter()
        .flat_map(|c| items(get(c, "sections")))
    {
        if !matches!(text(get(card, "state")), "missing" | "failed") {
            shown.push(text(get(card, "id")));
            for key in ["headline", "facts", "table", "lines", "widget"] {
                texts(get(card, key), &mut out);
            }
        }
    }
    for f in items(get(doc, "findings")) {
        if shown.contains(&text(get(f, "card"))) {
            for key in ["title", "text", "gene", "detail", "evidence", "viewer"] {
                texts(get(f, key), &mut out);
            }
        }
    }
    words(&out)
}

/// What a line of the chapter's opening block names: a karyotype, a
/// chromosome or a relationship band (`F 1/16`).
fn flag_name(markup: &str) -> String {
    let line = markup.split_once('>').map_or(markup, |(_, t)| t);
    let line = line.split(". See").next().unwrap_or(line);
    line.split(|c: char| c.is_whitespace() || "(),:".contains(c) && c != ',')
        .map(|w| w.trim_end_matches(','))
        .find(|w| w.contains(",X") || w.starts_with("chr") || w.starts_with("1/"))
        .unwrap_or(line)
        .to_owned()
}

/// Each result of the report's Clinical chapter, by its section, with the
/// names the live page lacks.
fn chapter(summary: &Summary, page: &str, doc: &Value) -> Vec<(&'static str, String, Vec<String>)> {
    let clinical = CHAPTERS.iter().find(|c| c.id == "clinical").unwrap();
    let mut genes = BTreeSet::new();
    genes_of(summary.root(), &mut genes);
    let mut out = Vec::new();
    for sec in clinical.sections {
        let part = writer(sec.id).unwrap().1(summary).unwrap();
        for row in results_of(&part.cards, &genes) {
            let gone = names(&row)
                .into_iter()
                .filter(|name| !page.contains(&words(name)))
                // A badge that says only "Yes" has a finding of its section.
                .filter(|name| {
                    name != "Yes"
                        || !items(get(doc, "findings"))
                            .iter()
                            .any(|f| text(get(f, "card")) == sec.id)
                })
                .collect();
            out.push((sec.id, row.join(" | "), gone));
        }
    }
    // The repeats outside the catalog, called or not: the report prints a
    // line and a reading of each.
    for r in items(get(
        get(get(get(summary.root(), "sections"), "expansions"), "data"),
        "readings",
    )) {
        let gone = ["genotype", "reading", "source"]
            .into_iter()
            .map(|key| words(text(get(r, key))))
            .filter(|t| !page.contains(t))
            .collect();
        out.push(("expansions", text(get(r, "locus")).to_owned(), gone));
    }
    let part = clinical_flags::html(summary).unwrap();
    for line in part.cards.iter().flat_map(|c| &c.body) {
        if let Line::Raw(t) = line {
            let gone = Some(flag_name(t)).filter(|name| !page.contains(name));
            out.push((
                clinical_flags::SEC.id,
                t.trim().to_owned(),
                gone.into_iter().collect(),
            ));
        }
    }
    out
}

/// Set `path` of `v` to the JSON `to`.
fn set(v: &mut Value, path: &[&str], to: &str) {
    let mut at = v;
    for key in path {
        let Value::Object(o) = at else {
            panic!("no object at {key}")
        };
        at = o.entry((*key).to_owned()).or_insert(Value::Null);
    }
    *at = loads(to).unwrap();
}

/// The recorded summary of a run with every step, plus the clinical results
/// it lacks: two changed regions, a possible isodisomy, a close relationship
/// band, a named karyotype and a positive MUC1 repeat.
fn everything() -> Value {
    let path = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../../tests/parity/golden/summary-collect/all/all.json"
    );
    let mut v = loads(&std::fs::read_to_string(path).unwrap()).unwrap();
    for (section, key, to) in [
        (
            "parascopy",
            "cn_intervals",
            r#"{"rows": 3, "by_status": {"called": 3}, "changes": [
              {"locus": "22q11.2_DGS_proximal_A-D", "name": "22q11.2 recurrent (DGS) region (proximal, A-D)",
               "chrom": "chr22", "start": "18924717", "end": "21111383", "copies": "1", "expected": "2", "change": "deletion"},
              {"locus": "AZFc_DAZ", "name": "AZFc region (DAZ genes)",
               "chrom": "chrY", "start": "23129354", "end": "25030901", "copies": "0", "expected": "4", "change": "deletion"},
              {"locus": "HBB_619bp_del", "name": "HBB 619 bp deletion",
               "chrom": "chr11", "start": "5225000", "end": "5225619", "copies": "1", "expected": "2", "change": "deletion"}]}"#,
        ),
        (
            "roh",
            "upd_flag",
            r#"{"chrom": "chr15", "mb": 27.0, "share": 0.8, "imprinted": [{"region": "15q11-q13", "maternal_upd": "-", "paternal_upd": "-", "pmid": "37532735"}]}"#,
        ),
        ("roh", "relationship", r#""first cousins (F 1/16)""#),
        ("sex_check", "karyotype", r#""47,XXY""#),
        ("vntyper", "status", r#""positive""#),
    ] {
        set(&mut v, &["sections", section, "data", key], to);
    }
    v
}

fn parsed(v: &Value) -> Summary {
    Summary::parse(&dumps(v, &Default::default()).unwrap()).unwrap()
}

/// Every result the report's Clinical chapter shows is on the live page.
#[test]
fn every_result_of_the_clinical_chapter_is_on_the_live_page() {
    let v = everything();
    let summary = parsed(&v);
    let doc = og_live::results::build("TEST", &v, None).unwrap();
    let all = chapter(&summary, &live(&doc), &doc);
    // Each section must show a result here, or it is not checked.
    let clinical = CHAPTERS.iter().find(|c| c.id == "clinical").unwrap();
    for id in clinical
        .sections
        .iter()
        .map(|sec| sec.id)
        .chain([clinical_flags::SEC.id])
    {
        assert!(all.iter().any(|(sec, ..)| *sec == id), "no result in {id}");
    }
    for locus in ["CFTR", "UGT1A1", "SLC6A4"] {
        assert!(all.iter().any(|(_, row, _)| row == locus), "{locus}");
    }
    let lost: Vec<String> = all
        .iter()
        .filter(|(.., gone)| !gone.is_empty())
        .map(|(sec, row, gone)| format!("{sec}: {gone:?} of: {row}"))
        .collect();
    assert!(
        lost.is_empty(),
        "{} of {} results of the Clinical chapter are not on the live page:\n{}",
        lost.len(),
        all.len(),
        lost.join("\n")
    );
}

/// A changed region is a result to act on, filed with the others and closed
/// by the same rule; the carrier deletion beside it is not one.
#[test]
fn a_changed_region_is_a_result_to_act_on() {
    let doc = og_live::results::build("TEST", &everything(), None).unwrap();
    let found = items(get(&doc, "findings"));
    let region: Vec<&Value> = found
        .iter()
        .filter(|f| text(get(f, "id")).starts_with("region-"))
        .collect();
    assert_eq!(region.len(), 2, "{region:?}");
    for (f, title, said) in [
        (
            region[0],
            "Deletion: 22q11.2 recurrent (DGS) region (proximal, A-D)",
            "chromosomal microarray or MLPA",
        ),
        (
            region[1],
            "Deletion: AZFc region (DAZ genes)",
            "complete AZFc deletion",
        ),
    ] {
        assert_eq!(text(get(f, "level")), "act");
        assert_eq!(text(get(f, "title")), title);
        assert!(text(get(f, "text")).contains(said), "{f:?}");
        assert!(
            text(get(f, "text")).contains("clinical geneticist"),
            "{f:?}"
        );
        let id = get(f, "id");
        // The span a closed page's search and map ask by.
        assert!(
            items(get(get(&doc, "veil"), "spans"))
                .iter()
                .any(|s| items(s).first() == Some(id) && items(s)[2] != Value::Null),
            "{id:?}"
        );
    }
    let acts = found.iter().filter(|f| text(get(f, "level")) == "act");
    let section = get(region[0], "section");
    assert!(acts.clone().count() > 2 && acts.clone().all(|f| get(f, "section") == section));
    // The card gives the rows in full, and points to no chapter of the report.
    let card = items(get(&doc, "chapters"))
        .iter()
        .flat_map(|c| items(get(c, "sections")))
        .find(|c| text(get(c, "id")) == "paralogs")
        .unwrap();
    let mut lines = String::new();
    texts(get(card, "lines"), &mut lines);
    assert!(
        lines.contains("Deletion: AZFc region (DAZ genes)"),
        "{lines}"
    );
    assert!(
        !lines.contains("see Clinical, Structural variants"),
        "{lines}"
    );
}

/// A row of the region table that cannot be read costs that row only,
/// wherever it stands: the good ones stay results to act on, the bad
/// ones are one more, which gives their number, and the card keeps its
/// attention mark.
#[test]
fn an_unreadable_region_row_costs_that_row_only() {
    let good = r#"{"name":"22q11.2 region","locus":"22q11.2_AD","change":"deletion","copies":"1","expected":"2","chrom":"chr22","start":"18900000","end":"21500000"}"#;
    let carrier = r#"{"name":"GJB6","locus":"GJB6_D13S1830","change":"deletion","copies":"1","expected":"2"}"#;
    let build = |changes: &str| {
        let raw = format!(
            r#"{{"sample":"S","sections":{{"parascopy":{{"state":"ok","step":"35","data":{{"cn_intervals":{{"changes":{changes}}}}}}},
              "paralogs":{{"state":"ok","step":"35b","data":{{"genes":[{{"gene":"PMS2","status":"called","copy_number":"2"}}]}}}}}}}}"#
        );
        let doc = og_live::results::build("S", &loads(&raw).unwrap(), None).unwrap();
        let ids = |level: &str| -> Vec<String> {
            items(get(&doc, "findings"))
                .iter()
                .filter(|f| text(get(f, "card")) == "paralogs" && text(get(f, "level")) == level)
                .map(|f| text(get(f, "title")).to_owned())
                .collect()
        };
        let card = items(get(&doc, "chapters"))
            .iter()
            .flat_map(|c| items(get(c, "sections")))
            .find(|c| text(get(c, "id")) == "paralogs")
            .expect("the card is on the page")
            .clone();
        (ids("act"), card)
    };
    let whole = "A row of this section could not be read";
    let one = "1 row of this section could not be read";
    let two = "2 rows of this section could not be read";
    let region = "Deletion: 22q11.2 region";
    for bad in ["7", "null", r#"{"name":"no locus"}"#] {
        for (changes, want) in [
            (format!("[{bad},{good}]"), vec![one, region]),
            (format!("[{good},{bad}]"), vec![region, one]),
            (format!("[{carrier},{bad},{good},{bad}]"), vec![region, two]),
            (format!("[{bad}]"), vec![one]),
        ] {
            let (mut found, card) = build(&changes);
            let mut want: Vec<String> = want.into_iter().map(str::to_owned).collect();
            found.sort();
            want.sort();
            assert_eq!(found, want, "{changes}");
            assert_eq!(get(&card, "attention"), &Value::Bool(true), "{changes}");
            let mut shown = String::new();
            texts(&card, &mut shown);
            assert!(!shown.contains("could not be drawn"), "{changes}: {shown}");
            assert_eq!(shown.contains(region), changes.contains(good), "{shown}");
            assert_eq!(
                shown.contains("Deletion: GJB6"),
                changes.contains(carrier),
                "{shown}"
            );
            assert!(
                shown.contains("could not be read and"),
                "{changes}: {shown}"
            );
        }
    }
    let (found, card) = build(r#"{"a":1}"#);
    assert_eq!(found, [whole]);
    assert_eq!(get(&card, "attention"), &Value::Bool(true));
    // The report cannot draw these rows either: the card does not promise it.
    let mut shown = String::new();
    texts(&card, &mut shown);
    assert!(shown.contains("could not be drawn"), "{shown}");
    assert!(shown.contains("run step 35 again"), "{shown}");
    assert!(!shown.contains("the report shows the section"), "{shown}");
    // A carrier allele alone is not about the person's own health.
    let (found, card) = build(&format!("[{carrier}]"));
    assert!(found.is_empty(), "{found:?}");
    assert_eq!(get(&card, "attention"), &Value::Bool(false));
}

/// The same rows on the page itself. An adult reads the deletion and the
/// number of rows that could not be read. A child's page stays closed, and
/// says neither before its results are opened.
#[test]
fn an_unreadable_region_row_shows_on_an_adults_page_and_not_on_a_closed_one() {
    let Some(chrome) = chrome_or_skip("load the live report of an adult and a child") else {
        return;
    };
    let good = r#"{"name":"22q11.2 region","locus":"22q11.2_AD","change":"deletion","copies":"1","expected":"2","chrom":"chr22","start":"18900000","end":"21500000"}"#;
    let w = util::Work::new("region-rows");
    // Two finished runs with nothing but a summary: one of nobody's child, and one
    // that a family lists with its parents.
    let (adult, child) = ("DEMO-006", "DEMO-003");
    util::write(
        &w.root().join("DEMO-FAMILY/members.tsv"),
        "sample\tsex\tfather\tmother\tpartner\tin_pedigree\tsequenced\n\
         DEMO-003\tfemale\tDEMO-004\tDEMO-005\t\tyes\tyes\n\
         DEMO-004\tmale\t\t\tDEMO-005\tyes\tno\n\
         DEMO-005\tfemale\t\t\tDEMO-004\tyes\tno\n",
    );
    let mut c = util::config(&w);
    c.results = Some(og_live::results::FNS);
    let srv = util::start(c);
    let mut b = Browser::launch(&chrome, &w.dir.join("chrome")).unwrap();
    for (changes, line, rows) in [
        (
            format!("[7,{good}]"),
            "1 row of this section could not be read",
            1,
        ),
        (
            format!("[{good},7]"),
            "1 row of this section could not be read",
            1,
        ),
        (
            format!("[7,{good},null]"),
            "2 rows of this section could not be read",
            2,
        ),
    ] {
        let summary = format!(
            r#"{{"databases":{{}},"sections":{{"parascopy":{{"state":"ok","step":"35","data":{{"cn_intervals":{{"changes":{changes}}}}}}}}}}}"#
        );
        for run in [adult, child] {
            util::write(&w.root().join(run).join("summary.json"), &summary);
            util::write(
                &w.root().join(run).join("logs/run_status.tsv"),
                "meta\tstarted_epoch\t1767347940\nmeta\tfinished_epoch\t1767351540\nstep\t35\tok\t1767351500\n",
            );
        }
        let mut open = |run: &str, ready: &str| -> String {
            b.go("about:blank").unwrap();
            b.go(&format!("http://127.0.0.1:{}/runs/{run}/", srv.port()))
                .unwrap();
            let ready = format!(
                "document.documentElement.dataset.pgpStatus === 'ready' && {ready} && document.documentElement.outerHTML"
            );
            let html = b.wait(&ready, std::time::Duration::from_secs(30));
            let Some(Value::Str(html)) = html else {
                let shown = b.eval("document.body.innerText.slice(0, 1500)");
                panic!("{run} did not load: {:?} {shown:?}", b.page_errors());
            };
            html
        };
        let read = open(
            adult,
            &format!("document.body.textContent.includes({})", js_str(line)),
        );
        assert!(read.contains("Deletion: 22q11.2 region"), "{changes}");
        let closed = open(
            child,
            "document.documentElement.dataset.pgpGated === 'true'",
        );
        assert!(closed.contains("Results about a child"), "{closed}");
        assert!(closed.contains("2 results to act on"), "{rows}: {closed}");
        for word in ["22q11", "eletion", "could not be read", "of this section"] {
            assert!(!closed.contains(word), "{word}: {closed}");
        }
    }
}
