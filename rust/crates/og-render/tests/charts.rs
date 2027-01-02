//! The report's charts (og report charts), on the invented sections of
//! tests/fixtures/report_charts/sections.json and on changed copies of them.
//! Checks 1 to 6 moved here from tests/test_report_charts.py; each check
//! runs on a broken input too and must catch it. The HTML report's chart
//! placement (old check 7) and the two-render check (old check 8) are in
//! og-live's tests/demo.rs (`charts_contract`).
//!
//! 1. ClinVar: one bar per star 4 to 0 with the by_stars count, then a grey
//!    bar with the low-confidence count; no green; with no hit a grey frame
//!    says that no hit is not an all-clear. A hit past the 50-row table links
//!    to the section.
//! 2. PRS: no strip without a panel, only the report's note; with a panel a
//!    score with no percentile, or one of the other sex, says "no
//!    percentile" and gets no dot.
//! 3. Fine-grained ancestry: the groups are the ones the report lists, and
//!    each dot lies inside its range line.
//! 4. Genome: an unreadable run of homozygosity stops the chart; a run under
//!    5 Mb is not drawn; hits on chrM and on alt contigs, SVs and MoChA calls
//!    with no place are counted in not_drawn; every mark is drawn inside its
//!    chromosome's outline.
//! 5. Mito: one dot per heteroplasmic site, the poly-C call marked apart.
//! 6. Every caveat is the report's own, and no caveat sentence is written in
//!    the charts' source.
//! 7. The charts JSON is what bin/report_charts.py wrote, byte for byte, on
//!    the fixture and its changed copies (frozen as hashes of the oracle's
//!    files), the same on every run, and the report paths write it.

use std::path::{Path, PathBuf};

use og_render::charts::{
    self, GRCH38, Kind, Mark, MarkKind, Spec, build, chrom_len, draw, figure, json,
};
use og_render::model::Summary;
use og_render::notes;
use og_render::sections::{ancestry_fine, prs};
use pycompat::json::{Dump, Value, dumps, loads};

const GREENS: [&str; 5] = ["#d5f5e3", "#1d3b2a", "#8ee0ae", "#196f3d", "green"];

fn repo() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../..")
}

/// The fixture as a summary value: sample S, a fixed clock and its sections.
fn fixture() -> Value {
    let text =
        std::fs::read_to_string(repo().join("tests/fixtures/report_charts/sections.json")).unwrap();
    let f = loads(&text).unwrap();
    let Value::Object(o) = f else { panic!() };
    let mut s = indexmap::IndexMap::new();
    s.insert("sample".to_owned(), Value::Str("S".into()));
    s.insert(
        "generated_utc".to_owned(),
        Value::Str("2026-01-01 00:00 UTC".into()),
    );
    s.insert("sections".to_owned(), o["sections"].clone());
    Value::Object(s)
}

/// `v[a][b]...` for changing a copy.
fn at<'a>(v: &'a mut Value, path: &[&str]) -> &'a mut Value {
    path.iter().fold(v, |v, k| match v {
        Value::Object(o) => o.get_mut(*k).unwrap_or_else(|| panic!("no {k}")),
        Value::Array(a) => &mut a[k.parse::<usize>().unwrap()],
        _ => panic!("{k}: not a container"),
    })
}

fn set(v: &mut Value, path: &[&str], x: &str) {
    let (last, head) = path.split_last().unwrap();
    let Value::Object(o) = at(v, head) else {
        panic!()
    };
    o.insert((*last).to_owned(), loads(x).unwrap());
}

fn summary(v: &Value) -> Summary {
    Summary::parse(&dumps(v, &Dump::default()).unwrap()).unwrap()
}

fn charts_of(v: &Value) -> Vec<Spec> {
    build(&summary(v)).expect("the charts")
}

fn chart(v: &Value, id: &str) -> Spec {
    charts_of(v)
        .into_iter()
        .find(|c| c.id == id)
        .unwrap_or_else(|| panic!("no chart {id}"))
}

fn data<'a>(v: &'a Value, sec: &str) -> &'a Value {
    let Value::Object(o) = v else { panic!() };
    let Value::Object(s) = &o["sections"] else {
        panic!()
    };
    let Value::Object(x) = &s[sec] else { panic!() };
    &x["data"]
}

fn int(v: &Value) -> f64 {
    match v {
        Value::Int(i) => *i as f64,
        Value::Float(x) => *x,
        Value::Str(s) => s.parse().unwrap(),
        _ => panic!("{v:?}"),
    }
}

fn num(v: &Value) -> Option<f64> {
    match v {
        Value::Null => None,
        v => Some(int(v)),
    }
}

/// The number in attribute `name` of an SVG element's text `piece`.
fn attr(piece: &str, name: &str) -> Option<f64> {
    let k = format!(" {name}=\"");
    let piece = format!(" {piece}");
    let i = piece.find(&k)? + k.len();
    piece[i..].split('"').next()?.parse().ok()
}

fn redraw(sp: &mut Spec) {
    sp.svg = draw(sp).unwrap();
}

// --- the detectors, each also run on a broken input ---------------------------------------

fn clinvar_problems(sp: &Spec, d: &Value) -> Vec<String> {
    let mut out = Vec::new();
    let Value::Object(o) = d else { panic!() };
    let Value::Object(by) = &o["by_stars"] else {
        panic!()
    };
    let mut want: Vec<f64> = ["4", "3", "2", "1", "0"]
        .iter()
        .map(|k| int(&by[*k]))
        .collect();
    want.push(int(&o["low_confidence"]));
    let got: Vec<f64> = sp.marks.iter().map(|m| int(&m.value)).collect();
    if got != want {
        out.push(format!(
            "bars {got:?} != by_stars and low_confidence {want:?}"
        ));
    }
    if sp.marks.last().unwrap().tone != charts::Tone::Muted {
        out.push("the low-confidence bar is not grey".into());
    }
    let low = sp.svg.to_lowercase();
    for g in GREENS {
        if low.contains(g) {
            out.push(format!("green {g} in the chart"));
        }
    }
    out
}

/// A dot per score with a percentile of the declared sex, "no percentile"
/// for the others.
fn prs_problems(sp: &Spec, scores: &[Value]) -> Vec<String> {
    let mut out = Vec::new();
    for (m, r) in sp.marks.iter().zip(scores) {
        let Value::Object(r) = r else { panic!() };
        let pct = &r["percentile"];
        let placeable = !matches!(pct, Value::Str(s) if s.is_empty())
            && !matches!(&r["sex_check"], Value::Str(s) if s == prs::NOT_APPLICABLE);
        if placeable && num(&m.value) != Some(int(pct)) {
            out.push(format!(
                "{}: value {:?} is not the percentile",
                m.id, m.value
            ));
        }
        if !placeable && num(&m.value).is_some() {
            out.push(format!(
                "{}: placed with no percentile of the declared sex",
                m.id
            ));
        }
    }
    let dots = sp.svg.matches("<circle ").count();
    let want = sp.marks.iter().filter(|m| num(&m.value).is_some()).count();
    if dots != want {
        out.push(format!("{dots} dots for {want} percentiles"));
    }
    if sp.svg.matches(">no percentile</text>").count() != sp.marks.len() - want {
        out.push("not every score without a percentile says 'no percentile'".into());
    }
    out
}

/// Each mark with a range: its dot between the two ends of its line.
fn whisker_problems(svg: &str) -> Vec<String> {
    let mut out = Vec::new();
    for g in svg.split("<a ").skip(1) {
        let g = g.split("</a>").next().unwrap();
        let (Some(line), Some(dot)) = (g.find("class=\"whisker\""), g.find("<circle ")) else {
            continue;
        };
        let (x1, x2) = (
            attr(&g[line..], "x1").unwrap(),
            attr(&g[line..], "x2").unwrap(),
        );
        let cx = attr(&g[dot..], "cx").unwrap();
        if !(x1 <= cx && cx <= x2) {
            out.push(format!("dot {cx} outside {x1}..{x2}"));
        }
    }
    out
}

fn with_chr(c: &str) -> String {
    if c.starts_with("chr") {
        c.to_owned()
    } else {
        format!("chr{c}")
    }
}

/// What the genome chart misses of the AnnotSV rows and MoChA calls on the
/// primary chromosomes.
fn sv_mca_problems(sp: &Spec, svs: &[(&str, bool)], mcas: &[bool]) -> Vec<String> {
    let mut out = Vec::new();
    let mark = |id: &str| sp.marks.iter().find(|m| m.id == id);
    for (i, (sv, _)) in svs.iter().enumerate() {
        if chrom_len(&with_chr(sv.split(':').next().unwrap())).is_none() {
            continue;
        }
        let id = format!("sv-{i}");
        if mark(&id).is_none_or(|m| m.anchor.as_deref() != Some("structural-variants"))
            || !sp.svg.contains(&format!("data-mark=\"{id}\""))
        {
            out.push(format!("AnnotSV row {sv} not drawn"));
        }
    }
    for (i, placeable) in mcas.iter().enumerate() {
        let id = format!("mca-{i}");
        if !placeable {
            if mark(&id).is_some() {
                out.push(format!(
                    "MoChA call {i} drawn, but it has no place on the chart"
                ));
            }
            continue;
        }
        if mark(&id).is_none_or(|m| m.anchor.as_deref() != Some("mosaic-mca"))
            || !sp.svg.contains(&format!("data-mark=\"{id}\""))
        {
            out.push(format!("MoChA call {i} not drawn"));
        }
    }
    if sp.svg.matches("class=\"sv\"").count() != svs.iter().filter(|(_, p)| *p).count() {
        out.push("the outlined spans do not match the rows".into());
    }
    if sp.svg.matches("class=\"mca\"").count() != mcas.iter().filter(|p| **p).count() {
        out.push("the bars do not match the calls".into());
    }
    out
}

/// The marks of an ideogram drawn past either end of their chromosome's
/// outline: each mark's y is its row's plus a fixed offset per kind.
fn outside_marks(svg: &str) -> Vec<String> {
    let mut rows = Vec::new();
    for p in svg.split("<rect ").skip(1) {
        let p = p.split("/>").next().unwrap();
        if p.contains("height=\"8\" rx=\"4\" fill=\"none\"") {
            let (x, y, w) = (
                attr(p, "x").unwrap(),
                attr(p, "y").unwrap(),
                attr(p, "width").unwrap(),
            );
            rows.push((y - 2.0, x, x + w));
        }
    }
    let mut out = Vec::new();
    for p in svg.split("<rect class=\"").skip(1) {
        let kind = p.split('"').next().unwrap();
        let off = match kind {
            "roh" => 2.0,
            "sv" | "tick" => -1.0,
            "mca" => 12.0,
            _ => continue,
        };
        let p = p.split("/>").next().unwrap();
        let (x, y, w) = (
            attr(p, "x").unwrap(),
            attr(p, "y").unwrap(),
            attr(p, "width").unwrap(),
        );
        match rows.iter().find(|(ry, _, _)| (ry - (y - off)).abs() < 0.01) {
            Some((_, lo, hi)) if x >= lo - 0.01 && x + w <= hi + 0.01 => {}
            _ => out.push(format!("{kind} at x={x} y={y} width={w}")),
        }
    }
    out
}

/// Caveat sentences written into a source file instead of taken from notes.
fn note_literals(src: &str) -> Vec<String> {
    let mut found: Vec<String> = notes::NOTES
        .iter()
        .filter(|(_, t)| t.len() > 30 && src.contains(&t[..30]))
        .map(|(k, _)| (*k).to_owned())
        .collect();
    if src.lines().any(|l| l.contains("_NOTE: &str =")) {
        found.push("a *_NOTE constant".into());
    }
    found
}

// --- the checks ---------------------------------------------------------------------------

#[test]
fn a_called_neighbour_qualifies_both_chart_tooltips() {
    let mut s = fixture();
    let note = "A nearby call may change this classification.";
    set(
        &mut s,
        &["sections", "clinvar", "data", "hits", "0", "neighbour"],
        &format!(r#""{note}""#),
    );
    let file = loads(&charts_file(&s)).unwrap();
    let Value::Object(doc) = file else { panic!() };
    let Value::Array(charts) = &doc["charts"] else {
        panic!()
    };
    for id in ["clinvar-stars", "genome"] {
        let c = chart(&s, id);
        assert_eq!(c.svg.matches(note).count(), 1, "{id}");
        let row = charts
            .iter()
            .find_map(|item| match item {
                Value::Object(o) if o["id"] == Value::Str(id.to_owned()) => Some(o),
                _ => None,
            })
            .unwrap();
        let marks = dumps(&row["marks"], &Dump::default()).unwrap();
        assert_eq!(marks.matches(note).count(), 1, "{id}");
    }
}

#[test]
fn clinvar_bars_count_the_stars_in_yellow_and_grey() {
    let s = fixture();
    let cv = chart(&s, "clinvar-stars");
    let d = data(&s, "clinvar");
    assert_eq!(clinvar_problems(&cv, d), Vec::<String>::new());
    assert!(
        cv.marks
            .iter()
            .all(|m| matches!(m.tone, charts::Tone::Attention | charts::Tone::Muted))
    );
    // Red controls: a green bar, and a bar off by one.
    let mut green = cv.clone();
    green.svg = green
        .svg
        .replace(charts::Tone::Attention.colour(), "#d5f5e3");
    assert!(!clinvar_problems(&green, d).is_empty());
    let mut off = cv.clone();
    off.marks[1].value = Value::Int(int(&off.marks[1].value) as i128 + 1);
    assert!(!clinvar_problems(&off, d).is_empty());
}

#[test]
fn clinvar_separates_confirmation_holds_from_numeric_floor_failures() {
    let mut s = fixture();
    set(&mut s, &["sections", "clinvar", "data", "count"], "0");
    set(
        &mut s,
        &["sections", "clinvar", "data", "by_stars"],
        r#"{"4":0,"3":0,"2":0,"1":0,"0":0}"#,
    );
    set(
        &mut s,
        &["sections", "clinvar", "data", "low_confidence"],
        "5",
    );
    set(
        &mut s,
        &["sections", "clinvar", "data", "call_floor"],
        r#"{"GQ":20,"DP":8}"#,
    );
    set(
        &mut s,
        &["sections", "clinvar", "data", "hits"],
        r#"[
            {"chrom":"chr1","pos":100,"ref":"C","alt":"T","stars":1,"low_confidence":true,
             "call_evidence":"No genotype quality or read depth. Confirm with clinical testing"},
            {"chrom":"chr1","pos":200,"ref":"C","alt":"T","stars":2,"low_confidence":true,"gq":12},
            {"chrom":"chr1","pos":300,"ref":"C","alt":"T","stars":1,"low_confidence":true,
             "call_evidence":"Genotyping array call. Confirm with clinical testing"},
            {"chrom":"chr1","pos":400,"ref":"C","alt":"T","stars":2,"low_confidence":true,"dp":6},
            {"chrom":"chr1","pos":500,"ref":"C","alt":"T","stars":1,"low_confidence":true,
             "call_evidence":"No genotype quality or read depth. Confirm with clinical testing"}
        ]"#,
    );
    let cv = chart(&s, "clinvar-stars");
    let excluded: Vec<_> = cv.marks[5..]
        .iter()
        .map(|m| (m.id.as_str(), &m.value))
        .collect();
    assert_eq!(
        excluded,
        [
            ("low-confidence", &Value::Int(2)),
            ("needs-confirmation", &Value::Int(3)),
        ],
        "{:?}",
        &cv.marks[5..]
    );
    assert!(cv.marks[5].detail.contains("GQ below 20 or DP below 8"));
    assert!(cv.marks[6].detail.contains("Clinical confirmation"));
    assert!(!cv.marks[6].detail.contains("below"));
}

#[test]
fn no_clinvar_hit_is_a_grey_frame_that_is_not_an_all_clear() {
    let mut z = fixture();
    set(
        &mut z,
        &["sections", "clinvar", "data", "by_stars"],
        r#"{"4":0,"3":0,"2":0,"1":0,"0":0}"#,
    );
    set(&mut z, &["sections", "clinvar", "data", "hits"], "[]");
    set(&mut z, &["sections", "clinvar", "data", "count"], "0");
    set(
        &mut z,
        &["sections", "clinvar", "data", "low_confidence"],
        "0",
    );
    let svg = chart(&z, "clinvar-stars").svg;
    assert!(svg.contains("No hit is not an all-clear"), "{svg}");
    assert!(!svg.contains("<a "));
    assert!(!GREENS.iter().any(|g| svg.to_lowercase().contains(g)));
}

#[test]
fn a_hit_past_the_table_links_to_the_section() {
    let s = fixture();
    let g = chart(&s, "genome");
    let Value::Object(d) = data(&s, "clinvar") else {
        panic!()
    };
    let Value::Array(hits) = &d["hits"] else {
        panic!()
    };
    let row = |locus: &str| {
        hits.iter()
            .position(|h| {
                let Value::Object(h) = h else { panic!() };
                format!(
                    "{}:{}",
                    pycompat::value::py_str(&h["chrom"]).unwrap(),
                    pycompat::value::py_str(&h["pos"]).unwrap()
                ) == locus
            })
            .unwrap()
    };
    let ticks: Vec<_> = g
        .marks
        .iter()
        .filter(|m| m.kind == Some(MarkKind::Hit))
        .collect();
    let want: Vec<&str> = ticks
        .iter()
        .map(|m| {
            if row(m.locus.as_deref().unwrap()) < 50 {
                "clinvar-hits"
            } else {
                "clinvar"
            }
        })
        .collect();
    let got: Vec<&str> = ticks.iter().map(|m| m.anchor.as_deref().unwrap()).collect();
    assert_eq!(got, want);
    assert!(want.contains(&"clinvar"));
}

#[test]
fn prs_strip_places_only_percentiles_of_the_declared_sex() {
    let s = fixture();
    let pr = chart(&s, "prs");
    let Value::Object(d) = data(&s, "prs") else {
        panic!()
    };
    let Value::Array(scores) = &d["scores"] else {
        panic!()
    };
    assert_eq!(pr.kind, Kind::Strip);
    assert_eq!(prs_problems(&pr, scores), Vec::<String>::new());
    // Red controls: the raw Score_SUM drawn as a dot, and the other sex's percentile.
    let field = |i: usize, k: &str| {
        let Value::Object(r) = &scores[i] else {
            panic!()
        };
        int(&r[k])
    };
    let mut raw = pr.clone();
    raw.marks[1].value = Value::Float(field(1, "score"));
    redraw(&mut raw);
    assert!(!prs_problems(&raw, scores).is_empty());
    let mut other = pr.clone();
    other.marks[2].value = Value::Float(field(2, "percentile"));
    redraw(&mut other);
    assert!(!prs_problems(&other, scores).is_empty());
}

#[test]
fn prs_without_a_panel_is_the_reports_note() {
    let mut na = fixture();
    set(&mut na, &["sections", "prs", "data", "adjusted"], "false");
    let nc = chart(&na, "prs");
    assert_eq!(nc.kind, Kind::Text);
    assert!(nc.marks.is_empty() && !nc.svg.contains("<circle"));
    assert_eq!(
        nc.text.as_deref(),
        Some(prs::note(data(&na, "prs")).unwrap().as_str())
    );
    assert_eq!(figure(&nc), None, "the HTML report leaves a text chart out");
}

#[test]
fn ancestry_groups_are_the_reports_with_each_dot_inside_its_range() {
    let s = fixture();
    let an = chart(&s, "ancestry-fine");
    let d = data(&s, "ancestry_fine");
    let mut want = Vec::new();
    for (level, _) in ancestry_fine::LEVELS {
        for r in ancestry_fine::rows(d, level).unwrap() {
            let Value::Object(r) = r else { panic!() };
            want.push(pycompat::value::py_str(&r["group"]).unwrap());
        }
    }
    let got: Vec<String> = an.marks.iter().map(|m| m.label.clone()).collect();
    assert_eq!(got, want);
    assert!(want.iter().any(|g| g == "Invented region B"));
    assert!(!want.iter().any(|g| g == "Invented group C"));
    assert!(an.svg.contains("whisker"));
    assert_eq!(whisker_problems(&an.svg), Vec::<String>::new());
    // Red control: a dot moved outside its range.
    let mut off = an.clone();
    off.marks[0].value = Value::Float(99.0);
    redraw(&mut off);
    assert!(!whisker_problems(&off.svg).is_empty());
}

#[test]
fn an_ancestry_range_with_one_bound_is_left_out_of_the_detail() {
    let mut half = fixture();
    set(
        &mut half,
        &["sections", "ancestry_fine", "data"],
        r#"{"continent": [{"group": "Invented group D", "fraction": 0.3, "low": 0.2}]}"#,
    );
    let m = &chart(&half, "ancestry-fine").marks[0];
    assert!(!m.detail.contains("bootstrap range"), "{}", m.detail);
    assert_eq!(m.high, Value::Null);
}

#[test]
fn genome_draws_runs_of_5_mb_and_counts_what_has_no_place() {
    let s = fixture();
    let g = chart(&s, "genome");
    let roh: Vec<&str> = g
        .marks
        .iter()
        .filter(|m| m.kind == Some(MarkKind::Roh))
        .map(|m| m.locus.as_deref().unwrap())
        .collect();
    assert_eq!(roh, ["chr3:10000000-22300000", "chr15:40000000-46100000"]);
    let nd = |what: &str| g.not_drawn.iter().find(|x| x.what == what).map(|x| x.count);
    assert_eq!(nd("runs of homozygosity under 5 Mb"), Some(1));
    assert_eq!(nd("ClinVar hits on chrM"), Some(1));
    assert_eq!(nd("ClinVar hits on other contigs (alt, unplaced)"), Some(1));
    assert!(g.svg.contains("Not drawn:"));
    assert!(
        !g.marks
            .iter()
            .any(|m| matches!(m.chrom.as_deref(), Some("chrM" | "chr22_KI270879v1_alt")))
    );
    assert!(!g.svg.contains("AnnotSV class 4 or 5 SV") && !g.svg.contains("MoChA"));
    // The floor is the roh section's, the 5 Mb the docs promise.
    assert_eq!(charts::ROH_MIN_MB, 5.0);
    // No genome chart when ROH did not run, even with ClinVar hits.
    let mut nr = s.clone();
    set(&mut nr, &["sections", "roh", "state"], "\"missing\"");
    assert!(!charts_of(&nr).iter().any(|c| c.id == "genome"));
}

#[test]
fn an_unreadable_run_of_homozygosity_stops_the_chart() {
    for region in ["chr3:10000000_22300000", "3:1-2", "chr3:20-10"] {
        let mut bad = fixture();
        set(
            &mut bad,
            &[
                "sections",
                "roh",
                "data",
                "autosomal_over_5mb",
                "0",
                "region",
            ],
            &format!("\"{region}\""),
        );
        let e = build(&summary(&bad)).expect_err(region);
        assert!(
            e.0.starts_with(&format!("run of homozygosity '{region}'")),
            "{e}"
        );
    }
    // Control: the readable regions do not stop it.
    assert!(build(&summary(&fixture())).is_ok());
}

const SV_ROWS: &str = r#"[
  {"sv": "chr7:117480000-117530000", "type": "DEL", "gt": "0/1", "length": "50000", "acmg_class": "4", "genes": ["CFTR"]},
  {"sv": "chr22_KI270879v1_alt:100-900", "type": "DUP", "gt": "0/1", "length": "800", "acmg_class": "5", "genes": []},
  {"sv": "17:7660000-7690000", "type": "DEL", "gt": "0/1", "length": "30000", "acmg_class": "5", "genes": ["TP53"]}]"#;
const MCA_CALLS: &str = r#"[
  {"chrom": "chr20", "start": "30000000", "end": "42000000", "length_mb": "12.0", "type": "Del", "cell_fraction": "0.12"},
  {"chrom": "chrM", "start": "100", "end": "900", "length_mb": ".", "type": "Del", "cell_fraction": "."},
  {"chrom": "chr3", "start": ".", "end": ".", "length_mb": ".", "type": "Dup", "cell_fraction": "."},
  {"chrom": "20", "start": "50000000", "end": "52000000", "length_mb": "2.0", "type": "Dup", "cell_fraction": "0.05"}]"#;

fn with_sv_mca(rows: &str, calls: &str) -> Value {
    let mut s = fixture();
    set(
        &mut s,
        &["sections", "annotsv"],
        &format!(r#"{{"state": "ok", "data": {{"count": 3, "rows": {rows}}}}}"#),
    );
    set(
        &mut s,
        &["sections", "mosaic"],
        &format!(r#"{{"state": "ok", "data": {{"status": "assessed", "calls": {calls}}}}}"#),
    );
    s
}

/// The mark names five genes of an SV, and says how many more there are.
#[test]
fn an_sv_mark_counts_the_genes_it_leaves_out() {
    let detail = |genes: &str| {
        let row = format!(
            r#"[{{"sv": "chr7:117480000-117530000", "type": "DEL", "gt": "0/1", "length": "50000", "acmg_class": "4", "genes": {genes}}}]"#
        );
        let gm = chart(&with_sv_mca(&row, MCA_CALLS), "genome");
        let m = gm.marks.iter().find(|m| m.kind == Some(MarkKind::Sv));
        m.expect("the SV mark").detail.clone()
    };
    let seven = detail(r#"["G1", "G2", "G3", "G4", "G5", "G6", "G7"]"#);
    assert!(
        seven.ends_with("genes: G1, G2, G3, G4, G5 and 2 more"),
        "{seven}"
    );
    let five = detail(r#"["G1", "G2", "G3", "G4", "G5"]"#);
    assert!(five.ends_with("genes: G1, G2, G3, G4, G5"), "{five}");
}

#[test]
fn genome_draws_annotsv_spans_and_mocha_bars() {
    let gm = chart(&with_sv_mca(SV_ROWS, MCA_CALLS), "genome");
    let svs = [
        ("chr7:117480000-117530000", true),
        ("chr22_KI270879v1_alt:100-900", false),
        ("17:7660000-7690000", true),
    ];
    let mcas = [true, false, false, true];
    assert_eq!(sv_mca_problems(&gm, &svs, &mcas), Vec::<String>::new());
    let nd = |what: &str| {
        gm.not_drawn
            .iter()
            .find(|x| x.what == what)
            .map(|x| x.count)
    };
    assert_eq!(nd("AnnotSV class 4 and 5 SVs on other contigs"), Some(1));
    assert_eq!(
        nd("MoChA calls on other contigs or with no position"),
        Some(2)
    );
    assert!(
        gm.svg.contains("AnnotSV class 4 or 5 SV") && gm.svg.contains("mosaic alteration (MoChA)")
    );
    // Red control: a genome chart that leaves out the MoChA calls.
    let mut lost = gm.clone();
    lost.marks.retain(|m| m.kind != Some(MarkKind::Mca));
    redraw(&mut lost);
    assert!(!sv_mca_problems(&lost, &svs, &mcas).is_empty());
}

/// AnnotSV gave no class to some or all SVs: the genome chart says so in its
/// JSON and under the drawing, also with no SV mark, so its lack of SV marks
/// never reads as no class 4-5 SV; in a mixed run each SV mark carries it
/// too. A run that classified every SV says nothing.
#[test]
fn genome_says_when_annotsv_gave_no_class_to_the_svs() {
    let with = |data: &str| {
        let mut v = fixture();
        set(
            &mut v,
            &["sections", "annotsv"],
            &format!(r#"{{"state": "ok", "data": {data}}}"#),
        );
        chart(&v, "genome")
    };
    let limits_json = |gm: &Spec| match &gm.to_value() {
        Value::Object(o) => o.get("limits").cloned(),
        _ => panic!(),
    };
    let base = r#""rows": [], "downgraded": [], "consensus": null, "single_caller": 0,
        "exon_edge": 0, "exon_edge_checked": true, "common": 0"#;
    // unavailable: AnnotSV wrote no class
    let gm = with(&format!(
        r#"{{"count": null, {base}, "annotsv_status": "unavailable", "input_svs": 12,
        "unannotated_svs": 12, "unavailable": "AnnotSV gave a class to 0 of 12 SVs; AnnotSV gives a class only to deletions and duplications of 50 bp or more"}}"#
    ));
    let line = "AnnotSV class 4 and 5 SVs: unavailable (AnnotSV gave a class to 0 of 12 SVs; AnnotSV gives a class only to deletions and duplications of 50 bp or more)";
    assert!(!gm.marks.iter().any(|m| m.kind == Some(MarkKind::Sv)));
    assert_eq!(gm.limits, vec![line.to_owned()]);
    assert_eq!(
        limits_json(&gm),
        Some(Value::Array(vec![Value::Str(line.into())]))
    );
    assert!(
        gm.svg.contains("AnnotSV class 4 and 5 SVs: unavailable"),
        "{}",
        gm.svg
    );
    // a summary saved before the collector kept AnnotSV's status
    let gm = with(&format!(r#"{{"count": 0, {base}}}"#));
    assert_eq!(
        gm.limits,
        vec![format!(
            "AnnotSV class 4 and 5 SVs: unavailable ({})",
            og_summary::collect::group_c::SAVED_WITHOUT_STATUS
        )]
    );
    // mixed: 2 of 5 classified, one class 4 SV drawn
    let row = r#"[{"sv": "chr7:117480000-117530000", "type": "DEL", "gt": "0/1", "length": "50000",
        "acmg_class": "4", "genes": ["CFTR"]}]"#;
    let mixed = base.replace(r#""rows": []"#, &format!(r#""rows": {row}"#));
    let gm = with(&format!(
        r#"{{"count": 1, {mixed}, "annotsv_status": "classified", "input_svs": 5,
        "unannotated_svs": 1, "classified_svs": 2}}"#
    ));
    let partial = "AnnotSV gave no class to 3 of 5 SVs (2 annotated without a class, 1 \
                   unannotated): no mark on this chart";
    assert_eq!(gm.limits, vec![partial.to_owned()]);
    assert!(gm.svg.contains("no mark on this chart"), "{}", gm.svg);
    let sv: Vec<&Mark> = gm
        .marks
        .iter()
        .filter(|m| m.kind == Some(MarkKind::Sv))
        .collect();
    assert_eq!(sv.len(), 1);
    assert!(
        sv[0].detail.ends_with(&format!("; {partial}")),
        "{}",
        sv[0].detail
    );
    assert!(
        sv[0]
            .caveat
            .as_deref()
            .is_some_and(|c| c.ends_with(&format!(" {partial}.")))
    );
    assert!(gm.svg.contains("3 of 5 SVs"));
    // control: every SV classified, none in class 4 or 5
    let gm = with(&format!(
        r#"{{"count": 0, {base}, "annotsv_status": "classified", "input_svs": 5,
        "unannotated_svs": 0, "classified_svs": 5}}"#
    ));
    assert!(gm.limits.is_empty());
    assert_eq!(limits_json(&gm), None);
    assert!(
        !gm.svg.contains("AnnotSV class 4 and 5 SVs:") && !gm.svg.contains("no mark on this chart"),
        "{}",
        gm.svg
    );
}

#[test]
fn every_genome_mark_stays_inside_its_chromosome() {
    let edge = with_sv_mca(
        // past the end of chr21 (46,709,983 bp), and a 10 bp one at the very start of chr1
        r#"[{"sv": "chr21:46700000-46800000", "type": "DUP", "gt": "0/1", "length": "100000", "acmg_class": "4", "genes": []},
            {"sv": "chr1:1-10", "type": "DEL", "gt": "0/1", "length": "10", "acmg_class": "4", "genes": []}]"#,
        r#"[{"chrom": "chr22", "start": "50000000", "end": "51000000", "length_mb": "1.0", "type": "Dup", "cell_fraction": "0.1"},
            {"chrom": "chr22", "start": "52000000", "end": "53000000", "length_mb": "1.0", "type": "Del", "cell_fraction": "0.1"}]"#,
    );
    let ge = chart(&edge, "genome");
    assert_eq!(outside_marks(&ge.svg), Vec::<String>::new());
    let nd = ge
        .not_drawn
        .iter()
        .find(|x| x.what == "marks past the end of their GRCh38 chromosome");
    assert_eq!(nd.map(|x| x.count), Some(1));
    assert!(ge.marks.iter().all(|m| {
        m.end
            .is_none_or(|e| e <= chrom_len(m.chrom.as_deref().unwrap()).unwrap())
    }));
    assert_eq!(ge.svg.matches("class=\"sv\"").count(), 2);
    assert_eq!(ge.svg.matches("class=\"mca\"").count(), 1);
    let cut: Vec<(&str, i128)> = ge
        .marks
        .iter()
        .filter(|m| {
            matches!(m.kind, Some(MarkKind::Sv | MarkKind::Mca)) && m.pos.unwrap() > 40_000_000
        })
        .map(|m| (m.chrom.as_deref().unwrap(), m.end.unwrap()))
        .collect();
    assert_eq!(cut, [("chr21", 46_709_983), ("chr22", 50_818_468)]);
    // Red control: a span drawn past its chromosome's end.
    let i = ge.svg.find("<rect class=\"sv\" x=\"").unwrap() + "<rect class=\"sv\" x=\"".len();
    let j = i + ge.svg[i..].find('"').unwrap();
    let shifted = format!("{}2000{}", &ge.svg[..i], &ge.svg[j..]);
    assert!(!outside_marks(&shifted).is_empty());
}

#[test]
fn mito_dots_the_sites_and_marks_the_poly_c_call_apart() {
    let s = fixture();
    let mi = chart(&s, "mito");
    assert_eq!(mi.svg.matches("class=\"site\"").count(), 2);
    assert_eq!(mi.svg.matches("class=\"polyc\"").count(), 1);
    // A summary made before it listed the sites: none drawn, how many said.
    let mut old = s.clone();
    let Value::Object(d) = at(&mut old, &["sections", "mito", "data"]) else {
        panic!()
    };
    d.shift_remove("heteroplasmic_sites");
    let om = chart(&old, "mito");
    assert!(!om.svg.contains("class=\"site\""));
    assert_eq!(om.not_drawn[0].count, 2);
    assert!(
        om.svg
            .contains("positions of the heteroplasmic sites are not in this summary")
    );
    assert!(!om.svg.contains("No heteroplasmic site"));
}

#[test]
fn every_caveat_is_the_reports_own() {
    for sp in charts_of(&fixture()) {
        assert_eq!(Some(sp.caveat), notes::text(sp.caveat_key), "{}", sp.id);
    }
    let dir = repo().join("rust/crates/og-render/src/charts");
    let mut src = String::new();
    for e in std::fs::read_dir(&dir).unwrap() {
        src += &std::fs::read_to_string(e.unwrap().path()).unwrap();
    }
    assert_eq!(note_literals(&src), Vec::<String>::new());
    // Red control: a copied caveat is caught.
    let copied = format!("{src}\nconst X: &str = \"{}\";\n", notes::MCA_NOTE);
    assert_eq!(note_literals(&copied), ["MCA_NOTE"]);
}

#[test]
fn the_grch38_lengths_are_ucscs() {
    assert_eq!(GRCH38.len(), 24);
    assert_eq!(chrom_len("chr1"), Some(248_956_422));
    assert_eq!(chrom_len("chrY"), Some(57_227_415));
    assert_eq!(chrom_len("chrM"), None);
}

/// FNV-1a of a file's bytes: a frozen vector of what the oracle wrote.
fn fnv(bytes: &[u8]) -> u64 {
    bytes.iter().fold(0xcbf2_9ce4_8422_2325, |h, b| {
        (h ^ u64::from(*b)).wrapping_mul(0x0100_0000_01b3)
    })
}

fn charts_file(v: &Value) -> String {
    let opts = Dump {
        indent: Some(1),
        ..Dump::default()
    };
    dumps(&json(&summary(v)).unwrap(), &opts).unwrap() + "\n"
}

/// The summaries whose charts JSON is frozen below. With OG_CHARTS_DUMP set
/// to a folder, each is written there, to render it with the oracle
/// (`bin/render_report.py --summary F --charts-json OUT`).
fn frozen() -> Vec<(&'static str, Value)> {
    let mut z = fixture();
    set(
        &mut z,
        &["sections", "clinvar", "data", "by_stars"],
        r#"{"4":0,"3":0,"2":0,"1":0,"0":0}"#,
    );
    set(&mut z, &["sections", "clinvar", "data", "hits"], "[]");
    set(
        &mut z,
        &["sections", "clinvar", "data", "low_confidence"],
        "0",
    );
    let mut na = fixture();
    set(&mut na, &["sections", "prs", "data", "adjusted"], "false");
    let mut old = fixture();
    if let Value::Object(d) = at(&mut old, &["sections", "mito", "data"]) {
        d.shift_remove("heteroplasmic_sites");
    }
    let edge = with_sv_mca(
        r#"[{"sv": "chr21:46700000-46800000", "type": "DUP", "gt": "0/1", "length": "100000", "acmg_class": "4", "genes": []},
            {"sv": "chr1:1-10", "type": "DEL", "gt": "0/1", "length": "10", "acmg_class": "4", "genes": []}]"#,
        r#"[{"chrom": "chr22", "start": "50000000", "end": "51000000", "length_mb": "1.0", "type": "Dup", "cell_fraction": "0.1"},
            {"chrom": "chr22", "start": "52000000", "end": "53000000", "length_mb": "1.0", "type": "Del", "cell_fraction": "0.1"}]"#,
    );
    let all = vec![
        ("fixture", fixture()),
        ("no-hit", z),
        ("no-panel", na),
        ("no-sites", old),
        ("sv-mca", with_sv_mca(SV_ROWS, MCA_CALLS)),
        ("edge", edge),
    ];
    if let Some(dir) = std::env::var_os("OG_CHARTS_DUMP") {
        for (name, v) in &all {
            let p = Path::new(&dir).join(format!("{name}.json"));
            std::fs::write(p, dumps(v, &Dump::default()).unwrap()).unwrap();
        }
    }
    all
}

/// The FNV-1a of the charts JSON `bin/report_charts.py` wrote at commit
/// 65095e97 for each frozen summary (render_report.py --charts-json). A
/// deliberate change to a chart changes its vector: say so in the PR.
/// The PRS strip now labels each dot with the whole percentile the reports
/// print, and its note names the reference group's size and coarseness.
/// Changed on purpose: the PRS strip's title and axis say "percentile among
/// the reference group", not "risk".
/// Changed on purpose: the chrM plot says "length-variable tract", which the
/// AC repeat is too, not "poly-C tract".
/// Changed on purpose: the lengths of long homozygous runs read Mb, not MB.
/// Changed on purpose: a called SV genotype says it is the caller's call to
/// confirm, in the mark's detail and in its caveat.
const ORACLE: [(&str, u64); 6] = [
    ("fixture", 0x30ed_3972_a724_9e12),
    ("no-hit", 0x3286_ab12_2dd3_a7b1),
    ("no-panel", 0xa3d8_c2d7_b862_f01d),
    ("no-sites", 0xa342_1d0e_4fe0_e68c),
    ("sv-mca", 0x15e1_f924_6e7e_b68b),
    ("edge", 0xcfcc_06ec_ed7f_9eb7),
];

#[test]
fn the_charts_json_is_what_the_python_wrote() {
    let got: Vec<(&str, u64)> = frozen()
        .iter()
        .map(|(n, v)| (*n, fnv(charts_file(v).as_bytes())))
        .collect();
    let shown: Vec<String> = got
        .iter()
        .map(|(n, h)| format!("(\"{n}\", {h:#018x})"))
        .collect();
    assert_eq!(got, ORACLE, "now: {}", shown.join(", "));
}

#[test]
fn the_charts_json_is_the_same_on_every_run() {
    let s = fixture();
    let (a, b) = (charts_file(&s), charts_file(&s));
    assert_eq!(a, b);
    let v = loads(&a).unwrap();
    let Value::Object(o) = &v else { panic!() };
    assert_eq!(o["schema_version"], Value::Int(1));
    let Value::Array(c) = &o["charts"] else {
        panic!()
    };
    let ids: Vec<String> = c
        .iter()
        .map(|x| {
            let Value::Object(x) = x else { panic!() };
            pycompat::value::py_str(&x["id"]).unwrap()
        })
        .collect();
    assert_eq!(
        ids,
        ["clinvar-stars", "genome", "mito", "ancestry-fine", "prs"]
    );
    // Red control: one changed value is a different file.
    let mut moved = s.clone();
    set(
        &mut moved,
        &["sections", "mito", "data", "heteroplasmic_sites", "0", "af"],
        "0.31",
    );
    assert_ne!(charts_file(&moved), a);
}

#[test]
fn the_verb_writes_the_file_and_counts_the_sections() {
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join("charts-verb");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let inp = dir.join("s.json");
    std::fs::write(&inp, dumps(&fixture(), &Dump::default()).unwrap()).unwrap();
    let outp = dir.join("S_charts.json");
    let args: Vec<String> = [
        "--summary",
        inp.to_str().unwrap(),
        "--charts-json",
        outp.to_str().unwrap(),
    ]
    .iter()
    .map(|s| (*s).to_owned())
    .collect();
    let (mut out, mut err) = (Vec::new(), Vec::new());
    assert_eq!(
        charts::cli(&args, &mut out, &mut err),
        0,
        "{}",
        String::from_utf8_lossy(&err)
    );
    assert_eq!(String::from_utf8(out).unwrap(), "Sections: ok 5\n");
    assert_eq!(
        std::fs::read_to_string(&outp).unwrap(),
        charts_file(&fixture())
    );
    // No summary is a usage error; an unreadable one fails.
    let (mut out, mut err) = (Vec::new(), Vec::new());
    assert_eq!(
        charts::cli(
            &["--charts-json".into(), "x.json".into()],
            &mut out,
            &mut err
        ),
        2
    );
    let missing = dir.join("none.json").to_str().unwrap().to_owned();
    assert_eq!(
        charts::cli(&["--summary".into(), missing], &mut out, &mut err),
        1
    );
}

#[test]
fn a_section_state_that_cannot_be_read_fails_neither_verb() {
    // A section with no state, and a section that is not an object: `og
    // report render` counts each as unreadable and exits 0. `og report
    // charts` writes its file, ends with the same line and exits 0 too.
    let cases = [
        ("no-state", r#"{"title": "Extra", "data": {}}"#),
        ("not-an-object", r#""x""#),
    ];
    for (name, extra) in cases {
        let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("charts-state-{name}"));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let mut s = fixture();
        set(&mut s, &["sections", "extra"], extra);
        // The run fields `og report render` needs; the charts ignore them.
        for (key, value) in [
            ("schema_version", "2"),
            (
                "run",
                r#"{"started_utc": "2026-01-01 00:00 UTC", "declared_sex": "male"}"#,
            ),
            (
                "databases",
                r#"{"clinvar_release": null, "cpsr_clinvar_release": null, "hla_database": null}"#,
            ),
            ("manifest", "[]"),
            ("cyp2d6", "null"),
            ("not_run", "[]"),
            ("not_assessed", "[]"),
        ] {
            set(&mut s, &[key], value);
        }
        let inp = dir.join("s.json");
        std::fs::write(&inp, dumps(&s, &Dump::default()).unwrap()).unwrap();
        let (charts_out, report) = (dir.join("S_charts.json"), dir.join("S.txt"));
        let args = |a: &[&Path]| -> Vec<String> {
            a.iter().map(|p| p.to_str().unwrap().to_owned()).collect()
        };
        let flag = Path::new;

        let (mut out, mut err) = (Vec::new(), Vec::new());
        let code = charts::cli(
            &args(&[flag("--summary"), &inp, flag("--charts-json"), &charts_out]),
            &mut out,
            &mut err,
        );
        let charts_line = String::from_utf8(out).unwrap();
        assert_eq!(code, 0, "{name}: {}", String::from_utf8_lossy(&err));
        assert_eq!(charts_line, "Sections: ok 5, unreadable 1\n", "{name}");
        assert_eq!(
            std::fs::read_to_string(&charts_out).unwrap(),
            charts_file(&s),
            "{name}: the charts file is written"
        );

        let (mut out, mut err) = (Vec::new(), Vec::new());
        let code = og_render::render::cli(
            &args(&[
                flag("--summary"),
                &inp,
                flag("--detached"),
                flag("-o"),
                &report,
            ]),
            &mut out,
            &mut err,
        );
        let render_out = String::from_utf8(out).unwrap();
        assert_eq!(code, 0, "{name}: {}", String::from_utf8_lossy(&err));
        assert!(
            render_out.ends_with(&charts_line),
            "{name}: the two verbs end with the same line: {render_out}"
        );
        std::fs::remove_dir_all(&dir).unwrap();
    }
}

#[test]
fn sections_that_are_not_an_object_fail_no_charts_run() {
    // `og report charts` ends with the line `og report render` writes for
    // this summary and exits 0, with and without a charts file to write.
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join("charts-sections-list");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let mut s = fixture();
    set(&mut s, &["sections"], "[]");
    let inp = dir.join("s.json");
    std::fs::write(&inp, dumps(&s, &Dump::default()).unwrap()).unwrap();
    let outp = dir.join("S_charts.json");
    let inp = inp.to_str().unwrap().to_owned();
    for with_file in [false, true] {
        let mut args = vec!["--summary".to_owned(), inp.clone()];
        if with_file {
            args.extend([
                "--charts-json".to_owned(),
                outp.to_str().unwrap().to_owned(),
            ]);
        }
        let (mut out, mut err) = (Vec::new(), Vec::new());
        let code = charts::cli(&args, &mut out, &mut err);
        assert_eq!(code, 0, "{}", String::from_utf8_lossy(&err));
        assert_eq!(
            String::from_utf8(out).unwrap(),
            "Sections: none readable (summary.sections is not an object)\n"
        );
    }
    assert_eq!(std::fs::read_to_string(&outp).unwrap(), charts_file(&s));
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn both_report_paths_write_the_charts_beside_the_report() {
    let nf = std::fs::read_to_string(repo().join("modules/local/html_report/main.nf")).unwrap();
    let sh = std::fs::read_to_string(repo().join("scripts/lib/common.sh")).unwrap();
    assert!(nf.contains("--charts-json ${id}_charts.json"));
    assert!(nf.contains("path(\"${meta.id}_charts.json\")"));
    assert!(
        nf.split("stub:")
            .nth(1)
            .unwrap()
            .contains("${meta.id}_charts.json")
    );
    assert!(sh.contains("--charts-json \"${to}${sample}_charts.json\""));
    assert!(sh.contains("publish-run.sh\" \"$how\" \"$dir\" \"$id\" \"$REPORT_STAGE\""));
}

#[test]
fn prs_strip_names_a_measurement_score_and_is_not_a_risk_axis() {
    let mut s = fixture();
    set(
        &mut s,
        &["sections", "prs", "data", "scores"],
        r#"[{"condition": "Coronary artery disease", "pgs_id": "PGS000018", "score": "0.5",
             "matched": "90", "total": "100", "chrx": "0", "ambiguous": "0", "applies_to": "",
             "sex_check": "", "percentile": "70", "group": "EUR"},
            {"condition": "HDL cholesterol", "pgs_id": "PGS000064", "score": "0.9",
             "matched": "90", "total": "100", "chrx": "0", "ambiguous": "0", "applies_to": "",
             "sex_check": "", "percentile": "95", "group": "EUR"}]"#,
    );
    let pr = chart(&s, "prs");
    assert!(!pr.title.contains("risk"), "{}", pr.title);
    assert_eq!(
        pr.axis.get("unit"),
        Some(&Value::Str("percentile among the reference group".into()))
    );
    let (cad, hdl) = (&pr.marks[0], &pr.marks[1]);
    assert_eq!(cad.label, "Coronary artery disease (PGS000018)");
    assert!(!cad.detail.contains("measurement"), "{}", cad.detail);
    assert_eq!(hdl.label, "Predicted HDL cholesterol (PGS000064)");
    assert!(
        hdl.detail.starts_with(
            "a measurement, not a disease: a higher percentile predicts a higher value of \
             this trait (HDL cholesterol), not a higher risk; "
        ),
        "{}",
        hdl.detail
    );
    assert!(pr.svg.contains("Predicted HDL cholesterol (PGS000064)"));
}

#[test]
fn mixed_scores_plot_pca_before_the_empirical_rank_and_keep_weight_warnings() {
    let mut s = fixture();
    set(
        &mut s,
        &["sections", "prs", "data"],
        r#"{"adjusted":true,"ancestry":{"mixed":"True"},"scores":[
        {"pgs_id":"PGS000001","condition":"Trait","percentile":"94","group":"EUR",
         "z_norm2":0,"percentile_norm2":50,"weight_matched_pct":40}
    ]}"#,
    );
    let c = chart(&s, "prs");
    assert_eq!(c.marks.len(), 2);
    assert_eq!(c.marks[0].value, Value::Float(50.));
    assert!(c.marks[0].detail.contains("Z_norm2 0.00"));
    assert_eq!(c.marks[1].value, Value::Float(94.));
    assert!(c.marks[1].detail.contains("94 (EUR)"));
    assert!(c.marks.iter().all(|m| m.detail.contains("weight missing")));
    assert!(c.svg.contains("PCA: Trait"));
}

#[test]
fn a_called_sv_genotype_in_the_genome_tooltip_carries_its_caveat() {
    use og_render::sections::annotsv::{SV_CALLER_CALL, SV_GENOTYPE_NOTE};
    let s = with_sv_mca(
        r#"[{"sv": "chr7:117480000-117530000", "type": "DEL", "gt": "0/1", "length": "50000", "acmg_class": "5", "genes": ["CFTR"]},
            {"sv": "chr17:7660000-7690000", "type": "DUP", "gt": "./.", "length": "30000", "acmg_class": "4", "genes": ["TP53"]},
            {"sv": "chr2:1000000-1100000", "type": "DEL", "length": "100000", "acmg_class": "4", "genes": []}]"#,
        "[]",
    );
    let gm = chart(&s, "genome");
    let sv = |locus: &str| {
        gm.marks
            .iter()
            .find(|m| m.locus.as_deref() == Some(locus))
            .unwrap_or_else(|| panic!("no mark at {locus}"))
    };
    let called = sv("chr7:117480000-117530000");
    assert!(called.detail.contains("genotype 0/1"), "{}", called.detail);
    // The native SVG hover title (the mark's label and detail) says the
    // called genotype is the caller's call; the no-call title does not.
    let titles: Vec<&str> = gm
        .svg
        .split("<title>")
        .skip(1)
        .filter_map(|t| t.split("</title>").next())
        .collect();
    let title = |gt: &str| {
        titles
            .iter()
            .find(|t| t.contains(&format!("genotype {gt}")))
            .unwrap_or_else(|| panic!("no SVG title with genotype {gt}: {titles:?}"))
    };
    let caller = og_render::escape::e(&format!("genotype 0/1 ({SV_CALLER_CALL})")).into_owned();
    assert!(title("0/1").contains(&caller), "{}", title("0/1"));
    assert!(!title("./.").contains("caller"), "{}", title("./."));
    assert!(
        called
            .caveat
            .as_deref()
            .is_some_and(|c| c.contains(SV_GENOTYPE_NOTE)),
        "{:?}",
        called.caveat
    );
    // controls: no call (./.) and no genotype at all carry only the SV caveat
    for locus in ["chr17:7660000-7690000", "chr2:1000000-1100000"] {
        let m = sv(locus);
        assert!(
            m.caveat
                .as_deref()
                .is_some_and(|c| !c.contains(SV_GENOTYPE_NOTE)
                    && c.contains("a single-caller class 4 or 5 call still needs a clinical test")),
            "{locus}: {:?}",
            m.caveat
        );
    }
}

/// The genome chart's mark names the gene the variant changes, not one that
/// only overlaps it, and says why.
#[test]
fn a_genome_hit_names_the_gene_the_variant_changes() {
    let note = "the variant lies in a coding exon or splice site of FBXO11 and in none of MSH6";
    let hit = |more: &str| {
        let mut s = fixture();
        set(
            &mut s,
            &["sections", "clinvar", "data", "hits"],
            &format!(
                r#"[{{"stars": 1, "chrom": "chr2", "pos": 47808144, "ref": "C", "alt": "A", "genotype": "het",
                    "gene": "MSH6,FBXO11", {more} "significance": "Pathogenic", "low_confidence": false}}]"#
            ),
        );
        let g = chart(&s, "genome");
        let m = g.marks.iter().find(|m| m.id == "hit-0").cloned();
        (m.expect("the hit mark"), g.svg)
    };
    let (m, svg) = hit(&format!(
        r#""genes_elsewhere": ["MSH6"], "gene_note": "{note}","#
    ));
    assert_eq!(m.label, "FBXO11 chr2:47808144 C>A");
    assert!(m.detail.ends_with(&format!("; {note}")), "{}", m.detail);
    assert!(svg.contains(note), "the tooltip");
    let (m, svg) = hit("");
    assert_eq!(m.label, "MSH6,FBXO11 chr2:47808144 C>A");
    assert!(!m.detail.contains("splice site") && !svg.contains("splice site"));
}
