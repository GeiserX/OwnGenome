//! A gene counts as read when 90% of its whole body reaches 10x at MAPQ 20,
//! introns included, so a coding exon can be missed while the gene passes.
//! Step 16b also measures the coding exons of each catalog gene
//! (`assets/callability_exons.tsv`) into `<s>_callability_exons.bed.gz`
//! beside the gene table. A gene whose body is read but one of whose coding
//! exons is under 90% reads "exon not read" and names that exon
//! (`worst_exon`). A folder without the exon table keeps its summary as it
//! was: no gene changes and no new key appears.

use og_summary::collect::{Group, Input, post};
use pycompat::json::Value;
use std::fs;
use std::io::Write;
use std::path::PathBuf;

const REPO: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../../..");

struct Dir(PathBuf);

impl Dir {
    fn new(tag: &str) -> Dir {
        let d =
            std::env::temp_dir().join(format!("og-callability-exons-{}-{tag}", std::process::id()));
        let _ = fs::remove_dir_all(&d);
        fs::create_dir_all(&d).unwrap();
        Dir(d)
    }
    fn put_gz(&self, rel: &str, text: &str) {
        let p = self.0.join(rel);
        fs::create_dir_all(p.parent().unwrap()).unwrap();
        let mut e = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
        e.write_all(text.as_bytes()).unwrap();
        fs::write(&p, e.finish().unwrap()).unwrap();
    }
}

impl Drop for Dir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

/// The data rows of a committed asset table, split on tabs, header first.
fn asset(name: &str) -> Vec<Vec<String>> {
    fs::read_to_string(format!("{REPO}/assets/{name}"))
        .unwrap()
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| l.split('\t').map(str::to_owned).collect())
        .collect()
}

/// The catalog genes with a position: (gene, chrom, start, end, owner).
fn genes() -> Vec<(String, String, i64, i64, String)> {
    asset("callability_genes.tsv")[1..]
        .iter()
        .filter(|r| r[3] != ".")
        .map(|r| {
            (
                r[0].clone(),
                r[2].clone(),
                r[3].parse().unwrap(),
                r[4].parse().unwrap(),
                r[6].clone(),
            )
        })
        .collect()
}

/// The catalog genes listed for the ACMG SF or CPIC list alone: the summary
/// keeps them apart from the hard-to-read genes and their counts.
fn panel() -> Vec<String> {
    asset("callability_genes.tsv")[1..]
        .iter()
        .filter(|r| r[5] == "clinical_panel")
        .map(|r| r[0].clone())
        .collect()
}

/// The exon rows of the hard-to-read genes.
fn hard_exons() -> usize {
    let panel = panel();
    exons().iter().filter(|e| !panel.contains(&e.1)).count()
}

/// The committed exon rows: (exon, gene, chrom, start, end).
fn exons() -> Vec<(String, String, String, i64, i64)> {
    let rows = asset("callability_exons.tsv");
    assert_eq!(
        rows[0],
        ["exon", "gene", "transcript", "chrom", "start", "end"],
        "the exon table's header"
    );
    rows[1..]
        .iter()
        .map(|r| {
            (
                r[0].clone(),
                r[1].clone(),
                r[3].clone(),
                r[4].parse().unwrap(),
                r[5].parse().unwrap(),
            )
        })
        .collect()
}

/// The first catalog gene with `owner` ("." for none) and two or more
/// coding exons.
fn pick(owned: bool) -> String {
    let ex = exons();
    genes()
        .into_iter()
        .find(|g| (g.4 != ".") == owned && ex.iter().filter(|e| e.1 == g.0).count() >= 2)
        .expect("a catalog gene with two coding exons")
        .0
}

/// The share of a gene's body at 10x and of each of its exons.
struct Plan<'a> {
    body: &'a dyn Fn(&str) -> f64,
    exon: &'a dyn Fn(&str) -> f64,
}

const HEAD: &str = "#chrom\tstart\tend\tregion\t10X\n";

/// A sample folder with step 16b's gene table under `layout` (`mosdepth`
/// or `coverage`), and its exon table when `exon_table`.
fn folder(tag: &str, layout: &str, plan: &Plan, exon_table: bool) -> Dir {
    let d = Dir::new(tag);
    let bases = |n: i64, s: f64| ((n as f64 * s).ceil() as i64).min(n);
    let mut bed = String::from(HEAD);
    for (g, chrom, s, e, _) in genes() {
        bed.push_str(&format!(
            "{chrom}\t{s}\t{e}\t{g}\t{}\n",
            bases(e - s, (plan.body)(&g))
        ));
    }
    d.put_gz(&format!("{layout}/S_callability.bed.gz"), &bed);
    if exon_table {
        let mut bed = String::from(HEAD);
        for (x, _, chrom, s, e) in exons() {
            bed.push_str(&format!(
                "{chrom}\t{s}\t{e}\t{x}\t{}\n",
                bases(e - s, (plan.exon)(&x))
            ));
        }
        d.put_gz(&format!("{layout}/S_callability_exons.bed.gz"), &bed);
    }
    d
}

fn collect(d: &Dir) -> Value {
    collect_with(d, format!("{REPO}/assets"))
}

fn collect_with(d: &Dir, assets: String) -> Value {
    post::collect(&Input {
        sample: "S".into(),
        sample_dir: d.0.to_str().unwrap().to_owned(),
        declared_sex: None,
        assets,
        group: Group::A,
        tables: format!("{REPO}/bin"),
    })
    .unwrap()
}

fn get<'a>(v: &'a Value, key: &str) -> Option<&'a Value> {
    match v {
        Value::Object(m) => m.get(key),
        _ => panic!("not an object: {v:?}"),
    }
}

fn at<'a>(v: &'a Value, key: &str) -> &'a Value {
    get(v, key).unwrap_or_else(|| panic!("no {key} in {v:?}"))
}

fn section(v: &Value) -> &Value {
    at(at(v, "sections"), "callability")
}

fn data(v: &Value) -> &Value {
    at(section(v), "data")
}

fn list<'a>(v: &'a Value, key: &str) -> &'a [Value] {
    match at(data(v), key) {
        Value::Array(a) => a,
        x => panic!("not a list: {x:?}"),
    }
}

fn st(v: &Value) -> &str {
    match v {
        Value::Str(s) => s,
        _ => panic!("not a string: {v:?}"),
    }
}

fn num(v: &Value) -> f64 {
    match v {
        Value::Float(f) => *f,
        Value::Int(i) => *i as f64,
        _ => panic!("not a number: {v:?}"),
    }
}

/// The genes of `key` (`not_read` or `not_read_owned`) on this reference:
/// the ALT-only genes are listed as not on it whatever the reads say.
fn unread<'a>(v: &'a Value, key: &str) -> Vec<&'a Value> {
    list(v, key)
        .iter()
        .filter(|g| st(at(g, "status")) != "not on this reference")
        .collect()
}

/// The entry of `gene` in `key` (`not_read` or `not_read_owned`).
fn entry<'a>(v: &'a Value, key: &str, gene: &str) -> Option<&'a Value> {
    list(v, key).iter().find(|g| st(at(g, "gene")) == gene)
}

/// The exon of `gene` set to 0%: its second coding exon.
fn second_exon(gene: &str) -> String {
    exons()
        .into_iter()
        .filter(|e| e.1 == gene)
        .nth(1)
        .unwrap()
        .0
}

#[test]
fn a_gene_read_on_its_body_with_an_unread_exon_reads_exon_not_read() {
    let gene = pick(false);
    let bad = second_exon(&gene);
    let plan = Plan {
        body: &|g| if g == gene { 0.95 } else { 1.0 },
        exon: &|x| if x == bad { 0.0 } else { 1.0 },
    };
    let v = collect(&folder("exon-0", "mosdepth", &plan, true));
    assert_eq!(st(at(section(&v), "state")), "ok");
    let g = entry(&v, "not_read", &gene)
        .unwrap_or_else(|| panic!("{gene} is not listed as not read: {:?}", data(&v)));
    assert_eq!(st(at(g, "status")), "exon not read");
    let body = num(at(g, "share"));
    assert!(
        (0.95..0.96).contains(&body),
        "the share stays the body's: {body}"
    );
    let w = at(g, "worst_exon");
    assert_eq!(
        st(at(w, "exon")),
        bad,
        "the exon that was not read is named"
    );
    assert_eq!(num(at(w, "share")), 0.0);
    assert_eq!(unread(&v, "not_read").len(), 1, "every other gene was read");
    let catalog = (genes().len() - panel().len()) as f64;
    assert_eq!(num(at(data(&v), "read")), catalog - 1.0);
    assert_eq!(
        num(at(data(&v), "exons_checked")),
        hard_exons() as f64,
        "every exon row of the committed table belongs to a catalog gene"
    );
}

#[test]
fn control_a_gene_with_every_exon_read_is_read() {
    let gene = pick(false);
    let plan = Plan {
        body: &|g| if g == gene { 0.95 } else { 1.0 },
        exon: &|_| 0.9,
    };
    let v = collect(&folder("exon-90", "mosdepth", &plan, true));
    assert!(entry(&v, "not_read", &gene).is_none(), "{:?}", data(&v));
    assert!(unread(&v, "not_read").is_empty());
}

#[test]
fn a_gene_not_read_on_its_body_names_its_worst_exon_too() {
    let gene = pick(false);
    let bad = second_exon(&gene);
    let plan = Plan {
        body: &|g| if g == gene { 0.5 } else { 1.0 },
        exon: &|x| if x == bad { 0.0 } else { 0.5 },
    };
    let v = collect(&folder("body", "coverage", &plan, true));
    let g = entry(&v, "not_read", &gene).unwrap();
    assert_eq!(st(at(g, "status")), "not read");
    assert_eq!(st(at(at(g, "worst_exon"), "exon")), bad);
    assert_eq!(num(at(at(g, "worst_exon"), "share")), 0.0);
}

#[test]
fn an_owned_gene_with_an_unread_exon_reads_exon_not_read() {
    let gene = pick(true);
    let bad = second_exon(&gene);
    let plan = Plan {
        body: &|_| 1.0,
        exon: &|x| if x == bad { 0.5 } else { 1.0 },
    };
    // the Nextflow layout: both tables under coverage/
    let v = collect(&folder("owned", "coverage", &plan, true));
    let g = entry(&v, "not_read_owned", &gene).unwrap();
    assert_eq!(st(at(g, "status")), "exon not read");
    assert_eq!(st(at(at(g, "worst_exon"), "exon")), bad);
    assert!(unread(&v, "not_read").is_empty());
}

#[test]
fn without_the_exon_table_the_summary_is_as_before() {
    let gene = pick(false);
    let plan = Plan {
        body: &|g| if g == gene { 0.95 } else { 1.0 },
        exon: &|_| 0.0,
    };
    let v = collect(&folder("no-table", "mosdepth", &plan, false));
    assert!(unread(&v, "not_read").is_empty(), "{:?}", data(&v));
    assert!(get(data(&v), "exons_checked").is_none());
}

#[test]
fn a_row_not_named_gene_exon_n_makes_the_section_unreadable() {
    let d = folder(
        "bad-name",
        "mosdepth",
        &Plan {
            body: &|_| 1.0,
            exon: &|_| 1.0,
        },
        false,
    );
    d.put_gz(
        "mosdepth/S_callability_exons.bed.gz",
        &format!("{HEAD}chr1\t10\t20\tBRCA1\t10\n"),
    );
    let v = collect(&d);
    assert_eq!(st(at(section(&v), "state")), "unreadable");
    assert!(
        st(at(section(&v), "note"))
            .contains("S_callability_exons.bed.gz: \"BRCA1\" is not named GENE:exonN"),
        "{:?}",
        section(&v)
    );
}

#[test]
fn exon_rows_of_genes_outside_the_catalog_are_left_out() {
    let d = folder(
        "other",
        "mosdepth",
        &Plan {
            body: &|_| 1.0,
            exon: &|_| 1.0,
        },
        false,
    );
    let mut rows = exons();
    let catalog_exons = hard_exons() as f64;
    rows.push((
        "NOT_A_CATALOG_GENE:exon1".into(),
        "NOT_A_CATALOG_GENE".into(),
        "chr1".into(),
        10,
        20,
    ));
    put_exons(&d, "mosdepth", &rows, &|x, n| {
        if x.starts_with("NOT_A_CATALOG_GENE") {
            0
        } else {
            n
        }
    });
    let v = collect(&d);
    assert!(unread(&v, "not_read").is_empty());
    assert_eq!(num(at(data(&v), "exons_checked")), catalog_exons);
}

/// The note of an unreadable callability section.
fn unreadable_note(v: &Value) -> &str {
    assert_eq!(
        st(at(section(v), "state")),
        "unreadable",
        "{:?}",
        section(v)
    );
    st(at(section(v), "note"))
}

#[test]
fn an_exon_table_missing_a_coding_exon_makes_the_section_unreadable() {
    // Every gene and every exon present is read. One coding exon of a gene
    // read on its body has no row, so it was never measured: the gene must
    // not read as read. As with a gene table from another catalog, the
    // section is unreadable and says how to measure again.
    let gene = pick(false);
    let gone = second_exon(&gene);
    let all = exons();
    let (_, _, chrom, s, e) = all.iter().find(|x| x.0 == gone).unwrap().clone();
    let plan = Plan {
        body: &|_| 1.0,
        exon: &|_| 1.0,
    };
    let d = folder("exon-missing", "mosdepth", &plan, false);
    let rows: Vec<_> = all.iter().filter(|x| x.0 != gone).cloned().collect();
    put_exons(&d, "mosdepth", &rows, &|_, n| n);
    let v = collect(&d);
    let note = unreadable_note(&v);
    assert!(
        note.contains(&format!(
            "S_callability_exons.bed.gz has no row for {gone} at {chrom}:{s}-{e}: it was written from another assets/callability_exons.tsv; delete it and run step 16b again, without CALLABILITY_EXONS if you set it"
        )),
        "{note}"
    );

    // The exon has a row, at another interval (another transcript or
    // build of the table): the same.
    let d = folder("exon-moved", "mosdepth", &plan, false);
    let moved: Vec<_> = all
        .iter()
        .map(|x| {
            let mut x = x.clone();
            if x.0 == gone {
                x.3 += 100;
                x.4 += 100;
            }
            x
        })
        .collect();
    put_exons(&d, "mosdepth", &moved, &|_, n| n);
    let v = collect(&d);
    assert!(
        unreadable_note(&v).contains(&format!("has no row for {gone} at ")),
        "{:?}",
        section(&v)
    );

    // Control: the full table reads, and every gene is read.
    let v = collect(&folder("exon-complete", "mosdepth", &plan, true));
    assert_eq!(st(at(section(&v), "state")), "ok");
    assert!(unread(&v, "not_read").is_empty(), "{:?}", data(&v));
    assert_eq!(num(at(data(&v), "exons_checked")), hard_exons() as f64);
}

/// Writes step 16b's exon table under `layout` with `rows` in their order,
/// each exon with `ok(exon, bases)` of its bases at 10x.
fn put_exons(
    d: &Dir,
    layout: &str,
    rows: &[(String, String, String, i64, i64)],
    ok: &dyn Fn(&str, i64) -> i64,
) {
    let mut bed = String::from(HEAD);
    for (x, _, chrom, s, e) in rows {
        bed.push_str(&format!("{chrom}\t{s}\t{e}\t{x}\t{}\n", ok(x, e - s)));
    }
    d.put_gz(&format!("{layout}/S_callability_exons.bed.gz"), &bed);
}

/// The number N of an exon named `GENE:exonN`.
fn exon_number(x: &str) -> u64 {
    x.rsplit_once(":exon").unwrap().1.parse().unwrap()
}

#[test]
fn an_exon_just_under_90_percent_reads_exon_not_read() {
    // The first catalog gene with no owner and a coding exon of 100 or more
    // bases: at 100 bases or more, ceil(0.89 n) of n is at least 0.89 and
    // under 0.9, rounded to four decimals as the summary does.
    let ex = exons();
    let (bad, n) = genes()
        .into_iter()
        .filter(|g| g.4 == ".")
        .find_map(|g| {
            ex.iter()
                .find(|e| e.1 == g.0 && e.4 - e.3 >= 100)
                .map(|e| (e.0.clone(), e.4 - e.3))
        })
        .expect("a catalog gene with a coding exon of 100 bases");
    let gene = bad.rsplit_once(":exon").unwrap().0.to_owned();
    let under = (89 * n + 99) / 100;
    let plan = Plan {
        body: &|g| if g == gene { 0.95 } else { 1.0 },
        exon: &|_| 1.0,
    };
    let d = folder("exon-89", "mosdepth", &plan, false);
    put_exons(&d, "mosdepth", &ex, &|x, n| {
        if x == bad { under } else { n }
    });
    let v = collect(&d);
    let g = entry(&v, "not_read", &gene)
        .unwrap_or_else(|| panic!("{gene} is not listed as not read: {:?}", data(&v)));
    assert_eq!(st(at(g, "status")), "exon not read");
    let w = at(g, "worst_exon");
    assert_eq!(st(at(w, "exon")), bad);
    let s = num(at(w, "share"));
    assert!(
        (0.89..0.9).contains(&s),
        "the exon share is just under 0.9: {s}"
    );
    assert_eq!(unread(&v, "not_read").len(), 1, "every other gene was read");
}

#[test]
fn of_two_exons_tied_at_0_the_lower_exon_number_is_named() {
    // A gene with no owner and three or more coding exons: its second and
    // third exons by number read 0%, the rest 100%. The rows are written in
    // the table's order and reversed, so neither the first nor the last
    // tied row wins by its place.
    let ex = exons();
    let gene = genes()
        .into_iter()
        .find(|g| g.4 == "." && ex.iter().filter(|e| e.1 == g.0).count() >= 3)
        .expect("a catalog gene with three coding exons")
        .0;
    let mut own: Vec<&str> = ex
        .iter()
        .filter(|e| e.1 == gene)
        .map(|e| e.0.as_str())
        .collect();
    own.sort_by_key(|x| exon_number(x));
    let (second, third) = (own[1].to_owned(), own[2].to_owned());
    let plan = Plan {
        body: &|g| if g == gene { 0.95 } else { 1.0 },
        exon: &|_| 1.0,
    };
    let mut reversed = ex.clone();
    reversed.reverse();
    for (tag, rows) in [("tie", &ex), ("tie-reversed", &reversed)] {
        let d = folder(tag, "mosdepth", &plan, false);
        put_exons(&d, "mosdepth", rows, &|x, n| {
            if x == second || x == third { 0 } else { n }
        });
        let v = collect(&d);
        let g = entry(&v, "not_read", &gene)
            .unwrap_or_else(|| panic!("{tag}: {gene} is not listed as not read: {:?}", data(&v)));
        assert_eq!(st(at(g, "status")), "exon not read");
        assert_eq!(
            st(at(at(g, "worst_exon"), "exon")),
            second,
            "{tag}: of {second} and {third}, both at 0%, the lower number is named"
        );
    }
}

#[test]
fn a_gene_not_read_on_its_body_with_every_exon_read_names_no_exon() {
    let gene = pick(false);
    let plan = Plan {
        body: &|g| if g == gene { 0.5 } else { 1.0 },
        exon: &|_| 1.0,
    };
    let v = collect(&folder("body-only", "mosdepth", &plan, true));
    let g = entry(&v, "not_read", &gene).unwrap();
    assert_eq!(st(at(g, "status")), "not read");
    assert!(
        get(g, "worst_exon").is_none(),
        "an exon is named only when it was not read: {g:?}"
    );
}

/// The collector must classify the integer counts before serializing a share.
#[test]
fn raw_callability_cutoff_for_bodies_and_exons() {
    use og_summary::collect::sections::{Callability, CatalogRow, Data};

    let cases = [
        ("below", 8_999, 10_000, false),
        ("rounds-up", 17_999, 20_000, false),
        ("body-real-length", 7_512, 8_347, false),
        ("exon-real-length", 10_844, 12_049, false),
        ("equal", 9, 10, true),
        ("above", 22_501, 25_000, true),
        ("tiny-positive", 1, 50_000, false),
        ("empty", 0, 0, false),
        ("one-base", 1, 1, true),
    ];
    let catalog = |gene: &str| CatalogRow {
        gene: gene.into(),
        hgnc_id: ".".into(),
        chrom: "chr1".into(),
        start: "0".into(),
        reasons: "segdup".into(),
        owner: ".".into(),
        table: None,
    };
    let mut failures = Vec::new();
    for (tag, callable, total, read) in cases {
        let d = Dir::new(tag);
        d.put_gz(
            "mosdepth/S_callability.bed.gz",
            &format!("{HEAD}chr1\t0\t{total}\tBODY\t{callable}\nchr1\t0\t10\tEXON\t10\n"),
        );
        d.put_gz(
            "mosdepth/S_callability_exons.bed.gz",
            &format!("{HEAD}chr1\t0\t{total}\tEXON:exon1\t{callable}\n"),
        );
        let collected = Callability::read(
            &[catalog("BODY"), catalog("EXON")],
            d.0.join("mosdepth/S_callability.bed.gz").to_str().unwrap(),
        )
        .unwrap();
        let data = Data::Callability(collected).to_json();
        let Value::Array(unread) = at(&data, "not_read") else {
            panic!("{data:?}");
        };
        for (gene, status) in [("BODY", "not read"), ("EXON", "exon not read")] {
            let row = unread.iter().find(|g| st(at(g, "gene")) == gene);
            if read {
                if row.is_some() {
                    failures.push(format!("{tag} {gene}: expected read, got {row:?}"));
                }
            } else if let Some(row) = row {
                assert_eq!(st(at(row, "status")), status, "{tag} {gene}");
                let share = if gene == "EXON" {
                    num(at(at(row, "worst_exon"), "share"))
                } else {
                    num(at(row, "share"))
                };
                assert!(share < 0.9, "{tag} {gene}: {share}");
                if (share > 0.0) != (callable != 0) {
                    failures.push(format!(
                        "{tag} {gene}: {callable}/{total} serialized as {share}"
                    ));
                }
            } else {
                failures.push(format!(
                    "{tag} {gene}: {callable}/{total} was reported read"
                ));
            }
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

#[test]
fn worst_exon_uses_raw_shares_when_display_precision_ties() {
    use og_summary::collect::sections::{Callability, CatalogRow};

    let d = Dir::new("raw-worst-exon");
    d.put_gz(
        "mosdepth/S_callability.bed.gz",
        &format!("{HEAD}chr1\t0\t100000\tGENE\t100000\n"),
    );
    d.put_gz(
        "mosdepth/S_callability_exons.bed.gz",
        &format!("{HEAD}chr1\t0\t100000\tGENE:exon1\t89912\nchr1\t0\t20000\tGENE:exon2\t17982\n"),
    );
    let report = Callability::read(
        &[CatalogRow {
            gene: "GENE".into(),
            hgnc_id: ".".into(),
            chrom: "chr1".into(),
            start: "0".into(),
            reasons: "segdup".into(),
            owner: ".".into(),
            table: None,
        }],
        d.0.join("mosdepth/S_callability.bed.gz").to_str().unwrap(),
    )
    .unwrap();
    assert_eq!(
        report.genes[0].worst_exon.as_ref().unwrap().exon,
        "GENE:exon2"
    );
}

/// The entry of `gene` in the clinical panel's `key` (`read` or `not_read`).
fn panel_entry<'a>(v: &'a Value, key: &str, gene: &str) -> Option<&'a Value> {
    let Value::Array(rows) = at(at(data(v), "clinical_panel"), key) else {
        panic!("{key}: {:?}", data(v));
    };
    rows.iter().find(|g| st(at(g, "gene")) == gene)
}

/// Each ACMG SF gene, and each CPIC gene but the mitochondrial MT-RNR1, is in
/// the catalog with its coding exons.
#[test]
fn every_acmg_sf_and_cpic_gene_is_measured() {
    let exons = exons();
    let genes = genes();
    let acmg = asset("acmg_sf.tsv");
    assert_eq!(acmg.len() - 1, 84);
    let cpic = asset("ownhealth/cpic_genes.tsv");
    for g in acmg[1..].iter().chain(&cpic[1..]).map(|r| r[0].as_str()) {
        let measured = genes.iter().any(|x| x.0 == g) && exons.iter().any(|x| x.1 == g);
        assert_eq!(measured, g != "MT-RNR1", "{g}");
    }
    assert_eq!(panel().len(), 94);
}

/// A clinical gene that is not hard to read is judged as the others are, and
/// is named apart: an unread TP53 is in no list of hard-to-read genes.
#[test]
fn a_clinical_gene_has_its_own_reading_apart_from_the_hard_genes() {
    let plan = Plan {
        body: &|g| if g == "MLH1" { 0.0 } else { 1.0 },
        exon: &|x| match x {
            "TP53:exon5" => 0.0,
            x if x.starts_with("MLH1:") => 0.0,
            _ => 1.0,
        },
    };
    let v = collect(&folder("panel", "mosdepth", &plan, true));
    let tp53 = panel_entry(&v, "not_read", "TP53").unwrap();
    assert_eq!(st(at(tp53, "status")), "exon not read");
    assert_eq!(st(at(at(tp53, "worst_exon"), "exon")), "TP53:exon5");
    let mlh1 = panel_entry(&v, "not_read", "MLH1").unwrap();
    assert_eq!(st(at(mlh1, "status")), "not read");
    assert_eq!(num(at(mlh1, "share")), 0.0);
    let ldlr = panel_entry(&v, "read", "LDLR").unwrap();
    let coding = exons().iter().filter(|x| x.1 == "LDLR").count();
    assert_eq!(num(at(ldlr, "exons")), coding as f64);
    for g in ["TP53", "MLH1"] {
        assert!(panel_entry(&v, "read", g).is_none(), "{g}");
        assert!(entry(&v, "not_read", g).is_none(), "{g}");
    }
    assert!(unread(&v, "not_read").is_empty());
    // PMS2 is on the ACMG SF list and hard to read: it stays with those.
    assert!(!panel().contains(&"PMS2".to_owned()));
}

/// Tables that step 16b wrote before it measured the clinical genes still give
/// the hard-to-read genes, with the catalog ID those summaries had, and say
/// nothing about the others. A table that lacks only some of them was
/// written from another catalog.
#[test]
fn a_table_from_before_the_clinical_genes_still_reads() {
    let all = Plan {
        body: &|_| 1.0,
        exon: &|_| 1.0,
    };
    let panel = panel();
    let write = |tag: &str, gone: &[String], no_exons: &[String]| {
        let d = folder(tag, "mosdepth", &all, false);
        let mut bed = String::from(HEAD);
        for (g, chrom, s, e, _) in genes().iter().filter(|g| !gone.contains(&g.0)) {
            bed.push_str(&format!("{chrom}\t{s}\t{e}\t{g}\t{}\n", e - s));
        }
        d.put_gz("mosdepth/S_callability.bed.gz", &bed);
        let rows: Vec<_> = exons()
            .into_iter()
            .filter(|x| !no_exons.contains(&x.1))
            .collect();
        put_exons(&d, "mosdepth", &rows, &|_, n| n);
        collect(&d)
    };
    let v = write("panel-before", &panel, &panel);
    assert_eq!(st(at(section(&v), "state")), "ok", "{:?}", section(&v));
    assert!(get(data(&v), "clinical_panel").is_none());
    // As tests/parity/golden/summary-collect/full/full.json has it.
    assert_eq!(
        st(at(data(&v), "catalog_id")),
        "335cf7f7f3bd87c4a93d70cf51851f876ed6d72c885965adb50294dc9ab2123d"
    );
    assert_eq!(num(at(data(&v), "catalog_genes")), 2553.0);
    // One table from before them and one from after: the exon table may hold an
    // unread exon of TP53, so the two are not read as a run from before.
    let v = write("panel-new-exons", &panel, &[]);
    assert!(
        unreadable_note(&v).contains("S_callability.bed.gz has no row for "),
        "{:?}",
        section(&v)
    );
    let v = write("panel-old-exons", &[], &panel);
    assert!(
        unreadable_note(&v).contains("S_callability_exons.bed.gz has no row for "),
        "{:?}",
        section(&v)
    );
    let v = write("panel-part", &["TP53".to_owned()], &[]);
    assert!(
        unreadable_note(&v).contains("S_callability.bed.gz has no row for TP53"),
        "{:?}",
        section(&v)
    );
}

/// An exon table that leaves out a coding exon says nothing of it, however well
/// it reads the others: TP53 with 9 of its 10 exons is not read. That holds
/// when the assets folder has no exon catalog (a report task given only some of
/// the assets), when an exon is there twice, and when the folder's own catalog
/// lacks the exon too.
#[test]
fn an_exon_table_with_a_coding_exon_missing_shows_no_read_gene() {
    let missing = "TP53:exon5";
    let all = exons();
    let tp53: Vec<_> = all.iter().filter(|x| x.1 == "TP53").cloned().collect();
    assert_eq!(tp53.len(), 10);
    let mut rows: Vec<_> = all.iter().filter(|x| x.0 != missing).cloned().collect();
    let plan = Plan {
        body: &|_| 1.0,
        exon: &|_| 1.0,
    };
    let write = |tag: &str, rows: &[(String, String, String, i64, i64)], catalog: Option<&str>| {
        let d = folder(tag, "mosdepth", &plan, false);
        put_exons(&d, "mosdepth", rows, &|_, n| n);
        let assets = d.0.join("assets");
        fs::create_dir_all(&assets).unwrap();
        for name in ["callability_genes.tsv", "paralog_loci.tsv"] {
            fs::copy(format!("{REPO}/assets/{name}"), assets.join(name)).unwrap();
        }
        if let Some(text) = catalog {
            fs::write(assets.join("callability_exons.tsv"), text).unwrap();
        }
        let v = collect_with(&d, assets.to_str().unwrap().to_owned());
        (d, v)
    };
    let shipped = fs::read_to_string(format!("{REPO}/assets/callability_exons.tsv")).unwrap();
    let want = format!("S_callability_exons.bed.gz has no row for {missing} at chr17:");
    let (_d, v) = write("exon-gone-no-catalog", &rows, None);
    assert!(unreadable_note(&v).contains(&want), "{:?}", section(&v));
    let (_d, v) = write("exon-gone", &rows, Some(&shipped));
    assert!(unreadable_note(&v).contains(&want), "{:?}", section(&v));
    rows.push(tp53[0].clone());
    assert_eq!(rows.len(), all.len());
    let (_d, v) = write("exon-twice", &rows, None);
    let twice = format!(
        "S_callability_exons.bed.gz has more than one row for {}",
        tp53[0].0
    );
    assert!(unreadable_note(&v).contains(&twice), "{:?}", section(&v));
    rows.pop();
    let short: String = shipped
        .split_inclusive('\n')
        .filter(|l| !l.starts_with(&format!("{missing}\t")))
        .collect();
    let (_d, v) = write("exon-gone-everywhere", &rows, Some(&short));
    assert!(panel_entry(&v, "read", "TP53").is_none());
    let row = panel_entry(&v, "not_read", "TP53").unwrap();
    assert_eq!(st(at(row, "status")), "coding exons not measured");
    // Ten rows are not the ten exons: the missing one's place is taken by exon 2
    // under another number, or by its own name at exon 2's place.
    let exon2 = tp53.iter().find(|x| x.0 == "TP53:exon2").unwrap();
    for (tag, name) in [("exon-other", "TP53:exon99"), ("exon-moved", missing)] {
        let mut rows = rows.clone();
        rows.push((
            name.to_owned(),
            exon2.1.clone(),
            exon2.2.clone(),
            exon2.3,
            exon2.4,
        ));
        assert_eq!(rows.len(), all.len());
        let (_d, v) = write(tag, &rows, Some(&short));
        assert!(panel_entry(&v, "read", "TP53").is_none(), "{tag}");
        let row = panel_entry(&v, "not_read", "TP53").unwrap();
        assert_eq!(st(at(row, "status")), "coding exons not measured", "{tag}");
    }
    // An exon has one name, so another spelling of exon 2 is no other exon.
    for name in [
        "TP53:exon02",
        "TP53:exon+2",
        "TP53:exon0",
        "TP53:exon100000",
    ] {
        let mut rows = rows.clone();
        rows.push((
            name.to_owned(),
            exon2.1.clone(),
            exon2.2.clone(),
            exon2.3,
            exon2.4,
        ));
        let (_d, v) = write("exon-spelling", &rows, Some(&short));
        let want = format!("S_callability_exons.bed.gz: \"{name}\" is not named GENE:exonN");
        assert!(unreadable_note(&v).contains(&want), "{:?}", section(&v));
    }
    // The control: each exon is there.
    let (_d, v) = write("exon-all", &all, None);
    assert_eq!(
        num(at(panel_entry(&v, "read", "TP53").unwrap(), "exons")),
        10.0
    );
}

/// An exome's gene has the share of its coding exons summed, so a second row
/// for an exon would count its bases twice. TP53 with exon 5 unread must not
/// get a higher share from more rows of exon 4, nor pass on a second row that
/// says exon 5 was read: the section is unreadable and names the exon.
#[test]
fn an_exon_with_more_than_one_row_cannot_raise_the_callable_share() {
    let unread = "TP53:exon5";
    let plan = Plan {
        body: &|_| 1.0,
        exon: &|_| 1.0,
    };
    let row = |x: &(String, String, String, i64, i64), ok: i64| {
        format!("{}\t{}\t{}\t{}\t{ok}\n", x.2, x.3, x.4, x.0)
    };
    let all = exons();
    let bed: String = std::iter::once(HEAD.to_owned())
        .chain(
            all.iter()
                .map(|x| row(x, if x.0 == unread { 0 } else { x.4 - x.3 })),
        )
        .collect();
    let write = |tag: &str, more: &str| {
        let d = folder(tag, "mosdepth", &plan, false);
        fs::write(d.0.join("run_manifest.tsv"), "run\tmodel_type\tWES\n").unwrap();
        d.put_gz(
            "mosdepth/S_callability_exons.bed.gz",
            &format!("{bed}{more}"),
        );
        collect(&d)
    };
    let exon = |name: &str| all.iter().find(|x| x.0 == name).unwrap();

    // One row each: the share is the read bases of the ten exons.
    let v = write("share-once", "");
    let bases = |keep: &dyn Fn(&str) -> bool| -> i64 {
        all.iter()
            .filter(|x| x.1 == "TP53" && keep(&x.0))
            .map(|x| x.4 - x.3)
            .sum()
    };
    let want = bases(&|x| x != unread) as f64 / bases(&|_| true) as f64;
    let tp53 = panel_entry(&v, "not_read", "TP53").unwrap();
    assert!((num(at(tp53, "share")) - want).abs() < 1e-4, "{tp53:?}");

    let exon4 = exon("TP53:exon4");
    let exon5 = exon(unread);
    for (tag, more, name) in [
        (
            "share-exon4",
            row(exon4, exon4.4 - exon4.3).repeat(3),
            "TP53:exon4",
        ),
        ("share-exon5", row(exon5, exon5.4 - exon5.3), unread),
    ] {
        let v = write(tag, &more);
        let want = format!("S_callability_exons.bed.gz has more than one row for {name};");
        assert!(unreadable_note(&v).contains(&want), "{:?}", section(&v));
    }
}

/// Without the exon table a clinical gene's body cannot stand for its coding
/// exons: the gene is not read, and the row says why.
#[test]
fn a_clinical_gene_without_measured_exons_is_not_read() {
    let plan = Plan {
        body: &|_| 1.0,
        exon: &|_| 1.0,
    };
    let v = collect(&folder("panel-no-exons", "mosdepth", &plan, false));
    let tp53 = panel_entry(&v, "not_read", "TP53").unwrap();
    assert_eq!(st(at(tp53, "status")), "coding exons not measured");
    assert!(panel_entry(&v, "read", "TP53").is_none());
}

/// A table that step 16b wrote from another exon catalog can hold more rows of
/// a gene than it has coding exons. They are not counted, so the summary has
/// the number og-facts compares with, and TP53 stays read.
#[test]
fn a_row_that_is_no_coding_exon_of_its_gene_is_not_counted() {
    let plan = Plan {
        body: &|_| 1.0,
        exon: &|_| 1.0,
    };
    let of = |gene: &str| exons().iter().filter(|x| x.1 == gene).count() as f64;
    let read = |v: &Value| num(at(panel_entry(v, "read", "TP53").unwrap(), "exons"));
    let hard = hard_exons() as f64;
    for bases in [0, 50] {
        let d = folder("extra-exon", "mosdepth", &plan, false);
        let mut rows = exons();
        for gene in ["TP53", "PMS2"] {
            let x = rows.iter().find(|x| x.1 == gene).unwrap().clone();
            rows.push((
                format!("{gene}:exon99"),
                gene.into(),
                x.2,
                x.3 - 100,
                x.3 - 50,
            ));
        }
        put_exons(&d, "mosdepth", &rows, &|x, n| {
            if x.ends_with(":exon99") { bases } else { n }
        });
        let v = collect(&d);
        assert_eq!(read(&v), of("TP53"));
        assert_eq!(num(at(data(&v), "exons_checked")), hard);
        assert!(entry(&v, "not_read", "PMS2").is_none(), "{v:?}");
    }
    // Control: an unread coding exon of the same table still counts.
    let d = folder("extra-exon-control", "mosdepth", &plan, false);
    put_exons(&d, "mosdepth", &exons(), &|x, n| {
        if x == "TP53:exon5" { 0 } else { n }
    });
    assert!(panel_entry(&collect(&d), "not_read", "TP53").is_some());
}
