//! A fresh, annotated VCF, with and without the catalog copy.
use og_summary::collect::{Group, Input, post};
use pycompat::json::{Dump, Value, dumps};
use std::{fs, path::Path};
fn show(tag: &str, name: &str, status: &str, catalog: bool, flag: bool, want: &str) {
    let root = std::env::temp_dir().join(format!("og-str-{tag}-{}", std::process::id()));
    let _ = fs::remove_dir_all(&root);
    let dir = root.join("expansion_hunter");
    fs::create_dir_all(&dir).unwrap();
    let mark = if flag { ";STR_SHORT_READ_LIMIT" } else { "" };
    let second = if name == "TCF4" { 55 } else { 12 };
    let gt = if tag == "nocall" { "./." } else { "0/1" };
    let body = format!(
        concat!(
            "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n",
            "chr4\t1\t.\tC\t<STR>\t.\tPASS\tREPID={name};VARID={name};STR_STATUS={status}{mark};",
            "STR_NORMAL_MAX=26;STR_PATHOLOGIC_MIN=36\tGT:SO:REPCN:REPCI:ADSP:ADFL:ADIR\t",
            "{gt}:SPANNING/SPANNING:12/{second}:12-12/{second}-{second}:20/20:0/0:0/0\n",
        ),
        name = name,
        status = status,
        mark = mark,
        gt = gt,
        second = second,
    );
    fs::write(
        dir.join("S_eh.vcf"),
        body.replace(";STR_SHORT_READ_LIMIT", ""),
    )
    .unwrap();
    fs::write(dir.join("S_eh_stranger.vcf"), body).unwrap();
    if catalog {
        fs::write(
            dir.join("S_eh_catalog.json"),
            format!(r#"[{{"LocusId":"{name}","ShortReadLimit":"Detection limited here."}}]"#),
        )
        .unwrap();
    }
    let repo = Path::new(env!("CARGO_MANIFEST_DIR")).join("../..");
    let data = post::collect(&Input {
        sample: "S".into(),
        sample_dir: root.display().to_string(),
        declared_sex: None,
        assets: repo.join("assets").display().to_string(),
        group: Group::All,
        tables: repo.join("bin").display().to_string(),
    })
    .unwrap();
    fs::remove_dir_all(root).unwrap();
    let summary =
        og_render::model::Summary::parse(&dumps(&data, &Dump::default()).unwrap()).unwrap();
    let warning = "short reads may miss an expansion at this locus";
    let txt = og_render::text::report(&summary).unwrap();
    let html = og_render::html::report(&summary).unwrap();
    let row = txt
        .lines()
        .rev()
        .find(|line| line.trim_start().starts_with(name) && line.contains(want))
        .unwrap();
    let cell = html
        .split("<tr>")
        .find(|r| r.contains(&format!("<td>{name}</td>")))
        .unwrap()
        .split("</tr>")
        .next()
        .unwrap();
    assert!(cell.contains(&format!("<td>{want}</td>")));
    for part in [row, cell] {
        assert_eq!(part.contains(warning), catalog || flag);
        assert_eq!(part.contains("Detection limited here."), catalog);
    }
    let Value::Object(live) = og_live::results::build("S", &data, None).unwrap() else {
        panic!()
    };
    let Value::Array(chapters) = &live["chapters"] else {
        panic!()
    };
    let card = chapters
        .iter()
        .find_map(|chapter| {
            let Value::Object(chapter) = chapter else {
                return None;
            };
            let Value::Array(sections) = chapter.get("sections")? else {
                return None;
            };
            sections.iter().find_map(|section| {
                let Value::Object(card) = section else {
                    return None;
                };
                matches!(card.get("id"),Some(Value::Str(id)) if id=="expansions").then_some(card)
            })
        })
        .unwrap();
    let Value::Object(widget) = &card["widget"] else {
        panic!()
    };
    let Value::Array(loci) = &widget["loci"] else {
        panic!()
    };
    let Value::Object(gauge) = &loci[0] else {
        panic!()
    };
    assert_eq!(gauge["status"], Value::Str(want.into()));
    let Value::Object(table) = &card["table"] else {
        panic!()
    };
    let Value::Array(rows) = &table["rows"] else {
        panic!()
    };
    let Value::Array(row) = &rows[0] else {
        panic!()
    };
    let Value::Str(shown) = &row[2] else { panic!() };
    assert!(shown.contains(want));
    for part in [shown, &dumps(&loci[0], &Dump::default()).unwrap()] {
        assert_eq!(part.contains(warning), catalog || flag);
        assert_eq!(part.contains("Detection limited here."), catalog);
    }
    let findings = dumps(&live["findings"], &Dump::default()).unwrap();
    assert_eq!(
        findings.contains(warning),
        name == "TCF4" && (catalog || flag)
    );
    if name == "TCF4" {
        assert!(findings.contains("full-mutation range"));
        let input = format!(r#"{{"results":{{"findings":{findings}}}}}"#);
        let og_map::facts::Findings::Read(markers) =
            og_map::facts::parse(input.as_bytes()).unwrap().findings
        else {
            panic!()
        };
        assert!(
            markers.iter().any(|m| m.gene.as_deref() == Some(name)
                && m.title.contains(warning) == (catalog || flag))
        );
        let evidence = og_live::results::findings(&data).unwrap();
        assert_eq!(
            evidence.iter().any(|m| m.section == "expansions"
                && m.evidence.iter().any(|(_, v)| v.contains(warning))),
            catalog || flag
        );
        assert_eq!(findings.contains("Detection limited here."), catalog);
        assert_eq!(txt.matches(warning).count() >= 2, catalog || flag);
    }
}
const WITHHELD: &str = "not reliably tested by short reads";
#[test]
fn normal_tokens() {
    show("double", "ATXN7", "normal,normal", true, true, WITHHELD);
    show("single", "ATXN7", "normal", true, false, WITHHELD);
}
#[test]
fn flag_only() {
    show("flag", "ATXN7", "normal", false, true, WITHHELD);
}
#[test]
fn unmarked() {
    show("control", "HTT", "normal", false, false, "normal");
    show(
        "double-control",
        "HTT",
        "normal,normal",
        false,
        false,
        "normal,normal",
    );
}
#[test]
fn mixed_positive() {
    show(
        "unmarked-positive",
        "TCF4",
        "normal,full_mutation",
        false,
        false,
        "normal,full_mutation",
    );
    show(
        "flag-positive",
        "TCF4",
        "normal,full_mutation",
        false,
        true,
        "normal,full_mutation",
    );
    show(
        "positive",
        "TCF4",
        "normal,full_mutation",
        true,
        true,
        "normal,full_mutation",
    );
}
#[test]
fn no_call() {
    show("nocall", "ATXN7", "normal,normal", true, true, "no call");
}
