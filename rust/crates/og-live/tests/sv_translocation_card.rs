//! A translocation in the merged SV calls is one point on each of two
//! chromosomes. SURVIVOR writes the partner's position in END, so END is no
//! end of a stretch on the first chromosome: a clear finding elsewhere stays
//! clear in the JSON, both reports and the live page.
use og_summary::collect::{Group, Input, post};
use pycompat::json::{Dump, Value, dumps};
use std::{
    fs,
    io::Write,
    path::{Path, PathBuf},
};

const HEADER: &str =
    "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n";
const UNCLEAR: &str = "result unclear; confirm with clinical testing";

struct Scratch(PathBuf);

impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn put(root: &Path, relative: &str, content: &str) {
    let file = root.join(relative);
    fs::create_dir_all(file.parent().unwrap()).unwrap();
    fs::write(file, content).unwrap();
}

fn get<'a>(value: &'a Value, path: &[&str]) -> &'a Value {
    path.iter().fold(value, |v, k| match v {
        Value::Object(fields) => fields.get(*k).unwrap_or(&Value::Null),
        _ => &Value::Null,
    })
}

fn live_card(v: &Value) -> Option<&Value> {
    match v {
        Value::Array(v) => v.iter().find_map(live_card),
        Value::Object(_) if get(v, &["id"]) == &Value::Str("clinical-filter".into()) => Some(v),
        Value::Object(fields) => fields.values().find_map(live_card),
        _ => None,
    }
}

/// What a run shows about its secondary findings.
struct Seen {
    counted: Vec<String>,
    /// The whole card's data and the live page's card and findings.
    json: String,
    live: String,
    text: String,
    html: String,
}

/// Two genes with a homozygous pathogenic variant, and `sv` as the merged SV
/// calls (invented data; the variants need no reference genome here).
fn run(name: &str, sv: &str) -> Seen {
    let scratch = Scratch(
        std::env::temp_dir().join(format!("og-translocation-{name}-{}", std::process::id())),
    );
    let root = scratch.0.join("S");
    let hits = [
        ("chr1", 45_331_777, "MUTYH:4595", "MUTYH-associated_polyposis"),
        ("chr13", 51_950_111, "ATP7B:540", "Wilson_disease"),
    ]
    .map(|(chrom, pos, gene, disease)| {
        format!(
            "{chrom}\t{pos}\t.\tC\tT\t90\tPASS\tGENEINFO={gene};CLNSIG=Pathogenic;CLNREVSTAT=reviewed_by_expert_panel;CLNDN={disease}\tGT:GQ:DP:AD\t1/1:80:36:0,36\n"
        )
    })
    .concat();
    put(
        &root,
        "run_manifest.tsv",
        "run\ttools\tclinvar survivor_merge\n",
    );
    put(
        &root,
        "clinvar/S_clinvar_hits.vcf",
        &format!("{HEADER}{hits}"),
    );
    put(&root, "clinical/S_clinical.vcf.gz", HEADER);
    put(
        &root,
        "sv_merged/S_sv_consensus.vcf.gz",
        &format!("{HEADER}{sv}"),
    );
    let mut bgzf = og_io::bgzf::Writer::new(Vec::new(), std::num::NonZeroUsize::MIN).unwrap();
    bgzf.write_all(format!("{HEADER}{hits}").as_bytes())
        .unwrap();
    let data = bgzf.finish().unwrap();
    let index = og_io::tabix_write::build(data.as_slice()).unwrap();
    let pass = root.join("clinvar/S_pass.vcf.gz");
    fs::write(&pass, data).unwrap();
    index
        .write_tbi(&pass.with_extension("gz.tbi"), true)
        .unwrap();
    let v = post::collect(&Input {
        sample: "S".into(),
        sample_dir: root.to_str().unwrap().into(),
        declared_sex: None,
        assets: concat!(env!("CARGO_MANIFEST_DIR"), "/../../../assets").into(),
        group: Group::All,
        tables: concat!(env!("CARGO_MANIFEST_DIR"), "/../../../bin").into(),
    })
    .unwrap();
    let show = |v: &Value| dumps(v, &Dump::default()).unwrap();
    let summary = og_render::model::Summary::parse(&show(&v)).unwrap();
    let live = og_live::results::build("S", &v, None).unwrap();
    let card = get(&v, &["sections", "acmg_sf", "data"]);
    let Value::Array(rows) = get(card, &["clinvar_hits"]) else {
        panic!("{name}: no card in {}", show(&v))
    };
    Seen {
        counted: rows
            .iter()
            .map(|row| match get(row, &["gene"]) {
                Value::Str(gene) => gene.clone(),
                gene => panic!("{name}: {gene:?}"),
            })
            .collect(),
        json: show(card),
        live: format!(
            "{}\n{}",
            show(live_card(&live).unwrap()),
            show(get(&live, &["findings"]))
        ),
        text: og_render::text::report(&summary).unwrap(),
        html: og_render::html::report(&summary).unwrap(),
    }
}

/// One merged row between two chromosomes, as SURVIVOR 1.0.7 writes it: the
/// ALT holds one caller's partner position, END another's.
fn junction(alt: &str, info: &str) -> String {
    format!(
        "chr13\t32000150\tBND00000123\tN\t{alt}\t90\tPASS\tSUPP=2;SUPP_VEC=11;SVLEN=0;SVTYPE=TRA;SVMETHOD=SURVIVOR1.0.7;{info};CIPOS=-150,0;CIEND=-130,0;STRANDS=++\tGT\t0/1\n"
    )
}

#[test]
fn a_translocation_elsewhere_leaves_both_findings_counted() {
    let without = run("without", "");
    assert_eq!(without.counted, ["MUTYH", "ATP7B"]);
    assert!(without.text.contains("2 ClinVar P/LP"), "{}", without.text);
    assert!(!without.json.contains(UNCLEAR), "{}", without.json);
    for (name, sv) in [
        // END is smaller than POS: the row is well formed all the same.
        (
            "below",
            junction("N[chr1:8000000[", "CHR2=chr1;END=8000130"),
        ),
        // END is larger than POS: no stretch over ATP7B on chr13.
        (
            "above",
            junction("N[chr1:90000000[", "CHR2=chr1;END=90000130"),
        ),
        // Without brackets, CHR2 and END alone name the partner.
        ("symbolic", junction("<TRA>", "CHR2=chr1;END=90000130")),
    ] {
        let seen = run(name, &sv);
        assert_eq!(seen.counted, ["MUTYH", "ATP7B"], "{name}: {}", seen.json);
        assert_eq!(seen.json, without.json, "{name}");
        assert_eq!(seen.live, without.live, "{name}");
        assert!(seen.text.contains("2 ClinVar P/LP"), "{name}");
        for (page, shown, clear) in [
            ("text", &seen.text, &without.text),
            ("html", &seen.html, &without.html),
        ] {
            for said in ["two pathogenic alleles", UNCLEAR] {
                assert_eq!(
                    shown.matches(said).count(),
                    clear.matches(said).count(),
                    "{name} {page}: {said}"
                );
            }
            assert!(shown.contains("two pathogenic alleles"), "{name} {page}");
            assert!(!shown.contains("malformed row"), "{name} {page}");
        }
    }
}

#[test]
fn a_breakpoint_on_a_finding_still_makes_it_unclear() {
    // Either caller's partner position on the MUTYH variant, and the first
    // chromosome's own point on the ATP7B variant.
    for (name, sv, counted) in [
        (
            "alt-point",
            junction("N[chr1:45331777[", "CHR2=chr1;END=45331900"),
            "ATP7B",
        ),
        (
            "end-point",
            junction("N[chr1:45331700[", "CHR2=chr1;END=45331777"),
            "ATP7B",
        ),
        (
            "own-point",
            junction("N[chr1:8000000[", "CHR2=chr1;END=8000130")
                .replace("chr13\t32000150", "chr13\t51950111"),
            "MUTYH",
        ),
    ] {
        let seen = run(name, &sv);
        assert_eq!(seen.counted, [counted], "{name}: {}", seen.json);
        assert!(seen.json.contains(UNCLEAR), "{name}: {}", seen.json);
    }
}

#[test]
fn a_break_inside_a_gene_makes_only_that_gene_unclear() {
    // ATP7B is chr13:51930436-52012198 and MUTYH chr1:45329163-45340893. No
    // break here is on a variant.
    let own = |pos: &str, end: i64| {
        junction(&format!("N[chr7:{end}["), &format!("CHR2=chr7;END={end}"))
            .replace("chr13\t32000150", &format!("chr13\t{pos}"))
    };
    let partner =
        |alt: i64, end: i64| junction(&format!("N[chr1:{alt}["), &format!("CHR2=chr1;END={end}"));
    for (name, sv, counted) in [
        // The row's own chromosome, with END below and above POS.
        ("own-below", own("52000000", 8_000_000), &["MUTYH"][..]),
        ("own-above", own("52000000", 90_000_000), &["MUTYH"]),
        ("own-first-base", own("51930436", 8_000_000), &["MUTYH"]),
        (
            "own-outside",
            own("51930435", 8_000_000),
            &["MUTYH", "ATP7B"],
        ),
        // The partner chromosome, with either caller's position in the gene.
        ("mate", partner(45_340_000, 45_340_000), &["ATP7B"]),
        ("mate-alt", partner(45_340_893, 45_340_894), &["ATP7B"]),
        ("mate-end", partner(45_340_894, 45_340_893), &["ATP7B"]),
        // The partner's chromosome without "chr", and a row that names the
        // ALT's and CHR2's chromosome differently: a break on each.
        (
            "names",
            junction("N[1:45340000[", "CHR2=1;END=45340000"),
            &["ATP7B"],
        ),
        (
            "names-outside",
            junction("N[1:8000000[", "CHR2=1;END=8000130"),
            &["MUTYH", "ATP7B"],
        ),
        (
            "two-partners-alt",
            junction("N[chr1:45340000[", "CHR2=chr2;END=8000130"),
            &["ATP7B"],
        ),
        (
            "two-partners-end",
            junction("N[chr2:8000000[", "CHR2=chr1;END=45340000"),
            &["ATP7B"],
        ),
        (
            "two-partners-outside",
            junction("N[chr2:8000000[", "CHR2=chr1;END=8000130"),
            &["MUTYH", "ATP7B"],
        ),
        (
            "mate-outside",
            partner(45_340_894, 45_340_894),
            &["MUTYH", "ATP7B"],
        ),
    ] {
        let seen = run(name, &sv);
        assert_eq!(seen.counted, counted, "{name}: {}", seen.json);
        assert_eq!(
            seen.json.contains(UNCLEAR),
            counted.len() == 1,
            "{name}: {}",
            seen.json
        );
        assert!(!seen.text.contains("malformed row"), "{name}");
    }
}

/// Junctions from the merged SV file of the public sample HG002 (SURVIVOR
/// 1.0.7, first eight columns). END is below POS in the first three.
const HG002: &str = "\
chr10\t119009618\tBND00020444\tN\tN[chr1:46246261[\t405\tPASS\tSUPP=2;SUPP_VEC=110;SVLEN=0;SVTYPE=TRA;SVMETHOD=SURVIVOR1.0.7;CHR2=chr1;END=46246261;CIPOS=0,0;CIEND=0,0;STRANDS=++
chr11\t23987614\tBND00020990\tN\tN[chr5:16982927[\t673\tPASS\tSUPP=2;SUPP_VEC=110;SVLEN=0;SVTYPE=TRA;SVMETHOD=SURVIVOR1.0.7;CHR2=chr5;END=16982928;CIPOS=0,47;CIEND=-1,0;STRANDS=++
chr12\t85726527\tBND00023063\tN\tN[chr3:49404095[\t719\tPASS\tSUPP=2;SUPP_VEC=110;SVLEN=0;SVTYPE=TRA;SVMETHOD=SURVIVOR1.0.7;CHR2=chr3;END=49404095;CIPOS=0,0;CIEND=0,0;STRANDS=--
chr6\t22620037\tBND00012050\tN\tN[chr2:108181221[\t513\tPASS\tSUPP=2;SUPP_VEC=110;SVLEN=0;SVTYPE=TRA;SVMETHOD=SURVIVOR1.0.7;CHR2=chr2;END=108181275;CIPOS=0,208;CIEND=-54,0;STRANDS=++
";

#[test]
fn the_junctions_of_a_real_genome_leave_clear_findings_clear() {
    let rows: String = HG002
        .lines()
        .map(|row| format!("{row}\tGT\t0/1\n"))
        .collect();
    let (seen, without) = (run("hg002", &rows), run("hg002-without", ""));
    assert_eq!(seen.counted, ["MUTYH", "ATP7B"], "{}", seen.json);
    assert_eq!(seen.json, without.json);
}

#[test]
fn a_same_chromosome_inversion_and_a_broken_partner_read_as_before() {
    let inversion =
        "chr13\t32000150\tI1\tN\t<INV>\t90\tPASS\tSVTYPE=INV;CHR2=chr13;END=90000130\tGT\t0/1\n";
    let seen = run("inversion", inversion);
    assert_eq!(seen.counted, ["MUTYH"], "{}", seen.json);
    for (name, sv) in [
        // An ALT with no position and a translocation with no partner position.
        ("alt", junction("N[chr1:x[", "CHR2=chr1;END=8000130")),
        ("no-end", junction("<TRA>", "CHR2=chr1")),
        ("zero-end", junction("<TRA>", "CHR2=chr1;END=0")),
        // One chromosome under two names is still one chromosome.
        (
            "one-chromosome",
            junction("N[13:8000130[", "CHR2=13;END=8000130"),
        ),
        // A stretch that ends before it starts is still malformed.
        ("span", inversion.replace("END=90000130", "END=8000130")),
    ] {
        let seen = run(name, &sv);
        assert_eq!(seen.counted, [""; 0], "{name}: {}", seen.json);
        assert!(seen.text.contains("1 malformed row(s)"), "{name}");
    }
}

#[test]
fn an_insertion_without_end_is_one_point() {
    // Without END the length of the inserted bases is no stretch: only a
    // variant at POS itself is touched.
    for (name, pos, kind, counted) in [
        ("ins", 40_000_000, "INS", &["MUTYH", "ATP7B"][..]),
        ("ins-kind", 40_000_000, "INS:ME", &["MUTYH", "ATP7B"]),
        ("ins-near", 51_950_100, "INS", &["MUTYH", "ATP7B"]),
        ("ins-at", 51_950_111, "INS", &["MUTYH"]),
        // A deletion with neither END nor SVLEN is still malformed.
        ("del", 40_000_000, "DEL", &[]),
    ] {
        let length = if kind == "DEL" { "" } else { ";SVLEN=300" };
        let seen = run(
            &format!("point-{name}"),
            &format!("chr13\t{pos}\tI1\tN\t<{kind}>\t90\tPASS\tSVTYPE={kind}{length}\tGT\t0/1\n"),
        );
        assert_eq!(seen.counted, counted, "{name}: {}", seen.json);
        assert_eq!(seen.text.contains("malformed row"), kind == "DEL", "{name}");
    }
}
