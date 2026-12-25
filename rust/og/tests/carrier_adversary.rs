//! One changed copy in a gene with a dominant condition is never told as
//! "carrier, not affected", on any surface.
//!
//! Every gene `assets/carrier_genes.tsv` marks dominant gets one invented
//! heterozygous P/LP hit. The hits run through the summary, the live page and
//! the OwnHealth export as in a real run, once per kind of condition name
//! ClinVar gives a record. Recessive genes run beside them: their hits have to
//! stay carrier findings, so a run that loses every row cannot pass.
//!
//! The same surfaces, with both reports, read CPSR's table, and a combined
//! allele that `og clinvar join-adjacent` built from two calls.
use og_clinvar::join::{self, Mode, WINDOW};
use og_facts::build::Genome;
use og_facts::panels::Panels;
use og_io::bgzf;
use og_summary::collect::{Group, Input, post};
use pycompat::json::{Dump, Value, dumps};
use std::collections::{BTreeMap, BTreeSet};
use std::io::Write;
use std::{fs, path::PathBuf};

const REPO: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../..");

/// Dominant disease genes the list has to mark, named one by one: the test
/// must not follow the list when the list is wrong.
const DOMINANT: [&str; 15] = [
    "PTPN11", "SOD1", "PSEN1", "RHO", "SCN1A", "FH", "ATM", "PROC", "BRIP1", "PROS1", "BRCA2",
    "PALB2", "MLH1", "LDLR", "RYR1",
];
/// Genes the list does not mark, in which one changed copy still has a
/// reported risk of its own.
const RISK: [&str; 3] = ["MBD4", "NBN", "CASQ2"];
/// Genes with a recessive condition only.
const RECESSIVE: [&str; 6] = ["CFTR", "HEXA", "PAH", "GALT", "ATP7B", "BLM"];
const ARG75TRP: (&str, u64, &str, &str) = ("chr13", 20_189_359, "G", "A");
/// Why the export may leave a hit of [`listed`] out, instead of a fact.
const LEFT_OUT: [&str; 2] = [
    "the ClinVar condition needs review before assigning a panel condition",
    "which gates its lookups",
];

struct Scratch(PathBuf);

impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

/// `A` at every base, and p.Arg75Trp's reference base at its site.
struct AllA;

impl Genome for AllA {
    fn get(&mut self, chrom: &str, beg: u64, end: u64) -> Result<Vec<u8>, String> {
        Ok((beg..end)
            .map(|p| match (chrom, p + 1) {
                ("chr13", 20_189_359) => b'G',
                _ => b'A',
            })
            .collect())
    }
}

struct Gene {
    name: String,
    chrom: String,
    pos: u64,
    condition: String,
    dominant: bool,
}

impl Gene {
    /// One changed copy of it is never told as a carrier's.
    fn review(&self) -> bool {
        self.dominant || RISK.contains(&self.name.as_str())
    }
}

/// The autosomal recessive rows of the list, each with a site of its own.
fn listed() -> Vec<Gene> {
    let text = fs::read_to_string(format!("{REPO}/assets/carrier_genes.tsv")).unwrap();
    let mut taken = BTreeSet::new();
    text.lines()
        .filter(|l| !l.starts_with('#'))
        .skip(1)
        .map(|l| l.split('\t').collect::<Vec<_>>())
        .filter(|r| r[4] == "AR")
        .map(|r| {
            let mut pos = r[2].parse::<u64>().unwrap() + 5;
            while !taken.insert((r[1].to_owned(), pos)) {
                pos += 1;
            }
            let condition = r[6].split("; and ").next().unwrap();
            Gene {
                name: r[0].to_owned(),
                chrom: r[1].to_owned(),
                pos,
                condition: condition.replace(' ', "_").replace([';', '='], ","),
                dominant: r[8] != ".",
            }
        })
        .collect()
}

fn field<'a>(v: &'a Value, path: &[&str]) -> Option<&'a Value> {
    path.iter().try_fold(v, |v, key| match v {
        Value::Object(o) => o.get(*key),
        _ => None,
    })
}

fn text<'a>(v: &'a Value, path: &[&str]) -> &'a str {
    match field(v, path) {
        Some(Value::Str(s)) => s,
        _ => "",
    }
}

fn list<'a>(v: &'a Value, path: &[&str]) -> &'a [Value] {
    match field(v, path) {
        Some(Value::Array(a)) => a,
        _ => &[],
    }
}

/// What the three surfaces say of one run, by gene.
struct Told {
    /// The genes of the summary's carrier findings.
    carriers: BTreeSet<String>,
    /// The level, title and text of each live finding.
    live: BTreeMap<String, Vec<(String, String)>>,
    lead: String,
    /// The categories of the exported facts, and their modes.
    facts: BTreeMap<String, Vec<(String, String)>>,
    /// What the export left out, and why.
    left_out: Vec<String>,
}

/// One run with a hit in each of `genes`, named as `label` gives it, and one
/// more record of GJB2 when `arg75trp` names its condition.
fn run(
    name: &str,
    genes: &[Gene],
    label: impl Fn(&Gene) -> String,
    arg75trp: Option<&str>,
) -> Told {
    let scratch = Scratch(std::env::temp_dir().join(format!(
        "og-carrier-adversary-{name}-{}",
        std::process::id()
    )));
    let root = scratch.0.join("S");
    for d in ["clinvar", "vcf"] {
        fs::create_dir_all(root.join(d)).unwrap();
    }
    let record = |chrom: &str, pos: u64, r: &str, a: &str, gene: &str, condition: &str| {
        format!(
            "{chrom}\t{pos}\t.\t{r}\t{a}\t50\tPASS\tGENEINFO={gene}:1;CLNSIG=Pathogenic;CLNDN={condition};\
             CLNREVSTAT=criteria_provided,_multiple_submitters,_no_conflicts\tGT:GQ:DP:AD\t0/1:60:40:20,20\n"
        )
    };
    let mut vcf = "##fileformat=VCFv4.2\n##PGP_CALL_FLOOR=GQ=30,DP=10\n\
                   #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
        .to_owned();
    for g in genes {
        vcf += &record(&g.chrom, g.pos, "A", "C", &g.name, &label(g));
    }
    if let Some(condition) = arg75trp {
        let (chrom, pos, r, a) = ARG75TRP;
        vcf += &record(chrom, pos, r, a, "GJB2", condition);
    }
    fs::write(root.join("clinvar/S_clinvar_hits.vcf"), vcf).unwrap();
    for f in ["S.vcf.gz", "S.vcf.gz.tbi", "S.g.vcf.gz"] {
        fs::write(root.join("vcf").join(f), b"invented").unwrap();
    }

    let summary = post::collect(&Input {
        sample: "S".into(),
        sample_dir: root.to_str().unwrap().into(),
        declared_sex: None,
        assets: format!("{REPO}/assets"),
        group: Group::All,
        tables: format!("{REPO}/bin"),
    })
    .unwrap();
    fs::write(
        root.join("summary.json"),
        dumps(&summary, &Dump::default()).unwrap(),
    )
    .unwrap();
    let carriers = list(&summary, &["sections", "carrier", "data", "carriers"])
        .iter()
        .map(|row| text(row, &["gene"]).to_owned())
        .collect();

    let page = og_live::results::build("S", &summary, None).unwrap();
    let mut live = BTreeMap::<_, Vec<_>>::new();
    for f in list(&page, &["findings"]) {
        live.entry(text(f, &["gene"]).to_owned())
            .or_default()
            .push((
                text(f, &["level"]).to_owned(),
                format!(
                    "{} {} {:?}",
                    text(f, &["title"]),
                    text(f, &["text"]),
                    field(f, &["plan"])
                ),
            ));
    }
    let overview = og_live::results::overview(&summary).unwrap();

    let panels = Panels::load(&PathBuf::from(REPO).join("assets")).unwrap();
    let built = og_facts::build::build("S", &root, &panels, &mut AllA).unwrap();
    let mut facts = BTreeMap::<_, Vec<_>>::new();
    for f in list(&built.doc, &["facts"]) {
        facts
            .entry(text(f, &["gene"]).to_owned())
            .or_default()
            .push((
                text(f, &["category"]).to_owned(),
                text(f, &["condition", "inheritance"]).to_owned(),
            ));
    }
    Told {
        carriers,
        live,
        lead: text(&overview, &["lead"]).to_owned(),
        facts,
        left_out: built
            .warnings
            .into_iter()
            .filter(|w| w.contains(": left out, "))
            .collect(),
    }
}

/// Fails when a surface tells `gene` as a carrier or as not affected, or
/// when the hit is lost on the way.
fn review_everywhere(told: &Told, gene: &str) {
    assert!(
        !told.carriers.contains(gene),
        "{gene} is a carrier finding of the summary"
    );
    let live = told
        .live
        .get(gene)
        .unwrap_or_else(|| panic!("{gene} is not on the live page"));
    for (level, words) in live {
        assert!(
            matches!(level.as_str(), "act" | "review"),
            "{gene}: {level}"
        );
        assert!(!words.contains("not affected"), "{gene}: {words}");
    }
    match told.facts.get(gene) {
        Some(facts) => {
            for (category, _) in facts {
                assert_ne!(category, "carrier", "{gene} in the OwnHealth export");
            }
        }
        None => {
            let named = format!(" {gene} chr");
            let why: Vec<&String> = told
                .left_out
                .iter()
                .filter(|w| w.contains(&named))
                .collect();
            assert!(
                why.iter()
                    .any(|w| LEFT_OUT.iter().any(|allowed| w.contains(allowed))),
                "{gene} is not exported: {why:?}"
            );
        }
    }
}

#[test]
fn one_changed_copy_of_a_dominant_gene_is_a_carrier_finding_nowhere() {
    let genes = listed();
    for name in DOMINANT {
        let gene = genes.iter().find(|g| g.name == name).unwrap();
        assert!(gene.dominant, "{name} is not marked");
    }
    for name in RISK {
        assert!(genes.iter().any(|g| g.name == name), "{name} is not listed");
    }
    let asked: Vec<Gene> = genes
        .into_iter()
        .filter(|g| g.review() || RECESSIVE.contains(&g.name.as_str()))
        .collect();
    let held: Vec<&Gene> = asked.iter().filter(|g| g.review()).collect();
    assert!(held.len() > 1200, "{}", held.len());
    std::thread::scope(|scope| {
        for (name, label) in [
            // The three names that pass the condition check of a carrier row.
            (
                "unnamed",
                (|_| "not_provided".to_owned()) as fn(&Gene) -> String,
            ),
            ("listed", |g| g.condition.clone()),
            ("umbrella", |g| format!("{}-related_disorder", g.name)),
        ] {
            let (asked, held) = (&asked, &held);
            scope.spawn(move || {
                let told = run(name, asked, label, None);
                for g in held {
                    review_everywhere(&told, &g.name);
                }
                // The named genes too: the filter above follows the list.
                for gene in DOMINANT.into_iter().chain(RISK) {
                    review_everywhere(&told, gene);
                    // The export leaves out an ACMG gene's hit that ClinVar
                    // names only for another disease, such as BRCA2's Fanconi
                    // anemia.
                    assert!(
                        told.facts.contains_key(gene)
                            || (name == "listed" && DOMINANT.contains(&gene)),
                        "{name}: {gene} is not exported"
                    );
                }
                for gene in RECESSIVE {
                    assert!(told.carriers.contains(gene), "{name}: {gene}");
                    assert_eq!(told.live[gene][0].0, "carrier", "{name}: {gene}");
                    assert_eq!(told.facts[gene][0].0, "carrier", "{name}: {gene}");
                }
                assert!(
                    told.lead.contains("carriers are not affected"),
                    "{name}: {}",
                    told.lead
                );
            });
        }
    });
}

#[test]
fn gjb2_arg75trp_is_a_carrier_finding_nowhere_whatever_its_name() {
    for (i, condition) in [
        "Autosomal_recessive_nonsyndromic_hearing_loss_1A",
        "Palmoplantar_keratoderma-deafness_syndrome",
        "Palmoplantar_keratoderma-deafness_syndrome|Autosomal_recessive_nonsyndromic_hearing_loss_1A",
        "not_provided",
    ]
    .into_iter()
    .enumerate()
    {
        let told = run(
            &format!("arg75trp{i}"),
            &[],
            |_| String::new(),
            Some(condition),
        );
        review_everywhere(&told, "GJB2");
        let [(category, mode)] = told.facts["GJB2"].as_slice() else {
            panic!("{condition}: {:?}", told.facts)
        };
        assert_eq!(category, "monogenic_pathogenic", "{condition}");
        assert_eq!(mode, "", "{condition}: no mode is settled for it");
        assert!(!told.lead.contains("not affected"), "{}", told.lead);
    }
}

/// The hits VCF of one record of `gene`.
fn one_hit(gene: &str, site: &str, info: &str, (format, sample): (&str, &str)) -> String {
    format!(
        "##fileformat=VCFv4.2\n##PGP_CALL_FLOOR=GQ=30,DP=10\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n\
         {site}\t50\tPASS\tGENEINFO={gene}:1;CLNSIG=Pathogenic;CLNDN=not_provided;\
         CLNREVSTAT=reviewed_by_expert_panel{info}\t{format}\t{sample}\n"
    )
}

/// What the export says of the one hit of `hits`.
struct Exported {
    category: String,
    level: String,
    /// What the level rests on.
    basis: String,
    /// Whether the summary marks the call low confidence.
    low: bool,
}

/// The hits VCF of a sample with one hit of `gene`, through the summary and
/// the export.
fn exported(name: &str, gene: &str, hits: &str) -> Exported {
    let scratch = Scratch(
        std::env::temp_dir().join(format!("og-call-confidence-{name}-{}", std::process::id())),
    );
    let root = scratch.0.join("S");
    for d in ["clinvar", "vcf"] {
        fs::create_dir_all(root.join(d)).unwrap();
    }
    fs::write(root.join("clinvar/S_clinvar_hits.vcf"), hits).unwrap();
    for f in ["S.vcf.gz", "S.vcf.gz.tbi", "S.g.vcf.gz"] {
        fs::write(root.join("vcf").join(f), b"invented").unwrap();
    }
    let mut summary = post::collect(&Input {
        sample: "S".into(),
        sample_dir: root.to_str().unwrap().into(),
        declared_sex: None,
        assets: format!("{REPO}/assets"),
        group: Group::All,
        tables: format!("{REPO}/bin"),
    })
    .unwrap();
    // The export caps a run without reads, whatever the call is.
    if let Value::Object(o) = &mut summary
        && let Some(Value::Object(sections)) = o.get_mut("sections")
    {
        let reads = pycompat::json::loads(r#"{"state":"ok","data":{}}"#).unwrap();
        sections.insert("read_count".to_owned(), reads);
    }
    fs::write(
        root.join("summary.json"),
        dumps(&summary, &Dump::default()).unwrap(),
    )
    .unwrap();
    let panels = Panels::load(&PathBuf::from(REPO).join("assets")).unwrap();
    let built = og_facts::build::build("S", &root, &panels, &mut AllA).unwrap();
    let found: Vec<&Value> = list(&built.doc, &["facts"])
        .iter()
        .filter(|f| text(f, &["gene"]) == gene)
        .collect();
    let [fact] = found[..] else {
        panic!("{name}: {found:?}")
    };
    Exported {
        category: text(fact, &["category"]).to_owned(),
        level: text(fact, &["confidence", "level"]).to_owned(),
        basis: text(fact, &["confidence", "basis"]).to_owned(),
        low: list(&summary, &["sections", "clinvar", "data", "hits"])
            .iter()
            .any(|hit| {
                matches!(hit, Value::Object(o)
                    if o.get("low_confidence") == Some(&Value::Bool(true)))
            }),
    }
}

/// The two calls of `samples` at neighbouring bases of CFTR, joined as step
/// 06 joins them, with the ClinVar record of the combined allele. The three
/// commands of the step run on it as they are; what bcftools does between
/// them (the reference bases, the annotation) is done here.
fn joined_hit(format: &str, samples: [&str; 2]) -> Option<String> {
    let calls = format!(
        "##fileformat=VCFv4.2\n##contig=<ID=chr7,length=159345973>\n##PGP_CALL_FLOOR=GQ=30,DP=10\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
         ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype quality\">\n\
         ##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n\
         ##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allele depths\">\n\
         ##FORMAT=<ID=FT,Number=1,Type=String,Description=\"Genotype filter\">\n\
         ##FORMAT=<ID=PS,Number=1,Type=Integer,Description=\"Phase set\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n\
         chr7\t117559593\t.\tA\tC\t50\tPASS\t.\t{format}\t{}\n\
         chr7\t117559594\t.\tA\tG\t50\tPASS\t.\t{format}\t{}\n",
        samples[0], samples[1]
    );
    let mut prepared = Vec::new();
    join::join(Mode::Prepare, WINDOW, calls.as_bytes(), &mut prepared).unwrap();
    let filled = String::from_utf8(prepared)
        .unwrap()
        .replace("PGP_JOIN_SEQ=.", "PGP_JOIN_SEQ=AA");
    let mut finished = Vec::new();
    join::finish(filled.as_bytes(), &mut finished).unwrap();
    let annotated: String = String::from_utf8(finished)
        .unwrap()
        .lines()
        .map(|line| {
            let mut fields: Vec<String> = line.split('\t').map(str::to_owned).collect();
            if !line.starts_with('#') {
                fields[7] += ";GENEINFO=CFTR:1080;CLNSIG=Pathogenic;CLNDN=Cystic_fibrosis;\
                              CLNREVSTAT=reviewed_by_expert_panel";
            }
            fields.join("\t") + "\n"
        })
        .collect();
    let mut tagged = Vec::new();
    join::tag(annotated.as_bytes(), WINDOW, &mut tagged).unwrap();
    let hits = String::from_utf8(tagged).unwrap();
    hits.lines().any(|l| !l.starts_with('#')).then_some(hits)
}

/// Two calls joined into one allele: the doubt of either part, and a phase
/// nothing shows, stay with the allele up to the export. Even one of two sound
/// parts is no carrier and never sure, since it has no read counts of its own.
#[test]
fn a_joined_allele_is_as_sure_as_its_weakest_part() {
    let phased = "GT:GQ:DP:AD:PS";
    let open = "GT:GQ:DP:AD";
    let (even, few) = ("0|1:60:40:20,20:7", "0|1:60:40:34,6:7");
    for (name, format, samples, low, why) in [
        ("even", phased, [even; 2], false, "could not resolve"),
        (
            "first",
            phased,
            [few, even],
            true,
            "chr7:117559593 A>C: 15.0% of the reads",
        ),
        (
            "second",
            phased,
            [even, few],
            true,
            "chr7:117559594 A>G: 15.0% of the reads",
        ),
        (
            "failed",
            "GT:GQ:DP:FT:PS",
            ["0|1:60:40:PASS:7", "0|1:60:40:LowGQ:7"],
            true,
            "FORMAT/FT LowGQ",
        ),
        (
            "unphased",
            open,
            ["0/1:60:40:20,20"; 2],
            false,
            "different haplotypes",
        ),
        // Three copies, or a phase mark that names one allele only, show no
        // phase.
        (
            "three",
            open,
            ["0/0/1:60:40:20,20"; 2],
            false,
            "different haplotypes",
        ),
        (
            "leading",
            open,
            ["/0/1:60:40:20,20"; 2],
            false,
            "different haplotypes",
        ),
    ] {
        let hits = joined_hit(format, samples).unwrap_or_else(|| panic!("{name}: not joined"));
        assert!(hits.contains("PGP_JOINED_FROM="), "{name}: {hits}");
        let told = exported(&format!("joined-{name}"), "CFTR", &hits);
        assert_eq!(
            (told.category.as_str(), told.level.as_str(), told.low),
            ("monogenic_pathogenic", "medium", low),
            "{name}: {}",
            told.basis
        );
        assert!(told.basis.contains(why), "{name}: {}", told.basis);
    }
}

/// What the live page and the two reports say of one heterozygous CPSR row
/// that CPSR calls recessive.
fn cpsr_pages(name: &str, symbol: &str, site: (&str, u32)) -> [(&'static str, String); 3] {
    let scratch = Scratch(
        std::env::temp_dir().join(format!("og-carrier-cpsr-{name}-{}", std::process::id())),
    );
    let root = scratch.0.join("S");
    for d in ["cpsr", "vcf"] {
        fs::create_dir_all(root.join(d)).unwrap();
    }
    let (chrom, pos) = site;
    let table = format!(
        "VAR_ID\tGENOMIC_CHANGE\tSYMBOL\tCLINVAR_CLASSIFICATION\tCPSR_CLASSIFICATION\tACMG_CODE\t\
         ASSERTION_AUTHORITY\tCLASSIFICATION\tDP_CONTROL\tGENOTYPE\tCPG_MOI\n\
         {chrom}_{pos}_A_C\t{chrom}:g.{pos}A>C\t{symbol}\tPathogenic\tPathogenic\tPVS1\tClinVar\t\
         Pathogenic\t40\theterozygous\tAR\n"
    );
    let mut packed = bgzf::Writer::new(Vec::new(), bgzf::workers()).unwrap();
    packed.write_all(table.as_bytes()).unwrap();
    fs::write(
        root.join("cpsr/S.cpsr.grch38.classification.tsv.gz"),
        packed.finish().unwrap(),
    )
    .unwrap();
    for f in ["S.vcf.gz", "S.vcf.gz.tbi", "S.g.vcf.gz"] {
        fs::write(root.join("vcf").join(f), b"invented").unwrap();
    }
    let summary = post::collect(&Input {
        sample: "S".into(),
        sample_dir: root.to_str().unwrap().into(),
        declared_sex: None,
        assets: format!("{REPO}/assets"),
        group: Group::All,
        tables: format!("{REPO}/bin"),
    })
    .unwrap();
    let page = og_live::results::build("S", &summary, None).unwrap();
    let live = list(&page, &["findings"])
        .iter()
        .map(|f| {
            format!(
                "{}: {} {}\n",
                text(f, &["level"]),
                text(f, &["title"]),
                text(f, &["text"])
            )
        })
        .collect();
    let report =
        og_render::model::Summary::parse(&dumps(&summary, &Dump::default()).unwrap()).unwrap();
    [
        ("live", live),
        ("text", og_render::text::report(&report).unwrap()),
        ("html", og_render::html::report(&report).unwrap()),
    ]
}

/// CPSR writes "AR" for a gene that is not dominant for cancer. One changed
/// copy reads as a carrier's on the live page and in both reports, or on none
/// of them, however the symbol is spelled.
#[test]
fn a_cpsr_row_is_a_carriers_on_every_surface_or_on_none() {
    let mutyh = ("1", 45_331_556);
    let nthl1 = ("16", 2_046_000);
    std::thread::scope(|scope| {
        for (i, (symbol, site, carrier)) in [
            ("NTHL1", nthl1, true),
            ("nthl1", nthl1, true),
            (" NTHL1 ", nthl1, true),
            ("MUTYH", mutyh, false),
            ("mutyh", mutyh, false),
            (" MUTYH ", mutyh, false),
            ("TOE1&MUTYH", mutyh, false),
            ("NTHL1|TSC2", nthl1, false),
            ("BRIP1", ("17", 61_716_051), false),
            ("NBN", ("8", 89_950_004), false),
            ("MBD4", ("3", 129_435_004), false),
            ("CASQ2", ("1", 115_710_004), false),
        ]
        .into_iter()
        .enumerate()
        {
            scope.spawn(move || {
                for (surface, said) in cpsr_pages(&i.to_string(), symbol, site) {
                    assert!(
                        said.contains(&site.1.to_string()) || surface == "live",
                        "{symbol:?} is not in the {surface} report"
                    );
                    assert!(!said.is_empty(), "{symbol:?} is not on the {surface} page");
                    assert_eq!(
                        said.contains("compatible with carrier status"),
                        carrier,
                        "{symbol:?}, {surface}"
                    );
                    assert!(
                        carrier || !said.contains("Possible carrier"),
                        "{symbol:?}, {surface}"
                    );
                }
            });
        }
    });
}

#[test]
fn a_doubtful_call_is_exported_with_its_reason_and_never_at_high_confidence() {
    let snv = "chr7\t117559593\t.\tA\tC";
    // EYA4 is not on the carrier list, so nothing but the note of the joined
    // allele says that its parts are not phased.
    let pair = "chr6\t133280004\t.\tAA\tCC";
    let joined = ";PGP_JOINED_FROM=chr6:133280004:A:C|chr6:133280005:A:C";
    let sound = "GQ 60, DP 40";
    for (name, gene, site, info, call, level, why) in [
        (
            "sound",
            "CFTR",
            snv,
            "",
            ("GT:GQ:DP:AD", "0/1:60:40:20,20"),
            "high",
            sound,
        ),
        (
            "failed",
            "CFTR",
            snv,
            "",
            ("GT:GQ:DP:AD:FT", "0/1:60:40:20,20:LowGQ"),
            "medium",
            "FORMAT/FT LowGQ",
        ),
        (
            "skewed",
            "CFTR",
            snv,
            "",
            ("GT:GQ:DP:AD", "0/1:60:40:34,6"),
            "medium",
            "15.0% of the reads have the change",
        ),
        (
            "apart",
            "EYA4",
            pair,
            joined,
            ("GT:GQ:DP", "0/1:60:40"),
            "medium",
            "the parts may sit on different haplotypes",
        ),
        (
            "together",
            "EYA4",
            pair,
            joined,
            ("GT:GQ:DP", "0|1:60:40"),
            "medium",
            "no read count of its own supports it",
        ),
    ] {
        let told = exported(name, gene, &one_hit(gene, site, info, call));
        assert_eq!(told.level, level, "{name}: {}", told.basis);
        assert!(told.basis.contains(why), "{name}: {}", told.basis);
        assert!(
            level == "high" || told.category == "monogenic_pathogenic",
            "{name}: {}",
            told.category
        );
    }
}
