//! The veil tags of `explore.json` on og-map's synthetic person
//! (`og-map/tests/data/facts/DEMO-005.json`), with rows of every layer a
//! finding can come from over and beside its closable findings: structural
//! variants, repeats, pharmacogenes and mitochondrial variants. Every row
//! over a closable finding carries its id, no row beside one does, no count
//! includes a tagged row, and `dict.veil` starts with the map's own list.
//!
//! Two of DEMO-005's findings are raised to `act` here, so the two places
//! the map cannot draw are covered: the chrM ClinVar hit (m.3243) and the
//! gene-only LPA result, whose gene has no span in the GENCODE slice.

use flate2::Compression;
use flate2::write::GzEncoder;
use og_explore::{Request, State, doc};
use og_map::reference::CHROMS;
use pycompat::json::{self, Value};
use std::fs;
use std::io::{Read, Write};
use std::path::{Path, PathBuf};

const RUN: &str = "DEMO-005";

fn repo() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../..")
}

fn facts_dir() -> PathBuf {
    repo().join("rust/crates/og-map/tests/data/facts")
}

const HEAD: &str =
    "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tDEMO-005\n";

/// Structural variants: over sf-brca2 (chr13:32340000), over cpsr-brca2
/// (13:32,390,000), over CFTR (two-hits-cftr, gene only), and two beside
/// every finding; one more that is not PASS.
const SV: &str = "\
chr13\t32339000\tsv1\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=32341000\tGT\t0/1
chr13\t32389000\tsv2\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=32392000\tGT\t0/1
chr7\t117500000\tsv3\tN\t<DUP>\t.\tPASS\tSVTYPE=DUP;END=117600000\tGT\t1/1
chr19\t1000000\tsv4\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=2000000\tGT\t0/1
chr22\t42120000\tsv5\tN\t<INV>\t.\tPASS\tSVTYPE=INV;END=42130000\tGT\t0/1
chr22\t42120000\tsv6\tN\t<DEL>\t.\tLowQual\tSVTYPE=DEL;END=42130000\tGT\t0/1
";

/// Repeats: one over sf-brca2, one far from every finding.
const STR: &str = "\
chr13\t32339990\t.\tA\t<STR9>\t.\tPASS\tEND=32340010;REF=10;RL=20;RU=AT;REPID=TEST1\tGT:SO:REPCN\t0/1:SPANNING:10/9
chr4\t3074877\t.\tC\t<STR20>\t.\tPASS\tEND=3074931;REF=18;RL=54;RU=CAG;REPID=TEST2;STR_STATUS=normal\tGT:SO:REPCN\t0/1:SPANNING:18/20
";

fn gz(path: PathBuf, text: &str) {
    let mut e = GzEncoder::new(Vec::new(), Compression::fast());
    e.write_all(text.as_bytes()).unwrap();
    fs::write(path, e.finish().unwrap()).unwrap();
}

fn sv_path(root: &Path) -> PathBuf {
    root.join(RUN)
        .join("sv_merged/DEMO-005_sv_consensus.vcf.gz")
}

fn str_path(root: &Path) -> PathBuf {
    root.join(RUN)
        .join("expansion_hunter/DEMO-005_eh_stranger.vcf")
}

/// A GENOME_DIR with the synthetic run, its layer files and the public
/// GENCODE slice.
fn genome_dir(name: &str) -> PathBuf {
    let root = std::env::temp_dir().join(format!("og-explore-{name}-{}", std::process::id()));
    let _ = fs::remove_dir_all(&root);
    let run = root.join(RUN);
    for d in ["sv_merged", "expansion_hunter", "mito", "reference"] {
        fs::create_dir_all(if d == "reference" {
            root.join(d)
        } else {
            run.join(d)
        })
        .unwrap();
    }
    fs::copy(
        facts_dir().join("DEMO-005/DEMO-005_sex_check.tsv"),
        run.join("DEMO-005_sex_check.tsv"),
    )
    .unwrap();
    let slice = repo().join("tests/fixtures/map/gencode-slice/reference");
    for f in ["gencode.v50.basic.genes.gtf", "gencode.v50.basic.exons.bed"] {
        fs::copy(slice.join(f), root.join("reference").join(f)).unwrap();
    }
    let head = HEAD;
    gz(sv_path(&root), &format!("{head}{SV}"));
    fs::write(str_path(&root), format!("{head}{STR}")).unwrap();
    // Mitochondrial variants: m.3243 (raised to act below), one elsewhere,
    // and one filtered out.
    gz(
        run.join("mito/DEMO-005_chrM_filtered.vcf.gz"),
        &format!(
            "{head}\
             chrM\t3243\t.\tA\tG\t.\tPASS\t.\tGT:AF:DP\t0/1:0.31:2000\n\
             chrM\t11719\t.\tG\tA\t.\tweak_evidence\t.\tGT:AF:DP\t0/1:0.02:2000\n\
             chrM\t16519\t.\tT\tC\t.\tPASS\t.\tGT:AF:DP\t1/1:1.0:1900\n"
        ),
    );
    root
}

/// DEMO-005's results with the chrM hit and LPA raised to `act`, and a
/// summary that calls four pharmacogenes.
fn stdin() -> Vec<u8> {
    stdin_with(&["CFTR", "CYP2D6", "LPA", "MT-RNR1"], false)
}

/// The same, with a summary that calls `genes` and, when `filtered`, is the
/// one made for a person who turned the secondary findings off.
fn stdin_with(genes: &[&str], filtered: bool) -> Vec<u8> {
    let text = fs::read_to_string(facts_dir().join("DEMO-005.json")).unwrap();
    let mut v = json::loads(&text).unwrap();
    let Value::Object(top) = &mut v else {
        panic!("not an object")
    };
    let Some(Value::Object(results)) = top.get_mut("results") else {
        panic!("no results")
    };
    let Some(Value::Array(findings)) = results.get_mut("findings") else {
        panic!("no findings")
    };
    for f in findings.iter_mut() {
        let Value::Object(f) = f else { continue };
        if matches!(f.get("id"), Some(Value::Str(id)) if id == "clinvar-mt-tl1-chrm-3243-a-g" || id == "lpa")
        {
            f.insert("level".into(), Value::Str("act".into()));
        }
    }
    let gene = |g: &str, status: &str| {
        json::loads(&format!(
            r#"{{"gene":"{g}","diplotype":"*1/*2","phenotype":"Intermediate","status":"{status}"}}"#
        ))
        .unwrap()
    };
    let mut cpic = json::loads(
        r#"{"title":"CPIC","step":"27","state":"ok","source":"cpic/DEMO-005_phenotypes.tsv","data":{}}"#,
    )
    .unwrap();
    if let Value::Object(c) = &mut cpic {
        let mut data = indexmap::IndexMap::new();
        data.insert(
            "genes".to_owned(),
            Value::Array(genes.iter().map(|g| gene(g, "non-normal")).collect()),
        );
        c.insert("data".into(), Value::Object(data));
    }
    let mut sections = indexmap::IndexMap::new();
    sections.insert("cpic".to_owned(), cpic);
    let mut summary = indexmap::IndexMap::new();
    summary.insert("sections".to_owned(), Value::Object(sections));
    if filtered {
        summary.insert("secondary_findings".to_owned(), Value::Bool(false));
    }
    top.insert("summary".into(), Value::Object(summary));
    json::dumps(&v, &json::Dump::default())
        .unwrap()
        .into_bytes()
}

/// `input` with `extra` (JSON objects) added to `results.findings`.
fn with_findings(input: &[u8], extra: &[&str]) -> Vec<u8> {
    let mut v = json::loads(std::str::from_utf8(input).unwrap()).unwrap();
    let Value::Object(top) = &mut v else {
        panic!("not an object")
    };
    let Some(Value::Object(results)) = top.get_mut("results") else {
        panic!("no results")
    };
    let Some(Value::Array(findings)) = results.get_mut("findings") else {
        panic!("no findings")
    };
    for f in extra {
        findings.push(json::loads(f).unwrap());
    }
    json::dumps(&v, &json::Dump::default())
        .unwrap()
        .into_bytes()
}

/// `v[path]`, or null.
fn at(v: &Value, path: &[&str]) -> Value {
    let mut x = v.clone();
    for k in path {
        x = match x {
            Value::Object(o) => o.get(*k).cloned().unwrap_or(Value::Null),
            _ => Value::Null,
        };
    }
    x
}

fn request<'a>(root: &'a Path, assets: &'a Path, stdin: &'a [u8]) -> Request<'a> {
    Request {
        root,
        run: RUN,
        assets,
        made_by: "test",
        stdin,
    }
}

#[test]
fn every_row_over_a_closable_finding_carries_its_id() {
    let root = genome_dir("veil");
    let assets = repo().join("assets");
    let input = stdin();
    let m = og_explore::build(&request(&root, &assets, &input)).unwrap();

    // The map's list first, in its order, then the closable findings the
    // map cannot place: the chrM hit, then the gene-only LPA result.
    assert_eq!(
        m.veil.ids,
        [
            "apoe",
            "sf-brca2-c-1a-g",
            "cpsr-brca2-c-2c-t",
            "two-hits-cftr",
            "clinvar-mt-tl1-chrm-3243-a-g",
            "lpa"
        ]
    );
    let id = |t: Option<u32>| t.map(|k| m.veil.ids[k as usize].as_str());

    // Structural variants, by position (the LowQual call is not read).
    let sv: Vec<(&str, u64, Option<&str>)> =
        m.sv.rows
            .iter()
            .map(|r| (CHROMS[r.chrom], r.s, id(r.veil)))
            .collect();
    assert_eq!(
        sv,
        [
            ("chr7", 117_500_000, Some("two-hits-cftr")),
            ("chr13", 32_339_000, Some("sf-brca2-c-1a-g")),
            ("chr13", 32_389_000, Some("cpsr-brca2-c-2c-t")),
            ("chr19", 1_000_000, None),
            ("chr22", 42_120_000, None),
        ]
    );
    assert_eq!(m.sv.layer.state, State::Ok);
    assert_eq!(m.sv.layer.count, 2);
    assert_eq!(m.sv.layer.totals, Some((2, 2)));

    // Repeats.
    let str_: Vec<(&str, Option<&str>)> = m
        .str_
        .rows
        .iter()
        .map(|r| (r.locus.as_str(), id(r.veil)))
        .collect();
    assert_eq!(str_, [("TEST2", None), ("TEST1", Some("sf-brca2-c-1a-g"))]);
    assert_eq!(m.str_.layer.count, 1);

    // Pharmacogenes: CFTR lies on two-hits-cftr, LPA has no span and is
    // tagged by its gene, MT-RNR1 is placed on the rCRS and lies beside
    // m.3243, CYP2D6's result is not closable.
    let pgx: Vec<(&str, Option<&str>, Option<&str>)> = m
        .pgx
        .rows
        .iter()
        .map(|r| (r.gene.as_str(), r.chrom, id(r.veil)))
        .collect();
    assert_eq!(
        pgx,
        [
            ("CFTR", Some("chr7"), Some("two-hits-cftr")),
            ("CYP2D6", Some("chr22"), None),
            ("MT-RNR1", Some("chrM"), None),
            ("LPA", None, Some("lpa")),
        ]
    );
    assert_eq!(m.pgx.layer.count, 2);
    // LPA has no place but is tagged: no note counts it.
    let note = m.pgx.layer.note.as_deref().unwrap_or("");
    assert!(!note.contains("no span"), "{note}");

    // Mitochondrial variants: m.3243 carries the raised hit, weak_evidence
    // is not read.
    let mito: Vec<(u64, Option<&str>, Option<&str>)> = m
        .mito
        .rows
        .iter()
        .map(|r| (r.pos, r.gene.as_deref(), id(r.veil)))
        .collect();
    assert_eq!(
        mito,
        [
            (3243, Some("MT-TL1"), Some("clinvar-mt-tl1-chrm-3243-a-g")),
            (16519, Some("MT-CR"), None),
        ]
    );
    assert_eq!(m.mito.layer.count, 1);
    assert_eq!(m.mito.layer.totals, Some((1, 1)));

    // The document writes the same tags: -1 or the index into dict.veil.
    let v = doc::to_value(&m);
    let ints = |x: Value| -> Vec<i128> {
        match x {
            Value::Array(a) => a
                .into_iter()
                .map(|v| match v {
                    Value::Int(i) => i,
                    _ => panic!("not an int"),
                })
                .collect(),
            _ => panic!("not an array"),
        }
    };
    assert_eq!(ints(at(&v, &["sv", "veil"])), [3, 1, 2, -1, -1]);
    assert_eq!(ints(at(&v, &["str", "veil"])), [-1, 1]);
    assert_eq!(ints(at(&v, &["pgx", "veil"])), [3, -1, -1, 5]);
    assert_eq!(ints(at(&v, &["mito", "variants", "veil"])), [4, -1]);
    match at(&v, &["dict", "veil"]) {
        Value::Array(a) => assert_eq!(a.len(), 6),
        _ => panic!("no dict.veil"),
    }
    // dict.gate: which ids are gated, so the page closes them on every
    // page, even one the map has no row for.
    assert_eq!(
        at(&v, &["dict", "gate"]),
        Value::Array(
            [true, false, false, false, false, false]
                .map(Value::Bool)
                .to_vec()
        )
    );
    fs::remove_dir_all(&root).unwrap();
}

#[test]
fn the_secondary_findings_choice_withholds_rows_on_its_genes() {
    let root = genome_dir("secondary");
    // LDLR is an ACMG secondary finding and nothing else: add it to the
    // slice, with a call and a repeat on it.
    let gtf = root.join("reference/gencode.v50.basic.genes.gtf");
    let mut text = fs::read_to_string(&gtf).unwrap();
    text.push_str(
        "chr19\tHAVANA\tgene\t11089462\t11133820\t.\t+\t.\tgene_id \"ENSG00000130164.15\"; \
         gene_type \"protein_coding\"; gene_name \"LDLR\";\n",
    );
    // A made-up gene that starts before LDLR and spans it: a repeat on both
    // is labelled with it, and LDLR still withholds the repeat.
    text.push_str(
        "chr19\tHAVANA\tgene\t11000000\t11200000\t.\t+\t.\tgene_id \"ENSG99999999999.1\"; \
         gene_type \"protein_coding\"; gene_name \"ZZTEST\";\n",
    );
    fs::write(&gtf, text).unwrap();
    gz(
        sv_path(&root),
        &format!(
            "{HEAD}{SV}chr19\t11100000\tsv7\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=11101000\tGT\t0/1\n\
             chr4\t50000\tsv8\tN\tN[chr19:11100100[\t.\tPASS\tSVTYPE=BND;CHR2=chr19;END=11100100\tGT\t0/1\n"
        ),
    );
    fs::write(
        str_path(&root),
        format!(
            "{HEAD}{STR}chr19\t11100500\t.\tA\t<STR8>\t.\tPASS\tEND=11100520;REF=10;RL=20;RU=AT;REPID=TEST3\tGT:SO:REPCN\t0/1:SPANNING:10/8\n"
        ),
    )
    .unwrap();
    let assets = repo().join("assets");
    let pref = root.join(RUN).join(og_runlog::files::PREFERENCE);
    // A result to act on, on LDLR: with the choice off it is not this
    // person's, so it never reaches dict.veil.
    let input = with_findings(
        &stdin(),
        &[
            r#"{"id":"sf-ldlr","level":"act","title":"Secondary finding in LDLR","gene":"LDLR","viewer":"chr19:11100000","steps":["24"]}"#,
        ],
    );
    let sv = |m: &og_explore::Model| -> Vec<(&'static str, u64)> {
        m.sv.rows.iter().map(|r| (CHROMS[r.chrom], r.s)).collect()
    };
    let loci = |m: &og_explore::Model| -> Vec<String> {
        m.str_.rows.iter().map(|r| r.locus.clone()).collect()
    };

    // With the secondary findings on, the rows on LDLR are there.
    fs::write(&pref, "true\n").unwrap();
    let on = og_explore::build(&request(&root, &assets, &input)).unwrap();
    assert!(sv(&on).contains(&("chr19", 11_100_000)));
    assert!(sv(&on).contains(&("chr4", 49_999)));
    assert_eq!(loci(&on), ["TEST2", "TEST1", "TEST3"]);
    assert!(on.veil.ids.iter().any(|x| x == "sf-ldlr"));
    assert_eq!(on.sv.layer.totals, Some((4, 4)));

    // Off: they go, and the totals never count them. BRCA2 stays: the
    // cancer screen reports it as a primary finding.
    fs::write(&pref, "false\n").unwrap();
    let off = og_explore::build(&request(&root, &assets, &input)).unwrap();
    assert_eq!(
        sv(&off),
        [
            ("chr7", 117_500_000),
            ("chr13", 32_339_000),
            ("chr13", 32_389_000),
            ("chr19", 1_000_000),
            ("chr22", 42_120_000)
        ]
    );
    assert_eq!(off.sv.layer.totals, Some((2, 2)));
    // TEST3 is labelled ZZTEST, but it lies on LDLR too.
    assert_eq!(loci(&off), ["TEST2", "TEST1"]);
    assert!(
        !off.veil.ids.iter().any(|x| x == "sf-ldlr"),
        "{:?}",
        off.veil.ids
    );
    // A summary that is not the filtered one is not read at all.
    assert_eq!(off.pgx.layer.state, State::Missing);
    assert!(off.pgx.rows.is_empty());
    assert!(
        off.pgx
            .layer
            .note
            .as_deref()
            .unwrap_or("")
            .contains("filtered"),
        "{:?}",
        off.pgx.layer.note
    );
    // The filtered one is read, and a secondary-only pharmacogene in it
    // (RYR1) is still withheld.
    let filtered = stdin_with(&["CFTR", "RYR1"], true);
    let off = og_explore::build(&request(&root, &assets, &filtered)).unwrap();
    assert_eq!(off.pgx.layer.state, State::Ok);
    let genes: Vec<&str> = off.pgx.rows.iter().map(|r| r.gene.as_str()).collect();
    assert_eq!(genes, ["CFTR"]);
    fs::remove_dir_all(&root).unwrap();
}

#[test]
fn the_same_input_gives_the_same_bytes_and_the_cache_keeps_them() {
    let root = genome_dir("bytes");
    // The cache lives outside GENOME_DIR, as STATE_DIR/explore does: the
    // stamp reads the root folder's own time, to see a new family folder.
    let cache = std::env::temp_dir().join(format!("og-explore-cache-{}", std::process::id()));
    let _ = fs::remove_dir_all(&cache);
    let assets = repo().join("assets");
    let input = stdin();
    let req = request(&root, &assets, &input);
    let a = doc::write(&og_explore::build(&req).unwrap()).unwrap();
    let b = doc::write(&og_explore::build(&req).unwrap()).unwrap();
    assert_eq!(a, b);
    // gzip with no mtime and no name.
    assert_eq!(&a[..2], &[0x1f, 0x8b]);
    assert_eq!(a[3], 0);
    assert_eq!(&a[4..8], &[0, 0, 0, 0]);
    assert_eq!(og_explore::build_cached(&req, &cache).unwrap(), a);
    let stored = og_map::stamp::cache_path(&cache, RUN, &req.stamp());
    assert_eq!(fs::read(&stored).unwrap(), a);
    // From the cache the second time, even with the inputs' bytes gone.
    fs::write(&stored, b"cached").unwrap();
    assert_eq!(og_explore::build_cached(&req, &cache).unwrap(), b"cached");
    // A changed input is a new stamp, built again; the old one is removed.
    let pref = root.join(RUN).join(og_runlog::files::PREFERENCE);
    fs::write(&pref, "true\n").unwrap();
    let fresh = og_explore::build_cached(&req, &cache).unwrap();
    assert_ne!(fresh, b"cached");
    assert!(!stored.exists());
    // The choice itself is stamped: turned off with a file of the same size
    // and the same time, it is never answered with the document built for
    // it on.
    let time = fs::metadata(&pref).unwrap().modified().unwrap();
    fs::write(&pref, "false").unwrap();
    fs::File::options()
        .write(true)
        .open(&pref)
        .unwrap()
        .set_modified(time)
        .unwrap();
    let off = og_explore::build_cached(&req, &cache).unwrap();
    assert_ne!(off, fresh);
    assert_eq!(off, doc::write(&og_explore::build(&req).unwrap()).unwrap());
    fs::remove_dir_all(&root).unwrap();
    fs::remove_dir_all(&cache).unwrap();
}

#[test]
fn a_run_with_no_folder_is_no_explorer_and_a_bad_name_is_usage() {
    let root = genome_dir("none");
    let assets = repo().join("assets");
    let r = Request {
        run: "DEMO-404",
        ..request(&root, &assets, b"")
    };
    assert!(matches!(
        og_explore::build(&r),
        Err(og_explore::BuildError::NoMap(_))
    ));
    let r = Request {
        run: "../x",
        ..request(&root, &assets, b"")
    };
    assert!(matches!(
        og_explore::build(&r),
        Err(og_explore::BuildError::Usage(_))
    ));
    // Nothing read yet: every layer still answers.
    let m = og_explore::build(&request(&root, &assets, b"")).unwrap();
    for l in [
        &m.haplo.layer,
        &m.ancestry.layer,
        &m.paint.layer,
        &m.share.layer,
    ] {
        assert_eq!(l.state, State::Missing, "{}", l.step_name);
        assert!(
            l.note.as_deref().is_some_and(|n| !n.is_empty()),
            "{}",
            l.step_name
        );
    }
    fs::remove_dir_all(&root).unwrap();
}

#[test]
fn a_breakend_takes_its_mate_from_the_consensus_and_copies_need_the_callers_to_agree() {
    let root = genome_dir("mate");
    // Step 22's consensus has three callers. A translocation whose INFO
    // puts the mate on sf-brca2 (chr13:32340000) while the ALT says
    // elsewhere: SURVIVOR's INFO wins. Two deletions: callers that agree on
    // one copy, and callers that disagree.
    let head = "##fileformat=VCFv4.1\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tmanta\tdelly\tcnvpytor\n";
    gz(
        sv_path(&root),
        &format!(
            "{head}\
             chr4\t50000\tt1\tN\tN[chr13:1000[\t60\tPASS\tSUPP=2;SUPP_VEC=110;SVTYPE=TRA;CHR2=chr13;END=32340000\tGT\t0/1\t0/1\t./.\n\
             chr19\t1000000\td1\tN\t<DEL>\t60\tPASS\tSUPP=2;SUPP_VEC=110;SVTYPE=DEL;END=1001000\tGT\t0/1\t0/1\t./.\n\
             chr19\t3000000\td2\tN\t<DEL>\t60\tPASS\tSUPP=2;SUPP_VEC=110;SVTYPE=DEL;END=3001000\tGT\t0/1\t1/1\t./.\n\
             chr19\t5000000\td3\tN\t<DEL>\t60\tPASS\tSUPP=2;SUPP_VEC=110;SVTYPE=DEL;END=5001000\tGT\t1/1\t1/1\t1/1\n"
        ),
    );
    // Without a CHR2, the ALT names the mate.
    let assets = repo().join("assets");
    let input = stdin();
    let m = og_explore::build(&request(&root, &assets, &input)).unwrap();
    type Seen<'a> = (
        &'a str,
        Option<&'a str>,
        Option<u64>,
        &'a str,
        Option<&'a str>,
    );
    let rows: Vec<Seen> =
        m.sv.rows
            .iter()
            .map(|r| {
                (
                    CHROMS[r.chrom],
                    r.chrom2.as_deref(),
                    r.pos2,
                    r.zyg,
                    r.veil.map(|k| m.veil.ids[k as usize].as_str()),
                )
            })
            .collect();
    assert_eq!(
        rows,
        [
            (
                "chr4",
                Some("chr13"),
                Some(32_340_000),
                "het",
                Some("sf-brca2-c-1a-g")
            ),
            ("chr19", None, None, "het", None),
            ("chr19", None, None, "disagree", None),
            ("chr19", None, None, "hom", None),
        ]
    );
    // The tagged breakend is not counted.
    assert_eq!(m.sv.layer.count, 3);
    gz(
        sv_path(&root),
        &format!("{HEAD}chr4\t50000\tb1\tN\tN[chr13:32340000[\t.\tPASS\tSVTYPE=BND\tGT\t0/1\n"),
    );
    let m = og_explore::build(&request(&root, &assets, &input)).unwrap();
    assert_eq!(
        (m.sv.rows[0].chrom2.as_deref(), m.sv.rows[0].pos2),
        (Some("chr13"), Some(32_340_000))
    );
    assert!(m.sv.rows[0].veil.is_some());
    fs::remove_dir_all(&root).unwrap();
}

#[test]
fn the_cap_keeps_every_visible_call_a_tagged_one_never_takes_a_place() {
    let root = genome_dir("cap");
    let cap = og_explore::sv::CAP;
    // cap short untagged deletions, and one long call over sf-brca2: the
    // cap keeps every untagged one, and the tagged one is not counted.
    let mut text = String::from(HEAD);
    text.push_str("chr13\t32000000\tlong\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=33000000\tGT\t0/1\n");
    for i in 0..cap {
        let pos = 10_000_000 + i as u64 * 10;
        text.push_str(&format!(
            "chr1\t{pos}\ts{i}\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END={}\tGT\t0/1\n",
            pos + 5
        ));
    }
    gz(sv_path(&root), &text);
    let assets = repo().join("assets");
    let input = stdin();
    let m = og_explore::build(&request(&root, &assets, &input)).unwrap();
    let untagged = m.sv.rows.iter().filter(|r| r.veil.is_none()).count();
    assert_eq!(untagged, cap);
    assert_eq!(m.sv.layer.count, cap);
    assert_eq!(m.sv.layer.totals, Some((cap, cap)));
    assert_eq!(m.sv.layer.note, None, "{:?}", m.sv.layer.note);
    fs::remove_dir_all(&root).unwrap();
}

#[test]
fn a_gated_result_tags_its_rows_and_they_carry_no_call() {
    let root = genome_dir("gated");
    let assets = repo().join("assets");
    // APOE is the gated finding (DEMO-005's traits card keeps it behind its
    // warning). A pharmacogene row on APOE is tagged with it and carries no
    // diplotype, phenotype, status or drug: map.json never carries them.
    let input = stdin_with(&["APOE", "CYP2D6"], false);
    let m = og_explore::build(&request(&root, &assets, &input)).unwrap();
    let apoe = m.pgx.rows.iter().find(|r| r.gene == "APOE").unwrap();
    assert_eq!(
        apoe.veil.map(|k| m.veil.ids[k as usize].as_str()),
        Some("apoe")
    );
    assert!(m.veil.is_gated(apoe.veil));
    assert_eq!(
        (
            apoe.diplotype.as_str(),
            apoe.phenotype.as_str(),
            apoe.status.as_str()
        ),
        ("", "", "")
    );
    assert!(apoe.drugs.is_empty());
    // An open row keeps its call.
    let cyp = m.pgx.rows.iter().find(|r| r.gene == "CYP2D6").unwrap();
    assert_eq!(cyp.diplotype, "*1/*2");
    let mut text = String::new();
    flate2::read::GzDecoder::new(&doc::write(&m).unwrap()[..])
        .read_to_string(&mut text)
        .unwrap();
    assert_eq!(text.matches("*1/*2").count(), 1, "{text}");
    fs::remove_dir_all(&root).unwrap();
}

#[test]
fn with_the_choice_off_and_no_genes_installed_no_repeat_is_drawn() {
    let root = genome_dir("unresolved");
    fs::remove_dir_all(root.join("reference")).unwrap();
    fs::write(root.join(RUN).join(og_runlog::files::PREFERENCE), "false\n").unwrap();
    let assets = repo().join("assets");
    let input = stdin();
    let m = og_explore::build(&request(&root, &assets, &input)).unwrap();
    assert!(m.str_.rows.is_empty(), "{:?}", m.str_.rows);
    assert_eq!(m.str_.layer.count, 0);
    assert!(
        m.str_
            .layer
            .note
            .as_deref()
            .unwrap_or("")
            .contains("no GENCODE release"),
        "{:?}",
        m.str_.layer.note
    );
    fs::remove_dir_all(&root).unwrap();
}

#[cfg(unix)]
#[test]
fn a_family_folder_or_table_that_leads_out_of_the_root_is_not_read() {
    use std::os::unix::fs::symlink;
    let root = genome_dir("family");
    let outside = std::env::temp_dir().join(format!("og-explore-outside-{}", std::process::id()));
    let _ = fs::remove_dir_all(&outside);
    fs::create_dir_all(&outside).unwrap();
    let members = "sample\tsex\tfather\tmother\tpartner\tsequenced\n\
                   DEMO-005\tmale\t\t\t\tyes\nREL-1\tfemale\t\t\t\tyes\n";
    let pairs = "sample_a\tsample_b\trelatedness\tshared_fraction\nDEMO-005\tREL-1\t0.5\t0.99\n";
    fs::write(outside.join("members.tsv"), members).unwrap();
    fs::write(outside.join("ibd_pairs.tsv"), pairs).unwrap();
    let assets = repo().join("assets");
    let input = stdin();
    let share = |root: &Path| {
        og_explore::build(&request(root, &assets, &input))
            .unwrap()
            .share
    };
    // A family folder that is a link to a folder outside the root.
    symlink(&outside, root.join("fam-link")).unwrap();
    let s = share(&root);
    assert_eq!(s.layer.state, State::Missing, "{:?}", s.layer);
    assert!(s.pairs.is_empty());
    fs::remove_file(root.join("fam-link")).unwrap();
    // A family folder inside the root whose table is a link out of it.
    let fam = root.join("fam");
    fs::create_dir_all(&fam).unwrap();
    fs::write(fam.join("members.tsv"), members).unwrap();
    symlink(outside.join("ibd_pairs.tsv"), fam.join("ibd_pairs.tsv")).unwrap();
    let s = share(&root);
    assert!(s.pairs.is_empty(), "{:?}", s.pairs);
    assert_eq!(s.layer.state, State::Missing, "{:?}", s.layer);
    // The same table, its own file: read.
    fs::remove_file(fam.join("ibd_pairs.tsv")).unwrap();
    fs::write(fam.join("ibd_pairs.tsv"), pairs).unwrap();
    let s = share(&root);
    assert_eq!(s.pairs.len(), 1);
    assert_eq!(s.pairs[0].other, "REL-1");
    fs::remove_dir_all(&root).unwrap();
    fs::remove_dir_all(&outside).unwrap();
}

/// `input` with `section` (JSON) as `summary.sections[key]`.
fn with_section(input: &[u8], key: &str, section: &str) -> Vec<u8> {
    let mut v = json::loads(std::str::from_utf8(input).unwrap()).unwrap();
    let Value::Object(top) = &mut v else {
        panic!("not an object")
    };
    let Some(Value::Object(summary)) = top.get_mut("summary") else {
        panic!("no summary")
    };
    let Some(Value::Object(sections)) = summary.get_mut("sections") else {
        panic!("no sections")
    };
    sections.insert(key.to_owned(), json::loads(section).unwrap());
    json::dumps(&v, &json::Dump::default())
        .unwrap()
        .into_bytes()
}

/// The document's JSON text.
fn doc_text(m: &og_explore::Model) -> String {
    let mut text = String::new();
    flate2::read::GzDecoder::new(&doc::write(m).unwrap()[..])
        .read_to_string(&mut text)
        .unwrap();
    text
}

#[test]
fn a_gated_result_keeps_only_its_place_and_its_tag_in_every_layer() {
    let root = genome_dir("gated-calls");
    let assets = repo().join("assets");
    // Over APOE (chr19:44,903,787-44,909,396, the gated finding): two calls
    // at one place, and a breakend on chr4 whose mate lies in APOE; one open
    // call far from every finding.
    gz(
        sv_path(&root),
        &format!(
            "{HEAD}\
             chr19\t44905000\tg1\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=44906000\tGT\t1/1\n\
             chr19\t44905000\tg2\tN\t<DUP>\t.\tPASS\tSVTYPE=DUP;END=44906000\tGT\t0/1\n\
             chr4\t60000\tg3\tN\tN[chr19:44905500[\t.\tPASS\tSVTYPE=BND;CHR2=chr19;END=44905500\tGT\t0/1\n\
             chr1\t5000000\to1\tN\t<INV>\t.\tPASS\tSVTYPE=INV;END=5001000\tGT\t0/1\n"
        ),
    );
    // A repeat over APOE.
    fs::write(
        str_path(&root),
        format!(
            "{HEAD}chr19\t44905100\t.\tA\t<STR9>\t.\tPASS\tEND=44905120;REF=10;RL=20;RU=GC;REPID=APOETEST;STR_NORMAL_MAX=30;STR_STATUS=normal\tGT:SO:REPCN\t0/1:SPANNING:10/9\n"
        ),
    )
    .unwrap();
    // A gated result on chrM, at a site with two alternate alleles.
    gz(
        root.join(RUN).join("mito/DEMO-005_chrM_filtered.vcf.gz"),
        &format!(
            "{HEAD}\
             chrM\t3243\t.\tA\tG\t.\tPASS\t.\tGT:AF:DP\t0/1:0.31:2000\n\
             chrM\t16519\t.\tTAC\tCAC,G\t.\tPASS\t.\tGT:AF:DP\t1/2:0.6,0.4:1900\n"
        ),
    );
    let input = with_findings(
        &stdin_with(&["APOE", "CYP2D6"], false),
        &[
            r#"{"id":"gated-mt","level":"info","gate":"gated-mt","title":"A gated mitochondrial result","viewer":"chrM:16519"}"#,
        ],
    );
    let m = og_explore::build(&request(&root, &assets, &input)).unwrap();
    let gated = |t: Option<u32>| m.veil.is_gated(t);

    // Structural variants: one row per gated place, the breakend moved to
    // its mate, and nothing of any call.
    let places: Vec<(&str, u64, u64)> =
        m.sv.rows
            .iter()
            .filter(|r| gated(r.veil))
            .map(|r| (CHROMS[r.chrom], r.s, r.e))
            .collect();
    assert_eq!(
        places,
        [
            ("chr19", 44_905_000, 44_906_000),
            ("chr19", 44_905_499, 44_905_500)
        ]
    );
    for r in m.sv.rows.iter().filter(|r| gated(r.veil)) {
        assert_eq!(
            (
                r.kind.as_str(),
                r.len,
                r.zyg,
                r.chrom2.as_deref(),
                r.pos2,
                r.gene.as_deref(),
                r.class.as_deref(),
                r.n_genes,
                r.step
            ),
            ("", None, "", None, None, None, None, 0, ""),
            "{r:?}"
        );
    }
    assert_eq!(m.sv.layer.count, 1);
    assert_eq!(m.sv.layer.totals, Some((1, 1)));

    // Repeats: the place only.
    let rep = m.str_.rows.iter().find(|r| gated(r.veil)).unwrap();
    assert_eq!(
        (
            rep.locus.as_str(),
            rep.gene.as_deref(),
            rep.unit.as_str(),
            rep.ref_units,
            rep.a1,
            rep.a2,
            rep.normal_max,
            rep.path_min,
            rep.status.as_deref()
        ),
        ("", None, "", None, None, None, None, None, None)
    );

    // Mitochondrial variants: one row at the gated place, no allele.
    let mt: Vec<&og_explore::mito::Row> = m.mito.rows.iter().filter(|r| gated(r.veil)).collect();
    assert_eq!(mt.len(), 1, "{mt:?}");
    assert_eq!(
        (
            mt[0].pos,
            mt[0].reference.as_str(),
            mt[0].alt.as_str(),
            mt[0].af,
            mt[0].depth,
            mt[0].gene.as_deref()
        ),
        (16_519, "", "", None, None, None)
    );
    // m.3243 is a result to act on and 16519 the gated one: no untagged row.
    assert_eq!(m.mito.layer.totals, Some((0, 0)));

    // The document carries none of it.
    let text = doc_text(&m);
    for word in ["DUP", "BND", "chr4", "\"hom\"", "APOETEST", "\"GC\"", "TAC"] {
        assert!(!text.contains(word), "{word} in {text}");
    }
    assert!(text.contains("\"INV\""), "the open call is drawn: {text}");
    fs::remove_dir_all(&root).unwrap();
}

#[test]
fn a_gated_finding_on_a_gene_masks_an_open_one_whatever_its_index() {
    let root = genome_dir("mask");
    // No GENCODE release: the pharmacogene has no place, so the row is
    // tagged by its gene's name. The finding to act on has a place of its
    // own on CYP2D6 and comes first in dict.veil; the gated one has no place
    // the map can draw, so it comes after it.
    fs::remove_dir_all(root.join("reference")).unwrap();
    let assets = repo().join("assets");
    let input = with_findings(
        &stdin_with(&["CYP2D6"], false),
        &[
            r#"{"id":"act-cyp2d6","level":"act","title":"A result to act on in CYP2D6","gene":"CYP2D6","viewer":"chr22:42126000"}"#,
            r#"{"id":"gated-cyp2d6","level":"info","gate":"gated-cyp2d6","title":"A gated result in CYP2D6","gene":"CYP2D6"}"#,
        ],
    );
    let m = og_explore::build(&request(&root, &assets, &input)).unwrap();
    let ix = |id: &str| m.veil.ids.iter().position(|x| x == id).unwrap();
    assert!(ix("act-cyp2d6") < ix("gated-cyp2d6"), "{:?}", m.veil.ids);
    let cyp = m.pgx.rows.iter().find(|r| r.gene == "CYP2D6").unwrap();
    assert_eq!(
        cyp.veil.map(|k| m.veil.ids[k as usize].as_str()),
        Some("gated-cyp2d6")
    );
    // On an adult's page the act result is open; the gated one never is, so
    // the diplotype must not be there to show.
    assert_eq!(
        (
            cyp.diplotype.as_str(),
            cyp.phenotype.as_str(),
            cyp.status.as_str()
        ),
        ("", "", "")
    );
    assert!(!doc_text(&m).contains("*1/*2"));
    fs::remove_dir_all(&root).unwrap();
}

#[test]
fn annotsv_never_brings_back_a_call_the_secondary_choice_withholds() {
    let root = genome_dir("annotsv");
    // LDLR, a secondary-only gene, in the slice; a consensus call on it.
    let gtf = root.join("reference/gencode.v50.basic.genes.gtf");
    let mut text = fs::read_to_string(&gtf).unwrap();
    text.push_str(
        "chr19\tHAVANA\tgene\t11089462\t11133820\t.\t+\t.\tgene_id \"ENSG00000130164.15\"; \
         gene_type \"protein_coding\"; gene_name \"LDLR\";\n",
    );
    fs::write(&gtf, text).unwrap();
    gz(
        sv_path(&root),
        &format!(
            "{HEAD}chr19\t11100000\tsv7\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=11101000\tGT\t0/1\n\
             chr1\t9000000\tsv9\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=9001000\tGT\t0/1\n"
        ),
    );
    fs::write(root.join(RUN).join(og_runlog::files::PREFERENCE), "false\n").unwrap();
    let assets = repo().join("assets");
    // The filtered summary's AnnotSV rows: the same call as sv7 (its genes
    // list does not name LDLR), a call of its own on LDLR, and one far away.
    let input = with_section(
        &stdin_with(&["CFTR"], true),
        "annotsv",
        r#"{"title":"AnnotSV","step":"05","state":"ok","source":"annotsv/DEMO-005.tsv","data":{"rows":[
            {"sv":"chr19:11100000-11101000","type":"DEL","genes":[],"acmg_class":"4","gt":"0/1"},
            {"sv":"chr19:11105000-11106000","type":"DUP","genes":[],"acmg_class":"5","gt":"0/1"},
            {"sv":"chr2:5000000-5001000","type":"DEL","genes":[],"acmg_class":"4","gt":"0/1"}]}}"#,
    );
    let m = og_explore::build(&request(&root, &assets, &input)).unwrap();
    let rows: Vec<(&str, u64)> = m.sv.rows.iter().map(|r| (CHROMS[r.chrom], r.s)).collect();
    assert_eq!(rows, [("chr1", 9_000_000), ("chr2", 5_000_000)]);
    assert_eq!(m.sv.layer.totals, Some((2, 2)));
    fs::remove_dir_all(&root).unwrap();
}

#[test]
fn an_explicit_null_summary_is_none_and_the_folders_is_not_read() {
    let root = genome_dir("null-summary");
    let assets = repo().join("assets");
    // The folder's summary calls a pharmacogene.
    let given = stdin_with(&["CYP2D6"], false);
    let Value::Object(top) = json::loads(std::str::from_utf8(&given).unwrap()).unwrap() else {
        panic!("not an object")
    };
    fs::write(
        root.join(RUN).join("summary.json"),
        json::dumps(top.get("summary").unwrap(), &json::Dump::default()).unwrap(),
    )
    .unwrap();
    let results = json::dumps(top.get("results").unwrap(), &json::Dump::default()).unwrap();
    // No key: the folder's is read.
    let absent = format!(r#"{{"results":{results}}}"#);
    let m = og_explore::build(&request(&root, &assets, absent.as_bytes())).unwrap();
    assert_eq!(m.pgx.layer.state, State::Ok, "{:?}", m.pgx.layer);
    // An explicit null: the caller serves none, so none is read.
    let null = format!(r#"{{"results":{results},"summary":null}}"#);
    let m = og_explore::build(&request(&root, &assets, null.as_bytes())).unwrap();
    assert_eq!(m.pgx.layer.state, State::Missing, "{:?}", m.pgx.layer);
    assert!(m.pgx.rows.is_empty());
    fs::remove_dir_all(&root).unwrap();
}

#[cfg(unix)]
#[test]
fn a_run_file_that_links_to_another_runs_is_not_read() {
    use std::os::unix::fs::symlink;
    let root = genome_dir("links");
    let assets = repo().join("assets");
    let input = stdin();
    // Another run under the same root, with its own calls and summary.
    let other = root.join("OTHER-1");
    for d in ["sv_merged", "mito"] {
        fs::create_dir_all(other.join(d)).unwrap();
    }
    let run = root.join(RUN);
    for (rel, to) in [
        (
            "sv_merged/DEMO-005_sv_consensus.vcf.gz",
            "sv_merged/OTHER-1_sv_consensus.vcf.gz",
        ),
        (
            "mito/DEMO-005_chrM_filtered.vcf.gz",
            "mito/OTHER-1_chrM_filtered.vcf.gz",
        ),
    ] {
        fs::rename(run.join(rel), other.join(to)).unwrap();
        symlink(other.join(to), run.join(rel)).unwrap();
    }
    fs::write(other.join("expansion_hunter.vcf"), format!("{HEAD}{STR}")).unwrap();
    fs::remove_file(str_path(&root)).unwrap();
    symlink(other.join("expansion_hunter.vcf"), str_path(&root)).unwrap();
    let m = og_explore::build(&request(&root, &assets, &input)).unwrap();
    for (name, layer, rows) in [
        ("sv", &m.sv.layer, m.sv.rows.len()),
        ("str", &m.str_.layer, m.str_.rows.len()),
        ("mito", &m.mito.layer, m.mito.rows.len()),
    ] {
        assert_eq!(layer.state, State::Unreadable, "{name}: {layer:?}");
        assert_eq!(rows, 0, "{name}");
        assert!(
            layer.note.as_deref().unwrap_or("").contains("leads out"),
            "{name}: {:?}",
            layer.note
        );
    }
    // The run's summary.json as a link to the other run's: not read.
    let given = stdin_with(&["CYP2D6"], false);
    let Value::Object(top) = json::loads(std::str::from_utf8(&given).unwrap()).unwrap() else {
        panic!("not an object")
    };
    fs::write(
        other.join("summary.json"),
        json::dumps(top.get("summary").unwrap(), &json::Dump::default()).unwrap(),
    )
    .unwrap();
    symlink(other.join("summary.json"), run.join("summary.json")).unwrap();
    let results = json::dumps(top.get("results").unwrap(), &json::Dump::default()).unwrap();
    let absent = format!(r#"{{"results":{results}}}"#);
    let m = og_explore::build(&request(&root, &assets, absent.as_bytes())).unwrap();
    assert_eq!(m.pgx.layer.state, State::Missing, "{:?}", m.pgx.layer);
    // The same file, the run's own: read (the positive control).
    fs::remove_file(run.join("summary.json")).unwrap();
    fs::copy(other.join("summary.json"), run.join("summary.json")).unwrap();
    let m = og_explore::build(&request(&root, &assets, absent.as_bytes())).unwrap();
    assert_eq!(m.pgx.layer.state, State::Ok, "{:?}", m.pgx.layer);
    fs::remove_dir_all(&root).unwrap();
}

#[cfg(unix)]
#[test]
fn a_family_whose_members_file_leads_out_of_its_folder_is_not_read() {
    use std::os::unix::fs::symlink;
    let root = genome_dir("members");
    let outside = std::env::temp_dir().join(format!("og-explore-elsewhere-{}", std::process::id()));
    let _ = fs::remove_dir_all(&outside);
    fs::create_dir_all(&outside).unwrap();
    let members = "sample\tsex\tfather\tmother\tpartner\tsequenced\n\
                   DEMO-005\tmale\t\t\t\tyes\nREL-1\tfemale\t\t\t\tyes\n";
    let pairs = "sample_a\tsample_b\trelatedness\tshared_fraction\nDEMO-005\tREL-1\t0.5\t0.99\n";
    fs::write(outside.join("members.tsv"), members).unwrap();
    let fam = root.join("fam");
    fs::create_dir_all(&fam).unwrap();
    fs::write(fam.join("ibd_pairs.tsv"), pairs).unwrap();
    symlink(outside.join("members.tsv"), fam.join("members.tsv")).unwrap();
    let assets = repo().join("assets");
    let input = stdin();
    let share = |root: &Path| {
        og_explore::build(&request(root, &assets, &input))
            .unwrap()
            .share
    };
    let s = share(&root);
    assert!(s.pairs.is_empty(), "{:?}", s.pairs);
    assert_eq!(s.layer.state, State::Missing, "{:?}", s.layer);
    // The family's own members file: read.
    fs::remove_file(fam.join("members.tsv")).unwrap();
    fs::write(fam.join("members.tsv"), members).unwrap();
    let s = share(&root);
    assert_eq!(s.pairs.len(), 1);
    fs::remove_dir_all(&root).unwrap();
    fs::remove_dir_all(&outside).unwrap();
}

#[test]
fn a_haploid_genotype_is_a_callers_answer() {
    let root = genome_dir("haploid");
    // DEMO-005 is male: outside the pseudoautosomal regions chrX has one
    // copy, where `1` and `1/1` both mean that copy. On an autosome a `1`
    // beside a `1/1` is two answers; inside PAR1 too.
    let head = "##fileformat=VCFv4.1\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tmanta\tdelly\n";
    gz(
        sv_path(&root),
        &format!(
            "{head}\
             chr1\t9000000\ta\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=9001000\tGT\t1\t1/1\n\
             chrX\t100000\tp\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=101000\tGT\t1\t1/1\n\
             chrX\t50000000\tx\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=50001000\tGT\t1\t1/1\n\
             chrX\t60000000\ty\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=60001000\tGT\t1\t./.\n\
             chrX\t70000000\tz\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=70001000\tGT\t1\t0/1\n"
        ),
    );
    let assets = repo().join("assets");
    let input = stdin();
    let m = og_explore::build(&request(&root, &assets, &input)).unwrap();
    let zyg: Vec<(&str, u64, &str)> =
        m.sv.rows
            .iter()
            .map(|r| (CHROMS[r.chrom], r.s, r.zyg))
            .collect();
    assert_eq!(
        zyg,
        [
            ("chr1", 9_000_000, "disagree"),
            ("chrX", 100_000, "disagree"),
            ("chrX", 50_000_000, "hemi"),
            ("chrX", 60_000_000, "hemi"),
            ("chrX", 70_000_000, "disagree"),
        ]
    );
    fs::remove_dir_all(&root).unwrap();
}

#[test]
fn a_withheld_breakend_takes_no_class_from_an_insertion_at_its_place() {
    let root = genome_dir("annotsv-bnd");
    // LDLR, a secondary-only gene, in the slice; a breakend whose mate lies
    // on it, and an insertion at the breakend's own POS.
    let gtf = root.join("reference/gencode.v50.basic.genes.gtf");
    let mut text = fs::read_to_string(&gtf).unwrap();
    text.push_str(
        "chr19\tHAVANA\tgene\t11089462\t11133820\t.\t+\t.\tgene_id \"ENSG00000130164.15\"; \
         gene_type \"protein_coding\"; gene_name \"LDLR\";\n",
    );
    fs::write(&gtf, text).unwrap();
    gz(
        sv_path(&root),
        &format!(
            "{HEAD}chr4\t50000\tins1\tN\t<INS>\t.\tPASS\tSVTYPE=INS;SVLEN=300\tGT\t0/1\n\
             chr4\t50000\tbnd1\tN\tN[chr19:11100100[\t.\tPASS\tSVTYPE=BND;CHR2=chr19;END=11100100\tGT\t0/1\n"
        ),
    );
    fs::write(root.join(RUN).join(og_runlog::files::PREFERENCE), "false\n").unwrap();
    let assets = repo().join("assets");
    // AnnotSV's rows of both calls: the insertion's class is drawn, the
    // withheld breakend's (TRA, SURVIVOR's word for it) never is.
    let input = with_section(
        &stdin_with(&["CFTR"], true),
        "annotsv",
        r#"{"title":"AnnotSV","step":"05","state":"ok","source":"annotsv/DEMO-005.tsv","data":{"rows":[
            {"sv":"chr4:50000-50000","type":"INS","genes":[],"acmg_class":"4","gt":"0/1"},
            {"sv":"chr4:50000-50000","type":"TRA","genes":[],"acmg_class":"5","gt":"0/1"},
            {"sv":"chr4:50000-50000","type":"","genes":[],"acmg_class":"5","gt":"0/1"}]}}"#,
    );
    let m = og_explore::build(&request(&root, &assets, &input)).unwrap();
    let rows: Vec<(&str, u64, &str, Option<&str>)> =
        m.sv.rows
            .iter()
            .map(|r| (CHROMS[r.chrom], r.s, r.kind.as_str(), r.class.as_deref()))
            .collect();
    assert_eq!(rows, [("chr4", 50_000, "INS", Some("4"))]);
    assert_eq!(m.sv.layer.totals, Some((1, 1)));
    fs::remove_dir_all(&root).unwrap();
}

#[cfg(unix)]
#[test]
fn a_saved_choice_is_read_whatever_the_run_status_it_never_needs() {
    use std::os::unix::fs::symlink;
    let root = genome_dir("choice-order");
    let assets = repo().join("assets");
    let run = root.join(RUN);
    let other = root.join("OTHER-1");
    fs::create_dir_all(other.join("logs")).unwrap();
    fs::create_dir_all(run.join("logs")).unwrap();
    let status = "meta\tstarted_epoch\t1\n";
    fs::write(other.join("logs/run_status.tsv"), status).unwrap();
    fs::write(other.join("choice"), "true\n").unwrap();
    let pref = run.join(og_runlog::files::PREFERENCE);
    let run_status = run.join("logs/run_status.tsv");
    let secondary = || request(&root, &assets, b"").secondary();

    // The run's own opt-in, and a run_status.tsv that leads out: the
    // choice is the saved one, the link is never read.
    symlink(other.join("logs/run_status.tsv"), &run_status).unwrap();
    fs::write(&pref, "true\n").unwrap();
    assert!(
        secondary(),
        "the saved opt-in was dropped for a file it never reads"
    );
    // Without a saved choice the link is what would be read: off.
    fs::remove_file(&pref).unwrap();
    assert!(!secondary());
    // The run's own run_status.tsv: read (the positive control).
    fs::remove_file(&run_status).unwrap();
    fs::write(&run_status, status).unwrap();
    assert!(secondary());
    // A saved choice that leads out is never read: off.
    symlink(other.join("choice"), &pref).unwrap();
    assert!(!secondary());
    // A saved choice that cannot be read is off, run_status.tsv or not.
    fs::remove_file(&pref).unwrap();
    fs::write(&pref, "maybe\n").unwrap();
    assert!(!secondary());
    fs::remove_dir_all(&root).unwrap();
}
