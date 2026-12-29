//! assets/paralog_loci.tsv against the models of
//! assets/parascopy_models_v1.7.txt (the checks of the Python test the port
//! replaced, tests/test_paralog_loci.py; its readers' checks are og-couple's
//! `paralog_readers` test).
//!
//! Step 35 runs `parascopy cn-using` once per row of the catalog, with the
//! model file the row names. The models are the genes of the model list
//! (every region of each model of Parascopy's pinned data,
//! models_GRCh38_1KGP_v1.7.tar.gz, Zenodo record 15019940), each as
//! `<gene>.gz`, the file name list.txt gives it.
//!
//!  1. the model list: 167 genes, each with exactly one main region, each
//!     name `<gene>.gz`;
//!  2. the catalog: its columns in order, and every row valid: a model on
//!     the list, a GRCh38 region inside the model's main region,
//!     pscn_reliable yes or no, a known tag and cross-check, a table name
//!     used once, a source; the SMN1 row writes the table `smn`;
//!  3. controls: each planted fault is refused;
//!  4. one owner per locus: no catalog model overlaps a cn-depth row of
//!     bin/cn_loci.tsv but RHCE's cross-check of RHD; every catalog gene
//!     assets/callability_genes.tsv lists has the owner parascopy, and the
//!     catalog genes it does not list are the 8 of NOT_IN_CALLABILITY.
//!  5. a pooled copy inside a recurrent CNV region: each model with a copy
//!     inside a 1q21.1 or 15q13 interval row of bin/cn_loci.tsv points its
//!     reading to those rows and is not tagged carrier.

use std::collections::{BTreeSet, HashMap, HashSet};

fn repo(rel: &str) -> String {
    format!("{}/../../../{rel}", env!("CARGO_MANIFEST_DIR"))
}

const COLUMNS: [&str; 9] = [
    "model",
    "genes",
    "region",
    "reading",
    "pscn_reliable",
    "tag",
    "cross_check",
    "table",
    "source",
];
const TAGS: [&str; 5] = ["carrier", "SF", "disease", "PGx", "trait"];
const CROSS_CHECKS: [&str; 3] = ["paraphase", "cn-depth", "none"];
/// The one catalog model allowed to overlap a cn-depth row of
/// bin/cn_loci.tsv: RHCE's model covers most of RHD, and the catalog reads
/// it as a cross-check.
const CN_DEPTH_EXEMPT: [(&str, &str); 1] = [("RHCE.gz", "RHD")];
/// The catalog genes assets/callability_genes.tsv does not list.
/// build-callability.sh takes its genes from GIAB's CMRG list and genome
/// stratifications and from the ACMG SF and CPIC lists, never from this
/// catalog: seven are pseudogenes,
/// which it leaves out as not protein-coding, and none of its reasons
/// applies to DEFA3. A new catalog gene missing there, or one of these
/// listed, changes this set and goes red: rebuild, or extend the set.
const NOT_IN_CALLABILITY: [&str; 8] = [
    "CELP", "GBAP1", "NCF1B", "NCF1C", "OTOAP1", "PMS2CL", "STRCP1", "DEFA3",
];

/// Data lines (no comment, no blank), split on tabs.
fn data_lines(text: &str) -> Vec<Vec<String>> {
    text.lines()
        .filter(|l| !l.trim().is_empty() && !l.starts_with('#'))
        .map(|l| l.split('\t').map(str::to_owned).collect())
        .collect()
}

fn read(path: &str) -> String {
    std::fs::read_to_string(path).unwrap()
}

/// One `<gene>.gz` per main line of the region file.
fn read_models(text: &str) -> Vec<String> {
    data_lines(text)
        .into_iter()
        .filter(|r| r.len() == 3 && r[2] == "main")
        .map(|r| format!("{}.gz", r[0]))
        .collect()
}

/// `^\d+$`, as the Python's `\d+`.
fn digits(s: &str) -> bool {
    !s.is_empty() && s.bytes().all(|b| b.is_ascii_digit())
}

/// `chr[0-9XY]+:\d+-\d+` -> (chrom, start, end), 1-based and inclusive.
fn span(text: &str) -> Option<(String, i64, i64)> {
    let (c, rest) = text.split_once(':')?;
    let (s, e) = rest.split_once('-')?;
    let ok = c.len() > 3
        && c.starts_with("chr")
        && c[3..]
            .bytes()
            .all(|b| b.is_ascii_digit() || b == b'X' || b == b'Y')
        && digits(s)
        && digits(e);
    if !ok {
        return None;
    }
    Some((c.to_owned(), s.parse().ok()?, e.parse().ok()?))
}

type Regions = HashMap<String, Vec<(String, i64, i64, String)>>;

/// `<gene>.gz` -> every region of the model, 1-based.
fn model_regions(text: &str) -> Regions {
    let mut out: Regions = HashMap::new();
    for r in data_lines(text) {
        let (c, rest) = r[1].split_once(':').unwrap();
        let (s, e) = rest.split_once('-').unwrap();
        out.entry(format!("{}.gz", r[0])).or_default().push((
            c.to_owned(),
            s.parse().unwrap(),
            e.parse().unwrap(),
            r[2].clone(),
        ));
    }
    out
}

fn table_rows(text: &str) -> Vec<HashMap<String, String>> {
    let lines = data_lines(text);
    lines[1..]
        .iter()
        .map(|r| lines[0].iter().cloned().zip(r.iter().cloned()).collect())
        .collect()
}

/// (locus, chrom, start, end) of every target and control of the cn_loci
/// rows the depth engine owns, 1-based inclusive (the file is BED).
fn cn_depth_parts(text: &str) -> Vec<(String, String, i64, i64)> {
    let mut out = Vec::new();
    for r in table_rows(text) {
        if r["owner"] != "cn-depth" {
            continue;
        }
        for part in format!("{};{}", r["targets"], r["controls"]).split(';') {
            let c: Vec<&str> = part.split(':').collect();
            if c.len() >= 2
                && let Some((s, e)) = c[1].split_once('-')
            {
                out.push((
                    r["locus"].clone(),
                    r["chrom"].clone(),
                    s.parse::<i64>().unwrap() + 1,
                    e.parse().unwrap(),
                ));
            }
        }
    }
    out
}

/// Every overlap of a catalog model's region with a cn-depth row's target
/// or control that the exemptions do not name.
fn owner_problems(
    models: &[String],
    regions: &Regions,
    parts: &[(String, String, i64, i64)],
    exempt: &[(&str, &str)],
) -> Vec<String> {
    let mut out = Vec::new();
    for m in models {
        for (c, s, e, kind) in regions.get(m).into_iter().flatten() {
            for (locus, cc, cs, ce) in parts {
                if c == cc && s <= ce && cs <= e && !exempt.contains(&(m.as_str(), locus.as_str()))
                {
                    out.push(format!(
                        "{m} ({kind} {c}:{s}-{e}) overlaps cn_loci row {locus} ({cc}:{cs}-{ce})"
                    ));
                }
            }
        }
    }
    out
}

/// Every catalog gene the callability catalog lists without the owner parascopy.
fn callability_problems(
    catalog: &HashSet<String>,
    rows: &[HashMap<String, String>],
) -> Vec<String> {
    rows.iter()
        .filter(|r| catalog.contains(&r["gene"]) && r["owner"] != "parascopy")
        .map(|r| format!("{} has owner {}", r["gene"], r["owner"]))
        .collect()
}

/// A word of the shapes scripts/35-paralogs.sh accepts.
fn model_word(s: &str) -> bool {
    s.len() > 3
        && s.ends_with(".gz")
        && s[..s.len() - 3]
            .bytes()
            .all(|b| b.is_ascii_alphanumeric() || b"._-".contains(&b))
}

fn region_word(s: &str) -> bool {
    let nz = |x: &str| digits(x) && !x.starts_with('0');
    span(s).is_some_and(|_| {
        let (_, rest) = s.split_once(':').unwrap();
        let (a, b) = rest.split_once('-').unwrap();
        nz(a) && nz(b)
    })
}

fn table_word(s: &str) -> bool {
    let mut b = s.bytes();
    b.next().is_some_and(|c| c.is_ascii_alphanumeric())
        && b.all(|c| c.is_ascii_alphanumeric() || c == b'_' || c == b'-')
}

/// Every problem of a catalog (its text, comments included).
fn problems(text: &str, models: &HashSet<String>, regions: Option<&Regions>) -> Vec<String> {
    let rows = data_lines(text);
    if rows.is_empty() || rows[0] != COLUMNS {
        return vec![format!("header is {:?}, want {COLUMNS:?}", rows.first())];
    }
    let mut out = Vec::new();
    let mut tables = HashSet::new();
    for (i, r) in rows[1..].iter().enumerate() {
        let n = i + 2;
        if r.len() != COLUMNS.len() {
            out.push(format!("row {n}: {} columns", r.len()));
            continue;
        }
        let c: HashMap<&str, &str> = COLUMNS
            .iter()
            .copied()
            .zip(r.iter().map(String::as_str))
            .collect();
        if !models.contains(c["model"]) {
            out.push(format!(
                "row {n}: model {} is not in the pinned model list",
                c["model"]
            ));
        }
        let contigs: Vec<String> = (1..=22)
            .map(|i| format!("chr{i}"))
            .chain(["chrX".into(), "chrY".into()])
            .collect();
        match span(c["region"]) {
            Some((ch, s, e)) if contigs.contains(&ch) && s >= 1 && s <= e => {
                if let Some(m) = regions.and_then(|g| g.get(c["model"]))
                    && !m
                        .iter()
                        .any(|(mc, ms, me, k)| k == "main" && *mc == ch && *ms <= s && e <= *me)
                {
                    out.push(format!(
                        "row {n}: region {} is not inside the main region of {}",
                        c["region"], c["model"]
                    ));
                }
            }
            _ => out.push(format!(
                "row {n}: region {} is not chrom:start-end on GRCh38",
                c["region"]
            )),
        }
        if !CROSS_CHECKS.contains(&c["cross_check"]) {
            out.push(format!("row {n}: cross_check {}", c["cross_check"]));
        }
        if !["yes", "no"].contains(&c["pscn_reliable"]) {
            out.push(format!("row {n}: pscn_reliable {}", c["pscn_reliable"]));
        }
        if !TAGS.contains(&c["tag"]) {
            out.push(format!("row {n}: tag {}", c["tag"]));
        }
        // model, region and table reach a shell loop and file names: the
        // patterns of scripts/35-paralogs.sh (a table is never "." or "..")
        for (k, ok) in [
            ("model", model_word(c["model"])),
            ("region", region_word(c["region"])),
            ("table", table_word(c["table"])),
        ] {
            if !ok {
                out.push(format!(
                    "row {n}: {k} {:?} is not what the step accepts",
                    c[k]
                ));
            }
        }
        if tables.contains(c["table"]) || ["hba", "paraphase"].contains(&c["table"]) {
            out.push(format!("row {n}: table {} is used twice", c["table"]));
        }
        tables.insert(c["table"].to_owned());
        for k in ["genes", "reading", "source"] {
            if c[k].trim().is_empty() {
                out.push(format!("row {n}: empty {k}"));
            }
        }
    }
    if !rows[1..].iter().any(|r| {
        r.first().map(String::as_str) == Some("SMN1.gz")
            && r.len() == COLUMNS.len()
            && r[7] == "smn"
    }) {
        out.push("no SMN1.gz row writing the table smn, which the reports read".into());
    }
    // Two or more SMN1 copies lower the carrier risk; they never rule a
    // carrier out, as the reports say.
    if rows[1..].iter().any(|r| {
        r.first().map(String::as_str) == Some("SMN1.gz")
            && r.get(3).is_some_and(|x| x.contains("not a carrier"))
    }) {
        out.push("the SMN1.gz reading calls two or more copies not a carrier".into());
    }
    out
}

struct Fix {
    models: HashSet<String>,
    regions: Regions,
    catalog: String,
}

fn fix() -> Fix {
    let text = read(&repo("assets/parascopy_models_v1.7.txt"));
    Fix {
        models: read_models(&text).into_iter().collect(),
        regions: model_regions(&text),
        catalog: read(&repo("assets/paralog_loci.tsv")),
    }
}

#[test]
fn the_model_list() {
    let text = read(&repo("assets/parascopy_models_v1.7.txt"));
    let models = read_models(&text);
    let genes: HashSet<String> = data_lines(&text)
        .into_iter()
        .map(|r| r[0].clone())
        .collect();
    assert_eq!(models.len(), 167, "the model list has 167 names");
    let unique: HashSet<&String> = models.iter().collect();
    assert!(
        unique.len() == models.len() && models.len() == genes.len(),
        "each model has one main region"
    );
    assert!(
        models.iter().all(|m| model_word(m)),
        "each name is <model>.gz"
    );
    assert!(unique.contains(&"SMN1.gz".to_owned()) && unique.contains(&"GBA.gz".to_owned()));
}

#[test]
fn the_catalog_and_its_controls() {
    let f = fix();
    let found = problems(&f.catalog, &f.models, Some(&f.regions));
    assert!(found.is_empty(), "every row is valid: {}", found.join("; "));
    assert_eq!(table_rows(&f.catalog).len(), 37, "the SMN1 row and 36 more");
    let head = format!("{}\n", COLUMNS.join("\t"));
    let smn = "SMN1.gz\tSMN1,SMN2\tchr5:70951946-70951946\tx\tyes\tcarrier\tparaphase\tsmn\ts\n";
    let alone = problems(&format!("{head}{smn}"), &f.models, None);
    assert!(
        alone.is_empty(),
        "control: the SMN1 row alone is valid: {alone:?}"
    );
    for (desc, row) in [
        (
            "a model not on the list (GBA1.gz)",
            "GBA1.gz\tGBA1\tchr1:155234452-155244699\tx\tno\tcarrier\tnone\tgba\ts\n",
        ),
        (
            "a model the data does not have (CYP21A2.gz)",
            "CYP21A2.gz\tCYP21A2\tchr6:32038265-32041670\tx\tno\tcarrier\tnone\tcyp21a2\ts\n",
        ),
        (
            "a region outside its model's main region",
            "GBA.gz\tGBA1\tchr5:70951946-70951946\tx\tno\tcarrier\tnone\tgba\ts\n",
        ),
        (
            "an unknown cross_check",
            "GBA.gz\tGBA1\tchr1:155234452-155244699\tx\tno\tcarrier\tgauchian\tgba\ts\n",
        ),
        (
            "a region on no GRCh38 contig",
            "GBA.gz\tGBA1\tchr1_alt:1-2\tx\tno\tcarrier\tnone\tgba\ts\n",
        ),
        (
            "a region that ends before it starts",
            "GBA.gz\tGBA1\tchr1:20-10\tx\tno\tcarrier\tnone\tgba\ts\n",
        ),
        (
            "a repeated table name",
            "GBA.gz\tGBA1\tchr1:155234452-155244699\tx\tno\tcarrier\tnone\tsmn\ts\n",
        ),
        (
            "a table name with a space",
            "GBA.gz\tGBA1\tchr1:155234452-155244699\tx\tno\tcarrier\tnone\tg a\ts\n",
        ),
        (
            "a table name the step refuses (gba:2)",
            "GBA.gz\tGBA1\tchr1:155234452-155244699\tx\tno\tcarrier\tnone\tgba:2\ts\n",
        ),
        (
            "a table name that is a path (..)",
            "GBA.gz\tGBA1\tchr1:155234452-155244699\tx\tno\tcarrier\tnone\t..\ts\n",
        ),
        (
            "an unknown tag",
            "GBA.gz\tGBA1\tchr1:155234452-155244699\tx\tno\tcancer\tnone\tgba\ts\n",
        ),
    ] {
        assert!(
            !problems(&format!("{head}{smn}{row}"), &f.models, Some(&f.regions)).is_empty(),
            "control: {desc} is refused"
        );
    }
    let no_smn = "GBA.gz\tGBA1\tchr1:155234452-155244699\tx\tno\tcarrier\tnone\tgba\ts\n";
    assert!(
        !problems(&format!("{head}{no_smn}"), &f.models, None).is_empty(),
        "a catalog without the SMN1 row"
    );
}

/// Pachyonychia congenita (KRT6A/B/C) and monilethrix (KRT86) come from
/// dominant missense or small in-frame variants, not from a change in copy
/// number. Their readings say copy number cannot see those variants and
/// that a change in the count is not a sign of the disease.
#[test]
fn the_keratin_readings_do_not_read_a_copy_change_as_their_disease() {
    let rows = table_rows(&fix().catalog);
    for (model, disease) in [
        ("KRT6C.gz", "pachyonychia congenita"),
        ("KRT86.gz", "monilethrix"),
    ] {
        let r = rows
            .iter()
            .find(|r| r["model"] == model)
            .unwrap_or_else(|| panic!("a {model} row"));
        let reading = &r["reading"];
        for want in [
            disease,
            "dominant missense",
            "which copy number cannot see",
            "a change in this count is not a sign of it",
        ] {
            assert!(reading.contains(want), "{model}: {want}: {reading}");
        }
    }
}

#[test]
fn the_c4_reading_claims_no_c4a_count() {
    // The C4 count is C4A and C4B together (psCN not reliable), so its
    // reading must not tie a C4A-specific risk to it.
    let f = fix();
    let rows = table_rows(&f.catalog);
    let c4 = rows.iter().find(|r| r["table"] == "c4").expect("a C4 row");
    let reading = &c4["reading"];
    assert_eq!(c4["pscn_reliable"], "no");
    assert!(
        reading.contains("cannot tell C4A from C4B")
            && !reading.contains("more C4A copies go with"),
        "{reading}"
    );
    assert!(
        reading.contains("lupus") && c4["source"].contains("PMID 32499649"),
        "{reading}"
    );
}

#[test]
fn one_owner_per_locus() {
    let f = fix();
    let rows = table_rows(&f.catalog);
    let parts = cn_depth_parts(&read(&repo("bin/cn_loci.tsv")));
    let loci: BTreeSet<&str> = parts.iter().map(|p| p.0.as_str()).collect();
    assert!(
        loci.contains("HBA") && loci.contains("RHD"),
        "cn-depth rows to compare with: {loci:?}"
    );
    let models: Vec<String> = rows.iter().map(|r| r["model"].clone()).collect();
    let found = owner_problems(&models, &f.regions, &parts, &CN_DEPTH_EXEMPT);
    assert!(
        found.is_empty(),
        "no overlap but the RHCE cross-check: {:?}",
        &found[..found.len().min(5)]
    );
    assert!(
        owner_problems(&models, &f.regions, &parts, &[])
            .iter()
            .any(|x| x.contains("RHCE.gz") && x.contains("RHD")),
        "control: without the exemption RHCE's model is refused"
    );
    let mut planted = f.regions.clone();
    planted.insert(
        "HBAX.gz".into(),
        vec![("chr16".into(), 172000, 178000, "main".into())],
    );
    assert!(
        !owner_problems(&["HBAX.gz".into()], &planted, &parts, &CN_DEPTH_EXEMPT).is_empty(),
        "control: a model over HBA1 and HBA2 is refused"
    );
    let rhce = rows
        .iter()
        .find(|r| r["model"] == "RHCE.gz")
        .expect("an RHCE row");
    assert_eq!(rhce["cross_check"], "cn-depth");
    assert!(!rhce["genes"].split(',').any(|g| g == "RHD"));
    let catalog: HashSet<String> = rows
        .iter()
        .flat_map(|r| r["genes"].split(',').map(str::to_owned))
        .collect();
    let cal = table_rows(&read(&repo("assets/callability_genes.tsv")));
    let found = callability_problems(&catalog, &cal);
    assert!(found.is_empty(), "{}", found.join("; "));
    let listed: HashSet<&str> = cal
        .iter()
        .map(|r| r["gene"].as_str())
        .filter(|g| catalog.contains(*g))
        .collect();
    assert!(
        ["GBA1", "C4A", "AMY1C", "SMN1"]
            .iter()
            .all(|g| listed.contains(g))
    );
    let unlisted = |cal: &[HashMap<String, String>]| -> BTreeSet<String> {
        let have: HashSet<&str> = cal.iter().map(|r| r["gene"].as_str()).collect();
        catalog
            .iter()
            .filter(|g| !have.contains(g.as_str()))
            .cloned()
            .collect()
    };
    let want: BTreeSet<String> = NOT_IN_CALLABILITY.iter().map(|s| (*s).to_owned()).collect();
    assert_eq!(
        unlisted(&cal),
        want,
        "the 8 known catalog genes the callability catalog does not list"
    );
    let mut planted_defa3 = cal.clone();
    let mut defa3 = cal[0].clone();
    defa3.insert("gene".into(), "DEFA3".into());
    defa3.insert("owner".into(), "parascopy".into());
    planted_defa3.push(defa3);
    assert_ne!(
        unlisted(&planted_defa3),
        want,
        "control: a row for DEFA3 makes the set differ"
    );
    let planted_cal: Vec<HashMap<String, String>> = cal
        .iter()
        .map(|r| {
            let mut r = r.clone();
            if r["gene"] == "C4A" {
                r.insert("owner".into(), ".".into());
            }
            r
        })
        .collect();
    assert!(
        !callability_problems(&catalog, &planted_cal).is_empty(),
        "control: owner '.' is refused"
    );
}

/// CFH's 3' end and its copy in CFHR1: a count of 3 fits the common
/// CFHR3-CFHR1 deletion and also a CFH::CFHR1 hybrid gene, an allele for
/// atypical haemolytic uraemic syndrome (Venables 2006, PMID 17076561). The
/// reading must not name the deletion alone.
#[test]
fn the_cfh_reading_names_the_hybrid_the_same_count_fits() {
    let rows = table_rows(&fix().catalog);
    let cfh = rows
        .iter()
        .find(|r| r["model"] == "CFH.gz")
        .expect("a row for CFH.gz");
    let reading = &cfh["reading"];
    assert!(!reading.contains("3 or 2 is the common"), "{reading}");
    for want in [
        "CFHR3-CFHR1 deletion",
        "CFH::CFHR1 hybrid",
        "cannot tell",
        "MLPA",
    ] {
        assert!(reading.contains(want), "{want}: {reading}");
    }
    assert!(cfh["source"].contains("PMID 17076561"), "{}", cfh["source"]);
}

/// NEB's triplicate repeat: one repeat copy more or less than 6 is seen in
/// healthy people (6 of 60 controls in Kiiski 2016, PMID 26197980); gains of
/// two or more were found in recessive nemaline myopathy. The reading must
/// not tie every one-copy change to the disease.
#[test]
fn the_neb_reading_says_a_one_copy_change_is_seen_in_healthy_people() {
    let rows = table_rows(&fix().catalog);
    let neb = rows
        .iter()
        .find(|r| r["model"] == "NEB.gz")
        .expect("a row for NEB.gz");
    let reading = &neb["reading"];
    assert!(
        reading.contains("5 or 7") && reading.contains("healthy people"),
        "{reading}"
    );
    assert!(reading.contains("2 or more"), "{reading}");
    assert!(
        !reading.contains("a gain or loss of a repeat copy is linked"),
        "{reading}"
    );
    assert!(neb["source"].contains("PMID 26197980"), "{}", neb["source"]);
}

/// ABCC6P1 matches ABCC6 exons 1-9 but ABCC6P2 only exons 1-4 (Pulkkinen
/// 2001, PMID 11702217): in the model, the copy near 14.8 Mb is shorter than
/// the main region. So the normal agCN is 6 over part of the region and 4
/// over the rest, and the reading must not give one baseline of 6.
#[test]
fn the_abcc6_reading_gives_both_baselines() {
    let f = fix();
    let regions = &f.regions["ABCC6.gz"];
    let len = |r: &(String, i64, i64, String)| r.2 - r.1 + 1;
    let main = regions.iter().find(|r| r.3 == "main").unwrap();
    let p2: i64 = regions
        .iter()
        .filter(|r| r.3 == "copy" && r.1 < 15_000_000)
        .map(len)
        .sum();
    assert!(
        p2 < len(main),
        "control: the ABCC6P2 copy covers only part of the main region"
    );
    let rows = table_rows(&f.catalog);
    let abcc6 = rows.iter().find(|r| r["table"] == "abcc6").unwrap();
    let reading = &abcc6["reading"];
    assert!(!reading.contains("under 6 means a deletion"), "{reading}");
    assert!(reading.contains("6 over exons 1-4"), "{reading}");
    assert!(reading.contains("4 over exons 5-9"), "{reading}");
    assert!(reading.contains("cannot tell apart"), "{reading}");
    assert!(
        reading.contains("exon 23-29 deletion, is outside"),
        "{reading}"
    );
}

/// The KLRC2 model's main region lies between KLRC3 and KLRC2, and its
/// copies run from KLRC2 towards KLRC1: agCN counts the region's homologous
/// segments, not copies of the KLRC2 gene. A low count fits the common
/// deletion (Miyashita 2004, PMID 14688071) but does not confirm it.
#[test]
fn the_klrc2_reading_counts_segments() {
    let rows = table_rows(&fix().catalog);
    let klrc2 = rows.iter().find(|r| r["table"] == "klrc2").unwrap();
    let reading = &klrc2["reading"];
    assert!(
        !reading.contains("KLRC2 (NKG2C) and its copies"),
        "{reading}"
    );
    assert!(reading.contains("homologous segments"), "{reading}");
    assert!(reading.contains("cannot confirm"), "{reading}");
}

/// Both CEL-CELP hybrids lower the CEL agCN the same way, but only CEL-HYB1
/// goes with chronic pancreatitis, in European cohorts (Fjeld 2015, PMID
/// 25774637); CEL-HYB2 showed no such link in the Chinese, Japanese and
/// Indian cohorts studied (Zou 2016, PMID 26946345), which does not rule
/// one out elsewhere. The reading must not tie any low count to the
/// disease, nor claim more for CEL-HYB2 than those cohorts show.
#[test]
fn the_cel_reading_does_not_name_one_hybrid_from_the_count() {
    let rows = table_rows(&fix().catalog);
    let cel = rows.iter().find(|r| r["table"] == "cel").unwrap();
    let reading = &cel["reading"];
    assert!(
        !reading.contains("a CEL-CELP hybrid allele goes with chronic pancreatitis"),
        "{reading}"
    );
    assert!(reading.contains("cannot tell which hybrid"), "{reading}");
    assert!(reading.contains("CEL-HYB1"), "{reading}");
    assert!(reading.contains("CEL-HYB2"), "{reading}");
    assert!(
        reading.contains(
            "CEL-HYB2) showed no such link in the Chinese, Japanese and Indian cohorts studied"
        ),
        "{reading}"
    );
    assert!(!reading.contains("has no such link"), "{reading}");
}

/// PMS2's model covers only the 3' exons PMS2CL copies: its reading must say
/// so, or an agCN of 4 reads as no PMS2 deletion on an ACMG SF gene.
#[test]
fn the_pms2_reading_names_the_exons_it_covers() {
    let f = fix();
    let row = table_rows(&f.catalog)
        .into_iter()
        .find(|r| r["model"] == "PMS2.gz")
        .expect("a PMS2.gz row");
    let reading = &row["reading"];
    for words in [
        "only PMS2 exons 12 to 15",
        "not exons 1 to 11",
        "4 does not rule out a PMS2 deletion",
    ] {
        assert!(
            reading.contains(words),
            "PMS2 reading lacks '{words}': {reading}"
        );
    }
}

/// The STRC model's region also holds CATSPER2 (its coding exons in
/// assets/callability_exons.tsv lie inside it), and the common STRC deletion
/// often takes CATSPER2 too: on both chromosomes in a male that is
/// deafness-infertility syndrome (Zhang 2007, PMID 17098888). The reading
/// says the count is regional and names the second condition; CATSPER2 stays
/// out of the genes column, which names the genes a row owns.
#[test]
fn the_strc_reading_names_catsper2() {
    let rows = table_rows(&fix().catalog);
    let strc = rows.iter().find(|r| r["table"] == "strc").unwrap();
    let (chrom, start, end) = span(&strc["region"]).unwrap();
    let exons = read(&repo("assets/callability_exons.tsv"));
    let inside = exons
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| l.split('\t').collect::<Vec<_>>())
        .filter(|c| c.len() >= 6 && c[1] == "CATSPER2" && c[3] == chrom)
        .filter(|c| {
            let (s, e): (i64, i64) = (c[4].parse().unwrap(), c[5].parse().unwrap());
            s >= start && e <= end
        })
        .count();
    assert!(inside > 0, "control: CATSPER2 exons lie in the STRC region");
    let reading = &strc["reading"];
    assert!(reading.contains("also covers CATSPER2"), "{reading}");
    assert!(reading.contains("not STRC alone"), "{reading}");
    assert!(
        reading.contains("deafness-infertility syndrome"),
        "{reading}"
    );
    assert!(reading.contains("male infertility"), "{reading}");
    assert_eq!(strc["genes"], "STRC,STRCP1");
}

/// (band, locus, chrom, start, end) of each interval row of bin/cn_loci.tsv
/// whose locus starts with one of `bands`: the span from its first target to
/// its last, 1-based inclusive. The interval rows leave the segmental
/// duplications out of their targets, so a model copy can sit inside a
/// region's span without touching a target.
fn interval_spans<'a>(text: &str, bands: &[&'a str]) -> Vec<(&'a str, String, String, i64, i64)> {
    let mut out = Vec::new();
    for r in table_rows(text) {
        let Some(band) = bands.iter().find(|b| r["locus"].starts_with(**b)) else {
            continue;
        };
        if r["kind"] != "interval" {
            continue;
        }
        let ends: Vec<(i64, i64)> = r["targets"]
            .split(';')
            .filter_map(|t| t.split(':').nth(1)?.split_once('-'))
            .map(|(s, e)| (s.parse::<i64>().unwrap() + 1, e.parse().unwrap()))
            .collect();
        let start = ends.iter().map(|x| x.0).min().unwrap();
        let end = ends.iter().map(|x| x.1).max().unwrap();
        out.push((*band, r["locus"].clone(), r["chrom"].clone(), start, end));
    }
    out
}

/// A model with a copy inside a recurrent CNV region of 1q21.1 or 15q13
/// pools that copy into its agCN, so a change of one copy can come from the
/// CNV and not from the row's disease gene. Its reading names the region,
/// says depth alone cannot tell which copy changed, and points to the
/// interval rows; and the row is not tagged carrier.
#[test]
fn a_pooled_copy_inside_a_recurrent_cnv_region_is_named() {
    let f = fix();
    let spans = interval_spans(&read(&repo("bin/cn_loci.tsv")), &["1q21.1", "15q13"]);
    assert!(
        spans.iter().any(|s| s.0 == "1q21.1") && spans.iter().any(|s| s.0 == "15q13"),
        "interval rows to compare with: {spans:?}"
    );
    let mut found = BTreeSet::new();
    let mut wrong = Vec::new();
    for r in table_rows(&f.catalog) {
        let regions = &f.regions[&r["model"]];
        let bands: BTreeSet<&str> = spans
            .iter()
            .filter(|(_, _, c, s, e)| {
                regions
                    .iter()
                    .any(|(rc, rs, re, _)| rc == c && rs <= e && s <= re)
            })
            .map(|x| x.0)
            .collect();
        if bands.is_empty() {
            continue;
        }
        let (model, reading) = (r["model"].as_str(), r["reading"].as_str());
        found.insert(model.to_owned());
        for b in bands {
            if !reading.contains(&format!("see the {b} rows of the copy-number intervals")) {
                wrong.push(format!(
                    "{model}: the reading does not point to the {b} rows"
                ));
            }
        }
        if !reading.contains("total depth alone cannot tell which copy changed") {
            wrong.push(format!("{model}: the reading blames one copy"));
        }
        if r["tag"] == "carrier" {
            wrong.push(format!("{model}: a pooled change is tagged carrier"));
        }
    }
    assert_eq!(
        found,
        ["CHRNA7.gz", "HYDIN.gz", "NOTCH2.gz"]
            .map(str::to_owned)
            .into(),
        "the models with a copy in a 1q21.1 or 15q13 region"
    );
    assert!(wrong.is_empty(), "{}", wrong.join("; "));
}
