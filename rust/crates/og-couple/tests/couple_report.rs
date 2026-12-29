//! `og couple screen` and `og couple genes` (step 39 and the Nextflow
//! COUPLE_CARRIER process) on synthetic step outputs at the real coordinates
//! of assets/carrier_genes.tsv. These are the checks of the Python test the
//! port replaced (tests/test_couple_report.py), section by section:
//!
//!  1. the carrier list: every ACMG tier 3 gene (97 autosomal recessive, 16
//!     X-linked) is in it, the ACOG genes are marked, every row has a GRCh38
//!     span on chr1 to chrX, and a chrX gene outside the PARs is X-linked;
//!  2. one variant in the same recessive gene in each partner is one shared
//!     gene, a variant in another gene is one partner only, a gene outside
//!     the list is left out;
//!  3. Delly deletions: over an exon, not inside an intron, not filtered,
//!     not without the exon list; the read-depth rule for long ones, the
//!     length rule and the common-deletion rule;
//!  4. a homozygous hit gives 1 in 2, two het hits in one partner say the
//!     chance can be higher;
//!  5. X-linked genes and repeats;
//!  6. SMN1 (Parascopy) and CYP21A2 not assessed;
//!  7. the residual-risk lines name what was not assessed; the partner
//!     tables are the couple table;
//!  8. red controls;
//!  9. the same inputs give the same bytes;
//! 10. `genes`: the list rebuilt from a small Orphanet and GENCODE extract;
//! 11. the carrier deletion alleles and AZF regions of step 35's interval
//!     table, and the shared risk they add.
//!
//! Section 12 (a split half call is one copy) is the unit test
//! `zygosity_counts_a_missing_allele_in_the_ploidy` beside the rule, and the
//! half-call wording is checked here.

mod common;

use common::{Dir, HEAD, by_gene, cell, genes, og, read, repo, rows};
use std::collections::{BTreeSet, HashMap};

const ACMG: &str = "HBB XPC TYR CYP21A2 PAH CFTR TNXB HEXA GJB2 DHCR7 ATP7B ASPA ACADM NPHS1 PMM2 FKTN SLC26A4 ERCC2
DYNC2H1 CEP290 GBE1 GAA CHRNE G6PC1 OCA2 COL7A1 ABCC8 ALDOB FANCC GRIP1 BCKDHB ANO10 NAGA SMPD1 USH2A MMUT CPT2
AHI1 DHDDS SLC19A3 GALT CYP11A1 TF MMACHC ABCA3 GBA1 MCOLN1 GNPTAB AGA PCDH15 FAH AIRE BBS2 CYP27A1 CCDC88C FMO3
TMEM216 CNGB3 MCPH1 SLC37A4 PRF1 SCO2 AGXT ACADVL ASL EVC2 ARSA MVK PKHD1 BTD ALPL BBS1 CLCN1 CYP27B1 POLG MCCC2
MLC1 ACAT1 CC2D2A SLC26A2 CBS LRP2 IDUA FKRP RNASEH2B RARS2 HBA1 HBA2 SMN1 HPS1 HPS3 ELP1 FXN DLD NEB CLRN1
BLM";
const ACMG_XL: &str = "ABCD1 AFF2 ARX DMD F8 F9 FMR1 GLA L1CAM MID1 NR0B1 OTC PLP1 RPGR RS1 SLC6A8";
const ACOG: &str = "CFTR SMN1 HBB HBA1 HBA2 FMR1 HEXA ASPA ELP1 BLM ABCC8 FANCC GBA1 G6PC1 TMEM216 BCKDHB MCOLN1 SMPD1 PCDH15 CLRN1";
const REVIEWED: &str = "criteria_provided,_multiple_submitters,_no_conflicts";

fn words(s: &str) -> BTreeSet<String> {
    s.split_whitespace().map(str::to_owned).collect()
}

/// The carrier list and the PAR file of the repository.
struct Fixture {
    list: HashMap<String, common::Gene>,
    genes: String,
    par: String,
}

impl Fixture {
    fn new() -> Fixture {
        let genes = repo("assets/carrier_genes.tsv");
        Fixture {
            list: common::genes(&genes),
            genes,
            par: repo("assets/par_grch38.bed"),
        }
    }

    /// The middle of a gene of the list, moved by `off`.
    fn mid(&self, gene: &str, off: i64) -> (String, i64) {
        let g = &self.list[gene];
        (g.chrom.clone(), (g.start + g.end).div_euclid(2) + off)
    }

    /// A ClinVar pathogenic hit of step 06 in `gene`.
    fn hit(&self, gene: &str, gt: &str, off: i64) -> String {
        let (c, p) = self.mid(gene, off);
        hit_at(gene, gt, off, &c, p)
    }
}

fn hit_at(gene: &str, gt: &str, off: i64, c: &str, p: i64) -> String {
    let disease = match gene {
        "NAGA" => ";CLNDN=Schindler_disease",
        "DMD" => ";CLNDN=Duchenne_and_Becker_muscular_dystrophy",
        _ => "",
    };
    format!(
        "{c}\t{p}\t9000{}\tA\tG\t.\tPASS\tGENEINFO={gene}:1;CLNSIG=Pathogenic;CLNREVSTAT={REVIEWED}{disease}\tGT:GQ:DP\t{gt}:60:30\n",
        off % 97
    )
}

fn deletion(c: &str, s: i64, e: i64, filt: &str) -> String {
    format!("{c}\t{s}\tDEL0\tN\t<DEL>\t.\t{filt}\tSVTYPE=DEL;END={e}\tGT:FT\t0/1:PASS\n")
}

/// A Delly 2.x deletion with its read-depth copy number (FORMAT RDCN).
fn deldepth(c: &str, s: i64, e: i64, rdcn: &str, gt: &str, precise: &str) -> String {
    format!(
        "{c}\t{s}\tDEL1\tN\t<DEL>\t.\tPASS\t{precise};SVTYPE=DEL;END={e}\tGT:FT:RDCN\t{gt}:PASS:{rdcn}\n"
    )
}

/// An ExpansionHunter record; alleles: the repeat count of each allele.
fn eh(locus: &str, alleles: &[u32]) -> String {
    let gt = vec!["1"; alleles.len()].join("/");
    let sizes: Vec<String> = alleles.iter().map(u32::to_string).collect();
    let ci: Vec<String> = alleles.iter().map(|x| format!("{x}-{x}")).collect();
    format!(
        "chrX\t1\t.\tC\t<STR>\t.\tPASS\tVARID={locus};REPID={locus}\tGT:REPCN:REPCI\t{gt}:{}:{}\n",
        sizes.join("/"),
        ci.join("/")
    )
}

fn smn(cn: u32, qual: &str) -> String {
    format!(
        "{}chr5\t70951000\t70953000\tSMN1\tPASS\t{}\t40\tPASS\t{cn},2\t{qual},40\tchr5:70076000-70078000\n",
        common::PARASCOPY_HEAD,
        cn + 2
    )
}

const PED: &str = "sample\tsex\tfather\tmother\tpartner\nA\tfemale\t.\t.\tB\nB\tmale\t.\t.\tA\n";

#[test]
fn the_carrier_list_holds_the_panels() {
    let f = Fixture::new();
    let acmg: BTreeSet<String> = f
        .list
        .iter()
        .filter(|(_, g)| g.lists.contains("ACMG"))
        .map(|(n, _)| n.clone())
        .collect();
    let want: BTreeSet<String> = words(ACMG).union(&words(ACMG_XL)).cloned().collect();
    assert_eq!(acmg, want, "all 113 ACMG tier 3 genes are in the list");
    assert_eq!(
        words(ACMG)
            .iter()
            .filter(|g| f.list[*g].inheritance == "AR")
            .count(),
        97
    );
    assert!(words(ACMG_XL).iter().all(|g| f.list[g].inheritance == "XL"));
    let acog: BTreeSet<String> = f
        .list
        .iter()
        .filter(|(_, g)| g.lists.contains("ACOG"))
        .map(|(n, _)| n.clone())
        .collect();
    assert_eq!(acog, words(ACOG), "the ACOG genes are marked");
    let primary: Vec<String> = (1..=22)
        .map(|i| format!("chr{i}"))
        .chain(["chrX".to_owned()])
        .collect();
    assert!(
        f.list
            .values()
            .all(|g| primary.contains(&g.chrom) && 0 < g.start && g.start <= g.end),
        "every row has a span on chr1 to chrX"
    );
    let par = og_pedigree::Par::read(Some(&f.par)).unwrap();
    for (n, g) in &f.list {
        let outside = g.chrom == "chrX" && !par.contains("chrX", g.start);
        assert_eq!(
            g.inheritance != "AR",
            outside,
            "{n}: a chrX gene outside the PARs is X-linked (XL or XLD), inside a PAR autosomal"
        );
    }
    assert!(
        f.list.len() > 3000,
        "more than the panel: the Orphanet genes"
    );
}

#[test]
fn a_shared_gene_deletions_over_exons_and_the_report() {
    let f = Fixture::new();
    let t = Dir::new("shared");
    let ped = t.put("pedigree.tsv", PED);
    let (cx, cy) = f.mid("CYP21A2", 0);
    let exons = t.put(
        "exons.bed",
        &format!(
            "{cx}\t{}\t{}\tCYP21A2\n{cx}\t{}\t{}\tCYP21A2\n",
            cy - 200,
            cy + 200,
            cy + 5000,
            cy + 5100
        ),
    );
    let (tx, ty) = f.mid("TNXB", 20000);
    let a_hits = t.put(
        "A.vcf",
        &format!(
            "{HEAD}{}{}",
            f.hit("NAGA", "0/1", 0),
            hit_at("APOE", "0/1", 0, "chr19", 44908684)
        ),
    );
    let b_hits = t.put(
        "B.vcf",
        &format!(
            "{HEAD}{}{}{}{}",
            f.hit("NAGA", "0/1", 7),
            f.hit("UGT1A1", "0/1", 0),
            f.hit("CYP21A2", "0/1", 0),
            f.hit("TNXB", "0/1", 20000)
        ),
    );
    let a_sv = t.put(
        "A_sv.vcf",
        &format!(
            "{HEAD}{}{}{}",
            deletion(&cx, cy - 1000, cy + 1000, "PASS"),
            // inside a TNXB intron: no exon in the list
            deletion(&tx, ty - 300, ty + 300, "PASS"),
            deletion(&cx, cy - 1000, cy + 1000, "LowQual")
        ),
    );
    let ca = format!("A={a_hits}");
    let cb = format!("B={b_hits}");
    let dl = format!("A={a_sv}");
    let base = [
        "--pedigree",
        &ped,
        "--genes",
        &f.genes,
        "--par-bed",
        &f.par,
        "--clinvar",
        &ca,
        "--clinvar",
        &cb,
        "--delly",
        &dl,
    ];
    let out = t.path("out");
    let mut args = base.to_vec();
    args.extend(["--exons", &exons, "--out-dir", &out]);
    let (rc, log) = og("screen", &args);
    assert_eq!(rc, 0, "{log}");
    let tab = rows(&format!("{out}/couple_A_B.tsv"));
    let res = by_gene(&format!("{out}/couple_A_B.tsv"));
    // 2.
    assert_eq!(cell(&res, "NAGA", "result"), "shared");
    assert_eq!(
        cell(&res, "NAGA", "offspring_risk"),
        "1 in 4 inherit both changes (conditional)"
    );
    assert_eq!(cell(&res, "UGT1A1", "result"), "one_partner");
    assert!(!res.contains_key("APOE") && !f.list.contains_key("APOE"));
    // 3.
    let fa = cell(&res, "CYP21A2", "findings_a");
    assert_eq!(cell(&res, "CYP21A2", "result"), "shared", "{fa}");
    assert!(
        fa.contains("deletion") && fa.contains("1 exon of the gene (Delly candidate)"),
        "{fa}"
    );
    assert_eq!(
        fa.matches("deletion").count(),
        1,
        "the filtered copy is not counted: {fa}"
    );
    assert_eq!(cell(&res, "TNXB", "result"), "one_partner");
    assert_eq!(cell(&res, "TNXB", "findings_a"), ".");
    let results: Vec<&str> = tab.iter().map(|r| r["result"].as_str()).collect();
    assert_eq!(
        &results[..2],
        ["shared", "shared"],
        "shared genes come first"
    );
    let table = read(&format!("{out}/couple_A_B.tsv"));
    assert_eq!(read(&format!("{out}/A_couple_carrier.tsv")), table);
    assert_eq!(read(&format!("{out}/B_couple_carrier.tsv")), table);
    let md = read(&format!("{out}/couple_A_B.md"));
    assert!(md.split("## X-linked").next().unwrap().contains("**NAGA**"));
    assert!(md.contains("genetic counsellor"));
    // 7.
    assert!(md.contains("Deletions of B: no Delly calls"), "{md}");
    assert!(md.contains("SMN1 copy number of A: no Parascopy"), "{md}");
    assert!(
        md.contains("FMR1 and FXN repeats of B: no ExpansionHunter"),
        "{md}"
    );
    assert!(log.contains("A and B: 2 shared genes"), "{log}");
    // 9.
    let out2 = t.path("out2");
    let mut args = base.to_vec();
    args.extend(["--exons", &exons, "--out-dir", &out2]);
    og("screen", &args);
    for n in ["couple_A_B.tsv", "couple_A_B.md"] {
        assert_eq!(
            read(&format!("{out}/{n}")),
            read(&format!("{out2}/{n}")),
            "{n}"
        );
    }
    // 3. without the exon list
    let noexons = t.path("noexons");
    let mut args = base.to_vec();
    args.extend(["--out-dir", &noexons]);
    og("screen", &args);
    let r3 = by_gene(&format!("{noexons}/couple_A_B.tsv"));
    assert_eq!(cell(&r3, "CYP21A2", "result"), "one_partner");
    assert!(read(&format!("{noexons}/couple_A_B.md")).contains("without the GENCODE exon list"));
}

#[test]
fn homozygous_and_two_hets() {
    let f = Fixture::new();
    let t = Dir::new("hom");
    let ped = t.put("pedigree.tsv", PED);
    let a = t.put("A_hom.vcf", &format!("{HEAD}{}", f.hit("NAGA", "1/1", 0)));
    let b = t.put(
        "B_two.vcf",
        &format!(
            "{HEAD}{}{}",
            f.hit("NAGA", "0/1", 7),
            f.hit("NAGA", "0/1", 9)
        ),
    );
    let out = t.path("hom");
    let (ca, cb) = (format!("A={a}"), format!("B={b}"));
    og(
        "screen",
        &[
            "--pedigree",
            &ped,
            "--genes",
            &f.genes,
            "--clinvar",
            &ca,
            "--clinvar",
            &cb,
            "--out-dir",
            &out,
        ],
    );
    let r4 = &rows(&format!("{out}/couple_A_B.tsv"))[0];
    assert_eq!(r4["offspring_risk"], "condition-specific review");
    assert!(
        r4["explanation"].contains("Multiple findings in one partner may require phasing"),
        "{r4:?}"
    );
}

#[test]
fn x_linked_genes_and_repeats() {
    let f = Fixture::new();
    let t = Dir::new("xl");
    let ped = t.put("pedigree.tsv", PED);
    let a_eh = t.put(
        "A_eh.vcf",
        &format!(
            "{}{}{}",
            HEAD.replace("\tS\n", "\tA\n"),
            eh("FMR1", &[30, 85]),
            eh("FXN", &[9, 120])
        ),
    );
    let b_eh = t.put(
        "B_eh.vcf",
        &format!("{HEAD}{}{}", eh("FMR1", &[29]), eh("FXN", &[12, 700])),
    );
    let b_dmd = t.put("B_dmd.vcf", &format!("{HEAD}{}", f.hit("DMD", "1", 0)));
    let a_none = t.put("A_none.vcf", HEAD);
    let out = t.path("xl");
    let args: Vec<String> = [
        "--pedigree",
        &ped,
        "--genes",
        &f.genes,
        "--par-bed",
        &f.par,
        "--clinvar",
        &format!("A={a_none}"),
        "--clinvar",
        &format!("B={b_dmd}"),
        "--eh",
        &format!("A={a_eh}"),
        "--eh",
        &format!("B={b_eh}"),
        "--out-dir",
        &out,
    ]
    .iter()
    .map(|s| (*s).to_owned())
    .collect();
    let args: Vec<&str> = args.iter().map(String::as_str).collect();
    og("screen", &args);
    let r5 = by_gene(&format!("{out}/couple_A_B.tsv"));
    assert_eq!(cell(&r5, "FMR1", "result"), "x_linked");
    assert_eq!(
        cell(&r5, "FMR1", "offspring_risk"),
        "A: expanded allele transmission, conditional"
    );
    assert!(cell(&r5, "FMR1", "findings_a").contains("premutation range"));
    assert!(cell(&r5, "FMR1", "explanation").contains("can expand"));
    assert_eq!(
        cell(&r5, "FMR1", "findings_b"),
        ".",
        "the male's FMR1 allele of 29 is no finding"
    );
    assert_eq!(
        cell(&r5, "DMD", "offspring_risk"),
        "B: every daughter inherits"
    );
    assert!(cell(&r5, "DMD", "findings_b").contains("hemizygous"));
    assert_eq!(cell(&r5, "FXN", "result"), "shared", "FXN expanded in both");
}

#[test]
fn an_intermediate_fmr1_allele_is_shown_but_not_counted() {
    let f = Fixture::new();
    let t = Dir::new("fmr1-mid");
    // A (female): 30 and 50 CGG, the 50 with its interval 47-53: the
    // intermediate range. B (male): 30 CGG, normal.
    let a_eh = t.put(
        "A_eh.vcf",
        &format!(
            "{}{}",
            HEAD.replace("\tS\n", "\tA\n") + &eh("FXN", &[9, 12]),
            eh("FMR1", &[30, 50]).replace("50-50", "47-53")
        ),
    );
    let b_eh = t.put("B_eh.vcf", &format!("{HEAD}{}", eh("FMR1", &[30])));
    let (ea, eb) = (format!("A={a_eh}"), format!("B={b_eh}"));
    let (rc, log, rows, md) = empty_screen(&f, &t, "mid", &["--eh", &ea, "--eh", &eb]);
    assert_eq!(rc, 0, "{log}");
    assert!(
        !rows.contains_key("FMR1"),
        "an intermediate allele is no finding and enters no risk model: {rows:?}"
    );
    assert!(
        md.contains(
            "- A: FMR1 30 CGG (30–30, normal range) / 50 CGG (47–53, intermediate range) \
             (ExpansionHunter estimate, FILTER PASS). An allele of 45–54 CGG is in the intermediate"
        ),
        "the report shows A's intermediate allele: {md}"
    );
    assert!(
        md.contains("Passed on by a mother it can, rarely, grow into the premutation range"),
        "{md}"
    );
    assert!(
        md.lines().any(|l| l.starts_with("| A |")
            && l.ends_with(
                "| 0 expanded (0 FMR1 at 55 CGG or more, 0 FXN at 66 GAA or more); FMR1 in the intermediate range (45–54 CGG), not counted |"
            )),
        "the table gives the cutoff and the intermediate allele: {md}"
    );
    assert!(
        !md.contains("- B: FMR1"),
        "B's 30 CGG is normal and gets no line: {md}"
    );
}

#[test]
fn fmr1_mixed_expanded_and_intermediate_classifies_both() {
    let f = Fixture::new();
    let t = Dir::new("fmr1-mixed");
    let a_eh = t.put(
        "A_eh.vcf",
        &format!(
            "{}{}",
            HEAD.replace("\tS\n", "\tA\n") + &eh("FXN", &[9, 12]),
            eh("FMR1", &[50, 85])
        ),
    );
    let b_eh = t.put("B_eh.vcf", &format!("{HEAD}{}", eh("FMR1", &[30])));
    let (ea, eb) = (format!("A={a_eh}"), format!("B={b_eh}"));
    let (rc, log, rows, md) = empty_screen(&f, &t, "mixed", &["--eh", &ea, "--eh", &eb]);
    assert_eq!(rc, 0, "{log}");
    assert!(
        rows.contains_key("FMR1"),
        "85 CGG is still a finding: {rows:?}"
    );
    assert!(
        md.contains(
            "- A: FMR1 50 CGG (50–50, intermediate range) (ExpansionHunter estimate, FILTER PASS). An allele of 45–54 CGG is in the intermediate"
        ),
        "mixed record must classify the 50-CGG allele: {md}"
    );
    assert!(
        !md.contains("85 CGG (85–85, normal or intermediate range)"),
        "expanded allele must not be mislabelled in intermediate list: {md}"
    );
    assert!(
        md.lines().any(|l| l.starts_with("| A |")
            && l.ends_with(
                "| 1 expanded (1 FMR1 at 55 CGG or more, 0 FXN at 66 GAA or more); FMR1 in the intermediate range (45–54 CGG), not counted |"
            )),
        "table must name the intermediate allele alongside the expanded FMR1 count: {md}"
    );
}

#[test]
fn fmr1_intermediate_interval_conflict_is_unresolved() {
    let f = Fixture::new();
    let t = Dir::new("fmr1-conflict");
    let a_eh = t.put(
        "A_eh.vcf",
        &format!(
            "{}{}",
            HEAD.replace("\tS\n", "\tA\n") + &eh("FXN", &[9, 12]),
            eh("FMR1", &[40]).replace("40-40", "48-52")
        ),
    );
    let b_eh = t.put("B_eh.vcf", &format!("{HEAD}{}", eh("FMR1", &[30])));
    let (ea, eb) = (format!("A={a_eh}"), format!("B={b_eh}"));
    let (rc, log, rows, md) = empty_screen(&f, &t, "conflict", &["--eh", &ea, "--eh", &eb]);
    assert_eq!(rc, 0, "{log}");
    assert!(!rows.contains_key("FMR1"), "{rows:?}");
    assert!(
        !md.contains("40 CGG (48–52, intermediate range)"),
        "estimate outside interval must not be labelled intermediate range: {md}"
    );
    assert!(
        md.contains(
            "40 CGG (normal range, reported interval 48–52 conflicts with the estimate; unresolved)"
        ),
        "must preserve conflicting values and mark unresolved: {md}"
    );
    assert!(
        md.contains(
            "FMR1 repeats possibly in the intermediate range (45–54 CGG), not counted as findings:"
        ),
        "heading must stay uncertain: {md}"
    );
    assert!(
        md.lines().any(|l| l.starts_with("| A |")
            && l.ends_with(
                "| 0 expanded (0 FMR1 at 55 CGG or more, 0 FXN at 66 GAA or more); FMR1 possibly in the intermediate range (45–54 CGG), not counted |"
            )),
        "table must stay uncertain: {md}"
    );
}

#[test]
fn fmr1_straddling_intermediate_stays_uncertain() {
    let f = Fixture::new();
    let t = Dir::new("fmr1-straddle");
    let a_eh = t.put(
        "A_eh.vcf",
        &format!(
            "{}{}",
            HEAD.replace("\tS\n", "\tA\n") + &eh("FXN", &[9, 12]),
            eh("FMR1", &[30, 44]).replace("44-44", "42-50")
        ),
    );
    let b_eh = t.put("B_eh.vcf", &format!("{HEAD}{}", eh("FMR1", &[30])));
    let (ea, eb) = (format!("A={a_eh}"), format!("B={b_eh}"));
    let (rc, log, rows, md) = empty_screen(&f, &t, "straddle", &["--eh", &ea, "--eh", &eb]);
    assert_eq!(rc, 0, "{log}");
    assert!(!rows.contains_key("FMR1"), "{rows:?}");
    assert!(
        md.contains("44 CGG (42–50, normal or intermediate range)"),
        "{md}"
    );
    assert!(
        md.contains(
            "FMR1 repeats possibly in the intermediate range (45–54 CGG), not counted as findings:"
        ),
        "heading must preserve uncertainty: {md}"
    );
    assert!(
        !md.contains(
            "FMR1 repeats in the intermediate range (45–54 CGG), not counted as findings:"
        ),
        "heading must not state confirmed intermediate: {md}"
    );
    assert!(
        md.lines().any(|l| l.starts_with("| A |")
            && l.ends_with(
                "| 0 expanded (0 FMR1 at 55 CGG or more, 0 FXN at 66 GAA or more); FMR1 possibly in the intermediate range (45–54 CGG), not counted |"
            )),
        "table must preserve uncertainty: {md}"
    );
}

#[test]
fn fmr1_intermediate_with_fxn_expanded_separates_locus_counts() {
    let f = Fixture::new();
    let t = Dir::new("fmr1-mid-fxn-exp");
    let a_eh = t.put(
        "A_eh.vcf",
        &format!(
            "{}{}{}",
            HEAD.replace("\tS\n", "\tA\n"),
            eh("FMR1", &[30, 50]).replace("50-50", "47-53"),
            eh("FXN", &[9, 120])
        ),
    );
    let b_eh = t.put("B_eh.vcf", &format!("{HEAD}{}", eh("FMR1", &[30])));
    let (ea, eb) = (format!("A={a_eh}"), format!("B={b_eh}"));
    let (rc, log, rows, md) = empty_screen(&f, &t, "fxn", &["--eh", &ea, "--eh", &eb]);
    assert_eq!(rc, 0, "{log}");
    assert!(rows.contains_key("FXN"), "{rows:?}");
    assert!(!rows.contains_key("FMR1"), "{rows:?}");
    assert!(
        !md.contains("1 expanded (FMR1 55 CGG or more)"),
        "must not attach FMR1 cutoff to FXN expanded count: {md}"
    );
    assert!(
        md.lines().any(|l| l.starts_with("| A |")
            && l.ends_with(
                "| 1 expanded (0 FMR1 at 55 CGG or more, 1 FXN at 66 GAA or more); FMR1 in the intermediate range (45–54 CGG), not counted |"
            )),
        "table must report locus counts separately: {md}"
    );
}

/// The X-linked section of a report: its heading to the next heading.
fn x_linked_section(md: &str) -> &str {
    md.split("## X-linked findings\n\n")
        .nth(1)
        .and_then(|x| x.split("\n## ").next())
        .unwrap_or_default()
}

#[test]
fn an_empty_x_linked_list_is_no_negative_for_checks_not_run() {
    let f = Fixture::new();
    let t = Dir::new("xl-none");
    // No ExpansionHunter and no Delly for either partner.
    let (rc, log, _, md) = empty_screen(&f, &t, "bare", &[]);
    assert_eq!(rc, 0, "{log}");
    let x = x_linked_section(&md);
    assert!(!md.contains("No change in an X-linked gene"), "{md}");
    assert_eq!(
        x.trim_end(),
        "No qualifying X-linked finding in the inputs screened. Not assessed: FMR1 repeats of A (no \
         ExpansionHunter, step 09); deletions of A (no Delly calls, step 19); FMR1 repeats of B (no \
         ExpansionHunter, step 09); deletions of B (no Delly calls, step 19) (see What was assessed).",
        "{md}"
    );
    // ExpansionHunter and Delly with exons for both: nothing left to name.
    let eh_none = t.put("eh.vcf", &format!("{HEAD}{}", eh("FMR1", &[30, 29])));
    let dl_none = t.put("dl.vcf", HEAD);
    let exons = t.put("exons.bed", "chrX\t31000000\t31000100\tDMD\n");
    let (ea, eb) = (format!("A={eh_none}"), format!("B={eh_none}"));
    let (da, db) = (format!("A={dl_none}"), format!("B={dl_none}"));
    let (rc, log, _, md) = empty_screen(
        &f,
        &t,
        "full",
        &[
            "--eh", &ea, "--eh", &eb, "--delly", &da, "--delly", &db, "--exons", &exons,
        ],
    );
    assert_eq!(rc, 0, "{log}");
    assert_eq!(
        x_linked_section(&md).trim_end(),
        "No qualifying X-linked finding in the inputs screened.",
        "{md}"
    );
}

/// A step 33 table: the sex somalier infers and its chrX and chrY depth
/// ratios (one copy reads 0.5), over enough chrX and chrY sites (MIN_Y_SITES)
/// for the ratios to name a karyotype.
fn sample_qc(inferred: &str, x_ratio: &str, y_ratio: &str) -> String {
    format!(
        "key\tvalue\nsample\tS\ninferred_sex\t{inferred}\nx_sites\t40\nx_depth_ratio\t{x_ratio}\n\
         y_sites\t20\ny_depth_ratio\t{y_ratio}\n"
    )
}

#[test]
fn x_linked_lines_wait_for_the_genetic_sex_to_match_the_label() {
    let f = Fixture::new();
    let t = Dir::new("measured-sex");
    let ped = t.put("pedigree.tsv", PED);
    let a_dmd = t.put("A_dmd.vcf", &format!("{HEAD}{}", f.hit("DMD", "0/1", 0)));
    let b_dmd = t.put("B_dmd.vcf", &format!("{HEAD}{}", f.hit("DMD", "1", 0)));
    let screen = |name: &str, a_qc: Option<&str>| {
        let out = t.path(name);
        let mut args: Vec<String> = [
            "--pedigree",
            &ped,
            "--genes",
            &f.genes,
            "--par-bed",
            &f.par,
            "--clinvar",
            &format!("A={a_dmd}"),
            "--clinvar",
            &format!("B={b_dmd}"),
            "--sample-qc",
            &format!(
                "B={}",
                t.put(
                    &format!("{name}_B_qc.tsv"),
                    &sample_qc("male", "0.50", "0.48")
                )
            ),
        ]
        .iter()
        .map(|s| (*s).to_owned())
        .collect();
        if let Some(qc) = a_qc {
            args.push("--sample-qc".to_owned());
            args.push(format!("A={}", t.put(&format!("{name}_A_qc.tsv"), qc)));
        }
        args.extend(["--out-dir".to_owned(), out.clone()]);
        let args: Vec<&str> = args.iter().map(String::as_str).collect();
        let (rc, log) = og("screen", &args);
        assert_eq!(rc, 0, "{log}");
        (
            log,
            by_gene(&format!("{out}/couple_A_B.tsv")),
            read(&format!("{out}/couple_A_B.md")),
        )
    };

    // The reads agree with the pedigree: the X-linked lines as before.
    let (log, r, md) = screen("agree", Some(&sample_qc("female", "1.00", "0.00")));
    assert_eq!(
        cell(&r, "DMD", "offspring_risk"),
        "A: each child 1 in 2 to inherit; B: every daughter inherits; daughters 1 in 2, can be affected"
    );
    assert!(!log.contains("WARNING"), "{log}");
    assert!(!md.contains("Genetic sex of"), "{md}");

    // A is labelled female, but her DNA reads male: no X-linked line rests
    // on the label, and the screen says why.
    let (log, r, md) = screen("swap", Some(&sample_qc("male", "0.50", "0.48")));
    let risk = cell(&r, "DMD", "offspring_risk");
    assert_eq!(
        risk,
        "A: transmission unresolved; B: every daughter inherits"
    );
    assert!(!risk.contains("daughters 1 in 2"), "{risk}");
    assert!(
        cell(&r, "DMD", "explanation")
            .contains("the pedigree says female, but step 33 (somalier) reads male"),
        "{:?}",
        r["DMD"]
    );
    assert!(
        log.contains("WARNING: X-linked transmission from A unresolved: the pedigree says female"),
        "{log}"
    );
    assert!(
        md.contains("- X-linked transmission from A: unresolved"),
        "{md}"
    );
    assert_eq!(cell(&r, "DMD", "result"), "x_linked");

    // A 47,XXY partner labelled male: the reads say male, but an XY model
    // of transmission does not hold.
    let ped_m = t.put(
        "pedigree_m.tsv",
        "sample\tsex\tfather\tmother\tpartner\nA\tmale\t.\t.\tB\nB\tfemale\t.\t.\tA\n",
    );
    let out = t.path("xxy");
    let qc_a = t.put("xxy_A_qc.tsv", &sample_qc("male", "1.00", "0.50"));
    let qc_b = t.put("xxy_B_qc.tsv", &sample_qc("female", "1.00", "0.00"));
    let (ca, cb, sa, sb) = (
        format!("A={a_dmd}"),
        format!("B={a_dmd}"),
        format!("A={qc_a}"),
        format!("B={qc_b}"),
    );
    let (rc, log) = og(
        "screen",
        &[
            "--pedigree",
            &ped_m,
            "--genes",
            &f.genes,
            "--par-bed",
            &f.par,
            "--clinvar",
            &ca,
            "--clinvar",
            &cb,
            "--sample-qc",
            &sa,
            "--sample-qc",
            &sb,
            "--out-dir",
            &out,
        ],
    );
    assert_eq!(rc, 0, "{log}");
    let r = by_gene(&format!("{out}/couple_A_B.tsv"));
    assert_eq!(
        cell(&r, "DMD", "offspring_risk"),
        "A: transmission unresolved; B: each child 1 in 2 to inherit"
    );
    assert!(log.contains("reads 47,XXY from A's DNA"), "{log}");
    // The row's explanation gives the same status and names the karyotype.
    let why = cell(&r, "DMD", "explanation");
    assert!(why.contains("A: transmission unresolved"), "{why}");
    assert!(why.contains("reads 47,XXY from A's DNA"), "{why}");

    // A hemizygous call of a partner whose sex is unresolved is not modelled
    // at all, and the row says why.
    let out = t.path("swap-hemi");
    let sa = format!(
        "A={}",
        t.put("swap_hemi_A_qc.tsv", &sample_qc("female", "1.00", "0.00"))
    );
    let (ca, cb) = (format!("A={b_dmd}"), format!("B={a_dmd}"));
    let (rc, log) = og(
        "screen",
        &[
            "--pedigree",
            &ped_m,
            "--genes",
            &f.genes,
            "--par-bed",
            &f.par,
            "--clinvar",
            &ca,
            "--clinvar",
            &cb,
            "--sample-qc",
            &sa,
            "--out-dir",
            &out,
        ],
    );
    assert_eq!(rc, 0, "{log}");
    let r = by_gene(&format!("{out}/couple_A_B.tsv"));
    assert_eq!(
        cell(&r, "DMD", "offspring_risk"),
        "condition-specific review"
    );
    assert!(
        cell(&r, "DMD", "explanation").contains(
            "X-linked transmission from A is unresolved: the pedigree says male, but step 33 (somalier) reads female"
        ),
        "{:?}",
        r["DMD"]
    );

    // No table for A: the lines as before, and the report says the sex was
    // not checked.
    let (_, r, md) = screen("unchecked", None);
    assert_eq!(
        cell(&r, "DMD", "offspring_risk"),
        "A: each child 1 in 2 to inherit; B: every daughter inherits; daughters 1 in 2, can be affected"
    );
    assert!(md.contains("- Genetic sex of A: not checked"), "{md}");
    assert!(!md.contains("Genetic sex of B"), "{md}");
}

/// An ExpansionHunter record with its own FILTER and REPCN:REPCI.
fn eh_call(locus: &str, filter: &str, cn: &str, ci: &str) -> String {
    let gt = vec!["1"; cn.split('/').count()].join("/");
    format!(
        "chrX\t1\t.\tC\t<STR>\t.\t{filter}\tVARID={locus};REPID={locus}\tGT:REPCN:REPCI\t{gt}:{cn}:{ci}\n"
    )
}

/// [`eh_call`] at FXN.
fn fxn_call(filter: &str, cn: &str, ci: &str) -> String {
    eh_call("FXN", filter, cn, ci)
}

/// An ExpansionHunter record with its sizing evidence too: SO and the
/// spanning, flanking and in-repeat read counts (ADSP, ADFL, ADIR).
#[allow(clippy::too_many_arguments)]
fn eh_sized(
    locus: &str,
    filter: &str,
    cn: &str,
    ci: &str,
    so: &str,
    adsp: &str,
    adfl: &str,
    adir: &str,
) -> String {
    let gt = vec!["1"; cn.split('/').count()].join("/");
    format!(
        "chrX\t1\t.\tC\t<STR>\t.\t{filter}\tVARID={locus};REPID={locus}\tGT:REPCN:REPCI:SO:ADSP:ADFL:ADIR\t\
         {gt}:{cn}:{ci}:{so}:{adsp}:{adfl}:{adir}\n"
    )
}

/// FXN reads FILTER and REPCI as FMR1 does: a failed call or an interval
/// that crosses 66 is unresolved, not expanded, and a partner with no FXN
/// record reads "FXN not assessed", not "0 expanded" alone.
/// Step 39 with ExpansionHunter VCFs for A and B (`None`: no `--eh`).
fn fxn_screen(
    f: &Fixture,
    t: &Dir,
    name: &str,
    a_record: &str,
    b_record: Option<&str>,
) -> (HashMap<String, HashMap<String, String>>, String, String) {
    let ped = t.put("pedigree.tsv", PED);
    let none = t.put("none.vcf", HEAD);
    let a_eh = t.put(
        &format!("A_{name}.vcf"),
        &format!("{}{a_record}", HEAD.replace("\tS\n", "\tA\n")),
    );
    let out = t.path(name);
    let mut args: Vec<String> = [
        "--pedigree",
        &ped,
        "--genes",
        &f.genes,
        "--par-bed",
        &f.par,
        "--clinvar",
        &format!("A={none}"),
        "--clinvar",
        &format!("B={none}"),
        "--eh",
        &format!("A={a_eh}"),
    ]
    .iter()
    .map(|s| (*s).to_owned())
    .collect();
    if let Some(b) = b_record {
        let b_eh = t.put(&format!("B_{name}.vcf"), &format!("{HEAD}{b}"));
        args.extend(["--eh".to_owned(), format!("B={b_eh}")]);
    }
    args.extend(["--out-dir".to_owned(), out.clone()]);
    let args: Vec<&str> = args.iter().map(String::as_str).collect();
    let (rc, log) = og("screen", &args);
    assert_eq!(rc, 0, "{log}");
    let table = read(&format!("{out}/couple_A_B.tsv"));
    for s in ["A", "B"] {
        assert_eq!(
            read(&format!("{out}/{s}_couple_carrier.tsv")),
            table,
            "{name} {s}"
        );
    }
    (
        by_gene(&format!("{out}/couple_A_B.tsv")),
        read(&format!("{out}/couple_A_B.md")),
        log,
    )
}

/// The step's detail lines (all but each pair's header, which names both
/// partners) never name a sample: the IDs of this pedigree, A and B, are
/// the sentinels.
fn no_ids_in_detail(log: &str) {
    for l in log.lines().filter(|l| l.starts_with("  ")) {
        assert!(
            !l.split(|c: char| !c.is_alphanumeric() && c != '-')
                .any(|w| w == "A" || w == "B"),
            "a sample ID in the step output: {l:?}\n{log}"
        );
    }
}

/// FXN calls that are only unresolved (no allele the call supports as
/// expanded) are listed for review, never counted as a change: two of them
/// are not a shared gene, and one beside a supported expansion is not either.
#[test]
fn unresolved_only_fxn_calls_are_not_counted_as_carrying_a_change() {
    let f = Fixture::new();
    let t = Dir::new("fxn-unresolved-only");
    let crossing = fxn_call("PASS", "12/60", "12-12/50-78");
    let failed = fxn_call("LowDepth", "12/60", "12-12/58-62");
    let (rows, md, log) = fxn_screen(&f, &t, "both", &crossing, Some(&failed));
    assert_eq!(cell(&rows, "FXN", "result"), "unresolved", "{rows:?}");
    assert_eq!(
        cell(&rows, "FXN", "offspring_risk"),
        "condition-specific review"
    );
    assert_eq!(cell(&rows, "FXN", "genotype_model"), ".");
    assert!(
        cell(&rows, "FXN", "explanation").contains(
            "The FXN call of A and B is unresolved: no allele has the evidence to count as changed, so it is neither counted as a change nor ruled out"
        ),
        "{rows:?}"
    );
    assert!(
        md.contains("## Shared findings in non-X-linked genes\n\nNo listed non-X-linked gene has findings in both partners."),
        "{md}"
    );
    assert!(
        md.contains("## Unresolved findings, not counted as a change\n\n- **FXN**"),
        "{md}"
    );
    assert!(
        log.contains("A and B: 0 shared genes, 0 X-linked, 0 with one partner only, 1 unresolved"),
        "{log}"
    );
    // A supported expansion in A beside B's unresolved call: not shared.
    let expanded = fxn_call("PASS", "9/120", "9-9/115-125");
    let (rows, _, log) = fxn_screen(&f, &t, "one-supported", &expanded, Some(&failed));
    assert_eq!(cell(&rows, "FXN", "result"), "unresolved", "{rows:?}");
    assert!(cell(&rows, "FXN", "explanation").contains("The FXN call of B is unresolved"));
    assert!(log.contains("0 shared genes"), "{log}");
    // Both supported: still a shared gene.
    let (rows, _, _) = fxn_screen(&f, &t, "both-supported", &expanded, Some(&expanded));
    assert_eq!(cell(&rows, "FXN", "result"), "shared", "{rows:?}");
}

/// Two FXN estimates both sized from the same in-repeat reads (SO
/// INREPEAT/INREPEAT, no spanning or flanking read) are not two expanded
/// copies: the reads do not say how the repeat splits between them. Such a
/// call is unresolved, so two of them, or one beside an expansion sized on
/// its own, are no shared gene. Sized apart (a short copy from spanning
/// reads beside a long one from in-repeat reads), the call still counts.
#[test]
fn pooled_in_repeat_fxn_estimates_are_unresolved() {
    let f = Fixture::new();
    let t = Dir::new("fxn-pooled");
    let pooled = eh_sized(
        "FXN",
        "PASS",
        "80/90",
        "70-200/75-210",
        "INREPEAT/INREPEAT",
        "0/0",
        "0/0",
        "25/25",
    );
    let apart = eh_sized(
        "FXN",
        "PASS",
        "9/120",
        "9-9/115-125",
        "SPANNING/INREPEAT",
        "12/0",
        "3/0",
        "0/30",
    );
    let (rows, md, log) = fxn_screen(&f, &t, "pooled-both", &pooled, Some(&pooled));
    assert_eq!(cell(&rows, "FXN", "result"), "unresolved", "{rows:?}");
    assert!(
        cell(&rows, "FXN", "findings_a").contains(
            "both copies sized from the same in-repeat reads, so neither count is its copy's own"
        ),
        "{rows:?}"
    );
    assert!(
        log.contains(
            "A and B: 0 shared genes, 0 X-linked, 0 with one partner only, 1 unresolved ("
        ),
        "{log}"
    );
    assert!(md.contains("0 expanded, 1 unresolved"), "{md}");
    assert!(
        md.contains("## Unresolved findings, not counted as a change\n\n- **FXN**"),
        "{md}"
    );
    no_ids_in_detail(&log);
    // Beside an expansion sized on its own: still not a shared gene.
    let (rows, _, log) = fxn_screen(&f, &t, "pooled-apart", &pooled, Some(&apart));
    assert_eq!(cell(&rows, "FXN", "result"), "unresolved", "{rows:?}");
    assert!(log.contains("A and B: 0 shared genes, "), "{log}");
    // Both sized apart: a shared gene.
    let (rows, _, log) = fxn_screen(&f, &t, "apart-both", &apart, Some(&apart));
    assert_eq!(cell(&rows, "FXN", "result"), "shared", "{rows:?}");
    assert!(log.contains("A and B: 1 shared gene, "), "{log}");
    // Read counts alone (no SO) that show only in-repeat reads for both
    // copies are pooled too.
    let counts_only = eh_sized(
        "FXN",
        "PASS",
        "80/90",
        "70-200/75-210",
        ".",
        "0/0",
        "0/0",
        "25/25",
    );
    let (rows, _, _) = fxn_screen(&f, &t, "counts-only", &counts_only, Some(&apart));
    assert_eq!(cell(&rows, "FXN", "result"), "unresolved", "{rows:?}");
}

/// A supported FXN expansion in A beside a B with no FXN estimate (or no
/// ExpansionHunter at all) is a one-partner row that says B was not fully
/// assessed, in the table every partner's own report reads.
#[test]
fn a_one_partner_fxn_row_says_the_other_partner_was_not_called() {
    let f = Fixture::new();
    let t = Dir::new("fxn-partner-gap");
    let expanded = fxn_call("PASS", "9/120", "9-9/115-125");
    let fmr1_only = eh("FMR1", &[29]);
    for (name, b, gap) in [
        (
            "uncalled",
            Some(fmr1_only.as_str()),
            "no FXN record in the ExpansionHunter VCF (step 09)",
        ),
        ("no-eh", None, "no ExpansionHunter (step 09)"),
    ] {
        let (rows, _, log) = fxn_screen(&f, &t, name, &expanded, b);
        assert_eq!(
            cell(&rows, "FXN", "result"),
            "one_partner",
            "{name}: {rows:?}"
        );
        // The step's own output (and the Nextflow COUPLE log) counts it apart
        // from one partner only and names the gap by gene and partner.
        assert!(
            log.contains(
                "A and B: 0 shared genes, 0 X-linked, 0 with one partner only, 1 with one partner and the \
                 other not fully assessed ("
            ),
            "{name}: {log}"
        );
        assert!(
            log.contains(&format!(
                "  the other partner not fully assessed: FXN ({}): the second partner not fully assessed: \
                 {gap}",
                cell(&rows, "FXN", "condition")
            )),
            "{name}: {log}"
        );
        no_ids_in_detail(&log);
        assert!(
            cell(&rows, "FXN", "offspring_risk")
                .ends_with("; the other partner not fully assessed"),
            "{name}: {rows:?}"
        );
        assert!(
            cell(&rows, "FXN", "explanation").contains(&format!(
                "FXN was not fully assessed for B: {gap}. This is not evidence that B carries no FXN change"
            )),
            "{name}: {rows:?}"
        );
    }
    // B's FXN read short on both copies: a plain one-partner row.
    let short = fxn_call("PASS", "12/20", "12-12/19-21");
    let (rows, _, log) = fxn_screen(&f, &t, "called", &expanded, Some(&short));
    assert!(
        !cell(&rows, "FXN", "offspring_risk").contains("not fully assessed"),
        "{rows:?}"
    );
    assert!(
        log.contains("A and B: 0 shared genes, 0 X-linked, 1 with one partner only (")
            && !log.contains("not fully assessed"),
        "{log}"
    );
}

/// An unresolved FXN call in A beside a B with no FXN estimate: the row
/// stays unresolved, and it says B was not fully assessed, as a one-partner
/// row does; the step's output names FXN and the gap. Beside a B whose FXN
/// was read (the control), the row carries no gap.
#[test]
fn an_unresolved_fxn_row_says_the_other_partner_was_not_called() {
    let f = Fixture::new();
    let t = Dir::new("fxn-unresolved-gap");
    let failed = fxn_call("LowDepth", "12/60", "12-12/58-62");
    let fmr1_only = eh("FMR1", &[29]);
    let (rows, _, log) = fxn_screen(&f, &t, "uncalled", &failed, Some(&fmr1_only));
    assert_eq!(cell(&rows, "FXN", "result"), "unresolved", "{rows:?}");
    assert_eq!(
        cell(&rows, "FXN", "offspring_risk"),
        "condition-specific review; the other partner not fully assessed"
    );
    assert!(
        cell(&rows, "FXN", "explanation").contains(
            "FXN was not fully assessed for B: no FXN record in the ExpansionHunter VCF (step 09). This is not \
             evidence that B carries no FXN change"
        ),
        "{rows:?}"
    );
    let condition = cell(&rows, "FXN", "condition");
    for want in [
        "A and B: 0 shared genes, 0 X-linked, 0 with one partner only, 1 unresolved (".to_owned(),
        format!("  unresolved, not counted as a change: FXN ({condition})"),
        format!(
            "  the other partner not fully assessed: FXN ({condition}): the second partner not fully \
             assessed: no FXN record in the ExpansionHunter VCF (step 09)"
        ),
    ] {
        assert!(log.contains(&want), "{want:?} not in {log}");
    }
    no_ids_in_detail(&log);
    let short = fxn_call("PASS", "12/20", "12-12/19-21");
    let (rows, _, log) = fxn_screen(&f, &t, "called", &failed, Some(&short));
    assert_eq!(cell(&rows, "FXN", "result"), "unresolved", "{rows:?}");
    assert_eq!(
        cell(&rows, "FXN", "offspring_risk"),
        "condition-specific review"
    );
    assert!(!cell(&rows, "FXN", "explanation").contains("not fully assessed"));
    assert!(
        log.contains(&format!(
            "  unresolved, not counted as a change: FXN ({condition})"
        )) && !log.contains("not fully assessed"),
        "{log}"
    );
}

#[test]
fn fxn_reads_filter_and_interval_and_says_when_it_was_not_called() {
    let f = Fixture::new();
    let t = Dir::new("fxn");
    let ped = t.put("pedigree.tsv", PED);
    let a_none = t.put("A_none.vcf", HEAD);
    let b_none = t.put("B_none.vcf", HEAD);
    let a_eh = t.put(
        "A_eh.vcf",
        &format!(
            "{}{}",
            HEAD.replace("\tS\n", "\tA\n"),
            fxn_call("PASS", "9/120", "9-9/115-125")
        ),
    );
    let screen = |name: &str, b_record: &str| {
        let b_eh = t.put(
            &format!("B_{name}.vcf"),
            &format!("{HEAD}{}{b_record}", eh("FMR1", &[29])),
        );
        let out = t.path(name);
        let args: Vec<String> = [
            "--pedigree",
            &ped,
            "--genes",
            &f.genes,
            "--par-bed",
            &f.par,
            "--clinvar",
            &format!("A={a_none}"),
            "--clinvar",
            &format!("B={b_none}"),
            "--eh",
            &format!("A={a_eh}"),
            "--eh",
            &format!("B={b_eh}"),
            "--out-dir",
            &out,
        ]
        .iter()
        .map(|s| (*s).to_owned())
        .collect();
        let args: Vec<&str> = args.iter().map(String::as_str).collect();
        let (rc, log) = og("screen", &args);
        assert_eq!(rc, 0, "{log}");
        (
            by_gene(&format!("{out}/couple_A_B.tsv")),
            read(&format!("{out}/couple_A_B.md")),
        )
    };
    // The partner copy (B_couple_carrier.tsv) is the table og-summary reads.
    let partner_copy = |name: &str| by_gene(&t.path(&format!("{name}/B_couple_carrier.tsv")));
    // A failed call (LowDepth) is unresolved, not a second expanded allele.
    let (rows, report) = screen("lowdepth", &fxn_call("LowDepth", "12/80", "12-12/78-82"));
    assert!(cell(&rows, "FXN", "findings_b").contains("FILTER LowDepth"));
    assert_eq!(
        cell(&rows, "FXN", "offspring_risk"),
        "condition-specific review"
    );
    assert!(report.contains("0 expanded, 1 unresolved"), "{report}");
    // An estimate under 66 whose interval reaches past it is kept, unresolved.
    let (rows, report) = screen("crossing", &fxn_call("PASS", "12/60", "12-12/50-78"));
    assert!(
        cell(&rows, "FXN", "findings_b").contains("60 GAA (50–78, interval crosses 66)"),
        "{rows:?}"
    );
    assert_eq!(
        cell(&rows, "FXN", "offspring_risk"),
        "condition-specific review"
    );
    assert!(report.contains("0 expanded, 1 unresolved"), "{report}");
    // A failed call, or a second copy left unread, is unresolved even when
    // no estimate or interval reaches 66: never "0 expanded".
    for (name, record) in [
        (
            "lowdepth_short",
            fxn_call("LowDepth", "12/60", "12-12/58-62"),
        ),
        ("second_unread", fxn_call("PASS", "12/.", "12-12/.")),
    ] {
        let (rows, report) = screen(name, &record);
        assert_eq!(
            cell(&rows, "FXN", "offspring_risk"),
            "condition-specific review",
            "{name}: {rows:?}"
        );
        assert!(
            report.contains("0 expanded, 1 unresolved"),
            "{name}: {report}"
        );
    }
    // Both copies read, PASS, under 66 with their intervals: a negative.
    let (_, report) = screen("short", &fxn_call("PASS", "12/20", "12-12/19-21"));
    assert!(!report.contains("1 unresolved"), "{report}");
    // FXN is autosomal: one copy read, even a clean 12 (12-12), is not a
    // negative. It is unresolved in the pair table, the partner copy and the
    // report, and no transmission is modelled.
    let (rows, report) = screen("sole", &fxn_call("PASS", "12", "12-12"));
    for table in [&rows, &partner_copy("sole")] {
        assert!(
            cell(table, "FXN", "findings_b").contains("second copy not reported"),
            "{table:?}"
        );
        assert_eq!(
            cell(table, "FXN", "offspring_risk"),
            "condition-specific review"
        );
        assert!(
            cell(table, "FXN", "explanation").contains("A low-confidence call needs confirmation."),
            "{table:?}"
        );
    }
    assert_eq!(cell(&rows, "FXN", "genotype_model"), ".");
    assert!(report.contains("0 expanded, 1 unresolved"), "{report}");
    // An expanded allele whose interval lies past 66 on a PASS call stays
    // expanded beside an unread copy; the finding stays unresolved and no
    // transmission is modelled.
    let (rows, report) = screen("one_expanded", &fxn_call("PASS", "80/.", "78-82/."));
    assert!(
        cell(&rows, "FXN", "findings_b").contains("80 GAA (78–82, expanded range)"),
        "{rows:?}"
    );
    assert_eq!(
        cell(&rows, "FXN", "offspring_risk"),
        "condition-specific review"
    );
    assert_eq!(cell(&rows, "FXN", "genotype_model"), ".");
    assert!(report.contains("| 1 expanded, 1 unresolved |"), "{report}");
    // A failed call does not count its expansion as supported.
    let (_, report) = screen(
        "one_expanded_lowdepth",
        &fxn_call("LowDepth", "80/.", "78-82/."),
    );
    assert!(report.contains("| 0 expanded, 1 unresolved |"), "{report}");
    // No FXN record: not assessed, in the table and in the list of gaps.
    let (_, report) = screen("uncalled", "");
    assert!(
        report.contains(
            "0 expanded; FXN not assessed (no FXN record in the ExpansionHunter VCF, step 09)"
        ),
        "{report}"
    );
    assert!(
        report.contains("- FXN repeats of B: no FXN record in the ExpansionHunter VCF (step 09)."),
        "{report}"
    );
}

/// The assessed count keeps an FMR1 expansion the interval supports beside
/// an unread second copy, while the finding stays unresolved and unmodelled.
#[test]
fn fmr1_supported_expansion_beside_an_unread_copy_counts_as_expanded() {
    let f = Fixture::new();
    let t = Dir::new("fmr1-one-unread");
    let a_eh = t.put(
        "A_eh.vcf",
        &format!(
            "{}{}",
            HEAD.replace("\tS\n", "\tA\n"),
            eh_call("FMR1", "PASS", "80/.", "78-82/.")
        ),
    );
    let a = format!("A={a_eh}");
    let (rc, log, rows, report) = empty_screen(&f, &t, "one", &["--eh", &a]);
    assert_eq!(rc, 0, "{log}");
    assert!(
        cell(&rows, "FMR1", "findings_a").contains("80 CGG (78–82, premutation range)"),
        "{rows:?}"
    );
    assert_eq!(cell(&rows, "FMR1", "genotype_model"), ".");
    assert!(report.contains("| 1 expanded, 1 unresolved;"), "{report}");
}

/// Runs a screen of A and B with no ClinVar hit plus `extra`: the table by
/// gene and the report.
fn empty_screen(
    f: &Fixture,
    t: &Dir,
    name: &str,
    extra: &[&str],
) -> (u8, String, HashMap<String, HashMap<String, String>>, String) {
    let ped = t.put("pedigree.tsv", PED);
    let none = t.put("none.vcf", HEAD);
    let (ca, cb) = (format!("A={none}"), format!("B={none}"));
    let out = t.path(name);
    let mut args = vec![
        "--pedigree",
        &ped,
        "--genes",
        &f.genes,
        "--par-bed",
        &f.par,
        "--clinvar",
        &ca,
        "--clinvar",
        &cb,
    ];
    args.extend_from_slice(extra);
    args.extend(["--out-dir", &out]);
    let (rc, log) = og("screen", &args);
    (
        rc,
        log,
        by_gene(&format!("{out}/couple_A_B.tsv")),
        read(&format!("{out}/couple_A_B.md")),
    )
}

#[test]
fn q318x_with_extra_rccx_modules_is_unresolved() {
    let f = Fixture::new();
    let t = Dir::new("cyp21a2-duplication");
    let q318x = |modules, copies, site_evidence| {
        format!(
            "metric\tvalue\nstatus\tcalled\ncyp21a2_copies\t{copies}\nmodule_total\t{modules}\n\
             expected_total\t4\nfinding\tconversion\nconversion_sites\tPSV_Q318X\n\
             psv_PSV_Q318X\t{site_evidence}\n"
        )
    };
    let site = "20 gene, 30 pseudogene, 0 other reads; copies 2 (2.00); ratio 0.67";
    let duplicated = t.put("duplicated.tsv", &q318x(5, 2, site));
    let ordinary = t.put(
        "ordinary.tsv",
        &q318x(
            4,
            1,
            "15 gene, 45 pseudogene, 0 other reads; copies 1 (1.00); ratio 0.50",
        ),
    );
    let a = format!("A={duplicated}");
    let b = format!("B={ordinary}");
    let (rc, log, rows, report) =
        empty_screen(&f, &t, "duplication", &["--cyp21a2", &a, "--cyp21a2", &b]);
    assert_eq!(rc, 0, "{log}");
    assert_eq!(cell(&rows, "CYP21A2", "result"), "one_partner");
    assert_eq!(cell(&rows, "CYP21A2", "findings_a"), ".");
    assert!(cell(&rows, "CYP21A2", "findings_b").contains("Q318X"));
    assert!(report.contains("CYP21A2 carrier status unresolved"));
    assert!(report.contains("5 RCCX modules (4 expected)"));
    assert!(report.contains(site));

    let a = format!("A={ordinary}");
    let (rc, log, rows, report) =
        empty_screen(&f, &t, "usual-modules", &["--cyp21a2", &a, "--cyp21a2", &b]);
    assert_eq!(rc, 0, "{log}");
    assert_eq!(cell(&rows, "CYP21A2", "result"), "shared");
    assert!(!report.contains("CYP21A2 carrier status unresolved"));
}

#[test]
fn a_two_copy_partner_beside_a_one_copy_partner_is_not_cleared_of_2_plus_0() {
    let f = Fixture::new();
    let t = Dir::new("smn20");
    let (sa, sb) = (
        t.put("A_smn.tsv", &smn(1, "45")),
        t.put("B_smn.tsv", &smn(2, "45")),
    );
    let sb_sha = og_io::sha256_file(&sb).unwrap();
    let mk = t.put(
        "B_marker.tsv",
        &format!(
            "metric\tvalue\nmarker\tSMN1_27134\nrsid\trs143838139\nstatus\tpresent\nalt_reads\t5\ndepth\t40\n\
             fraction\t0.125\ncopies\t0.5\ncopy_table_sha256\t{sb_sha}\nmessage\tm\n"
        ),
    );
    let (a, b, m) = (format!("A={sa}"), format!("B={sb}"), format!("B={mk}"));
    let silent = "B's two SMN1 copies were read by copy number only: a silent carrier (both copies on one \
                  chromosome, 2+0) is not excluded.";
    let pooled = "step 35 reads that site on SMN1 and SMN2 together, so the marker neither proves nor rules out \
                  2+0, and what it means depends on ancestry.";

    // With the marker table: its reading, pooled, beside the 2+0 caveat.
    let (rc, log, r, md) = empty_screen(
        &f,
        &t,
        "marker",
        &["--smn", &a, "--smn", &b, "--smn1-marker", &m],
    );
    assert_eq!(rc, 0, "{log}");
    assert_eq!(cell(&r, "SMN1", "result"), "one_partner", "{r:?}");
    let why = cell(&r, "SMN1", "explanation");
    assert!(why.contains(silent) && why.contains(pooled), "{why}");
    assert!(
        why.contains(
            "B's g.27134T>G marker present, 5 of 40 reads carry G at SMN1 and SMN2 together;"
        ),
        "{why}"
    );
    assert!(
        !why.contains("1 in "),
        "no point risk from the pooled marker: {why}"
    );
    assert!(md.contains(silent), "{md}");
    assert!(
        md.contains("| SMN1 2 copies; g.27134T>G marker present, 5 of 40 reads carry G at SMN1 and SMN2 together |"),
        "{md}"
    );

    // Without it: the 2+0 caveat still, and the marker not assessed.
    let (_, _, r, md) = empty_screen(&f, &t, "nomarker", &["--smn", &a, "--smn", &b]);
    let why = cell(&r, "SMN1", "explanation");
    assert!(why.contains(silent), "{why}");
    assert!(
        why.contains("B's g.27134T>G marker not assessed (step 35's marker table was not passed, --smn1-marker)"),
        "{why}"
    );
    assert!(
        md.contains("| SMN1 2 copies; g.27134T>G marker not assessed"),
        "{md}"
    );

    // Control: two one-copy partners share the finding; no 2+0 sentence.
    let (_, _, r, _) = empty_screen(
        &f,
        &t,
        "shared",
        &["--smn", &a, "--smn", &a.replace("A=", "B=")],
    );
    assert_eq!(cell(&r, "SMN1", "result"), "shared", "{r:?}");
    assert!(!cell(&r, "SMN1", "explanation").contains("2+0"), "{r:?}");
}

#[test]
fn a_variant_of_an_overlapping_gene_is_set_aside_beside_a_partner_finding() {
    // ClinVar lists this FBXO11 variant under MSH6 too; it is in no coding
    // exon of MSH6.
    let f = Fixture::new();
    let t = Dir::new("multigene");
    let ped = t.put("pedigree.tsv", PED);
    let both = |condition: &str| {
        format!(
            "{HEAD}chr2\t47808144\t872795\tC\tA\t.\tPASS\tGENEINFO=MSH6:2956|FBXO11:80204;\
             CLNSIG=Pathogenic;CLNREVSTAT={REVIEWED};CLNDN={condition}\tGT:GQ:DP\t0/1:60:30\n"
        )
    };
    let b = t.put(
        "B.vcf",
        &format!(
            "{HEAD}{}{}",
            f.hit("MSH6", "0/1", -40_000),
            f.hit("FBXO11", "0/1", 40_000)
        ),
    );
    let screen = |name: &str, a: &str| {
        let out = t.path(name);
        let (ca, cb) = (format!("A={a}"), format!("B={b}"));
        let (rc, log) = og(
            "screen",
            &[
                "--pedigree",
                &ped,
                "--genes",
                &f.genes,
                "--par-bed",
                &f.par,
                "--clinvar",
                &ca,
                "--clinvar",
                &cb,
                "--out-dir",
                &out,
            ],
        );
        assert_eq!(rc, 0, "{log}");
        (
            by_gene(&format!("{out}/couple_A_B.tsv")),
            read(&format!("{out}/couple_A_B.md")),
        )
    };
    let note = "Set aside for A, not a carrier finding on its own: chr2:47808144 C>A het in MSH6: \
                ClinVar calls this variant pathogenic, but it lies in a coding exon or splice site of \
                FBXO11 and in none of MSH6, so it is not counted for MSH6.";
    // B has a finding in both genes. A's is FBXO11's alone: a shared risk
    // there and none in MSH6.
    let a = t.put("A_none.vcf", &both("not_provided"));
    let (r, md) = screen("none", &a);
    assert_ne!(cell(&r, "MSH6", "findings_b"), ".", "control: {r:?}");
    assert_eq!(cell(&r, "MSH6", "findings_a"), ".", "{r:?}");
    assert!(
        cell(&r, "FBXO11", "findings_a").contains("chr2:47808144 C>A"),
        "{r:?}"
    );
    assert!(md.contains(note), "{md}");
    assert!(!shared_head(&md).contains("MSH6"), "{md}");
    // ClinVar names MSH6's recessive condition: the hit is MSH6's too.
    let a = t.put(
        "A_cmmrd.vcf",
        &both("Constitutional_mismatch_repair_deficiency_syndrome"),
    );
    let (r, md) = screen("cmmrd", &a);
    assert!(
        cell(&r, "MSH6", "findings_a").contains("chr2:47808144 C>A"),
        "{r:?}"
    );
    assert!(!md.contains(note), "{md}");

    // An unverified call of the FBXO11 variant takes nothing from A's own
    // MSH6 finding.
    let own = f.hit("MSH6", "0/1", -40_000);
    let unverified = both("not_provided")
        .strip_prefix(HEAD)
        .unwrap()
        .replace("GT:GQ:DP\t0/1:60:30", "GT\t0/1");
    let (alone, _) = screen("own", &t.put("A_own.vcf", &format!("{HEAD}{own}")));
    let (beside, md) = screen(
        "own_and_unverified",
        &t.put("A_unverified.vcf", &format!("{HEAD}{own}{unverified}")),
    );
    assert!(
        md.contains("not counted for MSH6. No genotype quality or read depth"),
        "{md}"
    );
    assert_eq!(alone["MSH6"], beside["MSH6"]);

    // A deletion that reaches both genes counts for both and says so.
    let deleted = format!("C{}", "AG".repeat(700));
    let a = t.put(
        "A_both.vcf",
        &both("not_provided")
            .replace("47808144", "47806850")
            .replace("\tC\tA\t", &format!("\t{deleted}\tC\t")),
    );
    let (r, md) = screen("both", &a);
    assert_ne!(cell(&r, "MSH6", "findings_a"), ".", "{r:?}");
    assert!(
        md.contains("The variant also lies in a coding exon or splice site of FBXO11"),
        "{md}"
    );
}

#[test]
fn smn1_and_cyp21a2() {
    let f = Fixture::new();
    let t = Dir::new("smn");
    let (sa, sb, su) = (
        t.put("A_smn.tsv", &smn(1, "45")),
        t.put("B_smn.tsv", &smn(1, "45")),
        t.put("U_smn.tsv", &smn(1, "5")),
    );
    let (a, b) = (format!("A={sa}"), format!("B={sb}"));
    let (_, _, r6, _) = empty_screen(&f, &t, "smn", &["--smn", &a, "--smn", &b]);
    assert_eq!(cell(&r6, "SMN1", "result"), "shared", "{r6:?}");
    // The count says nothing of the one copy that is left.
    let left = "small variants in the remaining copy are not assessed here";
    for of in ["findings_a", "findings_b"] {
        assert!(cell(&r6, "SMN1", of).contains(left), "{r6:?}");
    }
    let s0 = format!("A={}", t.put("Z_smn.tsv", &smn(0, "45")));
    let s2 = format!("B={}", t.put("T_smn.tsv", &smn(2, "45")));
    let (_, _, r, md) = empty_screen(&f, &t, "smn-0-2", &["--smn", &s0, "--smn", &s2]);
    assert!(
        cell(&r, "SMN1", "findings_a").starts_with("SMN1 0 copies"),
        "{r:?}"
    );
    assert!(!md.contains("the remaining copy"), "{md}");
    let u = format!("A={su}");
    let (_, _, r, md) = empty_screen(&f, &t, "smnu", &["--smn", &u, "--smn", &b]);
    assert_eq!(
        cell(&r, "SMN1", "findings_a"),
        ".",
        "a call of quality 5 is no finding: {r:?}"
    );
    assert!(
        md.contains(
            "SMN1 copy number of A: SMN1 copy number 1 (quality 5, filter PASS), not resolved"
        ),
        "{md}"
    );
    let first = common::PARASCOPY_HEAD;
    let sn = t.put(
        "N_smn.tsv",
        &format!(
            "{first}chr5\t70951945\t70951946\tSMN1\tnot assessed: no read over chr5:70951946-70951946\t.\t.\t\
             not assessed: no read over chr5:70951946-70951946\t.\t.\t.\n"
        ),
    );
    let n = format!("A={sn}");
    let (_, _, r, md) = empty_screen(&f, &t, "smnn", &["--smn", &n, "--smn", &b]);
    assert_eq!(cell(&r, "SMN1", "findings_a"), ".", "{r:?}");
    assert!(
        md.contains(
            "SMN1 copy number of A: SMN1 not assessed: no read over chr5:70951946-70951946; copy number not resolved."
        ),
        "{md}"
    );
    // 6b. CYP21A2 not assessed: the table's message, the reason code for an older table
    let why = "not assessed: the BAM has few or no multi-mapping reads here (reads of mapping quality 0 make up \
               0.0% of the depth over CYP21A2 and CYP21A1P, under 2%), the sign of an aligner that leaves out the \
               reads that fit both copies";
    let na = "metric\tvalue\nstatus\tnot assessed\ncyp21a2_copies\t.\nfinding\t.\nreason\tlow_mapq0_share\n";
    let ca = t.put("A_cyp.tsv", &format!("{na}message\t{why}\n"));
    let cb = t.put("B_cyp.tsv", na);
    let (a, b) = (format!("A={ca}"), format!("B={cb}"));
    let (_, _, _, md) = empty_screen(&f, &t, "cyp", &["--cyp21a2", &a, "--cyp21a2", &b]);
    assert!(
        md.contains(&format!(
            "CYP21A2 deletion and conversions of A: CYP21A2 {why}."
        )),
        "{md}"
    );
    assert!(
        md.contains(
            "CYP21A2 deletion and conversions of B: CYP21A2 not assessed (low_mapq0_share)."
        ),
        "{md}"
    );
}

#[test]
fn delly_uses_the_same_called_allele_and_sample_filter_as_annotsv() {
    let f = Fixture::new();
    let t = Dir::new("delly-shared-gt");
    let (pc, pp) = f.mid("PAH", 0);
    let (fc, fp) = f.mid("CFTR", 0);
    let exons = t.put(
        "shared_exons.bed",
        &format!(
            "{pc}\t{}\t{}\tPAH\n{fc}\t{}\t{}\tCFTR\n",
            pp - 50,
            pp + 50,
            fp - 50,
            fp + 50
        ),
    );
    let pass = deldepth(&pc, pp - 2000, pp + 2000, "1", "0/1", "IMPRECISE")
        .replace("GT:FT:RDCN\t0/1:PASS:1", "RDCN:FT:GT\t1::0/1");
    let invalid = deldepth(&fc, fp - 2000, fp + 2000, "1", "0/X", "IMPRECISE");
    let path = t.put("A_shared.vcf", &format!("{HEAD}{pass}{invalid}"));
    let a = format!("A={path}");
    let (_, _, rows, _) = empty_screen(&f, &t, "shared", &["--delly", &a, "--exons", &exons]);
    assert_eq!(cell(&rows, "PAH", "result"), "one_partner");
    assert!(!rows.contains_key("CFTR"), "{rows:?}");
}

#[test]
fn delly_par_endpoint_does_not_make_a_non_par_gene_diploid() {
    let f = Fixture::new();
    let t = Dir::new("delly-par-end");
    let (chr, pos) = f.mid("F8", 0);
    let exons = t.put(
        "exons.bed",
        &format!("{chr}\t{}\t{}\tF8\n", pos - 50, pos + 50),
    );
    let path = t.put(
        "B_par_end.vcf",
        &format!("{HEAD}{}", deletion(&chr, pos - 100, 155_702_200, "PASS")),
    );
    let b = format!("B={path}");
    let (rc, log, rows, _) = empty_screen(&f, &t, "par-end", &["--delly", &b, "--exons", &exons]);
    assert_eq!(rc, 0, "{log}");
    // A Delly 0/1 on a male's X outside the PARs: one copy there, so the
    // mixed call is flagged, not read as het (diploid) nor hemizygous.
    let f8 = cell(&rows, "F8", "findings_b");
    assert!(
        f8.contains("heterozygous call on a male X or Y outside the PARs")
            && !f8.contains(") het,"),
        "{rows:?}"
    );
}

#[test]
fn read_depth_decides_long_deletions() {
    let f = Fixture::new();
    let t = Dir::new("depth");
    let m: HashMap<&str, (String, i64)> = ["GBA1", "PAH", "CFTR", "HBB", "DMD", "OTC"]
        .iter()
        .map(|g| (*g, f.mid(g, 0)))
        .collect();
    let mut spots: Vec<_> = m.iter().collect();
    spots.sort();
    let dexons = t.put(
        "depth_exons.bed",
        &spots
            .iter()
            .map(|(g, (c, p))| format!("{c}\t{}\t{}\t{g}\n", p - 50, p + 50))
            .collect::<String>(),
    );
    let mb = 25_000_000;
    let (gc, gp) = &m["GBA1"];
    let (pc, pp) = &m["PAH"];
    let (fc, fp) = &m["CFTR"];
    let (hc, hp) = &m["HBB"];
    let (dc, dp) = &m["DMD"];
    let (oc, op) = &m["OTC"];
    let a = t.put(
        "A_depth.vcf",
        &[
            HEAD.to_owned(),
            deldepth(gc, gp - mb, gp + mb, "2", "0/1", "IMPRECISE"), // 50 Mb, depth shows 2 copies
            deldepth(pc, pp - mb, pp + mb, "1", "0/1", "IMPRECISE"), // 50 Mb, depth shows 1 copy
            deldepth(fc, fp - 300, fp + 300, "2", "0/1", "PRECISE"), // 600 bp, split reads alone
            deldepth(hc, hp - 1000, hp + 1000, ".", "0/1", "IMPRECISE"), // 2 kb, no estimate
        ]
        .concat(),
    );
    let b = t.put(
        "B_depth.vcf",
        &[
            HEAD.to_owned(),
            deldepth(dc, dp - 1_000_000, dp + 1_000_000, "1", "1", "IMPRECISE"), // male chrX: 1 is normal
            deldepth(oc, op - 2500, op + 2500, "0", "1", "IMPRECISE"), // male chrX: 0, a loss
        ]
        .concat(),
    );
    let (da, db) = (format!("A={a}"), format!("B={b}"));
    let (rc, log, rd, md) = empty_screen(
        &f,
        &t,
        "depth",
        &["--delly", &da, "--delly", &db, "--exons", &dexons],
    );
    assert_eq!(rc, 0, "{log}");
    assert!(
        !rd.contains_key("GBA1"),
        "a 50 Mb deletion with RDCN 2 is set aside"
    );
    assert_eq!(cell(&rd, "PAH", "result"), "one_partner");
    assert!(
        cell(&rd, "PAH", "findings_a")
            .contains("(50000.0 kb) het, 1 exon of the gene (Delly candidate)")
    );
    assert_eq!(cell(&rd, "CFTR", "result"), "one_partner");
    assert!(cell(&rd, "CFTR", "findings_a").contains("(600 bp) het"));
    assert!(
        !rd.contains_key("HBB"),
        "a 2 kb deletion without a depth estimate is set aside"
    );
    assert!(
        !rd.contains_key("DMD"),
        "a male's chrX deletion with RDCN 1 is set aside"
    );
    assert_eq!(cell(&rd, "OTC", "result"), "x_linked");
    assert!(cell(&rd, "OTC", "findings_b").contains("hemizygous"));
    assert!(md.contains(
        "| A | 0 / 0 | 2 over exons of listed genes; 2 longer than 1000 bp set aside, read depth does not confirm the loss |"
    ));
    assert!(md.contains(
        "| B | 0 / 0 | 1 over exons of listed genes; 1 longer than 1000 bp set aside, read depth does not confirm the loss |"
    ));
}

#[test]
fn read_depth_counts_the_controls_the_contig_end_cut_short() {
    let f = Fixture::new();
    let t = Dir::new("clipdepth");
    let (gc, gp) = f.mid("GBA1", 0);
    let exons = t.put(
        "clip_exons.bed",
        &format!("{gc}\t{}\t{}\tGBA1\n", gp - 50, gp + 50),
    );
    let mb = 5_000_000;
    let (s, e) = (gp - mb, gp + mb);
    // A real one-copy loss of 10 Mb around GBA1 (150..160 Mb, with its 5 Mb
    // left control at 145..150 Mb, all clear of chr1's masked heterochromatin)
    // and 1 Mb from the end of its contig, modelling uniform reads on unmasked
    // bases: Delly's controls are 5 and 1 Mb, so its ratio of 2 * 500k / 600k
    // writes RDCN 2, "no loss", although the read density is half the controls'.
    let rec = format!(
        "{gc}\t{s}\tDEL1\tN\t<DEL>\t.\tPASS\tIMPRECISE;SVTYPE=DEL;END={e}\tGT:FT:RCL:RC:RCR:RDCN\t0/1:PASS:500000:500000:100000:2\n"
    );
    let head = |contig: &str| {
        format!(
            "##fileformat=VCFv4.2\n{contig}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
        )
    };
    let run = |name: &str, contig: &str| {
        let a = t.put(&format!("{name}.vcf"), &format!("{}{rec}", head(contig)));
        let da = format!("A={a}");
        let (rc, log, rd, _) = empty_screen(&f, &t, name, &["--delly", &da, "--exons", &exons]);
        assert_eq!(rc, 0, "{log}");
        rd
    };
    let without = run("noncontig", "");
    assert!(
        !without.contains_key("GBA1"),
        "control: with no contig length RDCN 2 sets the 10 Mb deletion aside, as it always did"
    );
    let with = run(
        "withcontig",
        &format!("##contig=<ID={gc},length={}>\n", e + 1_000_000),
    );
    assert_eq!(
        cell(&with, "GBA1", "result"),
        "one_partner",
        "the controls are 5 and 1 Mb: the corrected RDCN is 1 and the loss is reported"
    );
}

#[test]
fn length_and_common_deletions() {
    let f = Fixture::new();
    let t = Dir::new("common");
    let names = [
        "ASPA", "HEXA", "SMPD1", "MCOLN1", "GJB2", "TPP1", "GALC", "NPC1", "CLN3",
    ];
    let m: HashMap<&str, (String, i64)> = names.iter().map(|g| (*g, f.mid(g, 0))).collect();
    let mut spots: Vec<_> = m.iter().collect();
    spots.sort();
    let cexons = t.put(
        "common_exons.bed",
        &spots
            .iter()
            .map(|(g, (c, p))| format!("{c}\t{}\t{}\t{g}\n", p - 50, p + 50))
            .collect::<String>(),
    );
    let d = |g: &str, l: i64, r: i64, rdcn: &str, precise: &str| {
        let (c, p) = &m[g];
        deldepth(c, p - l, p + r, rdcn, "0/1", precise)
    };
    let a = t.put(
        "A_len.vcf",
        &[
            HEAD.to_owned(),
            d("ASPA", 15, 15, "2", "PRECISE"), // 30 bp over an ASPA exon
            d("HEXA", 2500, 2500, "1", "IMPRECISE"), // 5 kb, a common deletion
            d("SMPD1", 2500, 2500, "1", "IMPRECISE"), // 5 kb, no common match
            d("MCOLN1", 2500, 2500, "1", "IMPRECISE"), // 5 kb inside a 20 kb common one
            d("GJB2", 2500, 2500, "1", "IMPRECISE"), // 5 kb, a rare benign record
            d("TPP1", 25, 24, "2", "PRECISE"), // 49 bp, one short of an SV
            d("GALC", 25, 25, "2", "PRECISE"), // 50 bp, the smallest SV
            d("NPC1", 2500, 2500, "1", "IMPRECISE"), // 5 kb, a record of exactly 1%
            d("CLN3", 2500, 2500, "1", "IMPRECISE"), // 5 kb, half a 10 kb common one
        ]
        .concat(),
    );
    // The benign set as AnnotSV writes it: chromosome without "chr", 0-based
    // start, source, coordinates, frequency.
    let rec = |g: &str, l: i64, r: i64, af: &str| {
        let (c, p) = &m[g];
        (c[3..].to_owned(), p - l, p + r, af.to_owned())
    };
    let mut recs = [
        rec("HEXA", 2400, 2700, "0.3100"), // the HEXA deletion, breakpoints 100-200 bp off
        rec("MCOLN1", 10000, 10000, "0.2000"), // covers MCOLN1's deletion, 25% of itself
        rec("GJB2", 2500, 2500, "0.0040"), // GJB2's exactly, but below 1%
        rec("NPC1", 2500, 2500, "0.0100"), // NPC1's exactly, at 1%
        rec("CLN3", 2500, 7500, "0.2000"), // CLN3's 5 kb is 50% of this 10 kb record
    ];
    recs.sort_by(|x, y| (format!("chr{}", x.0), x.1, x.2).cmp(&(format!("chr{}", y.0), y.1, y.2)));
    let benign = t.put(
        "benign_Loss_SV_GRCh38.sorted.bed",
        &recs
            .iter()
            .map(|(c, s, e, af)| format!("{c}\t{s}\t{e}\tgnomAD-SV_fixture\t{c}:{s}-{e}\t{af}\n"))
            .collect::<String>(),
    );
    let da = format!("A={a}");
    let (rc, log, rc_, mdc) = empty_screen(
        &f,
        &t,
        "common",
        &["--delly", &da, "--exons", &cexons, "--benign-sv", &benign],
    );
    assert_eq!(rc, 0, "{log}");
    assert!(!rc_.contains_key("ASPA"), "30 bp is not reported");
    assert!(!rc_.contains_key("TPP1"), "49 bp is not reported");
    assert_eq!(cell(&rc_, "GALC", "result"), "one_partner");
    assert!(cell(&rc_, "GALC", "findings_a").contains("(50 bp) het"));
    assert!(
        !rc_.contains_key("HEXA"),
        "a common deletion is not reported"
    );
    assert!(
        !rc_.contains_key("NPC1"),
        "a record of exactly 1% sets it aside"
    );
    assert!(
        !rc_.contains_key("CLN3"),
        "exactly 50% of a common record sets it aside"
    );
    assert_eq!(cell(&rc_, "SMPD1", "result"), "one_partner");
    assert!(cell(&rc_, "SMPD1", "findings_a").contains("(5.0 kb) het"));
    assert_eq!(
        cell(&rc_, "MCOLN1", "result"),
        "one_partner",
        "25% of a common one still counts"
    );
    assert_eq!(
        cell(&rc_, "GJB2", "result"),
        "one_partner",
        "a record below 1% sets nothing aside"
    );
    assert!(mdc.contains(
        "| A | 0 / 0 | 4 over exons of listed genes; 2 shorter than 50 bp set aside; 3 set aside as common deletions (CLN3, HEXA, NPC1) |"
    ), "{mdc}");
    assert!(mdc.contains(
        "a deletion matching one of 1% or more in AnnotSV's benign set (4 records, 50% reciprocal overlap) is set aside"
    ), "{mdc}");
    let (rc, log, rn, mdn) =
        empty_screen(&f, &t, "nobenign", &["--delly", &da, "--exons", &cexons]);
    assert_eq!(rc, 0, "{log}");
    assert!(!rn.contains_key("ASPA"));
    assert_eq!(
        cell(&rn, "HEXA", "result"),
        "one_partner",
        "red: without a benign set HEXA is reported"
    );
    assert!(mdn.contains("Common deletions: not filtered, no benign SV set was given"));
    assert!(mdn.contains("Common deletions of A: not filtered"));
    let missing = t.path("no_such.bed");
    let (rc, log, _, _) = empty_screen(
        &f,
        &t,
        "nobed",
        &["--delly", &da, "--exons", &cexons, "--benign-sv", &missing],
    );
    assert!(rc == 2 && log.contains("no_such.bed"), "{rc} {log}");
}

#[test]
fn one_partner_table_cannot_be_overwritten_by_another_pair() {
    let f = Fixture::new();
    let t = Dir::new("partner-edges");
    let hits = |id, records: String| format!("{id}={}", t.put(&format!("{id}.vcf"), &records));
    let ca = hits("A", format!("{HEAD}{}", f.hit("NAGA", "0/1", 0)));
    let cb = hits("B", format!("{HEAD}{}", f.hit("NAGA", "0/1", 7)));
    let cc = hits("C", HEAD.to_owned());
    let screen = |ped: &str, out: &str| {
        og(
            "screen",
            &[
                "--pedigree",
                &t.put("pedigree.tsv", ped),
                "--genes",
                &f.genes,
                "--clinvar",
                &ca,
                "--clinvar",
                &cb,
                "--clinvar",
                &cc,
                "--out-dir",
                out,
            ],
        )
    };

    let reciprocal = format!("{PED}C\tfemale\t.\t.\t.\n");
    let one_way = reciprocal.replace("B\tmale\t.\t.\tA", "B\tmale\t.\t.\t.");
    let out = t.path("out");
    for ped in [&reciprocal, &one_way] {
        let (rc, log) = screen(ped, &out);
        assert_eq!(rc, 0, "{log}");
        let res = by_gene(&format!("{out}/B_couple_carrier.tsv"));
        assert_eq!(cell(&res, "NAGA", "result"), "shared");
    }

    let files = [
        "couple_A_B.tsv",
        "couple_A_B.md",
        "A_couple_carrier.tsv",
        "B_couple_carrier.tsv",
    ];
    let saved = files.map(|name| std::fs::read(format!("{out}/{name}")).unwrap());
    let conflict = one_way.replace("C\tfemale\t.\t.\t.", "C\tfemale\t.\t.\tB");
    let (rc, log) = screen(&conflict, &out);
    assert_eq!(rc, 2, "{log}");
    assert!(
        log.contains("'B' is named as partner by both 'A' and 'C'"),
        "{log}"
    );
    for (name, before) in files.into_iter().zip(saved) {
        assert_eq!(std::fs::read(format!("{out}/{name}")).unwrap(), before);
    }
    assert_eq!(std::fs::read_dir(&out).unwrap().count(), files.len());

    let fresh = t.path("fresh");
    assert_eq!(screen(&conflict, &fresh).0, 2);
    assert!(!std::path::Path::new(&fresh).exists());
}

#[test]
fn red_controls() {
    let f = Fixture::new();
    let t = Dir::new("red");
    let ped = t.put("pedigree.tsv", PED);
    let a_hits = t.put("A.vcf", &format!("{HEAD}{}", f.hit("NAGA", "0/1", 0)));
    let b_hits = t.put("B.vcf", &format!("{HEAD}{}", f.hit("NAGA", "0/1", 7)));
    let (ca, cb) = (format!("A={a_hits}"), format!("B={b_hits}"));
    let empty = t.put(
        "empty.tsv",
        "# emptied\ngene\tchrom\tstart\tend\tinheritance\tlists\tcondition\n",
    );
    let red = t.path("red");
    let (rc, log) = og(
        "screen",
        &[
            "--pedigree",
            &ped,
            "--genes",
            &empty,
            "--clinvar",
            &ca,
            "--clinvar",
            &cb,
            "--out-dir",
            &red,
        ],
    );
    assert!(rc == 2 && log.contains("holds no gene"), "{rc} {log}");
    assert!(!std::path::Path::new(&format!("{red}/couple_A_B.tsv")).exists());
    let lone = t.put(
        "lone.tsv",
        "sample\tsex\tfather\tmother\tpartner\nA\tfemale\t.\t.\t.\nB\tmale\t.\t.\t.\n",
    );
    let o = t.path("lone");
    let (rc, log) = og(
        "screen",
        &[
            "--pedigree",
            &lone,
            "--genes",
            &f.genes,
            "--clinvar",
            &ca,
            "--out-dir",
            &o,
        ],
    );
    assert!(
        rc == 1 && log.contains("no two people as partners"),
        "{rc} {log}"
    );
    let half = t.path("half");
    let (rc, log) = og(
        "screen",
        &[
            "--pedigree",
            &ped,
            "--genes",
            &f.genes,
            "--clinvar",
            &ca,
            "--out-dir",
            &half,
        ],
    );
    assert!(
        rc == 1 && log.contains("B has no ClinVar screen"),
        "{rc} {log}"
    );
    assert!(!std::path::Path::new(&format!("{half}/couple_A_B.tsv")).exists());
    let c = format!("C={a_hits}");
    let o = t.path("c");
    let (rc, log) = og(
        "screen",
        &[
            "--pedigree",
            &ped,
            "--genes",
            &f.genes,
            "--clinvar",
            &c,
            "--out-dir",
            &o,
        ],
    );
    assert!(
        rc == 2 && log.contains("'C' is not in the pedigree"),
        "{rc} {log}"
    );
}

const IVH: &str =
    "locus\tname\tchrom\tstart\tend\tstatus\tcopies\texpected\tchange\testimate\treason\n";

/// One row of step 35's interval table.
fn ivrow(locus: &str, chrom: &str, s: i64, e: i64, kv: &[(&str, &str)]) -> String {
    let get = |k: &str, d: &'static str| {
        kv.iter()
            .find(|(x, _)| *x == k)
            .map_or(d.to_owned(), |(_, v)| (*v).to_owned())
    };
    format!(
        "{locus}\t{locus} name\t{chrom}\t{s}\t{e}\t{}\t{}\t{}\t{}\t.\t{}\n",
        get("status", "called"),
        get("copies", "2"),
        get("expected", "2"),
        get("change", "no change"),
        get("reason", ".")
    )
}

const DEL1: &[(&str, &str)] = &[("copies", "1"), ("change", "deletion")];

/// The CNVpytor cross-check counts only a deletion that passes CNVpytor's
/// quality screen (FILTER PASS, pytorP1 under 0.01, pytorQ0 under 0.5),
/// and says it is unavailable when the call has neither field.
#[test]
fn the_cnvpytor_cross_check_reads_only_passing_deletions() {
    let f = Fixture::new();
    let t = Dir::new("cnv-quality");
    let ped = t.put("pedigree.tsv", PED);
    let none = t.put("none.vcf", HEAD);
    let iv = t.put(
        "A_cn_intervals.tsv",
        &[
            IVH.to_owned(),
            ivrow("GJB6_D13S1830", "chr13", 20223037, 20531806, DEL1),
            ivrow("CFTR_dele2_3", "chr7", 117498312, 117519392, &[]),
        ]
        .concat(),
    );
    let head = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
    let screen = |name: &str, filter: &str, quality: &str| {
        let cnv = t.put(
            &format!("{name}.vcf"),
            &format!(
                "{head}chr7\t117498001\tCNV1\tN\t<DEL>\t.\t{filter}\tSVTYPE=DEL;END=117520000{quality}\n\
                 chr13\t20223001\tCNV2\tN\t<DEL>\t.\t{filter}\tSVTYPE=DEL;END=20532000{quality}\n"
            ),
        );
        let out = t.path(name);
        let (rc, log) = og(
            "screen",
            &[
                "--pedigree",
                &ped,
                "--genes",
                &f.genes,
                "--clinvar",
                &format!("A={none}"),
                "--clinvar",
                &format!("B={none}"),
                "--cn-intervals",
                &format!("A={iv}"),
                "--cnvpytor",
                &format!("A={cnv}"),
                "--out-dir",
                &out,
            ],
        );
        assert_eq!(rc, 0, "{log}");
        read(&format!("{out}/couple_A_B.md"))
    };
    let cftr = "- A, CFTRdele2,3: **absent** (read depth, step 35: 2 of 2 copies)";
    let gjb6 = "- A, GJB6-CRYL1 deletion (del(GJB6-D13S1830) or the nested del(GJB6-D13S1854); depth cannot tell them apart, a breakpoint test names the allele): **present** (read depth, step 35: 1 of 2 copies)";
    let md = screen("pass", "PASS", ";pytorP1=1e-05;pytorQ0=0.1");
    assert!(
        md.contains(&format!("{cftr}; CNVpytor (step 18) calls a deletion here")),
        "{md}"
    );
    assert!(md.contains(&format!("{gjb6}\n")), "{md}");
    for (name, filter, quality) in [
        ("evalue", "PASS", ";pytorP1=0.5;pytorQ0=0.1"),
        ("q0", "PASS", ";pytorP1=1e-05;pytorQ0=0.9"),
        ("filter", "LowQual", ";pytorP1=1e-05;pytorQ0=0.1"),
    ] {
        let md = screen(name, filter, quality);
        assert!(md.contains(&format!("{cftr}\n")), "{name}: {md}");
        assert!(
            md.contains(&format!(
                "{gjb6}; CNVpytor (step 18) calls no deletion here that passes its quality screen"
            )),
            "{name}: {md}"
        );
    }
    // No quality fields, or CNVpytor's q0 of -1 (it could not compute the
    // share of MAPQ 0 reads): the call cannot be judged, never a pass.
    for (name, quality) in [
        ("unknown", ""),
        ("q0_unavailable", ";pytorP1=1e-05;pytorQ0=-1"),
    ] {
        let md = screen(name, "PASS", quality);
        assert!(
            md.contains(&format!(
                "{cftr}; CNVpytor (step 18) cross-check unavailable here: its deletion call has no pytorP1 or pytorQ0 to judge it by"
            )),
            "{name}: {md}"
        );
        assert!(!md.contains("calls a deletion here"), "{name}: {md}");
    }
}

#[test]
fn carrier_deletion_alleles_and_azf() {
    let f = Fixture::new();
    let t = Dir::new("cn");
    let ped = t.put("pedigree.tsv", PED);
    let a_hits = t.put("A.vcf", &format!("{HEAD}{}", f.hit("NAGA", "0/1", 0)));
    let b_hits = t.put("B.vcf", &format!("{HEAD}{}", f.hit("NAGA", "0/1", 7)));
    let a_iv = t.put(
        "A_cn_intervals.tsv",
        &[
            IVH.to_owned(),
            ivrow("GJB6_D13S1830", "chr13", 20223037, 20531806, DEL1),
            ivrow("CFTR_dele2_3", "chr7", 117498312, 117519392, &[]),
            ivrow(
                "HBB_exon3_del",
                "chr11",
                5225254,
                5225875,
                &[
                    ("status", "not assessed"),
                    ("copies", "."),
                    ("change", "."),
                    ("reason", "between_counts"),
                ],
            ),
            ivrow("HBB_619bp_del", "chr11", 5225388, 5226007, &[]),
            ivrow("HBD_HBB_Sicilian_del", "chr11", 5219877, 5233280, &[]),
            ivrow(
                "AZFa",
                "chrY",
                12537649,
                12920478,
                &[
                    ("status", "not applicable"),
                    ("copies", "."),
                    ("expected", "."),
                    ("change", "."),
                    ("reason", "no_y"),
                ],
            ),
        ]
        .concat(),
    );
    let b_iv = t.put(
        "B_cn_intervals.tsv",
        &[
            IVH.to_owned(),
            ivrow("GJB6_D13S1830", "chr13", 20223037, 20531806, &[]),
            ivrow("CFTR_dele2_3", "chr7", 117498312, 117519392, &[]),
            ivrow("HBB_exon3_del", "chr11", 5225254, 5225875, DEL1),
            ivrow("HBB_619bp_del", "chr11", 5225388, 5226007, DEL1),
            ivrow("HBD_HBB_Sicilian_del", "chr11", 5219877, 5233280, DEL1),
            ivrow(
                "AZFa",
                "chrY",
                12537649,
                12920478,
                &[("copies", "1"), ("expected", "1")],
            ),
            ivrow(
                "AZFb",
                "chrY",
                19702297,
                20593154,
                &[("copies", "1"), ("expected", "1")],
            ),
            ivrow(
                "AZFc_DAZ",
                "chrY",
                23129354,
                24907040,
                &[("copies", "2"), ("expected", "4"), ("change", "deletion")],
            ),
        ]
        .concat(),
    );
    // CNVpytor: no call over A's GJB6 deletion, a deletion over B's CFTRdele2,3 (absent by depth)
    let cnv_head = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
    let b_cnv = t.put(
        "B_cnvs.vcf",
        &format!("{cnv_head}chr7\t117498001\tCNV1\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=117520000;pytorP1=1e-05;pytorQ0=0.1\n"),
    );
    let a_cnv = t.put("A_cnvs.vcf", cnv_head);
    let out = t.path("cn");
    let (ca, cb) = (format!("A={a_hits}"), format!("B={b_hits}"));
    let (ia, ib) = (format!("A={a_iv}"), format!("B={b_iv}"));
    let (na, nb) = (format!("A={a_cnv}"), format!("B={b_cnv}"));
    let (rc, log) = og(
        "screen",
        &[
            "--pedigree",
            &ped,
            "--genes",
            &f.genes,
            "--clinvar",
            &ca,
            "--clinvar",
            &cb,
            "--cn-intervals",
            &ia,
            "--cn-intervals",
            &ib,
            "--cnvpytor",
            &na,
            "--cnvpytor",
            &nb,
            "--out-dir",
            &out,
        ],
    );
    assert_eq!(rc, 0, "{log}");
    let md = read(&format!("{out}/couple_A_B.md"));
    for p in ["A", "B"] {
        for n in [
            "GJB6-CRYL1 deletion (del(GJB6-D13S1830) or the nested del(GJB6-D13S1854); depth cannot tell them apart, a breakpoint test names the allele)",
            "CFTRdele2,3",
            "HBB exon 3 deletion",
            "HBB 619 bp deletion",
            "Sicilian (delta-beta)0 deletion",
        ] {
            let states = ["present", "absent", "not assessable"]
                .iter()
                .filter(|st| md.contains(&format!("- {p}, {n}: **{st}**")))
                .count();
            // B's three present HBB rows are one signal, not three alleles.
            let want = usize::from(
                !(p == "B" && n.contains("deletion") && !n.starts_with("GJB6-CRYL1 deletion")),
            );
            assert_eq!(states, want, "{p} {n}: one of the three states\n{md}");
        }
    }
    for want in [
        "- A, GJB6-CRYL1 deletion (del(GJB6-D13S1830) or the nested del(GJB6-D13S1854); depth cannot tell them apart, a breakpoint test names the allele): **present** (read depth, step 35: 1 of 2 copies)",
        "- A, HBB exon 3 deletion: **not assessable** (read depth, step 35: not assessed (between_counts))",
        "- B, CFTRdele2,3: **absent**",
        "- A, Sicilian (delta-beta)0 deletion: **absent** (read depth, step 35: 2 of 2 copies)",
        // where CNVpytor and the depth call disagree, both are printed
        "- A, GJB6-CRYL1 deletion (del(GJB6-D13S1830) or the nested del(GJB6-D13S1854); depth cannot tell them apart, a breakpoint test names the allele): **present** (read depth, step 35: 1 of 2 copies); CNVpytor (step 18) calls no deletion here",
        "- B, CFTRdele2,3: **absent** (read depth, step 35: 2 of 2 copies); CNVpytor (step 18) calls a deletion here",
        // three overlapping HBB rows present: one signal, the allele not
        // named; no CNVpytor note under two of its 1 kb bins, the 13.4 kb
        // Sicilian row gets it
        "- B, HBB deletion signal: **present** (read depth, step 35: HBB exon 3 deletion row, 1 of 2 copies; \
         HBB 619 bp deletion row, 1 of 2 copies; Sicilian (delta-beta)0 deletion row, 1 of 2 copies; these rows \
         overlap, so read depth does not say which deletion this is or whether there is more than one); \
         Sicilian (delta-beta)0 deletion: CNVpytor (step 18) calls no deletion here\n",
        // the male partner's AZF regions; the female's not applicable
        // two of four DAZ copies: a reduced count, not an AZFc deletion
        "- B, AZFc (DAZ copies; a complete AZFc deletion leaves none, gr/gr and b2/b3 leave two of four): **reduced** (read depth, step 35: 2 of 4 copies); a reduced DAZ count: possibly a partial AZFc deletion (gr/gr or b2/b3)",
        "- B, AZFa deletion: **absent** (read depth, step 35: 1 of 1 copies)",
        "- A, AZF regions: not applicable (no Y chromosome)",
    ] {
        assert!(md.contains(want), "{want}\n{md}");
    }
    // Only a present AZF deletion says what it means for the couple's sons,
    // not a reduced DAZ count (the unit test in cn.rs has the present one).
    assert!(!md.contains(", AZF: a Y chromosome deletion"), "{md}");
    assert!(!md.contains("- B, GJB6_D13S1830"));
    assert!(
        format!("{md}\n")
            .contains("- B, GJB6-CRYL1 deletion (del(GJB6-D13S1830) or the nested del(GJB6-D13S1854); depth cannot tell them apart, a breakpoint test names the allele): **absent** (read depth, step 35: 2 of 2 copies)\n")
    );
    assert!(!md.contains("- A, AZFa"));
    let nocn = t.path("nocn");
    let (rc, _) = og(
        "screen",
        &[
            "--pedigree",
            &ped,
            "--genes",
            &f.genes,
            "--clinvar",
            &ca,
            "--clinvar",
            &cb,
            "--out-dir",
            &nocn,
        ],
    );
    assert_eq!(rc, 0);
    assert!(!read(&format!("{nocn}/couple_A_B.md")).contains("Carrier deletion alleles"));
}

/// The male partner's AZFc row: no DAZ copy is the pattern of a complete
/// AZFc deletion; one to three copies is a reduced count, possibly a
/// partial deletion, never read as an AZFc deletion.
#[test]
fn an_azfc_row_tells_no_daz_copy_from_a_reduced_count() {
    let f = Fixture::new();
    let t = Dir::new("azfc");
    let ped = t.put("pedigree.tsv", PED);
    let hits = t.put("hits.vcf", &format!("{HEAD}{}", f.hit("NAGA", "0/1", 0)));
    let name = "AZFc (DAZ copies; a complete AZFc deletion leaves none, gr/gr and b2/b3 leave two of four)";
    for (copies, word, reading) in [
        (
            "0",
            "present",
            "no DAZ copy: the pattern of a complete AZFc deletion",
        ),
        (
            "1",
            "reduced",
            "a reduced DAZ count: possibly a partial AZFc deletion",
        ),
        (
            "3",
            "reduced",
            "a reduced DAZ count: possibly a partial AZFc deletion",
        ),
    ] {
        let iv = t.put(
            &format!("B_{copies}.tsv"),
            &[
                IVH.to_owned(),
                ivrow(
                    "AZFc_DAZ",
                    "chrY",
                    23129354,
                    24907040,
                    &[
                        ("copies", copies),
                        ("expected", "4"),
                        ("change", "deletion"),
                    ],
                ),
            ]
            .concat(),
        );
        let out = t.path(&format!("azfc{copies}"));
        let (ca, cb, ib) = (format!("A={hits}"), format!("B={hits}"), format!("B={iv}"));
        let (rc, log) = og(
            "screen",
            &[
                "--pedigree",
                &ped,
                "--genes",
                &f.genes,
                "--clinvar",
                &ca,
                "--clinvar",
                &cb,
                "--cn-intervals",
                &ib,
                "--out-dir",
                &out,
            ],
        );
        assert_eq!(rc, 0, "{log}");
        let md = read(&format!("{out}/couple_A_B.md"));
        let want = format!(
            "- B, {name}: **{word}** (read depth, step 35: {copies} of 4 copies); {reading}"
        );
        assert!(md.contains(&want), "{want}\n{md}");
        if copies != "0" {
            assert!(!md.contains("pattern of a complete AZFc deletion"), "{md}");
        }
    }
}

/// The shared-risk section of a couple report.
fn shared_head(md: &str) -> String {
    let after = md
        .split_once("## Shared findings in non-X-linked genes")
        .map_or(md, |(_, b)| b);
    after.split("## X-linked").next().unwrap().to_owned()
}

#[test]
fn read_depth_alleles_add_a_shared_risk() {
    let f = Fixture::new();
    let t = Dir::new("cn2");
    let ped2 = t.put(
        "ped2.tsv",
        "sample\tsex\tfather\tmother\tpartner\nC\tfemale\t.\t.\tD\nD\tmale\t.\t.\tC\n",
    );
    let c_hits = t.put("C.vcf", &format!("{HEAD}{}", f.hit("UGT1A1", "0/1", 0)));
    let d_hits = t.put("D.vcf", &format!("{HEAD}{}", f.hit("HBB", "0/1", 0)));
    let c_iv = t.put(
        "C_cn_intervals.tsv",
        &[
            IVH.to_owned(),
            ivrow("CFTR_dele2_3", "chr7", 117498312, 117519392, DEL1),
            ivrow("HBB_exon3_del", "chr11", 5225254, 5225875, DEL1),
        ]
        .concat(),
    );
    let d_iv = t.put(
        "D_cn_intervals.tsv",
        &[
            IVH.to_owned(),
            ivrow("CFTR_dele2_3", "chr7", 117498312, 117519392, DEL1),
        ]
        .concat(),
    );
    let screen2 = |genes: &str, d_vcf: &str, civ: &str, div: Option<&str>, name: &str| {
        let out = t.path(name);
        let (cc, cd, ic) = (
            format!("C={c_hits}"),
            format!("D={d_vcf}"),
            format!("C={civ}"),
        );
        let id = div.map(|d| format!("D={d}"));
        let mut args = vec![
            "--pedigree",
            &ped2,
            "--genes",
            genes,
            "--clinvar",
            &cc,
            "--clinvar",
            &cd,
            "--cn-intervals",
            &ic,
        ];
        if let Some(id) = &id {
            args.extend(["--cn-intervals", id]);
        }
        args.extend(["--out-dir", &out]);
        let (rc, log) = og("screen", &args);
        (
            rc,
            log,
            read(&format!("{out}/couple_C_D.md")),
            rows(&format!("{out}/couple_C_D.tsv")),
        )
    };
    let (rc, log, md, tab) = screen2(&f.genes, &d_hits, &c_iv, Some(&d_iv), "cn2");
    let head = shared_head(&md);
    assert_eq!(rc, 0, "{log}");
    assert!(!tab.iter().any(|r| r["result"] == "shared"));
    assert!(head.contains(
        "No listed non-X-linked gene has findings in both partners in the gene table. See the read-depth candidates below."
    ), "{head}");
    assert!(head.contains(
        "- **CFTR**: C: CFTRdele2,3 present (read depth, step 35: 1 of 2 copies); D: CFTRdele2,3 present (read depth, \
         step 35: 1 of 2 copies). Both partners may carry a change in CFTR"
    ), "{head}");
    assert!(head.contains(
        "- **HBB**: C: HBB exon 3 deletion present (read depth, step 35: 1 of 2 copies); D: "
    ));
    assert!(
        log.contains("possibly shared, from read depth: CFTR")
            && log.contains("possibly shared, from read depth: HBB")
    );
    let none_iv = t.put(
        "N_cn_intervals.tsv",
        &[
            IVH.to_owned(),
            ivrow("CFTR_dele2_3", "chr7", 117498312, 117519392, &[]),
        ]
        .concat(),
    );
    let (rc, log, md, _) = screen2(&f.genes, &d_hits, &none_iv, Some(&d_iv), "cn3");
    let head = shared_head(&md);
    assert_eq!(rc, 0);
    assert!(
        head.contains("No listed non-X-linked gene has findings in both partners.\n"),
        "red: {head}"
    );
    assert!(!head.contains("Possible shared risk") && !log.contains("possibly shared"));
    // DFNB1: one partner's del(GJB6-D13S1830) beside the other's GJB2 hit
    let g_hits = t.put("G.vcf", &format!("{HEAD}{}", f.hit("GJB2", "0/1", 0)));
    let g_iv = t.put(
        "G_cn_intervals.tsv",
        &[
            IVH.to_owned(),
            ivrow("GJB6_D13S1830", "chr13", 20223037, 20531806, DEL1),
        ]
        .concat(),
    );
    let (rc, log, md, _) = screen2(&f.genes, &g_hits, &g_iv, None, "cn4");
    let head = shared_head(&md);
    assert_eq!(rc, 0, "{log}");
    let dfnb1 = "- **GJB2/GJB6 (DFNB1)**: C: GJB6-CRYL1 deletion (del(GJB6-D13S1830) or the nested del(GJB6-D13S1854); depth cannot tell them apart, a breakpoint test names the allele) present (read depth, step 35: 1 of 2 copies); D: ";
    assert!(head.contains(dfnb1), "{head}");
    assert!(head.split_once("; D: ").unwrap().1.contains("GJB2"));
    // A carrier list without CFTR: CFTRdele2,3 in both is no shared risk; HBB still is
    let no_cftr = t.put(
        "no_cftr.tsv",
        &read(&f.genes)
            .lines()
            .filter(|l| !l.starts_with("CFTR\t"))
            .map(|l| format!("{l}\n"))
            .collect::<String>(),
    );
    let (rc, log, md, _) = screen2(&no_cftr, &d_hits, &c_iv, Some(&d_iv), "cn5");
    let head = shared_head(&md);
    assert_eq!(rc, 0, "{log}");
    assert!(!head.contains("**CFTR**"));
    assert!(head.contains("- **HBB**: C: HBB exon 3 deletion present"));
    assert!(!log.contains("possibly shared, from read depth: CFTR"));
    // Two overlapping HBB rows present: one HBB signal, its allele not named
    let c2_iv = t.put(
        "C2_cn_intervals.tsv",
        &[
            IVH.to_owned(),
            ivrow("HBB_exon3_del", "chr11", 5225254, 5225875, DEL1),
            ivrow("HBB_619bp_del", "chr11", 5225388, 5226007, DEL1),
        ]
        .concat(),
    );
    let (rc, log, md, _) = screen2(&f.genes, &d_hits, &c2_iv, Some(&d_iv), "cn6");
    let head = shared_head(&md);
    assert_eq!(rc, 0, "{log}");
    assert!(head.contains(
        "- **HBB**: C: HBB deletion signal present (read depth, step 35: HBB exon 3 deletion row, 1 of 2 copies; \
         HBB 619 bp deletion row, 1 of 2 copies; these rows overlap, so read depth does not say which deletion \
         this is or whether there is more than one); D: "
    ), "{head}");
    assert!(!head.contains("HBB 619 bp deletion present"), "{head}");
    assert!(md.contains("- C, HBB deletion signal: **present**"), "{md}");
    assert!(
        !md.contains("- C, HBB exon 3 deletion: **present**"),
        "{md}"
    );
}

/// The shared part of couple C and D's report: C has the read-depth deletion
/// `locus`, D the ClinVar `hits`.
/// The screen's log has to put the pair in the same class.
fn beside_a_deletion(f: &Fixture, t: &Dir, name: &str, locus: &str, hits: &str) -> String {
    let ped = t.put(
        "ped.tsv",
        "sample\tsex\tfather\tmother\tpartner\nC\tfemale\t.\t.\tD\nD\tmale\t.\t.\tC\n",
    );
    let c = t.put("C.vcf", &format!("{HEAD}{}", f.hit("UGT1A1", "0/1", 0)));
    let d = t.put(&format!("{name}.vcf"), &format!("{HEAD}{hits}"));
    let (chrom, start, end) = match locus {
        "GJB6_D13S1830" => ("chr13", 20_223_037, 20_531_806),
        "CFTR_dele2_3" => ("chr7", 117_496_938, 117_518_018),
        _ => ("chr11", 5_225_388, 5_226_007),
    };
    let iv = t.put(
        &format!("{name}.iv.tsv"),
        &[IVH.to_owned(), ivrow(locus, chrom, start, end, DEL1)].concat(),
    );
    let (cc, cd, ic) = (format!("C={c}"), format!("D={d}"), format!("C={iv}"));
    let out = t.path(name);
    let (rc, log) = og(
        "screen",
        &[
            "--pedigree",
            &ped,
            "--genes",
            &f.genes,
            "--clinvar",
            &cc,
            "--clinvar",
            &cd,
            "--cn-intervals",
            &ic,
            "--out-dir",
            &out,
        ],
    );
    assert_eq!(rc, 0, "{log}");
    let head = shared_head(&read(&format!("{out}/couple_C_D.md")));
    let held = head.contains("Condition-specific review");
    for (text, risk, review) in [
        (&head, "Possible shared risk from read depth", REVIEW),
        (
            &log,
            "  possibly shared, from read depth: ",
            "  for clinical review, from read depth: GJB2/GJB6 (DFNB1)\n",
        ),
    ] {
        assert_eq!(
            (text.contains(risk), text.contains(review)),
            (!held, held),
            "{text}"
        );
    }
    head
}

/// The heading of the held pairs.
const REVIEW: &str = "For clinical review, not counted as a possible shared risk";
/// The base text of a pair, and the one of a held pair.
const PAIR: &str = "the gene table does not count read-depth alleles, so a clinical test has to confirm them before \
                    the chance for a child can be given.";
const HELD: &str = "Condition-specific review: ClinVar lists the finding of D for a dominant condition, which one \
                    changed copy can cause, and not for the recessive hearing loss of the read-depth allele.";

const ARG75TRP_HELD: &str = "Condition-specific review: D has GJB2 p.Arg75Trp, which ClinVar lists for dominant and \
                             recessive conditions: one changed copy of it can cause hearing loss with a skin condition.";

const ARG75TRP_BESIDE: &str = "Separately, D has GJB2 p.Arg75Trp, which ClinVar lists for dominant and recessive \
                               conditions: one changed copy of it can cause hearing loss with a skin condition, so \
                               that change needs a clinical review of its own.";

/// A heterozygous hit with ClinVar's condition fields.
fn named(f: &Fixture, gene: &str, off: i64, clndn: &str, ids: &str) -> String {
    f.hit(gene, "0/1", off).replace(
        ";CLNSIG=",
        &format!(";CLNDN={clndn};CLNDISDB={ids};CLNSIG="),
    )
}

#[test]
fn a_dominant_skin_finding_is_no_dfnb1_pair_with_the_deletion() {
    // The GJB6-CRYL1 deletion is a recessive DFNB1 allele. One changed copy
    // of GJB2 or GJB6 causes these skin conditions.
    let f = Fixture::new();
    let t = Dir::new("cn-dominant");
    let kid = "Autosomal_dominant_keratitis-ichthyosis-hearing_loss_syndrome";
    for (i, (gene, clndn, ids)) in [
        ("GJB2", "Keratitis-ichthyosis-deafness_syndrome", "."),
        ("GJB2", kid, "MONDO:MONDO:0007850,OMIM:148210"),
        ("GJB2", "A_name_of_a_later_release", "OMIM:148210"),
        ("GJB2", "Ichthyosis,_hystrix-like,_with_hearing_loss", "."),
        ("GJB2", "Mutilating_keratoderma", "."),
        ("GJB2", "Palmoplantar_keratoderma-deafness_syndrome", "."),
        (
            "GJB2",
            "Knuckle_pads,_deafness_AND_leukonychia_syndrome",
            ".",
        ),
        ("GJB6", "Hidrotic_ectodermal_dysplasia_syndrome", "."),
    ]
    .into_iter()
    .enumerate()
    {
        let head = beside_a_deletion(
            &f,
            &t,
            &format!("held{i}"),
            "GJB6_D13S1830",
            &named(&f, gene, 0, clndn, ids),
        );
        assert!(
            head.contains("- **GJB2/GJB6 (DFNB1)**: C: GJB6-CRYL1 deletion")
                && head.contains(HELD)
                && !head.contains("Both partners may carry a change in"),
            "{clndn}: {head}"
        );
    }
    // GJB2 p.Arg75Trp holds the pair whatever ClinVar names for it, one name
    // or several, and however the file names the allele.
    let keratoderma = "Palmoplantar_keratoderma-deafness_syndrome";
    let arg75trp = |id: &str, clndn: &str| {
        format!(
            "chr13\t20189359\t{id}\tG\tA\t.\tPASS\tGENEINFO=GJB2:2706;CLNDN={clndn};\
             CLNDISDB=OMIM:148350;CLNSIG=Pathogenic;\
             CLNREVSTAT=criteria_provided,_multiple_submitters,_no_conflicts\tGT:GQ:DP\t0/1:60:30\n"
        )
    };
    let dfnb1a = "Autosomal_recessive_nonsyndromic_hearing_loss_1A";
    let mixed = format!("{keratoderma}|{dfnb1a}");
    let elsewhere = |hit: String| {
        hit.replace("\t20189359\t", "\t20189400\t")
            .replace("OMIM:148350", "OMIM:220290")
    };
    for (i, hits) in [
        arg75trp("17011", keratoderma),
        arg75trp(".", keratoderma),
        arg75trp("17011", dfnb1a).replace("OMIM:148350", "OMIM:220290"),
        arg75trp(".", &mixed).replace("OMIM:148350", "OMIM:148350|OMIM:220290"),
        arg75trp(".", "not_provided"),
        arg75trp(".", dfnb1a).replace("chr13\t", "NC_000013.11\t"),
        elsewhere(arg75trp("rs104894402", dfnb1a)),
        elsewhere(arg75trp(".", dfnb1a)).replace(";CLNDN=", ";RS=104894402;CLNDN="),
        elsewhere(arg75trp(".", dfnb1a)).replace(";CLNDN=", ";CLNHGVS=NM_004004.6:c.223C>T;CLNDN="),
    ]
    .into_iter()
    .enumerate()
    {
        let head = beside_a_deletion(&f, &t, &format!("r75w{i}"), "GJB6_D13S1830", &hits);
        assert!(
            head.contains(ARG75TRP_HELD) && !head.contains("Both partners may carry a change in"),
            "{hits}: {head}"
        );
    }
    let other = elsewhere(arg75trp(".", dfnb1a));
    let head = beside_a_deletion(&f, &t, "not-r75w", "GJB6_D13S1830", &other);
    assert!(head.contains(PAIR) && !head.contains("Arg75Trp"), "{head}");
    // Beside a recessive allele of the same partner, the pair is a risk, and
    // what one changed copy of p.Arg75Trp can do still stands.
    for (name, beside) in [
        ("r75w-and-other", arg75trp(".", dfnb1a) + &other),
        (
            "other-and-r75w",
            other.clone() + &arg75trp(".", keratoderma),
        ),
    ] {
        let head = beside_a_deletion(&f, &t, name, "GJB6_D13S1830", &beside);
        assert!(head.contains(PAIR), "{name}: {head}");
        assert!(head.contains(ARG75TRP_BESIDE), "{name}: {head}");
    }
    // Two findings of one partner, both named for a skin condition.
    let two = [
        named(&f, "GJB2", 0, kid, "."),
        named(&f, "GJB2", 1, "Mutilating_keratoderma", "."),
    ]
    .concat();
    let head = beside_a_deletion(&f, &t, "held-two", "GJB6_D13S1830", &two);
    assert!(head.contains(HELD) && !head.contains(PAIR), "{head}");
}

#[test]
fn any_other_finding_beside_a_deletion_keeps_the_warning() {
    // Hb S or a beta-thalassaemia variant with an HBB deletion, and a DFNB1
    // or cystic fibrosis allele with a deletion of its gene, are a real risk
    // of disease. So is a finding whose name is missing or not known here.
    let f = Fixture::new();
    let t = Dir::new("cn-warning");
    let kid = "Keratitis-ichthyosis-deafness_syndrome";
    let one = |gene: &str, clndn: &str| named(&f, gene, 0, clndn, ".");
    let gjb6 = "GJB6_D13S1830";
    let hbb = "HBB_619bp_del";
    let cftr = "CFTR_dele2_3";
    for (i, (label, locus, hits)) in [
        (
            "GJB2/GJB6 (DFNB1)",
            gjb6,
            one("GJB2", "Deafness,_autosomal_recessive_1A"),
        ),
        (
            "GJB2/GJB6 (DFNB1)",
            gjb6,
            one("GJB2", "Autosomal_recessive_nonsyndromic_hearing_loss_1A"),
        ),
        (
            "GJB2/GJB6 (DFNB1)",
            gjb6,
            one("GJB2", "GJB2-related_disorder"),
        ),
        (
            "GJB2/GJB6 (DFNB1)",
            gjb6,
            one("GJB2", "Autosomal_dominant_nonsyndromic_hearing_loss_3A"),
        ),
        ("GJB2/GJB6 (DFNB1)", gjb6, one("GJB2", "not_provided")),
        ("GJB2/GJB6 (DFNB1)", gjb6, one("GJB2", "not_specified")),
        ("GJB2/GJB6 (DFNB1)", gjb6, f.hit("GJB2", "0/1", 0)),
        // A record that names a skin condition and DFNB1A.
        (
            "GJB2/GJB6 (DFNB1)",
            gjb6,
            named(
                &f,
                "GJB2",
                0,
                &format!("{kid}|Deafness,_autosomal_recessive_1A"),
                "OMIM:148210|OMIM:220290",
            ),
        ),
        // One of the partner's two findings is a DFNB1 allele, or has no name.
        (
            "GJB2/GJB6 (DFNB1)",
            gjb6,
            [
                one("GJB2", kid),
                named(&f, "GJB2", 1, "Deafness,_autosomal_recessive_1A", "."),
            ]
            .concat(),
        ),
        (
            "GJB2/GJB6 (DFNB1)",
            gjb6,
            [one("GJB2", kid), f.hit("GJB2", "0/1", 1)].concat(),
        ),
        ("HBB", hbb, one("HBB", "Hb_SS_disease")),
        ("HBB", hbb, one("HBB", "beta_Thalassemia")),
        ("HBB", hbb, f.hit("HBB", "0/1", 0)),
        ("CFTR", cftr, one("CFTR", "Cystic_fibrosis")),
        ("CFTR", cftr, one("CFTR", "CFTR-related_disorder")),
        ("CFTR", cftr, f.hit("CFTR", "0/1", 0)),
    ]
    .into_iter()
    .enumerate()
    {
        let head = beside_a_deletion(&f, &t, &format!("kept{i}"), locus, &hits);
        assert!(
            head.contains(&format!(
                "Both partners may carry a change in {label}: {PAIR}"
            )) && !head.contains("Condition-specific review: ClinVar"),
            "{label} {hits}: {head}"
        );
    }
}

#[test]
fn a_half_call_is_one_copy() {
    let f = Fixture::new();
    let t = Dir::new("half");
    let half = f
        .hit("CFTR", "./1", 0)
        .replace(";CLNSIG=", ";CLNDN=Cystic_fibrosis;CLNSIG=");
    let v = t.put("half.vcf", &format!("{HEAD}{half}"));
    let none = t.put("none.vcf", HEAD);
    let ped = t.put("pedigree.tsv", PED);
    let (ca, cb) = (format!("A={v}"), format!("B={none}"));
    let out = t.path("out");
    let (rc, log) = og(
        "screen",
        &[
            "--pedigree",
            &ped,
            "--genes",
            &f.genes,
            "--par-bed",
            &f.par,
            "--clinvar",
            &ca,
            "--clinvar",
            &cb,
            "--out-dir",
            &out,
        ],
    );
    assert_eq!(rc, 0, "{log}");
    let r = by_gene(&format!("{out}/couple_A_B.tsv"));
    let fa = cell(&r, "CFTR", "findings_a");
    assert!(
        fa.contains(" one copy, other copy not called ref (./1), "),
        "{fa}"
    );
    // Both findings remain visible, with unresolved genotype evidence.
    let both = format!("B={v}");
    let out2 = t.path("out2");
    og(
        "screen",
        &[
            "--pedigree",
            &ped,
            "--genes",
            &f.genes,
            "--clinvar",
            &ca,
            "--clinvar",
            &both,
            "--out-dir",
            &out2,
        ],
    );
    let r = by_gene(&format!("{out2}/couple_A_B.tsv"));
    assert_eq!(
        cell(&r, "CFTR", "offspring_risk"),
        "condition-specific review"
    );
    assert_eq!(cell(&r, "CFTR", "genotype_model"), ".");
    let diploid = t.put(
        "diploid.vcf",
        &format!("{HEAD}{}", half.replace("./1", "0/1")),
    );
    let control_a = format!("A={diploid}");
    let control_b = format!("B={diploid}");
    let (rc, log) = og(
        "screen",
        &[
            "--pedigree",
            &ped,
            "--genes",
            &f.genes,
            "--clinvar",
            &control_a,
            "--clinvar",
            &control_b,
            "--out-dir",
            &out2,
        ],
    );
    assert_eq!(rc, 0, "{log}");
    let r = by_gene(&format!("{out2}/couple_A_B.tsv"));
    assert_eq!(cell(&r, "CFTR", "genotype_model"), "ar_het_cross");
}

/// A partner whose own genotype is that of the condition is not a
/// carrier: a supported change on both copies of a recessive gene, the two
/// halves of one split 1/2 call, or a man's change in an X-linked recessive
/// gene. The explanation says so; a single het reads as before.
#[test]
fn a_partner_s_own_biallelic_or_hemizygous_genotype() {
    let f = Fixture::new();
    let t = Dir::new("own-genotype");
    let ped = t.put("pedigree.tsv", PED);
    let cf = |gt: &str| {
        f.hit("CFTR", gt, 0)
            .replace(";CLNSIG=", ";CLNDN=Cystic_fibrosis;CLNSIG=")
    };
    let screen = |name: &str, a: &str, b: &str| {
        let va = t.put(&format!("{name}_A.vcf"), &format!("{HEAD}{a}"));
        let vb = t.put(&format!("{name}_B.vcf"), &format!("{HEAD}{b}"));
        let out = t.path(name);
        let (ca, cb) = (format!("A={va}"), format!("B={vb}"));
        let (rc, log) = og(
            "screen",
            &[
                "--pedigree",
                &ped,
                "--genes",
                &f.genes,
                "--par-bed",
                &f.par,
                "--clinvar",
                &ca,
                "--clinvar",
                &cb,
                "--out-dir",
                &out,
            ],
        );
        assert_eq!(rc, 0, "{log}");
        by_gene(&format!("{out}/couple_A_B.tsv"))
    };
    // Homozygous in a recessive gene, the other partner without a finding.
    let r = screen("hom", &cf("1/1"), "");
    let why = cell(&r, "CFTR", "explanation");
    assert!(
        why.contains(
            "A has it on both copies of CFTR. This is the genotype of Cystic fibrosis itself in A, \
             not a carrier state; a genetics professional should assess A. Every child inherits a changed copy."
        ),
        "{why}"
    );
    // A single het reads as before.
    let r = screen("het", &cf("0/1"), "");
    assert_eq!(
        cell(&r, "CFTR", "explanation"),
        "A has a finding for Cystic fibrosis. A recessive assessment also depends on what the other \
         partner carries and what this screen can detect."
    );
    // Homozygous beside the other partner's het: the model, then A's own genotype.
    let r = screen("hom-het", &cf("1/1"), &cf("0/1"));
    let why = cell(&r, "CFTR", "explanation");
    assert!(
        why.contains("A has the change on both copies of CFTR. This is the genotype of Cystic fibrosis itself in A")
            && !why.contains("itself in B"),
        "{why}"
    );
    // The two halves step 06 makes of one 1/2 record: one change on each copy.
    let (cf_chr, cf_pos) = f.mid("CFTR", 0);
    let first = cf("1/.").replace(
        ";CLNSIG=",
        &format!(";PGP_SPLIT_FROM={cf_chr}|{cf_pos}|A|G,T|1;CLNSIG="),
    );
    let second = cf("./1").replace("\tA\tG\t", "\tA\tT\t").replace(
        ";CLNSIG=",
        &format!(";PGP_SPLIT_FROM={cf_chr}|{cf_pos}|A|G,T|2;CLNSIG="),
    );
    let r = screen("split", &format!("{first}{second}"), "");
    let why = cell(&r, "CFTR", "explanation");
    assert!(
        !why.contains("may require phasing")
            && why.contains("A has two different changes at one site in CFTR, one on each copy")
            && why.contains(
                "This is the genotype of Cystic fibrosis itself in A, not a carrier state"
            )
            && why.contains("Every child inherits one of the two changes."),
        "{why}"
    );
    // Halves at two sites prove no phase.
    let apart = f
        .hit("CFTR", "./1", 40)
        .replace(";CLNSIG=", ";CLNDN=Cystic_fibrosis;CLNSIG=");
    let r = screen("apart", &format!("{first}{apart}"), "");
    let why = cell(&r, "CFTR", "explanation");
    assert!(
        why.contains("may require phasing") && !why.contains("not a carrier state"),
        "{why}"
    );
    // A man's change in an X-linked recessive gene.
    let r = screen("xl", "", &f.hit("DMD", "1", 0));
    assert_eq!(
        cell(&r, "DMD", "offspring_risk"),
        "B: every daughter inherits"
    );
    let why = cell(&r, "DMD", "explanation");
    assert!(
        why.contains("Every daughter inherits it.")
            && why.contains(
                "itself in B, not a carrier state; a genetics professional should assess B."
            ),
        "{why}"
    );
}

/// Two complementary half-calls at one site prove separate copies only when
/// step 06 recorded the same original multiallelic variant (`PGP_SPLIT_FROM`)
/// on both halves; and the condition-genotype assessment also requires
/// compatible condition evidence on both halves.
#[test]
fn split_pair_requires_matching_provenance_and_compatible_condition() {
    let f = Fixture::new();
    let t = Dir::new("split-provenance-condition");
    let ped = t.put("pedigree.tsv", PED);
    let screen = |name: &str, a: &str| {
        let va = t.put(&format!("{name}_A.vcf"), &format!("{HEAD}{a}"));
        let vb = t.put(&format!("{name}_B.vcf"), HEAD);
        let out = t.path(name);
        let (ca, cb) = (format!("A={va}"), format!("B={vb}"));
        let (rc, log) = og(
            "screen",
            &[
                "--pedigree",
                &ped,
                "--genes",
                &f.genes,
                "--par-bed",
                &f.par,
                "--clinvar",
                &ca,
                "--clinvar",
                &cb,
                "--out-dir",
                &out,
            ],
        );
        assert_eq!(rc, 0, "{log}");
        by_gene(&format!("{out}/couple_A_B.tsv"))
    };
    let cf_cond = |gt: &str| {
        f.hit("CFTR", gt, 0)
            .replace(";CLNSIG=", ";CLNDN=Cystic_fibrosis;CLNSIG=")
    };
    // 1. Complementary half-calls at one site without PGP_SPLIT_FROM: no phase proof.
    let no_prov_a = cf_cond("1/.");
    let no_prov_b = cf_cond("./1").replace("\tA\tG\t", "\tA\tT\t");
    let r = screen("no-prov", &format!("{no_prov_a}{no_prov_b}"));
    let why = cell(&r, "CFTR", "explanation");
    assert!(
        why.contains("may require phasing")
            && !why.contains("one on each copy")
            && !why.contains("not a carrier state"),
        "missing provenance must keep phasing warning: {why}"
    );
    // 2. Complementary half-calls at one site from two different multiallelic records.
    let diff_a = no_prov_a.replace(";CLNSIG=", ";PGP_SPLIT_FROM=chr7|117559593|A|G,C|1;CLNSIG=");
    let diff_b = no_prov_b.replace(
        ";CLNSIG=",
        ";PGP_SPLIT_FROM=chr7|117559593|AT|A,AC|2;CLNSIG=",
    );
    let r = screen("diff-prov", &format!("{diff_a}{diff_b}"));
    let why = cell(&r, "CFTR", "explanation");
    assert!(
        why.contains("may require phasing")
            && !why.contains("one on each copy")
            && !why.contains("not a carrier state"),
        "mismatched provenance must keep phasing warning: {why}"
    );
    // 3. Genuine split pair with missing CLNDN/CLNDISDB: split-allele note, no own_genotype.
    let (cf_chr, cf_pos) = f.mid("CFTR", 0);
    let no_cond_a = f.hit("CFTR", "1/.", 0).replace(
        ";CLNSIG=",
        &format!(";PGP_SPLIT_FROM={cf_chr}|{cf_pos}|A|G,T|1;CLNSIG="),
    );
    let no_cond_b = f
        .hit("CFTR", "./1", 0)
        .replace("\tA\tG\t", "\tA\tT\t")
        .replace(
            ";CLNSIG=",
            &format!(";PGP_SPLIT_FROM={cf_chr}|{cf_pos}|A|G,T|2;CLNSIG="),
        );
    let r = screen("no-cond", &format!("{no_cond_a}{no_cond_b}"));
    let why = cell(&r, "CFTR", "explanation");
    assert!(
        !why.contains("may require phasing")
            && why.contains("one on each copy")
            && !why.contains("not a carrier state")
            && !why.contains("Every child inherits one of the two changes."),
        "missing condition must omit own_genotype: {why}"
    );
    // 4. Genuine split pair with incompatible condition on one half: no own_genotype.
    let compat_a = no_cond_a.replace(";CLNSIG=", ";CLNDN=Cystic_fibrosis;CLNSIG=");
    let incompat_b = no_cond_b.replace(
        ";CLNSIG=",
        ";CLNDN=Congenital_bilateral_absence_of_vas_deferens;CLNSIG=",
    );
    let r = screen("incompat-cond", &format!("{compat_a}{incompat_b}"));
    let why = cell(&r, "CFTR", "explanation");
    assert!(
        !why.contains("may require phasing")
            && why.contains("one on each copy")
            && !why.contains("not a carrier state"),
        "incompatible condition must omit own_genotype: {why}"
    );
    // 5. Genuine split pair with matching provenance and compatible condition: full own_genotype.
    let compat_b = no_cond_b.replace(";CLNSIG=", ";CLNDN=Cystic_fibrosis;CLNSIG=");
    let r = screen("valid-split", &format!("{compat_a}{compat_b}"));
    let why = cell(&r, "CFTR", "explanation");
    assert!(
        !why.contains("may require phasing")
            && why.contains("one on each copy")
            && why.contains(
                "This is the genotype of Cystic fibrosis itself in A, not a carrier state"
            )
            && why.contains("Every child inherits one of the two changes."),
        "valid split pair should assert own_genotype: {why}"
    );
}

/// A matching split pair whose sample FT failed still explains split provenance
/// without asserting the condition genotype or transmission.
#[test]
fn split_pair_with_failed_sample_ft_withholds_condition_genotype() {
    let f = Fixture::new();
    let t = Dir::new("split-failed-ft");
    let ped = t.put("pedigree.tsv", PED);
    let screen = |name: &str, a: &str| {
        let va = t.put(&format!("{name}_A.vcf"), &format!("{HEAD}{a}"));
        let vb = t.put(&format!("{name}_B.vcf"), HEAD);
        let out = t.path(name);
        let (ca, cb) = (format!("A={va}"), format!("B={vb}"));
        let (rc, log) = og(
            "screen",
            &[
                "--pedigree",
                &ped,
                "--genes",
                &f.genes,
                "--par-bed",
                &f.par,
                "--clinvar",
                &ca,
                "--clinvar",
                &cb,
                "--out-dir",
                &out,
            ],
        );
        assert_eq!(rc, 0, "{log}");
        by_gene(&format!("{out}/couple_A_B.tsv"))
    };
    let (cf_chr, cf_pos) = f.mid("CFTR", 0);
    let half = |gt: &str, alt: &str, idx: u8, ft: &str| {
        f.hit("CFTR", gt, 0)
            .replace("\tA\tG\t", &format!("\tA\t{alt}\t"))
            .replace(
                ";CLNSIG=",
                &format!(
                    ";CLNDN=Cystic_fibrosis;PGP_SPLIT_FROM={cf_chr}|{cf_pos}|A|G,T|{idx};CLNSIG="
                ),
            )
            .replace("GT:GQ:DP", "GT:GQ:DP:FT")
            .replace(&format!("{gt}:60:30"), &format!("{gt}:60:30:{ft}"))
    };
    // Control: PASS FT keeps both the split-provenance note and own_genotype.
    let pass = screen(
        "pass-ft",
        &format!(
            "{}{}",
            half("1/.", "G", 1, "PASS"),
            half("./1", "T", 2, "PASS")
        ),
    );
    let pass_why = cell(&pass, "CFTR", "explanation");
    assert!(
        !pass_why.contains("may require phasing")
            && pass_why.contains("one on each copy")
            && pass_why.contains("not a carrier state")
            && pass_why.contains("Every child inherits one of the two changes."),
        "{pass_why}"
    );
    // Failed sample FT on one half: keep split-provenance note, withhold own_genotype.
    let fail = screen(
        "fail-ft",
        &format!(
            "{}{}",
            half("1/.", "G", 1, "LowQual"),
            half("./1", "T", 2, "PASS")
        ),
    );
    let fail_why = cell(&fail, "CFTR", "explanation");
    assert!(
        !fail_why.contains("may require phasing")
            && fail_why.contains("one on each copy")
            && !fail_why.contains("not a carrier state")
            && !fail_why.contains("Every child inherits one of the two changes."),
        "failed sample FT must withhold condition genotype and transmission: {fail_why}"
    );
}

/// Each partner's own supported genotype explanation is evaluated independently
/// of whether the other partner's finding is low-confidence or for another condition.
#[test]
fn partner_own_genotype_survives_other_partner_unsupported_finding() {
    let f = Fixture::new();
    let t = Dir::new("partner-own-independent");
    let ped = t.put("pedigree.tsv", PED);
    let screen = |name: &str, a: &str, b: &str| {
        let va = t.put(&format!("{name}_A.vcf"), &format!("{HEAD}{a}"));
        let vb = t.put(&format!("{name}_B.vcf"), &format!("{HEAD}{b}"));
        let out = t.path(name);
        let (ca, cb) = (format!("A={va}"), format!("B={vb}"));
        let (rc, log) = og(
            "screen",
            &[
                "--pedigree",
                &ped,
                "--genes",
                &f.genes,
                "--par-bed",
                &f.par,
                "--clinvar",
                &ca,
                "--clinvar",
                &cb,
                "--out-dir",
                &out,
            ],
        );
        assert_eq!(rc, 0, "{log}");
        by_gene(&format!("{out}/couple_A_B.tsv"))
    };
    let cf = |gt: &str| {
        f.hit("CFTR", gt, 0)
            .replace(";CLNSIG=", ";CLNDN=Cystic_fibrosis;CLNSIG=")
    };
    // 1. AR: A has a supported homozygous CFTR call; B has a low-confidence heterozygous one.
    let cf_low = cf("0/1").replace("0/1:60:30", "0/1:10:5");
    let r = screen("ar-low", &cf("1/1"), &cf_low);
    assert_eq!(
        cell(&r, "CFTR", "offspring_risk"),
        "condition-specific review"
    );
    let why = cell(&r, "CFTR", "explanation");
    assert!(
        why.contains("This is the genotype of Cystic fibrosis itself in A, not a carrier state; a genetics professional should assess A.")
            && why.contains("Every child inherits a changed copy.")
            && !why.contains("itself in B"),
        "{why}"
    );
    // 2. AR: A has a supported homozygous CFTR call; B has a heterozygous one for another condition.
    let cf_other = f.hit("CFTR", "0/1", 10).replace(
        ";CLNSIG=",
        ";CLNDN=Congenital_bilateral_absence_of_vas_deferens;CLNSIG=",
    );
    let r = screen("ar-other", &cf("1/1"), &cf_other);
    assert_eq!(
        cell(&r, "CFTR", "offspring_risk"),
        "condition-specific review"
    );
    let why = cell(&r, "CFTR", "explanation");
    assert!(
        why.contains("This is the genotype of Cystic fibrosis itself in A, not a carrier state; a genetics professional should assess A.")
            && why.contains("Every child inherits a changed copy.")
            && !why.contains("itself in B"),
        "{why}"
    );
    // 3. XLR male: B (male) has supported DMD 1; A (female) has low-confidence DMD 0/1.
    let dmd_low = f.hit("DMD", "0/1", 0).replace("0/1:60:30", "0/1:10:5");
    let r = screen("xlr-male-low", &dmd_low, &f.hit("DMD", "1", 0));
    assert_eq!(
        cell(&r, "DMD", "offspring_risk"),
        "condition-specific review"
    );
    let why = cell(&r, "DMD", "explanation");
    assert!(
        why.contains("itself in B, not a carrier state; a genetics professional should assess B.")
            && why.contains("Every daughter inherits it.")
            && !why.contains("itself in A"),
        "{why}"
    );
    // 4. XLR homozygous female: A (female) has supported DMD 1/1; B (male) has DMD 1 for another condition.
    let dmd_other = f.hit("DMD", "1", 10).replace(
        ";CLNDN=Duchenne_and_Becker_muscular_dystrophy",
        ";CLNDN=Dilated_cardiomyopathy",
    );
    let r = screen("xlr-fem-other", &f.hit("DMD", "1/1", 0), &dmd_other);
    assert_eq!(
        cell(&r, "DMD", "offspring_risk"),
        "condition-specific review"
    );
    let why = cell(&r, "DMD", "explanation");
    assert!(
        why.contains("itself in A, not a carrier state; a genetics professional should assess A.")
            && why.contains("Every child inherits a change.")
            && !why.contains("itself in B"),
        "{why}"
    );
}

/// A hit step 06's cDNA read check flagged stays visible, marked, and is
/// kept out of the transmission model; the same hit, not flagged, is
/// modelled.
#[test]
fn a_cdna_flagged_hit_is_shown_but_not_modelled() {
    let f = Fixture::new();
    let t = Dir::new("cdna");
    let hit = f
        .hit("CFTR", "0/1", 0)
        .replace(";CLNSIG=", ";CLNDN=Cystic_fibrosis;CLNSIG=");
    let (chrom, pos) = f.mid("CFTR", 0);
    let v = t.put("hit.vcf", &format!("{HEAD}{hit}"));
    let ped = t.put("pedigree.tsv", PED);
    let check = |verdict: &str| {
        format!(
            "chrom\tpos\tref\talt\talt_reads\talt_clipped\tref_reads\tref_clipped\tcdna_check\tcdna_note\tconstruct_site\n\
             {chrom}\t{pos}\tA\tG\t9\t9\t6\t0\t{verdict}\t.\t\n"
        )
    };
    let flagged = t.put("flagged.tsv", &check("flagged"));
    let clear = t.put("clear.tsv", &check("clear"));
    let screen_with = |name: &str, b_vcf: &str, b_check: &str| {
        let out = t.path(name);
        let (a, b) = (format!("A={v}"), format!("B={b_vcf}"));
        let (ca, cb) = (format!("A={clear}"), format!("B={b_check}"));
        let (rc, log) = og(
            "screen",
            &[
                "--pedigree",
                &ped,
                "--genes",
                &f.genes,
                "--par-bed",
                &f.par,
                "--clinvar",
                &a,
                "--clinvar",
                &b,
                "--cdna",
                &ca,
                "--cdna",
                &cb,
                "--out-dir",
                &out,
            ],
        );
        assert_eq!(rc, 0, "{log}");
        (
            by_gene(&format!("{out}/couple_A_B.tsv")),
            read(&format!("{out}/couple_A_B.md")),
        )
    };
    let screen = |name: &str, b_check: &str| screen_with(name, &v, b_check);
    let (r, md) = screen("flagged", &flagged);
    assert!(
        cell(&r, "CFTR", "findings_b").contains("flagged by step 06's cDNA read check"),
        "{r:?}"
    );
    assert!(!cell(&r, "CFTR", "findings_a").contains("cDNA"));
    assert_eq!(cell(&r, "CFTR", "genotype_model"), ".");
    assert_eq!(
        cell(&r, "CFTR", "offspring_risk"),
        "condition-specific review"
    );
    assert!(
        md.contains("ClinVar hits of B: 1 flagged by step 06's cDNA read check"),
        "{md}"
    );
    let (r, _) = screen("clear", &clear);
    assert_eq!(cell(&r, "CFTR", "genotype_model"), "ar_het_cross");
    // The same flagged hit with no GQ or DP is set aside for its call
    // evidence; the set-aside line keeps the cDNA flag, and the count
    // still names it.
    let bare = t.put(
        "bare.vcf",
        &format!("{HEAD}{}", hit.replace("GT:GQ:DP\t0/1:60:30", "GT\t0/1")),
    );
    let (_, md) = screen_with("bare", &bare, &flagged);
    let aside = md
        .lines()
        .find(|l| l.contains("Set aside for B"))
        .unwrap_or_else(|| panic!("{md}"));
    assert!(
        aside.contains("flagged by step 06's cDNA read check"),
        "{md}"
    );
    assert!(
        md.contains("ClinVar hits of B: 1 flagged by step 06's cDNA read check"),
        "{md}"
    );
}

/// Both partners carry one CFTR hit; `check` gives the cDNA read check of a
/// partner's hit, or `None` for a run without the table. The couple row, the
/// report and what the step prints.
fn cftr_couple(name: &str, checks: [Option<&str>; 2]) -> (HashMap<String, String>, String, String) {
    cftr_couple_with(name, ["0/1", "0/1"], checks)
}

/// [`cftr_couple`] with the genotype of each partner.
fn cftr_couple_with(
    name: &str,
    gts: [&str; 2],
    checks: [Option<&str>; 2],
) -> (HashMap<String, String>, String, String) {
    let f = Fixture::new();
    let t = Dir::new(&format!("cdna-{name}"));
    let vcfs = gts.map(|gt| {
        t.put(
            &format!("hit-{}.vcf", gt.replace('/', "")),
            &format!(
                "{HEAD}{}",
                f.hit("CFTR", gt, 0)
                    .replace(";CLNSIG=", ";CLNDN=Cystic_fibrosis;CLNSIG=")
            ),
        )
    });
    let ped = t.put("pedigree.tsv", PED);
    let out = t.path("out");
    let mut args: Vec<String> = [
        "--pedigree",
        &ped,
        "--genes",
        &f.genes,
        "--par-bed",
        &f.par,
        "--out-dir",
        &out,
    ]
    .map(str::to_owned)
    .to_vec();
    for ((who, v), check) in ["A", "B"].into_iter().zip(&vcfs).zip(checks) {
        args.extend(["--clinvar".to_owned(), format!("{who}={v}")]);
        if let Some(text) = check {
            let p = t.put(&format!("{who}.cdna.tsv"), text);
            // "broken gzip": a file that opens and cannot be read.
            if text == "broken gzip" {
                std::fs::write(&p, b"\x1f\x8b\x08\x00broken").unwrap();
            }
            args.extend(["--cdna".to_owned(), format!("{who}={p}")]);
        }
    }
    let args: Vec<&str> = args.iter().map(String::as_str).collect();
    let (rc, log) = common::og_as_given("screen", &args);
    assert_eq!(rc, 0, "{name}: {log}");
    let mut rows = by_gene(&format!("{out}/couple_A_B.tsv"));
    (
        rows.remove("CFTR").expect("the hit stays in the table"),
        read(&format!("{out}/couple_A_B.md")),
        log,
    )
}

/// A cDNA read check of the CFTR hit: its `cdna_check` and `cdna_note`.
fn cftr_check(state: &str, note: &str) -> String {
    let (chrom, pos) = Fixture::new().mid("CFTR", 0);
    format!(
        "{}{chrom}\t{pos}\tA\tG\t9\t0\t9\t0\t{state}\t{note}\t\n",
        common::CDNA_HEAD
    )
}

const PLAIN_CHANCE: &str = "1 in 4 inherit both changes (conditional)";

/// Only an explicit `clear` row is a checked hit. Any other state keeps the
/// chance as a conditional one, with whose hit was not checked and why in the
/// same cell, and never draws the two-carrier picture.
#[test]
fn a_hit_the_cdna_check_did_not_check_keeps_only_a_conditional_chance() {
    let clear = cftr_check("clear", "");
    let row = clear.strip_prefix(common::CDNA_HEAD).unwrap().to_owned();
    let cut = row.split('\t').take(9).collect::<Vec<_>>().join("\t");
    for (name, table, why) in [
        (
            "row",
            Some(cftr_check(
                "not_checked",
                "fewer than 3 reads carry the alt allele",
            )),
            "fewer than 3 reads carry the alt allele",
        ),
        (
            "no-bam-bash",
            Some(cftr_check(
                "not_checked",
                "no BAM (aligned/B_sorted.bam with its .bai)",
            )),
            "no BAM",
        ),
        (
            "no-bam-nf",
            Some(cftr_check(
                "not_checked",
                "no BAM for this sample in the samplesheet",
            )),
            "no BAM",
        ),
        (
            "no-exons",
            Some(cftr_check(
                "not_checked",
                "no GENCODE exons (--gencode_exons)",
            )),
            "no exon BED",
        ),
        (
            "unknown",
            Some(cftr_check("maybe", "")),
            "the read-check table gives an unknown result",
        ),
        (
            "header-only",
            Some(common::CDNA_HEAD.to_owned()),
            "the hit is not in the read-check table",
        ),
        (
            "cut-row",
            Some(format!("{}{cut}", common::CDNA_HEAD)),
            "its row of the read-check table is cut short",
        ),
        (
            "no-header",
            Some(row),
            "the read-check table has no usable header",
        ),
        (
            "zero-bytes",
            Some(String::new()),
            "the read-check table is empty",
        ),
        (
            "unreadable",
            Some("broken gzip".to_owned()),
            "the read-check table cannot be read",
        ),
        (
            "no-table",
            None,
            "no read-check table: the check failed, or an older step 06 made the hits",
        ),
    ] {
        let (r, md, log) = cftr_couple(name, [Some(&clear), table.as_deref()]);
        let risk = format!(
            "if this variant is confirmed: {PLAIN_CHANCE}; not checked by step 06's cDNA read check: B ({why})"
        );
        assert_eq!(r["offspring_risk"], risk, "{name}");
        assert_eq!(r["genotype_model"], ".", "{name}");
        assert_eq!(
            (r["cdna_check_a"].as_str(), r["cdna_check_b"].as_str()),
            ("clear", "not_checked"),
            "{name}"
        );
        assert_eq!(r["result"], "shared", "{name}");
        assert!(
            r["findings_b"].contains(&format!("not checked by step 06's cDNA read check ({why})"))
                && !r["findings_a"].contains("not checked"),
            "{name}: {r:?}"
        );
        assert!(
            r["explanation"].starts_with(
                "Step 06's cDNA read check did not check the finding of B, so what follows from it holds only if this variant is confirmed. What is said of A's own finding alone does not depend on it. "
            ),
            "{name}: {r:?}"
        );
        assert!(
            md.contains(&format!(
                "ClinVar hits of B: 1 not checked by step 06's cDNA read check ({why})"
            )) && md.contains("1 / 1 (1 without a cDNA read check)"),
            "{name}: {md}"
        );
        // No output line carries the bare number.
        for line in md
            .lines()
            .chain(log.lines())
            .filter(|l| l.contains("1 in 4"))
        {
            assert!(line.contains(&risk), "{name}: {line}");
        }
    }
}

/// One partner's own genotype, from a checked hit on both copies, does not
/// hang on the other partner's unchecked hit; two unchecked hits name nobody.
#[test]
fn a_checked_partner_does_not_depend_on_the_other_ones_hit() {
    let clear = cftr_check("clear", "");
    let (r, _, _) = cftr_couple_with("checked-partner", ["1/1", "0/1"], [Some(&clear), None]);
    let why = &r["explanation"];
    assert!(
        why.contains("This is the genotype of")
            && why.contains("a genetics professional should assess A."),
        "{why}"
    );
    assert!(
        why.contains(
            "what follows from it holds only if this variant is confirmed. What is said of A's own finding alone does not depend on it."
        ),
        "{why}"
    );
    let (r, _, _) = cftr_couple_with("checked-nobody", ["1/1", "0/1"], [None, None]);
    let why = &r["explanation"];
    assert!(
        why.contains("what follows from them holds only if these variants are confirmed."),
        "{why}"
    );
    assert!(!why.contains("does not depend on it"), "{why}");
}

/// Both hits clear: every cell and the report read as they did before the
/// check was known, with no word of it.
#[test]
fn two_clear_hits_keep_the_plain_chance() {
    let clear = cftr_check("clear", "");
    let (r, md, log) = cftr_couple("clear", [Some(&clear), Some(&clear)]);
    assert_eq!(r["offspring_risk"], PLAIN_CHANCE);
    assert_eq!(r["genotype_model"], "ar_het_cross");
    assert_eq!(
        (r["cdna_check_a"].as_str(), r["cdna_check_b"].as_str()),
        ("clear", "clear")
    );
    assert!(r["explanation"].starts_with("This model assumes each parent"));
    for text in [&r["findings_a"], &r["findings_b"], &md, &log] {
        assert!(!text.contains("cDNA"), "{text}");
    }
}

/// A couple with ClinVar VCFs only: both hits are named, with one reason each.
#[test]
fn a_vcf_only_couple_is_not_checked_on_both_sides() {
    let (r, md, _) = cftr_couple("vcf-only", [None, None]);
    let why = "no read-check table: the check failed, or an older step 06 made the hits";
    assert_eq!(
        r["offspring_risk"],
        format!(
            "if these variants are confirmed: {PLAIN_CHANCE}; not checked by step 06's cDNA read check: A and B ({why})"
        )
    );
    assert_eq!(r["genotype_model"], ".");
    assert_eq!(
        (r["cdna_check_a"].as_str(), r["cdna_check_b"].as_str()),
        ("not_checked", "not_checked")
    );
    assert!(
        md.contains("ClinVar hits of A: 1 not checked")
            && md.contains("ClinVar hits of B: 1 not checked")
    );
    // Two reasons: each partner has their own.
    let no_bam = cftr_check("not_checked", "no BAM");
    let (r, _, _) = cftr_couple("two-reasons", [Some(&no_bam), None]);
    assert!(
        r["offspring_risk"].ends_with(&format!("read check: A (no BAM) and B ({why})")),
        "{r:?}"
    );
}

/// A flagged hit beside one that was not checked: the flagged rule decides
/// the chance, and the other hit still says it was not checked.
#[test]
fn a_flagged_hit_wins_over_one_that_was_not_checked() {
    let flagged = cftr_check("flagged", "");
    let clear = cftr_check("clear", "");
    let (mixed, _, _) = cftr_couple("mixed", [None, Some(&flagged)]);
    let (plain, _, _) = cftr_couple("flagged", [Some(&clear), Some(&flagged)]);
    for k in [
        "offspring_risk",
        "genotype_model",
        "condition",
        "findings_b",
    ] {
        assert_eq!(mixed[k], plain[k], "{k}");
    }
    assert_eq!(mixed["offspring_risk"], "condition-specific review");
    assert!(mixed["explanation"].ends_with(&plain["explanation"]));
    assert!(mixed["findings_a"].contains("not checked by step 06's cDNA read check"));
    assert_eq!(
        (
            mixed["cdna_check_a"].as_str(),
            mixed["cdna_check_b"].as_str()
        ),
        ("not_checked", "flagged")
    );
}

/// "This is the genotype of ... itself" is said of a partner whose hit was
/// checked, and never of one whose hit was not: alone, beside a clear hit and
/// beside a flagged one.
#[test]
fn an_unchecked_hit_is_never_called_the_genotype_of_the_condition() {
    let f = Fixture::new();
    let t = Dir::new("cdna-own-genotype");
    let hit = |gt: &str| {
        let line = f
            .hit("CFTR", gt, 0)
            .replace(";CLNSIG=", ";CLNDN=Cystic_fibrosis;CLNSIG=");
        t.put(
            &format!("{}.vcf", gt.replace('/', "")),
            &format!("{HEAD}{line}"),
        )
    };
    let (hom, het) = (hit("1/1"), hit("0/1"));
    let none = t.put("none.vcf", HEAD);
    let ped = t.put("pedigree.tsv", PED);
    let tab = |state: &str| t.put(&format!("{state}.tsv"), &cftr_check(state, ""));
    let own = "This is the genotype of Cystic fibrosis itself in A";
    for (a, b_vcf, b, said) in [
        ("clear", &none, "clear", true),
        ("not_checked", &none, "clear", false),
        ("clear", &het, "clear", true),
        ("not_checked", &het, "clear", false),
        ("clear", &het, "not_checked", true),
        ("clear", &het, "flagged", true),
        ("not_checked", &het, "flagged", false),
    ] {
        let out = t.path("out");
        let (rc, log) = common::og_as_given(
            "screen",
            &[
                "--pedigree",
                &ped,
                "--genes",
                &f.genes,
                "--par-bed",
                &f.par,
                "--clinvar",
                &format!("A={hom}"),
                "--clinvar",
                &format!("B={b_vcf}"),
                "--cdna",
                &format!("A={}", tab(a)),
                "--cdna",
                &format!("B={}", tab(b)),
                "--out-dir",
                &out,
            ],
        );
        assert_eq!(rc, 0, "{log}");
        let r = by_gene(&format!("{out}/couple_A_B.tsv"));
        let why = cell(&r, "CFTR", "explanation");
        assert_eq!(why.contains(own), said, "A {a}, B {b}: {why}");
        assert_eq!(
            why.contains("did not check the finding of A"),
            a == "not_checked",
            "A {a}, B {b}: {why}"
        );
        assert!(!why.contains("  "), "{why}");
    }
}

/// Two rows of one hit: the more doubtful one counts, in either order.
#[test]
fn the_more_doubtful_of_two_rows_counts() {
    let clear = cftr_check("clear", "");
    let row = |state: &str| {
        cftr_check(state, "")
            .strip_prefix(common::CDNA_HEAD)
            .unwrap()
            .to_owned()
    };
    for (first, second, want) in [
        ("clear", "flagged", "flagged"),
        ("flagged", "clear", "flagged"),
        ("clear", "not_checked", "not_checked"),
        ("not_checked", "clear", "not_checked"),
    ] {
        let table = format!("{}{}{}", common::CDNA_HEAD, row(first), row(second));
        let (r, _, _) = cftr_couple(
            &format!("two-{first}-{second}"),
            [Some(&clear), Some(&table)],
        );
        assert_eq!(r["cdna_check_b"], want, "{first}, {second}");
    }
}

#[test]
fn genes_rebuilds_the_list() {
    let t = Dir::new("genes");
    let par = repo("assets/par_grch38.bed");
    let gtf = t.put(
        "g.gtf",
        &format!(
            "##description: evidence-based annotation of the human genome (GRCh38), version 99\n{}",
            [
                ("NAGA", "chr22", 100, 900),
                ("AAA1", "chr3", 10, 20),
                ("XXL1", "chrX", 5000000, 5000100),
                ("PARG1", "chrX", 20000, 30000),
                ("PARG1", "chrY", 20000, 30000),
                ("YYY1", "chrY", 9000000, 9000100),
                ("C9orf72", "chr9", 1, 2),
            ]
            .iter()
            .map(|(g, c, s, e)| format!(
                "{c}\tHAVANA\tgene\t{s}\t{e}\t.\t+\t.\tgene_id \"X\"; gene_name \"{g}\";\n"
            ))
            .collect::<String>()
        ),
    );
    let p9 = t.put(
        "p9.xml",
        &format!(
            "<JDBOR><DisorderList>{}</DisorderList></JDBOR>",
            [("1", "Autosomal recessive"), ("2", "X-linked recessive"), ("3", "Autosomal dominant")]
                .iter()
                .map(|(c, m)| format!(
                    "<Disorder><OrphaCode>{c}</OrphaCode><TypeOfInheritanceList><TypeOfInheritance><Name>{m}</Name>\
                     </TypeOfInheritance></TypeOfInheritanceList></Disorder>"
                ))
                .collect::<String>()
        ),
    );
    let dis = |code: &str, name: &str, sym: &str, kind: &str| {
        format!(
            "<Disorder><OrphaCode>{code}</OrphaCode><Name>{name}</Name><DisorderGeneAssociationList>\
             <DisorderGeneAssociation><Gene><Symbol>{sym}</Symbol></Gene><DisorderGeneAssociationType><Name>{kind}\
             </Name></DisorderGeneAssociationType><DisorderGeneAssociationStatus><Name>Assessed</Name>\
             </DisorderGeneAssociationStatus></DisorderGeneAssociation></DisorderGeneAssociationList></Disorder>"
        )
    };
    let dc = "Disease-causing germline mutation(s) in";
    let p6 = t.put(
        "p6.xml",
        &format!(
            "<JDBOR date=\"2026-01-02 03:04:05\"><DisorderList>{}{}{}{}{}{}{}</DisorderList></JDBOR>",
            dis("1", "Recessive one", "AAA1", dc),
            dis("2", "X one", "XXL1", dc),
            dis("1", "Pseudo", "PARG1", dc),
            dis("1", "On Y", "YYY1", dc),
            dis("3", "Dominant", "DOM1", dc),
            dis("1", "Candidate", "AAA1", "Candidate gene tested in"),
            dis("1", "Upper case orf", "C9ORF72", dc)
        ),
    );
    let seed = t.put(
        "seed.tsv",
        "gene\tchrom\tstart\tend\tinheritance\tlists\tcondition\nNAGA\t.\t0\t0\tAR\tACMG\tSchindler disease\n\
         OLD1\tchr1\t1\t2\tAR\tOrphanet\tdropped\n",
    );
    let new = t.path("new.tsv");
    let (rc, log) = og(
        "genes",
        &[
            "--table",
            &seed,
            "--orphanet-genes",
            &p6,
            "--orphanet-inheritance",
            &p9,
            "--gtf",
            &gtf,
            "--par-bed",
            &par,
            "--out",
            &new,
        ],
    );
    assert_eq!(rc, 0, "{log}");
    let g = genes(&new);
    assert_eq!(g["NAGA"].start, 100, "the ACMG row keeps its GENCODE span");
    assert_eq!(g["NAGA"].condition, "Schindler disease");
    assert_eq!(g["AAA1"].inheritance, "AR");
    assert_eq!(g["XXL1"].inheritance, "XL");
    assert_eq!(g["PARG1"].inheritance, "AR", "a PAR gene is autosomal");
    assert_eq!(g["PARG1"].chrom, "chrX");
    assert!(
        !g.contains_key("YYY1") && !g.contains_key("DOM1"),
        "chrY and dominant left out"
    );
    assert!(
        !g.contains_key("OLD1"),
        "an old Orphanet row is made again, not kept"
    );
    assert!(
        g.contains_key("C9orf72"),
        "an upper-case orf symbol is matched"
    );
    assert_eq!(g["AAA1"].condition, "Recessive one");
    let text = read(&new);
    assert!(
        text.contains("release 99") && text.contains("2026-01-02"),
        "the header names the releases"
    );
    let bad = t.put(
        "bad.tsv",
        "gene\tchrom\tstart\tend\tinheritance\tlists\tcondition\nNOSUCH\t.\t0\t0\tAR\tACMG\tx\n",
    );
    let bad_out = t.path("bad_out.tsv");
    let (rc, log) = og(
        "genes",
        &[
            "--table",
            &bad,
            "--orphanet-genes",
            &p6,
            "--orphanet-inheritance",
            &p9,
            "--gtf",
            &gtf,
            "--par-bed",
            &par,
            "--out",
            &bad_out,
        ],
    );
    assert!(
        rc == 2 && log.contains("NOSUCH"),
        "a panel gene GENCODE does not have stops it: {rc} {log}"
    );
    let unwritable = t.path("no_such_dir/out.tsv");
    let (rc, log) = og(
        "genes",
        &[
            "--table",
            &seed,
            "--orphanet-genes",
            &p6,
            "--orphanet-inheritance",
            &p9,
            "--gtf",
            &gtf,
            "--par-bed",
            &par,
            "--out",
            &unwritable,
        ],
    );
    assert!(
        rc == 2 && log.contains(&format!("ERROR: cannot write {unwritable}: ")),
        "an --out that cannot be written says so: {rc} {log}"
    );
}

/// The -a3.7 deletion of the alpha-globin genes is common (gnomAD-SV v4.1
/// DEL_chr16_e447ef44, chr16:172000-177475, 5.47%) and still causes disease:
/// with a partner who carries --SEA a child can have three lost copies, HbH
/// disease (GeneReviews NBK1435). So the common-deletion filter keeps it. The
/// control is a common 17q21.31 deletion, over PLEKHM1: set aside, by name.
#[test]
fn a_common_alpha_globin_deletion_is_kept() {
    let f = Fixture::new();
    let t = Dir::new("alpha-globin");
    // HBA2's and HBA1's coding spans, and one exon of the control gene.
    let (cc, cp) = f.mid("PLEKHM1", 0);
    let exons = t.put(
        "exons.bed",
        &format!(
            "chr16\t172875\t173710\tHBA2\nchr16\t176679\t177522\tHBA1\n{cc}\t{}\t{}\tPLEKHM1\n",
            cp - 50,
            cp + 50
        ),
    );
    let common = deldepth(&cc, cp - 2500, cp + 2500, "1", "0/1", "IMPRECISE");
    let a37 = deldepth("chr16", 173_300, 177_104, "1", "0/1", "IMPRECISE");
    let sea = deldepth("chr16", 165_396, 184_700, "1", "0/1", "IMPRECISE");
    let a = t.put("A.vcf", &[HEAD, &a37, &common].concat());
    let b = t.put("B.vcf", &[HEAD, &sea].concat());
    let benign = t.put(
        "benign_Loss_SV_GRCh38.sorted.bed",
        &format!(
            "16\t172000\t177475\tgnomAD-SV\t16:172000-177475\t0.0547\n\
             {0}\t{1}\t{2}\tgnomAD-SV\t{0}:{1}-{2}\t0.2\n",
            &cc[3..],
            cp - 2500,
            cp + 2500
        ),
    );
    let (da, db) = (format!("A={a}"), format!("B={b}"));
    let (rc, log, rows, md) = empty_screen(
        &f,
        &t,
        "hba",
        &[
            "--delly",
            &da,
            "--delly",
            &db,
            "--exons",
            &exons,
            "--benign-sv",
            &benign,
        ],
    );
    assert_eq!(rc, 0, "{log}");
    for g in ["HBA1", "HBA2"] {
        assert_eq!(
            rows.get(g).map(|r| r["result"].as_str()),
            Some("shared"),
            "{g}: {md}"
        );
        assert!(cell(&rows, g, "findings_a").contains("deletion chr16:173301-177104 (3.8 kb) het"));
        assert!(cell(&rows, g, "explanation").contains(
            "HbH disease usually needs three lost genes, for example when one partner has a deletion of both genes \
             on one chromosome."
        ));
    }
    assert!(
        !rows.contains_key("PLEKHM1"),
        "control: another common deletion is still set aside"
    );
    assert!(
        md.contains("| A | 0 / 0 | 2 over exons of listed genes; 1 set aside as common deletions (PLEKHM1) |"),
        "{md}"
    );
    assert!(
        md.contains(
            "is not counted. A pathogenic deletion at the same place as a common one is missed, also a \
             common one. Deletions over HBA1 and HBA2 are kept. Step 35 counts the alpha-globin genes."
        ),
        "{md}"
    );
}

/// Both partners with only -a3.7: a child can lose at most two of the four
/// alpha-globin genes, usually trait and not HbH disease (Harteveld and Higgs
/// 2010, PMC2887799). The row says so and gives no 1 in 4. One partner alone
/// gets no such text.
#[test]
fn two_common_alpha_globin_deletions_are_no_hbh_risk() {
    let f = Fixture::new();
    let t = Dir::new("alpha-globin-pair");
    let exons = t.put(
        "exons.bed",
        "chr16\t172875\t173710\tHBA2\nchr16\t176679\t177522\tHBA1\n",
    );
    let a37 = deldepth("chr16", 173_300, 177_104, "1", "0/1", "IMPRECISE");
    let with = t.put("with.vcf", &[HEAD, &a37].concat());
    let without = t.put("without.vcf", HEAD);
    let screen = |name: &str, b: &str| {
        let (da, db) = (format!("A={with}"), format!("B={b}"));
        let (rc, log, rows, md) = empty_screen(
            &f,
            &t,
            name,
            &["--delly", &da, "--delly", &db, "--exons", &exons],
        );
        assert_eq!(rc, 0, "{log}");
        (rows, md)
    };
    let most = "If such deletions are the only alpha-globin changes of both partners, a child can lose at most two of \
                the four: usually alpha-thalassemia trait, a carrier state normally without symptoms, and not HbH \
                disease.";
    let (rows, md) = screen("both", &with);
    for g in ["HBA1", "HBA2"] {
        assert_eq!(cell(&rows, g, "result"), "shared", "{md}");
        assert_eq!(
            cell(&rows, g, "offspring_risk"),
            "condition-specific review",
            "{md}"
        );
        assert!(cell(&rows, g, "explanation").contains(most), "{md}");
    }
    assert!(md.contains(most), "{md}");
    let (rows, md) = screen("one", &without);
    assert_eq!(cell(&rows, "HBA1", "result"), "one_partner", "{md}");
    assert!(!md.contains("a child can lose at most two"), "{md}");
}

/// AnnotSV writes every dbVar common deletion with the frequency 0.01, a
/// placeholder for "not given" (AnnotSV-benignsv.tcl, checkdbVar_benignFile).
/// Such a record is no measured frequency, so it sets nothing aside; a
/// gnomAD-SV record of 5% at the same place does.
#[test]
fn a_dbvar_record_without_a_frequency_sets_nothing_aside() {
    let f = Fixture::new();
    let t = Dir::new("dbvar");
    let m: HashMap<&str, (String, i64)> =
        ["HEXA", "NPC1"].iter().map(|g| (*g, f.mid(g, 0))).collect();
    let mut spots: Vec<_> = m.iter().collect();
    spots.sort();
    let exons = t.put(
        "exons.bed",
        &spots
            .iter()
            .map(|(g, (c, p))| format!("{c}\t{}\t{}\t{g}\n", p - 50, p + 50))
            .collect::<String>(),
    );
    let d = |g: &str| {
        let (c, p) = &m[g];
        deldepth(c, p - 2500, p + 2500, "1", "0/1", "IMPRECISE")
    };
    let a = t.put(
        "A_dbvar.vcf",
        &[HEAD.to_owned(), d("HEXA"), d("NPC1")].concat(),
    );
    let rec = |g: &str, source: &str, af: &str| {
        let (c, p) = &m[g];
        (
            c[3..].to_owned(),
            p - 2500,
            p + 2500,
            format!("{source}\t{}:{}-{}\t{af}", &c[3..], p - 2500, p + 2500),
        )
    };
    let mut recs = [
        rec("HEXA", "dbVar", "0.01"),
        rec("NPC1", "gnomAD-SV_fixture", "0.0500"),
    ];
    recs.sort_by(|x, y| (format!("chr{}", x.0), x.1).cmp(&(format!("chr{}", y.0), y.1)));
    let benign = t.put(
        "benign_Loss_SV_GRCh38.sorted.bed",
        &recs
            .iter()
            .map(|(c, s, e, rest)| format!("{c}\t{s}\t{e}\t{rest}\n"))
            .collect::<String>(),
    );
    let da = format!("A={a}");
    let (rc, log, rows, md) = empty_screen(
        &f,
        &t,
        "dbvar",
        &["--delly", &da, "--exons", &exons, "--benign-sv", &benign],
    );
    assert_eq!(rc, 0, "{log}");
    assert_eq!(
        cell(&rows, "HEXA", "result"),
        "one_partner",
        "a dbVar placeholder of 0.01 is no measured frequency"
    );
    assert!(
        !rows.contains_key("NPC1"),
        "control: a measured 5% record sets it aside"
    );
    assert!(
        md.contains(
            "| A | 0 / 0 | 1 over exons of listed genes; 1 set aside as common deletions (NPC1) |"
        ),
        "{md}"
    );
    assert!(md.contains("(1 record, 50% reciprocal overlap)"), "{md}");
}

/// Reads of an intronless copy of a gene (a processed pseudogene, or cDNA)
/// split at each exon junction, and Delly calls the skipped intron a short
/// deletion that can reach a few bases into the exons beside it. Such a
/// call is kept but flagged and counted; a true exon loss and a deletion
/// with only one end at an exon edge are not flagged.
#[test]
fn a_short_deletion_matching_one_intron_is_flagged() {
    let f = Fixture::new();
    let t = Dir::new("intron");
    let (cc, cp) = f.mid("CFTR", 0);
    let (pc, pp) = f.mid("PAH", 0);
    let (gc, gp) = f.mid("GBA1", 0);
    // Three exons per gene (BED, 0-based half-open), around its middle.
    let three = |c: &str, p: i64, g: &str| {
        format!(
            "{c}\t{}\t{}\t{g}\n{c}\t{}\t{}\t{g}\n{c}\t{}\t{}\t{g}\n",
            p - 1000,
            p - 900,
            p - 500,
            p - 400,
            p + 500,
            p + 600
        )
    };
    let mut beds = [
        (cc.clone(), cp, "CFTR"),
        (pc.clone(), pp, "PAH"),
        (gc.clone(), gp, "GBA1"),
    ];
    beds.sort();
    let exons = t.put(
        "exons.bed",
        &beds
            .iter()
            .map(|(c, p, g)| three(c, *p, g))
            .collect::<String>(),
    );
    // The deleted bases are the 0-based [POS, END).
    let a = t.put(
        "A_intron.vcf",
        &[
            HEAD.to_owned(),
            // CFTR: intron 1 with 3 bases of each exon beside it
            deldepth(&cc, cp - 903, cp - 497, "2", "0/1", "PRECISE"),
            // PAH: a true loss of exon 3
            deldepth(&pc, pp + 450, pp + 650, "2", "0/1", "PRECISE"),
        ]
        .concat(),
    );
    let b = t.put(
        "B_intron.vcf",
        &[
            HEAD.to_owned(),
            // GBA1: starts at the end of exon 2, ends inside exon 3
            deldepth(&gc, gp - 398, gp + 550, "2", "0/1", "PRECISE"),
        ]
        .concat(),
    );
    let (da, db) = (format!("A={a}"), format!("B={b}"));
    let (rc, log, rows, md) = empty_screen(
        &f,
        &t,
        "intron",
        &["--delly", &da, "--delly", &db, "--exons", &exons],
    );
    assert_eq!(rc, 0, "{log}");
    let flag = "it matches one intron of the gene exactly: possible processed-pseudogene or cDNA \
                artefact, review";
    let cftr = cell(&rows, "CFTR", "findings_a");
    assert!(
        cftr.contains("(406 bp) het, 2 exons of the gene"),
        "{rows:?}"
    );
    assert!(cftr.contains(flag), "{cftr}");
    let pah = cell(&rows, "PAH", "findings_a");
    assert!(pah.contains("(200 bp) het, 1 exon of the gene"), "{rows:?}");
    assert!(!pah.contains("intron"), "{pah}");
    let gba = cell(&rows, "GBA1", "findings_b");
    assert!(gba.contains("1 exon of the gene"), "{rows:?}");
    assert!(!gba.contains("intron"), "{gba}");
    assert!(
        md.contains(
            "| A | 0 / 0 | 2 over exons of listed genes; 1 matching one intron exactly, flagged as a \
             possible processed-pseudogene or cDNA artefact |"
        ),
        "{md}"
    );
    assert!(
        md.contains("| B | 0 / 0 | 1 over exons of listed genes |"),
        "{md}"
    );
}

#[test]
fn v281l_reads_as_a_non_classic_allele() {
    let f = Fixture::new();
    let t = Dir::new("cyp21a2-v281l");
    let conversion = |sites: &str| {
        format!(
            "metric\tvalue\nstatus\tcalled\ncyp21a2_copies\t1\nmodule_total\t4\n\
             expected_total\t4\nfinding\tconversion\nconversion_sites\t{sites}\n"
        )
    };
    // Step 35: V281L in A, I172N in B.
    let a = format!("A={}", t.put("a.tsv", &conversion("PSV_V281L")));
    let b = format!("B={}", t.put("b.tsv", &conversion("PSV_I172N")));
    let (rc, log, rows, _) = empty_screen(&f, &t, "step35", &["--cyp21a2", &a, "--cyp21a2", &b]);
    assert_eq!(rc, 0, "{log}");
    let fa = cell(&rows, "CYP21A2", "findings_a");
    assert!(
        fa.contains("V281L (p.Val282Leu) is a non-classic (mild) CYP21A2 allele"),
        "{fa}"
    );
    assert!(!cell(&rows, "CYP21A2", "findings_b").contains("non-classic"));
    assert!(!cell(&rows, "CYP21A2", "offspring_risk").contains("1 in 4"));
    // Step 06: a ClinVar call of V281L (GRCh38 chr6:32,040,110 G>T) in A
    // and of a classic allele in B, both named for the panel's disease, so
    // only the allele's severity keeps the pair out of the 1 in 4 model.
    let ped = t.put("pedigree.tsv", PED);
    let cah = "CLNDN=Congenital_adrenal_hyperplasia_due_to_21-hydroxylase_deficiency";
    let v281l = format!(
        "chr6\t32040110\t12151\tG\tT\t.\tPASS\tGENEINFO=CYP21A2:1589;CLNSIG=Pathogenic;CLNREVSTAT={REVIEWED};{cah}\tGT:GQ:DP\t0/1:60:30\n"
    );
    let classic = format!(
        "chr6\t32039000\t9001\tA\tG\t.\tPASS\tGENEINFO=CYP21A2:1589;CLNSIG=Pathogenic;CLNREVSTAT={REVIEWED};{cah}\tGT:GQ:DP\t0/1:60:30\n"
    );
    let va = t.put("A.vcf", &format!("{HEAD}{v281l}"));
    let vb = t.put("B.vcf", &format!("{HEAD}{classic}"));
    let (ca, cb) = (format!("A={va}"), format!("B={vb}"));
    let out = t.path("clinvar");
    let (rc, log) = og(
        "screen",
        &[
            "--pedigree",
            &ped,
            "--genes",
            &f.genes,
            "--par-bed",
            &f.par,
            "--clinvar",
            &ca,
            "--clinvar",
            &cb,
            "--out-dir",
            &out,
        ],
    );
    assert_eq!(rc, 0, "{log}");
    let rows = by_gene(&format!("{out}/couple_A_B.tsv"));
    let fa = cell(&rows, "CYP21A2", "findings_a");
    assert!(fa.contains("a hypomorph allele"), "{fa}");
    assert!(fa.contains("non-classic (mild) CYP21A2 allele"), "{fa}");
    assert!(!cell(&rows, "CYP21A2", "findings_b").contains("non-classic"));
    let risk = cell(&rows, "CYP21A2", "offspring_risk");
    assert_eq!(risk, "condition-specific review");
    let why = cell(&rows, "CYP21A2", "explanation");
    assert!(
        why.contains(
            "A low-function allele needs condition- and haplotype-specific interpretation"
        ),
        "{why}"
    );
    // A carrier of V281L alone is not counted as a full carrier.
    let md = std::fs::read_to_string(format!("{out}/couple_A_B.md")).unwrap();
    assert!(md.contains("| A | 0 / 1 |"), "{md}");
    // The control: the same classic allele in both gives the model.
    let vc = t.put("C.vcf", &format!("{HEAD}{classic}"));
    let (cc, out2) = (format!("A={vc}"), t.path("classic"));
    let (rc, log) = og(
        "screen",
        &[
            "--pedigree",
            &ped,
            "--genes",
            &f.genes,
            "--par-bed",
            &f.par,
            "--clinvar",
            &cc,
            "--clinvar",
            &cb,
            "--out-dir",
            &out2,
        ],
    );
    assert_eq!(rc, 0, "{log}");
    let rows = by_gene(&format!("{out2}/couple_A_B.tsv"));
    let risk = cell(&rows, "CYP21A2", "offspring_risk");
    assert!(risk.contains("1 in 4"), "{risk}");
}

#[test]
fn v281l_with_other_conversion_sites_qualifies_mild_note() {
    let f = Fixture::new();
    let t = Dir::new("cyp21a2-v281l-mixed");
    let conversion = |sites: &str| {
        format!(
            "metric\tvalue\nstatus\tcalled\ncyp21a2_copies\t1\nmodule_total\t4\n\
             expected_total\t4\nfinding\tconversion\nconversion_sites\t{sites}\n"
        )
    };
    let a = format!("A={}", t.put("a.tsv", &conversion("PSV_In2G,PSV_V281L")));
    let b = format!("B={}", t.put("b.tsv", &conversion("PSV_V281L")));
    let (rc, log, rows, _) = empty_screen(&f, &t, "mixed", &["--cyp21a2", &a, "--cyp21a2", &b]);
    assert_eq!(rc, 0, "{log}");
    let fa = cell(&rows, "CYP21A2", "findings_a");
    assert!(
        !fa.contains("usually has non-classic (mild) CAH"),
        "mixed conversion sites must not resolve as usually non-classic: {fa}"
    );
    assert!(
        fa.contains("other conversion sites are also listed")
            && fa.contains("the mild-form interpretation does not apply"),
        "mixed conversion sites must qualify the V281L note: {fa}"
    );
    let fb = cell(&rows, "CYP21A2", "findings_b");
    assert!(
        fb.contains("usually has non-classic (mild) CAH"),
        "isolated V281L still keeps the non-classic note: {fb}"
    );
}

#[test]
fn stale_smn1_marker_fails_closed_as_needs_confirmation() {
    let f = Fixture::new();
    let t = Dir::new("smn-stale-marker");
    let sa = t.put("A_smn.tsv", &smn(1, "45"));
    let sb = t.put("B_smn.tsv", &smn(2, "45"));
    // A marker table whose copy_table_sha256 does not match B_smn.tsv.
    let stale_mk = t.put(
        "B_marker_stale.tsv",
        "metric\tvalue\nmarker\tSMN1 g.27134T>G\nrsid\trs143838139\nstatus\tpresent\n\
         alt_reads\t5\ndepth\t40\nfraction\t0.125\ncopies\t0.5\n\
         smn1_pscn\t2 (quality 45, filter PASS)\nagcn\t4\n\
         copy_table_sha256\t0000000000000000000000000000000000000000000000000000000000000000\n\
         message\tm\n",
    );
    let (a, b, m) = (
        format!("A={sa}"),
        format!("B={sb}"),
        format!("B={stale_mk}"),
    );
    let (rc, log, _rows, md) = empty_screen(
        &f,
        &t,
        "stale-two-copy",
        &["--smn", &a, "--smn", &b, "--smn1-marker", &m],
    );
    assert_eq!(rc, 0, "{log}");
    assert!(
        md.contains("needs confirmation"),
        "mismatched marker must mark SMN1 needs confirmation:\n{md}"
    );
    assert!(
        !md.contains("SMN1 2 copies"),
        "mismatched inputs must never report a copy number:\n{md}"
    );
    assert!(
        !md.contains("5 of 40 reads carry G"),
        "stale marker reading must not be printed:\n{md}"
    );

    // Also when the copy-number table says 1 copy and the marker is stale:
    // never report a 1-copy finding from mismatched inputs.
    let sb1 = t.put("B1_smn.tsv", &smn(1, "45"));
    let b1 = format!("B={sb1}");
    let (rc, log, rows, md) = empty_screen(
        &f,
        &t,
        "stale-one-copy",
        &["--smn", &b1, "--smn1-marker", &m],
    );
    assert_eq!(rc, 0, "{log}");
    assert!(
        !rows.contains_key("SMN1"),
        "mismatched 1-copy SMN1 must not emit a copy-number finding: {rows:?}"
    );
    assert!(md.contains("needs confirmation"), "{md}");
    assert!(!md.contains("SMN1 1 copy"), "{md}");
}

#[test]
fn unreadable_smn1_marker_degrades_only_that_section_and_completes_other_pairs() {
    let f = Fixture::new();
    let t = Dir::new("smn-unreadable-marker");
    // Two couples in one family: A+B has an unreadable SMN1 marker for B;
    // C+D is an unrelated valid couple with a shared SMN1 finding.
    let ped = t.put(
        "pedigree.tsv",
        "sample\tsex\tfather\tmother\tpartner\n\
         A\tmale\t.\t.\tB\n\
         B\tfemale\t.\t.\tA\n\
         C\tmale\t.\t.\tD\n\
         D\tfemale\t.\t.\tC\n",
    );
    let vcf = |id: &str| {
        t.put(
            &format!("{id}.vcf"),
            &format!("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{id}\n"),
        )
    };
    let (va, vb, vc, vd) = (vcf("A"), vcf("B"), vcf("C"), vcf("D"));
    let sa = t.put("A_smn.tsv", &smn(1, "45"));
    let sb = t.put("B_smn.tsv", &smn(2, "45"));
    let sc = t.put("C_smn.tsv", &smn(1, "45"));
    let sd = t.put("D_smn.tsv", &smn(1, "45"));
    // A directory at the marker path fails to read under root too (mode 000
    // does not stop root from reading a regular file).
    let bad_mk = t.path("B_marker_unreadable.tsv");
    std::fs::create_dir_all(&bad_mk).unwrap();

    let out_dir = std::path::PathBuf::from(t.path("out"));
    std::fs::create_dir_all(&out_dir).unwrap();
    let args = [
        "--pedigree".to_owned(),
        ped,
        "--genes".to_owned(),
        f.genes.clone(),
        "--clinvar".to_owned(),
        format!("A={va}"),
        "--clinvar".to_owned(),
        format!("B={vb}"),
        "--clinvar".to_owned(),
        format!("C={vc}"),
        "--clinvar".to_owned(),
        format!("D={vd}"),
        "--smn".to_owned(),
        format!("A={sa}"),
        "--smn".to_owned(),
        format!("B={sb}"),
        "--smn".to_owned(),
        format!("C={sc}"),
        "--smn".to_owned(),
        format!("D={sd}"),
        "--smn1-marker".to_owned(),
        format!("B={bad_mk}"),
        "--out-dir".to_owned(),
        out_dir.to_string_lossy().into_owned(),
    ];
    let mut out = Vec::new();
    let mut err = Vec::new();
    let rc = og_couple::screen::cli(&args, &mut out, &mut err);

    let log = format!(
        "stdout:\n{}\nstderr:\n{}",
        String::from_utf8_lossy(&out),
        String::from_utf8_lossy(&err)
    );
    assert_eq!(rc, 0, "unreadable marker must not abort step 39:\n{log}");

    let ab_md = std::fs::read_to_string(out_dir.join("couple_A_B.md")).unwrap();
    assert!(
        ab_md.contains("marker table could not be read"),
        "A+B report must note the unreadable marker:\n{ab_md}"
    );
    let cd_rows = by_gene(&out_dir.join("couple_C_D.tsv").to_string_lossy());
    assert_eq!(
        cell(&cd_rows, "SMN1", "result"),
        "shared",
        "unrelated pair C+D must complete normally: {cd_rows:?}"
    );
}

/// A partner whose DNA shows another sex than the pedigree: the AZF regions
/// stay not assessed, and both lines give that reason. They do not ask for a
/// sex the pedigree already gives.
#[test]
fn azf_of_a_partner_with_a_sex_conflict_names_the_conflict() {
    let f = Fixture::new();
    let t = Dir::new("cn-azf-conflict");
    let ped = t.put(
        "pedigree.tsv",
        "sample\tsex\tfather\tmother\tpartner\nE\tfemale\t.\t.\tU\nU\tmale\t.\t.\tE\n",
    );
    let e = t.put("E.vcf", &format!("{HEAD}{}", f.hit("NAGA", "0/1", 0)));
    let u = t.put("U.vcf", &format!("{HEAD}{}", f.hit("NAGA", "0/1", 7)));
    let iv = t.put(
        "U_cn_intervals.tsv",
        &[
            IVH.to_owned(),
            ivrow(
                "AZFa",
                "chrY",
                12537649,
                12920478,
                &[("copies", "1"), ("expected", "1")],
            ),
        ]
        .concat(),
    );
    let sex = t.put(
        "U.ped",
        "#family_id\tsample_id\tpaternal_id\tmaternal_id\tsex\tphenotype\tCNchrX\tCNchrY\tbins.out\tbins.lo\tbins.in\nU\tU\t-9\t-9\t2\t-9\t2.00\t0.00\t312\t205\t174820\n",
    );
    let out = t.path("out");
    let (ce, cu) = (format!("E={e}"), format!("U={u}"));
    let (iu, su) = (format!("U={iv}"), format!("U={sex}"));
    let (rc, log) = og(
        "screen",
        &[
            "--pedigree",
            &ped,
            "--genes",
            &f.genes,
            "--clinvar",
            &ce,
            "--clinvar",
            &cu,
            "--cn-intervals",
            &iu,
            "--sex-check",
            &su,
            "--out-dir",
            &out,
        ],
    );
    assert_eq!(rc, 0, "{log}");
    let md = read(&format!("{out}/couple_E_U.md"));
    assert!(
        md.contains("- U, AZF regions: not assessed (the genetic sex is unresolved: the pedigree says male, but "),
        "{md}"
    );
    assert!(
        md.contains("- AZF regions of U: not assessed, because the genetic sex is unresolved: the pedigree says male, but "),
        "{md}"
    );
    assert!(!md.contains("set it in the pedigree"), "{md}");
    assert!(!md.contains("samplesheet gives a sex"), "{md}");
    assert!(!md.contains("- U, AZFa"), "{md}");
}

/// A partner whose sex neither the pedigree nor the samplesheet gives may be
/// a man whose AZF regions were skipped: the line says not assessed, with the
/// way to fix it, and the gaps list says so too. A female partner's line
/// stays not applicable.
#[test]
fn azf_of_a_partner_of_unknown_sex_is_not_assessed() {
    let f = Fixture::new();
    let t = Dir::new("cn-azf-unknown");
    let ped = t.put(
        "pedigree.tsv",
        "sample\tsex\tfather\tmother\tpartner\nE\tfemale\t.\t.\tU\nU\t.\t.\t.\tE\n",
    );
    let e_hits = t.put("E.vcf", &format!("{HEAD}{}", f.hit("NAGA", "0/1", 0)));
    let u_hits = t.put("U.vcf", &format!("{HEAD}{}", f.hit("NAGA", "0/1", 7)));
    let iv = |name: &str| {
        t.put(
            name,
            &[
                IVH.to_owned(),
                ivrow("CFTR_dele2_3", "chr7", 117498312, 117519392, &[]),
                ivrow(
                    "AZFa",
                    "chrY",
                    12537649,
                    12920478,
                    &[("copies", "1"), ("expected", "1")],
                ),
            ]
            .concat(),
        )
    };
    let (e_iv, u_iv) = (iv("E_cn_intervals.tsv"), iv("U_cn_intervals.tsv"));
    let out = t.path("out");
    let (ce, cu) = (format!("E={e_hits}"), format!("U={u_hits}"));
    let (ie, iu) = (format!("E={e_iv}"), format!("U={u_iv}"));
    let (rc, log) = og(
        "screen",
        &[
            "--pedigree",
            &ped,
            "--genes",
            &f.genes,
            "--clinvar",
            &ce,
            "--clinvar",
            &cu,
            "--cn-intervals",
            &ie,
            "--cn-intervals",
            &iu,
            "--out-dir",
            &out,
        ],
    );
    assert_eq!(rc, 0, "{log}");
    let md = read(&format!("{out}/couple_E_U.md"));
    assert!(
        md.contains(
            "- U, AZF regions: not assessed (sex unknown: set it in the pedigree or samplesheet \
             to read the AZF rows)"
        ),
        "{md}"
    );
    assert!(!md.contains("- U, AZF regions: not applicable"), "{md}");
    assert!(!md.contains("- U, AZFa"), "{md}");
    assert!(
        md.contains("- E, AZF regions: not applicable (no Y chromosome)"),
        "{md}"
    );
    let gaps = md
        .split_once("## What this screen does not see")
        .map(|(_, b)| b.to_owned())
        .unwrap_or_default();
    assert!(
        gaps.contains("- AZF regions of U: not assessed, because neither the pedigree nor the samplesheet gives a sex."),
        "{gaps}"
    );
    assert!(!gaps.contains("AZF regions of E"), "{gaps}");
}

/// indexcov's file of one run can hold several samples, and its rows carry the
/// BAM's names. The screen must not take another person's sex for the
/// partner's: such a file is refused, and its people are named. A file of one
/// sample is read; a name in it that is not the partner's gives a warning.
#[test]
fn a_sex_check_file_with_several_samples_is_refused() {
    let f = Fixture::new();
    let t = Dir::new("sex-check-rows");
    let ped = t.put(
        "pedigree.tsv",
        "sample\tsex\tfather\tmother\tpartner\nE\tfemale\t.\t.\tU\nU\tmale\t.\t.\tE\n",
    );
    let e_hits = t.put("E.vcf", &format!("{HEAD}{}", f.hit("NAGA", "0/1", 0)));
    let u_hits = t.put("U.vcf", &format!("{HEAD}{}", f.hit("NAGA", "0/1", 7)));
    let head = "#family_id\tsample_id\tpaternal_id\tmaternal_id\tsex\tphenotype\tCNchrX\tCNchrY\tbins.out\tbins.lo\tbins.in\n";
    let woman = "u\tE\t-9\t-9\t2\t-9\t2.00\t0.00\t312\t205\t174820\n";
    let man = "u\tU\t-9\t-9\t1\t-9\t1.00\t1.00\t312\t205\t174820\n";
    let screen = |name: &str, rows: &[&str]| {
        let file = t.put(&format!("{name}.ped"), &format!("{head}{}", rows.concat()));
        let out = t.path(name);
        let (ce, cu) = (format!("E={e_hits}"), format!("U={u_hits}"));
        let sex = format!("E={file}");
        let (rc, log) = og(
            "screen",
            &[
                "--pedigree",
                &ped,
                "--genes",
                &f.genes,
                "--clinvar",
                &ce,
                "--clinvar",
                &cu,
                "--sex-check",
                &sex,
                "--out-dir",
                &out,
            ],
        );
        (rc, log, format!("{out}/couple_E_U.md"))
    };
    let (rc, log, md) = screen("one", &[woman]);
    assert_eq!(rc, 0, "{log}");
    assert!(!log.contains("WARNING: --sex-check"), "{log}");
    assert!(!read(&md).contains("reads male from E"), "{}", read(&md));
    let (rc, log, md) = screen("one-other-sex", &[man]);
    assert_eq!(rc, 0, "{log}");
    assert!(log.contains("names its sample U, not E"), "{log}");
    assert!(
        read(&md).contains("the pedigree says female, but step 16 (indexcov) reads male from E"),
        "{}",
        read(&md)
    );
    // Whole genomes that fit neither sex, whatever goleft's own column says.
    for (name, cn, said) in [
        ("one-x", "1\t-9\t1.00\t0.00", "reads 45,X from E's DNA"),
        ("xxy", "2\t-9\t2.00\t1.00", "reads 47,XXY from E's DNA"),
        (
            "between",
            "2\t-9\t1.50\t0.00",
            "reads no XX or XY sex from E's DNA",
        ),
    ] {
        let row = format!("u\tE\t-9\t-9\t{cn}\t312\t205\t174820\n");
        let (rc, log, md) = screen(name, &[&row]);
        assert_eq!(rc, 0, "{log}");
        assert!(read(&md).contains("X-linked transmission from E: unresolved, "));
        assert!(read(&md).contains(said), "{name}: {}", read(&md));
    }
    // A slice was not checked: the pedigree's sex stays, and the report says so.
    for cn in ["1\t-9\t1.00\t0.00", "2\t-9\t2.00\t0.00"] {
        let row = format!("u\tE\t-9\t-9\t{cn}\t10\t5\t900\n");
        let (rc, log, md) = screen("slice", &[&row]);
        assert_eq!(rc, 0, "{log}");
        let md = read(&md);
        assert!(
            md.contains("Genetic sex of E: not checked (step 16 (indexcov) could not read it: the BAM is not a whole genome: "),
            "{md}"
        );
        assert!(
            !md.contains("X-linked transmission from E: unresolved"),
            "{md}"
        );
    }
    // The sex reader skips a row of control spaces, so it is not a person.
    let (rc, log, md) = screen("one-and-blank", &[woman, "\x1c\n"]);
    assert_eq!(rc, 0, "{log}");
    assert!(!log.contains("WARNING: --sex-check"), "{log}");
    assert!(!read(&md).contains("reads male from E"), "{}", read(&md));
    // It also ends a line at a bare CR, so that starts another person.
    let woman_cr = woman.replace('\n', "\r");
    for (name, rows, people) in [
        ("two", [woman, man], "holds 2 samples (E, U)"),
        ("two-turned", [man, woman], "holds 2 samples (U, E)"),
        ("two-by-cr", [&woman_cr, man], "holds 2 samples (E, U)"),
    ] {
        let (rc, log, md) = screen(name, &rows);
        assert_ne!(rc, 0, "{log}");
        assert!(
            log.contains("--sex-check E: ") && log.contains(people),
            "{log}"
        );
        assert!(
            !std::path::Path::new(&md).exists(),
            "a report was written: {log}"
        );
    }
}

/// The members.tsv of one run of step 38. Only its bytes count here.
const MEMBERS: &str = "sample\tsex\tfather\tmother\tpartner\tin_pedigree\tsequenced\n\
                       A\tfemale\t\t\tB\tyes\tyes\nB\tmale\t\t\tA\tyes\tyes\n";

/// step 38's folder: members.tsv, relationships.tsv with one row for A and B
/// and sex_check.tsv, under the run mark `run` (`None`: the mark of that
/// members.tsv).
fn step_38(t: &Dir, name: &str, run: Option<&str>, row: [&str; 3]) -> String {
    std::fs::create_dir_all(t.path(name)).unwrap();
    let members = t.put(&format!("{name}/members.tsv"), MEMBERS);
    let own = og_pedigree::run_mark::of_members(&members).unwrap();
    let [rel, verdict, reason] = row;
    let mark = run.unwrap_or(&own);
    t.put(
        &format!("{name}/sex_check.tsv"),
        &format!("sample\tverdict\treason\trun\nA\tok\t\t{mark}\nB\tok\t\t{mark}\n"),
    );
    t.put(
        &format!("{name}/relationships.tsv"),
        &format!(
            "sample_a\tsample_b\tdeclared\texpected_relatedness\trelatedness\tibs0\tibs0_rate\tibs2\tsites\tverdict\treason\trun\n\
             A\tB\tpartners\t0.000\t{rel}\t10\t0.0010\t5000\t10000\t{verdict}\t{reason}\t{mark}\n"
        ),
    );
    t.path(name)
}

/// The report of the couple A and B of `ped`, with step 38's folder.
fn related_screen(f: &Fixture, t: &Dir, name: &str, ped: &str, folder: Option<&String>) -> String {
    let ped = t.put(&format!("{name}.ped.tsv"), ped);
    let none = t.put("none.vcf", HEAD);
    let (ca, cb) = (format!("A={none}"), format!("B={none}"));
    let out = t.path(&format!("{name}.out"));
    let mut args = vec![
        "--pedigree",
        &ped,
        "--genes",
        &f.genes,
        "--par-bed",
        &f.par,
        "--clinvar",
        &ca,
        "--clinvar",
        &cb,
    ];
    if let Some(dir) = folder {
        args.extend(["--family-dir", dir]);
    }
    args.extend(["--out-dir", &out]);
    let (rc, log) = og("screen", &args);
    assert_eq!(rc, 0, "{log}");
    read(&format!("{out}/couple_A_B.md"))
}

const RELATED: &str = "**The partners are related.**";
/// A and B are the children of two sisters.
const COUSINS: &str = "sample\tsex\tfather\tmother\tpartner\nA\tfemale\t.\tM1\tB\nB\tmale\t.\tM2\tA\n\
                       M1\tfemale\tGF\tGM\t.\nM2\tfemale\tGF\tGM\t.\n";
/// A and B are the grandchildren of two sisters: second cousins.
const SECOND_COUSINS: &str = "sample\tsex\tfather\tmother\tpartner\nA\tfemale\t.\tN1\tB\nB\tmale\t.\tN2\tA\n\
                              N1\tfemale\t.\tM1\t.\nN2\tfemale\t.\tM2\t.\n\
                              M1\tfemale\tGF\tGM\t.\nM2\tfemale\tGF\tGM\t.\n";

#[test]
fn related_partners_are_told_their_added_risk() {
    let f = Fixture::new();
    let t = Dir::new("related");
    let measured =
        |name: &str, rel, verdict, reason| step_38(&t, name, None, [rel, verdict, reason]);
    // somalier measures first cousins, the pedigree says nothing.
    let files = measured("m-cousins", "0.125", "ok", "third degree");
    let md = related_screen(&f, &t, "cousins", PED, Some(&files));
    assert!(
        md.contains(&format!(
            "{RELATED} A and B: somalier measures relatedness 0.125 (third degree), though the pedigree does \
             not declare them related."
        )),
        "{md}"
    );
    assert!(md.contains("Genetic counselling is advised whatever the screen finds."));
    assert!(
        md.contains(
            "## Shared findings in non-X-linked genes (related partners: relatedness 0.125, third degree)\n\n\
             Measured relatedness of A and B (somalier, step 38): 0.125 (third degree).\n"
        ),
        "{md}"
    );
    assert!(!md.contains("Relatedness of A and B"), "{md}");
    // The bin's lower edge is related; just below it is not.
    for (rel, related) in [("0.0884", true), ("0.0883", false), ("0.010", false)] {
        let files = measured(&format!("m-{rel}"), rel, "ok", "");
        let md = related_screen(&f, &t, rel, PED, Some(&files));
        assert_eq!(md.contains(RELATED), related, "{rel}: {md}");
        assert_eq!(
            md.contains("genes (related partners: "),
            related,
            "{rel}: {md}"
        );
        let how = if related {
            "third degree"
        } else {
            "below third degree; somalier does not tell more distant relatives, such as second cousins, apart \
             from unrelated partners"
        };
        assert!(
            md.contains(&format!("(somalier, step 38): {rel} ({how}).\n")),
            "{rel}: {md}"
        );
        assert!(!md.contains("Relatedness of A and B"), "{rel}: {md}");
    }
    // Both say so.
    let files = measured("m-both", "0.130", "ok", "third degree, as declared");
    let md = related_screen(&f, &t, "both", COUSINS, Some(&files));
    assert!(
        md.contains(&format!(
            "{RELATED} A and B: the pedigree declares them related (third degree) and somalier measures \
             relatedness 0.130 (third degree)."
        )),
        "{md}"
    );
    // Too few sites: not measured, and the report says so.
    let files = measured("m-few", "0.300", "not_checked", "compared at 40 sites");
    let md = related_screen(&f, &t, "few", PED, Some(&files));
    assert!(!md.contains(RELATED), "{md}");
    assert!(
        md.contains(
            "- Relatedness of A and B: not measured (compared at 40 sites). A couple related in a way the \
             pedigree does not say is not flagged."
        ),
        "{md}"
    );
}

#[test]
fn a_declared_related_couple_needs_no_step_38() {
    let f = Fixture::new();
    let t = Dir::new("related-declared");
    for (name, ped, degree) in [
        ("cousins", COUSINS, "third degree"),
        ("second", SECOND_COUSINS, "fourth degree or more distant"),
    ] {
        let md = related_screen(&f, &t, name, ped, None);
        assert!(
            md.contains(&format!(
                "{RELATED} A and B: the pedigree declares them related ({degree}). Related partners"
            )),
            "{md}"
        );
        assert!(
            md.contains("- Relatedness of A and B: not measured (there is no relationships.tsv from step 38).\n"),
            "{md}"
        );
    }
    // Unrelated in the pedigree, no table: only the gap and the residual line.
    let md = related_screen(&f, &t, "none", PED, None);
    assert!(!md.contains(RELATED), "{md}");
    assert!(
        md.contains("- Relatedness of A and B: not measured (there is no relationships.tsv from step 38). A couple"),
        "{md}"
    );
    assert!(!md.contains("Measured relatedness"), "{md}");
    assert!(
        md.contains(
            "- A variant both partners inherited from a common ancestor: partners who are related, or who come \
             from the same small community, can share one that is rare, private to the family or of uncertain \
             significance, and only ClinVar's pathogenic and likely pathogenic changes in the listed genes count \
             here. For partners who are second cousins or closer, ACMG suggests broader carrier testing (its \
             tier 4, near the whole exome) than this screen of listed genes."
        ),
        "{md}"
    );
}

#[test]
fn a_table_of_another_run_or_a_refused_family_measures_nothing() {
    let f = Fixture::new();
    let t = Dir::new("related-stale");
    let cousins = ["0.125", "ok", "third degree"];
    let stale = step_38(&t, "stale", Some(&"0".repeat(64)), cousins);
    let refused = step_38(
        &t,
        "refused",
        None,
        ["0.125", "mismatch", "declared partners"],
    );
    // The pair agrees, but step 38 refused the family for a sex.
    let sex = step_38(&t, "sex", None, cousins);
    let mark = og_pedigree::run_mark::of_members(format!("{sex}/members.tsv")).unwrap();
    t.put(
        "sex/sex_check.tsv",
        &format!("sample\tverdict\trun\nA\tok\t{mark}\nB\tmismatch\t{mark}\n"),
    );
    // A sex check that is there and gives no answer: a swap is not ruled out.
    let empty = step_38(&t, "empty-sex", None, cousins);
    t.put("empty-sex/sex_check.tsv", "");
    let other = step_38(&t, "other-sex", None, cousins);
    t.put(
        "other-sex/sex_check.tsv",
        &format!(
            "sample\tverdict\trun\nA\tok\t{0}\nB\tok\t{0}\n",
            "0".repeat(64)
        ),
    );
    // Control: a sex check of the same run that agrees leaves the value.
    let agrees = step_38(&t, "ok-sex", None, cousins);
    t.put(
        "ok-sex/sex_check.tsv",
        &format!("sample\tverdict\trun\nA\tok\t{mark}\nB\tok\t{mark}\n"),
    );
    let md = related_screen(&f, &t, "of-ok-sex", PED, Some(&agrees));
    assert!(md.contains("0.125"), "{md}");
    // Each file of the check alone, and with the check moved away for a new run.
    let unfinished = "step 38's check of this family is not finished";
    let mut lacks = Vec::new();
    for file in ["members.tsv", "relationships.tsv", "sex_check.tsv"] {
        let dir = step_38(&t, &format!("no-{file}"), None, cousins);
        std::fs::remove_file(format!("{dir}/{file}")).unwrap();
        lacks.push((format!("of-no-{file}"), dir));
    }
    let moved = step_38(&t, "moved", None, cousins);
    std::fs::create_dir_all(format!("{moved}/previous/1")).unwrap();
    for file in ["relationships.tsv", "sex_check.tsv"] {
        std::fs::rename(
            format!("{moved}/{file}"),
            format!("{moved}/previous/1/{file}"),
        )
        .unwrap();
    }
    lacks.push(("of-moved".to_owned(), moved));
    // Version 1.0.1 marked no run and wrote no sex table.
    let old = step_38(&t, "old", None, cousins);
    std::fs::remove_file(format!("{old}/sex_check.tsv")).unwrap();
    t.put(
        "old/relationships.tsv",
        "sample_a\tsample_b\trelatedness\tverdict\treason\nA\tB\t0.125\tok\tx\n",
    );
    let lacks = lacks.iter().map(|(n, d)| (n.as_str(), d, unfinished));
    for (name, files, why) in lacks.chain([
        ("of-empty-sex", &empty, unfinished),
        ("of-other-sex", &other, unfinished),
        ("of-stale", &stale, unfinished),
        (
            "of-old",
            &old,
            "relationships.tsv is not of the last run of step 38",
        ),
        (
            "of-refused",
            &refused,
            "step 38's check refused this family",
        ),
        ("of-sex", &sex, "step 38's check refused this family"),
    ]) {
        let md = related_screen(&f, &t, name, PED, Some(files));
        assert!(!md.contains(RELATED), "{name}: {md}");
        assert!(!md.contains("0.125"), "{name}: {md}");
        assert!(
            md.contains(&format!("- Relatedness of A and B: not measured ({why}")),
            "{name}: {md}"
        );
        // What the pedigree declares still counts.
        let md = related_screen(&f, &t, &format!("{name}-declared"), COUSINS, Some(files));
        assert!(
            md.contains(&format!(
                "{RELATED} A and B: the pedigree declares them related (third degree). Related"
            )),
            "{name}: {md}"
        );
    }
    // No check at all: as without the folder.
    let md = related_screen(&f, &t, "of-none", PED, Some(&t.path(".")));
    assert!(
        md.contains("not measured (there is no relationships.tsv from step 38)"),
        "{md}"
    );
    let ped = t.put("alone.tsv", PED);
    let (gone, out) = (t.path("gone"), t.path("alone"));
    let (rc, log) = og(
        "screen",
        &[
            "--pedigree",
            &ped,
            "--genes",
            &f.genes,
            "--par-bed",
            &f.par,
            "--family-dir",
            &gone,
            "--out-dir",
            &out,
        ],
    );
    assert_ne!(rc, 0, "{log}");
    assert!(log.contains("--family-dir: no folder"), "{log}");
}

#[test]
fn fxn_requires_a_called_genotype_for_each_supported_copy() {
    let t = Dir::new("fxn-genotype");
    let f = Fixture::new();
    let a = fxn_call("PASS", "12/80", "12-12/78-82")
        .replace("chrX", "chr9")
        .replace("1/1:", "0/1:");
    for (label, gt, expected) in [
        ("called", "0/1", "shared"),
        ("missing", "./.", "unresolved"),
        ("partial", "0/.", "unresolved"),
        ("phased", "0|.", "unresolved"),
        ("supported", "./1", "shared"),
        ("wrong-ploidy", "1", "unresolved"),
    ] {
        let b = a.replace("0/1:", &format!("{gt}:"));
        let (rows, report, _) = fxn_screen(&f, &t, label, &a, Some(&b));
        assert_eq!(cell(&rows, "FXN", "result"), expected, "{label}");
        if label != "called" {
            assert_eq!(cell(&rows, "FXN", "genotype_model"), ".");
            assert!(cell(&rows, "FXN", "findings_b").contains("genotype not called"));
            assert!(report.contains(if expected == "shared" {
                "1 expanded, 1 unresolved"
            } else {
                "0 expanded, 1 unresolved"
            }));
        }
    }
    let short = fxn_call(".", "12/20", "12-12/19-21");
    for (label, b) in [
        ("short-partial", short.replace("1/1:", "0/.:")),
        ("absent", short.replace("GT:", "").replace("1/1:", "")),
    ] {
        let (rows, _, _) = fxn_screen(&f, &t, label, &a, Some(&b));
        assert_eq!(cell(&rows, "FXN", "result"), "unresolved");
    }
    let (rows, _, _) = fxn_screen(&f, &t, "short-called", &a, Some(&short));
    assert_eq!(cell(&rows, "FXN", "result"), "one_partner");
}
