//! What a finding means for a child, beyond a recessive gene, and how sure
//! the call is: a gene that also causes a dominant condition, an X-linked
//! dominant gene, a male's call in a PAR when no PAR file is given, a
//! haploid call on an autosome, a call below step 06's floor, and the
//! condition ClinVar names for the allele. Each check reads the
//! repository's `assets/carrier_genes.tsv` at a gene's real place.

mod common;

use common::{Dir, HEAD, by_gene, cell, genes, og, read, repo};
use std::collections::HashMap;

const PED: &str = "sample\tsex\tfather\tmother\tpartner\nA\tfemale\t.\t.\tB\nB\tmale\t.\t.\tA\n";
const REVIEWED: &str = "criteria_provided,_multiple_submitters,_no_conflicts";
const FORMAT_HEAD: &str = "##fileformat=VCFv4.2\n\
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"q\">\n\
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"d\">\n";
const COLUMNS: &str = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n";

/// A ClinVar pathogenic hit of step 06 in the middle of `gene`, with its
/// FORMAT and sample fields as given, and CLNDN when `clndn` is not empty.
fn hit(gene: &str, format: &str, sample: &str, clndn: &str) -> String {
    let g = &genes(&repo("assets/carrier_genes.tsv"))[gene];
    let dn = if clndn.is_empty() {
        String::new()
    } else {
        format!(";CLNDN={clndn}")
    };
    format!(
        "{}\t{}\t9001\tA\tG\t.\tPASS\tGENEINFO={gene}:1;CLNSIG=Pathogenic;CLNREVSTAT={REVIEWED}{dn}\t{format}\t{sample}\n",
        g.chrom,
        (g.start + g.end) / 2
    )
}

/// `og couple screen` on A's and B's hits (A female, B male); `par`: pass
/// the repository's PAR file. The couple table by gene, and the report.
fn screen(
    t: &Dir,
    name: &str,
    a: &str,
    b: &str,
    par: bool,
) -> (HashMap<String, HashMap<String, String>>, String) {
    let ped = t.put(&format!("{name}/pedigree.tsv"), PED);
    let va = t.put(&format!("{name}/A.vcf"), a);
    let vb = t.put(&format!("{name}/B.vcf"), b);
    let out = t.path(&format!("{name}/out"));
    let genes = repo("assets/carrier_genes.tsv");
    let par_bed = repo("assets/par_grch38.bed");
    let (ca, cb) = (format!("A={va}"), format!("B={vb}"));
    let mut args = vec![
        "--pedigree",
        &ped,
        "--genes",
        &genes,
        "--clinvar",
        &ca,
        "--clinvar",
        &cb,
        "--out-dir",
        &out,
    ];
    if par {
        args.extend(["--par-bed", &par_bed]);
    }
    let (rc, log) = og("screen", &args);
    assert_eq!(rc, 0, "{log}");
    (
        by_gene(&format!("{out}/couple_A_B.tsv")),
        read(&format!("{out}/couple_A_B.md")),
    )
}

fn plain(rows: &[String]) -> String {
    format!("{HEAD}{}", rows.concat())
}

#[test]
fn gene_level_dominant_flag_does_not_assign_dominant_risk() {
    let t = Dir::new("dominant");
    let a = plain(&[
        hit(
            "MLH1",
            "GT:GQ:DP",
            "0/1:60:35",
            "Lynch_syndrome_1|not_provided",
        ),
        hit("CFTR", "GT:GQ:DP", "0/1:60:35", ""),
    ]);
    let b = plain(&[hit(
        "BRCA1",
        "GT:GQ:DP",
        "0/1:60:35",
        "Hereditary_breast_ovarian_cancer_syndrome",
    )]);
    let (rows, md) = screen(&t, "d", &a, &b, true);
    for gene in ["MLH1", "BRCA1"] {
        let why = cell(&rows, gene, "explanation");
        assert!(
            why.contains("disease-specific classification"),
            "{gene}: {why}"
        );
        assert_eq!(cell(&rows, gene, "result"), "one_partner");
        assert_eq!(
            cell(&rows, gene, "offspring_risk"),
            "condition-specific review"
        );
        assert!(md.contains(why), "the report says it too");
    }
    // ClinVar's condition for the allele is named, without its placeholder.
    let fa = cell(&rows, "MLH1", "findings_a");
    assert!(fa.ends_with(", Lynch syndrome 1"), "{fa}");
    assert!(!fa.contains("not provided"), "{fa}");
    assert!(
        cell(&rows, "BRCA1", "findings_b").ends_with(", Hereditary breast ovarian cancer syndrome")
    );
    // Control: a recessive gene with no dominant condition keeps its words.
    let cf = cell(&rows, "CFTR", "explanation");
    assert!(cf.contains("disease-specific classification"), "{cf}");
    assert_eq!(
        cell(&rows, "CFTR", "offspring_risk"),
        "condition-specific review"
    );
    assert!(
        cell(&rows, "CFTR", "findings_a").ends_with(", ClinVar 9001"),
        "no CLNDN, no condition"
    );
}

#[test]
fn two_copies_without_a_disease_assignment_need_review() {
    let t = Dir::new("dominant-hom");
    let a = plain(&[hit("LDLR", "GT:GQ:DP", "1/1:60:35", "")]);
    let b = plain(&[]);
    let (rows, md) = screen(&t, "h", &a, &b, true);
    let why = cell(&rows, "LDLR", "explanation");
    assert_eq!(cell(&rows, "LDLR", "result"), "one_partner");
    assert_eq!(
        cell(&rows, "LDLR", "offspring_risk"),
        "condition-specific review"
    );
    assert!(why.contains("disease-specific classification"), "{why}");
    assert!(md.contains(why), "the report says it too");
}

#[test]
fn two_changes_in_a_gene_need_phasing() {
    let t = Dir::new("dominant-two");
    let second = hit("LDLR", "GT:GQ:DP", "0/1:60:35", "").replacen("\tA\tG\t", "\tC\tT\t", 1);
    let a = plain(&[hit("LDLR", "GT:GQ:DP", "0/1:60:35", ""), second]);
    let (rows, _) = screen(&t, "t", &a, &plain(&[]), true);
    let why = cell(&rows, "LDLR", "explanation");
    assert_eq!(
        cell(&rows, "LDLR", "offspring_risk"),
        "condition-specific review"
    );
    assert!(
        why.contains("Multiple findings in one partner may require phasing"),
        "{why}"
    );
    // One finding has no phase caveat.
    let (rows, _) = screen(
        &t,
        "o",
        &plain(&[hit("LDLR", "GT:GQ:DP", "0/1:60:35", "")]),
        &plain(&[]),
        true,
    );
    assert!(rows.contains_key("LDLR"));
    assert!(!cell(&rows, "LDLR", "explanation").contains("phasing"));
}

#[test]
fn both_partners_in_one_x_linked_recessive_gene_give_the_daughters_risk() {
    let t = Dir::new("xl-both");
    // A is female, B male: OTC is X-linked recessive.
    let b = plain(&[hit(
        "OTC",
        "GT:GQ:DP",
        "1:60:30",
        "Ornithine_transcarbamylase_deficiency",
    )]);
    let (rows, md) = screen(
        &t,
        "het",
        &plain(&[hit(
            "OTC",
            "GT:GQ:DP",
            "0/1:60:30",
            "Ornithine_transcarbamylase_deficiency",
        )]),
        &b,
        true,
    );
    assert_eq!(
        cell(&rows, "OTC", "offspring_risk"),
        "A: each child 1 in 2 to inherit; B: every daughter inherits; daughters 1 in 2, can be affected"
    );
    let why = cell(&rows, "OTC", "explanation");
    assert!(
        why.contains(
            "every daughter inherits B's changed X, and has a 1 in 2 chance of inheriting A's too"
        ),
        "{why}"
    );
    assert!(md.contains(why), "the report says it too");
    let (rows, _) = screen(
        &t,
        "hom",
        &plain(&[hit(
            "OTC",
            "GT:GQ:DP",
            "1/1:60:30",
            "Ornithine_transcarbamylase_deficiency",
        )]),
        &b,
        true,
    );
    assert!(
        cell(&rows, "OTC", "offspring_risk").ends_with("; every daughter can be affected"),
        "{}",
        cell(&rows, "OTC", "offspring_risk")
    );
    // Control: one partner alone keeps its own line.
    let (rows, _) = screen(&t, "one", &plain(&[]), &b, true);
    assert_eq!(
        cell(&rows, "OTC", "offspring_risk"),
        "B: every daughter inherits"
    );
}

/// Females with one changed copy can have signs of some X-linked
/// "recessive" conditions (OTC, DMD, ABCD1, F8, F9): the mother herself, or
/// a daughter of either partner.
#[test]
fn an_x_linked_recessive_line_says_females_with_one_copy_can_have_signs() {
    const SIGNS: &str = "Females with one changed copy can have signs of some X-linked conditions; ask a clinician about health implications for carriers.";
    let t = Dir::new("xl-signs");
    let otc = |gt: &str| {
        plain(&[hit(
            "OTC",
            "GT:GQ:DP",
            gt,
            "Ornithine_transcarbamylase_deficiency",
        )])
    };
    // A is female, B male.
    let (rows, md) = screen(&t, "mother", &otc("0/1:60:30"), &plain(&[]), true);
    let why = cell(&rows, "OTC", "explanation");
    assert!(why.contains(SIGNS), "{why}");
    assert!(md.contains(SIGNS), "the report says it too");
    let (rows, _) = screen(&t, "father", &plain(&[]), &otc("1:60:30"), true);
    let why = cell(&rows, "OTC", "explanation");
    assert!(why.contains("Every daughter inherits it."), "{why}");
    assert!(why.contains(SIGNS), "{why}");
}

#[test]
fn two_couples_with_one_file_name_are_refused() {
    let t = Dir::new("collide");
    let ped = t.put(
        "pedigree.tsv",
        "sample\tsex\tfather\tmother\tpartner\nA\tfemale\t.\t.\tB_C\nB_C\tmale\t.\t.\tA\n\
         A_B\tfemale\t.\t.\tC\nC\tmale\t.\t.\tA_B\n",
    );
    let v = t.put(
        "hits.vcf",
        &plain(&[hit("CFTR", "GT:GQ:DP", "0/1:60:35", "")]),
    );
    let out = t.path("out");
    let genes = repo("assets/carrier_genes.tsv");
    let mut args = vec!["--pedigree", &ped, "--genes", &genes, "--out-dir", &out];
    let cv: Vec<String> = ["A", "B_C", "A_B", "C"]
        .iter()
        .map(|s| format!("{s}={v}"))
        .collect();
    for c in &cv {
        args.extend(["--clinvar", c]);
    }
    let (rc, log) = og("screen", &args);
    assert_eq!(rc, 2, "{log}");
    assert!(log.contains("would both write couple_A_B_C.tsv"), "{log}");
    assert!(!std::path::Path::new(&format!("{out}/couple_A_B_C.tsv")).exists());
}

#[test]
fn the_list_marks_every_recessive_gene_that_also_has_a_dominant_condition() {
    let list = genes(&repo("assets/carrier_genes.tsv"));
    // The ACMG secondary findings genes keep the value of that list.
    let mut acmg = 0;
    for line in read(&repo("assets/acmg_sf.tsv")).lines() {
        let c: Vec<&str> = line.split('\t').collect();
        if line.starts_with('#') || !matches!(c[2], "AD" | "SD") {
            continue;
        }
        if let Some(g) = list.get(c[0]).filter(|g| g.inheritance == "AR") {
            assert_eq!(g.dominant, c[2], "{}: the value acmg_sf.tsv gives", c[0]);
            acmg += 1;
        }
    }
    assert!(acmg > 40, "{acmg}");
    // Genes whose dominant disease is not on the ACMG list. Orphanet gives
    // SOD1, RHO and PROC only disorders that can be dominant or recessive.
    for g in [
        "PTPN11", "SOD1", "PSEN1", "RHO", "SCN1A", "FH", "ATM", "PROC", "RAD51C", "SDHA", "GCK",
        "NOTCH3", "OPA1", "MFN2", "VCP", "FUS", "KCNQ2", "ANK1", "VWF", "COL4A3", "COL4A4", "GJB2",
        // Familial ovarian cancer, which Orphanet does not give the gene.
        "BRIP1",
    ] {
        assert_eq!(list[g].inheritance, "AR", "{g}");
        assert_eq!(list[g].dominant, "AD", "{g}");
    }
    assert_eq!(list["PROS1"].dominant, "SD", "protein S deficiency");
    // Recessive only: one changed copy is a carrier finding.
    for g in [
        "CFTR", "HEXA", "PAH", "GAA", "ATP7B", "SMN1", "GALT", "CYP21A2",
    ] {
        assert_eq!(list[g].inheritance, "AR", "{g}");
        assert_eq!(list[g].dominant, ".", "{g}");
    }
    for (n, g) in &list {
        let fits = match g.dominant.as_str() {
            "." => true,
            "AD" | "SD" => g.inheritance == "AR",
            "XLD" => g.inheritance == "XL",
            _ => false,
        };
        assert!(fits, "{n}: {} on {}", g.dominant, g.inheritance);
    }
}

#[test]
fn x_linked_dominant_genes_read_that_a_daughter_can_be_affected() {
    let list = genes(&repo("assets/carrier_genes.tsv"));
    for g in ["MECP2", "CDKL5", "IKBKG", "OFD1", "PCDH19"] {
        assert_eq!(
            list[g].inheritance, "XLD",
            "{g}: its main disorder is dominant"
        );
    }
    for g in ["GJB1", "GLA", "PLP1", "FMR1"] {
        assert_eq!(list[g].inheritance, "XL", "{g} stays XL");
        assert_eq!(list[g].dominant, "XLD", "{g}: females can show signs");
    }
    assert_eq!(list["OTC"].dominant, ".");
    let t = Dir::new("xld");
    let a = plain(&[
        hit("MECP2", "GT:GQ:DP", "0/1:60:30", "Rett_syndrome"),
        hit("GLA", "GT:GQ:DP", "0/1:60:35", ""),
    ]);
    let b = plain(&[
        hit(
            "PCDH19",
            "GT:GQ:DP",
            "1:60:30",
            "PCDH19_clustering_epilepsy",
        ),
        hit(
            "OTC",
            "GT:GQ:DP",
            "1:60:30",
            "Ornithine_transcarbamylase_deficiency",
        ),
    ]);
    let (rows, _) = screen(&t, "x", &a, &b, true);
    let mecp2 = cell(&rows, "MECP2", "explanation");
    assert!(
        mecp2.contains("a daughter or a son who inherits it can be affected")
            && !mecp2.contains("carrier"),
        "{mecp2}"
    );
    assert_eq!(cell(&rows, "MECP2", "inheritance"), "XLD");
    assert_eq!(
        cell(&rows, "MECP2", "offspring_risk"),
        "A: each child 1 in 2, can be affected"
    );
    let pcdh19 = cell(&rows, "PCDH19", "explanation");
    assert!(
        pcdh19.contains("Every daughter inherits the paternal PCDH19 change")
            && !pcdh19.contains("carrier"),
        "{pcdh19}"
    );
    let gla = cell(&rows, "GLA", "explanation");
    assert!(gla.contains("disease-specific classification"), "{gla}");
    assert_eq!(cell(&rows, "GLA", "inheritance"), ".");
    // Control: a recessive X-linked gene with no dominant disorder.
    let otc = cell(&rows, "OTC", "explanation");
    assert!(
        otc.contains("Every daughter inherits it") && !otc.contains("show signs"),
        "{otc}"
    );
    assert_eq!(cell(&rows, "OTC", "result"), "x_linked");
}

#[test]
fn a_male_lethal_x_linked_dominant_change_names_pregnancy_loss() {
    // Focal dermal hypoplasia (PORCN): a male conceptus who inherits the
    // change is presumed lost, so a liveborn son is usually unaffected.
    let t = Dir::new("xld-male-lethal");
    let a = plain(&[hit(
        "PORCN",
        "GT:GQ:DP",
        "0/1:60:35",
        "Focal_dermal_hypoplasia",
    )]);
    let (rows, _) = screen(&t, "porcn", &a, &plain(&[]), true);
    let why = cell(&rows, "PORCN", "explanation");
    for part in [
        "Each pregnancy has a 1 in 2 chance of inheriting it",
        "A daughter who inherits it can be affected",
        "A male pregnancy that inherits it usually ends in miscarriage",
        "a liveborn son is usually unaffected",
    ] {
        assert!(why.contains(part), "{part}: {why}");
    }
    assert!(
        !why.contains("a daughter or a son who inherits it can be affected"),
        "{why}"
    );
    assert_eq!(
        cell(&rows, "PORCN", "offspring_risk"),
        "A: each pregnancy 1 in 2; male pregnancies that inherit it usually lost"
    );
    // Control: Rett syndrome (MECP2) keeps the general text.
    let a = plain(&[hit("MECP2", "GT:GQ:DP", "0/1:60:30", "Rett_syndrome")]);
    let (rows, _) = screen(&t, "mecp2", &a, &plain(&[]), true);
    let why = cell(&rows, "MECP2", "explanation");
    assert!(
        why.contains("a daughter or a son who inherits it can be affected"),
        "{why}"
    );
    assert!(!why.contains("miscarriage"), "{why}");
}

#[test]
fn without_a_par_file_a_male_call_in_par1_is_one_copy_and_outside_hemizygous() {
    let list = genes(&repo("assets/carrier_genes.tsv"));
    let par = og_pedigree::Par::read(Some(&repo("assets/par_grch38.bed"))).unwrap();
    let in_par = |g: &str| par.contains(&list[g].chrom, (list[g].start + list[g].end) / 2);
    assert!(in_par("CSF2RA") && !in_par("DMD"));
    let t = Dir::new("par");
    let a = plain(&[hit("CSF2RA", "GT:GQ:DP", "0/1:60:35", "")]);
    let b = plain(&[
        hit("CSF2RA", "GT:GQ:DP", "0/1:60:35", ""),
        hit("DMD", "GT:GQ:DP", "1/1:60:35", ""),
    ]);
    for with_file in [false, true] {
        let (rows, _) = screen(
            &t,
            if with_file { "file" } else { "none" },
            &a,
            &b,
            with_file,
        );
        assert_eq!(
            cell(&rows, "CSF2RA", "offspring_risk"),
            "condition-specific review",
            "PAR file given: {with_file}"
        );
        assert!(cell(&rows, "CSF2RA", "findings_b").contains(" het, "));
        assert!(cell(&rows, "DMD", "findings_b").contains(" hemizygous, "));
        assert_eq!(
            cell(&rows, "DMD", "offspring_risk"),
            "condition-specific review"
        );
    }
}

/// A male has one X outside the PARs, so a call with a reference allele
/// beside an alt one there is no hemizygous change: it is flagged as
/// unexpected and never modeled, even for a condition the panel supports.
/// An all-alt call stays hemizygous.
#[test]
fn a_male_mixed_call_outside_the_pars_is_not_hemizygous() {
    let t = Dir::new("male-mixed");
    let a = plain(&[]);
    let dmd = "Duchenne_and_Becker_muscular_dystrophy";
    for (i, gt) in ["0/1", "0|1"].iter().enumerate() {
        let b = plain(&[hit("DMD", "GT:GQ:DP", &format!("{gt}:60:35"), dmd)]);
        let (rows, _) = screen(&t, &format!("mixed{i}"), &a, &b, true);
        let fb = cell(&rows, "DMD", "findings_b");
        assert!(
            fb.contains(
                "heterozygous call on a male X or Y outside the PARs (unexpected for one copy: \
                 check the call or the sex chromosomes)"
            ),
            "{fb}"
        );
        assert!(!fb.contains(" hemizygous,"), "{fb}");
        assert_ne!(
            cell(&rows, "DMD", "offspring_risk"),
            "B: every daughter inherits",
            "a mixed call is not modeled"
        );
    }
    // Control: the same site called 1/1 is hemizygous and modeled.
    let b = plain(&[hit("DMD", "GT:GQ:DP", "1/1:60:35", dmd)]);
    let (rows, _) = screen(&t, "allalt", &a, &b, true);
    assert!(cell(&rows, "DMD", "findings_b").contains(" hemizygous,"));
    assert_eq!(
        cell(&rows, "DMD", "offspring_risk"),
        "B: every daughter inherits"
    );
}

#[test]
fn a_haploid_call_on_an_autosome_is_one_copy() {
    let t = Dir::new("haploid");
    let a = plain(&[hit("CFTR", "GT:GQ:DP", "0/1:60:30", "Cystic_fibrosis")]);
    let b = plain(&[hit("CFTR", "GT:GQ:DP", "1:60:35", "Cystic_fibrosis")]);
    let (rows, _) = screen(&t, "one", &a, &b, true);
    assert_eq!(
        cell(&rows, "CFTR", "offspring_risk"),
        "condition-specific review"
    );
    let fb = cell(&rows, "CFTR", "findings_b");
    assert!(
        fb.contains("one copy, a haploid call (1)") && !fb.contains(" hom"),
        "{fb}"
    );
    // Control: two copies are still two.
    let (rows, _) = screen(
        &t,
        "two",
        &a,
        &plain(&[hit("CFTR", "GT:GQ:DP", "1/1:60:30", "Cystic_fibrosis")]),
        true,
    );
    assert_eq!(
        cell(&rows, "CFTR", "offspring_risk"),
        "1 in 2 inherit both changes (conditional)"
    );
    // A male's haploid call in PAR1 is one copy too, not hemizygous.
    let a = plain(&[hit("CSF2RA", "GT:GQ:DP", "0/1:60:35", "")]);
    let (rows, _) = screen(
        &t,
        "par",
        &a,
        &plain(&[hit("CSF2RA", "GT:GQ:DP", "1:60:35", "")]),
        true,
    );
    assert_eq!(
        cell(&rows, "CSF2RA", "offspring_risk"),
        "condition-specific review"
    );
    let fb = cell(&rows, "CSF2RA", "findings_b");
    assert!(fb.contains("one copy, a haploid call (1)"), "{fb}");
}

#[test]
fn an_array_match_alone_does_not_supply_a_partner_carrier_call() {
    let t = Dir::new("array-review");
    let confirmed = plain(&[hit("CFTR", "GT:GQ:DP", "0/1:60:35", "")]);
    let array = plain(&[hit("CFTR", "GT:GQ:DP", "0/1:60:35", "")]).replacen(
        "#CHROM",
        "##source=OwnGenome-chip-to-vcf\n#CHROM",
        1,
    );
    let (rows, report) = screen(&t, "array", &confirmed, &array, true);
    assert!(report.contains("Genotyping array call"), "{report}");
    assert!(
        rows.get("CFTR")
            .is_none_or(|row| row["offspring_risk"] != "1 in 4 per pregnancy")
    );
    // Only the measured call reaches the table.
    assert_eq!(cell(&rows, "CFTR", "result"), "one_partner");
    assert!(cell(&rows, "CFTR", "findings_a").contains("ClinVar 9001"));
    assert!(!cell(&rows, "CFTR", "findings_b").contains("ClinVar 9001"));
}

#[test]
fn an_array_partner_without_hits_is_not_read_as_a_negative_screen() {
    let t = Dir::new("array-scope");
    let carrier = plain(&[hit("CFTR", "GT:GQ:DP", "0/1:60:35", "")]);
    let array = plain(&[]).replacen("#CHROM", "##source=OwnGenome-chip-to-vcf\n#CHROM", 1);
    let gap = "ClinVar screen of B: genotyping array data. Only the array's preselected sites were tested, \
               so no finding in a gene is not a negative carrier result for B.";
    let mark = "B's ClinVar screen read genotyping array data: only the array's preselected sites were \
                tested, so B's carrier status in this gene is unknown.";
    let (rows, report) = screen(&t, "array", &carrier, &array, true);
    assert_eq!(cell(&rows, "CFTR", "result"), "one_partner");
    assert!(report.contains(&format!("- {gap}")), "{report}");
    assert!(
        cell(&rows, "CFTR", "explanation").ends_with(mark),
        "{rows:?}"
    );
    assert!(report.contains(mark), "{report}");
    assert!(
        report.contains("| B | 0 / 0 (genotyping array: its preselected sites only) |"),
        "{report}"
    );
    // Control: the same empty file from sequencing is an ordinary negative.
    let (rows, report) = screen(&t, "sequenced", &carrier, &plain(&[]), true);
    assert_eq!(cell(&rows, "CFTR", "result"), "one_partner");
    assert!(!report.contains("genotyping array"), "{report}");
    assert!(!cell(&rows, "CFTR", "explanation").contains("genotyping array"));
}

#[test]
fn a_same_gene_hold_blocks_the_model_without_hiding_supported_findings() {
    let t = Dir::new("same-gene-hold");
    let confirmed = hit("CFTR", "GT:GQ:DP", "0/1:60:35", "Cystic_fibrosis");
    let alternate = confirmed.replacen("\t9001\tA\tG\t", "\t9002\tA\tT\t", 1);
    // Our in-memory array mark on a record of the user's own VCF is not ours:
    // the pair reads as it does without the mark.
    let marked = alternate.replacen(";CLNSIG=", ";PGP_OWNGENOME_ARRAY;CLNSIG=", 1);
    assert_ne!(marked, alternate);
    let missing_quality = alternate.replace("GT:GQ:DP\t0/1:60:35", "GT\t0/1");
    let other_gene = hit("GJB2", "GT", "0/1", "");
    let b = plain(std::slice::from_ref(&confirmed));
    for (label, a, model, odds, hold) in [
        (
            "other-gene",
            format!("{HEAD}{confirmed}{other_gene}"),
            "ar_het_cross",
            "1 in 4 inherit both changes (conditional)",
            "in GJB2: No genotype quality or read depth. Confirm with clinical testing",
        ),
        (
            "same-gene-missing-quality",
            format!("{HEAD}{confirmed}{missing_quality}"),
            ".",
            "condition-specific review",
            "A>T het in CFTR: No genotype quality or read depth. Confirm with clinical testing",
        ),
    ] {
        let (rows, report) = screen(&t, label, &a, &b, true);
        assert_eq!(cell(&rows, "CFTR", "result"), "shared", "{label}");
        for partner in ["findings_a", "findings_b"] {
            let finding = cell(&rows, "CFTR", partner);
            assert!(finding.contains("ClinVar 9001"), "{label}: {finding}");
            assert!(!finding.contains("A>T"), "{label}: {finding}");
        }
        assert!(report.contains(hold), "{label}: {report}");
        assert_eq!(cell(&rows, "CFTR", "genotype_model"), model, "{label}");
        assert_eq!(cell(&rows, "CFTR", "offspring_risk"), odds, "{label}");
    }
    let read = |a: &str| screen(&t, "array-mark", &format!("{HEAD}{a}{confirmed}"), &b, true);
    let (rows, report) = read(&marked);
    assert!(!report.contains("Genotyping array call"), "{report}");
    assert_eq!((rows, report), read(&alternate));
}

#[test]
fn a_call_below_the_floor_is_marked_low_confidence_and_still_counts() {
    let t = Dir::new("low");
    let weak = format!(
        "{FORMAT_HEAD}{COLUMNS}{}",
        hit("CFTR", "GT:GQ:DP", "0/1:1:1", "Cystic_fibrosis")
    );
    let strong = format!(
        "{FORMAT_HEAD}{COLUMNS}{}",
        hit("CFTR", "GT:GQ:DP", "0/1:99:40", "Cystic_fibrosis")
    );
    let (rows, md) = screen(&t, "low", &weak, &strong, true);
    assert_eq!(cell(&rows, "CFTR", "result"), "shared", "it still counts");
    assert!(
        cell(&rows, "CFTR", "findings_a")
            .ends_with(", low-confidence call (GQ 1, DP 1): check the reads")
    );
    assert!(!cell(&rows, "CFTR", "findings_b").contains("low-confidence"));
    assert_eq!(cell(&rows, "CFTR", "genotype_model"), ".");
    let why = cell(&rows, "CFTR", "explanation");
    assert!(
        why.contains("A low-confidence call needs confirmation"),
        "{why}"
    );
    assert!(md.contains("| A | 1 / 1 (1 low-confidence) |"), "{md}");
    // Control: the run's own floor (the file's ##PGP_CALL_FLOOR line) of 0 marks nothing.
    let floor0 = format!(
        "{FORMAT_HEAD}##PGP_CALL_FLOOR=GQ=0,DP=0\n{COLUMNS}{}",
        hit("CFTR", "GT:GQ:DP", "0/1:1:1", "Cystic_fibrosis")
    );
    let (rows, _) = screen(&t, "floor0", &floor0, &strong, true);
    assert!(!cell(&rows, "CFTR", "findings_a").contains("low-confidence"));
    assert!(!cell(&rows, "CFTR", "explanation").contains("low-confidence"));
    assert_eq!(cell(&rows, "CFTR", "genotype_model"), "ar_het_cross");
}

#[test]
fn genes_marks_the_genes_whose_disorders_can_be_dominant() {
    let t = Dir::new("genes-xld");
    let par = repo("assets/par_grch38.bed");
    let gtf = t.put(
        "g.gtf",
        &[
            ("DOMX", "chrX", 5000000, 5000100),
            ("MIXX", "chrX", 6000000, 6000100),
            ("MECP2", "chrX", 7000000, 7000100),
            ("RECX", "chrX", 8000000, 8000100),
            ("AUT1", "chr3", 10, 20),
            ("REC1", "chr3", 110, 120),
            ("TWO1", "chr3", 210, 220),
            ("BOTH1", "chr3", 310, 320),
            ("SEMI1", "chr3", 410, 420),
            ("SFSD1", "chr3", 510, 520),
            ("DOM1", "chr3", 610, 620),
        ]
        .iter()
        .map(|(g, c, s, e)| {
            format!("{c}\tHAVANA\tgene\t{s}\t{e}\t.\t+\t.\tgene_id \"X\"; gene_name \"{g}\";\n")
        })
        .collect::<String>(),
    );
    let one = |m: &str| format!("<TypeOfInheritance><Name>{m}</Name></TypeOfInheritance>");
    let modes = [
        ("1", one("X-linked dominant")),
        ("2", one("X-linked recessive")),
        ("3", one("Autosomal recessive")),
        ("4", one("Autosomal dominant")),
        (
            "5",
            one("Autosomal dominant") + &one("Autosomal recessive") + &one("Unknown"),
        ),
        ("6", one("Semi-dominant")),
    ];
    let p9 = t.put(
        "p9.xml",
        &format!(
            "<JDBOR><DisorderList>{}</DisorderList></JDBOR>",
            modes
                .iter()
                .map(|(c, m)| format!(
                    "<Disorder><OrphaCode>{c}</OrphaCode><TypeOfInheritanceList>{m}</TypeOfInheritanceList></Disorder>"
                ))
                .collect::<String>()
        ),
    );
    let dis = |code: &str, name: &str, sym: &str| {
        format!(
            "<Disorder><OrphaCode>{code}</OrphaCode><Name>{name}</Name><DisorderGeneAssociationList>\
             <DisorderGeneAssociation><Gene><Symbol>{sym}</Symbol></Gene><DisorderGeneAssociationType><Name>\
             Disease-causing germline mutation(s) in</Name></DisorderGeneAssociationType>\
             <DisorderGeneAssociationStatus><Name>Assessed</Name></DisorderGeneAssociationStatus>\
             </DisorderGeneAssociation></DisorderGeneAssociationList></Disorder>"
        )
    };
    let p6 = t.put(
        "p6.xml",
        &format!(
            "<JDBOR date=\"2026-01-02 03:04:05\"><DisorderList>{}</DisorderList></JDBOR>",
            [
                dis("1", "Dominant only", "DOMX"),
                dis("1", "Z dominant", "MIXX"),
                dis("2", "A recessive", "MIXX"),
                dis("1", "Z rett", "MECP2"),
                dis("2", "A recessive mecp2", "MECP2"),
                dis("2", "Recessive only", "RECX"),
                dis("3", "Autosomal one", "AUT1"),
                dis("3", "Recessive autosomal", "REC1"),
                // Its dominant disorder comes first in the product.
                dis("4", "A dominant disorder", "TWO1"),
                dis("3", "The recessive disorder", "TWO1"),
                dis("5", "Either way", "BOTH1"),
                dis("3", "Recessive beside semi", "SEMI1"),
                dis("6", "Semi", "SEMI1"),
                dis("3", "Recessive beside listed", "SFSD1"),
                dis("4", "Dominant beside listed", "SFSD1"),
                dis("4", "Dominant and nothing else", "DOM1"),
            ]
            .concat()
        ),
    );
    let seed = t.put(
        "seed.tsv",
        "gene\tchrom\tstart\tend\tinheritance\tlists\tcondition\tseverity\tdominant\n\
         AUT1\t.\t0\t0\tAR\tOrphanet\tx\t.\tAD\nSFSD1\t.\t0\t0\tAR\tOrphanet\tx\t.\tSD\n",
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
    let row = |n: &str| {
        (
            g[n].inheritance.as_str(),
            g[n].dominant.as_str(),
            g[n].condition.as_str(),
        )
    };
    assert_eq!(row("DOMX"), ("XLD", ".", "Dominant only"));
    assert_eq!(
        row("MIXX"),
        ("XL", "XLD", "A recessive; and 1 other"),
        "mixed: XL, females can show signs"
    );
    assert_eq!(
        row("MECP2"),
        ("XLD", ".", "Z rett; and 1 other"),
        "a named mixed gene is XLD, named by its dominant disorder"
    );
    assert_eq!(row("RECX"), ("XL", ".", "Recessive only"));
    assert_eq!(
        row("AUT1"),
        ("AR", "AD", "Autosomal one"),
        "the AD mark is kept"
    );
    assert_eq!(row("REC1"), ("AR", ".", "Recessive autosomal"));
    assert_eq!(
        row("TWO1"),
        ("AR", "AD", "The recessive disorder"),
        "a dominant disorder marks the gene and does not name it"
    );
    assert_eq!(
        row("BOTH1"),
        ("AR", "AD", "Either way"),
        "one disorder can be both"
    );
    assert_eq!(row("SEMI1"), ("AR", "AD", "Recessive beside semi"));
    assert_eq!(
        row("SFSD1"),
        ("AR", "SD", "Recessive beside listed"),
        "a value of the input table comes first"
    );
    assert!(
        !g.contains_key("DOM1"),
        "a gene with only a dominant disorder is not listed"
    );
    assert!(read(&new).contains("\tseverity\tdominant\n"));
}
