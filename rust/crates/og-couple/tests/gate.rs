//! Synthetic release-gate regressions for condition and input evidence.

mod common;

use common::{Dir, by_gene, cell, og, read, repo};

const COLUMNS: &str = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT";
const PED: &str = "sample\tsex\tfather\tmother\tpartner\nA\tfemale\t.\t.\tB\nB\tmale\t.\t.\tA\n";

fn vcf(samples: &str, records: &str) -> String {
    format!("##fileformat=VCFv4.2\n{COLUMNS}\t{samples}\n{records}")
}

/// An ExpansionHunter record of a call that settles a normal size.
fn normal_repeat(locus: &str) -> String {
    let call = "0/0:9/9:9-9/9-9";
    format!("chr9\t1\t.\tG\t<STR>\t.\tPASS\tVARID={locus}\tGT:REPCN:REPCI\t{call}\n")
}

fn run(t: &Dir, a: &str, b: &str, opts: &[&str]) -> (u8, String) {
    let ped = t.put("ped.tsv", PED);
    let a = format!("A={}", t.put("a.vcf", a));
    let b = format!("B={}", t.put("b.vcf", b));
    let genes = repo("assets/carrier_genes.tsv");
    let out = t.path("out");
    let mut args = vec![
        "--pedigree",
        &ped,
        "--genes",
        &genes,
        "--clinvar",
        &a,
        "--clinvar",
        &b,
        "--out-dir",
        &out,
    ];
    args.extend_from_slice(opts);
    og("screen", &args)
}

fn hit(site: &str, gene: &str, condition: &str, genotype: &str) -> String {
    format!(
        "{site}\t.\tPASS\tGENEINFO={gene}:1;CLNSIG=Pathogenic;CLNDN={condition}\tGT:GQ:DP\t{genotype}\n"
    )
}

#[test]
fn a1_conditions_and_modes_do_not_follow_the_gene_symbol() {
    let t = Dir::new("gate-a1");
    let dominant = hit(
        "chr13\t20189359\t17011\tG\tA",
        "GJB2",
        "Palmoplantar_keratoderma_with_deafness",
        "0/1:60:30",
    );
    let recessive = hit(
        "chr13\t20189500\t.\tAG\tA",
        "GJB2",
        "Deafness,_autosomal_recessive_1A;CLNDISDB=OMIM:220290",
        "0/1:60:30",
    );
    let vhl = hit(
        "chr3\t10149921\t2232\tC\tT",
        "VHL",
        "Chuvash_erythrocytosis",
        "0/1:60:30",
    );
    let a = vcf("A", &(dominant.clone() + &vhl));
    for b in [vcf("B", ""), vcf("B", &recessive)] {
        let (rc, log) = run(&t, &a, &b, &[]);
        assert_eq!(rc, 0, "{log}");
        let rows = by_gene(&t.path("out/couple_A_B.tsv"));
        assert_eq!(
            cell(&rows, "GJB2", "offspring_risk"),
            "condition-specific review"
        );
        assert_eq!(cell(&rows, "GJB2", "genotype_model"), ".");
        assert!(cell(&rows, "VHL", "findings_a").contains("10149921"));
        assert!(!cell(&rows, "VHL", "explanation").contains("dominant"));
    }
    let projected = dominant.replace(
        "Palmoplantar_keratoderma_with_deafness",
        "Deafness,_autosomal_recessive_1A;CLNDISDB=OMIM:220290",
    );
    let (rc, log) = run(&t, &vcf("A", &projected), &vcf("B", &recessive), &[]);
    assert_eq!(rc, 0, "{log}");
    let rows = by_gene(&t.path("out/couple_A_B.tsv"));
    assert_eq!(cell(&rows, "GJB2", "genotype_model"), ".");

    let (rc, log) = run(&t, &vcf("A", &recessive), &vcf("B", &recessive), &[]);
    assert_eq!(rc, 0, "{log}");
    let rows = by_gene(&t.path("out/couple_A_B.tsv"));
    assert_eq!(cell(&rows, "GJB2", "genotype_model"), "ar_het_cross");
    assert!(cell(&rows, "GJB2", "offspring_risk").contains("inherit both changes (conditional)"));
}

#[test]
fn a2_a_nested_exon_belongs_only_to_its_named_gene() {
    let t = Dir::new("gate-a2");
    let a = vcf("A", "");
    let chat = hit(
        "chr10\t49640170\t.\tA\tG",
        "CHAT",
        "CHAT-related_disorder",
        "0/1:60:30",
    );
    let b = vcf("B", &chat);
    let nested = "chr10\t49611000\t.\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=49611100\tGT\t0/1\n";
    let host = "chr10\t49640000\t.\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=49640100\tGT\t0/1\n";
    let exons = t.put(
        "exons.bed",
        "chr10\t49611000\t49611100\tSLC18A3\nchr10\t49640000\t49640100\tCHAT\n",
    );
    for (record, result, finding) in [
        (nested, "one_partner", "."),
        (host, "shared", "Delly candidate"),
    ] {
        let delly = format!("A={}", t.put("delly.vcf", &vcf("A", record)));
        let (rc, log) = run(&t, &a, &b, &["--delly", &delly, "--exons", &exons]);
        assert_eq!(rc, 0, "{log}");
        let rows = by_gene(&t.path("out/couple_A_B.tsv"));
        assert_eq!(cell(&rows, "CHAT", "result"), result);
        assert!(cell(&rows, "CHAT", "findings_a").contains(finding));
        assert_eq!(cell(&rows, "CHAT", "genotype_model"), ".");
        if result == "one_partner" {
            assert_eq!(cell(&rows, "CHAT", "findings_a"), ".");
            assert!(rows.contains_key("SLC18A3"));
        }
    }
    let partial = t.put(
        "partial.bed",
        "chr10\t49611000\t49611100\tSLC18A3\nchr10\t49640000\t49640100\t.\n",
    );
    let delly = format!("A={}", t.put("delly.vcf", &vcf("A", host)));
    let (rc, log) = run(&t, &a, &b, &["--delly", &delly, "--exons", &partial]);
    assert_eq!(rc, 0, "{log}");
    let report = read(&t.path("out/couple_A_B.md"));
    assert!(
        report.contains("exons with missing gene names are unassessed"),
        "{report}"
    );
    assert!(!report.contains("0 over exons of listed genes"), "{report}");

    let delly = format!("A={}", t.put("delly.vcf", &vcf("A", nested)));
    let (rc, log) = run(&t, &a, &b, &["--delly", &delly, "--exons", &partial]);
    assert_eq!(rc, 0, "{log}");
    let rows = by_gene(&t.path("out/couple_A_B.tsv"));
    assert!(cell(&rows, "SLC18A3", "findings_a").contains("Delly candidate"));
    let legacy = t.put("legacy.bed", "chr10\t49611000\t49611100\n");
    let delly = format!("A={}", t.put("delly.vcf", &vcf("A", nested)));
    let (rc, log) = run(&t, &a, &b, &["--delly", &delly, "--exons", &legacy]);
    assert_eq!(rc, 0, "{log}");
    assert!(
        read(&t.path("out/couple_A_B.md")).contains("not assessed (exon BED lacks gene names)")
    );
}

#[test]
fn a3_only_supported_calls_enable_the_genotype_chart() {
    let t = Dir::new("gate-a3");
    let cftr = |gt| hit("chr7\t117500000\t.\tA\tG", "CFTR", "Cystic_fibrosis", gt);
    let good = cftr("0/1:60:30");
    let weak = cftr("0/1:12:30");
    let joined = good.replacen(
        "GENEINFO=",
        "PGP_JOINED_FROM=chr7:117500000:A:G|chr7:117500003:T:C;GENEINFO=",
        1,
    );
    // A called variant one base away in CFTR, phase unknown (step 06's
    // PGP_NEIGHBOUR): the record may not describe the allele.
    let near = good.replacen(
        "GENEINFO=",
        "PGP_NEIGHBOUR=chr7:117500001:C:T:1:unknown:same_gene;GENEINFO=",
        1,
    );
    let (rc, log) = run(&t, &vcf("A", &near), &vcf("B", &good), &[]);
    assert_eq!(rc, 0, "{log}");
    let rows = by_gene(&t.path("out/couple_A_B.tsv"));
    assert!(
        cell(&rows, "CFTR", "findings_a").contains(
            "a called variant chr7:117500001 C>T sits 1 bp away (phase unknown, in the hit's gene)"
        ),
        "{}",
        cell(&rows, "CFTR", "findings_a")
    );
    assert!(
        read(&t.path("out/couple_A_B.md"))
            .contains("may affect how the ClinVar result is interpreted"),
        "the Markdown report carries the note too"
    );
    for (variants, model) in [
        (good.clone(), "ar_het_cross"),
        (weak, "."),
        (joined, "."),
        (near, "."),
        (good.clone() + &good, "."),
    ] {
        let (rc, log) = run(&t, &vcf("A", &variants), &vcf("B", &good), &[]);
        assert_eq!(rc, 0, "{log}");
        let rows = by_gene(&t.path("out/couple_A_B.tsv"));
        assert_eq!(cell(&rows, "CFTR", "genotype_model"), model);
        assert_ne!(cell(&rows, "CFTR", "findings_a"), ".");
        assert!(!cell(&rows, "CFTR", "explanation").contains("affected"));
    }

    let hypomorph = hit(
        "chr9\t34649445\t.\tA\tG",
        "GALT",
        "Galactosemia",
        "0/1:60:30",
    );
    let galt = hit(
        "chr9\t34650000\t.\tA\tC",
        "GALT",
        "Galactosemia",
        "0/1:60:30",
    );
    let (rc, log) = run(&t, &vcf("A", &hypomorph), &vcf("B", &galt), &[]);
    assert_eq!(rc, 0, "{log}");
    let rows = by_gene(&t.path("out/couple_A_B.tsv"));
    assert_eq!(cell(&rows, "GALT", "genotype_model"), ".");
    assert!(cell(&rows, "GALT", "explanation").contains("low-function allele"));

    // GALT hypomorph with PGP_NEIGHBOUR keeps the note in shared row findings_a.
    let hyp_near = hypomorph.replacen(
        "GENEINFO=",
        "PGP_NEIGHBOUR=chr9:34649446:C:T:1:unknown:same_gene;GENEINFO=",
        1,
    );
    let (rc, log) = run(&t, &vcf("A", &hyp_near), &vcf("B", &galt), &[]);
    assert_eq!(rc, 0, "{log}");
    let rows = by_gene(&t.path("out/couple_A_B.tsv"));
    assert_eq!(cell(&rows, "GALT", "genotype_model"), ".");
    assert!(
        cell(&rows, "GALT", "findings_a").contains("chr9:34649446 C>T"),
        "hypomorph finding lost neighbour: {}",
        cell(&rows, "GALT", "findings_a")
    );
    // No GALT hit in the partner: the set-aside line alone carries the note.
    let (rc, log) = run(&t, &vcf("A", &hyp_near), &vcf("B", &good), &[]);
    assert_eq!(rc, 0, "{log}");
    let md = read(&t.path("out/couple_A_B.md"));
    assert!(
        md.contains("chr9:34649446 C>T") && md.contains("it may affect how the ClinVar result"),
        "a lone hypomorph lost its neighbour: {md}"
    );
    // GT-only CFTR hit (call_evidence hold) and CYP21A2 Q318X keep the note in set-aside text.
    let gt_only_cftr = "chr7\t117500000\t.\tA\tG\t50\tPASS\tPGP_NEIGHBOUR=chr7:117500001:C:T:1:unknown:same_gene;GENEINFO=CFTR:1;CLNSIG=Pathogenic;CLNREVSTAT=criteria_provided,_multiple_submitters,_no_conflicts;CLNDN=Cystic_fibrosis\tGT\t0/1\n";
    let q318x_near = hit(
        "chr6	32040421	.	C	T",
        "CYP21A2",
        "Congenital_adrenal_hyperplasia",
        "0/1:60:30",
    )
    .replacen(
        "GENEINFO=",
        "PGP_NEIGHBOUR=chr6:32040422:G:A:1:unknown:same_gene;GENEINFO=",
        1,
    );
    let (rc, log) = run(
        &t,
        &vcf("A", &format!("{gt_only_cftr}{q318x_near}")),
        &vcf("B", &good),
        &[],
    );
    assert_eq!(rc, 0, "{log}");
    let md = read(&t.path("out/couple_A_B.md"));
    assert!(
        md.contains("chr7:117500001 C>T"),
        "held CFTR set-aside lost neighbour:
{md}"
    );
    assert!(
        md.contains("chr6:32040422 G>A"),
        "CYP21A2 Q318X set-aside lost neighbour:
{md}"
    );
    // Multi-gene CFTR|OTHERB scopes neighbour per gene (in+OTHERB leaves CFTR clean; in+CFTR marks CFTR).
    let cftr_other_near = good
        .replacen("GENEINFO=CFTR:1", "GENEINFO=CFTR:1|OTHERB:2", 1)
        .replacen(
            "GENEINFO=",
            "PGP_NEIGHBOUR=chr7:117500001:C:T:1:unknown:in+OTHERB;GENEINFO=",
            1,
        );
    let (rc, log) = run(&t, &vcf("A", &cftr_other_near), &vcf("B", &good), &[]);
    assert_eq!(rc, 0, "{log}");
    let rows = by_gene(&t.path("out/couple_A_B.tsv"));
    assert!(
        !cell(&rows, "CFTR", "findings_a").contains("chr7:117500001"),
        "CFTR must not inherit OTHERB neighbour: {}",
        cell(&rows, "CFTR", "findings_a")
    );
    let cftr_in_self = cftr_other_near.replace("in+OTHERB", "in+CFTR");
    let (rc, log) = run(&t, &vcf("A", &cftr_in_self), &vcf("B", &good), &[]);
    assert_eq!(rc, 0, "{log}");
    let rows = by_gene(&t.path("out/couple_A_B.tsv"));
    assert!(
        cell(&rows, "CFTR", "findings_a").contains("in CFTR"),
        "CFTR must keep its own in+CFTR neighbour: {}",
        cell(&rows, "CFTR", "findings_a")
    );
    // PTH1R overlaps MYL3, a gene a sample can have closed: a neighbour there
    // is not named, whatever gene the hit is in, and still holds the chart.
    let pth1r = hit(
        "chr3\t46882182\t.\tC\tT",
        "PTH1R",
        "Eiken_syndrome",
        "0/1:60:30",
    );
    let pth1r_near = pth1r.replacen(
        "GENEINFO=",
        "PGP_NEIGHBOUR=chr3:46882175:G:A:7:unknown:same_gene|chr3:46882188:G:A:6:unknown:same_gene;GENEINFO=",
        1,
    );
    let (rc, log) = run(&t, &vcf("A", &pth1r_near), &vcf("B", &pth1r), &[]);
    assert_eq!(rc, 0, "{log}");
    for file in ["out/couple_A_B.tsv", "out/couple_A_B.md"] {
        let text = read(&t.path(file));
        assert!(!text.contains("46882175"), "{file}: {text}");
        assert!(text.contains("chr3:46882188 G>A"), "{file}: {text}");
    }
    let rows = by_gene(&t.path("out/couple_A_B.tsv"));
    assert_eq!(cell(&rows, "PTH1R", "genotype_model"), ".");

    // The live consumer must not infer the chart from an older numeric risk string.
    let js = read(&repo("assets/live/family-page.js"));
    assert!(js.contains("fourChildren(r.genotype_model)"));
    assert!(js.contains("of inheriting both changes"));
    assert!(!js.contains("1 in 4 affected"));
}

#[test]
fn a4_pcdh19_follows_female_limited_inheritance() {
    let t = Dir::new("gate-a4");
    let pcdh19 = |gt| {
        hit(
            "chrX\t100300000\t.\tA\tG",
            "PCDH19",
            "PCDH19_clustering_epilepsy",
            gt,
        )
    };
    let mecp2 = hit(
        "chrX\t154030000\t.\tA\tG",
        "MECP2",
        "Rett_syndrome",
        "0/1:60:30",
    );
    let (rc, log) = run(
        &t,
        &vcf("A", &(pcdh19("0/1:60:30") + &mecp2)),
        &vcf("B", ""),
        &[],
    );
    assert_eq!(rc, 0, "{log}");
    let rows = by_gene(&t.path("out/couple_A_B.tsv"));
    let maternal = cell(&rows, "PCDH19", "explanation");
    assert!(
        maternal.contains("1 in 2 chance")
            && maternal.contains("hemizygous males are usually spared")
    );
    assert!(
        cell(&rows, "MECP2", "explanation")
            .contains("a daughter or a son who inherits it can be affected")
    );

    let (rc, log) = run(&t, &vcf("A", ""), &vcf("B", &pcdh19("1:60:30")), &[]);
    assert_eq!(rc, 0, "{log}");
    let rows = by_gene(&t.path("out/couple_A_B.tsv"));
    assert_eq!(
        cell(&rows, "PCDH19", "offspring_risk"),
        "B: every daughter inherits"
    );
    assert!(cell(&rows, "PCDH19", "explanation").contains("Sons inherit the paternal Y"));
}

#[test]
fn a5_fmr1_reports_repeat_bands_and_transmission_separately() {
    let t = Dir::new("gate-a5");
    let repeats = |sample, call| {
        vcf(
            sample,
            &format!("chrX\t147912050\t.\tC\t<STR>\t.\tPASS\tVARID=FMR1\tREPCN:REPCI\t{call}\n"),
        )
    };
    let a = vcf("A", "");
    let b = vcf("B", "");
    let father = format!("B={}", t.put("father.vcf", &repeats("B", "60:59-61")));
    for (call, needle) in [
        ("30/55:29-31/55-57", "1 in 2 chance of inheriting"),
        (
            "60/220:59-61/210-230",
            "one of the two expanded maternal alleles",
        ),
        ("30/198:29-31/192-208", "transmission unresolved"),
        ("30/31:29-31/59-61", "transmission unresolved"),
    ] {
        let mother = format!("A={}", t.put("mother.vcf", &repeats("A", call)));
        let (rc, log) = run(&t, &a, &b, &["--eh", &mother, "--eh", &father]);
        assert_eq!(rc, 0, "{log}");
        let rows = by_gene(&t.path("out/couple_A_B.tsv"));
        let finding = cell(&rows, "FMR1", "findings_a");
        let why = cell(&rows, "FMR1", "explanation");
        let risk = cell(&rows, "FMR1", "offspring_risk");
        assert_eq!(cell(&rows, "FMR1", "inheritance"), "X-repeat");
        assert!(why.contains(needle) || risk.contains(needle));
        assert!(why.contains("paternal premutation"));
        assert!(!risk.contains("sons 1 in 2") && !risk.contains("daughters 1 in 2"));
        if call.starts_with("60") {
            assert!(finding.contains("60 CGG (59–61, premutation range)"));
            assert!(finding.contains("220 CGG (210–230, full mutation range)"));
        }
        if call.contains("198") {
            assert!(finding.contains("unresolved repeat band"));
        }
        if call.starts_with("30/31") {
            assert!(finding.contains("reported interval 59–61 conflicts with the estimate"));
        }
    }
}

#[test]
fn an_fmr1_premutation_names_the_daughters_and_the_carriers_own_risks() {
    // Every daughter of a father with a premutation inherits it: she has a
    // risk of FXPOI, and her children a risk of expansion. A carrier of
    // either sex has an adult-onset risk of FXTAS.
    let t = Dir::new("gate-fmr1-daughters");
    let repeats = |sample, call| {
        vcf(
            sample,
            &format!("chrX\t147912050\t.\tC\t<STR>\t.\tPASS\tVARID=FMR1\tREPCN:REPCI\t{call}\n"),
        )
    };
    let (a, b) = (vcf("A", ""), vcf("B", ""));
    let own = "A premutation carrier has an adult-onset risk of fragile X-associated tremor/ataxia \
               syndrome (FXTAS), and a woman also of FXPOI";
    let father = format!("B={}", t.put("father.vcf", &repeats("B", "60:59-61")));
    let mother = format!(
        "A={}",
        t.put("mother.vcf", &repeats("A", "30/31:29-31/30-32"))
    );
    let (rc, log) = run(&t, &a, &b, &["--eh", &mother, "--eh", &father]);
    assert_eq!(rc, 0, "{log}");
    let why = cell(
        &by_gene(&t.path("out/couple_A_B.tsv")),
        "FMR1",
        "explanation",
    )
    .to_owned();
    for part in [
        "every daughter inherits the premutation",
        "Sons inherit the paternal Y and do not inherit it",
        "A paternal premutation usually stays in the premutation range",
        "fragile X-associated primary ovarian insufficiency (FXPOI)",
        "her own children have a risk of expansion to a full mutation",
        own,
    ] {
        assert!(why.contains(part), "{part}: {why}");
    }
    // A mother with a premutation: her own risks too.
    let mother = format!(
        "A={}",
        t.put("mother2.vcf", &repeats("A", "30/55:29-31/55-57"))
    );
    let father = format!("B={}", t.put("father2.vcf", &repeats("B", "30:29-31")));
    let (rc, log) = run(&t, &a, &b, &["--eh", &mother, "--eh", &father]);
    assert_eq!(rc, 0, "{log}");
    let why = cell(
        &by_gene(&t.path("out/couple_A_B.tsv")),
        "FMR1",
        "explanation",
    )
    .to_owned();
    assert!(why.contains(own), "{why}");
    assert!(
        !why.contains("every daughter inherits the premutation"),
        "{why}"
    );
}

#[test]
fn cyp21a2_q318x_clinvar_signal_needs_copy_assignment() {
    let t = Dir::new("gate-cyp21a2");
    let condition = "Congenital_adrenal_hyperplasia_due_to_21-hydroxylase_deficiency";
    let q318x = hit(
        "chr6\t32040421\t12169\tC\tT",
        "CYP21A2",
        condition,
        "0/1:60:40",
    );
    let independent_a = hit("chr6\t32040380\t.\tA\tG", "CYP21A2", condition, "0/1:60:40");
    let b = vcf(
        "B",
        &hit("chr6\t32040390\t.\tC\tA", "CYP21A2", condition, "0/1:60:40"),
    );
    let a = vcf("A", &q318x);
    let table = |modules, copies| {
        format!(
            "metric\tvalue\nstatus\tcalled\ncyp21a2_copies\t{copies}\nmodule_total\t{modules}\n\
             expected_total\t4\nfinding\tconversion\nconversion_sites\tPSV_Q318X\n"
        )
    };
    let duplicated = format!("A={}", t.put("duplicated.tsv", &table(5, 2)));
    let ordinary = format!("A={}", t.put("ordinary.tsv", &table(4, 1)));
    let result = |a: &str, opts: &[&str]| {
        let (rc, log) = run(&t, a, &b, opts);
        assert_eq!(rc, 0, "{log}");
        (
            by_gene(&t.path("out/couple_A_B.tsv")),
            read(&t.path("out/couple_A_B.md")),
        )
    };
    let array = a.replacen("#CHROM", "##source=OwnGenome-chip-to-vcf\n#CHROM", 1);
    let no_quality = a.replace("GT:GQ:DP\t0/1:60:40", "GT\t0/1");
    for (clinvar, opts, hold) in [
        (&a, &[][..], ""),
        (&a, &["--cyp21a2", duplicated.as_str()][..], ""),
        (
            &array,
            &[][..],
            ". Genotyping array call. Confirm with clinical testing",
        ),
        (
            &no_quality,
            &[][..],
            ". No genotype quality or read depth. Confirm with clinical testing",
        ),
    ] {
        let (rows, report) = result(clinvar, opts);
        assert_eq!(cell(&rows, "CYP21A2", "result"), "one_partner");
        assert_eq!(cell(&rows, "CYP21A2", "genotype_model"), ".");
        assert_eq!(cell(&rows, "CYP21A2", "findings_a"), ".");
        assert!(cell(&rows, "CYP21A2", "findings_b").contains("32040390"));
        let note = format!("Carrier status requires CYP21A2 copy assignment{hold}.");
        assert!(
            report
                .lines()
                .any(|line| line.contains("Q318X") && line.ends_with(&note)),
            "Expected {note:?} in {report}"
        );
        if !opts.is_empty() {
            assert!(report.contains("5 RCCX modules (4 expected)"));
        }
    }

    let (rows, _) = result(&a, &["--cyp21a2", &ordinary]);
    assert_eq!(cell(&rows, "CYP21A2", "result"), "shared");
    assert_eq!(cell(&rows, "CYP21A2", "genotype_model"), ".");
    assert!(cell(&rows, "CYP21A2", "findings_a").contains("PSV sites"));

    // Our in-memory array mark on a record of the user's own VCF is not ours.
    let marked_q318x = q318x.replacen(";CLNSIG=", ";PGP_OWNGENOME_ARRAY;CLNSIG=", 1);
    let held_q318x = q318x.replace("GT:GQ:DP\t0/1:60:40", "GT\t0/1");
    assert!(marked_q318x != q318x && held_q318x != q318x);
    for (row, model, risk, hold) in [
        (
            &q318x,
            "ar_het_cross",
            "1 in 4 inherit both changes (conditional)",
            "",
        ),
        (
            &marked_q318x,
            "ar_het_cross",
            "1 in 4 inherit both changes (conditional)",
            "",
        ),
        (
            &held_q318x,
            ".",
            "condition-specific review",
            ". No genotype quality or read depth. Confirm with clinical testing",
        ),
    ] {
        let independently_positive = vcf("A", &format!("{row}{independent_a}"));
        let (rows, report) = result(&independently_positive, &["--cyp21a2", &duplicated]);
        assert_eq!(cell(&rows, "CYP21A2", "result"), "shared");
        assert!(cell(&rows, "CYP21A2", "findings_a").contains("32040380"));
        assert!(!cell(&rows, "CYP21A2", "findings_a").contains("32040421"));
        assert_eq!(cell(&rows, "CYP21A2", "genotype_model"), model, "{hold}");
        assert_eq!(cell(&rows, "CYP21A2", "offspring_risk"), risk, "{hold}");
        let note = format!("Carrier status requires CYP21A2 copy assignment{hold}.");
        assert!(report.contains(&note), "{report}");
    }
}

#[test]
fn fmr1_requires_expansion_evidence_and_words_full_mutations_separately() {
    let t = Dir::new("gate-fmr1-bands");
    let repeats = |sample, filter, call| {
        vcf(
            sample,
            &format!(
                "chrX\t147912050\t.\tC\t<STR>\t.\t{filter}\tVARID=FMR1\tREPCN:REPCI\t{call}\n"
            ),
        )
    };
    let a = vcf("A", "");
    let b = vcf("B", "");
    let mother = |filter, call| {
        format!(
            "A={}",
            t.put("mother.vcf", &repeats("A_sorted", filter, call))
        )
    };
    let am = mother("PASS", "30/31:29-31/31-31");
    let (rc, log) = run(&t, &a, &b, &["--eh", &am]);
    assert_eq!(rc, 0, "{log}");
    assert!(!by_gene(&t.path("out/couple_A_B.tsv")).contains_key("FMR1"));

    let am = mother("LowDepth", "30/54:29-31/53-55");
    let (rc, log) = run(&t, &a, &b, &["--eh", &am]);
    assert_eq!(rc, 0, "{log}");
    let rows = by_gene(&t.path("out/couple_A_B.tsv"));
    assert!(cell(&rows, "FMR1", "offspring_risk").contains("transmission unresolved"));

    let am = mother("PASS", "30/220:29-31/210-230");
    let bf = format!(
        "B={}",
        t.put(
            "father.vcf",
            &repeats("aligned_father", "PASS", "220:210-230")
        )
    );
    let (rc, log) = run(&t, &a, &b, &["--eh", &am, "--eh", &bf]);
    assert_eq!(rc, 0, "{log}");
    let rows = by_gene(&t.path("out/couple_A_B.tsv"));
    let why = cell(&rows, "FMR1", "explanation");
    assert!(why.contains("maternally inherited full mutation"));
    assert!(why.contains("paternal full-mutation-range"));
    assert!(!why.contains("premutation"));
}

#[test]
fn a6_validates_completion_and_chooses_the_named_sample() {
    let b = vcf("B", "");
    let rec = hit(
        "chr7\t117500000\t.\tA\tG",
        "CFTR",
        "Cystic_fibrosis",
        "0/0:60:30\t0/1:60:30",
    );
    for (i, a) in [
        String::new(),
        "##fileformat=VCFv4.2\n".to_owned(),
        vcf("B", ""),
        vcf("A", "chr7\t117500000\n"),
        vcf("A", "").trim_end().to_owned(),
        vcf("A", "").replace("#CHROM", "##PGP_CLINVAR_HIT_COUNT=1\n#CHROM"),
    ]
    .iter()
    .enumerate()
    {
        let t = Dir::new(&format!("gate-a6-invalid-{i}"));
        let (rc, log) = run(&t, a, &b, &[]);
        assert_eq!(rc, 2, "{log}");
        assert!(log.contains("VCF for A not assessed"), "{log}");
        if i == 2 {
            assert!(log.contains("bcftools reheader"), "{log}");
        }
        assert!(read(&t.path("out/couple_A_B.tsv")).is_empty());
    }
    let reversed = rec.replace("0/0:60:30\t0/1:60:30", "0/1:60:30\t0/0:60:30");
    for (name, samples, record) in [
        ("a-first", "A\tother", &reversed),
        ("a-second", "other\tA", &rec),
    ] {
        let t = Dir::new(&format!("gate-a6-valid-{name}"));
        let (rc, log) = run(&t, &vcf(samples, record), &b, &[]);
        assert_eq!(rc, 0, "{log}");
        let rows = by_gene(&t.path("out/couple_A_B.tsv"));
        assert!(rows.contains_key("CFTR"), "{name}: {rows:?}");
        assert!(read(&t.path("out/couple_A_B.md")).contains("| B | 0 / 0 |"));
    }

    let t = Dir::new("gate-a6-other-sample-only");
    let (rc, log) = run(&t, &vcf("A\tother", &rec), &b, &[]);
    assert_eq!(rc, 0, "{log}");
    assert!(!by_gene(&t.path("out/couple_A_B.tsv")).contains_key("CFTR"));

    let padded = rec.replacen("0/0:60:30", "00/00:60:30", 1);
    let (rc, log) = run(&t, &vcf("A\tother", &padded), &b, &[]);
    assert_eq!(rc, 2, "{log}");
    assert!(log.contains("invalid GT"), "{log}");
    assert!(read(&t.path("out/couple_A_B.tsv")).is_empty());
}

#[test]
fn lower_case_q318x_still_needs_copy_assignment() {
    let t = Dir::new("gate-q318x-case");
    let condition = "Congenital_adrenal_hyperplasia_due_to_21-hydroxylase_deficiency";
    let b = vcf(
        "B",
        &hit("chr6\t32040390\t.\tC\tA", "CYP21A2", condition, "0/1:60:40"),
    );
    for alleles in ["C\tT", "c\tt"] {
        let row = hit(
            &format!("chr6\t32040421\t.\t{alleles}"),
            "CYP21A2",
            condition,
            "0/1:60:40",
        );
        let (rc, log) = run(&t, &vcf("A", &row), &b, &[]);
        assert_eq!(rc, 0, "{log}");
        let rows = by_gene(&t.path("out/couple_A_B.tsv"));
        assert_eq!(cell(&rows, "CYP21A2", "findings_a"), ".", "{alleles}");
        assert_eq!(cell(&rows, "CYP21A2", "result"), "one_partner");
    }
}

#[test]
fn lower_case_gjb2_mixed_condition_cannot_model_inheritance() {
    let t = Dir::new("gate-r75w-case");
    let condition = "Deafness,_autosomal_recessive_1A;CLNDISDB=OMIM:220290";
    let b = vcf(
        "B",
        &hit("chr13\t20189500\t.\tAG\tA", "GJB2", condition, "0/1:60:30"),
    );
    for alleles in ["G\tA", "g\ta"] {
        let row = hit(
            &format!("chr13\t20189359\t.\t{alleles}"),
            "GJB2",
            condition,
            "0/1:60:30",
        );
        let (rc, log) = run(&t, &vcf("A", &row), &b, &[]);
        assert_eq!(rc, 0, "{log}");
        let rows = by_gene(&t.path("out/couple_A_B.tsv"));
        assert!(cell(&rows, "GJB2", "findings_a").contains("20189359"));
        assert_eq!(cell(&rows, "GJB2", "genotype_model"), ".", "{alleles}");
    }
}

#[test]
fn fmr1_interval_count_mismatch_is_unresolved_in_the_report() {
    let t = Dir::new("gate-fmr1-interval-count");
    let a = vcf("A", "");
    let b = vcf("B", "");
    let (first_count, second_count) = (30, 60);
    for (intervals, assessed) in [
        ("29-31/59-61", "1 expanded"),
        ("29-31/59-61/210-230", "0 expanded, 1 unresolved"),
    ] {
        let eh = vcf(
            "A",
            &format!(
                "chrX\t147912050\t.\tC\t<STR>\t.\tPASS\tVARID=FMR1\tREPCN:REPCI\t{first_count}/{second_count}:{intervals}\n"
            ),
        );
        let am = format!("A={}", t.put("mother.vcf", &eh));
        let (rc, log) = run(&t, &a, &b, &["--eh", &am]);
        assert_eq!(rc, 0, "{log}");
        let report = read(&t.path("out/couple_A_B.md"));
        assert!(report.contains(assessed), "{intervals}: {report}");
    }
}

#[test]
fn a_surplus_fmr1_interval_keeps_unresolved_expansion_evidence() {
    let t = Dir::new("gate-fmr1-surplus-interval");
    let a = vcf("A", "");
    let b = vcf("B", "");
    let count = 30;
    for (bound, expected) in [(40, "0 expanded"), (60, "0 expanded, 1 unresolved")] {
        let eh = vcf(
            "A",
            &format!(
                "chrX\t147912050\t.\tC\t<STR>\t.\tPASS\tVARID=FMR1\tREPCN:REPCI\t{count}:29-31/{}-{}\n",
                bound - 1,
                bound + 1,
            ),
        );
        let am = format!("A={}", t.put("mother.vcf", &eh));
        let (rc, log) = run(&t, &a, &b, &["--eh", &am]);
        assert_eq!(rc, 0, "{log}");
        let report = read(&t.path("out/couple_A_B.md"));
        assert!(report.contains(expected), "{bound}: {report}");
        if bound < 55 {
            assert!(!report.contains("1 unresolved"), "{report}");
        }
    }
}

#[test]
fn shared_findings_heading_distinguishes_x_linked_genes() {
    let t = Dir::new("gate-shared-heading");
    let otc = |gt| {
        hit(
            "chrX\t12900100\t.\tC\tT",
            "OTC",
            "Ornithine_transcarbamylase_deficiency",
            gt,
        )
    };
    let (rc, log) = run(
        &t,
        &vcf("A", &otc("0/1:60:30")),
        &vcf("B", &otc("1:60:30")),
        &[],
    );
    assert_eq!(rc, 0, "{log}");
    let rows = by_gene(&t.path("out/couple_A_B.tsv"));
    assert_eq!(cell(&rows, "OTC", "result"), "x_linked");
    let report = read(&t.path("out/couple_A_B.md"));
    assert!(
        report.contains("## Shared findings in non-X-linked genes"),
        "{report}"
    );
    assert!(report.contains("No listed non-X-linked gene has findings in both partners."));
    assert!(report.contains("## X-linked findings"));
}

#[test]
fn failed_direct_rerun_removes_prior_outputs_for_the_pair() {
    let t = Dir::new("gate-failed-rerun");
    let a = vcf("A", "");
    let b = vcf("B", "");
    let (rc, log) = run(&t, &a, &b, &[]);
    assert_eq!(rc, 0, "{log}");
    let outputs = [
        "couple_A_B.tsv",
        "couple_A_B.md",
        "A_couple_carrier.tsv",
        "B_couple_carrier.tsv",
    ];
    for output in outputs {
        assert!(
            std::path::Path::new(&t.path(&format!("out/{output}"))).is_file(),
            "{output}"
        );
    }
    assert!(read(&t.path("out/A_couple_carrier.tsv")).contains("genotype_model"));
    t.put("out/couple_C_D.tsv", "unrelated");
    let (rc, log) = run(&t, "##fileformat=VCFv4.2\n", &b, &[]);
    assert_eq!(rc, 2, "{log}");
    for output in outputs {
        assert!(
            !std::path::Path::new(&t.path(&format!("out/{output}"))).exists(),
            "{output}"
        );
    }
    assert_eq!(read(&t.path("out/couple_C_D.tsv")), "unrelated");
    assert!(
        log.contains("Discarded previous couple carrier reports"),
        "{log}"
    );
}

#[test]
fn cleanup_preserves_an_unrelated_pair_report_with_a_partner_copy_name() {
    let t = Dir::new("gate-colliding-copy");
    let old_ped = t.put(
        "prior.tsv",
        "sample\tsex\tfather\tmother\tpartner\nA\tfemale\t.\t.\tcouple_carrier\ncouple_carrier\tmale\t.\t.\tA\n",
    );
    let out = t.path("out");
    let genes = repo("assets/carrier_genes.tsv");
    let record = hit(
        "chr7\t117300004\t.\tT\tA",
        "CFTR",
        "Cystic_fibrosis",
        "0/1:60:30",
    );
    let a = format!("A={}", t.put("a.vcf", &vcf("A", &record)));
    let b = format!(
        "couple_carrier={}",
        t.put("partner.vcf", &vcf("couple_carrier", ""))
    );
    let (rc, log) = og(
        "screen",
        &[
            "--pedigree",
            &old_ped,
            "--genes",
            &genes,
            "--out-dir",
            &out,
            "--clinvar",
            &a,
            "--clinvar",
            &b,
        ],
    );
    assert_eq!(rc, 0, "{log}");
    let existing = t.path("out/couple_A_couple_carrier.tsv");
    let prior = read(&existing);
    assert!(prior.contains("CFTR"), "{prior}");

    let pedigree = t.put(
        "next.tsv",
        "sample\tsex\tfather\tmother\tpartner\nB\tfemale\t.\t.\tcouple_A\ncouple_A\tmale\t.\t.\tB\n",
    );
    let (rc, log) = og(
        "screen",
        &[
            "--pedigree",
            &pedigree,
            "--genes",
            &genes,
            "--out-dir",
            &out,
        ],
    );
    assert_eq!(
        std::fs::read_to_string(&existing).ok().as_deref(),
        Some(prior.as_str()),
        "{log}"
    );
    assert_eq!(rc, 2, "{log}");
    assert!(log.contains("belongs to another couple"), "{log}");
}

#[test]
fn a_blocked_removal_still_invalidates_independent_reports() {
    let t = Dir::new("gate-partial-cleanup");
    let (rc, log) = run(&t, &vcf("A", ""), &vcf("B", ""), &[]);
    assert_eq!(rc, 0, "{log}");
    let blocked = t.path("out/couple_A_B.md");
    std::fs::remove_file(&blocked).unwrap();
    std::fs::create_dir(&blocked).unwrap();
    t.put("out/couple_C_D.tsv", "old couple table");
    let ped = t.put(
        "two-pairs.tsv",
        "sample\tsex\tfather\tmother\tpartner\nA\tfemale\t.\t.\tB\nB\tmale\t.\t.\tA\nC\tfemale\t.\t.\tD\nD\tmale\t.\t.\tC\n",
    );
    let (rc, log) = og(
        "screen",
        &[
            "--pedigree",
            &ped,
            "--genes",
            &repo("assets/carrier_genes.tsv"),
            "--out-dir",
            &t.path("out"),
        ],
    );
    assert_eq!(rc, 2, "{log}");
    assert!(log.contains("couple_A_B.md"), "{log}");
    for old in [
        "A_couple_carrier.tsv",
        "B_couple_carrier.tsv",
        "couple_C_D.tsv",
    ] {
        assert!(
            !std::path::Path::new(&t.path(&format!("out/{old}"))).exists(),
            "{old} survived"
        );
    }
}

#[test]
fn vcf_44_allows_a_leading_phase_separator_but_not_an_empty_allele() {
    let t = Dir::new("gate-leading-phase");
    let allele = hit(
        "chr7\t117300004\t.\tT\tA",
        "CFTR",
        "Cystic_fibrosis",
        "0/1:60:30",
    );
    let old = vcf("A", &allele.replace("0/1", "|0/1"));
    let phased = old.replace("VCFv4.2", "VCFv4.4");
    let b = vcf("B", &allele);
    let (rc, log) = run(&t, &old, &b, &[]);
    assert_eq!(rc, 2, "{log}");
    let (rc, log) = run(&t, &phased.replace("|0/1", "|0//1"), &b, &[]);
    assert_eq!(rc, 2, "{log}");
    let (rc, log) = run(&t, &phased, &b, &[]);
    assert_eq!(rc, 0, "{log}");
    let rows = by_gene(&t.path("out/couple_A_B.tsv"));
    assert_eq!(cell(&rows, "CFTR", "genotype_model"), "ar_het_cross");
}

#[test]
fn failed_sample_filter_keeps_the_finding_out_of_the_model() {
    let t = Dir::new("gate-sample-filter");
    let allele = hit(
        "chr7\t117300004\t.\tT\tA",
        "CFTR",
        "Cystic_fibrosis",
        "0/1:60:30",
    );
    let b = vcf("B", &allele);
    for (filter, model) in [
        ("PASS", "ar_het_cross"),
        (".", "ar_het_cross"),
        ("LowQual", "."),
    ] {
        let with_filter = allele.replace(
            "GT:GQ:DP\t0/1:60:30",
            &format!("GT:GQ:DP:FT\t0/1:60:30:{filter}"),
        );
        let (rc, log) = run(&t, &vcf("A", &with_filter), &b, &[]);
        assert_eq!(rc, 0, "{log}");
        let rows = by_gene(&t.path("out/couple_A_B.tsv"));
        assert_eq!(cell(&rows, "CFTR", "genotype_model"), model, "{filter}");
        assert!(cell(&rows, "CFTR", "findings_a").contains("117300004"));
    }
}

/// ClinVar names OMIM:220290 "Autosomal recessive nonsyndromic hearing loss
/// 1A" now. Two such carriers have a chance of 1 in 4, as with its old name.
#[test]
fn the_current_clinvar_name_of_dfnb1a_models_the_couple() {
    let t = Dir::new("gate-dfnb1a-name");
    let current =
        "Autosomal_recessive_nonsyndromic_hearing_loss_1A;CLNDISDB=MONDO:MONDO:0009076,OMIM:220290";
    let site = "chr13\t20189500\t.\tAG\tA";
    let known = hit(site, "GJB2", current, "0/1:60:30");
    let screen = |a: &str| {
        let (rc, log) = run(&t, &vcf("A", a), &vcf("B", &known), &[]);
        assert_eq!(rc, 0, "{log}");
        let rows = by_gene(&t.path("out/couple_A_B.tsv"));
        (
            cell(&rows, "GJB2", "genotype_model").to_owned(),
            cell(&rows, "GJB2", "offspring_risk").to_owned(),
        )
    };
    let (model, risk) = screen(&known);
    assert_eq!(model, "ar_het_cross");
    assert!(risk.contains("1 in 4"), "{risk}");
    let named = |condition: &str| hit(site, "GJB2", condition, "0/1:60:30");
    for (what, a) in [
        (
            "DFNA3A",
            named("Autosomal_dominant_nonsyndromic_hearing_loss_3A;CLNDISDB=OMIM:601544"),
        ),
        ("KID", named("Senter_syndrome;CLNDISDB=OMIM:148210")),
        (
            "two conditions",
            named(
                "Autosomal_recessive_nonsyndromic_hearing_loss_1A|Senter_syndrome;\
                 CLNDISDB=OMIM:220290|OMIM:148210",
            ),
        ),
        (
            "p.Arg75Trp",
            hit("chr13\t20189359\t17011\tG\tA", "GJB2", current, "0/1:60:30"),
        ),
        ("low quality", hit(site, "GJB2", current, "0/1:5:4")),
    ] {
        let (model, risk) = screen(&a);
        assert_eq!(model, ".", "{what}");
        assert_eq!(risk, "condition-specific review", "{what}");
    }
}

#[test]
fn an_id_cannot_model_a_conflicting_disease_name() {
    let t = Dir::new("gate-name-id-conflict");
    let make = |condition| hit("chr13\t20189500\t.\tAG\tA", "GJB2", condition, "0/1:60:30");
    let known = make("Deafness,_autosomal_recessive_1A;CLNDISDB=OMIM:220290");
    let conflict = make("Palmoplantar_keratoderma_with_deafness;CLNDISDB=OMIM:220290");
    for (allele, risk) in [
        (&known, "1 in 4 inherit both changes (conditional)"),
        (&conflict, "condition-specific review"),
    ] {
        let (rc, log) = run(&t, &vcf("A", allele), &vcf("B", &known), &[]);
        assert_eq!(rc, 0, "{log}");
        let rows = by_gene(&t.path("out/couple_A_B.tsv"));
        assert_eq!(cell(&rows, "GJB2", "offspring_risk"), risk);
    }
}

#[test]
fn fmr1_interval_without_an_estimate_stays_visible() {
    let t = Dir::new("gate-fmr1-interval-only");
    let (lower, upper) = (59, 61);
    let genotype = "0/1";
    let rows = format!(
        "chrX\t147912051\t.\tC\t<STR>\t.\tPASS\tVARID=FMR1\tGT:REPCI\t{genotype}:{lower}-{upper}\n"
    );
    let eh = format!("A={}", t.put("interval.vcf", &vcf("A", &rows)));
    let (rc, log) = run(&t, &vcf("A", ""), &vcf("B", ""), &["--eh", &eh]);
    assert_eq!(rc, 0, "{log}");
    let rows = by_gene(&t.path("out/couple_A_B.tsv"));
    assert!(cell(&rows, "FMR1", "findings_a").contains("59–61"));
    assert!(cell(&rows, "FMR1", "offspring_risk").contains("unresolved"));
}

#[test]
fn a_zero_findings_pair_can_repeat_and_a_colliding_pair_is_preserved() {
    let t = Dir::new("gate-pair-ownership");
    let genes = repo("assets/carrier_genes.tsv");
    let out = t.path("out");
    let run_pair = |left: &str, right: &str, valid: bool| {
        let ped = t.put("pair.tsv", &format!(
            "sample\tsex\tfather\tmother\tpartner\n{left}\tfemale\t.\t.\t{right}\n{right}\tmale\t.\t.\t{left}\n"
        ));
        let left_vcf = if valid {
            vcf(left, "")
        } else {
            "bad VCF\n".to_owned()
        };
        let a = format!("{left}={}", t.put("left.vcf", &left_vcf));
        let b = format!("{right}={}", t.put("right.vcf", &vcf(right, "")));
        og(
            "screen",
            &[
                "--pedigree",
                &ped,
                "--genes",
                &genes,
                "--out-dir",
                &out,
                "--clinvar",
                &a,
                "--clinvar",
                &b,
            ],
        )
    };
    for _ in 0..2 {
        let (rc, log) = run_pair("A", "couple_carrier", true);
        assert_eq!(rc, 0, "{log}");
    }
    let blocked = t.path("out/A_couple_carrier.tsv");
    let extra_copy = read(&t.path("out/couple_carrier_couple_carrier.tsv"));
    std::fs::remove_file(&blocked).unwrap();
    std::fs::create_dir(&blocked).unwrap();
    let (rc, log) = run_pair("A", "couple_carrier", false);
    assert_eq!(rc, 2, "{log}");
    assert!(log.contains("A_couple_carrier.tsv"), "{log}");
    assert!(!read(&t.path("out/couple_A_couple_carrier.md")).is_empty());
    std::fs::remove_dir(&blocked).unwrap();
    t.put("out/couple_carrier_couple_carrier.tsv", &extra_copy);
    let (rc, log) = run_pair("A", "couple_carrier", true);
    assert_eq!(rc, 0, "{log}");

    let (rc, log) = run_pair("A", "B_C", true);
    assert_eq!(rc, 0, "{log}");
    let tsv = t.path("out/couple_A_B_C.tsv");
    let md = t.path("out/couple_A_B_C.md");
    let prior = [read(&tsv), read(&md)];
    let (rc, log) = run_pair("A_B", "C", false);
    assert_eq!(rc, 2, "{log}");
    assert_eq!([read(&tsv), read(&md)], prior);
    assert!(log.contains("belongs to another couple"), "{log}");
}

/// An FMR1 allele no read spanned, on a catalog copy (beside the VCF) that
/// lists FMR1 as a plain repeat: ExpansionHunter sized it only up to the
/// sequencing fragment, so its band is not established and transmission is
/// not modelled. A RareRepeat catalog, or none, keeps the reading.
#[test]
fn an_unspanned_fmr1_allele_on_a_plain_catalog_is_unresolved() {
    const PLAIN: &str = r#"[{"LocusId": "FMR1", "LocusStructure": "(CGG)*", "ReferenceRegion": "chrX:147912049-147912111", "VariantType": "Repeat"}]"#;
    const RARE: &str = r#"[{"LocusId": "FMR1", "LocusStructure": "(CGG)*", "ReferenceRegion": "chrX:147912049-147912111", "VariantType": "RareRepeat", "OfftargetRegions": ["chr1:1-100"]}]"#;
    const NOTE: &str = "a larger expansion cannot be excluded";
    let a = vcf("A", "");
    let b = vcf("B", "");
    let record = |call: &str| {
        format!("chrX\t147912050\t.\tC\t<STR>\t.\tPASS\tVARID=FMR1\tREPCN:REPCI:SO\t{call}\n")
    };
    for (catalog, capped) in [(Some(PLAIN), true), (Some(RARE), false), (None, false)] {
        let t = Dir::new("gate-fmr1-fragment");
        if let Some(c) = catalog {
            t.put("A_eh_catalog.json", c);
            t.put("B_eh_catalog.json", c);
        }
        let am = format!(
            "A={}",
            t.put(
                "A_eh.vcf",
                &vcf("A", &record("30/150:29-31/140-160:SPANNING/INREPEAT"))
            )
        );
        let bf = format!(
            "B={}",
            t.put("B_eh.vcf", &vcf("B", &record("150:140-160:FLANKING")))
        );
        let (rc, log) = run(&t, &a, &b, &["--eh", &am, "--eh", &bf]);
        assert_eq!(rc, 0, "{log}");
        let rows = by_gene(&t.path("out/couple_A_B.tsv"));
        let report = read(&t.path("out/couple_A_B.md"));
        let (risk, why) = (
            cell(&rows, "FMR1", "offspring_risk"),
            cell(&rows, "FMR1", "explanation"),
        );
        for side in ["findings_a", "findings_b"] {
            let found = cell(&rows, "FMR1", side);
            assert_eq!(found.contains(NOTE), capped, "{catalog:?} {side}: {found}");
        }
        assert_eq!(report.contains(NOTE), capped, "{catalog:?}: {report}");
        if capped {
            assert!(risk.contains("A: transmission unresolved"), "{risk}");
            assert!(risk.contains("B: transmission unresolved"), "{risk}");
            assert!(!why.contains("premutation can expand"), "{why}");
            assert!(
                !why.contains("usually stays in the premutation range"),
                "{why}"
            );
            // The whole interval is at 55 or more: expanded, its full size open.
            assert!(report.contains("1 expanded, 1 unresolved"), "{report}");
        } else {
            assert!(
                risk.contains("A: expanded allele transmission, conditional"),
                "{risk}"
            );
            assert!(
                why.contains("usually stays in the premutation range"),
                "{why}"
            );
        }
    }
}

/// The same limit below the expanded range: an unspanned FMR1 allele that
/// reads 40 or 50 CGG on a plain catalog can hide a larger expansion, so it is
/// shown as unresolved once, never as a usual or intermediate count. A
/// spanned allele, and a RareRepeat catalog, keep the reading.
#[test]
fn an_unspanned_fmr1_allele_below_55_on_a_plain_catalog_is_shown_as_unresolved() {
    const PLAIN: &str = r#"[{"LocusId": "FMR1", "LocusStructure": "(CGG)*", "ReferenceRegion": "chrX:147912049-147912111", "VariantType": "Repeat"}]"#;
    const RARE: &str = r#"[{"LocusId": "FMR1", "LocusStructure": "(CGG)*", "ReferenceRegion": "chrX:147912049-147912111", "VariantType": "RareRepeat", "OfftargetRegions": ["chr1:1-100"]}]"#;
    const NOTE: &str = "a larger expansion cannot be excluded";
    let a = vcf("A", "");
    let b = vcf("B", "");
    for (catalog, call, held) in [
        (PLAIN, "30/40:29-31/35-45:SPANNING/FLANKING", true),
        (PLAIN, "30/50:29-31/48-52:SPANNING/INREPEAT", true),
        (PLAIN, "30/40:29-31/40-40:SPANNING/SPANNING", false),
        (RARE, "30/40:29-31/35-45:SPANNING/FLANKING", false),
    ] {
        let t = Dir::new("gate-fmr1-fragment-low");
        t.put("A_eh_catalog.json", catalog);
        let record =
            format!("chrX\t147912050\t.\tC\t<STR>\t.\tPASS\tVARID=FMR1\tREPCN:REPCI:SO\t{call}\n");
        let am = format!("A={}", t.put("A_eh.vcf", &vcf("A", &record)));
        let (rc, log) = run(&t, &a, &b, &["--eh", &am]);
        assert_eq!(rc, 0, "{log}");
        let report = read(&t.path("out/couple_A_B.md"));
        assert_eq!(report.contains(NOTE), held, "{call}: {report}");
        assert!(
            !(held && report.contains("not counted as findings:")),
            "{report}"
        );
        if held {
            let rows = by_gene(&t.path("out/couple_A_B.tsv"));
            let risk = cell(&rows, "FMR1", "offspring_risk");
            assert!(risk.contains("A: transmission unresolved"), "{risk}");
        }
    }
}

/// The catalog step 09 ran on is known by its copy beside `<id>_eh.vcf`, or by
/// no copy there (the catalog inside the image). Under another file name, or
/// with a copy that cannot be read or lacks FMR1, it is not known, and an FMR1
/// allele no read spanned is unresolved as on a plain catalog.
#[test]
fn an_unspanned_fmr1_allele_on_an_unknown_catalog_is_unresolved() {
    const PLAIN: &str = r#"[{"LocusId": "FMR1", "VariantType": "Repeat"}]"#;
    const RARE: &str =
        r#"[{"LocusId": "FMR1", "VariantType": "RareRepeat", "OfftargetRegions": ["chr1:1-100"]}]"#;
    const NOTE: &str =
        "the repeat catalog of this call is not known: a larger expansion cannot be excluded";
    let (a, b) = (vcf("A", ""), vcf("B", ""));
    for (name, catalog, unknown) in [
        ("A.repeats.vcf", None, true),
        ("A.repeats.vcf", Some(PLAIN), true),
        ("A_eh.vcf", Some("[{\"LocusId\": \"FMR1\""), true),
        ("A_eh.vcf", Some(r#"[{"LocusId": "HTT"}]"#), true),
        ("A_eh.vcf", Some(RARE), false),
        ("A_eh.vcf", None, false),
    ] {
        for (call, spanned, counts) in [
            (
                "30/40:29-31/35-45:SPANNING/FLANKING",
                false,
                "0 expanded, 1 unresolved",
            ),
            // The whole interval is at 55 or more: expanded, its full size open.
            (
                "30/150:29-31/140-160:SPANNING/INREPEAT",
                false,
                "1 expanded, 1 unresolved",
            ),
            ("30/40:29-31/40-40:SPANNING/SPANNING", true, "0 expanded"),
        ] {
            let t = Dir::new("gate-fmr1-unknown-catalog");
            if let Some(c) = catalog {
                t.put("A_eh_catalog.json", c);
            }
            let record = format!(
                "chrX\t147912050\t.\tC\t<STR>\t.\tPASS\tVARID=FMR1\tREPCN:REPCI:SO\t{call}\n"
            );
            let am = format!("A={}", t.put(name, &vcf("A", &record)));
            let (rc, log) = run(&t, &a, &b, &["--eh", &am]);
            assert_eq!(rc, 0, "{log}");
            let at = format!("{name} {catalog:?} {call}");
            let report = read(&t.path("out/couple_A_B.md"));
            let held = unknown && !spanned;
            assert_eq!(report.contains(NOTE), held, "{at}: {report}");
            if held {
                assert!(report.contains(counts), "{at}: {report}");
                let rows = by_gene(&t.path("out/couple_A_B.tsv"));
                let risk = cell(&rows, "FMR1", "offspring_risk");
                assert!(risk.contains("A: transmission unresolved"), "{at}: {risk}");
            }
        }
    }
}

/// An FMR1 allele without a size can be any size, so the partner never reads
/// as "0 expanded" with nothing to confirm.
#[test]
fn an_fmr1_allele_without_a_size_is_unresolved() {
    let (a, b) = (vcf("A", ""), vcf("B", ""));
    for (call, unresolved) in [
        ("50/.:48-52/.:SPANNING/.", true),
        ("30/.:29-31/.:SPANNING/.", true),
        ("./.:./.:./.", true),
        (".:.:.", true),
        ("30/31:29-31/31-31:SPANNING/SPANNING", false),
    ] {
        let t = Dir::new("gate-fmr1-no-size");
        let record =
            format!("chrX\t147912050\t.\tC\t<STR>\t.\tPASS\tVARID=FMR1\tREPCN:REPCI:SO\t{call}\n");
        let am = format!("A={}", t.put("A_eh.vcf", &vcf("A", &record)));
        let (rc, log) = run(&t, &a, &b, &["--eh", &am]);
        assert_eq!(rc, 0, "{log}");
        let rows = by_gene(&t.path("out/couple_A_B.tsv"));
        assert_eq!(rows.contains_key("FMR1"), unresolved, "{call}: {rows:?}");
        let report = read(&t.path("out/couple_A_B.md"));
        let line = report
            .lines()
            .find(|l| l.starts_with("| A |") && l.contains("0 expanded"))
            .unwrap_or_else(|| panic!("{call}: {report}"));
        assert_eq!(line.contains("1 unresolved"), unresolved, "{call}: {line}");
        if unresolved {
            let found = cell(&rows, "FMR1", "findings_a");
            assert!(
                found.contains("unresolved repeat estimate"),
                "{call}: {found}"
            );
            let risk = cell(&rows, "FMR1", "offspring_risk");
            assert!(
                risk.contains("A: transmission unresolved"),
                "{call}: {risk}"
            );
        }
    }
}

/// An FMR1 call that did not pass its filter settles nothing, at any size.
#[test]
fn an_fmr1_call_that_failed_its_filter_is_unresolved() {
    let (a, b) = (vcf("A", ""), vcf("B", ""));
    for (filter, call, unresolved) in [
        ("LowDepth", "30/30:29-31/29-31", true),
        ("LowDepth", "30/48:29-31/47-50", true),
        ("LowDepth", "30:29-31", true),
        ("PASS", "30/30:29-31/29-31", false),
        (".", "30/30:29-31/29-31", false),
    ] {
        let t = Dir::new("gate-fmr1-filter");
        let record =
            format!("chrX\t147912050\t.\tC\t<STR>\t.\t{filter}\tVARID=FMR1\tREPCN:REPCI\t{call}\n");
        let am = format!(
            "A={}",
            t.put("A_eh.vcf", &vcf("A", &(record + &normal_repeat("FXN"))))
        );
        let (rc, log) = run(&t, &a, &b, &["--eh", &am]);
        assert_eq!(rc, 0, "{log}");
        let at = format!("{filter} {call}");
        let rows = by_gene(&t.path("out/couple_A_B.tsv"));
        assert_eq!(rows.contains_key("FMR1"), unresolved, "{at}: {rows:?}");
        let report = read(&t.path("out/couple_A_B.md"));
        let want = if unresolved {
            "| 0 expanded, 1 unresolved |"
        } else {
            "| 0 expanded |"
        };
        assert!(
            report
                .lines()
                .any(|l| l.starts_with("| A |") && l.ends_with(want)),
            "{at}: {report}"
        );
        if unresolved {
            assert!(cell(&rows, "FMR1", "findings_a").contains("FILTER LowDepth"));
            let risk = cell(&rows, "FMR1", "offspring_risk");
            assert!(risk.contains("A: transmission unresolved"), "{at}: {risk}");
            assert!(
                !report.contains("not counted as findings"),
                "{at}: {report}"
            );
        }
    }
}

/// An FXN call without a size, or one that did not pass its filter, is shown
/// as unresolved. A call that settles both sizes reads as before, and one
/// allele that is surely expanded still counts beside an unread copy.
#[test]
fn an_fxn_call_that_settles_nothing_is_unresolved() {
    const SIZED: &str = "GT:REPCN:REPCI";
    let (a, b) = (vcf("A", ""), vcf("B", ""));
    let one = "0 expanded, 1 unresolved";
    let expanded = "120 GAA (100–140, expanded range)";
    for (filter, columns, call, want, finding) in [
        (
            "PASS",
            SIZED,
            "1/1:./.:./.",
            one,
            "unresolved repeat estimate / unresolved repeat estimate",
        ),
        (
            "PASS",
            SIZED,
            "1:.:.",
            one,
            "unresolved repeat estimate / second copy not reported",
        ),
        // A record without a repeat field, and sizes without a genotype.
        ("PASS", "GT", "./.", one, "genotype not called"),
        (
            "PASS",
            SIZED,
            "./.:9/12:9-9/12-12",
            one,
            "genotype not called",
        ),
        (
            "PASS",
            SIZED,
            "1/1:30/.:29-31/.",
            one,
            "30 GAA (29–31, under the expanded range) / unresolved repeat estimate",
        ),
        // Without an interval the size supports nothing.
        (
            "PASS",
            "GT:REPCN",
            "1/1:120/.",
            one,
            "120 GAA (expanded range, no usable interval) / unresolved repeat estimate",
        ),
        (
            "PASS",
            SIZED,
            "1/1:120/.:100-140/.",
            "1 expanded, 1 unresolved",
            expanded,
        ),
        (
            "LowDepth",
            SIZED,
            "1/1:9/12:9-9/12-12",
            one,
            "FILTER LowDepth",
        ),
        (
            "LowDepth",
            SIZED,
            "1/1:9/120:9-9/100-140",
            one,
            "FILTER LowDepth",
        ),
        ("PASS", SIZED, "1/1:9/12:9-9/12-12", "0 expanded", ""),
        (".", SIZED, "1/1:9/12:9-9/12-12", "0 expanded", ""),
        (
            "PASS",
            SIZED,
            "0/1:9/120:9-9/100-140",
            "1 expanded",
            expanded,
        ),
    ] {
        let t = Dir::new("gate-fxn-open");
        let record =
            format!("chr9\t69037286\t.\tG\t<STR>\t.\t{filter}\tVARID=FXN\t{columns}\t{call}\n");
        let am = format!(
            "A={}",
            t.put("A_eh.vcf", &vcf("A", &(record + &normal_repeat("FMR1"))))
        );
        let (rc, log) = run(&t, &a, &b, &["--eh", &am]);
        assert_eq!(rc, 0, "{log}");
        let at = format!("{filter} {columns} {call}");
        let rows = by_gene(&t.path("out/couple_A_B.tsv"));
        assert_eq!(
            rows.contains_key("FXN"),
            !finding.is_empty(),
            "{at}: {rows:?}"
        );
        if !finding.is_empty() {
            let found = cell(&rows, "FXN", "findings_a");
            assert!(found.contains(finding), "{at}: {found}");
            // Only a supported expansion counts as a finding of the partner.
            assert_eq!(
                cell(&rows, "FXN", "result"),
                if want == one {
                    "unresolved"
                } else {
                    "one_partner"
                },
                "{at}: {rows:?}"
            );
            // No risk is modelled from a repeat estimate, settled or open.
            let risk = cell(&rows, "FXN", "offspring_risk");
            assert!(
                risk.starts_with("condition-specific review"),
                "{at}: {risk}"
            );
        }
        let report = read(&t.path("out/couple_A_B.md"));
        assert!(
            report
                .lines()
                .any(|l| l.starts_with("| A |") && l.ends_with(&format!("| {want} |"))),
            "{at}: {report}"
        );
    }
}

/// An FXN allele estimated below 66 GAA whose interval reaches 66 is shown as
/// unresolved, and an expanded allele beside it still counts. An interval
/// that ends below 66 changes nothing.
#[test]
fn an_fxn_interval_that_reaches_the_expanded_range_is_unresolved() {
    let (a, b) = (vcf("A", ""), vcf("B", ""));
    for (sizes, intervals, want, open) in [
        (
            "9/60",
            "9-9/50-66",
            "0 expanded, 1 unresolved",
            "60 GAA (50–66, interval crosses 66)",
        ),
        ("9/60", "9-9/50-65", "0 expanded", ""),
        (
            "40/120",
            "35-70/100-140",
            "1 expanded, 1 unresolved",
            "40 GAA (35–70, interval crosses 66)",
        ),
        ("9/120", "9-9/100-140", "1 expanded", ""),
    ] {
        let t = Dir::new("gate-fxn-interval");
        let call = format!("1/1:{sizes}:{intervals}");
        let record =
            format!("chr9\t69037286\t.\tG\t<STR>\t.\tPASS\tVARID=FXN\tGT:REPCN:REPCI\t{call}\n");
        let am = format!(
            "A={}",
            t.put("A_eh.vcf", &vcf("A", &(record + &normal_repeat("FMR1"))))
        );
        let (rc, log) = run(&t, &a, &b, &["--eh", &am]);
        assert_eq!(rc, 0, "{log}");
        let at = format!("{sizes} {intervals}");
        let rows = by_gene(&t.path("out/couple_A_B.tsv"));
        assert_eq!(rows.contains_key("FXN"), want != "0 expanded", "{at}");
        if rows.contains_key("FXN") {
            let found = cell(&rows, "FXN", "findings_a");
            assert_eq!(
                found.contains("interval crosses 66"),
                !open.is_empty(),
                "{at}: {found}"
            );
            assert!(found.contains(open), "{at}: {found}");
            let risk = cell(&rows, "FXN", "offspring_risk");
            assert!(
                risk.starts_with("condition-specific review"),
                "{at}: {risk}"
            );
        }
        let report = read(&t.path("out/couple_A_B.md"));
        assert!(
            report
                .lines()
                .any(|l| l.starts_with("| A |") && l.ends_with(&format!("| {want} |"))),
            "{at}: {report}"
        );
    }
}

/// A locus the VCF has no record of was not looked at: it reads as not
/// assessed, never as "0 expanded", in the table, the X-linked section (FMR1)
/// and the list of gaps.
#[test]
fn a_repeat_locus_without_a_record_is_not_assessed() {
    let (a, b) = (vcf("A", ""), vcf("B", ""));
    let none = "in the ExpansionHunter VCF";
    for (loci, table, x_linked, gap) in [
        (
            &["FMR1", "FXN"][..],
            "0 expanded".to_owned(),
            String::new(),
            String::new(),
        ),
        (
            &["FMR1"][..],
            format!("0 expanded; FXN not assessed (no FXN record {none}, step 09)"),
            String::new(),
            format!("- FXN repeats of A: no FXN record {none} (step 09)."),
        ),
        (
            &["FXN"][..],
            format!("0 expanded; FMR1 not assessed (no FMR1 record {none}, step 09)"),
            format!("FMR1 repeats of A (no FMR1 record {none}, step 09)"),
            format!("- FMR1 repeats of A: no FMR1 record {none} (step 09)."),
        ),
        (
            &["HTT"][..],
            format!("not assessed (no FMR1 or FXN record {none}, step 09)"),
            format!("FMR1 repeats of A (no FMR1 record {none}, step 09)"),
            format!("- FMR1 and FXN repeats of A: no FMR1 or FXN record {none} (step 09)."),
        ),
    ] {
        let t = Dir::new("gate-repeat-no-record");
        let records: String = loci.iter().map(|l| normal_repeat(l)).collect();
        let am = format!("A={}", t.put("A_eh.vcf", &vcf("A", &records)));
        let (rc, log) = run(&t, &a, &b, &["--eh", &am]);
        assert_eq!(rc, 0, "{log}");
        let report = read(&t.path("out/couple_A_B.md"));
        assert!(
            report
                .lines()
                .any(|l| l.starts_with("| A |") && l.ends_with(&format!("| {table} |"))),
            "{loci:?}: {report}"
        );
        assert_eq!(
            report.contains("FMR1 repeats of A ("),
            !x_linked.is_empty(),
            "{loci:?}: {report}"
        );
        assert!(report.contains(&x_linked), "{loci:?}: {report}");
        assert_eq!(
            report.contains(" repeats of A: no "),
            !gap.is_empty(),
            "{loci:?}: {report}"
        );
        assert!(report.contains(&gap), "{loci:?}: {report}");
    }
}

/// A gene that also has a dominant condition keeps the chart and the split
/// genotype's counselling when ClinVar names the recessive condition of the
/// list for each change. A name that covers a dominant form as well does not.
#[test]
fn a_verified_recessive_condition_keeps_its_model_in_a_gene_with_a_dominant_one() {
    let t = Dir::new("gate-dual");
    for (chrom, pos, gene, condition, recessive) in [
        (
            "chr13",
            20_189_500,
            "GJB2",
            "Autosomal_recessive_nonsyndromic_hearing_loss_1A",
            true,
        ),
        ("chr11", 5_226_500, "HBB", "beta_Thalassemia", true),
        ("chr11", 5_226_500, "HBB", "Hb_SS_disease", true),
        (
            "chr11",
            5_226_500,
            "HBB",
            "Dominant_beta-thalassemia",
            false,
        ),
        ("chr1", 215_700_000, "USH2A", "Usher_syndrome_type_2A", true),
        (
            "chr8",
            89_950_000,
            "NBN",
            "Nijmegen_breakage_syndrome",
            true,
        ),
        ("chr1", 21_560_000, "ALPL", "Hypophosphatasia", false),
    ] {
        let site = |alt: &str| format!("{chrom}\t{pos}\t.\tA\t{alt}");
        let one = hit(&site("G"), gene, condition, "0/1:60:30");
        let (rc, log) = run(&t, &vcf("A", &one), &vcf("B", &one), &[]);
        assert_eq!(rc, 0, "{log}");
        let rows = by_gene(&t.path("out/couple_A_B.tsv"));
        assert_eq!(
            cell(&rows, gene, "genotype_model"),
            if recessive { "ar_het_cross" } else { "." },
            "{gene} {condition}"
        );
        let half = |alt: &str, index: u8, gt: &str| {
            hit(&site(alt), gene, condition, &format!("{gt}:60:30")).replace(
                "GENEINFO=",
                &format!("PGP_SPLIT_FROM={chrom}|{pos}|A|G,T|{index};GENEINFO="),
            )
        };
        let both = half("G", 1, "1/.") + &half("T", 2, "./1");
        let (rc, log) = run(&t, &vcf("A", &both), &vcf("B", ""), &[]);
        assert_eq!(rc, 0, "{log}");
        let rows = by_gene(&t.path("out/couple_A_B.tsv"));
        let why = cell(&rows, gene, "explanation");
        assert!(why.contains("one on each copy"), "{gene}: {why}");
        assert_eq!(
            why.contains("itself in A, not a carrier state"),
            recessive,
            "{gene} {condition}: {why}"
        );
    }
}

/// A row that keeps its model still says what one changed copy can mean for
/// the partner who has it, when the condition's name does not settle it.
#[test]
fn a_modelled_row_names_what_one_copy_can_mean() {
    let t = Dir::new("gate-one-copy");
    for (site, gene, condition, says) in [
        (
            "chr1\t21560000\t.\tA\tG",
            "ALPL",
            "Hypophosphatasia",
            Some("can cause a dominant condition"),
        ),
        (
            "chr8\t89950000\t.\tA\tG",
            "NBN",
            "Nijmegen_breakage_syndrome",
            Some("has been linked to a health risk of its own"),
        ),
        ("chr7\t117500000\t.\tA\tG", "CFTR", "Cystic_fibrosis", None),
        (
            "chr13\t20189500\t.\tAG\tA",
            "GJB2",
            "Autosomal_recessive_nonsyndromic_hearing_loss_1A",
            None,
        ),
    ] {
        let one = hit(site, gene, condition, "0/1:60:30");
        let (rc, log) = run(&t, &vcf("A", &one), &vcf("B", ""), &[]);
        assert_eq!(rc, 0, "{log}");
        let rows = by_gene(&t.path("out/couple_A_B.tsv"));
        let why = cell(&rows, gene, "explanation");
        let note = format!("One changed copy of {gene} {}", says.unwrap_or_default());
        assert_eq!(why.contains(&note), says.is_some(), "{why}");
    }
}

#[test]
fn rejects_duplicate_and_invalid_envelope_metadata() {
    for (i, extra) in [
        "##fileformat=VCFv4.2",
        "##PGP_CLINVAR_HIT_COUNT=+0",
        "##PGP_CLINVAR_HIT_COUNT=0\n##PGP_CLINVAR_HIT_COUNT=0",
        "##PGP_CLINVAR_HIT_COUNT",
        "##PGP_CLINVAR_HIT_COUNT=1",
    ]
    .into_iter()
    .enumerate()
    {
        let t = Dir::new(&format!("gate-envelope-{i}"));
        let a = vcf("A", "").replace("#CHROM", &format!("{extra}\n#CHROM"));
        let (rc, log) = run(&t, &a, &vcf("B", ""), &[]);
        assert_eq!(rc, 2, "{extra} {log}");
    }
}

#[test]
fn review_couple_reader_keeps_strict_utf8_for_vcf_headers() {
    let t = Dir::new("strict-source");
    let ped = t.put("ped.tsv", PED);
    let path = t.path("a.vcf");
    let mut bytes = b"##fileformat=VCFv4.2\n##source=M\xfcller\n".to_vec();
    bytes.extend_from_slice(format!("{COLUMNS}\tA\n").as_bytes());
    std::fs::write(&path, bytes).unwrap();
    let a = format!("A={path}");
    let b = format!("B={}", t.put("b.vcf", &vcf("B", "")));
    let (rc, log) = og(
        "screen",
        &[
            "--pedigree",
            &ped,
            "--genes",
            &repo("assets/carrier_genes.tsv"),
            "--clinvar",
            &a,
            "--clinvar",
            &b,
            "--out-dir",
            &t.path("out"),
        ],
    );
    assert_eq!(rc, 2, "{log}");
    assert!(log.to_ascii_lowercase().contains("utf"), "{log}");
}

/// A pedigree that leaves both sexes open, so the declared words decide what
/// the X-linked lines say.
const PED_NO_SEX: &str = "sample\tsex\tfather\tmother\tpartner\nA\t.\t.\t.\tB\nB\t.\t.\t.\tA\n";

fn declared(t: &Dir, words: &[&str]) -> (u8, String) {
    let ped = t.put("ped.tsv", PED_NO_SEX);
    let otc = hit(
        "chrX\t38367332\t.\tG\tA",
        "OTC",
        "Ornithine_transcarbamylase_deficiency",
        "0/1:60:30",
    );
    let a = format!("A={}", t.put("a.vcf", &vcf("A", &otc)));
    let b = format!("B={}", t.put("b.vcf", &vcf("B", "")));
    let (genes, out) = (repo("assets/carrier_genes.tsv"), t.path("out"));
    let mut args = vec!["--pedigree", &ped, "--genes", &genes, "--out-dir", &out];
    args.extend(["--clinvar", &a, "--clinvar", &b]);
    for w in words {
        args.extend(["--declared-sex", w]);
    }
    og("screen", &args)
}

#[test]
fn a_declared_sex_that_is_no_sex_stops_the_screen() {
    let t = Dir::new("gate-declared-bad");
    let old = t.put("out/couple_A_B.tsv", "earlier\n");
    for word in ["femal", "Female", "f", "unknown", " female"] {
        let (rc, log) = declared(&t, &[&format!("A={word}"), "B=male"]);
        assert_eq!(rc, 2, "{word:?}: {log}");
        let said = format!(
            "--declared-sex A={word}: invalid choice: '{word}' (choose from 'male', 'female', '')"
        );
        assert!(log.contains(&said), "{word:?}: {log}");
        assert_eq!(
            read(&old),
            "earlier\n",
            "{word:?}: the earlier report is kept"
        );
    }
}

#[test]
fn a_declared_sex_decides_the_x_linked_line_and_an_empty_one_is_none() {
    let t = Dir::new("gate-declared-good");
    let table = t.path("out/couple_A_B.tsv");
    let (rc, log) = declared(&t, &["A=female", "B=male"]);
    assert_eq!(rc, 0, "{log}");
    let known = read(&table);
    assert_eq!(
        cell(&by_gene(&table), "OTC", "offspring_risk"),
        "A: each child 1 in 2 to inherit"
    );
    let (rc, log) = declared(&t, &["A=", "B="]);
    assert_eq!(rc, 0, "{log}");
    let empty = read(&table);
    let (rc, log) = declared(&t, &[]);
    assert_eq!(rc, 0, "{log}");
    assert_eq!(empty, read(&table), "an empty sex is the same as none");
    assert_ne!(known, empty, "the sex changes the X-linked line");
}

#[test]
fn a_sample_with_two_declared_sexes_stops_the_screen() {
    let t = Dir::new("gate-declared-twice");
    let old = t.put("out/couple_A_B.tsv", "earlier\n");
    for second in ["A=male", "A=female", "A="] {
        let (rc, log) = declared(&t, &["A=female", second, "B=male"]);
        assert_eq!(rc, 2, "{second}: {log}");
        assert!(log.contains("--declared-sex names 'A' twice"), "{log}");
        assert_eq!(read(&old), "earlier\n", "the earlier report is kept");
    }
}

#[test]
fn a_declared_sex_without_its_sample_or_equals_sign_stops_the_screen() {
    let t = Dir::new("gate-declared-no-equals");
    let old = t.put("out/couple_A_B.tsv", "earlier\n");
    for value in ["A", "female", "=female"] {
        let (rc, log) = declared(&t, &[value, "B=male"]);
        assert_eq!(rc, 2, "{value}: {log}");
        let said = format!("--declared-sex takes ID=SEX, got '{value}'");
        assert!(log.contains(&said), "{log}");
        assert_eq!(read(&old), "earlier\n", "the earlier report is kept");
    }
}

#[test]
fn a_declared_sex_of_nobody_in_the_family_is_a_warning() {
    let t = Dir::new("gate-declared-stranger");
    let table = t.path("out/couple_A_B.tsv");
    let (rc, plain) = declared(&t, &["A=female", "B=male"]);
    assert_eq!(rc, 0, "{plain}");
    assert!(!plain.contains("WARNING"), "{plain}");
    let family_only = read(&table);
    let (rc, log) = declared(&t, &["A=female", "Z=male", "B=male"]);
    assert_eq!(rc, 0, "{log}");
    // The helper gives stdout and then stderr, so the warning comes last.
    let warning = "WARNING: --declared-sex Z: 'Z' is not in the pedigree, so its sex is not used; the family is A, B\n";
    assert!(log.ends_with(warning), "{log}");
    assert_eq!(log.matches("WARNING").count(), 1, "{log}");
    assert_eq!(read(&table), family_only, "the run goes on unchanged");
}

/// ALG11 overlaps ATP7B, a gene that a sample can have withheld. What was called
/// there changes nothing that the couple reads of an ALG11 hit beside it.
#[test]
fn a_call_in_a_withheld_gene_changes_no_estimate() {
    let t = Dir::new("gate-withheld-neighbour");
    let alg11 = |pos: u64| {
        hit(
            &format!("chr13\t{pos}\t.\tC\tT"),
            "ALG11",
            "ALG11-CDG",
            "0/1:60:30",
        )
    };
    let tagged = |row: &str, tag: &str| row.replacen("GENEINFO=", &format!("{tag};GENEINFO="), 1);
    let screen = |a: &str, b: &str| {
        let (rc, log) = run(&t, &vcf("A", a), &vcf("B", b), &[]);
        assert_eq!(rc, 0, "{log}");
        ["out/couple_A_B.tsv", "out/couple_A_B.md"].map(|file| read(&t.path(file)))
    };
    // The control: far from the withheld gene the same pair gets its estimate.
    let far = alg11(52_020_000);
    screen(&far, &far);
    let rows = by_gene(&t.path("out/couple_A_B.tsv"));
    assert_eq!(cell(&rows, "ALG11", "genotype_model"), "ar_het_cross");

    // The margin is 2,000 bases, counted from the hit's last base.
    let (_, start, _) = og_summary::secondary_findings::listed_span("ATP7B").unwrap();
    for (bases, model) in [(2_001, "ar_het_cross"), (2_000, ".")] {
        let edge = alg11(start - bases);
        screen(&edge, &edge);
        let rows = by_gene(&t.path("out/couple_A_B.tsv"));
        assert_eq!(cell(&rows, "ALG11", "genotype_model"), model, "{bases}");
        // The same for a REF of three bases that ends there.
        let edge = edge.replacen(
            &format!("\t{}\t.\tC\tT", start - bases),
            &format!("\t{}\t.\tCAA\tC", start - bases - 2),
            1,
        );
        assert!(edge.contains("CAA"), "{edge}");
        screen(&edge, &edge);
        let rows = by_gene(&t.path("out/couple_A_B.tsv"));
        assert_eq!(
            cell(&rows, "ALG11", "genotype_model"),
            model,
            "{bases}, three bases"
        );
    }

    let near = alg11(52_012_202);
    let plain = screen(&near, &near);
    let rows = by_gene(&t.path("out/couple_A_B.tsv"));
    assert_eq!(cell(&rows, "ALG11", "genotype_model"), ".");
    assert!(cell(&rows, "ALG11", "findings_a").contains("no genotype estimate"));
    for tag in [
        "PGP_NEIGHBOUR=chr13:52012195:G:A:7:unknown:same_gene",
        "PGP_ONE_ALLELE=chr13:52012195:G:A",
        "PGP_PART_OF=chr13:52012195:GTTTTTTC:ATTTTTTT",
    ] {
        let with = screen(&tagged(&near, tag), &near);
        assert_eq!(with, plain, "{tag}");
    }

    // A deletion longer than that margin starts in the withheld gene and ends
    // beside a hit that gets its estimate: the hit reads as without it.
    let clear = alg11(52_015_000);
    let plain = screen(&clear, &clear);
    let rows = by_gene(&t.path("out/couple_A_B.tsv"));
    assert_eq!(cell(&rows, "ALG11", "genotype_model"), "ar_het_cross");
    let long = format!("chr13:52012100:{}:G", "G".repeat(2_896));
    for tag in [
        format!("PGP_NEIGHBOUR={long}:5:unknown:same_gene"),
        format!("PGP_ONE_ALLELE={long}"),
        format!("PGP_PART_OF={long}"),
    ] {
        let with = screen(&tagged(&clear, &tag), &clear);
        assert_eq!(with, plain, "{}", &tag[..40]);
    }
    // The control: one that stays clear of the gene still takes the estimate.
    for tag in [
        "PGP_NEIGHBOUR=chr13:52014995:G:A:5:unknown:same_gene",
        "PGP_ONE_ALLELE=chr13:52014995:G:A",
        "PGP_PART_OF=chr13:52014995:GTTTTC:ATTTTT",
    ] {
        screen(&tagged(&clear, tag), &clear);
        let rows = by_gene(&t.path("out/couple_A_B.tsv"));
        assert_eq!(cell(&rows, "ALG11", "genotype_model"), ".", "{tag}");
    }

    // A hit of the withheld gene itself: its neighbour there gets no place.
    let own = hit(
        "chr13\t51950000\t.\tC\tT",
        "ATP7B",
        "Wilson_disease",
        "0/1:60:30",
    );
    let beside = tagged(&own, "PGP_NEIGHBOUR=chr13:51950003:G:A:3:unknown:same_gene");
    for text in screen(&beside, &own) {
        assert!(text.contains("51950000"), "{text}");
        assert!(!text.contains("51950003"), "{text}");
        assert!(
            text.contains("another called variant lies nearby"),
            "{text}"
        );
    }
    let rows = by_gene(&t.path("out/couple_A_B.tsv"));
    assert_eq!(cell(&rows, "ATP7B", "genotype_model"), ".");
}
