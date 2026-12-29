//! `og lookup` on the synthetic gVCF, annotated VCF, gene lines, site table
//! and summary of `tests/parity/inputs/lookup`: what the old
//! `tests/test_genome_lookup.py` checked, the coverage union, and the same
//! answers through a tabix index as from a whole-file read.

use std::path::{Path, PathBuf};

fn inputs() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../../tests/parity/inputs/lookup")
}

fn p(name: &str) -> String {
    inputs().join(name).to_string_lossy().into_owned()
}

/// Runs `og lookup ARGS`: exit code, stdout, stderr.
fn og(args: &[&str]) -> (u8, String, String) {
    let args: Vec<String> = args.iter().map(|s| (*s).to_owned()).collect();
    let (mut out, mut err) = (Vec::new(), Vec::new());
    let rc = og_lookup::cli(&args, &mut out, &mut err);
    (
        rc,
        String::from_utf8(out).unwrap(),
        String::from_utf8(err).unwrap(),
    )
}

fn resolve(extra: &[&str]) -> (u8, String) {
    let mut a = vec!["resolve"];
    a.extend_from_slice(extra);
    let (rc, out, _) = og(&a);
    (rc, out)
}

fn report(
    kind: &str,
    query: &str,
    chrom: &str,
    start: u64,
    end: u64,
    files: &[&str],
) -> (u8, String) {
    let (s, e) = (start.to_string(), end.to_string());
    let mut a = vec![
        "report", "--query", query, "--kind", kind, "--chrom", chrom, "--start", &s, "--end", &e,
    ];
    a.extend_from_slice(files);
    let (rc, out, err) = og(&a);
    // A successful answer writes only notes (how a file was read) to stderr.
    assert!(
        rc != 0 || err.lines().all(|l| l.starts_with("NOTE: ")),
        "stderr: {err}"
    );
    (rc, out)
}

#[test]
fn resolve_finds_rsids_and_genes_where_the_python_did() {
    let (sites, ann, gtf, traits) = (
        p("sites.tsv.gz"),
        p("ann.vcf"),
        p("gencode.v50.basic.genes.gtf"),
        p("traits.tsv"),
    );
    let (rc, out) = resolve(&["--query", "rs2002", "--sites", &sites, "--annotated", &ann]);
    assert_eq!(rc, 0);
    // The table names rs2002 twice at the same GRCh38 position: one row.
    assert_eq!(
        out,
        "site\tchr7\t150\t150\tA\tthe consumer site table (dbSNP positions)\n"
    );
    let (rc, out) = resolve(&["--query", "RS6006", "--table", &traits]);
    assert_eq!(
        (rc, out.as_str()),
        (0, "site\tchr7\t180\t180\tG\ttraits.tsv\n")
    );
    // rs1001 is in Existing_variation; rs10011 is another rsID.
    let (rc, out) = resolve(&["--query", "rs1001", "--sites", &sites, "--annotated", &ann]);
    assert_eq!(rc, 0);
    assert_eq!(
        out,
        "site\tchr7\t250\t250\tC\tthe annotated VCF (a variant called in this sample)\n"
    );
    let (rc, out) = resolve(&["--query", "rs999", "--sites", &sites, "--annotated", &ann]);
    assert_eq!((rc, out.as_str()), (3, ""));
    let (rc, out) = resolve(&["--query", "genea", "--genes", &gtf]);
    assert_eq!(
        (rc, out.as_str()),
        (0, "gene\tchr7\t90\t700\t.\tGENCODE 50 (GENEA)\n")
    );
    let (rc, out) = resolve(&["--query", "GENEX", "--genes", &gtf]);
    assert_eq!(rc, 0);
    assert_eq!(out.lines().count(), 2, "both pseudoautosomal copies: {out}");
    assert_eq!(resolve(&["--query", "NOPE1", "--genes", &gtf]).0, 3);
    assert_eq!(resolve(&["--query", "GENEA"]).0, 3);
    assert_eq!(resolve(&["--query", "a b"]).0, 2);
}

#[test]
fn a_search_that_finds_nothing_names_the_sections_not_read() {
    let (g, a, s) = (p("g.vcf"), p("ann.vcf"), p("summary.json"));
    let files = [
        "--gvcf",
        g.as_str(),
        "--annotated",
        a.as_str(),
        "--summary",
        s.as_str(),
    ];
    // The ClinVar section of the summary is missing: a search that finds
    // nothing says so, never a bare "none of the reports mentions".
    let out = report("site", "rs9999", "chr7", 350, 350, &files).1;
    assert!(
        out.contains(
            "none of the reports mentions rs9999 in the sections that ran; \
             not read: ClinVar screen (step 06, missing)"
        ),
        "{out}"
    );
}

/// The ClinVar section is missing and PharmCAT mentions the gene: the answer
/// still names the section not read. A position with no name to search for
/// gets the same line.
#[test]
fn every_answer_names_the_sections_not_read() {
    let (g, a, s) = (p("g.vcf"), p("ann.vcf"), p("summary.json"));
    let files = [
        "--gvcf",
        g.as_str(),
        "--annotated",
        a.as_str(),
        "--summary",
        s.as_str(),
    ];
    let unread = "\n  not read: ClinVar screen (step 06, missing)\n";
    let out = report("gene", "GENEA", "chr7", 90, 700, &files).1;
    assert!(
        out.contains("PharmCAT (step 07):") && out.contains(unread),
        "{out}"
    );
    let out = report("site", "chr7:350", "chr7", 350, 350, &files).1;
    assert!(
        out.contains("no report section is indexed by this position alone") && out.contains(unread),
        "{out}"
    );
}

/// An SNV on one copy and a deletion over it on the other: the genotype line
/// names the deletion and does not call the SNV plainly heterozygous. Without
/// the deletion the line is the usual one.
#[test]
fn a_site_inside_a_deletion_on_the_other_copy_names_it() {
    /// Removed when the test ends, also when it fails.
    struct Temp(std::path::PathBuf);
    impl Drop for Temp {
        fn drop(&mut self) {
            let _ = std::fs::remove_file(&self.0);
        }
    }
    let file =
        Temp(std::env::temp_dir().join(format!("og-lookup-inside-{}.vcf", std::process::id())));
    let path = &file.0;
    let del = "chr1\t998\t.\tCTAG\tC,<*>\t50\tPASS\t.\tGT:GQ:DP\t0/1:50:30\n";
    let site = |del: &str| {
        std::fs::write(
            path,
            format!(
                "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n{del}\
                 chr1\t1000\t.\tA\tG,<*>\t50\tPASS\t.\tGT:GQ:DP\t0/1:50:30\n"
            ),
        )
        .unwrap();
        let (rc, out, err) = og(&["query", "--gvcf", path.to_str().unwrap(), "chr1:1000"]);
        assert_eq!(rc, 0, "{err}");
        out
    };
    let out = site(del);
    assert!(
        out.contains(
            "  genotype: A/G; this position also lies inside the deletion chr1:998 CTAG>C, \
             genotype CTAG/C (heterozygous). Read these calls together: the genotype at this \
             position may not show how many copies are left.\n"
        ) && !out.contains("heterozygous; REF"),
        "{out}"
    );
    let out = site("");
    assert!(
        out.contains("  genotype: A/G (heterozygous; REF A, ALT G)\n"),
        "{out}"
    );
}

#[test]
fn a_site_reads_the_gvcf_as_the_python_did() {
    let (g, a, s) = (p("g.vcf"), p("ann.vcf"), p("summary.json"));
    let files = [
        "--gvcf",
        g.as_str(),
        "--annotated",
        a.as_str(),
        "--summary",
        s.as_str(),
    ];
    let site = |q: &str, pos: u64, extra: &[&str]| {
        let mut f = files.to_vec();
        f.extend_from_slice(extra);
        report("site", q, "chr7", pos, pos, &f).1
    };
    let out = site("rs2002", 150, &["--ref", "A"]);
    assert!(
        out.contains(
            "genotype: A/A (homozygous reference, inside the reference block chr7:100-200)"
        ),
        "{out}"
    );
    assert!(
        out.contains(
            "genotype: A/A (homozygous reference, inside the reference block chr7:100-200)\n  \
             copy number: not checked; the genotype is read from the small-variant calls with \
             two copies assumed"
        ),
        "{out}"
    );
    assert!(
        out.contains("lowest depth in the block 31") && out.contains("genotype quality 50"),
        "{out}"
    );
    assert!(
        out.contains("no variant of this sample here in the annotated VCF"),
        "{out}"
    );
    assert!(
        out.contains("Traits panel (step 42) (stale: from an earlier run):"),
        "{out}"
    );
    assert!(site("chr7:150", 150, &[]).contains("genotype: ref/ref (homozygous reference"));
    let out = site("chr7:350", 350, &[]);
    assert!(
        out.contains("genotype: no call (no gVCF record covers this position"),
        "{out}"
    );
    assert!(
        site("chr7:405", 405, &[])
            .contains("genotype: no call (reference block chr7:400-410 has no genotype)")
    );
    let out = site("rs1001", 250, &[]);
    assert!(
        out.contains("genotype: C/T (heterozygous; REF C, ALT T)"),
        "{out}"
    );
    assert!(
        out.contains("depth 33") && out.contains("QUAL 42.5"),
        "{out}"
    );
    // The most severe entry: missense in GENEA, not GENEZ upstream.
    assert!(
        out.contains("gene: GENEA") && !out.contains("gene: GENEZ"),
        "{out}"
    );
    assert!(
        out.contains("ClinVar (pipeline's ClinVar file): Pathogenic"),
        "{out}"
    );
    assert!(
        out.contains("ClinVar review status: criteria provided, multiple submitters"),
        "{out}"
    );
    assert!(
        out.contains("PharmCAT (step 07):") && !out.contains("MUST-NOT-PRINT"),
        "{out}"
    );
    assert!(site("chr7:600", 600, &[]).contains("filter: RefCall"));
    let out = site("chr7:660", 660, &[]);
    assert!(
        out.contains("genotype: C|G (heterozygous; REF A, ALT C,G)"),
        "{out}"
    );
}

#[test]
fn a_gene_lists_its_variants_and_its_called_bases() {
    let (g, a, s) = (p("g.vcf"), p("ann.vcf"), p("summary.json"));
    let (rc, out) = report(
        "gene",
        "GENEA",
        "chr7",
        90,
        700,
        &[
            "--gvcf",
            &g,
            "--annotated",
            &a,
            "--summary",
            &s,
            "--source",
            "GENCODE 50 (GENEA)",
        ],
    );
    assert_eq!(rc, 0);
    assert!(
        out.contains("chr7:250 C>T C/T (heterozygous; COSV1,rs1001"),
        "{out}"
    );
    assert!(
        !out.contains("chr7:650"),
        "a variant of another gene: {out}"
    );
    // 100-200, 250, 251-299, 500-520 (the deletion 500-503 and the block
    // 501-520 count once), 650 and 660: 174 of 611 usable bases.
    assert!(
        out.contains("174 of 611 bases of the whole gene span, introns included, have a usable genotype call (28.5%)"),
        "{out}"
    );
    let (_, out) = report("gene", "GENEA", "chr7", 90, 700, &["--gvcf", &g]);
    assert!(
        out.contains("chr7:650 T>G G/G (homozygous") && out.contains("filter RefCall"),
        "{out}"
    );
    assert!(
        !out.contains("chr7:100 "),
        "a block is not a variant: {out}"
    );
    assert!(out.contains("no summary.json for this sample"), "{out}");
}

#[test]
fn coverage_counts_overlapping_records_once() {
    // A 10-base gene, a 5-base deletion record at 100 and a reference block
    // over 101-103: 100-104 and 106-109 have a call, 9 bases. The Python
    // summed the records and said 10 (12 clamped to the span).
    let d1 = p("d1.g.vcf");
    let (rc, out) = report("gene", "GENED", "chr7", 100, 109, &["--gvcf", &d1]);
    assert_eq!(rc, 0);
    assert!(
        out.contains(
            "  gVCF: 9 of 10 bases of the whole gene span, introns included, have a usable genotype call (90.0%)"
        ),
        "{out}"
    );
}

#[test]
fn the_index_and_a_whole_file_read_give_the_same_answer() {
    for (q, kind, chrom, s, e) in [
        ("rs1001", "site", "chr7", 250, 250),
        ("chr7:502", "site", "chr7", 502, 502),
        ("GENEA", "gene", "chr7", 90, 700),
        ("GENEX", "gene", "chrX", 900, 1100),
        ("MT-RNR1", "gene", "chrM", 70, 1000),
    ] {
        let plain = report(
            kind,
            q,
            chrom,
            s,
            e,
            &["--gvcf", &p("g.vcf"), "--annotated", &p("ann.vcf")],
        );
        let tbi = report(
            kind,
            q,
            chrom,
            s,
            e,
            &["--gvcf", &p("g.vcf.gz"), "--annotated", &p("ann.vcf.gz")],
        );
        let csi = report(
            kind,
            q,
            chrom,
            s,
            e,
            &[
                "--gvcf",
                &p("csi.g.vcf.gz"),
                "--annotated",
                &p("ann.vcf.gz"),
            ],
        );
        assert_eq!(plain, tbi, "{q}");
        assert_eq!(plain, csi, "{q}");
    }
    // Through the index og builds, the answers are the same.
    let dir = std::env::temp_dir().join(format!("og-lookup-owned-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let (g, a) = (dir.join("g.vcf.gz"), dir.join("ann.vcf.gz"));
    std::fs::copy(p("g.vcf.gz"), &g).unwrap();
    std::fs::copy(p("ann.vcf.gz"), &a).unwrap();
    og_io::owned_index::own(&g).unwrap();
    og_io::owned_index::own(&a).unwrap();
    let (g, a) = (g.to_string_lossy(), a.to_string_lossy());
    for (q, kind, chrom, s, e) in [
        ("rs1001", "site", "chr7", 250, 250),
        ("GENEA", "gene", "chr7", 90, 700),
        ("MT-RNR1", "gene", "chrM", 70, 1000),
    ] {
        let plain = report(
            kind,
            q,
            chrom,
            s,
            e,
            &["--gvcf", &p("g.vcf"), "--annotated", &p("ann.vcf")],
        );
        let owned = report(kind, q, chrom, s, e, &["--gvcf", &g, "--annotated", &a]);
        assert_eq!(plain, owned, "{q}");
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn query_answers_every_query_and_says_how_it_read() {
    let base = [
        "query",
        "--sites",
        &p("sites.tsv.gz"),
        "--genes",
        &p("gencode.v50.basic.genes.gtf"),
        "--table",
        &p("traits.tsv"),
    ]
    .map(String::from);
    let run = |gvcf: &str, ann: &str, qs: &[&str]| {
        let mut a: Vec<&str> = base.iter().map(String::as_str).collect();
        a.extend(["--gvcf", gvcf, "--annotated", ann, "--"]);
        a.extend_from_slice(qs);
        og(&a)
    };
    let (rc, out, err) = run(
        &p("g.vcf.gz"),
        &p("ann.vcf.gz"),
        &["rs2002", "rs999", "GENEZ"],
    );
    assert_eq!(rc, 3, "the last failing query's code");
    // The indexes beside the inputs were not built by og: never read.
    assert!(err.contains("ERROR: rs999 was not found"), "{err}");
    assert!(
        err.contains(&format!(
            "NOTE: the index beside {} was not built by og for this file, so it is not used; reading the whole file.",
            p("g.vcf.gz")
        )),
        "{err}"
    );
    let blocks: Vec<&str> = out.split("\n\n").collect();
    // rs2002, a blank line for rs999, GENEZ.
    assert!(blocks[0].starts_with("== rs2002: chr7:150 "), "{out}");
    assert!(out.contains("\n\n\n== GENEZ: chr7:640-660 "), "{out}");
    assert!(out.ends_with("\n\n"), "{out}");
    let (rc, _, err) = run(&p("g.vcf"), &p("ann.vcf"), &["chr7:250"]);
    assert_eq!(rc, 0);
    assert_eq!(
        err.matches("has no .tbi index; reading the whole file")
            .count(),
        2,
        "{err}"
    );
    let (rc, _, err) = og(&["query", "--gvcf", &p("g.vcf")]);
    assert_eq!(rc, 2, "{err}");
}

/// Red first: a PLINK chromosome code or a chromosome GRCh38 does not have
/// is an invalid query (exit 2), not "no call" in the sample's file.
#[test]
fn a_chromosome_grch38_does_not_have_is_refused() {
    let run = |q: &str| {
        og(&[
            "query",
            "--sites",
            &p("sites.tsv.gz"),
            "--genes",
            &p("gencode.v50.basic.genes.gtf"),
            "--table",
            &p("traits.tsv"),
            "--gvcf",
            &p("g.vcf.gz"),
            "--annotated",
            &p("ann.vcf.gz"),
            "--",
            q,
        ])
    };
    let (rc, out, err) = run("chr23:5000000");
    assert_eq!(rc, 2, "{out}{err}");
    assert!(!out.contains("no call"), "{out}");
    assert!(
        err.contains("chr23 is not a GRCh38 chromosome: PLINK and AncestryDNA number X 23; ask for chrX:5000000"),
        "{err}"
    );
    for q in ["chr0:100", "chr1:300000000"] {
        let (rc, out, err) = run(q);
        assert_eq!(rc, 2, "{q}: {out}{err}");
        assert!(!out.contains("no call"), "{q}: {out}");
    }
    let (rc, _, err) = run("chr7:250");
    assert_eq!(rc, 0, "{err}");
}

#[test]
fn a_record_the_plp_only_clinvar_file_lacks_says_so_before_the_cache_class() {
    let dir = std::env::temp_dir().join(format!("og-lookup-plp-only-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let gvcf = dir.join("S.g.vcf");
    let header = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n";
    std::fs::write(
        &gvcf,
        format!("{header}chr1\t101\t.\tA\tT\t.\tPASS\t.\tGT\t0/1\nchr1\t102\t.\tA\tC\t.\tPASS\t.\tGT\t0/1\n"),
    )
    .unwrap();
    let body = "chr1\t101\t.\tA\tT\t.\tPASS\tCSQ=T|DEMOA|HIGH||pathogenic\tGT\t0/1\n\
                chr1\t102\t.\tA\tC\t.\tPASS\tCSQ=C|DEMOB|HIGH|Pathogenic|pathogenic\tGT\t0/1\n";
    let csq =
        "##INFO=<ID=CSQ,Description=\"Format: Allele|SYMBOL|IMPACT|ClinVar_CLNSIG|CLIN_SIG\">\n";
    let custom = "##INFO=<ID=ClinVar_CLNSIG,Number=.,Type=String,\
                  Description=\"CLNSIG. CLNSIG field from [PATH]/clinvar_pathogenic_chr.vcf.gz\">\n";
    let note = "ClinVar (pipeline's ClinVar file): not listed as pathogenic or likely pathogenic";
    let cache = "clinical significance (VEP cache): pathogenic";
    for (name, plp_only) in [("plp.vcf", true), ("other.vcf", false)] {
        let annotated = dir.join(name);
        let extra = if plp_only { custom } else { "" };
        std::fs::write(&annotated, format!("{extra}{csq}{header}{body}")).unwrap();
        let (rc, out, err) = og(&[
            "query",
            "--gvcf",
            gvcf.to_str().unwrap(),
            "--annotated",
            annotated.to_str().unwrap(),
            "chr1:101",
            "chr1:102",
        ]);
        assert_eq!(rc, 0, "{err}");
        let (first, second) = out.split_once("== chr1:102").unwrap();
        if plp_only {
            let at = first.find(note).unwrap_or_else(|| panic!("{out}"));
            assert!(at < first.find(cache).unwrap(), "{out}");
        } else {
            assert!(!first.contains(note), "{out}");
        }
        // A record the file holds keeps its own class, with no note.
        assert!(
            second.contains("ClinVar (pipeline's ClinVar file): Pathogenic"),
            "{out}"
        );
        assert!(!second.contains(note), "{out}");
    }
    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn a_site_names_its_strand_and_warns_at_an_a_t_site() {
    let dir = std::env::temp_dir().join(format!("og-lookup-strand-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let gvcf = dir.join("S.g.vcf");
    let header = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n";
    std::fs::write(
        &gvcf,
        format!(
            "{header}chr1\t101\t.\tA\tT,<NON_REF>\t50\tPASS\t.\tGT:GQ:DP\t0/1:50:30\n\
             chr1\t102\t.\tA\tC,<NON_REF>\t50\tPASS\t.\tGT:GQ:DP\t0/1:50:30\n"
        ),
    )
    .unwrap();
    let (rc, out, err) = og(&[
        "query",
        "--gvcf",
        gvcf.to_str().unwrap(),
        "chr1:101",
        "chr1:102",
    ]);
    std::fs::remove_dir_all(&dir).ok();
    assert_eq!(rc, 0, "{err}");
    let (at, ac) = out.split_once("== chr1:102").unwrap();
    for site in [at, ac] {
        assert!(
            site.contains("strand: bases are on the GRCh38 forward (+) strand"),
            "{out}"
        );
        // Only a minus-strand gene's alleles are complements on its strand.
        assert!(
            site.contains("for a gene on the minus strand each base is then the complement"),
            "{out}"
        );
    }
    // A>T is its own complement: the letters cannot orient a paper's alleles.
    assert!(at.contains("palindromic site (A/T or C/G)"), "{out}");
    assert!(!ac.contains("palindromic"), "{out}");
}

#[test]
fn opted_out_lookup_refuses_old_summaries_and_hides_secondary_clinvar() {
    let dir = og_io::scratch::new_dir("og-lookup-opt-out");
    std::fs::create_dir_all(dir.join("vcf")).unwrap();
    std::fs::create_dir_all(dir.join("vep")).unwrap();
    let gvcf = dir.join("vcf/S.g.vcf");
    let annotated = dir.join("vep/S_vep.vcf");
    let summary = dir.join("summary.json");
    let header = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n";
    std::fs::write(
        &gvcf,
        format!("{header}chr1\t101\t.\tA\tT\t.\tPASS\t.\tGT\t0/1\nchr1\t102\t.\tA\tC\t.\tPASS\t.\tGT\t0/1\n"),
    )
    .unwrap();
    std::fs::write(
        &annotated,
        format!(
            "##INFO=<ID=CSQ,Description=\"Format: Allele|SYMBOL|IMPACT|ClinVar_CLNSIG|CLIN_SIG\">\n\
             {header}chr1\t101\t.\tA\tT\t.\tPASS\tCSQ=T|CFTR|HIGH|Pathogenic|pathogenic,T|MYH7|LOW||;CLNDN=Cardiomyopathy\tGT\t0/1\n\
             chr1\t102\t.\tA\tC\t.\tPASS\tCSQ=C|BRCA1|HIGH|Pathogenic|pathogenic;CLNDN=Breast_cancer\tGT\t0/1\n"
        ),
    )
    .unwrap();
    std::fs::write(&summary, r#"{"sections":{}}"#).unwrap();
    let mut args = vec![
        "query",
        "--gvcf",
        gvcf.to_str().unwrap(),
        "--annotated",
        annotated.to_str().unwrap(),
        "chr1:101",
        "chr1:102",
    ];
    let (rc, out, err) = og(&args);
    assert_eq!(rc, 0, "{err}");
    assert!(out.contains("Cardiomyopathy"));
    assert!(out.contains("Breast cancer"));

    std::fs::write(dir.join(".owngenome-secondary-findings"), "false\n").unwrap();
    let (rc, out, err) = og(&args);
    assert_eq!(rc, 0, "{err}");
    assert!(out.contains("variant: chr1:101"));
    assert!(out.contains("Breast cancer"));
    let hidden_site = out.split("== chr1:102").next().unwrap();
    assert!(!hidden_site.contains("Pathogenic"));
    assert!(!hidden_site.contains("clinical significance"));
    assert!(!out.contains("Cardiomyopathy"));

    args.splice(1..1, ["--summary", summary.to_str().unwrap()]);
    let (rc, out, err) = og(&args);
    assert_eq!(rc, 1);
    assert!(out.is_empty());
    assert!(err.contains("Generate a filtered summary first."));
    let (rc, out, err) = og(&[
        "report",
        "--query",
        "chr1:101",
        "--kind",
        "site",
        "--chrom",
        "chr1",
        "--start",
        "101",
        "--end",
        "101",
        "--gvcf",
        gvcf.to_str().unwrap(),
        "--summary",
        summary.to_str().unwrap(),
    ]);
    assert_eq!(rc, 1);
    assert!(out.is_empty());
    assert!(err.contains("Generate a filtered summary first."));

    std::fs::write(&summary, r#"{"secondary_findings":false,"sections":{}}"#).unwrap();
    let (rc, out, err) = og(&args);
    assert_eq!(rc, 0, "{err}");
    assert!(!out.contains("Cardiomyopathy"));
    assert!(out.contains("Breast cancer"));
    std::fs::remove_dir_all(dir).unwrap();
}

/// The splice-site bases of a gene's first and last coding exon can lie past
/// the gene's edge (DUX4, FAM90A15 in the shipped tables): the exon stays,
/// its 2 bases are read, and the whole-span share does not change.
#[test]
fn an_exon_whose_splice_bases_pass_the_genes_edge_is_measured() {
    let dir = std::env::temp_dir().join(format!("og-lookup-edge-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let (exons, gvcf) = (dir.join("callability_exons.tsv"), dir.join("S.g.vcf"));
    std::fs::write(
        &exons,
        "exon\tgene\ttranscript\tchrom\tstart\tend\n\
         GENEE:exon1\tGENEE\tENST1\tchr7\t97\t120\n\
         GENEE:exon2\tGENEE\tENST1\tchr7\t179\t202\n\
         GENEE:exon3\tGENEE\tENST1\tchr7\t299\t320\n",
    )
    .unwrap();
    // One block that ends with exon 2's last splice base, and an ALT call on
    // the base before the gene.
    std::fs::write(
        &gvcf,
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n\
         chr7\t98\t.\tC\t<*>\t0\t.\tEND=98\tGT:GQ:MIN_DP\t0/0:50:30\n\
         chr7\t99\t.\tA\tG,<*>\t50\tPASS\t.\tGT:GQ:DP\t0/1:50:30\n\
         chr7\t100\t.\tC\t<*>\t0\t.\tEND=202\tGT:GQ:MIN_DP\t0/0:50:30\n",
    )
    .unwrap();
    let (g, x) = (gvcf.to_str().unwrap(), exons.to_str().unwrap());
    let (rc, out) = report(
        "gene",
        "GENEE",
        "chr7",
        100,
        200,
        &["--gvcf", g, "--exons", x],
    );
    std::fs::remove_dir_all(&dir).unwrap();
    assert_eq!(rc, 0);
    assert!(
        out.contains("coding exons (2 of the MANE Select transcript, with 2 splice-site bases each side): 46 of 46 bases"),
        "{out}"
    );
    assert!(out.contains("no coding exon is under 90% usable"), "{out}");
    assert!(
        out.contains("gVCF: 101 of 101 bases of the whole gene span"),
        "{out}"
    );
    assert!(!out.contains("chr7:99 "), "a call outside the gene: {out}");
}

/// Two variants at one position have an rsID each. A table names one, the
/// annotation the other: the reports are searched for both.
#[test]
fn a_position_is_looked_up_under_the_tables_and_the_annotations_rsid() {
    let dir = std::env::temp_dir().join(format!("og-lookup-two-ids-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let f = |n: &str, t: &str| {
        let p = dir.join(n);
        std::fs::write(&p, t).unwrap();
        p.to_string_lossy().into_owned()
    };
    let call = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n\
                chr4\t88131171\trs2231142\tG\tT\t50\tPASS\t.\tGT:GQ:DP\t0/1:50:30\n";
    let (g, a) = (f("S.vcf", call), f("S_vep.vcf", call));
    let table = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../../assets/bloodtype_markers.tsv");
    let table = table.to_string_lossy().into_owned();
    let ask = |known: &str| {
        let s = f(
            "summary.json",
            &format!(
                r#"{{"sections": {{"traits": {{"title": "Traits panel", "step": "42", "state": "ok",
                    "data": {{"rows": [{{"rsid": "{known}", "note": "found"}}]}}}}}}}}"#
            ),
        );
        let (rc, out, err) = og(&[
            "query",
            "--gvcf",
            &g,
            "--annotated",
            &a,
            "--summary",
            &s,
            "--table",
            &table,
            "--",
            "chr4:88131171",
        ]);
        assert_eq!(rc, 0, "{err}");
        out
    };
    // The table's first row at the position is rs1560695576.
    for known in ["rs1560695576", "rs2231142"] {
        let out = ask(known);
        assert!(out.contains("Traits panel (step 42):"), "{known}: {out}");
    }
    let out = ask("rs1");
    assert!(
        out.contains("none of the reports mentions rs1560695576, rs2231142"),
        "{out}"
    );
    std::fs::remove_dir_all(&dir).unwrap();
}

/// Red first: a gene's answer measures its coding exons, which the
/// whole-span share hides. GENEA's exon 2 (chr7:340-360) has no call, and
/// exon 3 is 96% read but its first splice-site pair has no call: both are
/// listed by name. Before, the answer gave only the span's 28.5%.
#[test]
fn a_gene_names_its_coding_exons_without_a_usable_call() {
    let dir = std::env::temp_dir().join(format!("og-lookup-exons-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let exons = dir.join("callability_exons.tsv");
    std::fs::write(
        &exons,
        "# synthetic: start 0-based, end 1-based\nexon\tgene\ttranscript\tchrom\tstart\tend\n\
         GENEA:exon1\tGENEA\tENST1\tchr7\t99\t150\n\
         GENEA:exon2\tGENEA\tENST1\tchr7\t339\t360\n\
         GENEA:exon3\tGENEA\tENST1\tchr7\t247\t299\n\
         GENEB:exon1\tGENEB\tENST2\tchr7\t99\t150\n",
    )
    .unwrap();
    let ex = exons.to_string_lossy().into_owned();
    let g = p("g.vcf");
    let gene = |name: &str, extra: &[&str]| {
        let mut f = vec!["--gvcf", g.as_str()];
        f.extend_from_slice(extra);
        report("gene", name, "chr7", 90, 700, &f).1
    };
    let out = gene("GENEA", &["--exons", &ex]);
    assert!(
        out.contains("(28.5%)")
            && out.contains(
                "  coding exons (3 of the MANE Select transcript, with 2 splice-site bases each side): 101 of 124 bases have a usable genotype call (81.5%)"
            ),
        "{out}"
    );
    assert!(
        out.contains("    - GENEA:exon2 chr7:340-360: 0 of 21 bases usable (0.0%)")
            && out.contains(
                "    - GENEA:exon3 chr7:248-299: 50 of 52 bases usable (96.2%), an edge base pair (splice site) has no usable call"
            )
            && !out.contains("GENEA:exon1 "),
        "{out}"
    );
    // A gene the table has no exons for, and no table: not measured.
    assert!(gene("GENEZ", &["--exons", &ex]).contains(
        "coding exons: not measured (callability_exons.tsv has no coding exons of GENEZ"
    ),);
    assert!(gene("GENEA", &[]).contains("coding exons: not measured (no coding-exon table given"));
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn a_left_aligned_indel_is_not_read_as_homozygous_reference() {
    // A raw deletion of one A in a homopolymer at 103 (AA>A); step 13
    // left-aligns the same deletion to 100 (GA>G). The rsID is found only
    // through the annotated VCF, at 100, where the gVCF has a reference block.
    let dir = std::env::temp_dir().join(format!("og-lookup-left-align-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let gvcf = dir.join("S.g.vcf");
    let annotated = dir.join("S_vep.vcf");
    let header = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n";
    std::fs::write(
        &gvcf,
        format!(
            "##fileformat=VCFv4.2\n{header}\
             chr7\t90\t.\tC\t<*>\t0\t.\tEND=102\tGT:GQ:MIN_DP\t0/0:50:30\n\
             chr7\t103\t.\tAA\tA,<*>\t40\tPASS\t.\tGT:GQ:DP:AD\t0/1:40:30:15,15,0\n"
        ),
    )
    .unwrap();
    std::fs::write(
        &annotated,
        format!(
            "##fileformat=VCFv4.2\n##INFO=<ID=CSQ,Description=\"Format: Allele|SYMBOL|IMPACT|Existing_variation\">\n\
             {header}chr7\t100\trs900001\tGA\tG\t40\tPASS\tCSQ=-|DEMO|HIGH|rs900001\tGT:GQ:DP\t0/1:40:30\n"
        ),
    )
    .unwrap();
    let (rc, out, err) = og(&[
        "query",
        "--gvcf",
        gvcf.to_str().unwrap(),
        "--annotated",
        annotated.to_str().unwrap(),
        "rs900001",
    ]);
    std::fs::remove_dir_all(&dir).unwrap();
    assert_eq!(rc, 0, "{err}");
    assert!(out.contains("variant: chr7:100 GA>G"), "{out}");
    assert!(!out.contains("genotype: G/G"), "{out}");
    assert!(!out.contains("genotype: C/C"), "{out}");
    assert!(out.contains("genotype: not resolved"), "{out}");
    assert!(out.contains("gVCF reading: "), "{out}");
}

/// Both pipeline-normalized P/LP-subset filenames (Nextflow VEP_CLINVAR_NORM
/// and step 13's shell fallback) trigger the P/LP-subset warning on records
/// absent from ClinVar_CLNSIG, while full-ClinVar normalized filenames stay
/// distinct and emit no subset warning.
#[test]
fn normalized_clinvar_filenames_preserve_plp_subset_provenance() {
    let dir = std::env::temp_dir().join(format!("og-lookup-plp-norm-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let header = "##fileformat=VCFv4.2\n\
                  ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
                  #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n";
    let gvcf = dir.join("g.vcf");
    std::fs::write(
        &gvcf,
        format!("{header}chr1\t101\t.\tA\tT\t.\tPASS\t.\tGT\t0/1\n"),
    )
    .unwrap();
    let body = "chr1\t101\t.\tA\tT\t.\tPASS\tCSQ=T|DEMOA|HIGH||pathogenic\tGT\t0/1\n";
    let csq =
        "##INFO=<ID=CSQ,Description=\"Format: Allele|SYMBOL|IMPACT|ClinVar_CLNSIG|CLIN_SIG\">\n";
    let note = "ClinVar (pipeline's ClinVar file): not listed as pathogenic or likely pathogenic";
    let cases = [
        ("nf-plp.vcf", "clinvar_pathogenic_vep.norm.vcf.gz", true),
        (
            "sh-plp.vcf",
            "S1.clinvar_pathogenic_chr.norm.tmp.vcf.gz",
            true,
        ),
        ("nf-full.vcf", "clinvar_vep.norm.vcf.gz", false),
        ("sh-full.vcf", "S1.clinvar_chr.norm.tmp.vcf.gz", false),
    ];
    for (file, source_name, expect_warning) in cases {
        let annotated = dir.join(file);
        let custom = format!(
            "##INFO=<ID=ClinVar_CLNSIG,Number=.,Type=String,\
             Description=\"CLNSIG. CLNSIG field from [PATH]/{source_name}\">\n"
        );
        std::fs::write(&annotated, format!("{custom}{csq}{header}{body}")).unwrap();
        let (rc, out, err) = og(&[
            "query",
            "--gvcf",
            gvcf.to_str().unwrap(),
            "--annotated",
            annotated.to_str().unwrap(),
            "chr1:101",
        ]);
        assert_eq!(rc, 0, "{file}: {err}");
        assert_eq!(
            out.contains(note),
            expect_warning,
            "{file} ({source_name}): {out}"
        );
    }
    std::fs::remove_dir_all(dir).unwrap();
}

/// Red first: a site asked as chr:pos is named by the tables an rsID is
/// looked up in, so the reports that index it by rsID are found. Before,
/// chr7:150 (rs2002, in the traits panel) said that no report mentions it.
#[test]
fn a_position_finds_the_reports_through_the_rsid_a_table_gives_it() {
    let (sites, traits) = (p("sites.tsv.gz"), p("traits.tsv"));
    let (rc, out) = resolve(&["--query", "chr7:150", "--sites", &sites]);
    assert_eq!(
        (rc, out.as_str()),
        (
            0,
            "site\tchr7\t150\t150\tA\tposition as given; rs2002 in the consumer site table (dbSNP positions)\n"
        )
    );
    // traits.tsv gives the GRCh38 base of chr7:180.
    let (rc, out) = resolve(&["--query", "7:180", "--table", &traits]);
    assert_eq!(
        (rc, out.as_str()),
        (
            0,
            "site\tchr7\t180\t180\tG\tposition as given; rs6006 in traits.tsv\n"
        )
    );
    let (rc, out) = resolve(&["--query", "chr7:405", "--sites", &sites, "--table", &traits]);
    assert_eq!(
        (rc, out.as_str()),
        (0, "site\tchr7\t405\t405\t.\tposition as given\n")
    );

    let (g, s) = (p("g.vcf"), p("summary.json"));
    let ask = |q: &str| {
        og(&[
            "query",
            "--gvcf",
            &g,
            "--summary",
            &s,
            "--sites",
            &sites,
            "--table",
            &traits,
            "--",
            q,
        ])
    };
    let (rc, out, err) = ask("chr7:150");
    assert_eq!(rc, 0, "{err}");
    assert!(
        out.contains("genotype: A/A (homozygous reference")
            && out.contains("Traits panel (step 42) (stale: from an earlier run):")
            && !out.contains("none of the reports mentions"),
        "{out}"
    );
    // A position no table names: no name to look for, which is not a no.
    let (rc, out, err) = ask("chr7:405");
    assert_eq!(rc, 0, "{err}");
    assert!(
        out.contains("no report section is indexed by this position alone")
            && !out.contains("none of the reports mentions"),
        "{out}"
    );
}

/// A user's gVCF keeps its INFO, so a `PGP_` key it brought must not steer the
/// lookup: with secondary findings off, only the annotated VCF, which step 13
/// writes from the filtered calls, may name the hidden gene of a variant.
#[test]
fn a_gvcfs_own_pgp_keys_do_not_reach_the_lookup() {
    let dir = std::env::temp_dir().join(format!("og-lookup-gvcf-keys-{}", std::process::id()));
    std::fs::create_dir_all(dir.join("vcf")).unwrap();
    std::fs::create_dir_all(dir.join("vep")).unwrap();
    std::fs::write(dir.join(".owngenome-secondary-findings"), "false\n").unwrap();
    let (gvcf, annotated) = (dir.join("vcf/S.g.vcf"), dir.join("vep/S_vep.vcf"));
    let header = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n";
    let own = "PGP_GENE=MYH7;PGP_CSQ=missense_variant;PGP_FUTURE=1";
    let lookup = |gvcf_info: &str, annotated_info: &str| {
        let row = |info: &str| format!("chr1\t201\t.\tA\tT\t.\tPASS\t{info}\tGT\t0/1\n");
        std::fs::write(&gvcf, format!("{header}{}", row(gvcf_info))).unwrap();
        std::fs::write(
            &annotated,
            format!(
                "##INFO=<ID=CSQ,Description=\"Format: Allele|Consequence|SYMBOL|IMPACT|ClinVar_CLNSIG|CLIN_SIG\">\n\
                 {header}{}",
                row(&format!(
                    "CSQ=T|missense_variant|XPC|MODERATE|Pathogenic|pathogenic{annotated_info}"
                ))
            ),
        )
        .unwrap();
        let (rc, out, err) = og(&[
            "query",
            "--gvcf",
            gvcf.to_str().unwrap(),
            "--annotated",
            annotated.to_str().unwrap(),
            "chr1:201",
        ]);
        assert_eq!(rc, 0, "{err}");
        out
    };
    let plain = lookup(".", "");
    assert!(!plain.contains("withheld"), "{plain}");
    assert_eq!(lookup(own, ""), plain);
    // Control: the same keys in the annotated VCF do steer it.
    assert!(lookup(".", &format!(";{own}")).contains("withheld"));
    let _ = std::fs::remove_dir_all(&dir);
}

/// With secondary findings off, a neighbouring ACMG SF gene that VEP lists
/// only as upstream or downstream does not withhold the ClinVar lines of
/// the gene the variant lies in, nor does an overlapping SF gene when
/// ClinVar's own gene (GENEINFO) is another. A variant in an SF gene, by
/// ClinVar's gene or by its consequence, prints one withheld line instead
/// of dropping the ClinVar lines without a word. An unassigned GENEINFO
/// (`.`) names no gene, so the consequence decides.
#[test]
fn opted_out_lookup_withholds_by_the_variants_gene_not_a_neighbour() {
    let dir = std::env::temp_dir().join(format!("og-lookup-sf-neighbour-{}", std::process::id()));
    std::fs::create_dir_all(dir.join("vcf")).unwrap();
    std::fs::create_dir_all(dir.join("vep")).unwrap();
    let gvcf = dir.join("vcf/S.g.vcf");
    let annotated = dir.join("vep/S_vep.vcf");
    let header = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n";
    let positions = [201, 202, 203, 204, 205, 206, 207];
    let gt: String = positions
        .iter()
        .map(|p| format!("chr1\t{p}\t.\tA\tT\t.\tPASS\t.\tGT\t0/1\n"))
        .collect();
    std::fs::write(&gvcf, format!("{header}{gt}")).unwrap();
    std::fs::write(
        &annotated,
        format!(
            "##INFO=<ID=CSQ,Description=\"Format: Allele|Consequence|SYMBOL|IMPACT|ClinVar_CLNSIG|CLIN_SIG\">\n\
             {header}\
             chr1\t201\t.\tA\tT\t.\tPASS\tCSQ=T|missense_variant|XPC|MODERATE|Pathogenic|pathogenic,T|downstream_gene_variant|TMEM43|MODIFIER||;CLNDN=Neighbour_test_condition_one\tGT\t0/1\n\
             chr1\t202\t.\tA\tT\t.\tPASS\tCSQ=T|intron_variant|FAS|MODIFIER|Pathogenic|,T|intron_variant|ACTA2|MODIFIER||;GENEINFO=FAS:355;CLNDN=Neighbour_test_condition_two\tGT\t0/1\n\
             chr1\t203\t.\tA\tT\t.\tPASS\tCSQ=T|missense_variant|MYH7|MODERATE|Pathogenic|pathogenic;CLNDN=Hidden_test_condition_three\tGT\t0/1\n\
             chr1\t204\t.\tA\tT\t.\tPASS\tCSQ=T|upstream_gene_variant|CFTR|MODIFIER|Pathogenic|;GENEINFO=MYH7:4625;CLNDN=Hidden_test_condition_four\tGT\t0/1\n\
             chr1\t205\t.\tA\tT\t.\tPASS\tCSQ=T|upstream_gene_variant|MYH7|MODIFIER|Pathogenic|;CLNDN=Hidden_test_condition_five\tGT\t0/1\n\
             chr1\t206\t.\tA\tT\t.\tPASS\tCSQ=T|missense_variant|MYH7|MODERATE|Pathogenic|pathogenic;GENEINFO=.;CLNDN=Hidden_test_condition_six\tGT\t0/1\n\
             chr1\t207\t.\tA\tT\t.\tPASS\tCSQ=T|upstream_gene_variant|TMEM43|MODIFIER|Pathogenic|,T|intron_variant|XPC|MODIFIER|Pathogenic|;PGP_GENE=TMEM43;PGP_CSQ=upstream_gene_variant;CLNDN=Neighbour_test_condition_seven\tGT\t0/1\n"
        ),
    )
    .unwrap();
    std::fs::write(dir.join(".owngenome-secondary-findings"), "false\n").unwrap();
    let mut args = vec![
        "query",
        "--gvcf",
        gvcf.to_str().unwrap(),
        "--annotated",
        annotated.to_str().unwrap(),
    ];
    let sites: Vec<String> = positions.iter().map(|p| format!("chr1:{p}")).collect();
    args.extend(sites.iter().map(String::as_str));
    let (rc, out, err) = og(&args);
    assert_eq!(rc, 0, "{err}");
    let block = |p: u32| {
        out.split(&format!("== chr1:{p}"))
            .nth(1)
            .unwrap()
            .split("\n== ")
            .next()
            .unwrap()
            .to_owned()
    };
    for (p, condition) in [
        (201, "Neighbour test condition one"),
        (202, "Neighbour test condition two"),
        // Step 23 ranked an upstream TMEM43 while CSQ places it in XPC's intron.
        (207, "Neighbour test condition seven"),
    ] {
        let b = block(p);
        assert!(
            b.contains("ClinVar (pipeline's ClinVar file): Pathogenic"),
            "{b}"
        );
        assert!(b.contains(condition), "{b}");
        assert!(!b.contains("withheld"), "{b}");
    }
    for (p, condition) in [
        (203, "Hidden test condition three"),
        (205, "Hidden test condition five"),
        (206, "Hidden test condition six"),
    ] {
        let b = block(p);
        assert!(
            b.contains("ClinVar classification withheld: secondary findings are off (gene MYH7)"),
            "{b}"
        );
        assert!(!b.contains("Pathogenic") && !b.contains(condition), "{b}");
        assert_eq!(b.matches("withheld").count(), 1, "{b}");
    }
    // 204: GENEINFO names MYH7 while CSQ only names CFTR. ClinVar lines are
    // withheld, and no notice names MYH7 (notice is independent of GENEINFO).
    let b204 = block(204);
    assert!(
        !b204.contains("Pathogenic") && !b204.contains("Hidden test condition four"),
        "{b204}"
    );
    assert!(!b204.contains("withheld"), "{b204}");
    std::fs::remove_dir_all(dir).unwrap();
}

/// With secondary findings off, the withheld notice must not depend on
/// ClinVar's GENEINFO metadata: a site in a non-secondary gene (XPC) with a
/// neighbouring secondary-only gene (TMEM43) must not print a notice naming
/// TMEM43 just because GENEINFO names TMEM43, while still withholding the
/// ClinVar classification and condition. Conversely, a variant in MYH7 prints
/// the same withheld notice whether GENEINFO is MYH7, `.`, or absent.
#[test]
fn opted_out_lookup_notice_is_independent_of_geneinfo() {
    let dir =
        std::env::temp_dir().join(format!("og-lookup-notice-geneinfo-{}", std::process::id()));
    std::fs::create_dir_all(dir.join("vcf")).unwrap();
    std::fs::create_dir_all(dir.join("vep")).unwrap();
    let gvcf = dir.join("vcf/S.g.vcf");
    let annotated = dir.join("vep/S_vep.vcf");
    let header = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n";
    let positions = [301, 302, 303, 304, 305];
    let gt: String = positions
        .iter()
        .map(|p| format!("chr1\t{p}\t.\tA\tT\t.\tPASS\t.\tGT\t0/1\n"))
        .collect();
    std::fs::write(&gvcf, format!("{header}{gt}")).unwrap();
    std::fs::write(
        &annotated,
        format!(
            "##INFO=<ID=CSQ,Description=\"Format: Allele|Consequence|SYMBOL|IMPACT|ClinVar_CLNSIG|CLIN_SIG\">\n\
             {header}\
             chr1\t301\t.\tA\tT\t.\tPASS\tCSQ=T|missense_variant|XPC|MODERATE|Pathogenic|pathogenic,T|downstream_gene_variant|TMEM43|MODIFIER||;GENEINFO=TMEM43:79188;CLNDN=Hidden_neighbour_condition\tGT\t0/1\n\
             chr1\t302\t.\tA\tT\t.\tPASS\tCSQ=T|missense_variant|XPC|MODERATE|Pathogenic|pathogenic,T|downstream_gene_variant|TMEM43|MODIFIER||;CLNDN=Visible_xpc_condition\tGT\t0/1\n\
             chr1\t303\t.\tA\tT\t.\tPASS\tCSQ=T|missense_variant|MYH7|MODERATE|Pathogenic|pathogenic;GENEINFO=MYH7:4625;CLNDN=Hidden_myh7_one\tGT\t0/1\n\
             chr1\t304\t.\tA\tT\t.\tPASS\tCSQ=T|missense_variant|MYH7|MODERATE|Pathogenic|pathogenic;GENEINFO=.;CLNDN=Hidden_myh7_two\tGT\t0/1\n\
             chr1\t305\t.\tA\tT\t.\tPASS\tCSQ=T|missense_variant|MYH7|MODERATE|Pathogenic|pathogenic;CLNDN=Hidden_myh7_three\tGT\t0/1\n"
        ),
    )
    .unwrap();
    std::fs::write(dir.join(".owngenome-secondary-findings"), "false\n").unwrap();
    let mut args = vec![
        "query",
        "--gvcf",
        gvcf.to_str().unwrap(),
        "--annotated",
        annotated.to_str().unwrap(),
    ];
    let sites: Vec<String> = positions.iter().map(|p| format!("chr1:{p}")).collect();
    args.extend(sites.iter().map(String::as_str));
    let (rc, out, err) = og(&args);
    assert_eq!(rc, 0, "{err}");
    let block = |p: u32| {
        out.split(&format!("== chr1:{p}"))
            .nth(1)
            .unwrap()
            .split("\n== ")
            .next()
            .unwrap()
            .to_owned()
    };

    // 301: GENEINFO names neighbouring SF gene TMEM43 while VEP places the
    // variant in XPC. ClinVar lines are withheld, and no notice names TMEM43.
    let b301 = block(301);
    assert!(
        !b301.contains("Pathogenic") && !b301.contains("Hidden neighbour condition"),
        "ClinVar lines must still be withheld:\n{b301}"
    );
    assert!(
        !b301.contains("withheld") && !b301.contains("TMEM43"),
        "GENEINFO alone must not print a withheld notice naming TMEM43:\n{b301}"
    );

    // 302: same VEP annotations without GENEINFO: XPC ClinVar lines are shown.
    let b302 = block(302);
    assert!(
        b302.contains("Pathogenic") && b302.contains("Visible xpc condition"),
        "{b302}"
    );
    assert!(!b302.contains("withheld"), "{b302}");

    // 303-305: variant in MYH7 prints the same withheld notice regardless of GENEINFO.
    for (p, cond) in [
        (303, "Hidden myh7 one"),
        (304, "Hidden myh7 two"),
        (305, "Hidden myh7 three"),
    ] {
        let b = block(p);
        assert!(
            b.contains("ClinVar classification withheld: secondary findings are off (gene MYH7)"),
            "{b}"
        );
        assert!(!b.contains("Pathogenic") && !b.contains(cond), "{b}");
        assert_eq!(b.matches("withheld").count(), 1, "{b}");
    }
    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn report_tells_stderr_when_a_streamed_file_cannot_show_its_build() {
    let dir = std::env::temp_dir().join(format!("og-lookup-report-build-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let gvcf = dir.join("S.g.vcf");
    let run = |header: &str| {
        std::fs::write(
            &gvcf,
            format!(
                "##fileformat=VCFv4.2\n{header}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n\
                 chr1\t1000\t.\tA\tG\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:50\n"
            ),
        )
        .unwrap();
        og(&[
            "report",
            "--query",
            "chr1:1000",
            "--kind",
            "site",
            "--chrom",
            "chr1",
            "--start",
            "1000",
            "--end",
            "1000",
            "--gvcf",
            gvcf.to_str().unwrap(),
        ])
    };
    // No build information: the answer, labelled GRCh38, and the note.
    let (rc, out, err) = run("##contig=<ID=chr1>\n");
    assert_eq!(rc, 0, "{err}");
    assert!(out.contains("(GRCh38"), "{out}");
    assert!(out.contains("A/G"), "{out}");
    assert!(err.contains("its build is not verified"), "{err}");
    // GRCh38's length: no build note.
    let (rc, _, err) = run("##contig=<ID=chr1,length=248956422>\n");
    assert_eq!(rc, 0, "{err}");
    assert!(!err.contains("not verified"), "{err}");
    // A contig declared on GRCh37: refused, no genotype printed.
    let (rc, out, err) = run("##contig=<ID=chr1,assembly=GRCh37>\n");
    assert_ne!(rc, 0);
    assert!(!out.contains("A/G"), "{out}");
    assert!(err.contains("another build"), "{err}");
    // The reference FASTA of a GRCh37 build and no contig length: refused,
    // with no genotype at a presumed GRCh38 position.
    for fasta in ["hs37d5.fa", "human_g1k_v37.fasta"] {
        let (rc, out, err) = run(&format!(
            "##reference=file:///ref/{fasta}\n##contig=<ID=chr1>\n"
        ));
        assert_ne!(rc, 0, "{fasta}");
        assert!(!out.contains("A/G"), "{fasta}: {out}");
        assert!(err.contains("another build"), "{fasta}: {err}");
    }
    // A breakpoint assembly whose URL names hg19, on GRCh38's lengths: read.
    let (rc, out, err) = run(
        "##assembly=https://example.org/hg19/contigs.fa\n##contig=<ID=chr1,length=248956422>\n",
    );
    assert_eq!(rc, 0, "{err}");
    assert!(out.contains("A/G"), "{out}");
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn a_site_query_does_not_prove_a_split_record_whose_twin_came_from_outside_its_span() {
    // bcftools norm -m -any -f split chr7:5 AA>A,CA 1/2 into CA>C 1/0, left
    // aligned to chr7:2, and A>C 0/1 at chr7:5. The sample also has its own
    // CA>C 0/1 at chr7:2. A site query at chr7:2 reads only its own span, so
    // it sees the local call alone: neither CA>C row may print a REF copy.
    let dir = std::env::temp_dir().join(format!("og-lookup-split-twin-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let (gvcf, annotated) = (dir.join("g.vcf"), dir.join("ann.vcf"));
    let header = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n";
    std::fs::write(
        &gvcf,
        format!(
            "{header}chr7\t2\t.\tCA\tC,<*>\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:50\n\
             chr7\t5\t.\tAA\tA,CA,<*>\t50\tPASS\t.\tGT:DP:GQ\t1/2:30:50\n"
        ),
    )
    .unwrap();
    std::fs::write(
        &annotated,
        format!(
            "{header}chr7\t2\t.\tCA\tC\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:50\n\
             chr7\t2\t.\tCA\tC\t50\tPASS\t.\tGT:DP:GQ\t1/0:30:50\n\
             chr7\t5\t.\tA\tC\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:50\n"
        ),
    )
    .unwrap();
    let (g, a) = (gvcf.to_str().unwrap(), annotated.to_str().unwrap());
    let (rc, out) = report(
        "site",
        "chr7:2",
        "chr7",
        2,
        2,
        &["--gvcf", g, "--annotated", a],
    );
    std::fs::remove_dir_all(&dir).unwrap();
    assert_eq!(rc, 0, "{out}");
    let rows: Vec<&str> = out.lines().filter(|l| l.contains("chr7:2 CA>C ")).collect();
    assert_eq!(rows.len(), 2, "{out}");
    for row in rows {
        assert!(
            row.contains(" C carried (the other copy is not known: 2 records of the annotated VCF hold this REF and ALT"),
            "{row}"
        );
        assert!(!row.contains("CA/C") && !row.contains("C/CA"), "{row}");
    }
}

#[test]
fn a_call_that_failed_its_filter_is_not_the_source_of_a_split_record() {
    // The sample's own CA>C 0/1 at chr7:2 failed its filter (LowQual), so
    // step 13 dropped it before the split. The one CA>C row of the
    // annotated VCF is the half of chr7:5 AA>A,CA 1/2 that bcftools norm
    // left-aligned to chr7:2 (1/0), whose 0 is the other ALT. The failed call
    // has the same sorted genotype, but it is not the row's source: the row
    // must not print a REF copy (C/CA).
    let dir = std::env::temp_dir().join(format!("og-lookup-split-failed-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let (gvcf, annotated) = (dir.join("g.vcf"), dir.join("ann.vcf"));
    let header = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n";
    std::fs::write(
        &gvcf,
        format!(
            "{header}chr7\t2\t.\tCA\tC,<*>\t5\tLowQual\t.\tGT:DP:GQ\t0/1:30:5\n\
             chr7\t5\t.\tAA\tA,CA,<*>\t50\tPASS\t.\tGT:DP:GQ\t1/2:30:50\n"
        ),
    )
    .unwrap();
    std::fs::write(
        &annotated,
        format!(
            "{header}chr7\t2\t.\tCA\tC\t50\tPASS\t.\tGT:DP:GQ\t1/0:30:50\n\
             chr7\t5\t.\tA\tC\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:50\n"
        ),
    )
    .unwrap();
    let (g, a) = (gvcf.to_str().unwrap(), annotated.to_str().unwrap());
    let (rc, out) = report(
        "site",
        "chr7:2",
        "chr7",
        2,
        2,
        &["--gvcf", g, "--annotated", a],
    );
    std::fs::remove_dir_all(&dir).unwrap();
    assert_eq!(rc, 0, "{out}");
    let rows: Vec<&str> = out.lines().filter(|l| l.contains("chr7:2 CA>C ")).collect();
    assert_eq!(rows.len(), 1, "{out}");
    assert!(
        rows[0].contains(" C carried (the other copy is not known: its call chr7:2 CA>C in the genotype file failed its filter (FILTER LowQual)"),
        "{}",
        rows[0]
    );
    assert!(
        !rows[0].contains("CA/C") && !rows[0].contains("C/CA"),
        "{}",
        rows[0]
    );
}

#[test]
fn an_annotation_older_than_the_callset_is_flagged_beside_its_genotypes() {
    let query = |extra: &[&str]| {
        let (genes, g, ann) = (
            p("gencode.v50.basic.genes.gtf"),
            p("g.vcf.gz"),
            p("ann.vcf.gz"),
        );
        let mut a = vec!["query", "--genes", &genes];
        a.extend(["--gvcf", &g, "--annotated", &ann]);
        a.extend_from_slice(extra);
        a.extend(["--", "chr7:250", "GENEZ"]);
        let (rc, out, _) = og(&a);
        assert_eq!(rc, 0, "{out}");
        out
    };
    let note = "note: the annotated VCF is older than vcf/S.vcf.gz";
    let current = query(&[]);
    assert!(!current.contains("older than"), "{current}");
    let stale = query(&["--annotated-older-than", "vcf/S.vcf.gz"]);
    let (site, gene) = stale.split_once("\n\n").unwrap();
    // Each genotype the site answer reads from the annotation, and the gene's
    // list of annotated calls, carry the note.
    assert!(
        site.contains("  variant: chr7:250 C>T") && site.contains(&format!("    {note}")),
        "{site}"
    );
    assert!(
        gene.contains(&format!(
            "  variants called in the gene (annotated VCF):\n  {note}"
        )),
        "{gene}"
    );
}

/// A gVCF and a summary with APOE rows, for one genotype at rs429358.
fn apoe_files(
    name: &str,
    gt: &str,
    gq: u32,
    status: &str,
    geno: &str,
) -> (PathBuf, String, String) {
    let dir = std::env::temp_dir().join(format!("og-lookup-apoe-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let g = dir.join("g.vcf");
    std::fs::write(
        &g,
        format!(
            "##fileformat=VCFv4.2\n##contig=<ID=chr19,length=58617616>\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n\
             chr19\t44908684\t.\tT\tC,<*>\t50\tPASS\t.\tGT:GQ:DP\t{gt}:{gq}:35\n\
             chr19\t44908822\t.\tC\t<*>\t.\tPASS\tEND=44908822\tGT:GQ:MIN_DP\t0/0:60:35\n"
        ),
    )
    .unwrap();
    let s = dir.join("summary.json");
    let long = "x".repeat(400);
    std::fs::write(
        &s,
        format!(
            r#"{{"sections": {{"traits": {{"title": "Traits panel", "state": "ok", "step": "42", "data": {{"apoe": [
            {{"rsid": "rs429358", "gene": "APOE", "genotype": "{geno}", "status": "{status}", "reading": "Read with the APOE line."}},
            {{"rsid": "rs7412", "gene": "APOE", "genotype": "C/C", "status": "called", "reading": "No e2 change."}},
            {{"rsid": "rs429358+rs7412", "gene": "APOE", "genotype": "PAIR", "status": "{status}",
              "reading": "The pair reading.", "note": "{long} not a lifetime risk."}}]}}}}}}}}"#
        ),
    )
    .unwrap();
    let text = |p: &Path| p.to_string_lossy().into_owned();
    let (g, s) = (text(&g), text(&s));
    (dir, g, s)
}

#[test]
fn an_apoe_answer_opens_with_the_warning_and_gives_the_apoe_line() {
    let (dir, g, s) = apoe_files("line", "1/1", 60, "called", "C/C");
    let files = ["--gvcf", g.as_str(), "--summary", s.as_str()];
    let warning = og_lookup::names::APOE_WARNING;
    for (kind, query, start, end) in [
        ("site", "rs429358", 44_908_684, 44_908_684),
        ("site", "rs7412", 44_908_822, 44_908_822),
        ("site", "chr19:44908684", 44_908_684, 44_908_684),
        ("gene", "APOE", 44_905_791, 44_909_393),
    ] {
        let (rc, out) = report(kind, query, "chr19", start, end, &files);
        assert_eq!(rc, 0, "{out}");
        assert_eq!(
            out.lines().nth(1),
            Some(format!("  {warning}").as_str()),
            "{query}: {out}"
        );
        assert_eq!(out.matches(warning).count(), 1, "{query}: {out}");
        if query.starts_with("chr") {
            continue; // No rsID and no gene: the reports part has no name to look for.
        }
        let pair = out
            .lines()
            .find(|l| l.contains("rs429358+rs7412"))
            .unwrap_or_else(|| panic!("{query}: no APOE line in {out}"));
        assert!(
            pair.contains("The pair reading.") && pair.ends_with("not a lifetime risk."),
            "{query}: {pair}"
        );
    }
    // A summary saved before the note named the limit: the line gets it once, as in the reports.
    let limit = og_lookup::names::ODDS_RATIO_LIMIT;
    let saved = std::fs::read_to_string(&s).unwrap();
    let old = saved.replace(" not a lifetime risk.", " Odds ratios of studies.");
    assert_ne!(old, saved);
    for (summary, times) in [(&old, 1), (&saved, 0)] {
        std::fs::write(&s, summary).unwrap();
        let (rc, out) = report("site", "rs7412", "chr19", 44_908_822, 44_908_822, &files);
        assert_eq!((rc, out.matches(limit).count()), (0, times), "{out}");
        assert_eq!(out.matches("not a lifetime risk").count(), 1, "{out}");
    }
    // Another gene on the same chromosome gets no APOE warning.
    let (rc, out) = report("gene", "GENEZ", "chr19", 44_000_000, 44_000_100, &files);
    assert_eq!(rc, 0);
    assert!(!out.contains(warning), "{out}");
    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn an_unusable_apoe_call_gives_its_reason_and_no_genotype() {
    let (dir, g, s) = apoe_files("low", "0/1", 8, "low_gq", "T/C");
    // The same call in an annotated VCF: its line must not show it either.
    let ann = dir.join("ann.vcf");
    std::fs::write(
        &ann,
        "##fileformat=VCFv4.2\n##contig=<ID=chr19,length=58617616>\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n\
         chr19\t44908684\trs429358\tT\tC\t50\tPASS\t.\tGT:GQ:DP\t0/1:8:35\n",
    )
    .unwrap();
    let ann = ann.to_string_lossy().into_owned();
    let plain = vec!["--gvcf", g.as_str(), "--summary", s.as_str()];
    let mut with_ann = plain.clone();
    with_ann.extend(["--annotated", ann.as_str()]);
    for files in [plain, with_ann] {
        for (kind, query, start, end) in [
            ("site", "rs429358", 44_908_684, 44_908_684),
            ("gene", "APOE", 44_905_791, 44_909_393),
        ] {
            let (rc, out) = report(kind, query, "chr19", start, end, &files);
            assert_eq!(rc, 0, "{out}");
            assert!(out.contains("genotype quality below 20"), "{query}: {out}");
            assert!(
                out.contains("genotype=not shown (low-quality call)"),
                "{query}: {out}"
            );
            for gt in ["0/1", "T/C", "C/T", "heterozygous"] {
                assert!(!out.contains(gt), "{query}: {gt} in {out}");
            }
        }
    }
    std::fs::remove_dir_all(dir).unwrap();
}

/// A summary filtered before the AnnotSV coordinate guard can still hold an
/// SV row the opt-out withholds today: the lookup answers as without it.
/// Control: an SV over an ordinary gene is shown.
#[test]
fn a_filtered_summary_keeps_no_withheld_sv_for_the_lookup() {
    let dir = std::env::temp_dir().join(format!("og-lookup-sv-opt-out-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let (gvcf, summary) = (dir.join("S.g.vcf"), dir.join("summary.json"));
    std::fs::write(
        &gvcf,
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n",
    )
    .unwrap();
    let look = |rows: &str| {
        std::fs::write(
            &summary,
            format!(
                r#"{{"secondary_findings": false, "sections": {{"annotsv": {{"title": "SVs",
                "step": "05", "state": "ok", "data": {{"count": 1, "rows": [{rows}],
                "downgraded": [], "annotsv_status": "classified", "input_svs": 2}}}}}}}}"#
            ),
        )
        .unwrap();
        ["SMAD3", "FIXG1"].map(|gene| {
            let files = ["--gvcf", gvcf.to_str().unwrap(), "--summary"];
            let args = [&files[..], &[summary.to_str().unwrap()]].concat();
            let (rc, out) = report("gene", gene, "chr15", 100, 200, &args);
            assert_eq!(rc, 0, "{out}");
            out
        })
    };
    let row = |gene: &str| format!(r#"{{"sv": "chr15:100-200", "genes": ["{gene}"]}}"#);
    let without = look("");
    assert_eq!(look(&row("SMAD3")), without);
    let shown = look(&row("FIXG1"));
    assert_eq!(shown[0], without[0]);
    // The header prints the coordinates of the gene, so only the lines of
    // the reports tell whether the SV is there.
    let said = |out: &str| {
        let (_, lines) = out.split_once("  in the reports:\n").unwrap();
        lines.to_owned()
    };
    assert!(said(&shown[1]).contains("chr15:100-200"), "{}", shown[1]);
    assert!(
        !said(&without[1]).contains("chr15:100-200"),
        "{}",
        without[1]
    );
    std::fs::remove_dir_all(&dir).unwrap();
}

/// `og lookup why` on a genotype file: what was read, what was held back and
/// what the run did not call, each from the files.
#[test]
fn why_says_what_was_held_back_what_was_not_read_and_what_was() {
    let dir = og_io::scratch::new_dir("og-lookup-why");
    let path = |name: &str| dir.join(name).to_string_lossy().into_owned();
    std::fs::write(
        path("S.g.vcf"),
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n\
         chr19\t11089540\t.\tA\t<NON_REF>\t.\tPASS\tEND=11089559\tGT:GQ:DP:MIN_DP\t0/0:60:35:30\n\
         chr19\t11089560\t.\tG\tA\t50\tPASS\t.\tGT:GQ:DP\t0/1:12:35\n\
         chr19\t11089561\t.\tG\tA\t50\tPASS\t.\tGT:GQ:DP\t0/1:60:35\n",
    )
    .unwrap();
    std::fs::write(
        path("genes.gtf"),
        "chr19\tX\tgene\t11089431\t11133820\t.\t+\t.\tgene_name \"LDLR\";\n",
    )
    .unwrap();
    let ask = |summary: &str, query: &str| {
        std::fs::write(path("summary.json"), summary).unwrap();
        let exons = Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../../../assets/callability_exons.tsv")
            .to_string_lossy()
            .into_owned();
        let (rc, out, err) = og(&[
            "why",
            "--gvcf",
            &path("S.g.vcf"),
            "--summary",
            &path("summary.json"),
            "--genes",
            &path("genes.gtf"),
            "--exons",
            &exons,
            query,
        ]);
        assert_eq!(rc, 0, "{err}");
        assert!(out.starts_with(&format!("== {query}\n")), "{out}");
        out
    };
    let whole = r#"{"sections":{}}"#;
    for (query, line) in [
        (
            "chr19:11089545",
            "Read: the sample has the reference base here, so there is no variant to report",
        ),
        (
            "chr19:11089560",
            "Held back: the call at this position is not used, genotype quality below 20",
        ),
        ("chr19:11089561", "Read: a variant is called here"),
        (
            "chr19:11089600",
            "Not read: no record of the genotype file covers this position.",
        ),
        (
            "LDLR",
            "Held back in a coding exon: chr19:11089560 G>A, genotype quality below 20",
        ),
    ] {
        let out = ask(whole, query);
        assert!(out.contains(&format!("\n  {line}")), "{query}: {out}");
        // No annotated VCF is given, so a position has no rsID to look up.
        let first = if query == "LDLR" {
            "No step of this run reports a finding for it.\n"
        } else {
            "Not matched to the reports: "
        };
        assert!(out.contains(&format!("\n  {first}")), "{query}: {out}");
        assert!(
            out.contains("Steps with no result of this run: ClinVar screen (step 06): did not run"),
            "{query}: {out}"
        );
    }
    // The run was given one gene of another chromosome.
    let slice = r#"{"scope":{"autosomes":["chr17"],"chrx":false,"partial":true,"intervals":"chr17:7668421-7687490"},"sections":{"clinvar":{"state":"ok","data":{"hits":[]}}}}"#;
    for query in ["LDLR", "chr19:11089600"] {
        let out = ask(slice, query);
        assert!(
            out.contains("This run called only these regions: chr17:7668421-7687490."),
            "{query}: {out}"
        );
    }
    std::fs::remove_dir_all(dir).unwrap();
}

/// Files for `og lookup why` and `report` at one site of LDLR and its exons.
struct Site(PathBuf);

impl Site {
    fn new(tag: &str) -> Site {
        let site = Site(og_io::scratch::new_dir(tag));
        site.put(
            "genes.gtf",
            "chr19\tX\tgene\t11089431\t11133820\t.\t+\t.\tgene_name \"LDLR\";\n",
        );
        site.put("summary.json", r#"{"sections":{}}"#);
        site.call("0/1");
        site
    }

    fn path(&self, name: &str) -> String {
        self.0.join(name).to_string_lossy().into_owned()
    }

    fn put(&self, name: &str, text: &str) {
        std::fs::write(self.0.join(name), text).unwrap();
    }

    /// The genotype file, with `gt` at chr19:11089560 (LDLR) and at an APOE
    /// site, and a block of the same genotype after the first.
    fn call(&self, gt: &str) {
        self.put(
            "S.g.vcf",
            &format!(
                "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n\
                 chr19\t11089560\t.\tG\tA\t50\tPASS\t.\tGT:GQ:DP\t{gt}:60:35\n\
                 chr19\t11089570\t.\tG\t<NON_REF>\t.\tPASS\tEND=11089580\tGT:GQ:MIN_DP\t{gt}:60:35\n\
                 chr19\t44908684\t.\tT\tC\t50\tPASS\t.\tGT:GQ:DP\t{gt}:60:35\n"
            ),
        );
    }

    fn ask(&self, verb: &str, query: &str, extra: &[&str]) -> String {
        let (g, s, genes) = (
            self.path("S.g.vcf"),
            self.path("summary.json"),
            self.path("genes.gtf"),
        );
        let mut args = vec![verb, "--gvcf", &g, "--summary", &s, "--genes", &genes];
        args.extend_from_slice(extra);
        args.push(query);
        let (rc, out, err) = og(&args);
        assert_eq!(rc, 0, "{query}: {err}");
        out
    }
}

impl Drop for Site {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

/// A half call, one allele at a two-copy site and a deletion allele leave a
/// copy open: the answer does not say that the sample has the reference base.
#[test]
fn why_does_not_read_a_partial_genotype_as_reference() {
    let site = Site::new("og-lookup-partial");
    let part = "\n  Read in part: the genotype file does not give the base of every copy here";
    let reference = "Read: the sample has the reference base here";
    for gt in ["0/.", "./0", "0|.", ".|0", "0"] {
        site.call(gt);
        for query in ["chr19:11089560", "chr19:11089575", "chr19:44908684"] {
            let out = site.ask("why", query, &[]);
            assert!(out.contains(part), "{gt} {query}: {out}");
            assert!(
                !out.contains(reference) && !out.contains("no variant to report"),
                "{gt} {query}: {out}"
            );
            assert!(!out.contains("has a usable call"), "{gt} {query}: {out}");
        }
        // The genotype line of a lookup does not call it whole either.
        let out = site.ask("query", "chr19:11089560", &[]);
        assert!(!out.contains("homozygous reference"), "{gt}: {out}");
    }
    // The variant of a half call is said, and that a copy is open.
    site.call("1/.");
    let out = site.ask("why", "chr19:11089560", &[]);
    assert!(
        out.contains("Read: a variant is called here") && out.contains(part),
        "{out}"
    );
    // Control: a whole genotype, and no genotype.
    site.call("0/0");
    for query in ["chr19:11089560", "chr19:11089575"] {
        let out = site.ask("why", query, &[]);
        assert!(out.contains(reference) && !out.contains(part), "{out}");
    }
    site.call("./.");
    let out = site.ask("why", "chr19:11089560", &[]);
    assert!(out.contains("Not called: "), "{out}");
}

/// A result of an earlier run is named as one in the first line and at its
/// source, and an annotation older than the callset has its warning.
#[test]
fn why_says_when_a_result_or_an_annotation_is_older() {
    let site = Site::new("og-lookup-older");
    let hits = |state: &str, extra: &str| {
        site.put(
            "summary.json",
            &format!(
                r#"{{"sections":{{"clinvar":{{"state":"{state}"{extra},"data":{{"hits":[
                   {{"gene":"LDLR","chrom":"chr19","pos":11089560,"ref":"G","alt":"A","significance":"Pathogenic"}},
                   {{"gene":"CFTR","chrom":"chr7","pos":100,"ref":"G","alt":"A","low_confidence":true}}]}}}}}}}}"#
            ),
        );
        let saved = std::fs::read_to_string(site.path("summary.json")).unwrap();
        let saved = pycompat::json::loads(&saved).unwrap();
        let why = og_lookup::why::Why::new(&saved);
        (
            why.gene("LDLR")[0].clone(),
            why.gene("CFTR")[1].clone(),
            why.is_reported("LDLR"),
        )
    };
    let step = "ClinVar screen (step 06)";
    let (first, held, reported) = hits("ok", "");
    assert_eq!(first, format!("The reports have a result for it: {step}."));
    assert!(held.ends_with(&format!("Source: {step}.")), "{held}");
    assert!(reported);
    let (first, held, reported) = hits("stale", "");
    assert_eq!(
        first,
        format!(
            "This run has no result for it. The reports still show one of an earlier run: {step}, \
             from an earlier run."
        )
    );
    assert!(
        held.ends_with(&format!("Source: {step}, from an earlier run.")),
        "{held}"
    );
    assert!(
        !reported,
        "the search must show the line of an older result"
    );
    assert!(site.ask("why", "LDLR", &[]).contains(&first));
    let (first, _, reported) = hits("ok", r#","older_files":[{"file":"S_x.tsv"}]"#);
    assert_eq!(
        first,
        format!("The reports have a result for it: {step}, in part from an earlier run.")
    );
    assert!(!reported);

    site.put(
        "S_vep.vcf",
        "##fileformat=VCFv4.2\n##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Consequence \
         annotations from Ensembl VEP. Format: Allele|Consequence|IMPACT|SYMBOL\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n\
         chr19\t11089560\t.\tG\tA\t50\tPASS\tCSQ=A|stop_gained|HIGH|LDLR\tGT:GQ:DP\t0/1:60:35\n",
    );
    let ann = site.path("S_vep.vcf");
    let note = "\n  note: the annotated VCF is older than vcf/S.vcf.gz";
    let ask = |extra: &[&str]| {
        let mut files = vec!["--annotated", &ann];
        files.extend_from_slice(extra);
        site.ask("why", "chr19:11089560", &files)
    };
    let current = ask(&[]);
    assert!(
        current.contains("Its class: ") && !current.contains(note),
        "{current}"
    );
    let older = ask(&["--annotated-older-than", "vcf/S.vcf.gz"]);
    let (at, class) = (older.find(note), older.find("Its class: "));
    assert!(at.is_some() && at < class, "{older}");
}

/// The exon table a caller names is checked as step 16b's is: a name that is
/// not GENE:exonN after its gene, or an exon given twice, refuses the table,
/// and no text of it is printed.
#[test]
fn a_malformed_exon_table_is_refused_and_not_echoed() {
    let site = Site::new("og-lookup-bad-exons");
    let table = |rows: &[(&str, &str)]| {
        let rows: String = rows
            .iter()
            .map(|(exon, start)| format!("{exon}\tLDLR\tENST1\tchr19\t{start}\t11089700\n"))
            .collect();
        site.put(
            "exons.tsv",
            &format!("exon\tgene\ttranscript\tchrom\tstart\tend\n{rows}"),
        );
    };
    let exons = site.path("exons.tsv");
    let ask = |verb: &str| site.ask(verb, "LDLR", &["--exons", &exons]);
    let start = "11089600";
    table(&[("LDLR:exon1", start), ("LDLR:exon2", start)]);
    for verb in ["query", "why"] {
        let out = ask(verb);
        assert!(
            out.contains("- LDLR:exon2 chr19:11089601-11089700"),
            "{out}"
        );
    }
    // The same exon again, with its gene in another case.
    for again in ["LDLR", "ldlr", "Ldlr"] {
        site.put(
            "exons.tsv",
            &format!(
                "exon\tgene\ttranscript\tchrom\tstart\tend\n\
                 LDLR:exon1\tLDLR\tENST1\tchr19\t{start}\t11089700\n\
                 {again}:exon1\t{again}\tENST1\tchr19\t11089800\t11089999\n"
            ),
        );
        for verb in ["query", "why"] {
            let out = ask(verb);
            assert!(
                out.contains("coding exons: not measured (")
                    && out.contains("line 3: the exon has a row already"),
                "{again}: {out}"
            );
            assert!(!out.contains("999"), "{again}: {out}");
        }
    }
    let long = format!("LDLR:exon{}", "9".repeat(70_000));
    for (name, rows) in [
        ("70,000 digits", &[(long.as_str(), start)][..]),
        ("six digits", &[("LDLR:exon999999", start)]),
        ("leading zero", &[("LDLR:exon099", start)]),
        ("free text", &[("/data/secret999.bam", start)]),
        ("text after", &[("LDLR:exon1 /data/secret999.bam", start)]),
        ("another gene", &[("GENE999:exon1", start)]),
        (
            "twice",
            &[("LDLR:exon999", start), ("LDLR:exon999", "11089650")],
        ),
        ("position", &[("LDLR:exon1", "/data/secret999.bam")]),
    ] {
        table(rows);
        for verb in ["query", "why"] {
            let out = ask(verb);
            assert!(
                out.contains("coding exons: not measured (") && out.contains("cannot be read: "),
                "{name}: {}",
                &out[..out.len().min(2000)]
            );
            assert!(!out.contains("999"), "{name}: echoed");
        }
    }
    site.put("exons.tsv", "/data/secret999.bam\n");
    assert!(!ask("query").contains("999"));
    // The shipped table passes.
    let shipped =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../../../assets/callability_exons.tsv");
    let out = site.ask("query", "LDLR", &["--exons", shipped.to_str().unwrap()]);
    assert!(
        out.contains("coding exons (18 of the MANE Select transcript"),
        "{out}"
    );
}

/// A row of a filtered summary can name a closed gene under any key the
/// lookup reads, with an rsID and no place. The answer to why does not tell
/// that the row is there.
#[test]
fn why_reads_a_closed_gene_under_every_key_that_names_one() {
    let why = |filtered: bool, row: &str| {
        let saved = pycompat::json::loads(&format!(
            r#"{{"secondary_findings":{},"sections":{{"clinvar":{{"state":"ok","data":{{"hits":[{row}]}}}}}}}}"#,
            !filtered
        ))
        .unwrap();
        let why = og_lookup::why::Why::new(&saved);
        ["rs900000001", "rs900000002", "LDLR", "CFTR"].map(|query| match query.starts_with("rs") {
            true => why.rsid(query, false),
            false => why.gene(query),
        })
    };
    for row in [
        r#"{"SYMBOL":"LDLR","rsid":"rs900000001"}"#,
        r#"{"Gene":"LDLR","rsid":"rs900000002"}"#,
        r#"{"gene":"LDLR","rsid":"rs900000001"}"#,
        r#"{"genes":{"LDLR":1},"rsid":"rs900000001"}"#,
        r#"{"symbol":"a receptor (LDLR)","rsid":"rs900000002"}"#,
    ] {
        assert_eq!(why(true, row), why(true, ""), "{row}");
        assert_ne!(why(false, row), why(false, ""), "control: {row}");
    }
}

/// A row of an open gene can hold an object or a list on a closed one. With
/// secondary findings off, neither the report lines nor the answer to why
/// gives any of it.
#[test]
fn a_closed_part_of_an_open_row_is_in_no_answer() {
    let site = Site::new("og-lookup-nested");
    let gene = |chrom, start, end, name| {
        format!("{chrom}\tX\tgene\t{start}\t{end}\t.\t+\t.\tgene_name \"{name}\";\n")
    };
    let genes = [
        gene("chr19", 11_089_431, 11_133_820, "LDLR"),
        gene("chr7", 117_480_025, 117_668_665, "CFTR"),
    ];
    site.put("genes.gtf", &genes.concat());
    let ask = |filtered: bool, inner: &str| {
        let row = format!(r#"{{"gene":"CFTR","significance":"Pathogenic"{inner}}}"#);
        let saved = format!(
            r#"{{"secondary_findings":{},"sections":{{"clinvar":{{"state":"ok","data":{{"hits":[{row}]}}}},
               "exomiser":{{"state":"ok","data":{{"rows":[{row}]}}}}}}}}"#,
            !filtered
        );
        site.put("summary.json", &saved);
        let saved = pycompat::json::loads(&saved).unwrap();
        let why = og_lookup::why::Why::new(&saved);
        [
            vec![site.ask("query", "CFTR", &[])],
            vec![site.ask("query", "LDLR", &[])],
            why.gene("CFTR"),
            why.rsid("rs900000001", false),
            why.rsid("rs900000001", true),
            why.rsids().map(str::to_owned).collect(),
        ]
    };
    let open = ask(true, "");
    assert!(open[0].concat().contains("gene=CFTR"), "{open:?}");
    for inner in [
        r#","annotation":{"SYMBOL":"LDLR","rsid":"rs900000001"}"#,
        r#","annotation":{"LDLR":"rs900000001"}"#,
        r#","annotation":{"variant":"chr19:11105600 C>T","rsid":"rs900000001"}"#,
        r#","annotations":[{"by_gene":{"LDLR":{"rsid":"rs900000001"}}}]"#,
        r#","beside":["LDLR"]"#,
        r#","annotation":{"variant":"chr19:11105600:C:T","rsid":"rs900000001"}"#,
        r#","annotation":{"variant":"19:11105600:C:T","rsid":"rs900000001"}"#,
        r#","annotation":{"variant":"chr19:11105600_C/T","rsid":"rs900000001"}"#,
        r#","annotation":{"variant":"chr19:11105600-11105605","rsid":"rs900000001"}"#,
        r#","variants":[{"variant":"chr19:11105600:C:T","rsid":"rs900000001"}]"#,
        r#","beside":["chr19:11105600:C:T"]"#,
    ] {
        assert_eq!(ask(true, inner), open, "{inner}");
        assert_ne!(ask(false, inner), ask(false, ""), "control: {inner}");
    }
}

/// Files of one open gene of chr7 for `og lookup why`: `calls` are lines of
/// the genotype file, `annotated` those of the annotated VCF.
fn open_site(tag: &str, calls: &str, annotated: &str) -> Site {
    let site = Site::new(tag);
    let columns = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n";
    site.put(
        "genes.gtf",
        "chr7\tX\tgene\t117480025\t117668665\t.\t+\t.\tgene_name \"CFTR\";\n",
    );
    site.put(
        "S.g.vcf",
        &format!("##fileformat=VCFv4.2\n{columns}{calls}"),
    );
    site.put(
        "S_vep.vcf",
        &format!(
            "##fileformat=VCFv4.2\n##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Format: \
             Allele|Consequence|IMPACT|SYMBOL|CLIN_SIG|Existing_variation\">\n{columns}{annotated}"
        ),
    );
    site
}

fn why_at(site: &Site, query: &str) -> String {
    let ann = site.path("S_vep.vcf");
    site.ask("why", query, &["--annotated", &ann])
}

const OPEN: &str = r#"{"sections":{}}"#;
const FILTERED: &str = r#"{"secondary_findings":false,"sections":{}}"#;

/// Step 13 writes an indel of a repeat further left than the caller does. The
/// genotype file then has a reference block where the annotated VCF calls the
/// variant, and "no variant to report" would be wrong.
#[test]
fn why_does_not_say_reference_where_the_annotated_vcf_calls_a_variant() {
    let block = "chr7\t117559580\t.\tC\t<*>\t0\t.\tEND=117559600\tGT:GQ:MIN_DP\t0/0:50:30\n";
    let deletion = "chr7\t117559590\trs900001\tGA\tG\t40\tPASS\t\
                    CSQ=-|frameshift_variant|HIGH|CFTR|pathogenic|rs900001\tGT:GQ:DP\t0/1:40:30\n";
    let site = open_site("og-lookup-moved", block, deletion);
    let reference = "so there is no variant to report";
    for query in ["chr7:117559590", "chr7:117559591", "rs900001"] {
        let out = why_at(&site, query);
        assert!(!out.contains(reference), "{query}: {out}");
        assert!(
            out.contains("\n  Not resolved: the annotated VCF calls a variant at this position"),
            "{query}: {out}"
        );
        assert!(
            out.contains("\n  The annotated VCF has chr7:117559590 GA>G here. Its relation to")
                && out.contains("\n  Class of chr7:117559590 GA>G: consequence: frameshift")
                && !out.contains("Its class"),
            "{query}: {out}"
        );
    }
    // Control: beside the variant the block is reference, with and without an
    // annotated VCF, and an annotated record that calls no ALT changes nothing.
    assert!(why_at(&site, "chr7:117559585").contains(reference));
    assert!(site.ask("why", "chr7:117559590", &[]).contains(reference));
    let site = open_site(
        "og-lookup-moved-ref",
        block,
        &deletion.replace("0/1:40", "0/0:40"),
    );
    assert!(why_at(&site, "chr7:117559590").contains(reference));
}

/// "Its class" is said only of the allele that the genotype file calls.
#[test]
fn why_gives_the_class_of_the_called_allele_alone() {
    let call = |alleles: &str, gt: &str| {
        format!("chr7\t117559590\t.\t{alleles}\t50\tPASS\t.\tGT:GQ:DP\t{gt}:60:35\n")
    };
    let record = |alleles: &str, gt: &str, class: &str| {
        format!(
            "chr7\t117559590\t.\t{alleles}\t50\tPASS\tCSQ=x|missense_variant|MODERATE|CFTR|{class}|\
             \tGT:GQ:DP\t{gt}:60:35\n"
        )
    };
    let ask = |tag: &str, calls: &str, annotated: &str| {
        why_at(&open_site(tag, calls, annotated), "chr7:117559590")
    };
    let unresolved = "Its relation to the call in the genotype file is not resolved.";

    // An older annotated VCF holds another allele at the same position.
    let out = ask(
        "og-lookup-other-allele",
        &call("A\tC", "0/1"),
        &record("A\tT", "0/1", "pathogenic"),
    );
    assert!(!out.contains("Its class"), "{out}");
    assert!(
        out.contains(&format!(
            "The annotated VCF has chr7:117559590 A>T here. {unresolved}"
        )) && out.contains("  Class of chr7:117559590 A>T: consequence: missense")
            && out.contains("  The annotated VCF has no record of the called chr7:117559590 A>C"),
        "{out}"
    );

    // Controls: the same allele, also when the caller wrote it with more bases.
    for (tag, called, annotated) in [
        ("og-lookup-same-allele", "A\tC", "A\tC"),
        ("og-lookup-padded", "GAA\tGA,<*>", "GA\tG"),
    ] {
        let out = ask(
            tag,
            &call(called, "0/1"),
            &record(annotated, "0/1", "benign"),
        );
        assert!(
            out.contains("\n  Its class: consequence: missense"),
            "{out}"
        );
        assert!(
            !out.contains(unresolved) && !out.contains("no record"),
            "{out}"
        );
    }

    // Two different ALTs, split into two records: each class has its allele.
    let two = call("GAA\tGA,G", "1/2");
    let first = record("GA\tG", "0/1", "benign");
    let out = ask(
        "og-lookup-two-alts",
        &two,
        &format!("{first}{}", record("GAA\tG", "1/0", "pathogenic")),
    );
    for (allele, class) in [("GA>G", "benign"), ("GAA>G", "pathogenic")] {
        let line = out
            .lines()
            .find(|line| line.starts_with(&format!("  Class of chr7:117559590 {allele}: ")))
            .unwrap_or_else(|| panic!("{allele}: {out}"));
        assert!(line.contains(&format!("(VEP cache): {class}")), "{line}");
    }
    assert!(
        !out.contains("Its class") && !out.contains(unresolved),
        "{out}"
    );
    // Only one of them is annotated: the other is said to have no class.
    let out = ask("og-lookup-one-of-two", &two, &first);
    assert!(
        out.contains("  The annotated VCF has no record of the called chr7:117559590 GAA>G"),
        "{out}"
    );

    // One record with both ALTs gives one class for the two: with one of them
    // called, the class can be the other's.
    let out = ask(
        "og-lookup-not-split",
        &call("A\tC,T", "0/1"),
        &record("A\tC,T", "0/1", "pathogenic"),
    );
    assert!(
        !out.contains("Its class") && out.contains(unresolved),
        "{out}"
    );
}

/// With secondary findings off, no answer on an open position depends on the
/// annotated VCF: the variant there can belong to a closed gene beside it.
#[test]
fn a_filtered_why_does_not_tell_that_an_annotated_variant_is_there() {
    let called = "chr7\t117559590\t.\tGA\tG\t50\tPASS\t.\tGT:GQ:DP\t0/1:60:35\n";
    let block = "chr7\t117559580\t.\tC\t<*>\t0\t.\tEND=117559600\tGT:GQ:MIN_DP\t0/0:50:30\n";
    let annotated = "chr7\t117559590\trs900001\tGA\tG\t40\tPASS\t\
                     CSQ=-|frameshift_variant|HIGH|LDLR|pathogenic|rs900001\tGT:GQ:DP\t0/1:40:30\n";
    let summary = |filtered: &str| {
        let row = r#"{"gene":"LDLR","rsid":"rs900001","significance":"Pathogenic"}"#;
        filtered.replace(
            r#""sections":{}"#,
            &format!(r#""sections":{{"clinvar":{{"state":"ok","data":{{"hits":[{row}]}}}}}}"#),
        )
    };
    for (tag, calls) in [("block", block), ("called", called)] {
        let with = open_site(&format!("og-lookup-veil-{tag}"), calls, annotated);
        let without = open_site(&format!("og-lookup-veil-none-{tag}"), calls, "");
        let ask = |site: &Site, summary: &str| {
            site.put("summary.json", summary);
            why_at(site, "chr7:117559590")
        };
        let answer = ask(&without, FILTERED);
        assert_eq!(ask(&with, FILTERED), answer, "{tag}");
        assert_eq!(
            ask(&with, &summary(FILTERED)),
            ask(&without, &summary(FILTERED)),
            "{tag}"
        );
        assert!(
            !answer.contains("no variant to report") && !answer.contains("rs900001"),
            "{answer}"
        );
        assert!(
            answer.contains("  Not matched to the reports: "),
            "{answer}"
        );
        // Control: with them on, the answers differ.
        assert_ne!(ask(&with, OPEN), ask(&without, OPEN), "{tag}");
        assert!(
            ask(&with, &summary(OPEN)).contains("The reports have a result for it"),
            "{tag}"
        );
    }
}

/// A report can know a position by the rsID of the sample's own variant there,
/// which no fixed table has.
#[test]
fn why_looks_a_position_up_under_the_annotations_rsid() {
    let line = |id: &str| {
        format!(
            "chr7\t117559590\t{id}\tA\tC\t50\tPASS\tCSQ=C|missense_variant|MODERATE|CFTR||\t\
             GT:GQ:DP\t0/1:60:35\n"
        )
    };
    let site = open_site("og-lookup-position-id", &line("."), &line("rs900001"));
    let none = "\n  No step of this run reports a finding for it.\n";
    assert!(why_at(&site, "chr7:117559590").contains(none));
    site.put(
        "summary.json",
        r#"{"sections":{"clinvar":{"state":"ok","data":{"hits":[{"gene":"CFTR","rsid":"rs900001"}]}}}}"#,
    );
    let out = why_at(&site, "chr7:117559590");
    assert!(
        out.contains("\n  The reports have a result for it: ClinVar screen (step 06).\n")
            && !out.contains(none),
        "{out}"
    );
    // With no rsID to look up, the answer claims nothing about the reports.
    let site = open_site("og-lookup-position-no-id", &line("."), &line("."));
    for out in [
        why_at(&site, "chr7:117559590"),
        site.ask("why", "chr7:117559590", &[]),
    ] {
        assert!(
            out.contains("\n  Not matched to the reports: ") && !out.contains(none),
            "{out}"
        );
    }
}

/// Step 13 writes an indel of a repeat further left than the caller does. At
/// the caller's position the annotated VCF then has no record, so its rsID,
/// which a report can name, is not seen: the answer must not say that no step
/// reports a finding.
#[test]
fn why_does_not_deny_a_finding_for_an_indel_annotated_elsewhere() {
    let call = |at: u32, alleles: &str, filter: &str| {
        format!("chr7\t{at}\t.\t{alleles}\t50\t{filter}\t.\tGT:GQ:DP\t0/1:60:35\n")
    };
    let annotated = |at: u32, alleles: &str| {
        format!(
            "chr7\t{at}\trs900001\t{alleles}\t50\tPASS\t\
             CSQ=-|frameshift_variant|HIGH|CFTR|pathogenic|rs900001\tGT:GQ:DP\t0/1:60:35\n"
        )
    };
    let reported = r#"{"sections":{"clinvar":{"state":"ok","data":{"hits":[{"gene":"CFTR","rsid":"rs900001"}]}}}}"#;
    let none = "No step of this run reports a finding";
    let moved = "\n  Not matched to the reports: the genotype file calls an insertion or a deletion \
                 here, ";
    let has = "\n  The reports have a result for it: ClinVar screen (step 06).\n";
    let ask = |tag: &str, calls: &str, ann: &str, summary: &str| {
        let site = open_site(tag, calls, ann);
        site.put("summary.json", summary);
        why_at(&site, "chr7:117559590")
    };

    for (tag, alleles, left) in [
        ("og-lookup-moved-del", "CAG\tC", "TCA\tT"),
        ("og-lookup-moved-ins", "C\tCAG", "T\tTCA"),
    ] {
        let out = ask(
            tag,
            &call(117_559_590, alleles, "PASS"),
            &annotated(117_559_583, left),
            reported,
        );
        assert!(!out.contains(none) && out.contains(moved), "{out}");
    }
    // Without the annotated VCF, or with secondary findings off, no rsID of the
    // indel is read either. The answer with them off does not depend on the file.
    let deletion = call(117_559_590, "CAG\tC", "PASS");
    let site = open_site("og-lookup-moved-alone", &deletion, "");
    site.put(
        "sites.tsv",
        "#rsid\tchrom\tpos38\tref38\nrs900002\t7\t117559590\tC\n",
    );
    let sites = site.path("sites.tsv");
    for summary in [OPEN, FILTERED] {
        site.put("summary.json", summary);
        let out = site.ask("why", "chr7:117559590", &["--sites", &sites]);
        assert!(!out.contains(none) && out.contains(moved), "{out}");
    }

    // Controls: an indel annotated where it is called, also when the caller
    // wrote it with more bases, is matched by its rsID.
    for (tag, alleles) in [
        ("og-lookup-unmoved", "CAG\tC"),
        ("og-lookup-unmoved-padded", "CAGT\tCT"),
    ] {
        let ann = annotated(117_559_590, "CAG\tC");
        let calls = call(117_559_590, alleles, "PASS");
        let out = ask(tag, &calls, &ann, reported);
        assert!(out.contains(has) && !out.contains(moved), "{out}");
        let out = ask(tag, &calls, &ann, OPEN);
        assert!(out.contains(none) && !out.contains(moved), "{out}");
    }
    // A single base has one position: no annotated record moved away from it.
    let site = open_site(
        "og-lookup-moved-snv",
        &call(117_559_590, "C\tT", "PASS"),
        "",
    );
    site.put("summary.json", OPEN);
    site.put(
        "sites.tsv",
        "#rsid\tchrom\tpos38\tref38\nrs900002\t7\t117559590\tC\n",
    );
    let out = site.ask("why", "chr7:117559590", &["--sites", &sites]);
    assert!(out.contains(none) && !out.contains(moved), "{out}");
}

/// Step 13 leaves some called variants out of the annotated VCF, for example
/// one that fails the caller's filter. With no rsID from a table either, the
/// answer must not say that no step reports a finding: no step that reads that
/// file has looked at the variant.
#[test]
fn why_says_that_a_called_variant_is_not_in_the_annotated_vcf() {
    let line = |id: &str, alleles: &str, filter: &str| {
        format!("chr7\t117559590\t{id}\t{alleles}\t50\t{filter}\t.\tGT:GQ:DP\t0/1:60:35\n")
    };
    let none = "\n  No step of this run reports a finding for it.\n";
    let absent = "\n  Not matched to the reports: the genotype file calls a variant here that the \
                  annotated VCF does not have, ";
    let ask = |tag: &str, calls: &str, ann: &str| {
        let site = open_site(tag, calls, ann);
        site.put("summary.json", OPEN);
        why_at(&site, "chr7:117559590")
    };
    for (tag, filter) in [("dropped", "LowQual"), ("not-annotated", "PASS")] {
        let out = ask(&format!("og-lookup-{tag}"), &line(".", "A\tC", filter), "");
        assert!(!out.contains(none) && out.contains(absent), "{out}");
        // The FILTER of the gVCF does not prove why step 13 left it out.
        assert!(!out.contains("step 13"), "{out}");
    }
    // Another variant of the same base is annotated: only that one is denied.
    let both = format!(
        "{}{}",
        line(".", "A\tC", "PASS"),
        line(".", "A\tG", "LowQual")
    );
    let annotated = line("rs900001", "A\tC", "PASS");
    let out = ask("og-lookup-one-dropped", &both, &annotated);
    assert!(!out.contains(none) && out.contains(absent), "{out}");

    // Controls: an annotated variant, a reference base, and a variant beside the
    // position in one record keep the sentence.
    let block = "chr7\t117559580\t.\tC\t<*>\t0\t.\tEND=117559600\tGT:GQ:MIN_DP\t0/0:50:30\n";
    for (tag, calls, ann) in [
        ("annotated", line(".", "A\tC", "PASS"), annotated.as_str()),
        ("reference", block.to_owned(), ""),
        ("beside", line(".", "AT\tAC", "PASS"), ""),
    ] {
        let out = ask(&format!("og-lookup-control-{tag}"), &calls, ann);
        assert!(out.contains(none) && !out.contains(absent), "{tag}: {out}");
    }
    // With secondary findings off, the answer does not tell what the annotated
    // VCF has.
    let site = open_site("og-lookup-dropped-off", &line(".", "A\tC", "LowQual"), "");
    site.put("summary.json", FILTERED);
    let out = why_at(&site, "chr7:117559590");
    assert!(
        !out.contains(none) && !out.contains("annotated VCF does"),
        "{out}"
    );
    // At an APOE site the line would tell the genotype.
    let apoe = "chr19\t44908684\t.\tT\tC\t50\tPASS\t.\tGT:GQ:DP\t0/1:60:35\n";
    let site = open_site("og-lookup-dropped-apoe", apoe, "");
    site.put("summary.json", OPEN);
    let out = why_at(&site, "chr19:44908684");
    assert!(!out.contains("calls a variant here"), "{out}");
}

/// The queries of one command line are placed together, and each has the
/// answer that it has alone.
#[test]
fn why_answers_a_batch_as_it_answers_each_query() {
    let line = "chr7\t117559590\trs900001\tA\tC\t50\tPASS\t.\tGT:GQ:DP\t0/1:60:35\n";
    let site = open_site("og-lookup-batch", line, line);
    let ann = site.path("S_vep.vcf");
    let queries = ["rs900001", "CFTR", "rs900002", "chr7:117559590"];
    for summary in [OPEN, FILTERED] {
        site.put("summary.json", summary);
        let (last, rest) = queries.split_last().unwrap();
        let mut extra = vec!["--annotated", &ann];
        extra.extend_from_slice(rest);
        let alone: String = queries.iter().map(|query| why_at(&site, query)).collect();
        assert_eq!(site.ask("why", last, &extra), alone);
    }
}

/// A row that names one rsID or gene and has no valid position stops only that
/// query, in each table that places one.
#[test]
fn a_bad_row_of_one_query_does_not_stop_the_others() {
    let site = open_site("og-lookup-bad-row", "", "");
    site.put(
        "sites.tsv",
        "#rsid\tchrom\tpos38\tref38\nrs1\t7\t117559590\tA\nrs2\t7\tbad\tA\n",
    );
    site.put(
        "traits.tsv",
        "chrom\tpos\trsid\tref\nchr7\t117559590\trs1\tA\nchr7\tbad\trs2\tA\n",
    );
    site.put(
        "two-genes.gtf",
        "chr7\tX\tgene\t117480025\t117668665\t.\t+\t.\tgene_name \"CFTR\";\n\
         chr7\tX\tgene\tbad\t117668665\t.\t+\t.\tgene_name \"MET\";\n",
    );
    site.put("summary.json", OPEN);
    let (g, s) = (site.path("S.g.vcf"), site.path("summary.json"));
    for (flag, file, good, bad) in [
        ("--sites", "sites.tsv", "rs1", "rs2"),
        ("--table", "traits.tsv", "rs1", "rs2"),
        ("--genes", "two-genes.gtf", "CFTR", "MET"),
    ] {
        let file = site.path(file);
        for verb in ["why", "query"] {
            let ask = |queries: &[&str]| {
                let mut args = vec![verb, "--gvcf", &g, "--summary", &s, flag, &file];
                args.extend_from_slice(queries);
                og(&args)
            };
            let (alone, stopped) = (ask(&[good]), ask(&[bad]));
            assert_eq!(alone.0, 0, "{verb} {flag}: {}", alone.2);
            assert_eq!(stopped.0, 2, "{verb} {flag}: {}", stopped.2);
            for (first, second) in [(&alone, &stopped), (&stopped, &alone)] {
                let queries = if first.0 == 0 {
                    [good, bad]
                } else {
                    [bad, good]
                };
                let (rc, out, err) = ask(&queries);
                assert_eq!(rc, 2, "{verb} {flag} {queries:?}: {err}");
                assert_eq!(out, format!("{}{}", first.1, second.1), "{verb} {flag}");
                assert_eq!(err, format!("{}{}", first.2, second.2), "{verb} {flag}");
            }
        }
    }
}
