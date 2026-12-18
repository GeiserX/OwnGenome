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
    assert!(err.is_empty() || rc != 0, "stderr: {err}");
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
        out.contains("174 of 611 bases have a usable genotype call (28.5%)"),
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
        out.contains("  gVCF: 9 of 10 bases have a usable genotype call (90.0%)"),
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
fn opted_out_lookup_refuses_old_summaries_and_hides_secondary_clinvar() {
    let dir = std::env::temp_dir().join(format!("og-lookup-opt-out-{}", std::process::id()));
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
