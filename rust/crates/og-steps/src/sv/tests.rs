use std::path::PathBuf;

use super::add_callers::{self, Opts};
use super::postfilter;
use super::*;

/// A scratch folder of its own for one test.
fn scratch(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("og-sv-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

fn put(dir: &std::path::Path, name: &str, text: &str) -> String {
    let p = dir.join(name);
    std::fs::write(&p, text).unwrap();
    p.to_string_lossy().into_owned()
}

fn opts(base: &str) -> Opts {
    Opts {
        base: base.to_owned(),
        base_name: "manta".to_owned(),
        delly: None,
        sex: Sex::Unknown,
        par_bed: None,
        cnvpytor: None,
        max_eval: 0.01,
        max_q0: 0.5,
        min_overlap: 0.5,
    }
}

const HEAD: &str = "##fileformat=VCFv4.2\n##contig=<ID=chr1>\n##contig=<ID=chrX>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\n";

fn ids(vcf: &str) -> Vec<String> {
    vcf.lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| l.split('\t').nth(2).unwrap().to_owned())
        .collect()
}

#[test]
fn the_depth_rule_by_sex_and_par() {
    let del =
        |cn, sex, par| depth_contradicts(SvKind::Del, "chrX", 5000, Rdcn::Copies(cn), sex, par);
    let dup =
        |cn, sex, par| depth_contradicts(SvKind::Dup, "chrX", 5000, Rdcn::Copies(cn), sex, par);
    // Red-first control: one copy is a male's normal on chrX outside the PARs.
    assert!(
        del(1, Sex::Male, false),
        "a male chrX DEL with RDCN 1 must be set aside"
    );
    assert!(!del(0, Sex::Male, false));
    assert!(!del(1, Sex::Female, false));
    assert!(!del(1, Sex::Unknown, false));
    assert!(del(2, Sex::Unknown, false));
    assert!(
        !del(1, Sex::Male, true),
        "inside the PAR, 2 copies are normal"
    );
    assert!(!dup(2, Sex::Male, false));
    assert!(dup(2, Sex::Female, false));
    assert!(!dup(2, Sex::Unknown, false));
    assert!(dup(1, Sex::Unknown, false));
    // Autosomes, short calls, no field, no evidence.
    assert!(depth_contradicts(
        SvKind::Del,
        "chr1",
        5000,
        Rdcn::Copies(2),
        Sex::Male,
        false
    ));
    assert!(!depth_contradicts(
        SvKind::Del,
        "chr1",
        5000,
        Rdcn::Copies(1),
        Sex::Male,
        false
    ));
    assert!(!depth_contradicts(
        SvKind::Del,
        "chr1",
        1000,
        Rdcn::Copies(2),
        Sex::Male,
        false
    ));
    assert!(!depth_contradicts(
        SvKind::Del,
        "chr1",
        5000,
        Rdcn::Absent,
        Sex::Male,
        false
    ));
    assert!(depth_contradicts(
        SvKind::Del,
        "chr1",
        5000,
        Rdcn::NoEvidence,
        Sex::Male,
        false
    ));
}

#[test]
fn rdcn_is_typed() {
    assert_eq!(Rdcn::from_format(&["GT"], &["0/1"]), Rdcn::Absent);
    assert_eq!(
        Rdcn::from_format(&["GT", "RDCN"], &["0/1"]),
        Rdcn::NoEvidence
    );
    assert_eq!(
        Rdcn::from_format(&["GT", "RDCN"], &["0/1", "-1"]),
        Rdcn::NoEvidence
    );
    assert_eq!(
        Rdcn::from_format(&["GT", "RDCN"], &["0/1", "1.5"]),
        Rdcn::NoEvidence
    );
    assert_eq!(
        Rdcn::from_format(&["GT", "RDCN"], &["0/1", "3"]),
        Rdcn::Copies(3)
    );
    assert_eq!(
        Rdcn::from_format(&["RDCN"], &["99999999999999999999999"]),
        Rdcn::Copies(u64::MAX)
    );
    assert_eq!(Rdcn::from_number(2.0), Rdcn::Copies(2));
    assert_eq!(Rdcn::from_number(1.5), Rdcn::NoEvidence);
    assert_eq!(Rdcn::from_number(-1.0), Rdcn::NoEvidence);
    assert_eq!(Rdcn::from_number(f64::INFINITY), Rdcn::NoEvidence);
}

#[test]
fn calls_the_sample_carries() {
    let rec = |filt: &'static str, gt: &'static str| {
        vec!["c", "1", ".", "N", "<DEL>", ".", filt, ".", "GT", gt]
    };
    assert!(call_holds(&rec("PASS", "0/1"), 1));
    assert!(call_holds(&rec(".", "0|1"), 1));
    assert!(!call_holds(&rec("MinGQ", "0/1"), 1));
    assert!(!call_holds(&rec("PASS", "0/0"), 1));
    assert!(!call_holds(&rec("PASS", "./."), 1));
    assert!(
        call_holds(&rec("PASS", "0/0")[..8], 0),
        "sites-only: no genotype"
    );
}

#[test]
fn reciprocal_overlap_is_measured_on_the_longer_call() {
    let mut ix = OverlapIndex::default();
    ix.add("chr1", SvKind::Del, 10_000, 20_000, "a");
    // Red-first control: 4 kb inside 10 kb is 40% of the longer call.
    assert!(!ix.covers("chr1", SvKind::Del, 10_000, 14_000, 0.5));
    assert!(ix.covers("chr1", SvKind::Del, 10_000, 16_000, 0.5));
    assert!(!ix.covers("chr1", SvKind::Dup, 10_000, 20_000, 0.5));
    assert!(!ix.covers("chr2", SvKind::Del, 10_000, 20_000, 0.5));
    // A long call far left still reaches a query through max_len.
    ix.add("chr1", SvKind::Del, 1_000, 100_000, "b");
    assert!(ix.covers("chr1", SvKind::Del, 40_000, 100_000, 0.5));
}

#[test]
fn chrom_keys_and_info_values() {
    assert_eq!(chrom_key("chr20"), "20");
    assert_eq!(chrom_key("CHRX"), "X");
    assert_eq!(chrom_key("20"), "20");
    assert_eq!(chrom_key("ch"), "ch");
    assert_eq!(chrom_key("éé"), "éé");
    assert_eq!(chrom_key("é"), "é");
    assert_eq!(chrom_key("☃1"), "☃1");
    assert_eq!(chrom_key("chr☃"), "☃");
    assert_eq!(chrom_key("cHrX"), "X");
    assert_eq!(chrom_key("chr"), "");
    assert_eq!(chrom_key(""), "");
    assert_eq!(
        info_value("A=1;SVCALLER=delly;SVCALLER=x", "SVCALLER"),
        "delly"
    );
    assert_eq!(info_value("SVCALLER", "SVCALLER"), "");
    assert_eq!(info_value("", "SVCALLER"), "");
}

#[test]
fn add_callers_adds_what_no_call_covers() {
    let d = scratch("add");
    let base = put(
        &d,
        "base.vcf",
        &format!(
            "{HEAD}chr1\t10000\tM1\tN\t<DEL>\t50\tPASS\tEND=20000;SVTYPE=DEL\tGT\t0/1\nchr1\t500\tM0\tN\t<INV>\t50\tPASS\t.\tGT\t0/1\n"
        ),
    );
    let delly = put(
        &d,
        "delly.vcf",
        &format!(
            "{HEAD}chr1\t10000\tD_inside\tN\t<DEL>\t60\tPASS\tIMPRECISE;SVTYPE=DEL;END=14000\tGT:RDCN\t0/1:1\n\
             chr1\t10100\tD_same\tN\t<DEL>\t60\tPASS\tSVTYPE=DEL;END=19900\tGT:RDCN\t0/1:1\n\
             chrX\t50000000\tD_x1\tN\t<DEL>\t60\tPASS\tSVTYPE=DEL;END=51000000\tGT:RDCN\t1/1:1\n\
             chr1\t1\tD_low\tN\t<DEL>\t60\tLowQual\tSVTYPE=DEL;END=9000\tGT:RDCN\t0/1:1\n"
        ),
    );
    let mut o = opts(&base);
    o.delly = Some(delly.clone());
    o.sex = Sex::Male;
    let (vcf, note) = add_callers::run_text(&o).unwrap();
    assert_eq!(ids(&vcf), ["M0", "M1", "D_inside"], "{vcf}");
    assert!(
        vcf.contains("\tEND=14000;SVTYPE=DEL;IMPRECISE;SVCALLER=delly\tGT:RDCN\t0/1:1\n"),
        "a Delly call keeps its RDCN beside GT: {vcf}"
    );
    assert!(vcf.contains("\tSVCALLER=manta\tGT\t0/1\n"), "{vcf}");
    assert!(vcf.contains("##INFO=<ID=SVCALLER,"));
    assert!(
        vcf.contains("\n##FORMAT=<ID=RDCN,Number=1,Type=Integer,"),
        "{vcf}"
    );
    assert_eq!(
        note,
        "Callers beside manta: delly: 2 PASS DEL/DUP calls, 1 added, and 1 PASS calls longer than 1000 bp set aside because read depth (RDCN) does not show the change"
    );
    o.sex = Sex::Female;
    let (vcf, _) = add_callers::run_text(&o).unwrap();
    assert!(ids(&vcf).contains(&"D_x1".to_owned()), "{vcf}");
    std::fs::remove_dir_all(d).unwrap();
}

#[test]
fn delly_admission_uses_sample_ft_and_both_par_breakpoints() {
    let d = scratch("delly-ft-par");
    let mut o = opts(&put(&d, "base.vcf", HEAD));
    o.sex = Sex::Male;
    o.par_bed = Some(put(&d, "par.bed", "chrX\t155701382\t156030895\n"));
    o.delly = Some(put(
        &d,
        "delly.vcf",
        &format!(
            "{HEAD}chr1\t10000\tFAILED_FT\tN\t<DEL>\t60\tPASS\tSVTYPE=DEL;END=14000\tGT:GQ:FT:RDCN\t0/1:9:LowQual:1\n\
             chr1\t20000\tPASS_FT\tN\t<DEL>\t60\tPASS\tSVTYPE=DEL;END=24000\tGT:GQ:FT:RDCN\t0|1:30:PASS:1\n\
             X\t155700200\tPAR_DEL\tN\t<DEL>\t60\tPASS\tSVTYPE=DEL;END=155702200\tGT:FT:RDCN\t0/1:PASS:1\n\
             chrX\t155700200\tNEUTRAL_DUP\tN\t<DUP>\t60\tPASS\tSVTYPE=DUP;END=155702200\tGT:FT:RDCN\t0/1:PASS:2\n\
             chrX\t155680200\tNON_PAR_DEL\tN\t<DEL>\t60\tPASS\tSVTYPE=DEL;END=155682200\tGT:FT:RDCN\t1:PASS:1\n\
             chrX\t155690000\tNON_PAR_DUP\tN\t<DUP>\t60\tPASS\tSVTYPE=DUP;END=155692000\tGT:FT:RDCN\t1:PASS:2\n"
        ),
    ));
    let (vcf, _) = add_callers::run_text(&o).unwrap();
    let ids = ids(&vcf);
    assert!(ids.iter().any(|id| id == "PASS_FT"));
    assert!(ids.iter().any(|id| id == "PAR_DEL"));
    assert!(ids.iter().any(|id| id == "NON_PAR_DUP"));
    assert!(
        !ids.iter()
            .any(|id| matches!(id.as_str(), "FAILED_FT" | "NEUTRAL_DUP" | "NON_PAR_DEL"))
    );
    assert!(vcf.contains("\tGT:RDCN\t0|1:1\n"), "{vcf}");
    std::fs::remove_dir_all(d).unwrap();
}

#[test]
fn a_delly_call_that_reaches_past_the_call_covering_it_is_added_too() {
    let d = scratch("add-reach");
    // M1: an intronic Manta deletion. Each Delly call overlaps it by half
    // the longer call or more.
    let base = put(
        &d,
        "base.vcf",
        &format!("{HEAD}chr1\t10000\tM1\tN\t<DEL>\t50\tPASS\tEND=20000;SVTYPE=DEL\tGT\t0/1\n"),
    );
    let mut o = opts(&base);
    o.delly = Some(put(
        &d,
        "delly.vcf",
        &format!(
            "{HEAD}chr1\t10000\tD_REACH\tN\t<DEL>\t60\tPASS\tPRECISE;SVTYPE=DEL;END=25000\tGT:RDCN\t0/1:1\n\
             chr1\t10050\tD_INSIDE\tN\t<DEL>\t60\tPASS\tPRECISE;SVTYPE=DEL;END=19950\tGT:RDCN\t0/1:1\n"
        ),
    ));
    o.cnvpytor = Some(put(
        &d,
        "calls_cnvs.vcf",
        &format!(
            "{HEAD}chr1\t10001\tC_REACH\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=27000;pytorP1=0.001;pytorQ0=0\tGT\t0/1\n"
        ),
    ));
    put(
        &d,
        "calls_cnvs.txt",
        "deletion\tchr1:10001-27000\t17000\t0.5\t0.001\t0\t0\t0\t0\t0\n",
    );
    let (vcf, _) = add_callers::run_text(&o).unwrap();
    assert_eq!(
        ids(&vcf),
        ["M1", "D_REACH"],
        "only the Delly call that runs 5 kb past M1 is added; one inside M1, one within its breakpoint interval and a bin-rounded CNVpytor call are not: {vcf}"
    );
    assert!(
        vcf.contains("\tEND=25000;SVTYPE=DEL;SVCALLER=delly;OVERLAPS=M1\tGT:RDCN\t0/1:1\n"),
        "{vcf}"
    );
    assert!(
        vcf.contains("\n##INFO=<ID=OVERLAPS,Number=.,Type=String,"),
        "{vcf}"
    );
    // Isolate D_WOBBLE against M1 alone so D_REACH cannot mask CI handling:
    // D_WOBBLE extends 400 bp past M1 (> 100 bp REACH_BP), so ignoring CIEND
    // would admit it, while honoring CIEND=-500,500 excludes it.
    let mut ow = opts(&base);
    ow.delly = Some(put(
        &d,
        "delly_wobble.vcf",
        &format!(
            "{HEAD}chr1\t10000\tD_WOBBLE\tN\t<DEL>\t60\tPASS\tIMPRECISE;SVTYPE=DEL;END=20400;CIPOS=-500,500;CIEND=-500,500\tGT:RDCN\t0/1:1\n"
        ),
    ));
    let (wobble_vcf, _) = add_callers::run_text(&ow).unwrap();
    assert_eq!(
        ids(&wobble_vcf),
        ["M1"],
        "D_WOBBLE lies within its CIEND margin past M1 and must be excluded: {wobble_vcf}"
    );
    std::fs::remove_dir_all(d).unwrap();
}

#[test]
fn overlaps_splits_semicolon_id_lists_and_encodes_info_reserved_chars() {
    let d = scratch("overlaps-ids");
    let base = put(
        &d,
        "base.vcf",
        &format!(
            "{HEAD}chr1\t10000\tM1;M2,a=b%1\tN\t<DEL>\t50\tPASS\tEND=20000;SVTYPE=DEL\tGT\t0/1\n"
        ),
    );
    let mut o = opts(&base);
    o.delly = Some(put(
        &d,
        "delly.vcf",
        &format!(
            "{HEAD}chr1\t10000\tD_REACH\tN\t<DEL>\t60\tPASS\tPRECISE;SVTYPE=DEL;END=25000\tGT:RDCN\t0/1:1\n"
        ),
    ));
    let (vcf, _) = add_callers::run_text(&o).unwrap();
    assert!(
        vcf.contains(
            "\tEND=25000;SVTYPE=DEL;SVCALLER=delly;OVERLAPS=M1,M2%2Ca%3Db%251\tGT:RDCN\t0/1:1\n"
        ),
        "{vcf}"
    );
    std::fs::remove_dir_all(d).unwrap();
}

#[test]
fn cnvpytor_admission_uses_native_gaps_masks_and_declared_sex() {
    let d = scratch("cnvpytor-eligibility");
    let mut o = opts(&put(&d, "base.vcf", HEAD));
    o.sex = Sex::Female;
    o.cnvpytor = Some(put(
        &d,
        "calls_cnvs.vcf",
        &format!(
            "{HEAD}chr1\t50000\tHIGH_PN\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=60000;pytorP1=0.001;pytorQ0=0;pytorPN=0\tGT\t0/1\n\
             chr1\t122000000\tMASK\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=122010000;pytorP1=0.001;pytorQ0=0\tGT\t0/1\n\
             chrY\t4000000\tFEMALE_Y\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=4010000;pytorP1=0.001;pytorQ0=0\tGT\t0/1\n\
             chr1\t70000\tGOOD\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=80000;pytorP1=0.001;pytorQ0=0\tGT\t0/1\n\
             chr1\t90000\tNO_NATIVE_MATCH\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=100000;pytorP1=0.001;pytorQ0=0\tGT\t0/1\n"
        ),
    ));
    put(
        &d,
        "calls_cnvs.txt",
        "deletion\t1:50000-60000\t10001\t0.5\t0.001\t0\t0\t0\t0\t0.75\n\
         deletion\tchr1:122000000-122010000\t10001\t0.5\t0.001\t0\t0\t0\t0\t0\n\
         deletion\tY:4000000-4010000\t10001\t0.5\t0.001\t0\t0\t0\t0\t0\n\
         deletion\tchr1:70000-80000\t10001\t0.5\t0.001\t0\t0\t0\t0\t0.1\n",
    );
    let (vcf, note) = add_callers::run_text(&o).unwrap();
    assert_eq!(ids(&vcf), ["GOOD"]);
    assert!(note.contains("1 without matching native gap evidence and 3"));
    std::fs::remove_dir_all(d).unwrap();
}

#[test]
fn add_callers_keeps_rdcn_as_an_integer_field() {
    let d = scratch("add-rdcn-cell");
    let base = put(&d, "base.vcf", HEAD);
    // Calls of 1,000 bp or less pass add-callers whatever their RDCN says.
    let delly = put(
        &d,
        "delly.vcf",
        &format!(
            "{HEAD}chr1\t1000\tFRAC\tN\t<DEL>\t60\tPASS\tSVTYPE=DEL;END=1500\tGT:RDCN\t0/1:1.5\n\
             chr1\t3000\tNEG\tN\t<DEL>\t60\tPASS\tSVTYPE=DEL;END=3500\tGT:RDCN\t0/1:-1\n\
             chr1\t5000\tCUT\tN\t<DEL>\t60\tPASS\tSVTYPE=DEL;END=5500\tGT:GQ:RDCN\t0/1:40\n"
        ),
    );
    let mut o = opts(&base);
    o.delly = Some(delly);
    let (vcf, _) = add_callers::run_text(&o).unwrap();
    let format_of = |id: &str| {
        vcf.lines()
            .find(|l| l.split('\t').nth(2) == Some(id))
            .map(|l| l.split('\t').skip(8).collect::<Vec<_>>().join("\t"))
    };
    assert_eq!(
        (format_of("FRAC"), format_of("NEG"), format_of("CUT")),
        (
            Some("GT:RDCN\t0/1:.".to_owned()),
            Some("GT:RDCN\t0/1:-1".to_owned()),
            Some("GT:RDCN\t0/1:.".to_owned())
        ),
        "RDCN goes along as a whole number, else `.` (the header says Integer): {vcf}"
    );
    std::fs::remove_dir_all(d).unwrap();
}

#[test]
fn add_callers_input_errors_are_messages() {
    let d = scratch("adderr");
    let base = put(
        &d,
        "base.vcf",
        &format!("{HEAD}chr1\tx\tM1\tN\t<DEL>\t50\tPASS\t.\tGT\t0/1\n"),
    );
    let e = add_callers::run_text(&opts(&base)).unwrap_err().to_string();
    assert!(
        e.ends_with("record 1: POS 'x' is not a whole number"),
        "{e}"
    );
    let short = put(&d, "short.vcf", &format!("{HEAD}chr1\t5\tM1\n"));
    let e = add_callers::run_text(&opts(&short))
        .unwrap_err()
        .to_string();
    assert!(
        e.ends_with("record 1 has fewer than the 8 columns of a VCF record"),
        "{e}"
    );
    let gone = d.join("gone.vcf").to_string_lossy().into_owned();
    let e = add_callers::run_text(&opts(&gone)).unwrap_err().to_string();
    assert!(e.contains("No such file or directory"), "{e}");
    std::fs::remove_dir_all(d).unwrap();
}

const C45_HEAD: &str = "AnnotSV_ID\tSV_chrom\tSV_start\tSV_end\tSV_length\tSV_type\tID\tINFO\tFORMAT\tS1\tAnnotation_mode\tGene_name\tB_loss_AFmax\tACMG_class\tAnnotSV_ranking_score\n";

fn c45_row(id: &str, start: i64, end: i64, t: &str, caller: &str, fmt: &str, s: &str) -> String {
    format!(
        "a\t20\t{start}\t{end}\t{}\t{t}\t{id}\tSVTYPE={t};SVCALLER={caller}\t{fmt}\t{s}\tfull\tG\t\t4\t0.9\n",
        start - end
    )
}

fn postfilter_rows(
    d: &std::path::Path,
    body: &str,
    consensus: Option<String>,
) -> Vec<std::collections::HashMap<String, String>> {
    postfilter_table(d, &format!("{C45_HEAD}{body}"), consensus).1
}

/// `og sv postfilter` on a whole class 4 and 5 table: the written header
/// and rows.
fn postfilter_table(
    d: &std::path::Path,
    table: &str,
    consensus: Option<String>,
) -> (Vec<String>, Vec<std::collections::HashMap<String, String>>) {
    let c45 = put(d, "c45.tsv", table);
    let out = d.join("checked.tsv").to_string_lossy().into_owned();
    let o = postfilter::Opts {
        class45: c45,
        status: None,
        genes: None,
        rules: None,
        consensus,
        sex: Sex::Unknown,
        par_bed: None,
        out: out.clone(),
    };
    postfilter::run(&o).unwrap();
    let head = postfilter::header_of(&out);
    let rows = std::fs::read_to_string(&out)
        .unwrap()
        .lines()
        .skip(1)
        .map(|l| {
            head.iter()
                .cloned()
                .zip(l.split('\t').map(str::to_owned))
                .collect()
        })
        .collect();
    (head, rows)
}

/// AnnotSV's benign-set columns for a deletion and a duplication, as it
/// writes them: the sources, the records that hold the whole call
/// (`chrom:start-end`, `;` between them) and the highest frequency.
const BENIGN_HEAD: &str = "AnnotSV_ID\tSV_chrom\tSV_start\tSV_end\tSV_length\tSV_type\tID\tINFO\tAnnotation_mode\tGene_name\tB_gain_source\tB_gain_coord\tB_gain_AFmax\tB_loss_source\tB_loss_coord\tB_loss_AFmax\tACMG_class\tAnnotSV_ranking_score\n";

/// A row of [`BENIGN_HEAD`] with `cells` as its six benign-set cells.
fn benign_row(id: &str, start: i64, end: i64, t: &str, cells: [&str; 6]) -> String {
    format!(
        "a\t20\t{start}\t{end}\t{}\t{t}\t{id}\tSVTYPE={t};SVCALLER=manta\tfull\tG\t{}\t4\t0.9\n",
        start - end,
        cells.join("\t")
    )
}

#[test]
fn a_blank_benign_frequency_is_no_frequency_data_not_rare() {
    let d = scratch("no-frequency");
    let loss =
        |src: &'static str, coord: &'static str, af: &'static str| ["", "", "", src, coord, af];
    let (head, rows) = postfilter_table(
        &d,
        &[
            BENIGN_HEAD,
            // No benign record holds the call: AnnotSV leaves all three blank.
            &benign_row("BLANK", 1000, 5000, "DEL", loss("", "", "")),
            // A benign record without a frequency (a ClinVar benign SV).
            &benign_row("NOAF", 1000, 5000, "DEL", loss("CLN:1", "20:900-5100", "")),
            &benign_row(
                "AF",
                1000,
                5000,
                "DEL",
                loss("gnomAD-SV_v4", "20:900-5100", "0.05"),
            ),
            // A breakend has no benign set.
            &benign_row("BND", 1000, 5000, "BND", loss("", "", "")),
        ]
        .concat(),
        None,
    );
    let at = |id: &str| rows.iter().find(|r| r["ID"] == id).unwrap();
    let freq = |id: &str| {
        let r = at(id);
        (
            r["Population_AF"].as_str(),
            r["Population_source"].as_str(),
            r["Common"].as_str(),
        )
    };
    assert_eq!(freq("BLANK"), ("", "no frequency data", "no"));
    assert_eq!(freq("NOAF"), ("", "no frequency data", "no"));
    assert_eq!(freq("BND"), ("", "no frequency data", "no"));
    // Common keeps its meaning: a benign-set AF of 1% or more.
    assert_eq!(freq("AF"), ("0.05", "gnomAD-SV_v4", "yes"));
    let at_common = head.iter().position(|c| c == "Common").unwrap();
    assert_eq!(head[at_common + 1], "Benign_match", "{head:?}");
    assert_eq!(at("BLANK")["Benign_match"], "none");
    assert_eq!(at("BND")["Benign_match"], ".");
    assert_eq!(at("AF")["Clinical_common"], "unknown");
    std::fs::remove_dir_all(d).unwrap();
}

#[test]
fn a_contained_benign_match_is_told_from_a_same_size_one() {
    let d = scratch("benign-match");
    let loss = |coord: &'static str| ["", "", "", "gnomAD-SV_v4", coord, "0.05"];
    let (_, rows) = postfilter_table(
        &d,
        &[
            BENIGN_HEAD,
            // 4,000 bp inside a 4,200 bp common deletion: the same event.
            &benign_row("SAME", 1000, 5000, "DEL", loss("20:900-5100")),
            // 500 bp inside the same 4,200 bp record: a small call in a big one.
            &benign_row("NESTED", 2000, 2500, "DEL", loss("20:900-5100")),
            // Full row from AnnotSV 3.5.10, projected onto BENIGN_HEAD.
            // The BED call is [1000999,1009000), exactly half the benign record.
            "20_1001000_1009000_DEL_1\t20\t1001000\t1009000\t-8000\tDEL\tHALF\tSVTYPE=DEL;END=1009000;SVLEN=-8000;SVCALLER=manta\tfull\tFIXG1\t\t\t\tfixture_half\t20:1001000-1017001\t0.0500\t4\t0.9\n",
            // One of several records is about the call's size.
            &benign_row("ONEOF", 2000, 2500, "DEL", loss("1:0-900000;20:1950-2600")),
            // A duplication reads the gain columns, which here are blank.
            &benign_row("DUP", 2000, 2500, "DUP", loss("20:900-5100")),
            &benign_row("BADPOS", 2000, 2500, "DEL", loss("20:x-y")),
        ]
        .concat(),
        None,
    );
    let at = |id: &str| {
        let r = rows.iter().find(|r| r["ID"] == id).unwrap();
        (r["Benign_match"].as_str(), r["Common"].as_str())
    };
    assert_eq!(at("SAME"), ("same", "yes"));
    assert_eq!(
        at("NESTED"),
        ("contained", "yes"),
        "Common keeps its meaning"
    );
    assert_eq!(at("HALF"), ("same", "yes"));
    assert_eq!(at("ONEOF"), ("same", "yes"));
    assert_eq!(at("DUP"), ("none", "no"));
    assert_eq!(at("BADPOS"), ("not checked", "yes"));
    std::fs::remove_dir_all(d).unwrap();
}

#[test]
fn disjoint_and_malformed_benign_coordinates_are_not_containment() {
    let d = scratch("benign-invalid-coordinates");
    let loss = |coord: &'static str| ["", "", "", "fixture", coord, "0.05"];
    let (_, rows) = postfilter_table(
        &d,
        &[
            BENIGN_HEAD,
            &benign_row("DISJOINT", 2000, 2500, "DEL", loss("20:6000-8000")),
            &benign_row("MALFORMED", 2000, 2500, "DEL", loss("20:900-5100;bad")),
            &benign_row("REVERSED", 2000, 2500, "DEL", loss("20:3000-1000")),
        ]
        .concat(),
        None,
    );
    let statuses: Vec<_> = rows.iter().map(|r| r["Benign_match"].as_str()).collect();
    assert_eq!(statuses, ["not checked"; 3]);
    std::fs::remove_dir_all(d).unwrap();
}

#[test]
fn clinical_common_uses_frequency_and_overlap_from_one_bed_record() {
    let d = scratch("clinical-common-bed");
    put(
        &d,
        "benign_Loss_SV_GRCh38.sorted.bed",
        concat!(
            "20\t0\t30000\tlarge\t20:0-30000\t0.05\n",
            "20\t999\t9000\tclinvar\t20:999-9000\t.\n",
            "20\t30000\t70000\tlarge\t20:30000-70000\t0.05\n",
            "chr20\t41001\t49002\tshifted\t20:41001-49002\t0.03\n",
            "20\t80999\t97001\tboundary\t20:80999-97001\t0.01\n",
            "20\t120999\t129000\tlow\t20:120999-129000\t0.009\n",
            "20\t144999\t153000\tintronic\t20:145000-153000\t0.02\n",
            // The deletion is anchored at POS 171000, so its BED interval starts at 171000.
            "20\t171000\t179000\texact\t20:171001-179000\t0.02\n",
        ),
    );
    let class45 = put(
        &d,
        "c45.tsv",
        &[
            BENIGN_HEAD,
            &benign_row(
                "MIXED",
                1000,
                9000,
                "DEL",
                [
                    "",
                    "",
                    "",
                    "clinvar;large",
                    "20:1-30000;20:1000-9000",
                    "0.05",
                ],
            ),
            &benign_row(
                "SHIFTED",
                41000,
                49000,
                "DEL",
                ["", "", "", "large", "20:30001-70000", "0.05"],
            ),
            &benign_row(
                "BOUNDARY",
                81000,
                89000,
                "DEL",
                ["", "", "", "boundary", "20:81000-97001", "0.01"],
            ),
            &benign_row("LOW", 121000, 129000, "DEL", ["", "", "", "", "", ""]),
            // The call reaches a coding exon at 142000. The nearby common deletion
            // lies wholly in the intron but shares at least half of both intervals.
            &benign_row("EXONIC", 141000, 149000, "DEL", ["", "", "", "", "", ""]),
            &benign_row("EXACT", 171000, 179000, "DEL", ["", "", "", "", "", ""]),
            &benign_row(
                "MISSING_BED",
                1000,
                9000,
                "DUP",
                ["fixture", "20:1000-9000", "0.05", "", "", ""],
            ),
        ]
        .concat(),
    );
    let out = d.join("checked.tsv").to_string_lossy().into_owned();
    let args = [
        "--class45",
        &class45,
        "--benign-dir",
        d.to_str().unwrap(),
        "--out",
        &out,
    ]
    .map(str::to_owned);
    assert_eq!(postfilter::cli(&args), 0);
    let head = postfilter::header_of(&out);
    let at = |name| head.iter().position(|h| h == name).unwrap();
    let values: Vec<_> = std::fs::read_to_string(&out)
        .unwrap()
        .lines()
        .skip(1)
        .map(|line| {
            let cells = line.split('\t').collect::<Vec<_>>();
            [
                "ID",
                "Population_AF",
                "Common",
                "Benign_match",
                "Clinical_common",
                "Clinical_common_exact",
            ]
            .map(|name| cells[at(name)].to_owned())
        })
        .collect();
    assert_eq!(
        values,
        [
            ["MIXED", "0.05", "yes", "same", "unknown", "no"],
            ["SHIFTED", "0.05", "yes", "contained", "yes", "no"],
            ["BOUNDARY", "0.01", "yes", "same", "yes", "no"],
            ["LOW", "", "no", "none", "no", "no"],
            ["EXONIC", "", "no", "none", "yes", "no"],
            ["EXACT", "", "no", "none", "yes", "yes"],
            ["MISSING_BED", "0.05", "yes", "same", "unknown", "unknown"],
        ]
    );
    std::fs::remove_dir_all(d).unwrap();
}

#[test]
fn without_benign_coordinates_the_match_column_is_left_out() {
    let d = scratch("no-coords");
    // The table of the other tests has B_loss_AFmax but no B_*_coord.
    let (head, rows) = postfilter_table(
        &d,
        &format!(
            "{C45_HEAD}{}",
            c45_row("OLD", 1000, 5000, "DEL", "manta", "GT", "0/1")
        ),
        None,
    );
    assert!(
        !head
            .iter()
            .any(|c| c == "Benign_match" || c == "Clinical_common"),
        "{head:?}"
    );
    assert_eq!(rows[0]["Population_source"], "no frequency data");
    // A coordinates column for deletions only: a duplication is not checked.
    let (_, rows) = postfilter_table(
        &d,
        concat!(
            "SV_chrom\tSV_start\tSV_end\tSV_type\tID\tACMG_class\tB_loss_coord\tB_loss_AFmax\n",
            "20\t1000\t5000\tDUP\tD1\t4\t\t\n",
        ),
        None,
    );
    assert_eq!(rows[0]["Benign_match"], "not checked");
    std::fs::remove_dir_all(d).unwrap();
}

#[test]
fn duphold_thresholds_set_the_call_aside() {
    let d = scratch("duphold");
    let rows = postfilter_rows(
        &d,
        &[
            c45_row("D075", 1000, 50000, "DEL", "manta", "GT:DHFFC", "0/1:0.75"),
            c45_row("D065", 1000, 50000, "DEL", "manta", "GT:DHFFC", "0/1:0.65"),
            c45_row("U125", 1000, 50000, "DUP", "manta", "GT:DHBFC", "0/1:1.25"),
            c45_row("R15", 1000, 50000, "DEL", "delly", "GT:RDCN", "0/1:1.5"),
        ]
        .concat(),
        None,
    );
    let get = |i: usize, c: &str| rows[i][c].clone();
    // Red-first control: DHFFC 0.75 is not below 0.7. The call is set
    // aside and keeps its class 4.
    assert_eq!(
        (
            get(0, "Depth_support"),
            get(0, "ACMG_class"),
            get(0, "Review_status")
        ),
        (
            "no".into(),
            "4".into(),
            "set aside: no_depth_support".into()
        )
    );
    assert_eq!(get(0, "Rule"), "no_depth_support");
    assert_eq!(
        (
            get(1, "Depth_support"),
            get(1, "ACMG_class"),
            get(1, "Review_status")
        ),
        ("yes".into(), "4".into(), String::new())
    );
    assert_eq!(get(2, "Depth_support"), "no");
    // A fractional RDCN is no evidence, not "no".
    assert_eq!(
        (
            get(3, "Depth_support"),
            get(3, "ACMG_class"),
            get(3, "Review_status")
        ),
        ("not checked".into(), "4".into(), String::new())
    );
    std::fs::remove_dir_all(d).unwrap();
}

/// A deletion that passes DHFFC, with duphold's other two readings, over
/// `end - 1000` bases.
fn dh_row(id: &str, end: i64, caller: &str, vals: &str) -> String {
    c45_row(id, 1000, end, "DEL", caller, "GT:DHFFC:DHBFC:DHFC", vals)
}

#[test]
fn a_large_manta_deletion_with_normal_depth_across_the_call_is_set_aside() {
    let d = scratch("duphold-whole");
    let big = 5_001_000;
    // (id, end, caller, "GT:DHFFC:DHBFC:DHFC" values, Depth_support)
    let cases: [(&str, i64, &str, &str, &str); 24] = [
        // HG002 chr1 and chrY: DHFFC passes, the whole call reads normal.
        ("WHOLE", big, "manta", "0/1:0.58:0.98:1.0", "no"),
        // Heterozygous and homozygous deletions keep their support.
        ("HET", big, "manta", "0/1:0.58:0.5:0.5", "yes"),
        ("HOM", big, "manta", "1/1:0.02:0.0:0.0", "yes"),
        // The edge of the rule: 0.79 stays, 0.8 goes, in either reading.
        ("B079", big, "manta", "0/1:0.58:0.79:1.0", "yes"),
        ("B080", big, "manta", "0/1:0.58:0.8:1.0", "no"),
        ("C079", big, "manta", "0/1:0.58:1.0:0.79", "yes"),
        ("C080", big, "manta", "0/1:0.58:1.0:0.8", "no"),
        // The two readings disagree: not demoted.
        ("DISAGREE", big, "manta", "0/1:0.58:0.98:0.55", "yes"),
        // DHFFC keeps its old meaning: `inf` fails, a negative value passes
        // and the whole-call readings then decide, NaN is no reading.
        ("FFCINF", big, "manta", "0/1:inf:0.5:0.5", "no"),
        ("FFCNEG", big, "manta", "0/1:-1:0.5:0.5", "yes"),
        ("FFCNEGINF", big, "manta", "0/1:-inf:0.98:1.0", "no"),
        ("FFCNAN", big, "manta", "0/1:nan:0.98:1.0", "not checked"),
        // A reading that is absent, not a number, infinite or negative.
        ("NOFC", big, "manta", "0/1:0.58:0.98:.", "yes"),
        ("NAN", big, "manta", "0/1:0.58:nan:1.0", "yes"),
        ("INF", big, "manta", "0/1:0.58:inf:1.0", "yes"),
        ("BIG", big, "manta", "0/1:0.58:1e400:1.0", "yes"),
        ("NEG", big, "manta", "0/1:0.58:-1:1.0", "yes"),
        ("NEGINF", big, "manta", "0/1:0.58:-inf:1.0", "yes"),
        // 1 Mb exactly, and one base less.
        ("MB", 1_001_000, "manta", "0/1:0.58:0.98:1.0", "no"),
        ("MBLESS", 1_000_999, "manta", "0/1:0.58:0.98:1.0", "yes"),
        // DHFFC fails: no, whatever the others say.
        ("FFCNO", big, "manta", "0/1:0.75:0.5:0.5", "no"),
        // Another caller's record with these fields is not Manta's.
        ("DELLY", big, "delly", "0/1:0.58:0.98:1.0", "yes"),
        ("NOCALLER", big, ".", "0/1:0.58:0.98:1.0", "yes"),
        // Under 1 Mb: DHFFC decides alone.
        ("SMALL", 900_000, "manta", "0/1:0.58:0.98:1.0", "yes"),
    ];
    let body: String = cases
        .iter()
        .map(|(id, end, caller, vals, _)| dh_row(id, *end, caller, vals))
        .collect();
    let rows = postfilter_rows(&d, &body, None);
    for (id, _, _, vals, want) in cases {
        let r = rows.iter().find(|r| r["ID"] == id).unwrap();
        assert_eq!(r["Depth_support"], want, "{id} {vals}");
        // A call depth does not support is set aside, with AnnotSV's class kept.
        assert_eq!(r["ACMG_class"], "4", "{id} {vals}");
        assert_eq!(
            r["Review_status"],
            if want == "no" {
                "set aside: no_depth_support"
            } else {
                ""
            },
            "{id} {vals}"
        );
    }
    let whole = rows.iter().find(|r| r["ID"] == "WHOLE").unwrap();
    assert_eq!(whole["Rule"], "no_depth_support");
    assert!(
        whole["Rule_detail"].contains("DHFFC 0.58 passes, but DHBFC 0.98 and DHFC 1"),
        "{}",
        whole["Rule_detail"]
    );
    // A duplication is judged by DHBFC alone, as before.
    let dup = postfilter_rows(
        &d,
        &c45_row(
            "DUPOK",
            1000,
            big,
            "DUP",
            "manta",
            "GT:DHFFC:DHBFC:DHFC",
            "0/1:0.5:1.5:1.5",
        ),
        None,
    );
    assert_eq!(dup[0]["Depth_support"], "yes");
    std::fs::remove_dir_all(d).unwrap();
}

#[test]
fn the_records_own_duphold_reading_keeps_inf_and_negative_values() {
    // The goldens of sv-postfilter/traps pin these: only the readings of the
    // whole-call check drop `inf` and negative values.
    let d = scratch("duphold-own-reading");
    let body = [
        c45_row(
            "DUP_INF", 1000, 50000, "DUP", "manta", "GT:DHBFC", "0/1:inf",
        ),
        c45_row("DUP_NEG", 1000, 50000, "DUP", "manta", "GT:DHBFC", "0/1:-1"),
        c45_row(
            "DEL_INF", 1000, 50000, "DEL", "manta", "GT:DHFFC", "0/1:inf",
        ),
        c45_row(
            "DELLY_INF",
            1000,
            50000,
            "DEL",
            "delly",
            "GT:DHFFC:RDCN",
            "0/1:inf:1",
        ),
    ]
    .concat();
    let rows = postfilter_rows(&d, &body, None);
    // A call depth does not support keeps AnnotSV's class and is set aside.
    for (id, depth, status) in [
        ("DUP_INF", "yes", ""),
        ("DUP_NEG", "no", "set aside: no_depth_support"),
        ("DEL_INF", "no", "set aside: no_depth_support"),
        ("DELLY_INF", "no", "set aside: no_depth_support"),
    ] {
        let r = rows.iter().find(|r| r["ID"] == id).unwrap();
        assert_eq!(
            (
                r["Depth_support"].as_str(),
                r["ACMG_class"].as_str(),
                r["Review_status"].as_str()
            ),
            (depth, "4", status),
            "{id}"
        );
    }
    std::fs::remove_dir_all(d).unwrap();
}

#[test]
fn whole_call_depth_reads_the_length_column_safely() {
    let d = scratch("duphold-len");
    let body = [
        // No SV_length: the coordinates give 5 Mb.
        dh_row("NOLEN", 5_001_000, "manta", "0/1:0.58:0.98:1.0").replacen(
            "\t-5000000\t",
            "\t\t",
            1,
        ),
        // A length with no absolute value in i64 is no length (it panicked).
        dh_row("OVERFLOW", 5_001_000, "manta", "0/1:0.58:0.98:1.0").replacen(
            "\t-5000000\t",
            "\t-9223372036854775808\t",
            1,
        ),
    ]
    .concat();
    let rows = postfilter_rows(&d, &body, None);
    let sup = |id: &str| rows.iter().find(|r| r["ID"] == id).unwrap()["Depth_support"].clone();
    assert_eq!(sup("NOLEN"), "no");
    assert_eq!(sup("OVERFLOW"), "yes");
    std::fs::remove_dir_all(d).unwrap();
}

#[test]
fn whole_call_depth_leaves_out_a_call_over_a_quarter_of_its_chromosome() {
    // duphold takes DHBFC's and DHFC's reference from the call's chromosome,
    // the call included: a real heterozygous 20 Mb deletion over most of
    // chr21's read positions reads about 1 in both.
    let d = scratch("duphold-share");
    let row = |id: &str, chrom: &str, start: i64, end: i64| {
        format!(
            "a\t{chrom}\t{start}\t{end}\t{}\tDEL\t{id}\tSVTYPE=DEL;SVCALLER=manta\tGT:DHFFC:DHBFC:DHFC\t0/1:0.5:0.83:0.83\tfull\tG\t\t4\t0.9\n",
            start - end
        )
    };
    let body = [
        row("CHR21", "21", 20_000_000, 40_000_000),
        // A quarter of chr21 (46,709,983 bp) still goes; one base more stays.
        row("QUARTER", "chr21", 20_000_000, 31_677_495),
        row("OVER", "chr21", 20_000_000, 31_677_496),
        // HG002's false chr1 call is a tenth of chr1.
        row("CHR1", "1", 33_010_871, 58_630_760),
        // Only GRCh38's primary names count.
        row("CHR01", "chr01", 33_010_871, 58_630_760),
        row("ALT", "chr1_KI270706v1_random", 1_000, 2_001_000),
        row("MT", "chrM", 1_000, 2_001_000),
    ]
    .concat();
    let rows = postfilter_rows(&d, &body, None);
    for (id, want) in [
        ("CHR21", "yes"),
        ("QUARTER", "no"),
        ("OVER", "yes"),
        ("CHR1", "no"),
        ("CHR01", "yes"),
        ("ALT", "yes"),
        ("MT", "yes"),
    ] {
        let r = rows.iter().find(|r| r["ID"] == id).unwrap();
        assert_eq!(r["Depth_support"], want, "{id}");
    }
    std::fs::remove_dir_all(d).unwrap();
}

/// duphold's DHBFC is the median depth of a call's bases against that of the
/// positions of its chromosome with a like GC content.
/// A man's PARs have two copies and the rest of his chrX one, so with at
/// least half of a duplication in a PAR normal depth reads about 2 and a real
/// gain about 3; with less than half, about 1 and about 2.
#[test]
fn a_mans_duplication_in_the_pars_is_judged_on_two_copies() {
    let d = scratch("duphold-par-dup");
    let par = put(
        &d,
        "par.bed",
        "chrX\t10000\t2781479\nchrX\t155701382\t156030895\nchrY\t10000\t2781479\nchrY\t56887902\t57217415\n",
    );
    // (id, chrom, POS, END, DHBFC, Depth_support for a man, for a woman)
    let cases = [
        ("IN_FALSE", "X", 1_000_000, 1_050_000, "2.0", "no", "yes"),
        ("IN_REAL", "X", 1_000_000, 1_050_000, "3.0", "yes", "yes"),
        ("OUT_FALSE", "X", 20_000_000, 20_050_000, "1.0", "no", "no"),
        ("OUT_REAL", "X", 20_000_000, 20_050_000, "2.0", "yes", "yes"),
        ("TOUCH_FALSE", "X", 2_700_000, 4_000_000, "1.0", "no", "no"),
        ("TOUCH_REAL", "X", 2_700_000, 4_000_000, "2.0", "yes", "yes"),
        ("CROSS_FALSE", "X", 2_000_000, 3_000_000, "2.0", "no", "yes"),
        ("CROSS_REAL", "X", 2_000_000, 3_000_000, "3.0", "yes", "yes"),
        // Exactly half of the bases in PAR1, then two fewer than that.
        ("HALF_FALSE", "X", 2_681_479, 2_881_479, "2.0", "no", "yes"),
        ("HALF_REAL", "X", 2_681_479, 2_881_479, "3.0", "yes", "yes"),
        ("UNDER_HALF", "X", 2_681_479, 2_881_481, "2.0", "yes", "yes"),
        (
            "PAR2_FALSE",
            "X",
            155_750_000,
            155_800_000,
            "2.0",
            "no",
            "yes",
        ),
        (
            "PAR2_REAL",
            "X",
            155_750_000,
            155_800_000,
            "3.0",
            "yes",
            "yes",
        ),
        // Both PARs whole, less than half of the call.
        ("BOTH_REAL", "X", 5_000, 156_035_000, "2.0", "yes", "yes"),
        ("Y_FALSE", "Y", 1_000_000, 1_050_000, "2.0", "no", "yes"),
        ("AUTOSOME", "1", 1_000_000, 1_050_000, "2.0", "yes", "yes"),
    ];
    let mut body = String::new();
    for (id, chrom, pos, end, v, ..) in cases {
        // AnnotSV widened the interval by the CI: the record's own POS and
        // END (CIPOS, INFO END) decide.
        body += &format!(
            "a\t{chrom}\t{}\t{}\t{}\tDUP\t{id}\tSVTYPE=DUP;SVCALLER=manta;END={end};CIPOS=-40,40\tGT:DHBFC\t0/1:{v}\tfull\tG\t\t4\t0.9\n",
            pos - 40,
            end + 40,
            end - pos
        );
    }
    let c45 = put(&d, "c45.tsv", &format!("{C45_HEAD}{body}"));
    let run = |sex: Sex| {
        let out = d.join("checked.tsv").to_string_lossy().into_owned();
        postfilter::run(&postfilter::Opts {
            class45: c45.clone(),
            status: None,
            genes: None,
            rules: None,
            consensus: None,
            sex,
            par_bed: Some(par.clone()),
            out: out.clone(),
        })
        .unwrap();
        let head = postfilter::header_of(&out);
        let at = |name: &str| head.iter().position(|h| h == name).unwrap();
        let (id, depth, status) = (at("ID"), at("Depth_support"), at("Review_status"));
        std::fs::read_to_string(&out)
            .unwrap()
            .lines()
            .skip(1)
            .map(|l| {
                let c: Vec<&str> = l.split('\t').collect();
                (
                    c[id].to_owned(),
                    (c[depth].to_owned(), !c[status].is_empty()),
                )
            })
            .collect::<std::collections::HashMap<_, _>>()
    };
    let (man, woman, unknown) = (run(Sex::Male), run(Sex::Female), run(Sex::Unknown));
    for (id, _, _, _, _, for_man, for_woman) in cases {
        assert_eq!(man[id], (for_man.to_owned(), for_man == "no"), "man, {id}");
        assert_eq!(woman[id].0, for_woman, "woman, {id}");
        let in_par = ["IN_", "CROSS", "HALF", "PAR2", "Y_"]
            .iter()
            .any(|p| id.starts_with(p));
        let want = if in_par { "not checked" } else { for_woman };
        assert_eq!(unknown[id].0, want, "no sex, {id}");
        assert!(!in_par || !unknown[id].1, "no sex, {id} is set aside");
    }
    std::fs::remove_dir_all(d).unwrap();
}

/// A BED file may name a region twice, or in parts that overlap: a base in
/// two of them is one base.
#[test]
fn a_par_named_twice_holds_its_bases_once() {
    let d = scratch("par-twice");
    let held = |bed: &str, start: i64, end: i64| {
        let p = put(&d, "par.bed", bed);
        let par = og_pedigree::Par::read(Some(&p)).unwrap();
        par.hold_half("chrX", start, end)
    };
    let twice = "chrX\t10000\t2781479\nchrX\t10000\t2781479\n";
    assert!(
        !held(twice, 2_700_000, 3_000_000),
        "81,479 of 300,000 bases"
    );
    assert!(held(twice, 2_681_479, 2_881_479), "half of them");
    let parts = "chrX\t50\t100\nchrX\t0\t60\nchrX\t10\t20\n";
    assert!(held(parts, 0, 200) && !held(parts, 0, 201), "100 bases");
    // Two regions with a gap both count.
    assert!(held("chrX\t0\t10\nchrX\t20\t30\n", 0, 40));
    std::fs::remove_dir_all(d).unwrap();
}

#[test]
fn whole_call_depth_on_the_sex_chromosomes_needs_the_pars() {
    let d = scratch("duphold-par");
    let par = put(
        &d,
        "par.bed",
        "chrX\t10000\t2781479\nchrX\t155701382\t156030895\nchrY\t10000\t2781479\nchrY\t56887902\t57217415\n",
    );
    let row = |id: &str, chrom: &str, start: i64, end: i64| {
        format!(
            "a\t{chrom}\t{start}\t{end}\t{}\tDEL\t{id}\tSVTYPE=DEL;SVCALLER=manta\tGT:DHFFC:DHBFC:DHFC\t0/1:0.58:0.98:1.0\tfull\tG\t\t4\t0.9\n",
            start - end
        )
    };
    let body = [
        // Outside the PARs: DHBFC 0.98 across 12 Mb says no (HG002 chrY).
        row("YOUT", "Y", 9_111_855, 21_753_283),
        // A male's PAR is diploid, so DHBFC there is no reading of a loss:
        // a call inside PAR1, and one that starts in it and ends outside.
        row("XIN", "X", 1_000_000, 2_500_000),
        row("XPAR", "X", 1_000_000, 3_500_000),
        row("XOUT", "X", 20_000_000, 25_000_000),
        row("CHR1", "1", 33_010_871, 58_630_760),
        // Crossing PAR2 with both ends outside it.
        row("XCROSS", "X", 150_000_000, 156_035_000),
        // PAR1 of chrY, crossed by a call with both ends outside it.
        row("YPAR", "Y", 5_000, 3_500_000),
        // A male's real loss outside the PARs is hemizygous and reads 0.
        "a\tX\t20000000\t25000000\t-5000000\tDEL\tHEMI\tSVTYPE=DEL;SVCALLER=manta\tGT:DHFFC:DHBFC:DHFC\t1:0.02:0.0:0.0\tfull\tG\t\t4\t0.9\n".to_owned(),
    ]
    .concat();
    let run_as = |par_bed: Option<String>, sex: Sex| {
        let c45 = put(&d, "c45.tsv", &format!("{C45_HEAD}{body}"));
        let out = d.join("checked.tsv").to_string_lossy().into_owned();
        postfilter::run(&postfilter::Opts {
            class45: c45,
            status: None,
            genes: None,
            rules: None,
            consensus: None,
            sex,
            par_bed,
            out: out.clone(),
        })
        .unwrap();
        let head = postfilter::header_of(&out);
        std::fs::read_to_string(&out)
            .unwrap()
            .lines()
            .skip(1)
            .map(|l| {
                let m: std::collections::HashMap<String, String> = head
                    .iter()
                    .cloned()
                    .zip(l.split('\t').map(str::to_owned))
                    .collect();
                (m["ID"].clone(), m["Depth_support"].clone())
            })
            .collect::<Vec<_>>()
    };
    let run = |par_bed: Option<String>| run_as(par_bed, Sex::Unknown);
    let sup = |v: &[(String, String)], id: &str| {
        v.iter()
            .find(|(i, _)| i == id)
            .map(|(_, s)| s.clone())
            .unwrap()
    };
    let with_par = run(Some(par.clone()));
    assert_eq!(sup(&with_par, "YOUT"), "no");
    assert_eq!(
        sup(&with_par, "XIN"),
        "yes",
        "a call inside the PAR keeps DHFFC's reading"
    );
    assert_eq!(
        sup(&with_par, "XPAR"),
        "yes",
        "a call that starts in the PAR keeps DHFFC's reading"
    );
    assert_eq!(sup(&with_par, "XOUT"), "no");
    assert_eq!(sup(&with_par, "CHR1"), "no");
    assert_eq!(sup(&with_par, "XCROSS"), "yes", "a call crossing a PAR");
    assert_eq!(sup(&with_par, "YPAR"), "yes");
    // With no PAR file a sex chromosome keeps DHFFC's reading; an autosome
    // does not depend on it.
    let without = run(None);
    assert_eq!(sup(&without, "YOUT"), "yes");
    assert_eq!(sup(&without, "XOUT"), "yes");
    assert_eq!(sup(&without, "CHR1"), "no");
    // A PAR file must name the chromosome checked: an X-only file says
    // nothing of chrY, and bare `X` and `Y` names nothing of chrX or chrY.
    let x_only = run(Some(put(&d, "x-only.bed", "chrX\t10000\t2781479\n")));
    assert_eq!(sup(&x_only, "YOUT"), "yes");
    assert_eq!(sup(&x_only, "YPAR"), "yes");
    assert_eq!(sup(&x_only, "XOUT"), "no");
    let bare = run(Some(put(
        &d,
        "bare.bed",
        "X\t10000\t2781479\nY\t10000\t2781479\n",
    )));
    assert_eq!(sup(&bare, "XIN"), "yes");
    assert_eq!(sup(&bare, "XOUT"), "yes");
    assert_eq!(sup(&bare, "CHR1"), "no");
    // The declared sex does not change the check: it reads the PAR file.
    for sex in [Sex::Male, Sex::Female] {
        let v = run_as(Some(par.clone()), sex);
        assert_eq!(sup(&v, "XOUT"), "no", "{sex:?}");
        assert_eq!(sup(&v, "YOUT"), "no", "{sex:?}");
        assert_eq!(sup(&v, "XIN"), "yes", "{sex:?}");
        assert_eq!(sup(&v, "HEMI"), "yes", "{sex:?}");
    }
    std::fs::remove_dir_all(d).unwrap();
}

#[test]
fn a_delly_call_without_rdcn_has_unknown_depth_support() {
    let d = scratch("missing-rdcn");
    let rows = postfilter_rows(
        &d,
        &[
            c45_row("ABSENT", 1000, 50000, "DEL", "delly", "GT", "0/1"),
            c45_row("MISSING", 1000, 50000, "DEL", "delly", "GT:RDCN", "0/1:."),
        ]
        .concat(),
        None,
    );
    for row in &rows {
        assert_eq!(row["Depth_support"], "unknown", "{}", row["ID"]);
        assert_eq!(row["ACMG_class"], "4", "{}", row["ID"]);
    }
    std::fs::remove_dir_all(d).unwrap();
}

const CONSENSUS_HEAD: &str =
    "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tmanta\tdelly\n";

#[test]
fn support_rejects_a_dup_at_the_same_position_as_a_del() {
    let d = scratch("consensus-type");
    let consensus = put(
        &d,
        "consensus.vcf",
        &format!(
            "{CONSENSUS_HEAD}chr20\t1000\tCLUSTER\tN\t<DUP>\t.\tPASS\tSVTYPE=DUP;END=5000;SUPP=2;SUPP_VEC=11\tGT:TY:ID\t0/1:DUP:SHARED\t0/1:DUP:D1\nchr20\t1000\tDECOY\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=5000;SUPP=2;SUPP_VEC=11\tGT:TY:ID\t0/1:DEL:M2\t0/1:DEL:D2\n"
        ),
    );
    let body = [
        c45_row("SHARED", 1000, 5000, "DEL", "manta", "GT", "0/1"),
        c45_row("SHARED", 1000, 5000, "DUP", "manta", "GT", "0/1"),
    ]
    .concat();
    let rows = postfilter_rows(&d, &body, Some(consensus));
    assert_eq!(rows[0]["Support"], "1");
    assert_eq!(rows[1]["Support"], "2");
    assert_eq!(rows[1]["Support_callers"], "manta,delly");
    std::fs::remove_dir_all(d).unwrap();
}

#[test]
fn support_rejects_filtered_records_and_non_voting_members() {
    let d = scratch("consensus-filtered");
    let consensus = put(
        &d,
        "consensus.vcf",
        &format!(
            "{CONSENSUS_HEAD}chr20\t1000\tFILTERED\tN\t<DEL>\t.\tLowQual\tSVTYPE=DEL;END=5000;SUPP=2;SUPP_VEC=11\tGT:TY:ID\t0/1:DEL:M1\t0/1:DEL:D1\n\
             chr20\t10000\tNOT_VOTED\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=15000;SUPP=1;SUPP_VEC=10\tGT:TY:ID\t0/1:DEL:M2\t0/0:DEL:D2\n"
        ),
    );
    let body = [
        c45_row("M1", 1000, 5000, "DEL", "manta", "GT", "0/1"),
        c45_row("D2", 10000, 15000, "DEL", "delly", "GT", "0/1"),
    ]
    .concat();
    let rows = postfilter_rows(&d, &body, Some(consensus));
    assert_eq!(rows[0]["Support"], "1");
    assert_eq!(rows[1]["Support_callers"], "delly");
    std::fs::remove_dir_all(d).unwrap();
}

#[test]
fn support_requires_the_original_id_even_at_the_old_distance_limit() {
    let d = scratch("consensus-distance");
    let consensus = put(
        &d,
        "consensus.vcf",
        &format!(
            "{CONSENSUS_HEAD}chr20\t2000\tCLUSTER\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=6000;SUPP=2;SUPP_VEC=11\tGT:TY:ID\t0/1:DEL:M1\t0/1:DEL:D1\n"
        ),
    );
    let body = [
        c45_row("M2", 1000, 5000, "DEL", "manta", "GT", "0/1"),
        c45_row("M1", 1000, 5000, "DEL", "manta", "GT", "0/1"),
        c45_row("D1", 2000, 6000, "DEL", "manta", "GT", "0/1"),
    ]
    .concat();
    let rows = postfilter_rows(&d, &body, Some(consensus));
    assert_eq!(rows[0]["Support"], "1");
    assert_eq!(rows[1]["Support"], "2");
    assert_eq!(rows[1]["Support_callers"], "manta,delly");
    assert_eq!(rows[2]["Support"], "1");
    std::fs::remove_dir_all(d).unwrap();
}

/// AnnotSV's class 4 and 5 rows for the records of a VCF, with the cells
/// AnnotSV copies from each record: ID, INFO, FORMAT and the sample.
fn annotsv_rows(vcf: &str) -> String {
    vcf.lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            let start: i64 = f[1].parse().unwrap();
            let end: i64 = info_value(f[7], "END").parse().unwrap();
            let t = info_value(f[7], "SVTYPE");
            format!(
                "a\t{}\t{start}\t{end}\t{}\t{t}\t{}\t{}\t{}\t{}\tfull\tG\t\t4\t0.9\n",
                chrom_key(f[0]),
                start - end,
                f[2],
                f[7],
                f[8],
                f[9]
            )
        })
        .collect()
}

#[test]
fn a_delly_call_step_05_adds_keeps_its_rdcn_for_the_depth_check() {
    let d = scratch("chain-rdcn");
    let base = put(
        &d,
        "base.vcf",
        &format!("{HEAD}chr1\t500000\tM1\tN\t<DEL>\t50\tPASS\tEND=520000;SVTYPE=DEL\tGT\t0/1\n"),
    );
    // KEEP: Delly 2.x FORMAT, RDCN 1 on a 100 kb deletion, which passes
    // add-callers' depth gate. NORDCN: a Delly VCF with no RDCN field.
    let delly = put(
        &d,
        "delly.vcf",
        &format!(
            "{HEAD}chr1\t1000000\tKEEP\tN\t<DEL>\t60\tPASS\tSVTYPE=DEL;END=1100000\tGT:GQ:FT:RDCN:DV\t0/1:40:PASS:1:10\n\
             chr1\t2000000\tNORDCN\tN\t<DEL>\t60\tPASS\tSVTYPE=DEL;END=2100000\tGT:GQ\t0/1:40\n"
        ),
    );
    let mut o = opts(&base);
    o.delly = Some(delly);
    let (vcf, _) = add_callers::run_text(&o).unwrap();
    assert_eq!(ids(&vcf), ["M1", "KEEP", "NORDCN"], "{vcf}");
    let rows = postfilter_rows(&d, &annotsv_rows(&vcf), None);
    let depth = |id: &str| {
        rows.iter()
            .find(|r| r["ID"] == id)
            .map(|r| (r["Depth_support"].as_str(), r["ACMG_class"].as_str()))
    };
    assert_eq!(
        (depth("KEEP"), depth("NORDCN")),
        (Some(("yes", "4")), Some(("unknown", "4"))),
        "the RDCN add-callers checked reaches the depth check; only a call with no RDCN is unknown: {vcf}"
    );
    assert!(
        vcf.contains(
            "\tKEEP\tN\t<DEL>\t60\tPASS\tEND=1100000;SVTYPE=DEL;SVCALLER=delly\tGT:RDCN\t0/1:1\n"
        ) && vcf.contains(
            "\tNORDCN\tN\t<DEL>\t60\tPASS\tEND=2100000;SVTYPE=DEL;SVCALLER=delly\tGT\t0/1\n"
        ),
        "{vcf}"
    );
    std::fs::remove_dir_all(d).unwrap();
}

#[test]
fn a_source_id_in_two_clusters_has_unknown_support() {
    let d = scratch("consensus-twice");
    let consensus = put(
        &d,
        "consensus.vcf",
        &format!(
            "{CONSENSUS_HEAD}chr20\t1000\tA\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=5000;SUPP=2;SUPP_VEC=11\tGT:TY:ID\t0/1:DEL:TWICE\t0/1:DEL:D1\n\
             chr20\t9000\tB\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=12000;SUPP=1;SUPP_VEC=10\tGT:TY:ID\t0/1:DEL:TWICE\t./.:NaN:NaN\n\
             chr20\t20000\tC\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=25000;SUPP=2;SUPP_VEC=11\tGT:TY:ID\t0/1:DEL:ONCE\t0/1:DEL:D3\n"
        ),
    );
    let body = [
        c45_row("TWICE", 1000, 5000, "DEL", "manta", "GT", "0/1"),
        c45_row("ONCE", 20000, 25000, "DEL", "manta", "GT", "0/1"),
    ]
    .concat();
    let rows = postfilter_rows(&d, &body, Some(consensus));
    let support = |i: usize| {
        (
            rows[i]["Support"].as_str(),
            rows[i]["Support_callers"].as_str(),
        )
    };
    assert_eq!(
        support(0),
        ("", ""),
        "a source ID in two consensus records of one contig and type has no unique event: unknown"
    );
    assert_eq!(support(1), ("2", "manta,delly"), "control: a unique member");
    std::fs::remove_dir_all(d).unwrap();
}

#[test]
fn support_is_unknown_when_the_consensus_cannot_tell() {
    let d = scratch("consensus-unknown");
    // Three callers. Manta and Delly always vote with their IDs; CNVpytor
    // votes once with no ID, as for a VCF whose records have ID `.`.
    let head = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tmanta\tdelly\tcnvpytor\n";
    let consensus = put(
        &d,
        "consensus.vcf",
        &format!(
            "{head}chr20\t1000\tA\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=5000;SUPP=2;SUPP_VEC=110\tGT:TY:ID\t0/1:DEL:M1\t0/1:DEL:D1\t./.:NaN:NaN\n\
             chr20\t9000\tB\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=12000;SUPP=2;SUPP_VEC=101\tGT:TY:ID\t0/1:DEL:M2\t./.:NaN:NaN\t0/1:DEL:.\n"
        ),
    );
    let body = [
        c45_row(".", 1000, 5000, "DEL", "manta", "GT", "0/1"),
        c45_row("", 1000, 5000, "DEL", "manta", "GT", "0/1"),
        c45_row("M1", 1000, 5000, "DEL", "sv_vcf", "GT", "0/1"),
        c45_row("CNV9", 9000, 12000, "DEL", "cnvpytor", "GT", "0/1"),
        c45_row("M9", 30000, 35000, "DEL", "manta", "GT", "0/1"),
        c45_row("D1", 1000, 5000, "DEL", "delly", "GT", "0/1"),
    ]
    .concat();
    let rows = postfilter_rows(&d, &body, Some(consensus));
    let support = |i: usize| {
        (
            rows[i]["Support"].as_str(),
            rows[i]["Support_callers"].as_str(),
        )
    };
    assert_eq!(support(0), ("", ""), "a row with ID `.`: unknown");
    assert_eq!(support(1), ("", ""), "a row with no ID: unknown");
    assert_eq!(
        support(2),
        ("", ""),
        "a caller that is no consensus column (SV_VCF's sv_vcf): unknown"
    );
    assert_eq!(
        support(3),
        ("", ""),
        "a CNVpytor row when CNVpytor voted with no ID: unknown"
    );
    assert_eq!(
        support(4),
        ("1", "manta"),
        "control: a Manta row no event holds, Manta's members all named: single caller"
    );
    assert_eq!(support(5), ("2", "manta,delly"), "control: a member");

    // A consensus whose records carry no FORMAT/ID cannot name any member.
    let no_ids = put(
        &d,
        "no_ids.vcf",
        &format!(
            "{CONSENSUS_HEAD}chr20\t1000\tA\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=5000;SUPP=2;SUPP_VEC=11\tGT\t0/1\t0/1\n"
        ),
    );
    let rows = postfilter_rows(
        &d,
        &c45_row("M1", 1000, 5000, "DEL", "manta", "GT", "0/1"),
        Some(no_ids),
    );
    assert_eq!(
        (
            rows[0]["Support"].as_str(),
            rows[0]["Support_callers"].as_str()
        ),
        ("", ""),
        "a consensus without FORMAT/ID: unknown, not single caller"
    );
    std::fs::remove_dir_all(d).unwrap();
}

#[test]
fn a_missing_table_is_a_message() {
    let d = scratch("pfmissing");
    let o = postfilter::Opts {
        class45: d.join("none.tsv").to_string_lossy().into_owned(),
        status: None,
        genes: None,
        rules: None,
        consensus: None,
        sex: Sex::Unknown,
        par_bed: None,
        out: d.join("o.tsv").to_string_lossy().into_owned(),
    };
    let e = postfilter::run(&o).unwrap_err().to_string();
    assert!(
        e.starts_with("cannot read ") && e.contains("No such file"),
        "{e}"
    );
    assert!(!d.join("o.tsv").exists());
    std::fs::remove_dir_all(d).unwrap();
}

// og sv survivor-prep: which records vote in step 22's SURVIVOR merge.

use super::survivor_prep::{self, NoVote};

fn prep_text(input: &str, caller: &str) -> (String, survivor_prep::Counts) {
    let mut out = Vec::new();
    let c = survivor_prep::prep(input.as_bytes(), "in.vcf", caller, &mut out).unwrap();
    (String::from_utf8(out).unwrap(), c)
}

const SV_HEAD: &str = "##fileformat=VCFv4.2\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG002\n";

fn sv_rec(id: &str, filter: &str, info: &str, format: &str, sample: &str) -> String {
    format!(
        "chr20\t1000\t{id}\tN\t<DEL>\t60\t{filter}\tSVTYPE=DEL;END=5000;{info}\t{format}\t{sample}\n"
    )
}

#[test]
fn a_reference_genotype_gives_no_vote() {
    for gt in ["0/0", "0|0", "0", "0/.", ".|0", "00"] {
        assert!(survivor_prep::reference_only(gt), "{gt} calls no ALT");
    }
    for gt in ["0/1", "1/1", "1", "./1", "0|2", "./.", ".", ""] {
        assert!(
            !survivor_prep::reference_only(gt),
            "{gt} is not reference only"
        );
    }
    let input = [
        SV_HEAD.to_owned(),
        sv_rec("REF00", "PASS", "CT=3to5", "GT:FT", "0/0:PASS"),
        sv_rec("REF0", "PASS", "CT=3to5", "GT", "0"),
        sv_rec("HALF", "PASS", "CT=3to5", "GT", "0/."),
        sv_rec("HET", "PASS", "CT=3to5", "GT:FT", "0/1:PASS"),
        sv_rec("NOCALL", ".", "CT=3to5", "GT", "./."),
    ]
    .concat();
    let (out, c) = prep_text(&input, "delly");
    // Red-first control: before this verb, step 22 kept every PASS record,
    // so REF00 made a Manta-only call read "2 callers".
    assert_eq!(ids(&out), ["HET", "NOCALL"]);
    assert_eq!((c.records, c.kept, c.reference), (5, 2, 3));
}

#[test]
fn a_sample_filter_or_filter_gives_no_vote() {
    let input = [
        SV_HEAD.to_owned(),
        sv_rec("LOWQ", "PASS", "CT=3to5", "GT:GQ:FT", "0/1:30:LowQual"),
        sv_rec("FTDOT", "PASS", "CT=3to5", "GT:GQ:FT", "0/1:30:."),
        sv_rec("SHORTCOL", "PASS", "CT=3to5", "GT:GQ:FT", "0/1"),
        sv_rec("SITELOW", "LowQual", "CT=3to5", "GT:FT", "0/1:PASS"),
    ]
    .concat();
    let (out, c) = prep_text(&input, "delly");
    assert_eq!(ids(&out), ["FTDOT", "SHORTCOL"]);
    assert_eq!((c.sample_filter, c.filter), (1, 1));
    let line = sv_rec("X", "PASS", "", "GT:FT", "1/1:LowQual");
    let v: Vec<&str> = line.trim_end().split('\t').collect();
    assert_eq!(
        survivor_prep::verdict(&v, false),
        Some(NoVote::SampleFilter)
    );
}

#[test]
fn cnvpytor_votes_by_its_quality_rule() {
    let cnv = |id: &str, p1: &str, q0: &str, gt: &str| {
        sv_rec(
            id,
            "PASS",
            &format!("pytorP1={p1};pytorQ0={q0};pytorPN=0"),
            "GT",
            gt,
        )
    };
    let input = [
        SV_HEAD.to_owned(),
        cnv("GOOD", "1e-08", "0.01", "./."),
        cnv("NOISY", "0.5", "0", "./."),
        cnv("MAPQ0", "1e-08", "0.9", "./."),
        cnv("EDGE", "0.01", "0", "./."),
        cnv("NAN", "nan", "0", "./."),
        sv_rec("NOTAGS", "PASS", "SVLEN=-4000", "GT", "./."),
    ]
    .concat();
    let (out, c) = prep_text(&input, "cnvpytor");
    // ./. is how the table-made VCF writes every call: it keeps the vote.
    assert_eq!(ids(&out), ["GOOD"]);
    assert_eq!((c.kept, c.quality), (1, 5));
    assert!(
        c.to_string().ends_with("5 below CNVpytor's quality rule"),
        "{c}"
    );
    // The rule is CNVpytor's own: another caller's records keep their vote.
    let (out, c) = prep_text(&input, "delly");
    assert_eq!(c.kept, 6, "{out}");
    assert_eq!(
        survivor_prep::verdict(&["c", "1", ".", "N", "<DEL>", ".", "PASS", "."], true),
        Some(NoVote::Quality)
    );
}

#[test]
fn a_header_without_gt_or_samples_does_not_stop_it() {
    // Sites only and no GT declared: SURVIVOR still gets a GT column.
    let sites = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr20\t1000\tS1\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=5000\n";
    let (out, c) = prep_text(sites, "tiddit");
    assert_eq!(c.kept, 1);
    assert_eq!(
        out,
        "##fileformat=VCFv4.2\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n##INFO=<ID=STRANDS,Number=.,Type=String,Description=\"Strands of the junction, from the ALT brackets or INV3/INV5 (og sv survivor-prep)\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ttiddit\nchr20\t1000\tS1\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=5000\tGT\t./.\n"
    );
    // A sample column whose FORMAT has no GT keeps its vote, and the
    // header gets no second GT line.
    let no_gt = "##fileformat=VCFv4.2\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\nchr20\t1000\tC1\tN\t<DUP>\t.\tPASS\tSVTYPE=DUP;END=5000\tCN\t3\t2\n";
    let (out, c) = prep_text(no_gt, "manta");
    assert_eq!(c.kept, 1);
    assert_eq!(out.matches("##FORMAT=<ID=GT").count(), 1);
    // One sample column, named after the caller.
    assert!(out.contains("\tFORMAT\tmanta\n"), "{out}");
    assert!(out.ends_with("\tCN\t3\n"), "{out}");
}

/// Step 05's read-depth rule for long Delly DEL/DUP calls: a PASS call
/// whose RDCN does not show the change does not vote in step 22 either.
#[test]
fn a_delly_call_whose_depth_does_not_show_it_gives_no_vote() {
    let rec = |id: &str, chrom: &str, kind: &str, end: i64, rdcn: &str| {
        format!(
            "{chrom}\t1000\t{id}\tN\t<{kind}>\t60\tPASS\tSVTYPE={kind};END={end}\tGT:FT:RDCN\t0/1:PASS:{rdcn}\n"
        )
    };
    let input = [
        SV_HEAD.to_owned(),
        rec("DEL_CN2", "chr20", "DEL", 6000, "2"),
        rec("DEL_CN1", "chr20", "DEL", 6000, "1"),
        rec("DEL_SHORT_CN2", "chr20", "DEL", 1900, "2"),
        rec("DUP_CN2", "chr20", "DUP", 6000, "2"),
        rec("DUP_CN3", "chr20", "DUP", 6000, "3"),
        rec("X_DEL_CN1", "chrX", "DEL", 50_000_000, "1"),
        "chr20\t1000\tDEL_NO_RDCN\tN\t<DEL>\t60\tPASS\tSVTYPE=DEL;END=6000\tGT\t0/1\n".to_owned(),
    ]
    .concat();
    let depth = |sex| survivor_prep::DellyDepth {
        sex,
        ..Default::default()
    };
    let run = |caller: &str, d: &survivor_prep::DellyDepth| {
        let mut out = Vec::new();
        let c = survivor_prep::prep_with(input.as_bytes(), "in.vcf", caller, d, &mut out).unwrap();
        (ids(&String::from_utf8(out).unwrap()), c)
    };
    let (kept, c) = run("delly", &depth(super::Sex::Unknown));
    // chrX outside the PARs with no sex: 1 copy is a plausible normal.
    // A record without RDCN is read as before.
    assert_eq!(
        kept,
        [
            "DEL_CN1",
            "DEL_SHORT_CN2",
            "DUP_CN3",
            "X_DEL_CN1",
            "DEL_NO_RDCN"
        ]
    );
    assert_eq!((c.kept, c.depth), (5, 2));
    assert!(c.to_string().contains("2 longer than 1000 bp"), "{c}");
    // On a male, 1 copy of chrX outside the PARs is the normal: no change.
    let (kept, _) = run("delly", &depth(super::Sex::Male));
    assert!(!kept.contains(&"X_DEL_CN1".to_owned()), "{kept:?}");
    // The rule is Delly's: Manta's records keep their vote.
    let (_, c) = run("manta", &depth(super::Sex::Unknown));
    assert_eq!((c.kept, c.depth), (7, 0));
}

#[test]
fn a_long_delly_deletion_at_normal_depth_does_not_vote_by_default() {
    // Before the depth rule, this PASS 0/1 call of 5 kb with 2 copies by
    // depth on an autosome voted and made a Manta call read "2 callers".
    let input = [
        SV_HEAD.to_owned(),
        sv_rec("DEPTH2", "PASS", "", "GT:RDCN", "0/1:2"),
        sv_rec("DEPTH1", "PASS", "", "GT:RDCN", "0/1:1"),
    ]
    .concat();
    let (out, c) = prep_text(&input, "delly");
    assert_eq!(ids(&out), ["DEPTH1"]);
    assert_eq!(c.depth, 1);
}

/// Step 05 reads Delly's RDCN corrected for controls a contig end cut
/// short (`Rdcn::from_format_corrected`), so prep must too: a 30 Mb
/// deletion 1 Mb from the start of a 100 Mb contig is written RDCN 2 (no
/// loss) but corrects to 1, and step 05 keeps it.
#[test]
fn a_delly_deletion_whose_clipped_controls_hid_the_loss_keeps_its_vote() {
    let head = "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=100000000>\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG002\n";
    let rec = "chr1\t1000000\tCLIPPED_DEL\tN\t<DEL>\t60\tPASS\tSVTYPE=DEL;END=31000000\tGT:RCL:RC:RCR:RDCN\t0/1:100000:1500000:1500000:2\n";
    assert_eq!(
        corrected(
            "chr1",
            1_000_000,
            31_000_000,
            Some(100_000_000),
            [100_000, 1_500_000, 1_500_000, 2]
        ),
        Rdcn::Copies(1),
        "step 05 reads 1 copy"
    );
    let (out, c) = prep_text(&format!("{head}{rec}"), "delly");
    assert_eq!(ids(&out), ["CLIPPED_DEL"], "{c}");
    assert_eq!(c.depth, 0);
    // Without the contig length nothing can be corrected: the written 2
    // copies set it aside, as step 05 would.
    let head = head.replace("##contig=<ID=chr1,length=100000000>\n", "");
    let (out, c) = prep_text(&format!("{head}{rec}"), "delly");
    assert!(ids(&out).is_empty(), "{out}");
    assert_eq!(c.depth, 1);
}

#[test]
fn survivor_prep_cli_writes_the_file_and_refuses_bad_input() {
    let d = scratch("svprep");
    let input = put(
        &d,
        "delly.vcf",
        &[
            SV_HEAD.to_owned(),
            sv_rec("REF00", "PASS", "", "GT", "0/0"),
            sv_rec("HET", "PASS", "", "GT", "0/1"),
        ]
        .concat(),
    );
    let out = d.join("delly.out.vcf").to_string_lossy().into_owned();
    let run = |a: &[&str]| {
        let argv: Vec<String> = a.iter().map(|s| (*s).to_owned()).collect();
        let (mut o, mut e) = (Vec::new(), Vec::new());
        let code = survivor_prep::cli(&argv, &mut o, &mut e);
        (
            code,
            String::from_utf8(o).unwrap(),
            String::from_utf8(e).unwrap(),
        )
    };
    let (code, _, err) = run(&["--caller", "delly", &input, &out]);
    assert_eq!(code, 0, "{err}");
    assert_eq!(ids(&std::fs::read_to_string(&out).unwrap()), ["HET"]);
    assert!(
        err.contains("og sv survivor-prep delly: 2 records, 1 vote;")
            && err.contains("1 genotyped reference"),
        "{err}"
    );
    let (code, stdout, _) = run(&["--caller", "delly", &input, "-"]);
    assert_eq!((code, ids(&stdout)), (0, vec!["HET".to_owned()]));
    let (code, _, err) = run(&[
        "--caller",
        "delly",
        &d.join("none.vcf").to_string_lossy(),
        &out,
    ]);
    assert!(code == 1 && err.starts_with("ERROR: cannot read "), "{err}");
    let short = put(&d, "short.vcf", &format!("{SV_HEAD}chr20\t1000\tX\n"));
    let bad_out = d.join("bad.vcf").to_string_lossy().into_owned();
    let (code, _, err) = run(&["--caller", "delly", &short, &bad_out]);
    assert!(
        code == 1 && err.contains("line 4: a record needs at least 8 columns"),
        "{err}"
    );
    assert!(!d.join("bad.vcf").exists() && !d.join("bad.vcf.part").exists());
    assert_eq!(run(&["--caller", "a b", &input, &out]).0, 2);
    assert_eq!(run(&["--caller", "delly", &input]).0, 2);
    assert_eq!(run(&[&input, &out]).0, 2);
    std::fs::remove_dir_all(d).unwrap();
}

// og sv consensus-check: a SURVIVOR record is one event two or more callers
// agree on. The records below are what the pinned SURVIVOR 1.0.7 wrote for
// made-up calls (`merge LIST 1000 2 1 1 0 50`, columns manta, delly,
// cnvpytor), so each red case is a merge SURVIVOR really makes.

use super::consensus_check::{self, Apart, Member};

const CC_HEAD: &str = "##fileformat=VCFv4.1\n##source=SURVIVOR\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tmanta\tdelly\tcnvpytor\n";
const CC_FORMAT: &str = "GT:PSV:LN:DR:ST:QV:TY:ID:RAL:AAL:CO";
const CC_EMPTY: &str = "./.:NaN:0:0,0:--:NaN:NaN:NaN:NAN:NAN:NAN";

/// Two deletions of 100 bp that start 900 bp apart and share no base.
const CC_DISJOINT: &str = "chr20\t1000900\td1\tN\t<DEL>\t60\tPASS\tSUPP=2;SUPP_VEC=110;SVLEN=-100;SVTYPE=DEL;SVMETHOD=SURVIVOR1.0.7;CHR2=chr20;END=1001000;CIPOS=-900,0;CIEND=-900,0;STRANDS=+-\tGT:PSV:LN:DR:ST:QV:TY:ID:RAL:AAL:CO\t0/1:NA:100:0,0:+-:60:DEL:m1:NA:NA:chr20_1000000-chr20_1000100\t0/1:NA:100:0,0:+-:60:DEL:d1:NA:NA:chr20_1000900-chr20_1001000\t./.:NaN:0:0,0:--:NaN:NaN:NaN:NAN:NAN:NAN";
/// A Manta deletion and a Delly duplication at the same place: SURVIVOR
/// wrote one DUP with two callers, type and strand flags set.
const CC_DEL_DUP: &str = "chr20\t7000000\td7\tN\t<DUP>\t60\tPASS\tSUPP=2;SUPP_VEC=110;SVLEN=-3000;SVTYPE=DUP;SVMETHOD=SURVIVOR1.0.7;CHR2=chr20;END=7003000;CIPOS=0,0;CIEND=0,0;STRANDS=-+\tGT:PSV:LN:DR:ST:QV:TY:ID:RAL:AAL:CO\t0/1:NA:3000:0,0:+-:60:DEL:m7:NA:NA:chr20_7000000-chr20_7003000\t0/1:NA:3000:0,0:-+:60:DUP:d7:NA:NA:chr20_7000000-chr20_7003000\t./.:NaN:0:0,0:--:NaN:NaN:NaN:NAN:NAN:NAN";
/// The same 500 bp deletion from all three callers.
const CC_AGREE: &str = "chr20\t2000100\td2\tN\t<DEL>\t60\tPASS\tSUPP=3;SUPP_VEC=111;SVLEN=-500;SVTYPE=DEL;SVMETHOD=SURVIVOR1.0.7;CHR2=chr20;END=2000600;CIPOS=-100,0;CIEND=-100,0;STRANDS=+-\tGT:PSV:LN:DR:ST:QV:TY:ID:RAL:AAL:CO\t0/1:NA:500:0,0:+-:60:DEL:m2:NA:NA:chr20_2000000-chr20_2000500\t0/1:NA:500:0,0:+-:60:DEL:d2:NA:NA:chr20_2000100-chr20_2000600\t./.:NA:500:0,0:+-:.:DEL:c2:NA:NA:chr20_2000050-chr20_2000550";
/// A Manta inversion and a Delly breakend pair (BND, 3to3) of it.
const CC_BND_INV: &str = "chr20\t3000100\td3\tN\tN]chr20:3005100]\t60\tPASS\tSUPP=2;SUPP_VEC=110;SVLEN=5000;SVTYPE=INV;SVMETHOD=SURVIVOR1.0.7;CHR2=chr20;END=3005100;CIPOS=-100,0;CIEND=-100,0;STRANDS=++\tGT:PSV:LN:DR:ST:QV:TY:ID:RAL:AAL:CO\t0/1:NA:5000:0,0:++:60:INV:m3:NA:NA:chr20_3000000-chr20_3005000\t0/1:NA:5000:0,0:++:60:INV:d3:NA:NA:chr20_3000100-chr20_3005100\t./.:NaN:0:0,0:--:NaN:NaN:NaN:NAN:NAN:NAN";
/// One translocation, chr20 to chr21, from two callers.
const CC_TRA: &str = "chr20\t5000300\tb5\tN\tN[chr21:600000[\t60\tPASS\tSUPP=2;SUPP_VEC=110;SVLEN=0;SVTYPE=TRA;SVMETHOD=SURVIVOR1.0.7;CHR2=chr21;END=600400;CIPOS=-300,0;CIEND=-400,0;STRANDS=+-\tGT:PSV:LN:DR:ST:QV:TY:ID:RAL:AAL:CO\t0/1:NA:4400000:0,0:+-:60:TRA:a5:NA:NA:chr20_5000000-chr21_600000\t0/1:NA:4399900:0,0:+-:60:TRA:b5:NA:NA:chr20_5000300-chr21_600400\t./.:NaN:0:0,0:--:NaN:NaN:NaN:NAN:NAN:NAN";
/// Delly gave two calls; both overlap Manta's by half or more.
const CC_TWO_FROM_ONE: &str = "chr20\t6000050\td6b\tN\t<DEL>\t60\tPASS\tSUPP=2;SUPP_VEC=110;SVLEN=-2000;SVTYPE=DEL;SVMETHOD=SURVIVOR1.0.7;CHR2=chr20;END=6002050;CIPOS=-50,850;CIEND=-150,0;STRANDS=+-\tGT:PSV:LN:DR:ST:QV:TY:ID:RAL:AAL:CO\t0/1:NA:2000:0,0:+-:60:DEL:m6:NA:NA:chr20_6000000-chr20_6002000\t0/1:NA:2000:0,0:+-:60,60:DEL,DEL:d6b:NA:NA:chr20_6000050-chr20_6002050,chr20_6000900-chr20_6001900\t./.:NaN:0:0,0:--:NaN:NaN:NaN:NAN:NAN:NAN";
/// Three 600 bp deletions 300 and 400 bp apart: the first and the last
/// share no base.
const CC_CHAIN: &str = "chr20\t6000300\tb6\tN\t<DEL>\t60\tPASS\tSUPP=3;SUPP_VEC=111;SVLEN=-600;SVTYPE=DEL;SVMETHOD=SURVIVOR1.0.7;CHR2=chr20;END=6000900;CIPOS=-300,400;CIEND=-300,400;STRANDS=+-\tGT:PSV:LN:DR:ST:QV:TY:ID:RAL:AAL:CO\t0/1:NA:600:0,0:+-:60:DEL:a6:NA:NA:chr20_6000000-chr20_6000600\t0/1:NA:600:0,0:+-:60:DEL:b6:NA:NA:chr20_6000300-chr20_6000900\t0/1:NA:600:0,0:+-:60:DEL:c6:NA:NA:chr20_6000700-chr20_6001300";

/// A Manta and a Delly insertion (`<INS>`, END = POS + 1, SVLEN; Delly's
/// with CT=NtoN, Manta's with no CT) starting 200 bp apart, of `a` and `b`
/// bp, as SURVIVOR merged them. An insertion has no orientation: both get
/// the +- strands SURVIVOR gives an insertion with no CT.
fn cc_ins(a: i64, b: i64) -> String {
    let mean = ((a + b) as f64 / 2.0).round() as i64;
    format!(
        "chr20\t4000200\tb4\tN\t<INS>\t60\tPASS\tSUPP=2;SUPP_VEC=110;SVLEN={mean};SVTYPE=INS;SVMETHOD=SURVIVOR1.0.7;CHR2=chr20;END=4000201;CIPOS=-200,0;CIEND=0,0;STRANDS=+-\t{CC_FORMAT}\t0/1:NA:{a}:0,0:+-:60:INS:a4:NA:NA:chr20_4000000-chr20_4000001\t0/1:NA:{b}:0,0:+-:60:INS:b4:NA:NA:chr20_4000200-chr20_4000201\t{CC_EMPTY}"
    )
}

const CC_SOURCES: [&str; 3] = [
    include_str!("../../../../../tests/fixtures/sv/consensus-review-manta.vcf.in"),
    include_str!("../../../../../tests/fixtures/sv/consensus-review-delly.vcf.in"),
    include_str!("../../../../../tests/fixtures/sv/consensus-review-cnvpytor.vcf.in"),
];

fn cc_sources() -> [String; 3] {
    let mut sources = CC_SOURCES.map(str::to_owned);
    let rows = [
        (0, 1_000_000, "m1", "DEL", 1_000_100, 100),
        (1, 1_000_900, "d1", "DEL", 1_001_000, 100),
        (0, 2_000_000, "m2", "DEL", 2_000_500, 500),
        (1, 2_000_100, "d2", "DEL", 2_000_600, 500),
        (2, 2_000_050, "c2", "DEL", 2_000_550, 500),
        (0, 3_000_000, "m3", "INV", 3_005_000, 5000),
        (0, 4_000_000, "a4", "INS", 4_000_001, 1000),
        (1, 4_000_200, "b4", "INS", 4_000_201, 600),
        (0, 6_000_000, "m6", "DEL", 6_002_000, 2000),
        (1, 6_000_050, "d6a", "DEL", 6_002_050, 2000),
        (1, 6_000_900, "d6b", "DEL", 6_001_900, 1000),
        (1, 6_000_900, "d6c", "DEL", 6_001_000, 100),
        (0, 6_000_000, "a6", "DEL", 6_000_600, 600),
        (1, 6_000_300, "b6", "DEL", 6_000_900, 600),
        (2, 6_000_700, "c6", "DEL", 6_001_300, 600),
        (0, 7_000_000, "m7", "DEL", 7_003_000, 3000),
        (1, 7_000_000, "d7", "DUP", 7_003_000, 3000),
        (0, 1000, "mA", "DEL", 2000, 1000),
        (1, 1100, "dA", "DEL", 2100, 1000),
        (0, 5000, "mB", "DEL", 6000, 1000),
        (1, 5100, "dB", "DEL", 6100, 1000),
    ];
    for (caller, pos, id, kind, end, len) in rows {
        use std::fmt::Write as _;
        // Delly writes CT=NtoN on an insertion; Manta writes no CT.
        let extra = if kind == "INS" && caller == 1 {
            ";CT=NtoN"
        } else {
            ""
        };
        writeln!(
            sources[caller],
            "chr20\t{pos}\t{id}\tN\t<{kind}>\t60\tPASS\tSVTYPE={kind};END={end};SVLEN={len}{extra}\tGT\t0/1"
        )
        .unwrap();
    }
    sources[0].push_str("chr20\t5000000\ta5\tN\tN[chr21:600000[\t60\tPASS\tSVTYPE=BND\tGT\t0/1\n");
    sources[1].push_str(concat!(
        "chr20\t3000100\td3\tN\tN]chr20:3005100]\t60\tPASS\tSVTYPE=BND\tGT\t0/1\n",
        "chr20\t5000300\tb5\tN\tN[chr21:600400[\t60\tPASS\tSVTYPE=BND\tGT\t0/1\n",
    ));
    sources
}

fn cc_text_from(records: &[&str], sources: &[&str]) -> (String, consensus_check::Counts) {
    let input = format!("{CC_HEAD}{}\n", records.join("\n"));
    let mut out = Vec::new();
    let c = consensus_check::check_text(&input, sources, &mut out).unwrap();
    (String::from_utf8(out).unwrap(), c)
}

fn cc_text(records: &[&str]) -> (String, consensus_check::Counts) {
    cc_text_from(records, &cc_sources().each_ref().map(String::as_str))
}

fn cc_records(out: &str) -> Vec<&str> {
    out.lines().filter(|l| !l.starts_with('#')).collect()
}

fn member(kind: &str, strands: &str, start: i64, end: i64, len: i64) -> Member {
    Member {
        caller: 0,
        chrom: "chr20".to_owned(),
        kind: kind.to_owned(),
        strands: strands.to_owned(),
        chrom2: "chr20".to_owned(),
        start,
        end,
        len,
        declared: len,
        id: ".".to_owned(),
        reference: "N".to_owned(),
        alt: format!("<{kind}>"),
        qual: ".".to_owned(),
        gt: "0/1".to_owned(),
        rows: 1,
    }
}

#[test]
fn two_deletions_900_bp_apart_are_not_one_event() {
    let (out, c) = cc_text(&[CC_DISJOINT]);
    // Red-first: SURVIVOR's record reads SUPP=2 for two events of one caller each.
    assert!(cc_records(&out).is_empty(), "{out}");
    assert_eq!((c.records, c.split, c.dropped, c.written()), (1, 1, 1, 0));
    let a = member("DEL", "+-", 1_000_000, 1_000_100, 100);
    let b = member("DEL", "+-", 1_000_900, 1_001_000, 100);
    assert_eq!(consensus_check::apart(&a, &b), Some(Apart::Overlap));
    // Half the longer call is enough; a base less is not.
    let c50 = member("DEL", "+-", 1_000_050, 1_000_150, 100);
    assert_eq!(consensus_check::apart(&a, &c50), None);
    let c49 = member("DEL", "+-", 1_000_051, 1_000_151, 100);
    assert_eq!(consensus_check::apart(&a, &c49), Some(Apart::Overlap));
}

#[test]
fn a_deletion_and_a_duplication_are_not_one_event() {
    let (out, c) = cc_text(&[CC_DEL_DUP]);
    assert!(cc_records(&out).is_empty(), "{out}");
    assert_eq!((c.split, c.dropped), (1, 1));
    let del = member("DEL", "+-", 7_000_000, 7_003_000, 3000);
    let dup = member("DUP", "-+", 7_000_000, 7_003_000, 3000);
    assert_eq!(consensus_check::apart(&del, &dup), Some(Apart::Type));
    let del_other_strands = member("DEL", "-+", 7_000_000, 7_003_000, 3000);
    assert_eq!(
        consensus_check::apart(&del, &del_other_strands),
        Some(Apart::Strands)
    );
    // DUP:TANDEM is a DUP.
    let tandem = member("DUP:TANDEM", "-+", 7_000_000, 7_003_000, 3000);
    assert_eq!(consensus_check::apart(&dup, &tandem), None);
}

#[test]
fn a_manta_and_a_delly_insertion_of_one_event_agree() {
    // Manta's insertion has no CT, Delly's CT=NtoN: one event, one record.
    let like = cc_ins(1000, 600);
    let (out, c) = cc_text(&[&like]);
    assert_eq!(cc_records(&out), [like.as_str()], "{out}");
    assert_eq!((c.records, c.kept, c.split, c.dropped), (1, 1, 0, 0));
}

#[test]
fn survivor_prep_drops_ct_from_insertions_only() {
    let input = format!(
        "{SV_HEAD}\
         chr20\t4000200\tins\tN\t<INS>\t60\tPASS\tPRECISE;SVTYPE=INS;END=4000201;SVLEN=600;CT=NtoN\tGT\t0/1\n\
         chr20\t5000000\tdel\tN\t<DEL>\t60\tPASS\tSVTYPE=DEL;END=5001000;CT=3to5\tGT\t0/1\n"
    );
    let (out, c) = prep_text(&input, "delly");
    assert_eq!(c.kept, 2);
    let records: Vec<&str> = out.lines().filter(|l| !l.starts_with('#')).collect();
    assert_eq!(
        records,
        [
            "chr20\t4000200\tins\tN\t<INS>\t60\tPASS\tPRECISE;SVTYPE=INS;END=4000201;SVLEN=600\tGT\t0/1",
            "chr20\t5000000\tdel\tN\t<DEL>\t60\tPASS\tSVTYPE=DEL;END=5001000;CT=3to5\tGT\t0/1",
        ]
    );
    assert_eq!(
        survivor_prep::unstranded_info("SVTYPE=INS;CT=NtoN"),
        "SVTYPE=INS"
    );
    assert_eq!(
        survivor_prep::unstranded_info("SVTYPE=DUP;CT=NtoN"),
        "SVTYPE=DUP;CT=NtoN"
    );
}

/// SURVIVOR reads a breakend without `CT` or `STRANDS` as `++`; the merge
/// itself runs in tests/test_survivor_strands.sh.
#[test]
fn survivor_prep_states_the_strands_a_record_only_implies() {
    // (ALT, INFO, what the prepared INFO is)
    let cases = [
        ("G]chr9:500]", "SVTYPE=BND", "SVTYPE=BND;STRANDS=++"),
        ("G[chr9:500[", "SVTYPE=BND", "SVTYPE=BND;STRANDS=+-"),
        ("]chr9:500]G", "SVTYPE=BND", "SVTYPE=BND;STRANDS=-+"),
        ("[chr9:500[G", "SVTYPE=BND", "SVTYPE=BND;STRANDS=--"),
        (
            "<INV>",
            "END=900;SVTYPE=INV;INV3",
            "END=900;SVTYPE=INV;INV3;STRANDS=++",
        ),
        (
            "<INV>",
            "END=900;SVTYPE=INV;INV5",
            "END=900;SVTYPE=INV;INV5;STRANDS=--",
        ),
        ("G[chr9:500[", ".", "STRANDS=+-"),
        // Stated already, not known, or without any orientation.
        ("G[chr9:500[", "SVTYPE=BND;CT=3to5", "SVTYPE=BND;CT=3to5"),
        (
            "G[chr9:500[",
            "SVTYPE=BND;STRANDS=+-:9",
            "SVTYPE=BND;STRANDS=+-:9",
        ),
        ("<INV>", "END=900;SVTYPE=INV", "END=900;SVTYPE=INV"),
        ("G.", "SVTYPE=BND", "SVTYPE=BND"),
        ("<DEL>", "END=900;SVTYPE=DEL", "END=900;SVTYPE=DEL"),
        (
            "<INS>",
            "END=101;SVTYPE=INS;SVLEN=60",
            "END=101;SVTYPE=INS;SVLEN=60",
        ),
    ];
    for (alt, info, want) in cases {
        let input = format!("{SV_HEAD}chr5\t100\tm\tG\t{alt}\t60\tPASS\t{info}\tGT\t0/1\n");
        let (out, _) = prep_text(&input, "manta");
        let got = out.lines().last().unwrap().split('\t').nth(7);
        assert_eq!(got, Some(want), "{alt} {info}");
        assert_eq!(out.matches("##INFO=<ID=STRANDS,").count(), 1, "{out}");
    }
}

#[test]
fn delly_shaped_insertions_need_a_like_size() {
    // 1,000 bp and 300 bp: SURVIVOR merged them (ends within 1 kb).
    let unlike = cc_ins(1000, 300);
    let like = cc_ins(1000, 600);
    let mut sources = cc_sources();
    sources[1] = sources[1].replace("END=4000201;SVLEN=600", "END=4000201;SVLEN=300");
    let (out, c) = cc_text_from(&[&unlike], &sources.each_ref().map(String::as_str));
    assert!(cc_records(&out).is_empty(), "{out}");
    assert_eq!((c.records, c.kept, c.split, c.dropped), (1, 0, 1, 1));
    let (out, c) = cc_text(&[&like]);
    assert_eq!(cc_records(&out), [like.as_str()], "{out}");
    assert_eq!((c.records, c.kept), (1, 1));
    let a = member("INS", "++", 4_000_000, 4_000_001, 1000);
    let half = member("INS", "++", 4_000_200, 4_000_201, 500);
    assert_eq!(consensus_check::apart(&a, &half), None);
    let under = member("INS", "++", 4_000_200, 4_000_201, 499);
    assert_eq!(consensus_check::apart(&a, &under), Some(Apart::Size));
    let far = member("INS", "++", 4_001_001, 4_001_002, 1000);
    assert_eq!(consensus_check::apart(&a, &far), Some(Apart::Distance));
    let near = member("INS", "++", 4_001_000, 4_001_001, 1000);
    assert_eq!(consensus_check::apart(&a, &near), None);
}

/// A Manta inversion junction (`INV3` or `INV5`, no CT) and a Delly one
/// (`CT`) of one inversion, as SURVIVOR merged them with `strands`.
fn cc_manta_delly_inv(manta_flag: &str, delly_ct: &str, strands: &str) -> (String, [String; 3]) {
    let record = format!(
        "chr20\t3000000\tm3\tN\t<INV>\t60\tPASS\tSUPP=2;SUPP_VEC=110;SVLEN=5000;SVTYPE=INV;SVMETHOD=SURVIVOR1.0.7;CHR2=chr20;END=3005000;CIPOS=0,100;CIEND=0,100;STRANDS={strands}\t{CC_FORMAT}\t0/1:NA:5000:0,0:{strands}:60:INV:m3:NA:NA:chr20_3000000-chr20_3005000\t0/1:NA:5000:0,0:{strands}:60:INV:d3:NA:NA:chr20_3000100-chr20_3005100\t{CC_EMPTY}"
    );
    let mut sources = cc_sources();
    sources[0] = sources[0].replace(
        "SVTYPE=INV;END=3005000;SVLEN=5000",
        &format!("SVTYPE=INV;END=3005000;SVLEN=5000;{manta_flag}"),
    );
    sources[1] = sources[1].replace(
        "chr20\t3000100\td3\tN\tN]chr20:3005100]\t60\tPASS\tSVTYPE=BND\tGT\t0/1",
        &format!(
            "chr20\t3000100\td3\tN\t<INV>\t60\tPASS\tSVTYPE=INV;END=3005100;SVLEN=5000;CT={delly_ct}\tGT\t0/1"
        ),
    );
    (record, sources)
}

#[test]
fn manta_inv5_is_a_5_to_5_junction() {
    // Manta INV5 and Delly CT=5to5: the same junction, kept.
    let (rec, sources) = cc_manta_delly_inv("INV5", "5to5", "--");
    let (out, c) = cc_text_from(&[&rec], &sources.each_ref().map(String::as_str));
    assert_eq!(cc_records(&out), [rec.as_str()], "{out}");
    assert_eq!((c.records, c.kept), (1, 1), "{out}");
    // Manta INV5 and Delly CT=3to3: the two junctions of one inversion,
    // not one junction seen twice; dropped.
    let (rec, sources) = cc_manta_delly_inv("INV5", "3to3", "++");
    let (out, c) = cc_text_from(&[&rec], &sources.each_ref().map(String::as_str));
    assert!(cc_records(&out).is_empty(), "{out}");
    assert_eq!((c.records, c.kept), (1, 0), "{out}");
    // Control: Manta INV3 and Delly CT=3to3 agree.
    let (rec, sources) = cc_manta_delly_inv("INV3", "3to3", "++");
    let (out, _) = cc_text_from(&[&rec], &sources.each_ref().map(String::as_str));
    assert_eq!(cc_records(&out), [rec.as_str()], "{out}");
}

#[test]
fn a_breakend_pair_of_an_inversion_and_a_translocation_stay() {
    // A same-contig BND matches INV. An intercontig BND matches TRA.
    let (out, c) = cc_text(&[CC_BND_INV, CC_TRA]);
    assert_eq!(cc_records(&out), [CC_BND_INV, CC_TRA]);
    assert_eq!((c.kept, c.split), (2, 0));
    let inv = member("INV", "++", 3_000_000, 3_005_000, 5000);
    let bnd = member("BND", "++", 3_000_100, 3_005_100, 5000);
    assert_eq!(consensus_check::apart(&inv, &bnd), None);
    let tra = |start: i64, chrom2: &str, end: i64| Member {
        chrom2: chrom2.to_owned(),
        len: 0,
        ..member("TRA", "+-", start, end, 0)
    };
    assert_eq!(
        consensus_check::apart(
            &tra(5_000_000, "chr21", 600_000),
            &tra(5_000_300, "chr21", 601_000)
        ),
        None
    );
    assert_eq!(
        consensus_check::apart(
            &tra(5_000_000, "chr21", 600_000),
            &tra(5_000_300, "chr21", 601_001)
        ),
        Some(Apart::Distance)
    );
    assert_eq!(
        consensus_check::apart(
            &tra(5_000_000, "chr21", 600_000),
            &tra(5_000_000, "chr22", 600_000)
        ),
        Some(Apart::Distance)
    );
}

#[test]
fn a_merge_of_one_event_is_written_as_survivor_wrote_it() {
    let (out, c) = cc_text(&[CC_AGREE]);
    assert_eq!(cc_records(&out), [CC_AGREE]);
    assert_eq!((c.records, c.kept, c.written()), (1, 1, 1));
    // The header gains one line, just above #CHROM.
    let head: Vec<&str> = out.lines().filter(|l| l.starts_with('#')).collect();
    assert_eq!(head.len(), 4, "{out}");
    assert_eq!(head[2], consensus_check::HEADER);
    // What a vote means: one inversion junction, an insertion's site and size.
    assert!(
        head[2].contains("An INV is a junction-level record")
            && head[2].contains("not on a whole reciprocal inversion")
            && head[2].contains("Insertions match on site and size, not on the inserted sequence."),
        "{}",
        head[2]
    );
    assert!(head[3].starts_with("#CHROM\t"));
    assert_eq!(
        c.to_string(),
        "1 records, 1 written; 1 one event as merged, 0 rechecked: split into 0 records of 2+ callers, 0 dropped with fewer than 2 callers left; 0 malformed records dropped, 0 unresolved member votes dropped"
    );
}

#[test]
fn a_chain_keeps_the_first_event_and_recomputes_its_coordinates() {
    let (out, c) = cc_text(&[CC_CHAIN]);
    // a6 and b6 overlap by half; c6 overlaps b6 but shares no base with a6,
    // so it is an event of its own, of one caller, and is dropped.
    let want = format!(
        "chr20\t6000000\ta6\tN\t<DEL>\t60\tPASS\tSUPP=2;SUPP_VEC=110;SVLEN=-600;SVTYPE=DEL;SVMETHOD=SURVIVOR1.0.7;CHR2=chr20;END=6000600;CIPOS=0,300;CIEND=0,300;STRANDS=+-\t{CC_FORMAT}\t0/1:NA:600:.,.:+-:60:DEL:a6:N:NA:chr20_6000000-chr20_6000600\t0/1:NA:600:.,.:+-:60:DEL:b6:N:NA:chr20_6000300-chr20_6000900\t{CC_EMPTY}"
    );
    assert_eq!(cc_records(&out), [want.as_str()]);
    assert_eq!((c.split, c.from_split, c.dropped), (1, 1, 0));
}

#[test]
fn a_caller_keeps_only_its_calls_of_the_event() {
    // Delly's second call (100 bp inside Manta's 2 kb) is not the event.
    let rec = CC_TWO_FROM_ONE.replace("chr20_6000900-chr20_6001900", "chr20_6000900-chr20_6001000");
    let (out, c) = cc_text(&[&rec]);
    let want = format!(
        "chr20\t6000000\tm6\tN\t<DEL>\t60\tPASS\tSUPP=2;SUPP_VEC=110;SVLEN=-2000;SVTYPE=DEL;SVMETHOD=SURVIVOR1.0.7;CHR2=chr20;END=6002000;CIPOS=0,50;CIEND=0,50;STRANDS=+-\t{CC_FORMAT}\t0/1:NA:2000:.,.:+-:60:DEL:m6:N:NA:chr20_6000000-chr20_6002000\t0/1:NA:2000:.,.:+-:60:DEL:d6a:N:NA:chr20_6000050-chr20_6002050\t{CC_EMPTY}"
    );
    assert_eq!(cc_records(&out), [want.as_str()]);
    assert_eq!((c.split, c.from_split), (1, 1));
}

#[test]
fn a_split_record_takes_svlen_from_the_member_that_gives_its_alleles() {
    // Manta's 2,000 bp deletion and Delly's 2,400 bp one are one event;
    // Delly's 100 bp call inside them is not. The record keeps Manta's
    // POS and END, so its SVLEN is Manta's -2000, not the mean -2200.
    let rec = CC_TWO_FROM_ONE
        .replace("chr20_6000900-chr20_6001900", "chr20_6000900-chr20_6001000")
        .replace("chr20_6000050-chr20_6002050", "chr20_6000050-chr20_6002450");
    let mut sources = cc_sources();
    sources[1] = sources[1].replace(
        "6000050\td6a\tN\t<DEL>\t60\tPASS\tSVTYPE=DEL;END=6002050;SVLEN=2000",
        "6000050\td6a\tN\t<DEL>\t60\tPASS\tSVTYPE=DEL;END=6002450;SVLEN=2400",
    );
    let (out, c) = cc_text_from(&[&rec], &sources.each_ref().map(String::as_str));
    let records = cc_records(&out);
    assert_eq!(records.len(), 1, "{out}");
    assert_eq!((c.split, c.from_split), (1, 1), "{out}");
    let r = records[0];
    assert!(r.starts_with("chr20\t6000000\tm6\t"), "{r}");
    assert!(
        r.contains(";SVLEN=-2000;") && r.contains(";END=6002000;"),
        "{r}"
    );
    assert!(r.contains("DEL:d6a:"), "both callers are kept: {r}");
}

#[test]
fn a_split_record_keeps_the_svlen_its_member_declares() {
    // CNVpytor writes a deletion of 1001-2000 as SVLEN=-1000, one more than
    // END - POS. Here Manta's call declares -2001 for 6000000-6002000; the
    // record keeps Manta's POS and END, so its SVLEN is that -2001, not the
    // span -2000.
    let rec = CC_TWO_FROM_ONE
        .replace("chr20_6000900-chr20_6001900", "chr20_6000900-chr20_6001000")
        .replace("chr20_6000050-chr20_6002050", "chr20_6000050-chr20_6002450");
    let mut sources = cc_sources();
    sources[0] = sources[0].replace(
        "6000000\tm6\tN\t<DEL>\t60\tPASS\tSVTYPE=DEL;END=6002000;SVLEN=2000",
        "6000000\tm6\tN\t<DEL>\t60\tPASS\tSVTYPE=DEL;END=6002000;SVLEN=-2001",
    );
    sources[1] = sources[1].replace(
        "6000050\td6a\tN\t<DEL>\t60\tPASS\tSVTYPE=DEL;END=6002050;SVLEN=2000",
        "6000050\td6a\tN\t<DEL>\t60\tPASS\tSVTYPE=DEL;END=6002450;SVLEN=2400",
    );
    let (out, c) = cc_text_from(&[&rec], &sources.each_ref().map(String::as_str));
    let records = cc_records(&out);
    assert_eq!(records.len(), 1, "{out}");
    assert_eq!((c.split, c.from_split), (1, 1), "{out}");
    let r = records[0];
    assert!(r.starts_with("chr20\t6000000\tm6\t"), "{r}");
    assert!(
        r.contains(";SVLEN=-2001;") && r.contains(";END=6002000;"),
        "{r}"
    );
}

#[test]
fn two_events_in_one_record_become_two_records() {
    let rec = format!(
        "chr20\t1000\tdB\tN\t<DEL>\t60\tPASS\tSUPP=2;SUPP_VEC=110;SVLEN=-1000;SVTYPE=DEL;SVMETHOD=SURVIVOR1.0.7;CHR2=chr20;END=2000;CIPOS=0,4000;CIEND=0,4000;STRANDS=+-\t{CC_FORMAT}\t0/1:NA:1000:0,0:+-:60,60:DEL,DEL:mB:NA:NA:chr20_1000-chr20_2000,chr20_5000-chr20_6000\t0/1:NA:1000:0,0:+-:60,60:DEL,DEL:dB:NA:NA:chr20_1100-chr20_2100,chr20_5100-chr20_6100\t{CC_EMPTY}"
    );
    let (out, c) = cc_text(&[&rec]);
    let first = format!(
        "chr20\t1000\tmA\tN\t<DEL>\t60\tPASS\tSUPP=2;SUPP_VEC=110;SVLEN=-1000;SVTYPE=DEL;SVMETHOD=SURVIVOR1.0.7;CHR2=chr20;END=2000;CIPOS=0,100;CIEND=0,100;STRANDS=+-\t{CC_FORMAT}\t0/1:NA:1000:.,.:+-:60:DEL:mA:N:NA:chr20_1000-chr20_2000\t0/1:NA:1000:.,.:+-:60:DEL:dA:N:NA:chr20_1100-chr20_2100\t{CC_EMPTY}"
    );
    let second = format!(
        "chr20\t5000\tmB\tN\t<DEL>\t60\tPASS\tSUPP=2;SUPP_VEC=110;SVLEN=-1000;SVTYPE=DEL;SVMETHOD=SURVIVOR1.0.7;CHR2=chr20;END=6000;CIPOS=0,100;CIEND=0,100;STRANDS=+-\t{CC_FORMAT}\t0/1:NA:1000:.,.:+-:60:DEL:mB:N:NA:chr20_5000-chr20_6000\t0/1:NA:1000:.,.:+-:60:DEL:dB:N:NA:chr20_5100-chr20_6100\t{CC_EMPTY}"
    );
    assert_eq!(cc_records(&out), [first.as_str(), second.as_str()]);
    assert_eq!((c.split, c.from_split, c.written()), (1, 2, 2));
}

#[test]
fn malformed_records_and_unresolved_votes_are_dropped() {
    let no_co = CC_DISJOINT.replace(":AAL:CO\t", ":AAL\t");
    let short_vec = CC_DISJOINT.replace("SUPP_VEC=110", "SUPP_VEC=11");
    let other_contig =
        CC_DISJOINT.replace("chr20_1000000-chr20_1000100", "chr2_1000000-chr2_1000100");
    let (out, c) = cc_text(&[&no_co, &short_vec, &other_contig]);
    assert!(cc_records(&out).is_empty(), "{out}");
    assert_eq!((c.unread, c.unresolved, c.written()), (2, 1, 0));
}

#[test]
fn consensus_check_cli_writes_the_file_and_refuses_bad_input() {
    let d = scratch("svcc");
    let mut paths = String::new();
    for (i, text) in cc_sources().iter().enumerate() {
        paths.push_str(&put(&d, &format!("caller-{i}.vcf"), text));
        paths.push('\n');
    }
    let list = put(&d, "callers.txt", &paths);
    let input = put(
        &d,
        "merged.vcf",
        &format!("{CC_HEAD}{CC_DISJOINT}\n{CC_AGREE}\n"),
    );
    let out = d.join("checked.vcf").to_string_lossy().into_owned();
    let run = |a: &[&str]| {
        let argv: Vec<String> = a.iter().map(|s| (*s).to_owned()).collect();
        let (mut o, mut e) = (Vec::new(), Vec::new());
        let code = consensus_check::cli(&argv, &mut o, &mut e);
        (
            code,
            String::from_utf8(o).unwrap(),
            String::from_utf8(e).unwrap(),
        )
    };
    let (code, _, err) = run(&["--callers", &list, &input, &out]);
    assert_eq!(code, 0, "{err}");
    assert_eq!(ids(&std::fs::read_to_string(&out).unwrap()), ["d2"]);
    assert_eq!(
        err,
        "og sv consensus-check: 2 records, 1 written; 1 one event as merged, 1 rechecked: split into 0 records of 2+ callers, 1 dropped with fewer than 2 callers left; 0 malformed records dropped, 0 unresolved member votes dropped\n"
    );
    let (code, stdout, _) = run(&["--callers", &list, &input, "-"]);
    assert_eq!((code, ids(&stdout)), (0, vec!["d2".to_owned()]));
    let (code, _, err) = run(&[
        "--callers",
        &list,
        &d.join("none.vcf").to_string_lossy(),
        &out,
    ]);
    assert!(code == 1 && err.starts_with("ERROR: cannot read "), "{err}");
    let (code, stdout, _) = run(&["--help"]);
    assert!(code == 0 && stdout.starts_with("usage: og sv consensus-check"));
    assert_eq!(run(&[&input]).0, 2);
    assert_eq!(run(&["--og-scaffold-probe"]).0, 2);
    std::fs::remove_dir_all(d).unwrap();
}

const CC_REVIEW: &str =
    include_str!("../../../../../tests/fixtures/sv/consensus-review-pinned.vcf.in");

fn cc_review(pos: i64) -> &'static str {
    cc_records(CC_REVIEW)
        .into_iter()
        .find(|line| {
            let found = line.split('\t').nth(1).unwrap().parse::<i64>().unwrap();
            found / 1_000_000 == pos
        })
        .unwrap()
}

#[test]
fn cc_review_member_lengths() {
    let (out, _) = cc_text(&[cc_review(1)]);
    let records = cc_records(&out);
    assert_eq!(records.len(), 1, "{out}");
    assert!(records[0].starts_with("chr20\t1000200\tsmall\t"), "{out}");
    assert!(records[0].contains("SVLEN=300"), "{out}");
}

#[test]
fn cc_review_member_strands() {
    let (out, _) = cc_text(&[cc_review(2)]);
    assert!(cc_records(&out).is_empty(), "{out}");
}

#[test]
fn cc_review_second_contig() {
    let (out, _) = cc_text(&[cc_review(3)]);
    assert!(cc_records(&out).is_empty(), "{out}");
}

#[test]
fn cc_review_choose_distinct_callers() {
    let (out, _) = cc_text(&[cc_review(4)]);
    let records = cc_records(&out);
    assert_eq!(records.len(), 1, "{out}");
    assert!(records[0].starts_with("chr20\t4000250\tmiddle\t"), "{out}");
    assert!(records[0].contains("SUPP=2;SUPP_VEC=110"), "{out}");
}

#[test]
fn cc_review_support_uses_only_kept_ids() {
    let (out, _) = cc_text(&[cc_review(5)]);
    assert!(!out.contains("discard"), "{out}");
    let d = scratch("cc-postfilter");
    let body = [
        c45_row("discard", 5_000_000, 5_000_100, "DEL", "manta", "GT", "0/1"),
        c45_row("memberD", 5_000_055, 5_001_050, "DEL", "delly", "GT", "0/1"),
    ]
    .concat();
    let rows = postfilter_rows(&d, &body, Some(put(&d, "checked.vcf", &out)));
    assert_eq!(rows[0]["Support"], "");
    assert_eq!(rows[1]["Support"], "2");
    assert_eq!(rows[1]["Support_callers"], "manta,delly");
    std::fs::remove_dir_all(d).unwrap();
}

#[test]
fn cc_review_inv_and_explicit_tra() {
    let (out, counts) = cc_text(&[cc_review(6)]);
    assert!(cc_records(&out).is_empty(), "{out}");
    assert_eq!((counts.unresolved, counts.dropped), (0, 1));
}

#[test]
fn cc_review_split_tra_keeps_source_mate_and_qual() {
    let (out, _) = cc_text(&[cc_review(7)]);
    let records = cc_records(&out);
    assert_eq!(records.len(), 1, "{out}");
    assert!(
        records[0].starts_with("chr20\t7000000\tkept-bnd\tN\tN]chr21:7005000]\t55\t"),
        "{out}"
    );
    assert!(
        records[0].contains("SUPP=2;SUPP_VEC=110;SVLEN=0;SVTYPE=TRA"),
        "{out}"
    );
}

#[test]
fn cc_review_malformed_votes() {
    let good = cc_review(8);
    let no_length = good.replacen(":300:", ":.:", 1);
    let zero_support = good.replace("SUPP=2;", "SUPP=0;");
    let wrong_support = good.replace("SUPP=2;", "SUPP=3;");
    let (out, _) = cc_text(&[good, &no_length, &zero_support, &wrong_support]);
    assert_eq!(cc_records(&out), [good], "{out}");
}

#[test]
fn cc_ambiguous_join_drops_only_that_members_vote() {
    let mut sources = cc_sources();
    sources[0].push_str(
        "chr20\t2000000\tduplicate\tN\t<DEL>\t80\tPASS\tSVTYPE=DEL;END=2000500;SVLEN=-400\tGT\t0/1\n",
    );
    let (out, counts) = cc_text_from(&[CC_AGREE], &sources.each_ref().map(String::as_str));
    assert_eq!((counts.unresolved, counts.written()), (1, 1));
    assert!(out.contains("SUPP=2;SUPP_VEC=011"), "{out}");
    assert!(!out.contains("duplicate"), "{out}");
}

/// Step 22 on Manta's one deletion and `rows` of Delly, as the pinned merge
/// writes it: one CO entry for each of Delly's rows.
fn cc_repeat(rows: &[&str]) -> (String, consensus_check::Counts) {
    let sources = [
        format!("{CC_REPEAT_HEAD}manta\n{CC_REPEAT_MANTA}\n"),
        format!("{CC_REPEAT_HEAD}delly\n{}\n", rows.join("\n")),
        format!("{CC_REPEAT_HEAD}cnvpytor\n"),
    ];
    let list = |s: &str| vec![s; rows.len()].join(",");
    let record = format!(
        "chr20\t2000100\td2\tN\t<DEL>\t60\tPASS\tSUPP=2;SUPP_VEC=110;SVLEN=-500;SVTYPE=DEL;SVMETHOD=SURVIVOR1.0.7;CHR2=chr20;END=2000600;CIPOS=-100,0;CIEND=-100,0;STRANDS=+-\t{CC_FORMAT}\t0/1:NA:500:0,0:+-:60:DEL:m2:NA:NA:chr20_2000000-chr20_2000500\t0/1:NA:500:0,0:+-:{}:{}:d2:NA:NA:{}\t{CC_EMPTY}",
        list("60"),
        list("DEL"),
        list("chr20_2000100-chr20_2000600"),
    );
    cc_text_from(&[&record], &sources.each_ref().map(String::as_str))
}
const CC_REPEAT_HEAD: &str =
    "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t";
const CC_REPEAT_MANTA: &str =
    "chr20\t2000000\tm2\tN\t<DEL>\t60\tPASS\tSVTYPE=DEL;END=2000500;SVLEN=-500\tGT\t0/1";
const CC_REPEAT_ROW: &str =
    "chr20\t2000100\td2\tN\t<DEL>\t60\tPASS\tSVTYPE=DEL;END=2000600;SVLEN=-500\tGT\t0/1";

/// The one record of `out`, as (ID, REF, ALT, Delly's column).
fn cc_repeat_vote(rows: &[&str]) -> [String; 4] {
    let (out, counts) = cc_repeat(rows);
    let records = cc_records(&out);
    assert_eq!(records.len(), 1, "{rows:?}\n{out}");
    assert_eq!((counts.unresolved, counts.written()), (0, 1), "{rows:?}");
    let f: Vec<_> = records[0].split('\t').collect();
    assert!(f[7].starts_with("SUPP=2;SUPP_VEC=110;"), "{out}");
    assert_eq!(f[10].matches("chr20_2000100-").count(), 1, "{out}");
    [f[2], f[3], f[4], f[10]].map(str::to_owned)
}

#[test]
fn cc_repeated_rows_of_one_caller_are_one_vote() {
    // Red before: the second row cancelled the first, and the event of two
    // callers was gone from the consensus.
    let once = cc_repeat_vote(&[CC_REPEAT_ROW]);
    for n in [2, 3] {
        let repeated = cc_repeat_vote(&vec![CC_REPEAT_ROW; n]);
        assert_eq!(
            repeated[3],
            "0/1:NA:500:.,.:+-:60:DEL:d2:N:NA:chr20_2000100-chr20_2000600"
        );
        assert_eq!(repeated[1..3], once[1..3]);
    }
}

#[test]
fn cc_a_repeat_is_not_a_second_caller() {
    // Without Manta's row the record holds Delly's call alone, twice.
    let sources = [
        format!("{CC_REPEAT_HEAD}manta\n"),
        format!("{CC_REPEAT_HEAD}delly\n{CC_REPEAT_ROW}\n{CC_REPEAT_ROW}\n"),
        format!("{CC_REPEAT_HEAD}cnvpytor\n"),
    ];
    let both = "chr20_2000100-chr20_2000600,chr20_2000100-chr20_2000600";
    let record = format!(
        "chr20\t2000100\td2\tN\t<DEL>\t60\tPASS\tSUPP=2;SUPP_VEC=110;SVLEN=-500;SVTYPE=DEL;CHR2=chr20;END=2000600;STRANDS=+-\t{CC_FORMAT}\t0/1:NA:500:0,0:+-:60:DEL:m2:NA:NA:chr20_2000000-chr20_2000500\t0/1:NA:500:0,0:+-:60,60:DEL,DEL:d2:NA:NA:{both}\t{CC_EMPTY}"
    );
    let (out, counts) = cc_text_from(&[&record], &sources.each_ref().map(String::as_str));
    assert!(cc_records(&out).is_empty(), "{out}");
    assert_eq!((counts.unresolved, counts.dropped), (1, 1));
}

#[test]
fn cc_rows_that_disagree_stay_ambiguous() {
    let no_vote = |rows: &[&str]| {
        let (out, counts) = cc_repeat(rows);
        assert!(cc_records(&out).is_empty(), "{rows:?}\n{out}");
        assert_eq!(counts.unresolved, rows.len(), "{rows:?}");
    };
    let unlike = [
        // The orientation, the declared length, the second contig, and a
        // row no vote can be read from.
        CC_REPEAT_ROW.replace("SVLEN=-500", "SVLEN=-500;STRANDS=++"),
        CC_REPEAT_ROW.replace("SVLEN=-500", "SVLEN=-499"),
        CC_REPEAT_ROW.replace("SVLEN=-500", "SVLEN=-500;CHR2=chr21"),
        CC_REPEAT_ROW.replace("SVLEN=-500", "SVLEN=-500;CT=unknown"),
    ];
    for other in &unlike {
        let (a, b) = (CC_REPEAT_ROW, other.as_str());
        for rows in [&[a, b][..], &[b, a], &[a, a, b], &[a, b, a], &[b, a, a]] {
            no_vote(rows);
        }
    }
}

#[test]
fn cc_another_start_end_or_type_is_another_call() {
    // These have their own key, so they cannot touch the first row's vote.
    for other in [
        CC_REPEAT_ROW.replace("\t2000100\t", "\t2000101\t"),
        CC_REPEAT_ROW.replace("END=2000600", "END=2000601"),
        CC_REPEAT_ROW.replace("DEL", "DUP"),
    ] {
        let sources = [
            format!("{CC_REPEAT_HEAD}manta\n{CC_REPEAT_MANTA}\n"),
            format!("{CC_REPEAT_HEAD}delly\n{CC_REPEAT_ROW}\n{other}\n"),
            format!("{CC_REPEAT_HEAD}cnvpytor\n"),
        ];
        let record = format!(
            "chr20\t2000100\td2\tN\t<DEL>\t60\tPASS\tSUPP=2;SUPP_VEC=110;SVLEN=-500;SVTYPE=DEL;CHR2=chr20;END=2000600;STRANDS=+-\t{CC_FORMAT}\t0/1:NA:500:0,0:+-:60:DEL:m2:NA:NA:chr20_2000000-chr20_2000500\t0/1:NA:500:0,0:+-:60:DEL:d2:NA:NA:chr20_2000100-chr20_2000600\t{CC_EMPTY}"
        );
        let (out, _) = cc_text_from(&[&record], &sources.each_ref().map(String::as_str));
        assert_eq!(cc_records(&out), [record.as_str()], "{other}");
    }
}

#[test]
fn cc_insertions_and_translocations_repeat_by_the_same_rule() {
    let run = |manta: &str, delly: &[&str], co: [&str; 2], kind: &str| {
        let sources = [
            format!("{CC_REPEAT_HEAD}manta\n{manta}\n"),
            format!("{CC_REPEAT_HEAD}delly\n{}\n", delly.join("\n")),
            format!("{CC_REPEAT_HEAD}cnvpytor\n"),
        ];
        let record = format!(
            "chr20\t100\tx\tN\t<{kind}>\t60\tPASS\tSUPP=2;SUPP_VEC=110;SVTYPE={kind};CHR2=chr20;END=101\t{CC_FORMAT}\t0/1:NA:300:0,0:+-:60:{kind}:m:NA:NA:{}\t0/1:NA:300:0,0:+-:60,60:{kind},{kind}:d:NA:NA:{},{}\t{CC_EMPTY}",
            co[0], co[1], co[1]
        );
        cc_text_from(&[&record], &sources.each_ref().map(String::as_str))
            .1
            .written()
    };
    let ins = |len: u32| {
        format!("chr20\t100\td\tN\t<INS>\t60\tPASS\tSVTYPE=INS;END=101;SVLEN={len}\tGT\t0/1")
    };
    let co = ["chr20_100-chr20_101"; 2];
    assert_eq!(run(&ins(300), &[&ins(300), &ins(300)], co, "INS"), 1);
    assert_eq!(run(&ins(300), &[&ins(300), &ins(301)], co, "INS"), 0);
    let tra =
        |mate: &str| format!("chr20\t100\td\tN\tN[{mate}:900[\t60\tPASS\tSVTYPE=BND\tGT\t0/1");
    let co = ["chr20_100-chr21_900"; 2];
    let (a, b) = (tra("chr21"), tra("chr22"));
    assert_eq!(run(&a, &[&a, &a], co, "TRA"), 1);
    assert_eq!(run(&a, &[&a, &b], co, "TRA"), 0);
    assert_eq!(run(&a, &[&b, &a], co, "TRA"), 0);
}

#[test]
fn cc_repeats_that_differ_in_other_fields_give_one_answer_in_any_order() {
    let row = |id: &str, reference: &str, alt: &str, qual: &str, gt: &str| {
        format!(
            "chr20\t2000100\t{id}\t{reference}\t{alt}\t{qual}\tPASS\tSVTYPE=DEL;END=2000600;SVLEN=-500\tGT\t{gt}"
        )
    };
    let bases = format!("A{}", "C".repeat(500));
    // rows, then ID, QUAL and GT of the one vote.
    let cases = [
        // Two genotypes: open, also when a third row sides with one.
        (
            [
                row("a", "N", "<DEL>", "30", "0/1"),
                row("a", "N", "<DEL>", "30", "1/1"),
                row("a", "N", "<DEL>", "30", "1/1"),
            ],
            "a",
            "30",
            "./.",
        ),
        (
            [
                row("a", "N", "<DEL>", "30", "./."),
                row("a", "N", "<DEL>", "30", "0/1"),
                row("a", "N", "<DEL>", "30", "0/1"),
            ],
            "a",
            "30",
            "./.",
        ),
        // The higher QUAL gives the ID, as a number and not as text.
        (
            [
                row("a", "N", "<DEL>", "90", "0/1"),
                row("b", "N", "<DEL>", "100", "0/1"),
                row("c", "N", "<DEL>", ".", "0/1"),
            ],
            "b",
            "100",
            "0/1",
        ),
        // A stated allele goes before a symbolic one.
        (
            [
                row("a", "N", "<DEL>", "90", "0/1"),
                row("b", &bases, "A", "10", "0/1"),
                row("c", "N", "<DEL>", "99", "0/1"),
            ],
            "b",
            "10",
            "0/1",
        ),
        // Nothing else to choose by: the first ID as text.
        (
            [
                row("c", "N", "<DEL>", "30", "0/1"),
                row("b", "N", "<DEL>", "30", "0/1"),
                row("a", "N", "<DEL>", "30", "0/1"),
            ],
            "a",
            "30",
            "0/1",
        ),
    ];
    for (rows, id, qual, gt) in &cases {
        let mut seen = std::collections::HashSet::new();
        for [i, j, k] in [
            [0, 1, 2],
            [0, 2, 1],
            [1, 0, 2],
            [1, 2, 0],
            [2, 0, 1],
            [2, 1, 0],
        ] {
            seen.insert(cc_repeat_vote(&[&rows[i], &rows[j], &rows[k]]));
        }
        assert_eq!(seen.len(), 1, "{seen:?}");
        let vote = seen.into_iter().next().unwrap();
        let column: Vec<_> = vote[3].split(':').collect();
        assert_eq!(
            (column[0], column[5], column[7]),
            (*gt, *qual, *id),
            "{vote:?}"
        );
    }
}

#[test]
fn cc_a_repeat_the_merge_lists_once_does_not_keep_one_rows_genotype() {
    let sources = [
        format!("{CC_REPEAT_HEAD}manta\n{CC_REPEAT_MANTA}\n"),
        format!(
            "{CC_REPEAT_HEAD}delly\n{CC_REPEAT_ROW}\n{}\n",
            CC_REPEAT_ROW.replace("0/1", "1/1")
        ),
        format!("{CC_REPEAT_HEAD}cnvpytor\n"),
    ];
    let record = format!(
        "chr20\t2000100\td2\tN\t<DEL>\t60\tPASS\tSUPP=2;SUPP_VEC=110;SVLEN=-500;SVTYPE=DEL;CHR2=chr20;END=2000600;STRANDS=+-\t{CC_FORMAT}\t0/1:NA:500:0,0:+-:60:DEL:m2:NA:NA:chr20_2000000-chr20_2000500\t1/1:NA:500:0,0:+-:60:DEL:d2:NA:NA:chr20_2000100-chr20_2000600\t{CC_EMPTY}"
    );
    let (out, counts) = cc_text_from(&[&record], &sources.each_ref().map(String::as_str));
    assert_eq!((counts.unresolved, counts.written()), (0, 1));
    assert!(out.contains("\t./.:NA:500:.,.:+-:60:DEL:d2:"), "{out}");
}

#[test]
fn cc_more_entries_than_rows_do_not_vote_unseen() {
    // SURVIVOR names Delly's one row twice: the second entry has no row.
    let sources = [
        format!("{CC_REPEAT_HEAD}manta\n{CC_REPEAT_MANTA}\n"),
        format!("{CC_REPEAT_HEAD}delly\n{CC_REPEAT_ROW}\n"),
        format!("{CC_REPEAT_HEAD}cnvpytor\n"),
    ];
    let co = "chr20_2000100-chr20_2000600";
    let record = format!(
        "chr20\t2000100\td2\tN\t<DEL>\t60\tPASS\tSUPP=2;SUPP_VEC=110;SVLEN=-500;SVTYPE=DEL;CHR2=chr20;END=2000600;STRANDS=+-\t{CC_FORMAT}\t0/1:NA:500:0,0:+-:60:DEL:m2:NA:NA:chr20_2000000-chr20_2000500\t0/1:NA:500:0,0:+-:60,60:DEL,DEL:d2:NA:NA:{co},{co}\t{CC_EMPTY}"
    );
    let (out, counts) = cc_text_from(&[&record], &sources.each_ref().map(String::as_str));
    assert_eq!((counts.unresolved, counts.written()), (1, 1), "{out}");
}

#[test]
fn cc_unstated_insertion_length_does_not_vote() {
    let mut sources = cc_sources();
    sources[0] = sources[0].replace("END=8000001;SVLEN=300\t", "END=8000001\t");
    let (out, counts) = cc_text_from(&[cc_review(8)], &sources.each_ref().map(String::as_str));
    assert!(cc_records(&out).is_empty(), "{out}");
    assert_eq!((counts.unresolved, counts.written()), (1, 0));
}

#[test]
fn cc_split_tra_uses_a_retained_bracketed_alt() {
    let sources = [
        include_str!("../../../../../tests/fixtures/sv/consensus-tra-manta.vcf.in"),
        include_str!("../../../../../tests/fixtures/sv/consensus-tra-delly.vcf.in"),
        include_str!("../../../../../tests/fixtures/sv/consensus-tra-cnvpytor.vcf.in"),
    ];
    let input = include_str!("../../../../../tests/fixtures/sv/consensus-tra-pinned.vcf.in");
    let mut out = Vec::new();
    let counts = consensus_check::check_text(input, &sources, &mut out).unwrap();
    let output = String::from_utf8(out).unwrap();
    let records = cc_records(&output);
    assert_eq!((counts.unresolved, counts.from_split), (0, 1));
    assert!(
        records[0].starts_with("chr20\t7000700\tkept-bndD\tN\tN]chr21:7005700]\t55\t"),
        "{output}"
    );
    assert!(records[0].contains("SUPP=2;SUPP_VEC=110"), "{output}");
}

#[test]
fn cc_split_id_uses_the_first_named_retained_call() {
    let (out, _) = cc_text(&[cc_review(5)]);
    let records = cc_records(&out);
    assert_eq!(records.len(), 1, "{out}");
    assert!(records[0].starts_with("chr20\t5000050\tmemberD\t"), "{out}");
}

#[test]
fn cc_wide_cluster_bounds_the_group_search() {
    use std::fmt::Write as _;
    use std::time::{Duration, Instant};

    // Four columns of pairwise-compatible deletions. The fifth has no
    // compatible call, so the exact search cannot stop at a full group.
    let mut merged = String::from(
        "##fileformat=VCFv4.1\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\tD\tE\nchr20\t10000\t.\tN\t<DEL>\t.\tPASS\tSUPP=5;SUPP_VEC=11111\tTY:CO",
    );
    let mut sources = Vec::new();
    for name in ["A", "B", "C", "D", "E"] {
        let kind = if name == "E" { "DUP" } else { "DEL" };
        let mut source = format!(
            "##fileformat=VCFv4.1\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{name}\n"
        );
        let mut coords = Vec::new();
        for offset in 0..24 {
            let start = 10_000 + offset;
            let end = start + 2_000;
            writeln!(
                source,
                "chr20\t{start}\t{name}{offset}\tN\t<{kind}>\t.\tPASS\tSVTYPE={kind};END={end}\tGT\t0/1"
            )
            .unwrap();
            coords.push(format!("chr20_{start}-chr20_{end}"));
        }
        write!(
            merged,
            "\t{}{kind}:{}",
            format!("{kind},").repeat(23),
            coords.join(",")
        )
        .unwrap();
        sources.push(source);
    }
    merged.push('\n');
    let sources: Vec<_> = sources.iter().map(String::as_str).collect();

    let mut out = Vec::new();
    let start = Instant::now();
    let counts = consensus_check::check_text(&merged, &sources, &mut out).unwrap();
    let elapsed = start.elapsed();
    assert!(
        elapsed < Duration::from_secs(3),
        "wide cluster took {elapsed:?}"
    );
    let out = String::from_utf8(out).unwrap();
    assert_eq!((counts.unresolved, counts.from_split), (0, 24));
    for (offset, record) in cc_records(&out).into_iter().enumerate() {
        assert!(record.starts_with(&format!("chr20\t{}\tB{offset}\t", 10_000 + offset)));
        assert!(record.contains("SUPP=4;SUPP_VEC=11110"));
    }
    assert!(
        counts
            .to_string()
            .ends_with("clusters using greedy grouping: 1")
    );
}

fn cc_pinned_end_records(range: std::ops::Range<usize>) {
    let sources = [
        include_str!("../../../../../tests/fixtures/sv/consensus-ends-manta.vcf.in"),
        include_str!("../../../../../tests/fixtures/sv/consensus-ends-cnvpytor.vcf.in"),
        include_str!("../../../../../tests/fixtures/sv/consensus-ends-sniffles2.vcf.in"),
    ];
    let capture = include_str!("../../../../../tests/fixtures/sv/consensus-ends-pinned.vcf.in");
    let expected = &cc_records(capture)[range];
    let header: Vec<_> = capture
        .lines()
        .take_while(|line| line.starts_with('#'))
        .collect();
    let input = format!("{}\n{}\n", header.join("\n"), expected.join("\n"));
    let mut out = Vec::new();
    let counts = consensus_check::check_text(&input, &sources, &mut out).unwrap();
    assert_eq!((counts.unresolved, counts.kept), (0, expected.len()));
    assert_eq!(cc_records(&String::from_utf8(out).unwrap()), expected);
}

#[test]
fn cc_pinned_end_joins_a_cnvpytor_deletion() {
    cc_pinned_end_records(0..1);
}

#[test]
fn cc_pinned_end_joins_a_manta_sniffles2_insertion() {
    cc_pinned_end_records(1..2);
}

#[test]
fn cc_pinned_end_uses_the_merge_parsers_length_rules() {
    cc_pinned_end_records(2..8);
}

#[test]
fn cc_pinned_end_uses_the_last_end() {
    cc_pinned_end_records(8..9);
}

#[test]
fn cc_pinned_end_treats_minus_one_as_missing() {
    cc_pinned_end_records(9..10);
}

#[cfg(unix)]
#[test]
fn survivor_prep_does_not_follow_part_symlink() {
    let d = std::env::temp_dir().join(format!("og-sp-sym-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    let invcf = d.join("in.vcf");
    let outvcf = d.join("out.vcf");
    let victim = d.join("victim.txt");
    std::fs::write(
        &invcf,
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\nchr1\t1000\tid1\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=2000;SVLEN=-1000\tGT\t0/1\n",
    )
    .unwrap();
    std::fs::write(&victim, "keep").unwrap();
    std::os::unix::fs::symlink(&victim, d.join("out.vcf.part")).unwrap();
    let (mut out, mut err) = (Vec::new(), Vec::new());
    let code = super::survivor_prep::cli(
        &[
            "--caller".into(),
            "manta".into(),
            invcf.to_string_lossy().into_owned(),
            outvcf.to_string_lossy().into_owned(),
        ],
        &mut out,
        &mut err,
    );
    let victim_after = std::fs::read_to_string(&victim).unwrap();
    let is_sym = std::fs::symlink_metadata(&outvcf)
        .unwrap()
        .file_type()
        .is_symlink();
    let _ = std::fs::remove_dir_all(&d);
    assert_eq!(code, 0, "stderr: {}", String::from_utf8_lossy(&err));
    assert_eq!(victim_after, "keep");
    assert!(!is_sym, "output must be a regular file, not a symlink");
}

#[cfg(unix)]
#[test]
fn consensus_check_does_not_follow_part_symlink() {
    let d = std::env::temp_dir().join(format!("og-cc-sym-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    let a = d.join("a.vcf");
    let b = d.join("b.vcf");
    let list = d.join("callers.txt");
    let merged = d.join("merged.vcf");
    let outvcf = d.join("out.vcf");
    let victim = d.join("victim.txt");
    std::fs::write(
        &a,
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tmanta\nchr1\t1000\tmanta:1\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=2000;SVLEN=-1000\tGT\t0/1\n",
    )
    .unwrap();
    std::fs::write(
        &b,
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tdelly\nchr1\t1000\tdelly:1\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=2000;SVLEN=-1000\tGT\t0/1\n",
    )
    .unwrap();
    std::fs::write(&list, format!("{}\n{}\n", a.display(), b.display())).unwrap();
    std::fs::write(
        &merged,
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tmanta\tdelly\nchr1\t1000\tmanta:1\tN\t<DEL>\t.\tPASS\tSUPP=2;SUPP_VEC=11;SVTYPE=DEL;END=2000;SVLEN=-1000\tGT:ID\t0/1:manta:1\t0/1:delly:1\n",
    )
    .unwrap();
    std::fs::write(&victim, "keep").unwrap();
    std::os::unix::fs::symlink(&victim, d.join("out.vcf.part")).unwrap();
    let (mut out, mut err) = (Vec::new(), Vec::new());
    let code = super::consensus_check::cli(
        &[
            "--callers".into(),
            list.to_string_lossy().into_owned(),
            merged.to_string_lossy().into_owned(),
            outvcf.to_string_lossy().into_owned(),
        ],
        &mut out,
        &mut err,
    );
    let victim_after = std::fs::read_to_string(&victim).unwrap();
    let is_sym = std::fs::symlink_metadata(&outvcf)
        .unwrap()
        .file_type()
        .is_symlink();
    let _ = std::fs::remove_dir_all(&d);
    assert_eq!(code, 0, "stderr: {}", String::from_utf8_lossy(&err));
    assert_eq!(victim_after, "keep");
    assert!(!is_sym, "output must be a regular file, not a symlink");
}

// --- Delly RDCN corrected for clipped controls and read-free regions --------

/// The FORMAT of a Delly 2.8 record, in the order it writes the counts.
const DELLY_KEYS: [&str; 5] = ["GT", "RCL", "RC", "RCR", "RDCN"];

/// `Rdcn::from_format_corrected` on a record with these counts.
fn corrected(chrom: &str, start: i64, end: i64, chrom_len: Option<i64>, counts: [u64; 4]) -> Rdcn {
    let [rcl, rc, rcr, rdcn] = counts;
    let vals = [
        "0/1".to_owned(),
        rcl.to_string(),
        rc.to_string(),
        rcr.to_string(),
        rdcn.to_string(),
    ];
    let vals: Vec<&str> = vals.iter().map(String::as_str).collect();
    Rdcn::from_format_corrected(&DELLY_KEYS, &vals, chrom, start, end, chrom_len)
}

const CHR1: i64 = 248_956_422;
const CHR3: i64 = 198_295_559;
const CHR4: i64 = 190_214_555;
const CHR9: i64 = 138_394_717;
const CHR10: i64 = 133_797_422;
const CHR13: i64 = 114_364_328;
const CHR16: i64 = 90_338_345;
const CHR17: i64 = 83_257_441;
const CHR18: i64 = 80_373_285;
const CHR21: i64 = 46_709_983;

/// Calls of HG002 (GIAB, public; 40.5x; GRCh38; Delly 2.8.2) with the counts
/// Delly wrote: `(chrom, chrom length, POS, END, [RCL, RC, RCR, RDCN])`. The
/// mosdepth depth inside each is the genome's (42x against 42x), so none
/// has a copy gain.
const HG002_FALSE_DUPS: [(&str, i64, i64, i64, [u64; 4]); 5] = [
    (
        "chr1",
        CHR1,
        789_356,
        224_014_703,
        [23_717, 28_414_248, 3_489_672, 16],
    ),
    (
        "chr3",
        CHR3,
        2_238_785,
        77_030_407,
        [329_270, 10_804_664, 5_190_188, 4],
    ),
    (
        "chr3",
        CHR3,
        114_262_548,
        191_390_412,
        [5_357_135, 11_219_844, 959_827, 4],
    ),
    (
        "chr4",
        CHR4,
        25_808_787,
        183_405_249,
        [3_566_035, 22_539_098, 920_208, 10],
    ),
    (
        "chr16",
        CHR16,
        29_227_330,
        88_193_005,
        [3_757_011, 6_935_450, 225_606, 3],
    ),
];

#[test]
fn clipped_rdcn_reads_two_copies_where_hg002_has_no_duplication() {
    for (chrom, len, s, e, c) in HG002_FALSE_DUPS {
        let written = c[3];
        assert_eq!(
            corrected(chrom, s, e, Some(len), c),
            Rdcn::Copies(2),
            "the duplication {chrom}:{s}-{e} that Delly writes as RDCN {written} has two copies"
        );
        // Control: without the contig length it reads as Delly wrote it.
        assert_eq!(
            corrected(chrom, s, e, None, c),
            Rdcn::Copies(written),
            "no contig length: {chrom}:{s}-{e} keeps RDCN {written}"
        );
    }
}

#[test]
fn corrected_rdcn_sets_aside_hg002_chr18_centromere_biased_false_gain() {
    // HG002 chr18:29,997,107-69,940,523 is absent from the GIAB truth set.
    // Its left control holds the 5.3 Mb chr18 centromere, so dividing by raw
    // length left it at 2.51 -> 3; dividing by read-bearing length brings it
    // to 2.06 -> 2.
    assert_eq!(
        corrected(
            "chr18",
            29_997_107,
            69_940_523,
            Some(CHR18),
            [2_095_807, 5_797_325, 1_420_530, 3]
        ),
        Rdcn::Copies(2)
    );
}

#[test]
fn corrected_rdcn_rejects_chr9_heterochromatin_copy_neutral_del() {
    // A copy-neutral 60 Mb call on chr9 holding 17.1 Mb of heterochromatin
    // and centromere: Delly writes 3, raw-length scaling drops it to 1
    // (creating a false deletion), and read-bearing length brings it to 2.
    let rdcn = corrected(
        "chr9",
        1_000_000,
        61_000_000,
        Some(CHR9),
        [138_600, 5_983_524, 4_004_000, 3],
    );
    assert_eq!(rdcn, Rdcn::Copies(2));
    assert!(
        depth_contradicts(SvKind::Del, "chr9", 60_000_000, rdcn, Sex::Unknown, false),
        "copy-neutral chr9 DEL must be contradicted by depth"
    );
}

#[test]
fn corrected_rdcn_brings_acrocentric_chr21_copy_neutral_dup_to_two() {
    // chr21:13,000,000-40,000,000 copy-neutral DUP in a model with uniform
    // reads on every unmasked base (its left control sits on the acrocentric
    // p-arm): Delly writes 5, raw-length scaling leaves 4, and read-bearing
    // length brings it to 2.
    assert_eq!(
        corrected(
            "chr21",
            13_000_000,
            40_000_000,
            Some(CHR21),
            [614_425, 3_780_000, 930_984, 5]
        ),
        Rdcn::Copies(2)
    );
}

#[test]
fn corrected_rdcn_corrects_an_unclipped_call_whose_control_holds_a_centromere() {
    // chr18:21,000,000-33,000,000 (12 Mb): both 6 Mb controls fit inside the
    // contig, but the left control [15,000,000, 21,000,000) holds the 5.34 Mb
    // chr18 centromere. Copy-neutral depth reads 3.61 -> 4 in Delly and
    // corrects to 2.
    assert_eq!(
        corrected(
            "chr18",
            21_000_000,
            33_000_000,
            Some(CHR18),
            [91_924, 1_680_000, 840_000, 4]
        ),
        Rdcn::Copies(2)
    );
}

#[test]
fn corrected_rdcn_returns_no_evidence_when_controls_or_call_lack_read_bearing_bases() {
    // Read-bearing controls under the 10% rule of thumb (4.6% here): treated
    // as no estimate.
    assert_eq!(
        corrected(
            "chr1",
            1_000_000,
            240_000_000,
            Some(CHR1),
            [140_000, 30_526_109, 1_253_899, 44]
        ),
        Rdcn::NoEvidence
    );
    // Call entirely inside the chr13 p-arm gap (0 read-bearing bases):
    // NoEvidence.
    assert_eq!(
        corrected(
            "chr13",
            1_000_000,
            15_000_000,
            Some(CHR13),
            [1_000, 100, 1_000, 0]
        ),
        Rdcn::NoEvidence
    );
}

#[test]
fn corrected_rdcn_keeps_written_value_when_counts_do_not_fit_even_without_flanks() {
    // Read-bearing controls under 10% of the call, but 2 * 100 / 200 = 1 does
    // not reproduce the written 0: the counts cannot be trusted, so Delly's
    // value stays instead of becoming NoEvidence.
    assert_eq!(
        corrected(
            "chr1",
            1_000_000,
            240_000_000,
            Some(CHR1),
            [100, 100, 100, 0]
        ),
        Rdcn::Copies(0)
    );
    // Control: the same window with counts that do reproduce the written 1
    // still has too little flanking sequence, so it is NoEvidence.
    assert_eq!(
        corrected(
            "chr1",
            1_000_000,
            240_000_000,
            Some(CHR1),
            [100, 100, 100, 1]
        ),
        Rdcn::NoEvidence
    );
}

#[test]
fn corrected_rdcn_never_uses_ploidy_one_on_an_autosome() {
    // On an autosome Delly's ploidy is always 2: ratio 1.61 reproduces
    // written 2 only under ploidy 1 (ploidy 2 gives 3), so an autosomal call
    // is never corrected under ploidy 1.
    let c = [100_000, 2_577_246, 1_500_000, 2];
    assert_eq!(
        corrected("chr1", 1_000_000, 31_000_000, Some(100_000_000), c),
        Rdcn::Copies(2)
    );
    // Control: the same ratio on chrX does use ploidy 1 and corrects to 1.
    assert_eq!(
        corrected("chrX", 1_000_000, 31_000_000, Some(100_000_000), c),
        Rdcn::Copies(1)
    );
}

#[test]
fn clipped_rdcn_leaves_calls_with_whole_controls_as_delly_wrote_them() {
    // HG002 calls far from a contig end and outside READ_FREE_REGIONS:
    // controls are whole and unmasked, so Delly's value stays unchanged.
    for (chrom, len, s, e, c) in [
        (
            "chr17",
            CHR17,
            45_578_415,
            46_289_349,
            [40_080, 107_737, 12_926, 4],
        ),
        (
            "chr17",
            CHR17,
            46_210_485,
            47_098_386,
            [65_373, 82_956, 61_704, 1],
        ),
        ("chr10", CHR10, 133_291_111, 133_292_703, [72, 11, 57, 0]),
    ] {
        assert_eq!(
            corrected(chrom, s, e, Some(len), c),
            Rdcn::Copies(c[3]),
            "{chrom}:{s}-{e} is unchanged"
        );
    }
}

#[test]
fn clipped_rdcn_finds_a_long_deletion_that_the_cut_controls_hid() {
    // A 30 Mb deletion 1 Mb from the start of a 100 Mb contig: a read
    // density of half the controls' (one copy). The controls are 1 and 15
    // Mb, so Delly's ratio reads 1.875 and writes 2, "no loss".
    let c = [100_000, 1_500_000, 1_500_000, 2];
    assert_eq!(
        corrected("chr1", 1_000_000, 31_000_000, Some(100_000_000), c),
        Rdcn::Copies(1)
    );
    assert!(
        depth_contradicts(
            SvKind::Del,
            "chr1",
            30_000_000,
            Rdcn::Copies(2),
            Sex::Unknown,
            false
        ),
        "control: RDCN 2 sets the real deletion aside"
    );
    assert!(
        !depth_contradicts(
            SvKind::Del,
            "chr1",
            30_000_000,
            Rdcn::Copies(1),
            Sex::Unknown,
            false
        ),
        "RDCN 1 keeps it"
    );
}

#[test]
fn clipped_rdcn_keeps_a_real_duplication_at_the_contig_end() {
    // The same geometry with a heterozygous duplication: density 1.5 times
    // the controls', so Delly writes 3 / 0.533 = 5.6 -> 6 and the
    // correction brings it back to 3.
    let c = [100_000, 4_500_000, 1_500_000, 6];
    assert_eq!(
        corrected("chr1", 1_000_000, 31_000_000, Some(100_000_000), c),
        Rdcn::Copies(3)
    );
    assert!(!depth_contradicts(
        SvKind::Dup,
        "chr1",
        30_000_000,
        Rdcn::Copies(3),
        Sex::Unknown,
        false
    ));
}

#[test]
fn clipped_rdcn_reads_a_male_chrx_with_one_copy() {
    // A male's chrX (one copy, Delly's ploidy 1), no change in depth: a
    // 50 Mb DUP 6 Mb from the end of the 156 Mb contig. The controls are 25
    // and 6.04 Mb, so Delly's ratio is 1.61 and it writes 2, a gain for a
    // male; only ploidy 1 reproduces that 2, and the correction gives 1.
    const CHRX: i64 = 156_040_895;
    let c = [2_500_000, 5_000_000, 604_089, 2];
    assert_eq!(
        corrected("chrX", 100_000_000, 150_000_000, Some(CHRX), c),
        Rdcn::Copies(1)
    );
    assert!(
        !depth_contradicts(
            SvKind::Dup,
            "chrX",
            50_000_000,
            Rdcn::Copies(2),
            Sex::Male,
            false
        ),
        "control: Delly's 2 passes as a gain on a male's chrX"
    );
    assert!(
        depth_contradicts(
            SvKind::Dup,
            "chrX",
            50_000_000,
            Rdcn::Copies(1),
            Sex::Male,
            false
        ),
        "the corrected 1 is his normal: set aside"
    );
}

#[test]
fn clipped_rdcn_changes_nothing_it_cannot_prove() {
    let c = [23_717, 28_414_248, 3_489_672, 16];
    let (s, e) = (789_356, 224_014_703);
    // No contig length, or a call that runs past it.
    assert_eq!(corrected("chr1", s, e, None, c), Rdcn::Copies(16));
    assert_eq!(corrected("chr1", s, e, Some(e - 1), c), Rdcn::Copies(16));
    // A missing count: FORMAT without RC.
    let keys = ["GT", "RCL", "RCR", "RDCN"];
    let vals = ["0/1", "23717", "3489672", "16"];
    assert_eq!(
        Rdcn::from_format_corrected(&keys, &vals, "chr1", s, e, Some(CHR1)),
        Rdcn::Copies(16)
    );
    // Counts that do not reproduce the RDCN written (the made-up 100/100/100
    // of the other tests): ploidy 2 does not fit, so it stays.
    assert_eq!(
        corrected("chr1", s, e, Some(CHR1), [100, 100, 100, 16]),
        Rdcn::Copies(16)
    );
    // No counts at all in the controls.
    assert_eq!(
        corrected("chr1", s, e, Some(CHR1), [0, 28_414_248, 0, 16]),
        Rdcn::Copies(16)
    );
    // A value that says nothing stays that way, and so does a field absent.
    let vals = ["0/1", "23717", "28414248", "3489672", "."];
    assert_eq!(
        Rdcn::from_format_corrected(&DELLY_KEYS, &vals, "chr1", s, e, Some(CHR1)),
        Rdcn::NoEvidence
    );
    assert_eq!(
        Rdcn::from_format_corrected(&["GT"], &["0/1"], "chr1", s, e, Some(CHR1)),
        Rdcn::Absent
    );
    // A call with no length.
    assert_eq!(
        corrected("chr1", 5, 5, Some(CHR1), [1, 1, 1, 2]),
        Rdcn::Copies(2)
    );
}

#[test]
fn corrected_rdcn_without_mask_overlap_never_raises_and_keeps_whole_controls() {
    // On a contig with no READ_FREE_REGIONS overlap, controls are at most the
    // call's length, so the correction never raises the estimate, and whole
    // controls leave Delly's value unchanged.
    let chrom = 100_000_000_i64;
    for start in [0, 1, 500_000, 20_000_000, 50_000_000, 70_000_000] {
        for len in [1_001, 10_000, 3_000_000, 30_000_000, 60_000_000] {
            let end = start + len;
            if end > chrom {
                continue;
            }
            for (rcl, rc, rcr) in [
                (1_000, 4_000, 1_000),
                (5_000, 1_000, 5_000),
                (900, 2_700, 1_100),
                (123_456, 654_321, 100_001),
            ] {
                for ploidy in [1.0_f64, 2.0] {
                    let written = (ploidy * rc as f64 / (rcl + rcr) as f64).round() as u64;
                    let got = corrected("chrUn", start, end, Some(chrom), [rcl, rc, rcr, written]);
                    let Rdcn::Copies(n) = got else {
                        panic!("{start}-{end}: expected Copies, got {got:?}");
                    };
                    assert!(
                        n <= written,
                        "{start}-{end} ({rcl},{rc},{rcr}): {n} > {written}"
                    );
                    let whole = start >= len / 2 && end + len / 2 <= chrom;
                    if whole {
                        assert_eq!(n, written, "{start}-{end}: whole controls, unchanged");
                    }
                }
            }
        }
    }
}

#[test]
fn contig_lengths_reads_the_header() {
    let m = contig_lengths([
        "##fileformat=VCFv4.2",
        "##contig=<ID=chr1,length=248956422>",
        "##contig=<ID=chrM,length=16569,assembly=GRCh38>",
        "##contig=<ID=chrUn>",
        "##contig=<ID=bad,length=-5>",
        "##contig=<ID=text,length=abc>",
        "#CHROM\tPOS",
    ]);
    assert_eq!(m.get("chr1"), Some(&248_956_422));
    assert_eq!(m.get("chrM"), Some(&16_569));
    assert_eq!(
        m.len(),
        2,
        "a contig without a usable length is left out: {m:?}"
    );
}

#[test]
fn clipped_rdcn_keeps_delly_value_when_the_ploidy_is_ambiguous() {
    // On chrX (where both ploidies 1 and 2 are tried), a 30 Mb call 1 Mb
    // from the start of a 100 Mb contig has controls 1 and 15 Mb, so the
    // correction shrinks by 16/30. With ratio 0.5 both ploidies reproduce
    // the RDCN 1 Delly wrote (1 * 0.5 and 2 * 0.5 round to 1), but they
    // correct it to 0 and 1: the call is not corrected.
    let c = [100_000, 450_000, 800_000, 1];
    assert_eq!(
        corrected("chrX", 1_000_000, 31_000_000, Some(100_000_000), c),
        Rdcn::Copies(1),
        "an ambiguous ploidy on chrX leaves Delly's own value"
    );
}

#[test]
fn clipped_rdcn_when_both_ends_cut_the_controls() {
    // 80 Mb of a 100 Mb mask-free contig: the controls are 10 and 10 Mb, a
    // quarter of the call. Two copies read 8 in Delly's ratio and come back
    // to 2.
    assert_eq!(
        corrected(
            "chrUn",
            10_000_000,
            90_000_000,
            Some(100_000_000),
            [1_000_000, 8_000_000, 1_000_000, 8]
        ),
        Rdcn::Copies(2)
    );
    // A real duplication of the same shape: density 1.5 times the controls',
    // so 12 written and 3 corrected.
    assert_eq!(
        corrected(
            "chrUn",
            10_000_000,
            90_000_000,
            Some(100_000_000),
            [1_000_000, 12_000_000, 1_000_000, 12]
        ),
        Rdcn::Copies(3)
    );
}

#[test]
fn clipped_rdcn_with_no_reads_in_the_call() {
    // RC 0: a whole loss. Delly writes 0, and 0 stays 0.
    assert_eq!(
        corrected(
            "chr1",
            1_000_000,
            31_000_000,
            Some(100_000_000),
            [100_000, 0, 1_500_000, 0]
        ),
        Rdcn::Copies(0)
    );
}

#[test]
fn clipped_rdcn_reads_a_male_chry_with_one_copy() {
    // Guards ploidy-1 correction on a clipped chrY call (without depending on
    // the mask; `corrected_rdcn_accounts_for_hard_masked_chry_par1` exercises
    // the chrY PAR1 mask). With PAR1 [10 kb, 2.78 Mb) and the centromere
    // masked, the 9 Mb call at 1..10 Mb has 7.22 Mb of read-bearing call and
    // 4.18 Mb of read-bearing controls; ploidy 1 writes 2 (ploidy 2 would
    // write 3) and the correction brings it back to 1.
    const CHRY: i64 = 57_227_415;
    let c = [100_000, 881_635, 417_291, 2];
    assert_eq!(
        corrected("chrY", 1_000_000, 10_000_000, Some(CHRY), c),
        Rdcn::Copies(1)
    );
}

#[test]
fn corrected_rdcn_accounts_for_hard_masked_chry_par1() {
    // NCBI's GRCh38 no-ALT analysis set hard-masks chrY PAR1 (10,001-2,781,479)
    // with N, so reads from PAR1 map to chrX. A copy-neutral male chrY:3-6 Mb
    // DUP in a uniform-depth model over read-bearing bases has 0.22 Mb of
    // read-bearing left control (1.5-3.0 Mb minus PAR1) and 1.5 Mb right
    // control: Delly writes 2 (a gain for a male), and accounting for the
    // masked PAR brings it back to 1 (set aside).
    const CHRY: i64 = 57_227_415;
    let rdcn = corrected(
        "chrY",
        3_000_000,
        6_000_000,
        Some(CHRY),
        [15_843, 217_500, 108_750, 2],
    );
    assert_eq!(rdcn, Rdcn::Copies(1));
    assert!(
        depth_contradicts(SvKind::Dup, "chrY", 3_000_000, rdcn, Sex::Male, false),
        "copy-neutral male chrY DUP must be contradicted by depth"
    );
}

#[test]
fn contig_lengths_splits_fields_outside_quotes_only() {
    let m = contig_lengths([
        // A quoted value may hold commas and `=`: neither is a field.
        "##contig=<ID=chr1,length=248956422,description=\"GRCh38,length=500\">",
        "##contig=<ID=chr2,length=242193529,URL=\"https://x.org/?a=1,length=bad\">",
        // An escaped quote does not end the value.
        "##contig=<ID=chr3,note=\"say \\\",length=7\",length=198295559>",
        // A line read with its CRLF ending.
        "##contig=<ID=chr4,length=190214555>\r",
    ]);
    assert_eq!(m.get("chr1"), Some(&248_956_422), "{m:?}");
    assert_eq!(m.get("chr2"), Some(&242_193_529), "{m:?}");
    assert_eq!(m.get("chr3"), Some(&198_295_559), "{m:?}");
    assert_eq!(m.get("chr4"), Some(&190_214_555), "{m:?}");
}

#[test]
fn clipped_rdcn_never_overflows_on_extreme_coordinates() {
    // A call that runs almost to i64::MAX: the right control is 10 bases,
    // which is under 10% of the call, so it returns NoEvidence without
    // overflowing END + half.
    assert_eq!(
        corrected("chrUn", 0, i64::MAX - 10, Some(i64::MAX), [1, 10, 1, 10]),
        Rdcn::NoEvidence
    );
    // Extreme coordinates with controls >= 10% of the call also never
    // overflow: the right control is half the call, so Delly's 4 is 2.
    assert_eq!(
        corrected("chrUn", 0, i64::MAX / 2, Some(i64::MAX), [0, 20, 10, 4]),
        Rdcn::Copies(2)
    );
    // A negative POS is no call to correct: it is checked before END - POS.
    assert_eq!(
        corrected("chrUn", -10, i64::MAX, Some(i64::MAX), [1, 10, 1, 5]),
        Rdcn::Copies(5)
    );
}

#[test]
fn cnvpytor_masked_band_uses_majority_share_rule() {
    // chr21 masked band is 0..13_000_000 (0-based, half-open).
    // 1 bp overlap on a 33 Mb q-arm call must NOT be excluded (requires >50% overlap).
    assert_eq!(
        super::cnvpytor_exclusion("chr21", 13_000_000, 46_000_000, Some(0.0), Sex::Unknown),
        None
    );
    // Exactly 50% overlap (13 Mb in band, 13 Mb outside) is not > 50%.
    assert_eq!(
        super::cnvpytor_exclusion("chr21", 1, 26_000_000, Some(0.0), Sex::Unknown),
        None
    );
    // Strictly > 50% overlap IS excluded.
    assert_eq!(
        super::cnvpytor_exclusion("chr21", 1, 25_999_999, Some(0.0), Sex::Unknown),
        Some(super::CnvExclusion::MaskedBand)
    );
}

#[test]
fn survivor_prep_applies_cnvpytor_exclusion_rules() {
    let header =
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n";
    let vcf = format!(
        "{header}chr21\t1000001\tC_MASK\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=12000000;pytorP1=1e-6;pytorQ0=0.1;pytorPN=0.0\tGT\t0/1\nchr2\t1000001\tC_GAP\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=2000000;pytorP1=1e-6;pytorQ0=0.1;pytorPN=0.6\tGT\t0/1\nchrY\t3000001\tC_Y\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=4000000;pytorP1=1e-6;pytorQ0=0.1;pytorPN=0.0\tGT\t0/1\nchr21\t13000000\tC_QARM\tN\t<DUP>\t.\tPASS\tSVTYPE=DUP;END=46000000;pytorP1=1e-6;pytorQ0=0.1;pytorPN=0.0\tGT\t0/1\n"
    );
    let mut out = Vec::new();
    let d = survivor_prep::DellyDepth {
        sex: Sex::Female,
        par: og_pedigree::Par::default(),
    };
    let counts =
        survivor_prep::prep_with(vcf.as_bytes(), "in.vcf", "cnvpytor", &d, &mut out).unwrap();
    let text = String::from_utf8(out).unwrap();
    assert_eq!(counts.kept, 1, "only q-arm call should vote: {counts}");
    assert!(text.contains("C_QARM"), "{text}");
    assert!(!text.contains("C_MASK"), "{text}");
    assert!(!text.contains("C_GAP"), "{text}");
    assert!(!text.contains("C_Y"), "{text}");
}

#[test]
fn survivor_preserves_the_depth_caveat_without_overriding_genotype_checks() {
    let record =
        |id, gt| sv_rec(id, "PASS", "DH_SMALL", "GT:DHFFC", gt).replace("END=5000", "END=1300");
    let (out, counts) = prep_text(
        &format!(
            "{SV_HEAD}{}{}",
            record("het", "0/1:1.1"),
            record("ref", "0/0:0.2")
        ),
        "manta",
    );
    assert_eq!((counts.kept, counts.reference), (1, 1));
    assert!(out.contains("END=1300;DH_SMALL\tGT:DHFFC\t0/1:1.1"));
}

#[test]
fn small_duphold_calls_keep_their_class_without_depth_confirmation() {
    let d = scratch("small-depth");
    let rows = postfilter_rows(
        &d,
        &[
            c45_row("short", 1000, 1299, "DEL", "manta", "GT:DHFFC", "0/1:0.4"),
            c45_row("edge", 1000, 1300, "DUP", "manta", "GT:DHBFC", "0/1:1.0"),
            c45_row("long", 1000, 1301, "DEL", "manta", "GT:DHFFC", "0/1:0.9"),
        ]
        .concat(),
        None,
    );
    assert_eq!(rows.len(), 3);
    for r in &rows[..2] {
        assert_eq!(r["Depth_support"], "not checked");
        assert_eq!(r["Review_status"], "");
        assert_eq!(r["Rule"], "duphold_small");
        assert!(r["Rule_detail"].contains("300 bp"));
    }
    assert_eq!(rows[2]["Rule"], "no_depth_support");
}
