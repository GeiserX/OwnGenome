//! `og bloodtype report` end to end on the repository's marker table and
//! catalog, with synthetic VCFs and depth tables.

use og_bloodtype::genotypes::{Access, read_vcf};
use og_bloodtype::markers::{read_markers, rhd_regions, rhd_row};
use og_bloodtype::{Files, check_markers, report};
use og_cn::catalog::Catalog;
use std::collections::HashMap;
use std::path::{Path, PathBuf};

const REPO: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../../..");

fn markers() -> String {
    format!("{REPO}/assets/bloodtype_markers.tsv")
}

fn cn_loci() -> String {
    format!("{REPO}/bin/cn_loci.tsv")
}

/// A fresh folder for one test.
fn dir(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("og-bloodtype-{}-{name}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

const HEAD: &str =
    "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n";

/// A one-sample VCF record at the marker `name`: a sequencing call with GQ
/// and DP above the floors.
fn rec(name: &str, gt: &str) -> String {
    recf(name, "GT", gt)
}

/// Explicit reference genotypes for the markers of a synthetic sample.
fn reference_records() -> Vec<String> {
    read_markers(&markers())
        .unwrap()
        .values()
        .map(|m| {
            format!(
                "{}\t{}\t.\t{}\t{}\t50\tPASS\t.\tGT:GQ:DP\t0/0:50:30\n",
                m.chrom, m.pos, m.ref_, m.alt
            )
        })
        .collect()
}

/// A bedcov table: every site at 30x, RHD at `copies` with exon `e`
/// at `exons[e]` copies.
fn depth(d: &Path, copies: f64, exons: &HashMap<i64, f64>) -> String {
    let cat = Catalog::load(&cn_loci()).unwrap();
    let mut text = String::new();
    for m in read_markers(&markers()).unwrap().values() {
        let len = m.pos - m.start;
        text.push_str(&format!(
            "{}\t{}\t{}\tsite\t{}\t{}\t{}\n",
            m.chrom,
            m.start,
            m.pos,
            m.system,
            m.name,
            30 * len
        ));
    }
    for (name, r) in rhd_regions(rhd_row(&cat).unwrap()) {
        let c = match name.as_str() {
            "RHD_FLANK_UP" | "RHD_FLANK_DOWN" => 2.0,
            "RHD_GENE" => copies,
            n => exons
                .get(&n["RHD_EX".len()..].parse::<i64>().unwrap())
                .copied()
                .unwrap_or(copies),
        };
        let mean = 15.0 * c;
        text.push_str(&format!(
            "{}\t{}\t{}\t{name}\t{}\n",
            r.chrom,
            r.start,
            r.end,
            mean * (r.end - r.start) as f64
        ));
    }
    let p = d.join("d.tsv");
    std::fs::write(&p, text).unwrap();
    p.to_string_lossy().into_owned()
}

/// {system: (phenotype, genotype, confidence, note)} of one report.
fn run(d: &Path, records: &[String], depth: Option<String>) -> HashMap<String, Vec<String>> {
    let vcf = d.join("s.vcf");
    std::fs::write(&vcf, format!("{HEAD}{}", records.concat())).unwrap();
    let files = Files {
        vcf: vcf.to_string_lossy().into_owned(),
        markers: markers(),
        depth,
        cn_loci: Some(cn_loci()),
        out: d.join("t.tsv").to_string_lossy().into_owned(),
        evidence: d.join("e.tsv").to_string_lossy().into_owned(),
    };
    report(&files).unwrap();
    std::fs::read_to_string(&files.out)
        .unwrap()
        .lines()
        .skip(1)
        .map(|l| {
            let c: Vec<String> = l.split('\t').map(str::to_owned).collect();
            (c[0].clone(), c[1..].to_vec())
        })
        .collect()
}

#[test]
fn the_shipped_table_agrees_with_the_rules() {
    assert_eq!(
        check_markers(&markers(), Some(&cn_loci())).unwrap(),
        Vec::<String>::new()
    );
}

#[test]
fn a_reference_genome_with_reads() {
    let d = dir("ref");
    let t = run(
        &d,
        &reference_records(),
        Some(depth(&d, 2.0, &HashMap::new())),
    );
    for (system, want) in [
        ("ABO", "O"),
        ("RhD", "D+"),
        ("RhCE", "C-c+ E-e+"),
        ("Kell", "K-k+ Kp(a-b+) Js(a-b+)"),
        ("Duffy", "Fy(a+b-)"),
        ("Kidd", "Jk(a+b-)"),
        ("HPA-15", "HPA-15(a-b+)"),
        ("H", "H+"),
    ] {
        assert_eq!(t[system][0], want, "{system}");
    }
    assert_eq!(t["ABO"][2], "high");
    assert_eq!(t["RhCE"][2], "low");
}

#[test]
fn a_marker_pair_system_says_null_and_variant_alleles_are_not_read() {
    // The table has no RHCE, GYPA/GYPB, BCAM, SLC4A1 or AQP1 null
    // rows: a null allele behind an intact marker (RHCE*CeN.04 on a Ce
    // chromosome, say) would still read as the marker's antigen.
    let d = dir("pair-limits");
    let t = run(
        &d,
        &reference_records(),
        Some(depth(&d, 2.0, &HashMap::new())),
    );
    assert!(
        t["RhCE"][3].contains(
            "a prediction from c.307C>T and c.676G>C alone: RHCE null and variant alleles (for example Rhnull, D--, RHCE*CeN) are not read"
        ),
        "{}",
        t["RhCE"][3]
    );
    for system in ["MNS", "Lutheran", "Diego", "Colton"] {
        assert!(
            t[system][3].contains(
                "a prediction from the antigen markers alone: null and variant alleles are not read"
            ),
            "{system}: {}",
            t[system][3]
        );
    }
    // Systems with null rows keep their own limit, and Dombrock, which reads
    // Hy- and Jo(a-), its own note: not this one.
    for system in ["Kell", "Kidd", "Dombrock"] {
        assert!(!t[system][3].contains("antigen markers alone"), "{system}");
    }
}

#[test]
fn abo_a1b_and_two_kidd_nulls() {
    let d = dir("abo");
    let recs = [
        rec("ABO_261", "1/1"),
        rec("ABO_802", "0/0"),
        rec("ABO_803", "0/1"),
        rec("ABO_796", "0/1"),
        rec("ABO_1061", "0/0"),
        rec("JK_01N06", "1/1"),
    ];
    let t = run(&d, &recs, Some(depth(&d, 2.0, &HashMap::new())));
    assert_eq!(t["ABO"][..2], ["A1B", "A1/B"]);
    assert_eq!(t["Kidd"][..2], ["Jk(a-b-)", "null/null"]);
    assert!(
        t["Kidd"][3].contains("can make anti-Jk3"),
        "{}",
        t["Kidd"][3]
    );
}

#[test]
fn a_red_cell_null_names_the_antibody() {
    let d = dir("null-antibody");
    let t = run(&d, &[rec("JR_01N01", "1/1"), rec("VEL_01N01", "0/1")], None);
    assert_eq!(t["Junior"][..2], ["Jr(a-)", "null/null"]);
    assert!(
        t["Junior"][3].contains("can make anti-Jra")
            && t["Junior"][3].contains("a lab confirms the type by serology"),
        "{}",
        t["Junior"][3]
    );
    // One null copy: the antigen is still there, so no antibody.
    assert_eq!(t["Vel"][0], "Vel+ (often weak, Vel+w)");
    assert!(!t["Vel"][3].contains("anti-"), "{}", t["Vel"][3]);
}

#[test]
fn kidd_c130_weakens_the_antigen_on_its_chromosome() {
    let d = dir("kidd-130");
    // Every Kidd null row reads reference, so confidence can be high.
    let nulls: Vec<String> = read_markers(&markers())
        .unwrap()
        .values()
        .filter(|m| m.system == "Kidd" && m.alt_means == "null")
        .map(|m| rec(&m.name, "0/0"))
        .collect();
    let kidd = |r130: &str, r838: &str| {
        let mut records = nulls.clone();
        // Phase is shared only through a PS tag on both calls.
        let call = |name: &str, gt: &str| {
            if gt.contains('|') {
                recf(name, "GT:PS", &format!("{gt}:50"))
            } else {
                rec(name, gt)
            }
        };
        records.extend([call("JK_838", r838), call("JK_130", r130)]);
        run(&d, &records, None)["Kidd"].clone()
    };
    // c.130A in cis with Jka (c.838G): Jk(a+w b+).
    let cis = kidd("1|0", "0|1");
    assert_eq!(cis[..3], ["Jk(a+wb+)", "Jka/Jkb", "high"]);
    assert!(cis[3].contains("weakens Jka (JK*01W.01)"), "{}", cis[3]);
    // c.130A with Jkb (c.838A): Jk(a+ b+w).
    assert_eq!(kidd("0|1", "0|1")[0], "Jk(a+b+w)");
    // No phase: both antigens could be the weak one.
    let unphased = kidd("0/1", "0/1");
    assert_eq!(unphased[..3], ["Jk(a+b+)", "Jka/Jkb", "medium"]);
    assert!(
        unphased[3].contains("phase does not say which"),
        "{}",
        unphased[3]
    );
    // Two copies on a Jka homozygote: Jk(a+w b-).
    assert_eq!(kidd("1/1", "0/0")[..3], ["Jk(a+wb-)", "Jka/Jka", "high"]);
    // The reference base changes nothing.
    let plain = kidd("0/0", "0/1");
    assert_eq!(plain[..3], ["Jk(a+b+)", "Jka/Jkb", "high"]);
    assert!(!plain[3].contains("c.130G>A"), "{}", plain[3]);
}

/// Calls with no read quality at both Kidd sites: the row reads low and
/// asks for confirmation once, not once per site.
#[test]
fn an_unverified_kidd_c130_asks_for_confirmation_once() {
    let d = dir("kidd-130-unverified");
    let gt_only = reference_with(&[("JK_838", "0/1"), ("JK_130", "0/1")])
        .iter()
        .map(|r| r.replace("GT:GQ:DP", "GT").replace(":50:30", ""))
        .collect::<Vec<_>>();
    let kidd = run(&d, &gt_only, None)["Kidd"].clone();
    assert_eq!(kidd[..3], ["Jk(a+b+)", "Jka/Jkb", "low"]);
    assert_eq!(kidd[3].matches("no read quality").count(), 1, "{}", kidd[3]);
}

#[test]
fn rhd_hybrid_needs_an_exon_under_half_a_copy() {
    let d = dir("hybrid");
    let exons = |c: f64| (3..=7).map(|e| (e, c)).collect::<HashMap<i64, f64>>();
    let t = run(&d, &[], Some(depth(&d, 1.6, &exons(0.45))));
    assert_eq!(t["RhD"][0], "not determined");
    assert!(t["RhD"][3].contains("exons 3, 4, 5, 6, 7 without RHD reads"));
    assert_eq!(t["RhD"][1], "RHD copies by read depth 1.60");
    let markers = [rec("RHD_PSI_DUP", "0/0"), rec("RHD_PSI_609", "0/0")];
    let resolved_hybrid = run(&d, &markers, Some(depth(&d, 1.6, &exons(0.45))));
    assert!(resolved_hybrid["RhD"][1].starts_with("RHD/RHD ("));
    let t = run(&d, &markers, Some(depth(&d, 1.6, &exons(0.55))));
    assert_eq!(t["RhD"][0], "D+");
}

#[test]
fn rhd_deleted_on_both_chromosomes() {
    let d = dir("rhd0");
    let t = run(&d, &[], Some(depth(&d, 0.0, &HashMap::new())));
    assert_eq!(
        t["RhD"][..3],
        [
            "D-",
            "RHD deleted/RHD deleted (RHD copies by read depth 0.00)",
            "high"
        ]
    );
}

#[test]
fn rhd_with_a_gene_copy_requires_a_pseudogene_genotype() {
    let d = dir("rhd-pseudogene");
    let one_copy = Some(depth(&d, 1.0, &HashMap::new()));
    let marker = rec("RHD_PSI_609", "0/1");
    let missing = run(&d, std::slice::from_ref(&marker), one_copy.clone());
    assert_eq!(missing["RhD"][0], "not determined");
    assert_eq!(missing["RhD"][1], "RHD copies by read depth 1.00");
    let dup = rec("RHD_PSI_DUP", "0/1");
    let filtered = run(
        &d,
        &[dup.replace("\tPASS\t", "\tLowQual\t"), marker.clone()],
        one_copy.clone(),
    );
    assert_eq!(filtered["RhD"][0], "not determined");
    let reference_snp = rec("RHD_PSI_609", "0/0");
    for untrusted in [
        rec("RHD_PSI_DUP", "0/0").replace("\tPASS\t", "\tLowQual\t"),
        recf("RHD_PSI_DUP", "GT:GQ:DP", "0/0:3:30"),
        "chr1\t25300925\t.\tT\t<NON_REF>\t.\tPASS\tEND=25300925\tGT:GQ:DP:MIN_DP\t0/0:60:30:0\n"
            .into(),
        "chr1\t25300925\t.\tT\t<NON_REF>\t.\tLowQual\tEND=25300925\tGT:GQ:MIN_DP\t0/0:60:30\n"
            .into(),
    ] {
        let t = run(&d, &[untrusted, reference_snp.clone()], one_copy.clone());
        assert_eq!(t["RhD"][0], "not determined");
        assert_eq!(t["RhD"][1], "RHD copies by read depth 1.00");
    }
    let pseudo = run(&d, &[dup, marker], one_copy.clone());
    assert_eq!(pseudo["RhD"][0], "D-");
    let expressed = run(
        &d,
        &[rec("RHD_PSI_DUP", "0/0"), rec("RHD_PSI_609", "0/0")],
        one_copy,
    );
    assert_eq!(expressed["RhD"][0], "D+");
}

#[test]
fn abo_requires_more_than_depth_at_untyped_markers() {
    let d = dir("abo-untyped");
    let mut records = vec![rec("ABO_802", "0/0"), rec("ABO_803", "0/0")];
    let covered = Some(depth(&d, 2.0, &HashMap::new()));
    for input_depth in [None, covered.clone()] {
        assert_eq!(run(&d, &records, input_depth)["ABO"][0], "not determined");
    }
    records.push(
        "chr9\t133257520\t.\tN\t<NON_REF>\t.\tPASS\tEND=133257521\tGT:GQ:MIN_DP\t0/0:60:30\n"
            .into(),
    );
    assert_eq!(run(&d, &records, covered)["ABO"][0], "O");
}

#[test]
fn h_deficiency_overrides_red_cell_abo_but_preserves_abo_genotype() {
    let d = dir("abo-h-deficient");
    let records = [
        rec("ABO_261", "1/1"),
        rec("ABO_802", "0/0"),
        rec("ABO_803", "0/1"),
        rec("ABO_796", "0/1"),
        rec("ABO_1061", "0/0"),
        rec("FUT1_01N01", "1/1"),
    ];
    let unresolved = run(&d, &records, None);
    assert_eq!(
        unresolved["ABO"][..2],
        ["H-deficient (Bombay subtype not determined)", "A1/B"]
    );
    let mut bombay = records.to_vec();
    bombay.push(rec("FUT2_01N02", "1/1"));
    let oh = run(&d, &bombay, None);
    assert_eq!(oh["ABO"][..2], ["Oh (Bombay)", "A1/B"]);
    assert!(
        oh["ABO"][3].contains("have naturally occurring anti-H in their plasma. Forward")
            && oh["ABO"][3].contains("Forward typing reads them as group O"),
        "{}",
        oh["ABO"][3]
    );
    let mut secretor = records.to_vec();
    let markers = read_markers(&markers()).unwrap();
    secretor.extend(
        markers
            .values()
            .filter(|m| m.system == "Secretor")
            .map(|m| rec(&m.name, "0/0")),
    );
    assert_eq!(
        run(&d, &secretor, None)["ABO"][..2],
        ["Para-Bombay", "A1/B"]
    );
}

#[test]
fn phased_null_markers_count_chromosomes() {
    let d = dir("fut1-phase");
    let markers = read_markers(&markers()).unwrap();
    for (gt1, gt2, expected) in [
        ("1|0:50", "1|0:50", "H+"),
        ("1|0:50", "0|1:50", "H-"),
        ("1|0:50", "0|1:65", "not determined"),
        ("0/1:.", "0/1:.", "not determined"),
    ] {
        let records: Vec<_> = markers
            .values()
            .filter(|m| m.system == "H")
            .map(|m| match m.name.as_str() {
                "FUT1_01N01" => recf(&m.name, "GT:PS", gt1),
                "FUT1_01N02" => recf(&m.name, "GT:PS", gt2),
                _ => rec(&m.name, "0/0"),
            })
            .collect();
        let result = run(&d, &records, None);
        assert_eq!(result["H"][0], expected, "{gt1} and {gt2}");
        if expected == "not determined" {
            assert!(result["H"][3].contains("phase does not resolve"));
            assert_ne!(result["ABO"][0], "Oh (Bombay)");
        }
    }
}

#[test]
fn conflicting_repeated_null_alt_phase_is_order_independent() {
    let d = dir("fut1-duplicate-phase");
    let markers = read_markers(&markers()).unwrap();
    for calls in [["1|0:50", "0|1:50"], ["0|1:50", "1|0:50"]] {
        let mut records: Vec<_> = markers
            .values()
            .filter(|m| m.system == "H" && m.name != "FUT1_01N01")
            .map(|m| match m.name.as_str() {
                "FUT1_01N02" => recf(&m.name, "GT:PS", "1|0:50"),
                _ => rec(&m.name, "0/0"),
            })
            .collect();
        records.extend(calls.map(|gt| recf("FUT1_01N01", "GT:PS", gt)));
        let result = run(&d, &records, None);
        assert_eq!(result["H"][0], "not determined", "{calls:?}");
        assert!(result["H"][3].contains("phase does not resolve"));
        assert_ne!(result["ABO"][0], "Oh (Bombay)");
    }
}

/// Copies `from` to `to` as a new file (a fresh mtime, unlike `fs::copy`).
fn put(from: PathBuf, to: impl AsRef<Path>) {
    std::fs::write(to, std::fs::read(from).unwrap()).unwrap();
}

/// The parity inputs: one VCF bgzipped with its .tbi, and the same VCF plain.
fn parity(name: &str) -> PathBuf {
    PathBuf::from(format!("{REPO}/tests/parity/inputs/bloodtype/{name}"))
}

#[test]
fn the_index_and_a_full_pass_read_the_same_sites() {
    for stem in ["abo", "blocks", "gvcf", "vcf-quirks", "nochr", "bombay"] {
        let d = dir(&format!("idx-{stem}"));
        let gz = d.join(format!("{stem}.vcf.gz"));
        put(parity(&format!("{stem}.vcf.gz")), &gz);
        put(
            parity(&format!("{stem}.vcf.gz.tbi")),
            d.join(format!("{stem}.vcf.gz.tbi")),
        );
        // The supplied index is not read; the index og builds is.
        let (_, how) = read_vcf(&gz.to_string_lossy(), read_markers(&markers()).unwrap()).unwrap();
        assert_eq!(how, Access::Stream, "{stem}");
        og_io::owned_index::own(&gz).unwrap();
        let (indexed, how) =
            read_vcf(&gz.to_string_lossy(), read_markers(&markers()).unwrap()).unwrap();
        assert_eq!(how, Access::Index, "{stem}");
        let plain = parity(&format!("{stem}.vcf"));
        let (whole, how) =
            read_vcf(&plain.to_string_lossy(), read_markers(&markers()).unwrap()).unwrap();
        assert_eq!(how, Access::Stream, "{stem}");
        assert_eq!(indexed, whole, "{stem}");
        let called = whole
            .values()
            .filter(|s| s.status != og_bloodtype::genotypes::Status::Absent)
            .count();
        assert!(called > 0, "{stem}: no site read");
    }
}

#[test]
fn an_index_og_did_not_build_is_never_used() {
    let d = dir("stale");
    let gz = d.join("abo.vcf.gz");
    let tbi = d.join("abo.vcf.gz.tbi");
    put(parity("abo.vcf.gz"), &gz);
    put(parity("abo.vcf.gz.tbi"), &tbi);
    let t = std::fs::metadata(&gz).unwrap().modified().unwrap();
    let minute = std::time::Duration::from_secs(60);
    for at in [t - minute, t, t + minute] {
        std::fs::File::options()
            .write(true)
            .open(&tbi)
            .unwrap()
            .set_modified(at)
            .unwrap();
        let (_, how) = read_vcf(&gz.to_string_lossy(), read_markers(&markers()).unwrap()).unwrap();
        assert_eq!(how, Access::Stream);
    }
}

/// A one-sample VCF record line: a sequencing call with GQ and DP.
fn line(chrom: &str, pos: i64, r: &str, alt: &str, filt: &str, gt: &str) -> String {
    format!("{chrom}\t{pos}\t.\t{r}\t{alt}\t50\t{filt}\t.\tGT:GQ:DP\t{gt}:50:30\n")
}

/// `records` (sorted) as a plain VCF and as a bgzipped VCF with the index
/// og builds for it.
fn both_ways(d: &Path, records: &[String]) -> (PathBuf, PathBuf) {
    use std::io::Write;
    let text = format!("{HEAD}{}", records.concat());
    let plain = d.join("s.vcf");
    std::fs::write(&plain, &text).unwrap();
    let gz = d.join("s.vcf.gz");
    let mut w = og_io::bgzf::Writer::new(
        std::fs::File::create(&gz).unwrap(),
        std::num::NonZero::new(1).unwrap(),
    )
    .unwrap();
    w.write_all(text.as_bytes()).unwrap();
    w.finish().unwrap();
    og_io::owned_index::own(&gz).unwrap();
    (plain, gz)
}

/// (status, alt copies, note) of the site `name`, read through the index
/// and by a full pass, which must agree.
fn site_both_ways(d: &Path, records: &[String], name: &str) -> (String, Option<i64>, String) {
    let (plain, gz) = both_ways(d, records);
    let (whole, how) =
        read_vcf(&plain.to_string_lossy(), read_markers(&markers()).unwrap()).unwrap();
    assert_eq!(how, Access::Stream);
    let (indexed, how) =
        read_vcf(&gz.to_string_lossy(), read_markers(&markers()).unwrap()).unwrap();
    assert_eq!(how, Access::Index);
    assert_eq!(indexed, whole, "{records:?}");
    let s = &whole[name];
    (s.status.as_str().to_owned(), s.n, s.note.clone())
}

#[test]
fn the_abo_insertion_counts_after_a_reference_or_other_record() {
    let d = dir("abo261");
    let ins = |gt: &str| line("chr9", 133257521, "T", "TC", "PASS", gt);
    for (first, gt, copies) in [
        // An all-sites VCF (bcftools call -m without -v): the reference
        // record comes first, then the insertion.
        (line("chr9", 133257521, "T", ".", ".", "0/0"), "0/1", 1),
        (line("chr9", 133257521, "T", ".", ".", "0/0"), "1/1", 2),
        // A gVCF-style reference record.
        (line("chr9", 133257521, "T", "<*>", ".", "0/0"), "0/1", 1),
    ] {
        for recs in [[first.clone(), ins(gt)], [ins(gt), first.clone()]] {
            let (status, n, note) = site_both_ways(&d, &recs, "ABO_261");
            assert_eq!(
                (status.as_str(), n, note.as_str()),
                ("called", Some(copies), ""),
                "{recs:?}"
            );
        }
    }
    // A split multi-allelic record (bcftools norm -m-any writes the SNV
    // first): the insertion counts and the SNV is named.
    let snv = line("chr9", 133257521, "T", "G", "PASS", "1/0");
    for recs in [[snv.clone(), ins("0/1")], [ins("0/1"), snv.clone()]] {
        let (status, n, note) = site_both_ways(&d, &recs, "ABO_261");
        assert_eq!((status.as_str(), n), ("called", Some(1)), "{recs:?}");
        assert_eq!(note, "another allele at this position (T>G, genotype 1/0)");
    }
    // The whole report: A1/O.01, not O. Read depth gives no genotype, so
    // the other ABO markers carry their own reference calls.
    let t = run(
        &d,
        &[
            line("chr9", 133257521, "T", ".", ".", "0/0"),
            ins("0/1"),
            rec("ABO_802", "0/0"),
            rec("ABO_803", "0/0"),
            rec("ABO_1061", "0/0"),
        ],
        Some(depth(&d, 2.0, &HashMap::new())),
    );
    assert_eq!(t["ABO"][..3], ["A1", "A1/O.01", "low"]);
}

#[test]
fn a_later_record_of_the_marker_allele_that_is_no_call_wins_over_a_reference_record() {
    let d = dir("abo261-nocall");
    let r = line("chr9", 133257521, "T", ".", ".", "0/0");
    for (later, note) in [
        (
            line("chr9", 133257521, "T", "TC", "PASS", "./."),
            "genotype ./.",
        ),
        (
            line("chr9", 133257521, "T", "TC", "LowQual", "0/1"),
            "FILTER LowQual",
        ),
    ] {
        for recs in [[r.clone(), later.clone()], [later.clone(), r.clone()]] {
            let (status, n, got) = site_both_ways(&d, &recs, "ABO_261");
            assert_eq!(
                (status.as_str(), n, got.as_str()),
                ("no call", None, note),
                "{recs:?}"
            );
        }
    }
}

#[test]
fn a_shorter_reference_record_leaves_the_deletion_marker_unknown() {
    let d = dir("abo1061");
    let ins = line("chr9", 133257521, "T", "TC", "PASS", "0/1");
    // An all-sites VCF writes `C . 0/0` at the A2 marker (REF CG): it says
    // nothing past its own base, so the genotype at that marker stays unknown.
    for r in [
        line("chr9", 133255669, "C", ".", ".", "0/0"),
        line("chr9", 133255669, "C", "<*>", ".", "0/0"),
    ] {
        let recs = [r.clone(), ins.clone()];
        assert_eq!(
            site_both_ways(&d, &recs, "ABO_1061"),
            ("absent".to_owned(), None, String::new())
        );
        let mut complete_abo = recs.to_vec();
        complete_abo.extend([rec("ABO_802", "0/0"), rec("ABO_803", "0/0")]);
        let t = run(&d, &complete_abo, Some(depth(&d, 2.0, &HashMap::new())));
        assert_eq!(t["ABO"][..3], ["A", "A/O.01", "low"], "{r}");
        // The deletion after it still counts, in either order.
        let del = line("chr9", 133255669, "CG", "C", "PASS", "0/1");
        for recs in [[r.clone(), del.clone()], [del.clone(), r.clone()]] {
            let (status, n, _) = site_both_ways(&d, &recs, "ABO_1061");
            assert_eq!((status.as_str(), n), ("called", Some(1)), "{recs:?}");
        }
    }
    // A shorter record with a non-reference call stays a no call.
    let (status, _, note) = site_both_ways(
        &d,
        &[line("chr9", 133255669, "C", "T", "PASS", "0/1")],
        "ABO_1061",
    );
    assert_eq!(
        (status.as_str(), note.as_str()),
        ("no call", "REF C at this position, the marker's REF is CG")
    );
}

#[test]
fn a_record_that_spans_a_marker_with_another_base_there_is_no_call() {
    let d = dir("kel578");
    let reads = || Some(depth(&d, 2.0, &HashMap::new()));
    // KEL c.578C>T (K) is chr7:142957921 G>A. A padded record one base
    // upstream carries the same change (CG>CA), or a deletion of that
    // base with it (DeepVariant's CG>C,CA 1/2).
    for (r, alt, gt) in [
        ("CG", "CA", "1/1"),
        ("CG", "C,CA", "1/2"),
        ("CG", "C", "0/1"),
    ] {
        let recs = [line("chr7", 142957920, r, alt, "PASS", gt)];
        let (status, n, note) = site_both_ways(&d, &recs, "KEL_578");
        assert_eq!(
            (status.as_str(), n, note.as_str()),
            (
                "no call",
                None,
                format!("a record at chr7:142957920 ({r}>{alt}, genotype {gt}) spans this site")
                    .as_str()
            )
        );
        let mut typed = recs.to_vec();
        typed.extend([rec("KEL_841", "0/0"), rec("KEL_1790", "0/0")]);
        let t = run(&d, &typed, reads());
        assert!(t["Kell"][0].starts_with("K/k not determined"), "{recs:?}");
        assert_ne!(t["Kell"][2], "high", "{recs:?}");
    }
    // Split (bcftools norm -m-any): the deletion before the SNV record
    // still makes the SNV's copy count unknown (one copy may be deleted).
    let recs = [
        line("chr7", 142957920, "CG", "C", "PASS", "0/1"),
        line("chr7", 142957921, "G", "A", "PASS", "0/1"),
    ];
    let (status, ..) = site_both_ways(&d, &recs, "KEL_578");
    assert_eq!(status, "no call");
    // A spanning record that keeps the marker's base, or calls reference,
    // leaves the site to its own records and the reads.
    for recs in [
        [line("chr7", 142957920, "CG", "TG", "PASS", "1/1")],
        [line("chr7", 142957920, "CG", "C", "PASS", "0/0")],
        [line("chr7", 142957920, "CG", "C", "PASS", "./.")],
    ] {
        let (status, ..) = site_both_ways(&d, &recs, "KEL_578");
        assert_eq!(status, "absent", "{recs:?}");
    }
}

#[test]
fn an_upstream_deletion_the_caller_failed_in_ft_leaves_the_marker_called() {
    let d = dir("kel578ft");
    // KEL c.578C>T (K) is chr7:142957921 G>A: a deletion one base upstream
    // spans it, beside a high-quality call at the marker itself.
    let del =
        |ft: &str| format!("chr7\t142957920\t.\tCG\tC\t50\tPASS\t.\tGT:GQ:DP:FT\t0/1:5:30:{ft}\n");
    let snv = "chr7\t142957921\t.\tG\tA\t50\tPASS\t.\tGT:GQ:DP:FT\t0/1:60:30:PASS\n".to_owned();
    // The caller failed the deletion's genotype: a no call, which changes nothing.
    let (status, n, note) = site_both_ways(&d, &[del("LowGQ"), snv.clone()], "KEL_578");
    assert_eq!((status.as_str(), n, note.as_str()), ("called", Some(1), ""));
    // A passing deletion still makes the copy count unknown.
    let (status, n, note) = site_both_ways(&d, &[del("PASS"), snv], "KEL_578");
    assert_eq!(
        (status.as_str(), n, note.as_str()),
        (
            "no call",
            None,
            "a record at chr7:142957920 (CG>C, genotype 0/1) spans this site"
        )
    );
}

/// The complete table and evidence must agree through both VCF readers.
fn report_both_ways(d: &Path, records: &[String]) -> (String, String) {
    let (plain, gz) = both_ways(d, records);
    let mut outputs = Vec::new();
    for (vcf, access) in [(plain, Access::Stream), (gz, Access::Index)] {
        let files = Files {
            vcf: vcf.to_string_lossy().into_owned(),
            markers: markers(),
            depth: Some(depth(d, 2.0, &HashMap::new())),
            cn_loci: Some(cn_loci()),
            out: d.join("table.tsv").to_string_lossy().into_owned(),
            evidence: d.join("evidence.tsv").to_string_lossy().into_owned(),
        };
        assert_eq!(report(&files).unwrap().1, access);
        outputs.push((
            std::fs::read_to_string(&files.out).unwrap(),
            std::fs::read_to_string(&files.evidence).unwrap(),
        ));
    }
    assert_eq!(outputs[0], outputs[1]);
    outputs.remove(0)
}

fn split_null_marker(name: &str, system: &str, phenotype: &str) {
    let d = dir(&format!("split-{name}"));
    let m = read_markers(&markers()).unwrap()[name].clone();
    let alts: Vec<&str> = m.alt.split(',').collect();
    let record = |alt: &str, gt: &str| line(&m.chrom, m.pos, &m.ref_, alt, "PASS", gt);
    let unsplit = record(&m.alt, "1/2");
    let expected = report_both_ways(&d, std::slice::from_ref(&unsplit));
    let row: Vec<&str> = expected
        .0
        .lines()
        .find(|l| l.starts_with(&format!("{system}\t")))
        .unwrap()
        .split('\t')
        .collect();
    assert_eq!(row[..4], [system, phenotype, "null/null", "high"]);
    let a = record(alts[0], "1/0");
    let b = record(alts[1], "0/1");
    for records in [
        vec![a.clone(), b.clone()],
        vec![b.clone(), a.clone()],
        vec![a.clone(), a.clone(), b.clone(), b.clone()],
        vec![unsplit.clone(), a.clone(), b.clone()],
        vec![b.clone(), a.clone(), unsplit],
        vec![record(&format!("{},{}", alts[1], alts[0]), "2/1")],
        vec![record(".", "0/0"), a, b],
    ] {
        assert_eq!(report_both_ways(&d, &records), expected, "{records:?}");
    }
    // A repeated call of one ALT is still one copy, even when another
    // record lists the same ALT at a different allele index.
    let one = record(alts[0], "0/1");
    for gt in ["0/1", "1/1"] {
        let single = record(alts[0], gt);
        let expected = report_both_ways(&d, std::slice::from_ref(&single));
        let copies = if gt == "0/1" { 1 } else { 2 };
        let reordered = record(
            &format!("{},{}", alts[1], alts[0]),
            if copies == 1 { "0/2" } else { "2/2" },
        );
        let records = [single.clone(), reordered, single];
        assert_eq!(report_both_ways(&d, &records), expected);
        assert_eq!(
            site_both_ways(&d, &records, name),
            ("called".to_owned(), Some(copies), String::new())
        );
    }
    assert_eq!(site_both_ways(&d, &[one], name).1, Some(1));
}

#[test]
fn split_kidd_null_alts_match_an_unsplit_call() {
    split_null_marker("JK_01N06", "Kidd", "Jk(a-b-)");
}

#[test]
fn split_kell_null_alts_match_an_unsplit_call() {
    split_null_marker("KEL_02N01", "Kell", "K-k- Kp(a-b-) Js(a-b-)");
}

#[test]
fn incompatible_null_alt_dosages_are_no_call_in_both_readers() {
    for name in ["JK_01N06", "KEL_02N01"] {
        let d = dir(&format!("incompatible-{name}"));
        let m = read_markers(&markers()).unwrap()[name].clone();
        let alts: Vec<&str> = m.alt.split(',').collect();
        let record = |alt: &str, gt: &str| line(&m.chrom, m.pos, &m.ref_, alt, "PASS", gt);
        // Two distinct ALTs cannot have three copies. Different dosages
        // for the same ALT cannot both be true either.
        let hom = record(alts[0], "1/1");
        for other in [record(alts[1], "0/1"), record(alts[0], "0/1")] {
            for records in [
                vec![hom.clone(), other.clone()],
                vec![other.clone(), hom.clone()],
            ] {
                let (status, n, note) = site_both_ways(&d, &records, name);
                assert_eq!((status.as_str(), n), ("no call", None), "{records:?}");
                assert_eq!(note, "incompatible ALT dosages at this position");
                let (table, _) = report_both_ways(&d, &records);
                let row: Vec<&str> = table
                    .lines()
                    .find(|l| l.starts_with(&format!("{}\t", m.system)))
                    .unwrap()
                    .split('\t')
                    .collect();
                assert_ne!(row[3], "high");
            }
        }
    }
}

/// A one-sample VCF record at the marker `name` with these FORMAT keys and values.
/// A record with the FORMAT keys `fmt`. Without GQ, DP or MIN_DP it gets
/// GQ 50 and DP 30: a sequencing call (one with neither reads low).
fn recf(name: &str, fmt: &str, smp: &str) -> String {
    let (fmt, smp) = if ["GQ", "DP", "MIN_DP"]
        .iter()
        .any(|k| fmt.split(':').any(|f| f == *k))
    {
        (fmt.to_owned(), smp.to_owned())
    } else {
        (format!("{fmt}:GQ:DP"), format!("{smp}:50:30"))
    };
    let m = &read_markers(&markers()).unwrap()[name];
    format!(
        "{}\t{}\t.\t{}\t{}\t50\tPASS\t.\t{fmt}\t{smp}\n",
        m.chrom, m.pos, m.ref_, m.alt
    )
}

#[test]
fn a_call_under_the_gq_and_dp_floor_lowers_confidence() {
    let d = dir("weak");
    let reads = || Some(depth(&d, 2.0, &HashMap::new()));
    // KEL c.578C>T 0/1 with GQ 0 and one read: K+k+ still, at confidence low.
    let kell_call = |call| {
        let markers = read_markers(&markers()).unwrap();
        let records: Vec<_> = markers
            .values()
            .filter(|m| m.system == "Kell")
            .map(|m| {
                if m.name == "KEL_578" {
                    recf(&m.name, "GT:GQ:DP", call)
                } else {
                    rec(&m.name, "0/0")
                }
            })
            .collect();
        run(&d, &records, reads())
    };
    let t = kell_call("0/1:0:1");
    assert_eq!(t["Kell"][0], "K+k+ Kp(a-b+) Js(a-b+)");
    assert_eq!(t["Kell"][2], "low");
    assert!(
        t["Kell"][3].contains("KEL c.578C>T: weak call (GQ 0 under 20, DP 1 under 8)"),
        "{}",
        t["Kell"][3]
    );
    let ev = std::fs::read_to_string(d.join("e.tsv")).unwrap();
    let row = ev.lines().find(|l| l.contains("\tKEL_578\t")).unwrap();
    assert!(row.ends_with("GQ 0 under 20, DP 1 under 8"), "{row}");
    // The same call with GQ 20 and 8 reads, at the floors, stays high.
    let t = kell_call("0/1:20:8");
    assert_eq!(
        t["Kell"][..3],
        ["K+k+ Kp(a-b+) Js(a-b+)", "K/k Kpb/Kpb Jsb/Jsb", "high"]
    );
    // A gVCF reference block with GQ 3 at a site: low too.
    let t = run(&d, &[recf("JK_838", "GT:GQ:MIN_DP", "0/0:3:20")], reads());
    assert_eq!(t["Kidd"][..3], ["Jk(a+b-)", "Jka/Jka", "low"]);
}

#[test]
fn a_vcf_with_no_chr9_record_reads_abo_not_assessed_without_a_bam() {
    let d = dir("nochr9");
    // A VCF with records elsewhere, none on chr9, and no BAM: ABO is not
    // assessed, not O; Kell, with its record, is read.
    let t = run(&d, &[rec("KEL_578", "0/1")], None);
    assert_eq!(t["ABO"][..3], ["not assessed", ".", "not assessed"]);
    assert!(t["ABO"][3].contains("no VCF record or BAM depth at any of its 6 sites"));
    assert!(t["ABO"][3].contains("chr9"));
    assert_eq!(t["Kell"][0], "K+k+ Kp not determined Js not determined");
    let t = run(&d, &[rec("ABO_802", "0/0")], None);
    assert_eq!(t["ABO"][..3], ["not determined", ".", "not determined"]);
    // A VCF with no record at all is no error: every system not assessed,
    // and RhD not determined (it needs the BAM).
    let t = run(&d, &[], None);
    assert_eq!(t["ABO"][0], "not assessed");
    assert_eq!(t["Vel"][0], "not assessed");
    assert_eq!(t["RhD"][0], "not determined");
    let t = run(&d, &[], Some(depth(&d, 2.0, &HashMap::new())));
    assert_eq!(t["ABO"][..3], ["not determined", ".", "not determined"]);
}

#[test]
fn a_phased_gata_box_goes_on_the_chromosome_the_vcf_gives() {
    let d = dir("duffy-phase");
    let reads = || Some(depth(&d, 2.0, &HashMap::new()));
    let duffy = |fy: &str, gata: &str| {
        let t = run(
            &d,
            // c.265 read as reference: a weak allele is ruled out, so the
            // confidence shows the phase alone.
            &[
                recf("FY_GATA", "GT:PS", gata),
                recf("FY_125", "GT:PS", fy),
                recf("FY_265", "GT:PS", "0/0:."),
            ],
            reads(),
        );
        t["Duffy"].clone()
    };
    // On the Fya chromosome: Fya silenced on red cells, Fyb expressed.
    let r = duffy("0|1:7", "1|0:7");
    assert_eq!(r[..3], ["Fy(a-b+)", "FY*A GATA/FY*B", "high"]);
    assert!(
        r[3].contains("the VCF's phase puts it on the Fya chromosome"),
        "{}",
        r[3]
    );
    // On the Fyb chromosome.
    let r = duffy("0|1:7", "0|1:7");
    assert_eq!(r[..2], ["Fy(a+b-)", "FY*A/FY*B GATA"]);
    assert!(r[3].contains("the VCF's phase puts it on the Fyb chromosome"));
    // Separate phase sets and unphased calls leave both phenotypes possible:
    // the phenotype keeps the common arrangement first and names the other,
    // and confidence is low.
    for (fy, gata) in [("0|1:7", "1|0:9"), ("0/1:.", "0/1:.")] {
        let r = duffy(fy, gata);
        assert_eq!(
            r[..3],
            [
                "Fy(a+b-); phase not read: Fy(a-b+), FY*A GATA/FY*B, if the GATA change is on FY*A",
                "FY*A/FY*B GATA",
                "low"
            ],
            "{fy} {gata}"
        );
        assert!(r[3].contains("possible alternative: Fy(a-b+) (FY*A GATA/FY*B)"));
    }
}

#[test]
fn duffy_weak_marker_follows_phase_or_reports_alternatives() {
    let d = dir("duffy-weak-phase");
    let duffy = |promoter: &str, weak: &str| {
        run(
            &d,
            &[
                recf("FY_125", "GT:PS", "0|1:7"),
                recf("FY_GATA", "GT:PS", promoter),
                recf("FY_265", "GT:PS", weak),
            ],
            None,
        )["Duffy"]
            .clone()
    };
    let a = duffy("0/0:.", "1|0:7");
    assert_eq!(a[..3], ["Fy(a+wb+)", "FY*A weak/FY*B", "high"]);
    let b = duffy("0/0:.", "0|1:7");
    assert_eq!(b[..3], ["Fy(a+b+w)", "FY*A/FY*X", "high"]);
    let silent = duffy("0|1:7", "0|1:7");
    assert_eq!(silent[..3], ["Fy(a+b-)", "FY*A/FY*B GATA c.265T", "high"]);
    let unphased = duffy("0/0:.", "0/1:.");
    assert_eq!(unphased[0], "Fy(a+b+)");
    assert_eq!(unphased[2], "medium");
    assert!(unphased[3].contains("Fy(a+wb+)"));
    assert!(unphased[3].contains("Fy(a+b+w)"));
}

#[test]
fn an_unphased_fy125_prefers_fyb_gata_consistent_with_the_other_markers() {
    let d = dir("duffy-partial-phase");
    for (gata, weak) in [("0|1:7", "1|0:7"), ("1|0:7", "0|1:7")] {
        let t = run(
            &d,
            &[
                recf("FY_125", "GT:PS", "0/1:."),
                recf("FY_GATA", "GT:PS", gata),
                recf("FY_265", "GT:PS", weak),
            ],
            None,
        );
        let r = &t["Duffy"];
        assert_eq!(
            r[..3],
            [
                "Fy(a+b-); phase not read: Fy(a-b+w), FY*A GATA/FY*X, if the GATA change is on FY*A",
                "FY*A weak/FY*B GATA",
                "low"
            ]
        );
        assert!(r[3].contains("without shared phase the primary prediction puts it on Fyb"));
        assert!(r[3].contains("primary phase could give Fy(a+wb-)"));
        assert!(r[3].contains("possible alternative: Fy(a-b+w) (FY*A GATA/FY*X)"));
    }
}

#[test]
fn a_subtype_distinguishes_a2_from_c1061delc_on_the_o_chromosome() {
    let d = dir("a2-or-o0122");
    let abo = |subgroup: &str| {
        run(
            &d,
            &[
                recf("ABO_261", "GT:PS", "0|1:7"),
                rec("ABO_802", "0/0"),
                rec("ABO_803", "0/0"),
                rec("ABO_804", "0/0"),
                recf("ABO_1061", "GT:PS", subgroup),
            ],
            None,
        )["ABO"]
            .clone()
    };
    assert_eq!(abo("1|0:7")[..3], ["A1", "A1/O.01", "low"]);
    assert_eq!(abo("0|1:7")[..3], ["A2", "A2/O.01", "low"]);
    for gt in ["0/1:.", "1|0:9"] {
        let unresolved = abo(gt);
        assert_eq!(unresolved[..3], ["A", "A/O.01", "low"]);
        assert!(unresolved[3].contains("ABO*O.01.22"));
    }
}

#[test]
fn abo_c804dupg_alleles_o03_and_ael01_do_not_read_as_a() {
    // ABO*O.03 is c.804dupG + c.1061delC with c.261 kept (group O);
    // ABO*AEL.01 is c.804dupG alone (Ael, typed as O by routine serology).
    let d = dir("abo-804dup");
    let abo = |recs: &[String]| run(&d, recs, None)["ABO"].clone();
    let base = |n261: &str, n804: &str, n1061: &str| {
        vec![
            rec("ABO_261", n261),
            rec("ABO_802", "0/0"),
            rec("ABO_803", "0/0"),
            rec("ABO_804", n804),
            rec("ABO_1061", n1061),
        ]
    };
    // O.03/O.03: two c.261 insertions, both with c.804dupG and c.1061delC.
    let r = abo(&base("1/1", "1/1", "1/1"));
    assert_eq!(r[..3], ["O", "O.03/O.03", "low"]);
    assert!(r[3].contains("confirm the group by serology"), "{}", r[3]);
    // O.03/O.01: one c.261 insertion carrying both.
    let r = abo(&base("0/1", "0/1", "0/1"));
    assert_eq!(r[..2], ["O", "O.03 or AEL.01/O.01"]);
    // AEL.01/O.01: c.804dupG without c.1061delC.
    let r = abo(&base("0/1", "0/1", "0/0"));
    assert_eq!(r[..3], ["O", "AEL.01/O.01", "low"]);
    assert!(r[3].contains("Ael"), "{}", r[3]);
    // A1/O.03: c.1061delC with c.804dupG on both het calls reads O.03 and A1
    // only when phase puts them together.
    let r = abo(&[
        rec("ABO_261", "1/1"),
        rec("ABO_802", "0/0"),
        rec("ABO_803", "0/0"),
        recf("ABO_804", "GT:PS", "0|1:5"),
        recf("ABO_1061", "GT:PS", "0|1:5"),
    ]);
    assert_eq!(r[..2], ["A1", "A1/O.03"]);
    let r = abo(&[
        rec("ABO_261", "1/1"),
        rec("ABO_802", "0/0"),
        rec("ABO_803", "0/0"),
        recf("ABO_804", "GT:PS", "0|1:5"),
        recf("ABO_1061", "GT:PS", "1|0:5"),
    ]);
    assert_eq!(r[..2], ["A2", "A2/AEL.01"]);
    let r = abo(&base("1/1", "0/1", "0/1"));
    assert_eq!(r[..2], ["A", "A/O.03 or AEL.01"]);
    // A2/O.01 needs c.804 read as reference: without it c.1061delC could be on O.03.
    let r = abo(&base("1/1", "0/0", "1/1"));
    assert_eq!(r[..2], ["A2", "A2/A2"]);
    let r = abo(&[
        rec("ABO_261", "1/1"),
        rec("ABO_802", "0/0"),
        rec("ABO_803", "0/0"),
        rec("ABO_1061", "1/1"),
    ]);
    assert_eq!(r[..2], ["A", "A/A"]);
    assert!(r[3].contains("ABO*O.03"), "{}", r[3]);
}

/// A2 rests on c.804 read as reference too: with c.804dupG, c.1061delC would
/// be on ABO*O.03. So a reference call there that needs confirmation, or is
/// under the floor, is named, and the subtype and the confidence stay.
#[test]
fn an_a2_names_the_c804_reference_call_it_rests_on() {
    let d = dir("abo-804-reference");
    let abo = |r804: String, n1061: &str| {
        let recs = [
            rec("ABO_261", "1/1"),
            rec("ABO_802", "0/0"),
            rec("ABO_803", "0/0"),
            r804,
            rec("ABO_1061", n1061),
        ];
        run(&d, &recs, None)["ABO"].clone()
    };
    // rec's own GQ and DP come off: the genotype alone.
    let gt_only = || {
        let r = rec("ABO_804", "0/0");
        r.replace("GT:GQ:DP", "GT").replace("0/0:50:30", "0/0")
    };
    let weak = || recf("ABO_804", "GT:GQ:DP", "0/0:3:20");
    let unverified = "confirm by serology or a clinical genotyping lab";
    let weak_note = "ABO c.804dupG: weak call (GQ 3 under 20)";
    // The control: a good reference call adds neither note.
    let good = abo(rec("ABO_804", "0/0"), "1/1");
    assert_eq!(good[..3], ["A2", "A2/A2", "low"]);
    assert!(!good[3].contains(unverified), "{}", good[3]);
    assert!(!good[3].contains("weak call"), "{}", good[3]);
    let r = abo(gt_only(), "1/1");
    assert_eq!(r[..3], good[..3]);
    assert_eq!(r[3].matches(unverified).count(), 1, "{}", r[3]);
    let r = abo(weak(), "1/1");
    assert_eq!(r[..3], good[..3]);
    assert_eq!(r[3].matches(weak_note).count(), 1, "{}", r[3]);
    // A1 is read from c.1061 alone, so c.804's call is not named there.
    for r804 in [gt_only(), weak()] {
        let r = abo(r804, "0/0");
        assert_eq!(r[..3], ["A1", "A1/A1", "low"]);
        assert!(!r[3].contains(unverified), "{}", r[3]);
        assert!(!r[3].contains(weak_note), "{}", r[3]);
    }
}

#[test]
fn another_alt_at_c1061_or_c804_leaves_the_abo_subtype_open() {
    let d = dir("abo-804-1061-stray");
    let abo = |r804: String, r1061: String| {
        let recs = [
            rec("ABO_261", "1/1"),
            rec("ABO_802", "0/0"),
            rec("ABO_803", "0/0"),
            r804,
            r1061,
        ];
        run(&d, &recs, None)["ABO"].clone()
    };
    // The marker's own record with a second ALT added, genotype `gt`.
    let two_alts = |name: &str, alt: &str, gt: &str| {
        let r = rec(name, gt);
        let mut c: Vec<&str> = r.split('\t').collect();
        let both = format!("{},{alt}", c[4]);
        c[4] = &both;
        c.join("\t")
    };
    // Both copies carry c.804dupG, so another ALT at c.1061 makes neither an A.
    let r = abo(rec("ABO_804", "1/1"), two_alts("ABO_1061", "CGG", "0/2"));
    assert_eq!(
        r[..3],
        ["O", "O.03 or AEL.01/O.03 or AEL.01", "low"],
        "{}",
        r[3]
    );
    assert!(
        r[3].contains("ABO*O.03 or ABO*AEL.01 not determined (ABO c.1061delC"),
        "{}",
        r[3]
    );
    // One copy with it: the other one is still an A.
    let r = abo(rec("ABO_804", "0/1"), two_alts("ABO_1061", "CGG", "0/2"));
    assert_eq!(r[..2], ["A", "A/O.03 or AEL.01"], "{}", r[3]);
    // Another ALT at c.804 is not the reference base there: no A1, no A2.
    for r1061 in ["1/1", "0/0"] {
        let r = abo(two_alts("ABO_804", "AT", "0/2"), rec("ABO_1061", r1061));
        assert_eq!(r[..3], ["A", "A/A", "low"], "{r1061}: {}", r[3]);
        assert!(
            r[3].contains("A1 or A2 not determined (ABO c.804dupG"),
            "{r1061}: {}",
            r[3]
        );
    }
    // c.804dupG on one copy, another ALT there on the other, and one
    // c.1061delC without phase: the note gives both reasons.
    let r = abo(two_alts("ABO_804", "AT", "1/2"), rec("ABO_1061", "0/1"));
    assert_eq!(r[..2], ["A", "A/O.03 or AEL.01"], "{}", r[3]);
    for want in [
        "A1 or A2 not determined (ABO c.804dupG",
        "ABO*O.03 or ABO*AEL.01 not determined: without shared phase of c.804dupG and c.1061delC",
    ] {
        assert!(r[3].contains(want), "{want}: {}", r[3]);
    }
    // The controls: without the other ALT both are read.
    let r = abo(rec("ABO_804", "0/0"), rec("ABO_1061", "1/1"));
    assert_eq!(r[..2], ["A2", "A2/A2"]);
    let r = abo(rec("ABO_804", "1/1"), rec("ABO_1061", "1/1"));
    assert_eq!(r[..2], ["O", "O.03/O.03"]);
}

#[test]
fn an_abo_a_allele_reads_low_and_o_or_b_keeps_its_confidence() {
    let d = dir("abo-a-low");
    let reads = || Some(depth(&d, 2.0, &HashMap::new()));
    let t = run(
        &d,
        &[
            rec("ABO_261", "0/1"),
            rec("ABO_802", "0/0"),
            rec("ABO_803", "0/0"),
            rec("ABO_1061", "0/0"),
        ],
        reads(),
    );
    assert_eq!(t["ABO"][..3], ["A1", "A1/O.01", "low"]);
    assert!(t["ABO"][3].contains("an A allele is read from a c.261 insertion"));
    let t = run(
        &d,
        &[
            rec("ABO_261", "0/1"),
            rec("ABO_802", "0/0"),
            rec("ABO_803", "0/1"),
            rec("ABO_796", "0/1"),
        ],
        reads(),
    );
    assert_eq!(t["ABO"][..3], ["B", "B/O.01", "high"]);
    assert!(t["ABO"][3].contains("ABO alleles outside these six variants"));
    assert!(!t["ABO"][3].contains("an A allele is read"));
}

#[test]
fn rows_state_what_dna_cannot_check() {
    let d = dir("limits");
    let t = run(
        &d,
        &reference_records(),
        Some(depth(&d, 2.0, &HashMap::new())),
    );
    assert!(t["RhD"][3].contains("RHD-CE-D hybrids that keep exons 3 to 7"));
    for system in [
        "Vel",
        "Langereis",
        "Junior",
        "H",
        "Secretor",
        "Kell",
        "Kidd",
    ] {
        assert!(
            t[system][3].contains("a null allele the table does not hold"),
            "{system}: {}",
            t[system][3]
        );
    }
    assert!(!t["Lutheran"][3].contains("null allele"));
    // Both deleted: D-, and no D+ limit to state.
    let t = run(&d, &[], Some(depth(&d, 0.0, &HashMap::new())));
    assert!(!t["RhD"][3].contains("RHD-CE-D hybrids"));
}

#[test]
fn a_gvcf_block_that_reaches_a_marker_through_end_is_a_reference_call() {
    let d = dir("block-end");
    let m = read_markers(&markers()).unwrap()["JK_838"].clone();
    let block = |gq: i64, end: i64| {
        format!(
            "{}\t{}\t.\tA\t<*>\t0\t.\tEND={end}\tGT:GQ:MIN_DP\t0/0:{gq}:20\n",
            m.chrom,
            m.pos - 10
        )
    };
    // A block from ten bases before the marker to past it, GQ 3: a weak
    // reference call, the same through the index and a full pass.
    let recs = [block(3, m.pos + 5)];
    assert_eq!(
        site_both_ways(&d, &recs, "JK_838"),
        ("called".to_owned(), Some(0), String::new())
    );
    // Without a BAM, Kidd is read from it (not "not assessed"), at low.
    let t = run(&d, &recs, None);
    assert_eq!(t["Kidd"][..3], ["Jk(a+b-)", "Jka/Jka", "low"]);
    assert!(
        t["Kidd"][3].contains("weak call (GQ 3 under 20)"),
        "{}",
        t["Kidd"][3]
    );
    // GQ 50: the block's call is strong, with incomplete null evidence.
    let t = run(&d, &[block(50, m.pos + 5)], None);
    assert_eq!(t["Kidd"][..3], ["Jk(a+b-)", "Jka/Jka", "medium"]);
    // A block that ends before the marker says nothing about it.
    let recs = [block(50, m.pos - 1)];
    assert_eq!(site_both_ways(&d, &recs, "JK_838").0, "absent");
    assert_eq!(run(&d, &recs, None)["Kidd"][0], "not assessed");
}

#[test]
fn adjacent_reference_blocks_together_cover_a_deletion_marker() {
    let d = dir("block-tiles");
    let m = read_markers(&markers()).unwrap()["VEL_01N01"].clone();
    let last = m.pos + i64::try_from(m.ref_.len()).unwrap() - 1;
    let block = |from: i64, end: i64, gq: i64| {
        format!(
            "{}\t{from}\t.\tA\t<*>\t0\t.\tEND={end}\tGT:GQ:MIN_DP\t0/0:{gq}:20\n",
            m.chrom
        )
    };
    // Two 0/0 blocks meet inside the 18-base Vel marker (a GQ bin change):
    // together they cover every base of it, so it is a reference call.
    let split = m.pos + 7;
    let recs = [
        block(m.pos - 10, split, 50),
        block(split + 1, last + 20, 45),
    ];
    assert_eq!(
        site_both_ways(&d, &recs, "VEL_01N01"),
        ("called".to_owned(), Some(0), String::new())
    );
    // The weaker block sets the call's quality.
    let recs = [block(m.pos - 10, split, 50), block(split + 1, last + 20, 7)];
    let (plain, _) = both_ways(&d, &recs);
    let (sites, _) = read_vcf(&plain.to_string_lossy(), read_markers(&markers()).unwrap()).unwrap();
    assert_eq!(sites["VEL_01N01"].weak, "GQ 7 under 20");
    // A one-base gap between the blocks leaves the marker unread.
    let recs = [
        block(m.pos - 10, split, 50),
        block(split + 2, last + 20, 45),
    ];
    assert_eq!(site_both_ways(&d, &recs, "VEL_01N01").0, "absent");
    // A block that is not 0/0 does not fill the rest.
    let other = format!(
        "{}\t{}\t.\tA\t<*>\t0\t.\tEND={}\tGT:GQ:MIN_DP\t./.:50:20\n",
        m.chrom,
        split + 1,
        last + 20
    );
    let recs = [block(m.pos - 10, split, 50), other];
    assert_ne!(site_both_ways(&d, &recs, "VEL_01N01").0, "called");
}

#[test]
fn a_reference_block_the_caller_failed_in_ft_does_not_call_vel() {
    let d = dir("block-tiles-failed-ft");
    let m = read_markers(&markers()).unwrap()["VEL_01N01"].clone();
    let last = m.pos + i64::try_from(m.ref_.len()).unwrap() - 1;
    let split = m.pos + 7;
    let block = |from: i64, end: i64, ft: &str| {
        format!(
            "{}\t{from}\t.\tA\t<*>\t0\tPASS\tEND={end}\tGT:GQ:MIN_DP:FT\t0/0:50:20:{ft}\n",
            m.chrom
        )
    };
    // One PASS block with depth covers the whole 18-base marker, but the
    // caller failed its genotype: a no call, not a tiled reference call.
    let whole = [block(m.pos, last, "LowQual")];
    assert_eq!(
        site_both_ways(&d, &whole, "VEL_01N01"),
        ("no call".to_owned(), None, "FORMAT/FT LowQual".to_owned())
    );
    assert_eq!(run(&d, &whole, None)["Vel"][0], "not determined");
    // A failed block that tiles part of the marker is excluded the same way.
    let split_recs = [
        block(m.pos - 10, split, "PASS"),
        block(split + 1, last + 20, "LowQual"),
    ];
    let (status, n, note) = site_both_ways(&d, &split_recs, "VEL_01N01");
    assert_eq!(
        (status.as_str(), n, note.as_str()),
        ("no call", None, "FORMAT/FT LowQual")
    );
    // Passing blocks still tile into a reference call.
    let pass = [
        block(m.pos - 10, split, "PASS"),
        block(split + 1, last + 20, "PASS"),
    ];
    assert_eq!(
        site_both_ways(&d, &pass, "VEL_01N01"),
        ("called".to_owned(), Some(0), String::new())
    );
}

#[test]
fn zero_depth_reference_tile_does_not_call_vel_positive() {
    let d = dir("block-tiles-zero-depth");
    let m = read_markers(&markers()).unwrap()["VEL_01N01"].clone();
    let last = m.pos + i64::try_from(m.ref_.len()).unwrap() - 1;
    let split = m.pos + 7;
    let block = |from: i64, end: i64, gq: i64, min_dp: i64| {
        format!(
            "{}\t{from}\t.\tA\t<*>\t0\t.\tEND={end}\tGT:GQ:MIN_DP\t0/0:{gq}:{min_dp}\n",
            m.chrom
        )
    };
    // Mixed-depth adjacent 0/0 blocks: MIN_DP 20 on the first, MIN_DP 0 on the second.
    // The zero-depth tile must be excluded so VEL_01N01 is not called and Vel stays undetermined.
    let mixed = [
        block(m.pos - 10, split, 50, 20),
        block(split + 1, last + 20, 0, 0),
    ];
    let (status, n, note) = site_both_ways(&d, &mixed, "VEL_01N01");
    assert_eq!((status.as_str(), n), ("no call", None), "{note}");
    assert!(
        note.contains("MIN_DP 0: the block has no read at one or more of its positions"),
        "{note}"
    );
    assert_eq!(run(&d, &mixed, None)["Vel"][0], "not determined");
    // A DP 0 tile is excluded the same way.
    let dp_zero = [
        block(m.pos - 10, split, 50, 20),
        format!(
            "{}\t{}\t.\tA\t<*>\t0\t.\tEND={}\tGT:GQ:DP\t0/0:0:0\n",
            m.chrom,
            split + 1,
            last + 20
        ),
    ];
    let (status, n, note) = site_both_ways(&d, &dp_zero, "VEL_01N01");
    assert_eq!((status.as_str(), n), ("no call", None), "{note}");
    assert!(note.contains("no reads (DP 0)"), "{note}");
    assert_eq!(run(&d, &dp_zero, None)["Vel"][0], "not determined");
    // Adjacent positive-depth tiles stay eligible (even if a zero-depth block also overlaps).
    let positive_overlap = [
        block(m.pos - 10, split, 50, 20),
        block(split + 1, last + 20, 0, 0),
        block(split + 1, last + 20, 45, 1),
    ];
    assert_eq!(
        site_both_ways(&d, &positive_overlap, "VEL_01N01"),
        ("called".to_owned(), Some(0), String::new())
    );
}

#[test]
fn complete_reference_tiles_replace_other_no_call_but_not_doubt_or_alt() {
    let d = dir("block-tiles-other-nocall");
    let m = read_markers(&markers()).unwrap()["VEL_01N01"].clone();
    let last = m.pos + i64::try_from(m.ref_.len()).unwrap() - 1;
    let split = m.pos + 7;
    let block = |from: i64, end: i64| {
        format!(
            "{}\t{from}\t.\tA\t<*>\t0\t.\tEND={end}\tGT:GQ:MIN_DP\t0/0:50:20\n",
            m.chrom
        )
    };
    let own_other = format!(
        "{}\t{}\t.\t{}\t.\t0\tPASS\t.\tGT\t./.\n",
        m.chrom,
        m.pos,
        &m.ref_[..1]
    );
    // Two covering reference blocks plus an own-position ./. ALT=. record:
    // complete tiling replaces the Other no-call with a reference call.
    let covered = [
        block(m.pos - 10, split),
        own_other.clone(),
        block(split + 1, last + 20),
    ];
    assert_eq!(
        site_both_ways(&d, &covered, "VEL_01N01"),
        ("called".to_owned(), Some(0), String::new())
    );
    // Without complete tile coverage, the existing Other reading stays.
    let gapped = [
        block(m.pos - 10, split),
        own_other,
        block(split + 2, last + 20),
    ];
    assert_eq!(
        site_both_ways(&d, &gapped, "VEL_01N01"),
        ("no call".to_owned(), None, "genotype ./.".to_owned())
    );
    // An own-position Doubt reading (names the marker ALT with ./.) still takes precedence.
    let own_doubt = format!(
        "{}\t{}\t.\t{}\t{}\t0\tPASS\t.\tGT\t./.\n",
        m.chrom, m.pos, m.ref_, m.alt
    );
    let with_doubt = [
        block(m.pos - 10, split),
        own_doubt,
        block(split + 1, last + 20),
    ];
    assert_eq!(
        site_both_ways(&d, &with_doubt, "VEL_01N01"),
        ("no call".to_owned(), None, "genotype ./.".to_owned())
    );
    // An own-position Alt reading still takes precedence over reference tiles.
    let own_alt = format!(
        "{}\t{}\t.\t{}\t{}\t50\tPASS\t.\tGT:GQ:DP\t0/1:50:30\n",
        m.chrom, m.pos, m.ref_, m.alt
    );
    let with_alt = [
        block(m.pos - 10, split),
        own_alt,
        block(split + 1, last + 20),
    ];
    assert_eq!(
        site_both_ways(&d, &with_alt, "VEL_01N01"),
        ("called".to_owned(), Some(1), String::new())
    );
}

#[test]
fn a_weak_subgroup_call_is_named_and_h_deficiency_is_reported_without_abo_markers() {
    let d = dir("abo-1061-bombay");
    let reads = || Some(depth(&d, 2.0, &HashMap::new()));
    // A weak c.1061delC call under an A allele is named in the note, once.
    let t = run(
        &d,
        &[
            rec("ABO_261", "0/1"),
            rec("ABO_802", "0/0"),
            rec("ABO_803", "0/0"),
            recf("ABO_1061", "GT:GQ:DP", "0/0:3:30"),
        ],
        reads(),
    );
    assert_eq!(t["ABO"][2], "low");
    assert!(
        t["ABO"][3].contains("ABO c.1061delC: weak call (GQ 3 under 20)"),
        "{}",
        t["ABO"][3]
    );
    let t = run(&d, &[rec("FUT1_01N36", "1/1")], None);
    assert_eq!(t["H"][0], "H-");
    assert_eq!(
        t["ABO"][..2],
        ["H-deficient (Bombay subtype not determined)", "."]
    );
}

/// A gVCF reference block (or a call) with an explicit depth of 0 holds no
/// read: it is a no call, not a reference genotype, even with the BAM's
/// depth beside it. ABO, Kell and Duffy from zero-depth blocks are not
/// determined (not O, K-k+, Fy(a+b-)); the same blocks with reads are read.
#[test]
fn zero_depth_blocks_and_calls_are_no_calls() {
    let d = dir("zero-depth");
    let reads = || Some(depth(&d, 2.0, &HashMap::new()));
    let ms = read_markers(&markers()).unwrap();
    let systems = ["ABO", "Kell", "Duffy"];
    let blocks = |smp: &str| -> Vec<String> {
        let mut v: Vec<(String, i64, String)> = ms
            .values()
            .filter(|m| systems.contains(&m.system.as_str()))
            .map(|m| {
                let base = &m.ref_[..1];
                (
                    m.chrom.clone(),
                    m.pos,
                    format!(
                        "{}\t{}\t.\t{base}\t<*>\t0\t.\tEND={}\tGT:GQ:MIN_DP\t{smp}\n",
                        m.chrom,
                        m.pos,
                        m.pos + m.ref_.len() as i64 - 1
                    ),
                )
            })
            .collect();
        v.sort();
        v.into_iter().map(|(_, _, l)| l).collect()
    };
    for smp in ["0/0:0:0", "0/0:50:0", "0/0:.:0"] {
        let t = run(&d, &blocks(smp), reads());
        for system in systems {
            assert_eq!(t[system][0], "not determined", "{system} from blocks {smp}");
        }
        let ev = std::fs::read_to_string(d.join("e.tsv")).unwrap();
        let row = ev.lines().find(|l| l.contains("\tKEL_578\t")).unwrap();
        // A block's MIN_DP is its minimum: the note does not claim zero
        // reads at the marker, only that coverage there is not established.
        assert!(
            row.contains("MIN_DP 0: the block has no read at one or more of its positions, so it does not establish coverage at this marker"),
            "{row}"
        );
        assert!(!row.contains("no reads"), "{row}");
    }
    // Controls: the same blocks with reads are reference calls.
    let t = run(&d, &blocks("0/0:50:30"), reads());
    assert_eq!(t["ABO"][0], "O");
    assert!(t["Kell"][0].starts_with("K-k+"), "{}", t["Kell"][0]);
    assert_eq!(t["Duffy"][0], "Fy(a+b-)");
    // A call with DP 0 is a no call too; with DP 1 it stays a weak call.
    let kel = |smp: &str| run(&d, &[recf("KEL_578", "GT:GQ:DP", smp)], reads());
    let t = kel("0/1:30:0");
    assert!(
        t["Kell"][0].starts_with("not determined"),
        "{}",
        t["Kell"][0]
    );
    let t = kel("0/1:30:1");
    assert!(t["Kell"][0].starts_with("K+k+"), "{}", t["Kell"][0]);
}

/// An upstream deletion called with DP 0 has no read behind it: it does not
/// veto the marker's own covered record (KEL c.578 0/1 stays K+k+ evidence),
/// and is the site's note only when it is the only evidence. With reads, the
/// deletion still vetoes the site. Through the index and a full pass.
#[test]
fn a_zero_depth_upstream_deletion_does_not_hide_the_marker_record() {
    let d = dir("zero-depth-span");
    let m = &read_markers(&markers()).unwrap()["KEL_578"];
    let del = |dp: &str| {
        format!(
            "{}\t{}\t.\tCG\tC\t50\tPASS\t.\tGT:GQ:DP\t0/1:50:{dp}\n",
            m.chrom,
            m.pos - 1
        )
    };
    let kel = recf("KEL_578", "GT:GQ:DP", "0/1:50:30");
    let (status, n, note) = site_both_ways(&d, &[del("0"), kel.clone()], "KEL_578");
    assert_eq!((status.as_str(), n), ("called", Some(1)), "{note}");
    // The only evidence: a no call that names the deletion and its depth.
    let (status, n, note) = site_both_ways(&d, &[del("0")], "KEL_578");
    assert_eq!((status.as_str(), n), ("no call", None), "{note}");
    assert!(
        note.contains("spans this site, with no reads (DP 0)"),
        "{note}"
    );
    // Control: a deletion with reads still vetoes the site.
    let (status, n, note) = site_both_ways(&d, &[del("30"), kel], "KEL_578");
    assert_eq!((status.as_str(), n), ("no call", None), "{note}");
    assert!(note.contains("spans this site"), "{note}");
}

/// Red first: with c.796C>A unread, B rested on c.803G>C alone, the
/// c.796/c.803 check could not run, and the row still read high with no
/// word about it.
#[test]
fn a_b_without_c796_says_so_and_is_not_high() {
    let d = dir("abo-b-796");
    let reads = || Some(depth(&d, 2.0, &HashMap::new()));
    let t = run(
        &d,
        &[
            rec("ABO_261", "0/1"),
            rec("ABO_802", "0/0"),
            rec("ABO_803", "0/1"),
            rec("ABO_796", "./."),
        ],
        reads(),
    );
    assert_eq!(t["ABO"][..3], ["B", "B/O.01", "medium"]);
    assert!(
        t["ABO"][3].contains("ABO c.796C>A: no call: B read from c.803G>C alone"),
        "{:?}",
        t["ABO"]
    );
    // An O/O person needs no B check.
    let t = run(
        &d,
        &[
            rec("ABO_261", "0/0"),
            rec("ABO_802", "0/0"),
            rec("ABO_803", "0/0"),
            rec("ABO_796", "./."),
        ],
        reads(),
    );
    assert!(!t["ABO"][3].contains("B read from"), "{:?}", t["ABO"]);
    let _ = std::fs::remove_dir_all(&d);
}

/// Red first: ABCG2 c.421C>A (Q141K, rs2231142), the weak Jra allele
/// ABCG2*01W.01, was named only as "another allele" at the c.420dup null
/// row, and the Junior row read Jr(a+) with high confidence.
#[test]
fn the_weak_jra_allele_q141k_is_read_beside_the_nulls() {
    let d = dir("jr-weak");
    let q141k = |gt: &str| format!("chr4\t88131171\t.\tG\tT\t50\tPASS\t.\tGT:GQ:DP\t{gt}:50:30\n");
    // Reference calls everywhere but at the records given.
    let junior = |recs: &[String]| {
        let at = |r: &str| r.splitn(3, '\t').take(2).collect::<Vec<_>>().join(":");
        let given: Vec<String> = recs.iter().map(|r| at(r)).collect();
        let mut all: Vec<String> = reference_records()
            .into_iter()
            .filter(|r| !given.contains(&at(r)))
            .collect();
        all.extend(recs.iter().cloned());
        run(&d, &all, Some(depth(&d, 2.0, &HashMap::new())))["Junior"].clone()
    };

    let both = junior(&[q141k("1/1")]);
    assert_eq!(both[0], "Jr(a+w) possible", "{both:?}");
    assert_eq!(both[2], "medium", "{both:?}");
    assert!(both[3].contains("ABCG2 c.421C>A (p.Gln141Lys)"), "{both:?}");
    assert!(!both[3].contains("another allele"), "{both:?}");

    let with_null = junior(&[q141k("0/1"), rec("JR_01N01", "0/1")]);
    assert_eq!(with_null[..3], ["Jr(a+w) possible", "Jra/null", "medium"]);
    assert!(with_null[3].contains("phase not read"), "{with_null:?}");

    let one = junior(&[q141k("0/1")]);
    assert_eq!(one[..3], ["Jr(a+)", "Jra/Jra", "high"]);
    assert!(
        one[3].contains("on one copy; the other copy makes Jra"),
        "{one:?}"
    );

    let none = junior(&[q141k("0/0")]);
    assert_eq!(none[..3], ["Jr(a+)", "Jra/Jra", "high"]);
    assert!(!none[3].contains("on one copy"), "{none:?}");
    let _ = std::fs::remove_dir_all(&d);
}

/// Overlapping ALT alleles at the shared JR_01N15 / JR_421 position must be
/// rejected by check_markers, while the shipped disjoint GT / T pair stays valid.
#[test]
fn check_markers_rejects_overlapping_alt_at_jr_weak_position() {
    assert_eq!(
        check_markers(&markers(), Some(&cn_loci())).unwrap(),
        Vec::<String>::new()
    );
    let d = dir("jr-weak-alt-overlap");
    let orig = std::fs::read_to_string(markers()).unwrap();
    for bad_alt in ["T", "GT,T"] {
        let mut replaced = false;
        let mutated: String = orig
            .lines()
            .map(|line| {
                let mut cols: Vec<&str> = line.split('\t').collect();
                if cols.len() > 7 && cols[5] == "JR_01N15" {
                    cols[7] = bad_alt;
                    replaced = true;
                    cols.join("\t")
                } else {
                    line.to_owned()
                }
            })
            .collect::<Vec<_>>()
            .join("\n")
            + "\n";
        assert!(replaced, "JR_01N15 row not found");
        let path = d.join(format!("markers_{}.tsv", bad_alt.replace(',', "_")));
        std::fs::write(&path, mutated).unwrap();
        let issues = check_markers(path.to_str().unwrap(), Some(&cn_loci())).unwrap();
        assert!(
            issues.iter().any(|m| m.contains("sites at one position")
                && m.contains("JR_01N15")
                && m.contains("JR_421")),
            "expected overlapping ALT ({bad_alt}) to be rejected, got {issues:?}"
        );
    }
    let _ = std::fs::remove_dir_all(&d);
}

/// A `|` genotype without a phase set (PS) is a statistical phaser's or an
/// imputation server's guess, not read-backed phase: it reads as unphased.
/// Two rare nulls on "opposite" copies give no null phenotype, and the Duffy
/// GATA box and the A2 marker are not placed. The same calls with one PS
/// keep their phased reading.
#[test]
fn phase_without_a_phase_set_reads_as_unphased() {
    let d = dir("phase-needs-ps");
    let markers = read_markers(&markers()).unwrap();
    let h = |gt1: &str, gt2: &str, fmt: &str| {
        let records: Vec<_> = markers
            .values()
            .filter(|m| m.system == "H")
            .map(|m| match m.name.as_str() {
                "FUT1_01N01" => recf(&m.name, fmt, gt1),
                "FUT1_01N02" => recf(&m.name, fmt, gt2),
                _ => rec(&m.name, "0/0"),
            })
            .collect();
        run(&d, &records, None)
    };
    for (gt1, gt2, fmt) in [("1|0:.", "0|1:.", "GT:PS"), ("1|0", "0|1", "GT")] {
        let result = h(gt1, gt2, fmt);
        assert_eq!(result["H"][0], "not determined", "{gt1} and {gt2}");
        assert!(result["H"][3].contains("phase does not resolve"));
        assert_ne!(result["ABO"][0], "Oh (Bombay)");
    }
    assert_eq!(h("1|0:50", "0|1:50", "GT:PS")["H"][0], "H-");

    let duffy = |fy: &str, gata: &str| {
        run(
            &d,
            &[
                recf("FY_GATA", "GT:PS", gata),
                recf("FY_125", "GT:PS", fy),
                recf("FY_265", "GT:PS", "0/0:."),
            ],
            Some(depth(&d, 2.0, &HashMap::new())),
        )["Duffy"]
            .clone()
    };
    let r = duffy("0|1:.", "1|0:.");
    assert_eq!(
        r[..3],
        [
            "Fy(a+b-); phase not read: Fy(a-b+), FY*A GATA/FY*B, if the GATA change is on FY*A",
            "FY*A/FY*B GATA",
            "low"
        ],
        "{r:?}"
    );
    assert!(r[3].contains("possible alternative: Fy(a-b+) (FY*A GATA/FY*B)"));
    assert_eq!(
        duffy("0|1:7", "1|0:7")[..3],
        ["Fy(a-b+)", "FY*A GATA/FY*B", "high"]
    );

    let abo = |a261: &str, a1061: &str| {
        run(
            &d,
            &[
                recf("ABO_261", "GT:PS", a261),
                rec("ABO_802", "0/0"),
                rec("ABO_803", "0/0"),
                rec("ABO_804", "0/0"),
                recf("ABO_1061", "GT:PS", a1061),
            ],
            None,
        )["ABO"]
            .clone()
    };
    let unresolved = abo("0|1:.", "0|1:.");
    assert_eq!(unresolved[..3], ["A", "A/O.01", "low"], "{unresolved:?}");
    assert!(unresolved[3].contains("ABO*O.01.22"));
    assert_eq!(abo("0|1:7", "0|1:7")[..3], ["A2", "A2/O.01", "low"]);
}

#[test]
fn rhd_depth_gives_a_dosage_not_a_phase() {
    let d = dir("rhd-dosage");
    let markers = [rec("RHD_PSI_DUP", "0/0"), rec("RHD_PSI_609", "0/0")];
    // One copy on each chromosome and a duplication opposite a deletion
    // give the same depth: the genotype says the phase is not resolved.
    let two = run(&d, &markers, Some(depth(&d, 2.0, &HashMap::new())));
    assert_eq!(two["RhD"][0], "D+");
    assert_eq!(
        two["RhD"][1],
        "RHD/RHD (RHD copies by read depth 2.00, phase not resolved)"
    );
    assert!(
        two["RhD"][3].contains("a duplication on one with a deletion on the other"),
        "{}",
        two["RhD"][3]
    );
    // Near three copies there are not two slots to fill.
    let three = run(&d, &markers, Some(depth(&d, 3.1, &HashMap::new())));
    assert_eq!(three["RhD"][0], "D+");
    assert_eq!(
        three["RhD"][1],
        "3 RHD copies by read depth (3.10); which chromosome carries each copy is not known"
    );
    assert!(!three["RhD"][1].contains("RHD/RHD"));
    // One copy has nothing to phase.
    let one = run(&d, &markers, Some(depth(&d, 1.0, &HashMap::new())));
    assert_eq!(
        one["RhD"][1],
        "RHD/RHD deleted (RHD copies by read depth 1.00)"
    );
}

/// The systems of one report in its row order.
fn order(d: &Path) -> Vec<String> {
    std::fs::read_to_string(d.join("t.tsv"))
        .unwrap()
        .lines()
        .skip(1)
        .map(|l| l.split('\t').next().unwrap().to_owned())
        .collect()
}

/// Dombrock's own limit: the variant alleles the step looks for, and those
/// it does not.
const DOMBROCK_LIMIT: &str = "a prediction from the antigen markers: of the variant alleles only Hy- (c.323G>T) and Jo(a-) (c.350C>T) are looked for; null alleles (Gy(a-)) and other variant alleles (for example DOYA-, DOMR-, DOLG-) are not read";

/// Hy- (ART4 c.323G>T on both copies) and Jo(a-) (c.350C>T) lose a
/// high-prevalence Dombrock antigen: the row says so and is listed first.
/// One copy is named in the note; the reference reads as before.
#[test]
fn dombrock_reads_hy_and_jo_a() {
    let d = dir("dombrock");
    let dp = || Some(depth(&d, 2.0, &HashMap::new()));
    let t = run(&d, &reference_with(&[("DO_323", "1/1")]), dp());
    assert_eq!(t["Dombrock"][0], "Do(a-b+) Hy-", "{:?}", t["Dombrock"]);
    assert!(
        t["Dombrock"][3].contains("lacks Hy, carried by most people (high prevalence)"),
        "{:?}",
        t["Dombrock"]
    );
    assert_eq!(order(&d)[0], "Dombrock");

    let t = run(&d, &reference_with(&[("DO_350", "1/1")]), dp());
    assert_eq!(t["Dombrock"][0], "Do(a-b+) Jo(a-)", "{:?}", t["Dombrock"]);
    assert!(
        t["Dombrock"][3].contains("lacks Joa"),
        "{:?}",
        t["Dombrock"]
    );

    let t = run(&d, &reference_with(&[("DO_350", "0/1")]), dp());
    assert_eq!(t["Dombrock"][0], "Do(a-b+)");
    assert!(
        t["Dombrock"][3].contains("one copy of ART4 c.350C>T (Jo(a-) needs two)"),
        "{:?}",
        t["Dombrock"]
    );
    assert_ne!(order(&d)[0], "Dombrock");

    let t = run(&d, &reference_records(), dp());
    assert_eq!(t["Dombrock"][..3], ["Do(a-b+)", "Dob/Dob", "high"]);
    assert_eq!(t["Dombrock"][3], DOMBROCK_LIMIT);
}

/// The note never contradicts its own row: beside a `Hy-` or `Jo(a-)`
/// phenotype it does not say variant alleles go unread, and with a site that
/// has no call it does not say that allele was read.
#[test]
fn dombrock_note_agrees_with_the_hy_and_jo_a_calls() {
    let d = dir("dombrock-note");
    for (name, antigen, minus) in [("DO_323", "Hy", "Hy-"), ("DO_350", "Joa", "Jo(a-)")] {
        for (gt, phenotype) in [
            ("1/1", format!("Do(a-b+) {minus}")),
            ("0/1", "Do(a-b+)".to_owned()),
            ("", "Do(a-b+)".to_owned()),
        ] {
            let t = run(&d, &reference_with(&[(name, gt)]), None);
            let row = &t["Dombrock"];
            assert_eq!(row[0], phenotype, "{name} {gt}: {row:?}");
            assert_eq!(row[3].matches(DOMBROCK_LIMIT).count(), 1, "{row:?}");
            assert!(
                !row[3].contains("null and variant alleles are not read"),
                "{row:?}"
            );
            assert_eq!(
                row[3].contains(&format!("{antigen} not read; ")),
                gt.is_empty(),
                "{row:?}"
            );
        }
    }
}

/// The reference genotypes with `over` in place of some markers'; the
/// markers set to `""` get no record.
fn reference_with(over: &[(&str, &str)]) -> Vec<String> {
    read_markers(&markers())
        .unwrap()
        .values()
        .filter_map(|m| {
            let gt = over
                .iter()
                .find(|(n, _)| *n == m.name)
                .map_or("0/0", |(_, g)| *g);
            (!gt.is_empty()).then(|| rec(&m.name, gt))
        })
        .collect()
}

/// Two Kell null copies silence Kpc with the other antigens, so the row
/// lacks Ku and names anti-Ku, whatever c.842 reads. An unverified call keeps
/// that note beside its own request to confirm; one null copy names none.
#[test]
fn a_kell_null_names_anti_ku_beside_kp_c_and_low_confidence() {
    let d = dir("kell-null-antibody");
    let null = read_markers(&markers())
        .unwrap()
        .values()
        .find(|m| m.system == "Kell" && m.is_null())
        .unwrap()
        .name
        .clone();
    let anti = "a person who lacks Ku can make anti-Ku: a lab confirms the type by serology";
    for kpc in ["0/0", "0/1", "1/1"] {
        let t = run(
            &d,
            &reference_with(&[(&null, "1/1"), ("KEL_842", kpc)]),
            None,
        );
        assert_eq!(
            t["Kell"][..3],
            ["K-k- Kp(a-b-) Js(a-b-)", "null/null", "high"],
            "{kpc}"
        );
        assert!(t["Kell"][3].contains(anti), "{}", t["Kell"][3]);
    }
    let gt_only = reference_with(&[(&null, "1/1")])
        .iter()
        .map(|r| r.replace("GT:GQ:DP", "GT").replace(":50:30", ""))
        .collect::<Vec<_>>();
    let t = run(&d, &gt_only, None);
    assert_eq!(t["Kell"][2], "low");
    assert!(
        t["Kell"][3].contains(anti)
            && t["Kell"][3].contains("confirm by serology or a clinical genotyping lab"),
        "{}",
        t["Kell"][3]
    );
    let t = run(
        &d,
        &reference_with(&[(&null, "0/1"), ("KEL_842", "0/1")]),
        None,
    );
    assert!(!t["Kell"][3].contains("anti-Ku"), "{}", t["Kell"][3]);
}

#[test]
fn kell_reads_kp_c_at_c_842() {
    let d = dir("kpc");
    let t = run(&d, &reference_with(&[("KEL_842", "1/1")]), None);
    assert_eq!(
        t["Kell"][..3],
        ["K-k+ Kp(a-b-c+) Js(a-b+)", "k/k Kpc/Kpc Jsb/Jsb", "high"]
    );
    assert!(t["Kell"][3].contains("lacks Kpb"), "{}", t["Kell"][3]);
    let t = run(
        &d,
        &reference_with(&[("KEL_841", "0/1"), ("KEL_842", "0/1")]),
        None,
    );
    assert_eq!(
        t["Kell"][..2],
        ["K-k+ Kp(a+b-c+) Js(a-b+)", "k/k Kpa/Kpc Jsb/Jsb"]
    );
    assert!(t["Kell"][3].contains("lacks Kpb"), "{}", t["Kell"][3]);
    let t = run(&d, &reference_with(&[("KEL_842", "0/1")]), None);
    assert_eq!(
        t["Kell"][..2],
        ["K-k+ Kp(a-b+c+) Js(a-b+)", "k/k Kpb/Kpc Jsb/Jsb"]
    );
    // c.842 not read: Kp is read from c.841 alone, at medium confidence.
    let t = run(
        &d,
        &reference_with(&[("KEL_841", "0/1"), ("KEL_842", "")]),
        None,
    );
    assert_eq!(
        t["Kell"][..3],
        ["K-k+ Kp(a+b+) Js(a-b+)", "k/k Kpa/Kpb Jsb/Jsb", "medium"]
    );
    assert!(t["Kell"][3].contains("Kpc not read"), "{}", t["Kell"][3]);
    // A reference genome reads as before.
    let t = run(&d, &reference_with(&[]), None);
    assert_eq!(
        t["Kell"][..3],
        ["K-k+ Kp(a-b+) Js(a-b+)", "k/k Kpb/Kpb Jsb/Jsb", "high"]
    );
}

/// A genotyping array call, or a call with neither GQ nor DP, is not a
/// read-supported genotype: the row it decides reads low, with a note to
/// confirm it. A sequencing call with GQ and DP keeps its level.
#[test]
fn array_and_gt_only_calls_read_low_with_a_confirmation_note() {
    let d = dir("unverified");
    let m = read_markers(&markers()).unwrap()["JK_01N06"].clone();
    let raw = |fmt: &str, smp: &str| {
        format!(
            "{}\t{}\t.\t{}\t{}\t50\tPASS\t.\t{fmt}\t{smp}\n",
            m.chrom, m.pos, m.ref_, m.alt
        )
    };
    let kidd = |head: &str, record: String| {
        let vcf = d.join("u.vcf");
        std::fs::write(&vcf, format!("{head}{record}")).unwrap();
        let files = Files {
            vcf: vcf.to_string_lossy().into_owned(),
            markers: markers(),
            depth: None,
            cn_loci: Some(cn_loci()),
            out: d.join("u.tsv").to_string_lossy().into_owned(),
            evidence: d.join("ue.tsv").to_string_lossy().into_owned(),
        };
        report(&files).unwrap();
        std::fs::read_to_string(&files.out)
            .unwrap()
            .lines()
            .find(|l| l.starts_with("Kidd\t"))
            .unwrap()
            .split('\t')
            .map(str::to_owned)
            .collect::<Vec<_>>()
    };
    let chip = HEAD.replace("#CHROM", "##source=OwnGenome-chip-to-vcf\n#CHROM");
    let confirm = "confirm by serology or a clinical genotyping lab";

    let seq = kidd(HEAD, raw("GT:GQ:DP", "1/1:50:30"));
    assert_eq!(seq[1..4], ["Jk(a-b-)", "null/null", "high"], "{seq:?}");
    assert!(!seq[4].contains(confirm), "{seq:?}");

    let gt_only = kidd(HEAD, raw("GT", "1/1"));
    assert_eq!(
        gt_only[1..4],
        ["Jk(a-b-)", "null/null", "low"],
        "{gt_only:?}"
    );
    assert!(
        gt_only[4].contains(&format!("no read quality (no GQ or DP): {confirm}")),
        "{gt_only:?}"
    );

    for record in [raw("GT", "1/1"), raw("GT:GQ:DP", "1/1:50:30")] {
        let array = kidd(&chip, record);
        assert_eq!(array[1..4], ["Jk(a-b-)", "null/null", "low"], "{array:?}");
        assert!(
            array[4].contains(&format!("genotyping array call: {confirm}")),
            "{array:?}"
        );
    }
}

/// c.841C>T and c.842G>A on one copy (one phase set, the ALT on the same
/// haplotype) read a stop codon there: that copy carries neither Kpa nor
/// Kpc, so Kp is withheld. Opposite haplotypes of one phase set keep the
/// one-each reading. Without a shared phase set it is the likely reading
/// only: low confidence, with the other arrangement in the note.
#[test]
fn kell_withholds_kp_when_both_changes_sit_on_one_copy() {
    let d = dir("kpc-cis");
    let kell = |fmt: &str, c841: &str, c842: &str| {
        let mut records = reference_with(&[("KEL_841", ""), ("KEL_842", "")]);
        records.push(recf("KEL_841", fmt, c841));
        records.push(recf("KEL_842", fmt, c842));
        run(&d, &records, None)["Kell"].clone()
    };
    for (a, b) in [("0|1:7", "0|1:7"), ("1|0:7", "1|0:7")] {
        let t = kell("GT:PS", a, b);
        assert_eq!(
            t[..3],
            ["K-k+ Kp not determined Js(a-b+)", "k/k Jsb/Jsb", "low"],
            "{a} {b}: {t:?}"
        );
        assert!(t[3].contains("on the same copy"), "{t:?}");
        assert!(!t[3].contains("lacks"), "{t:?}");
    }
    for (a, b) in [("0|1:7", "1|0:7"), ("1|0:7", "0|1:7")] {
        let t = kell("GT:PS", a, b);
        assert_eq!(
            t[..3],
            ["K-k+ Kp(a+b-c+) Js(a-b+)", "k/k Kpa/Kpc Jsb/Jsb", "high"],
            "{a} {b}: {t:?}"
        );
        assert!(t[3].contains("lacks Kpb"), "{t:?}");
        assert!(!t[3].contains("phase does not show"), "{t:?}");
    }
    for (fmt, a, b) in [
        ("GT:PS", "0|1:7", "0|1:8"),
        ("GT:PS", "0|1:.", "0|1:."),
        ("GT", "0|1", "0|1"),
        ("GT", "0/1", "0/1"),
    ] {
        let t = kell(fmt, a, b);
        assert_eq!(
            t[..3],
            ["K-k+ Kp(a+b-c+) Js(a-b+)", "k/k Kpa/Kpc Jsb/Jsb", "low"],
            "{fmt} {a} {b}: {t:?}"
        );
        assert!(t[3].contains("lacks Kpb"), "{t:?}");
        assert!(
            t[3].contains(
                "phase does not show that KEL c.841C>T and KEL c.842G>A sit on opposite copies"
            ) && t[3].contains("the other copy would carry Kpb"),
            "{t:?}"
        );
    }
}

/// Two established null copies leave no Kell antigen on the red cells,
/// wherever the Kp changes sit: Kp is not withheld and the genotype is
/// null/null.
#[test]
fn two_kell_null_copies_win_over_kp_changes_on_one_copy() {
    let d = dir("kpc-null");
    let kell = |fmt: &str, c841: &str, c842: &str| {
        let mut records = reference_with(&[("KEL_841", ""), ("KEL_842", ""), ("KEL_02N03", "1/1")]);
        records.push(recf("KEL_841", fmt, c841));
        records.push(recf("KEL_842", fmt, c842));
        run(&d, &records, None)["Kell"].clone()
    };
    let plain = run(&d, &reference_with(&[("KEL_02N03", "1/1")]), None)["Kell"].clone();
    assert_eq!(
        plain[..2],
        ["K-k- Kp(a-b-) Js(a-b-)", "null/null"],
        "{plain:?}"
    );
    for (fmt, a, b) in [
        ("GT:PS", "0|1:7", "0|1:7"),
        ("GT:PS", "0|1:7", "1|0:7"),
        ("GT", "0/1", "0/1"),
        ("GT", "1/1", "0/1"),
    ] {
        let t = kell(fmt, a, b);
        assert_eq!(t[..2], plain[..2], "{fmt} {a} {b}: {t:?}");
        assert!(!t[3].contains("phase does not show"), "{t:?}");
    }
}

/// Two reference records at one marker: the one with read quality decides,
/// then the one that is not weak, whichever comes first in the file.
#[test]
fn the_order_of_two_reference_calls_does_not_change_the_confidence() {
    let d = dir("reference-order");
    let m = read_markers(&markers()).unwrap()["JK_838"].clone();
    // Written here, not with `recf`, which adds a GQ and a DP to a bare GT.
    let kidd = |calls: &[(&str, &str)]| {
        let mut records = reference_with(&[("JK_838", "")]);
        records.extend(calls.iter().map(|(fmt, smp)| {
            format!(
                "{}\t{}\t.\t{}\t{}\t50\tPASS\t.\t{fmt}\t{smp}\n",
                m.chrom, m.pos, m.ref_, m.alt
            )
        }));
        run(&d, &records, None)["Kidd"].clone()
    };
    let good = ("GT:GQ:DP", "0/0:50:30");
    let alone = kidd(&[good]);
    assert_eq!(alone[2], "high", "{alone:?}");
    assert_eq!(kidd(&[("GT", "0/0")])[2], "low");
    for other in [
        ("GT", "0/0"),
        ("GT:GQ:DP", "0/0:5:30"),
        ("GT:GQ:DP", "0/0:50:2"),
    ] {
        assert_eq!(kidd(&[good, other]), alone, "{other:?} last");
        assert_eq!(kidd(&[other, good]), alone, "{other:?} first");
    }
    // Neither supports the call: still one answer, and not a high one.
    let (a, b) = (("GT:GQ:DP", "0/0:5:30"), ("GT", "0/0"));
    assert_eq!(kidd(&[a, b]), kidd(&[b, a]));
    assert_eq!(kidd(&[a, b])[2], "low");
}

/// Two reference blocks that only together cover a marker: the call is as
/// good as its worst block, so one with neither GQ nor DP leaves it
/// unverified, in either order. A block the others make unnecessary does not.
#[test]
fn a_needed_reference_block_without_quality_leaves_the_call_unverified() {
    let d = dir("block-no-quality");
    let m = read_markers(&markers()).unwrap()["VEL_01N01"].clone();
    let last = m.pos + i64::try_from(m.ref_.len()).unwrap() - 1;
    let split = m.pos + 7;
    let block = |from: i64, end: i64, quality: bool| {
        let (fmt, smp) = if quality {
            ("GT:GQ:MIN_DP", "0/0:50:20")
        } else {
            ("GT", "0/0")
        };
        format!(
            "{}\t{from}\t.\tA\t<*>\t0\t.\tEND={end}\t{fmt}\t{smp}\n",
            m.chrom
        )
    };
    let vel = |records: &[String]| {
        report_both_ways(&d, records)
            .0
            .lines()
            .find(|l| l.starts_with("Vel\t"))
            .unwrap()
            .split('\t')
            .map(str::to_owned)
            .collect::<Vec<_>>()
    };
    let others: Vec<String> = read_markers(&markers())
        .unwrap()
        .values()
        .filter(|x| x.system == "Vel" && x.name != m.name)
        .map(|x| rec(&x.name, "0/0"))
        .collect();
    let with = |tiles: &[String]| [others.clone(), tiles.to_vec()].concat();
    for (left, right) in [(true, false), (false, true), (false, false)] {
        let t = vel(&with(&[
            block(m.pos - 10, split, left),
            block(split + 1, last + 20, right),
        ]));
        assert_eq!(t[1..4], ["Vel+", "Vel/Vel", "low"], "{t:?}");
        assert!(
            t[4].contains("no read quality (no GQ or DP): confirm"),
            "{t:?}"
        );
    }
    let good = [
        block(m.pos - 10, split, true),
        block(split + 1, last + 20, true),
    ];
    let extra = block(m.pos + 2, m.pos + 5, false);
    for tiles in [good.to_vec(), vec![good[0].clone(), extra, good[1].clone()]] {
        let t = vel(&with(&tiles));
        assert_eq!(t[1..4], ["Vel+", "Vel/Vel", "high"], "{t:?}");
        assert!(!t[4].contains("no read quality"), "{t:?}");
    }
}

/// Two records that each give one null copy decide the call together: it is
/// unverified when either has neither GQ nor DP, in both record orders.
#[test]
fn an_alt_without_quality_leaves_the_combined_call_unverified_in_any_order() {
    let d = dir("alt-no-quality");
    for name in ["JK_01N06", "KEL_02N01"] {
        let m = read_markers(&markers()).unwrap()[name].clone();
        let alts: Vec<&str> = m.alt.split(',').collect();
        let record = |alt: &str, fmt: &str, smp: &str| {
            format!(
                "{}\t{}\t.\t{}\t{alt}\t50\tPASS\t.\t{fmt}\t{smp}\n",
                m.chrom, m.pos, m.ref_
            )
        };
        let good = |alt: &str| record(alt, "GT:GQ:DP", "0/1:50:30");
        let bare = |alt: &str| record(alt, "GT", "0/1");
        let row = |records: &[String]| {
            report_both_ways(&d, records)
                .0
                .lines()
                .find(|l| l.starts_with(&format!("{}\t", m.system)))
                .unwrap()
                .split('\t')
                .map(str::to_owned)
                .collect::<Vec<_>>()
        };
        for records in [
            [good(alts[0]), bare(alts[1])],
            [bare(alts[1]), good(alts[0])],
            [bare(alts[0]), good(alts[1])],
            [good(alts[1]), bare(alts[0])],
        ] {
            let t = row(&records);
            assert_eq!(t[2..4], ["null/null", "low"], "{records:?}: {t:?}");
            assert!(
                t[4].contains("no read quality (no GQ or DP): confirm"),
                "{t:?}"
            );
        }
        let t = row(&[good(alts[0]), good(alts[1])]);
        assert_eq!(t[2..4], ["null/null", "high"], "{t:?}");
        assert!(!t[4].contains("no read quality"), "{t:?}");
    }
}

/// `Hy-` and `Jo(a-)` rest on their own call: one with no quality or a weak
/// one is named like any other site's, once per row, and a row that is not
/// determined stays so.
#[test]
fn dombrock_names_an_unverified_or_weak_two_copy_call() {
    let d = dir("dombrock-unverified");
    let confirm = "no read quality (no GQ or DP): confirm by serology or a clinical genotyping lab";
    let bare = |name: &str, gt: &str| {
        let m = read_markers(&markers()).unwrap()[name].clone();
        format!(
            "{}\t{}\t.\t{}\t{}\t50\tPASS\t.\tGT\t{gt}\n",
            m.chrom, m.pos, m.ref_, m.alt
        )
    };
    let row = |without: &[(&str, &str)], records: &[String]| {
        run(
            &d,
            &[reference_with(without), records.to_vec()].concat(),
            None,
        )["Dombrock"]
            .clone()
    };
    for (name, minus) in [("DO_323", "Hy-"), ("DO_350", "Jo(a-)")] {
        let t = row(&[(name, "")], &[bare(name, "1/1")]);
        assert_eq!(t[0], format!("Do(a-b+) {minus}"), "{t:?}");
        assert_eq!(t[2], "low", "{t:?}");
        assert_eq!(t[3].matches(confirm).count(), 1, "{t:?}");

        // c.793 has no quality either: the note is there once.
        let t = row(
            &[(name, ""), ("DO_793", "")],
            &[bare(name, "1/1"), bare("DO_793", "0/0")],
        );
        assert_eq!(t[3].matches(confirm).count(), 1, "{t:?}");

        let t = row(&[(name, "")], &[recf(name, "GT:GQ:DP", "1/1:5:30")]);
        assert_eq!(t[2], "low", "{t:?}");
        assert!(t[3].contains(": weak call (GQ 5 under 20)"), "{t:?}");

        // c.793 is not read: no Do(a)/Do(b) prediction to call low.
        let t = row(&[(name, ""), ("DO_793", "")], &[bare(name, "1/1")]);
        assert_eq!(
            [t[0].as_str(), t[2].as_str()],
            ["not determined", "not determined"],
            "{t:?}"
        );
        assert_eq!(t[3].matches(confirm).count(), 1, "{t:?}");

        // A read-supported call keeps its level and gets no such note.
        let t = row(&[(name, "1/1")], &[]);
        assert_eq!(t[2], "high", "{t:?}");
        assert!(!t[3].contains("confirm"), "{t:?}");
    }
}

/// A1 or A2 rests on c.1061delC alone: a call there with neither GQ nor DP
/// is named, once, beside the read-supported calls of the group.
#[test]
fn an_a1_or_a2_from_a_call_without_quality_says_so() {
    let d = dir("a2-unverified");
    let confirm = "no read quality (no GQ or DP): confirm by serology or a clinical genotyping lab";
    let m = read_markers(&markers()).unwrap()["ABO_1061"].clone();
    let abo = |a261: &str, fmt: &str, smp: &str| {
        let mut records = reference_with(&[("ABO_261", a261), ("ABO_1061", "")]);
        records.push(format!(
            "{}\t{}\t.\t{}\t{}\t50\tPASS\t.\t{fmt}\t{smp}\n",
            m.chrom, m.pos, m.ref_, m.alt
        ));
        run(&d, &records, None)["ABO"].clone()
    };
    let t = abo("1/1", "GT", "0/0");
    assert_eq!(t[..3], ["A1", "A1/A1", "low"], "{t:?}");
    assert_eq!(t[3].matches(confirm).count(), 1, "{t:?}");
    let t = abo("1/1", "GT:GQ:DP", "0/0:50:30");
    assert!(!t[3].contains("confirm by"), "{t:?}");
    // No A allele: c.1061delC decides nothing.
    let t = abo("0/0", "GT", "0/0");
    assert_eq!(t[..3], ["O", "O.01/O.01", "high"], "{t:?}");
    assert!(!t[3].contains("confirm by"), "{t:?}");
}

/// A called copy of an ALT that is not the marker's (KEL c.578C>G, Kmod) is
/// neither k's reference allele nor K's: K/k is not determined, never a k
/// made up from the copies the marker ALT left. Whole and split records,
/// through both readers; 0/1 and 1/1 of the marker ALT stay called.
#[test]
fn another_alt_at_a_two_antigen_marker_is_not_a_reference_copy() {
    let m = &read_markers(&markers()).unwrap()["KEL_578"];
    let (chrom, pos, r) = (m.chrom.as_str(), m.pos, m.ref_.as_str());
    assert_eq!((r, m.alt.as_str()), ("G", "A"));
    let with = |kel: Vec<String>| -> Vec<String> {
        let mut recs: Vec<String> = reference_records()
            .into_iter()
            .filter(|l| !l.starts_with(&format!("{chrom}\t{pos}\t")))
            .collect();
        recs.extend(kel);
        recs.sort_by_key(|l| {
            let c: Vec<&str> = l.split('\t').collect();
            (c[0].to_owned(), c[1].parse::<i64>().unwrap())
        });
        recs
    };
    let kell = |name: &str, kel: Vec<String>| -> (String, String) {
        let d = dir(name);
        let (table, _) = report_both_ways(&d, &with(kel));
        let row: Vec<String> = table
            .lines()
            .find(|l| l.starts_with("Kell\t"))
            .unwrap()
            .split('\t')
            .map(str::to_owned)
            .collect();
        (row[1].clone(), row[4].clone())
    };
    for (name, kel) in [
        ("kel-0-2", vec![line(chrom, pos, r, "A,C", "PASS", "0/2")]),
        ("kel-1-2", vec![line(chrom, pos, r, "C,A", "PASS", "1/2")]),
        ("kel-2-2", vec![line(chrom, pos, r, "A,C", "PASS", "2/2")]),
        (
            "kel-split",
            vec![
                line(chrom, pos, r, "A", "PASS", "0/1"),
                line(chrom, pos, r, "C", "PASS", "0/1"),
            ],
        ),
    ] {
        let (pheno, note) = kell(name, kel);
        assert!(pheno.starts_with("K/k not determined"), "{name}: {pheno}");
        assert!(!pheno.contains("k+"), "{name}: {pheno}");
        if name == "kel-0-2" {
            // The called REF copy is kept in the note; only the other copy
            // is not determined.
            assert!(
                note.contains("K x0, k x1 and another allele"),
                "{name}: {note}"
            );
            assert!(
                note.contains("so the other copy is not determined"),
                "{name}: {note}"
            );
        } else {
            assert!(note.contains("so k is not determined"), "{name}: {note}");
        }
    }
    // Controls: the marker ALT alone is read as before.
    let (pheno, _) = kell("kel-0-1", vec![line(chrom, pos, r, "A", "PASS", "0/1")]);
    assert!(pheno.starts_with("K+k+"), "{pheno}");
    let (pheno, _) = kell("kel-1-1", vec![line(chrom, pos, r, "A", "PASS", "1/1")]);
    assert!(pheno.starts_with("K+k-"), "{pheno}");
    // A listed but uncalled other ALT changes nothing.
    let (pheno, _) = kell(
        "kel-listed",
        vec![line(chrom, pos, r, "C,A", "PASS", "0/2")],
    );
    assert!(pheno.starts_with("K+k+"), "{pheno}");
}

/// A copy of another ALT at an ABO marker (here a spanning deletion `*` at
/// c.803) is none of the alleles the rule counts. With one c.803G>C copy the
/// group is not determined and the note keeps the B copy seen, never an
/// A1/B made up from the copy the B left. At c.1061 such a copy leaves A1 or
/// A2 not determined. The marker ALT alone reads as before.
#[test]
fn another_alt_at_an_abo_marker_keeps_the_copies_seen_without_completing_the_group() {
    let stray = |name: &str, alt: &str, gt: &str| -> String {
        let m = &read_markers(&markers()).unwrap()[name];
        line(
            &m.chrom,
            m.pos,
            &m.ref_,
            &format!("{},{alt}", m.alt),
            "PASS",
            gt,
        )
    };
    let abo = |name: &str, s803: String, s1061: String| -> Vec<String> {
        let d = dir(name);
        let recs = [
            rec("ABO_261", "1/1"),
            rec("ABO_802", "0/0"),
            s803,
            rec("ABO_796", "0/0"),
            s1061,
        ];
        run(&d, &recs, None)["ABO"].clone()
    };
    let t = abo(
        "abo-803-1-2",
        stray("ABO_803", "*", "1/2"),
        rec("ABO_1061", "0/0"),
    );
    assert_eq!(t[..2], ["not determined", "."], "{t:?}");
    assert!(
        t[3].contains("ABO c.803G>C: B x1 and another allele"),
        "{t:?}"
    );
    assert!(t[3].contains("so A is not determined"), "{t:?}");
    let t = abo(
        "abo-803-0-2",
        stray("ABO_803", "*", "0/2"),
        rec("ABO_1061", "0/0"),
    );
    assert_eq!(t[..2], ["not determined", "."], "{t:?}");
    assert!(
        t[3].contains("ABO c.803G>C: B x0, A x1 and another allele"),
        "{t:?}"
    );
    let t = abo(
        "abo-1061-0-2",
        rec("ABO_803", "0/0"),
        stray("ABO_1061", "CGG", "0/2"),
    );
    assert_eq!(t[..2], ["A", "A/A"], "{t:?}");
    assert!(
        t[3].contains("A1 or A2 not determined (ABO c.1061delC: A2 x0, A1 x1 and another allele"),
        "{t:?}"
    );
    // Control: one c.796C>A and c.803G>C copy and the reference read A1/B.
    let t = {
        let d = dir("abo-803-0-1");
        let recs = [
            rec("ABO_261", "1/1"),
            rec("ABO_802", "0/0"),
            rec("ABO_803", "0/1"),
            rec("ABO_796", "0/1"),
            rec("ABO_1061", "0/0"),
        ];
        run(&d, &recs, None)["ABO"].clone()
    };
    assert_eq!(t[..2], ["A1B", "A1/B"], "{t:?}");
}

#[test]
fn rhd_above_two_half_copies_uses_ad_and_avoids_contradictory_text() {
    let d = dir("rhd-ad-gt25");
    // 3 copies total, AD=10,20 at both markers => ~2 pseudogene copies, 1 intact => D+!
    let two_of_three = run(
        &d,
        &[
            recf("RHD_PSI_DUP", "GT:GQ:DP:AD", "1/1:40:30:10,20"),
            recf("RHD_PSI_609", "GT:GQ:DP:AD", "1/1:40:30:10,20"),
        ],
        Some(depth(&d, 3.0, &HashMap::new())),
    );
    assert_eq!(two_of_three["RhD"][0], "D+", "{:?}", two_of_three["RhD"]);
    assert_ne!(two_of_three["RhD"][2], "high", "{:?}", two_of_three["RhD"]);
    assert!(
        !two_of_three["RhD"][1].contains(", 2 with the RHD*08N.01 markers;"),
        "{:?}",
        two_of_three["RhD"]
    );

    // 3 copies total, AD=0,30 at both markers => all 3 pseudogene copies => D- with non-contradictory basis and capped confidence.
    let all_three = run(
        &d,
        &[
            recf("RHD_PSI_DUP", "GT:GQ:DP:AD", "1/1:40:30:0,30"),
            recf("RHD_PSI_609", "GT:GQ:DP:AD", "1/1:40:30:0,30"),
        ],
        Some(depth(&d, 3.0, &HashMap::new())),
    );
    assert_eq!(all_three["RhD"][0], "D-", "{:?}", all_three["RhD"]);
    assert_ne!(all_three["RhD"][2], "high", "{:?}", all_three["RhD"]);
    assert!(
        !all_three["RhD"][1].contains("2 with the RHD*08N.01"),
        "must not claim 2 of 3 copies alongside D-: {:?}",
        all_three["RhD"]
    );
}

#[test]
fn rhd_repeated_records_give_one_answer_in_any_order() {
    let d = dir("rhd-ad-repeated");
    let ask = |dup: [&str; 2]| {
        let dup = dup.map(|ad| match ad {
            "" => recf("RHD_PSI_DUP", "GT:GQ:DP", "1/1:40:30"),
            ad => recf("RHD_PSI_DUP", "GT:GQ:DP:AD", &format!("1/1:40:30:{ad}")),
        });
        let [first, second] = dup;
        let recs = [first, second, recf("RHD_PSI_609", "GT:GQ:DP", "1/1:40:30")];
        run(&d, &recs, Some(depth(&d, 3.0, &HashMap::new())))["RhD"].clone()
    };
    // 10,20 alone reads D+ and 0,30 alone reads D-: together they read neither.
    assert_eq!(ask(["10,20", "10,20"])[0], "D+");
    assert_eq!(ask(["0,30", "0,30"])[0], "D-");
    let conflict = ask(["10,20", "0,30"]);
    assert_eq!(conflict, ask(["0,30", "10,20"]));
    assert_eq!(conflict[0], "not determined", "{conflict:?}");
    assert!(
        conflict[3].contains("give different allele depths"),
        "{conflict:?}"
    );
    // A record without AD does not hide the depth of the other one.
    let one_ad = ask(["10,20", ""]);
    assert_eq!(one_ad, ask(["", "10,20"]));
    assert_eq!(one_ad[0], "D+", "{one_ad:?}");
}

#[test]
fn kell_and_kidd_single_null_uses_phase_and_caps_unphased_het_confidence() {
    let d = dir("null-phase");
    // Unphased K/k + 1 KEL null => confidence capped at medium (never high).
    let unphased = run(
        &d,
        &reference_with(&[("KEL_578", "0/1"), ("KEL_02N03", "0/1")]),
        None,
    );
    assert_eq!(unphased["Kell"][0], "K+k- Kp(a-b+) Js(a-b+)");
    assert_eq!(unphased["Kell"][2], "medium", "{:?}", unphased["Kell"]);

    // Phased in cis with K (KEL_578 ALT is K): null silences K => K-k+ at high confidence!
    let mut recs = reference_with(&[("KEL_578", ""), ("KEL_02N03", "")]);
    recs.push(recf("KEL_578", "GT:GQ:DP:PS", "0|1:50:30:100"));
    recs.push(recf("KEL_02N03", "GT:GQ:DP:PS", "0|1:50:30:100"));
    let cis_k = run(&d, &recs, None);
    assert_eq!(
        cis_k["Kell"][0], "K-k+ Kp(a-b+) Js(a-b+)",
        "{:?}",
        cis_k["Kell"]
    );
    assert_eq!(cis_k["Kell"][2], "high", "{:?}", cis_k["Kell"]);

    // Kidd: unphased Jka/Jkb + 1 JK null => confidence capped at medium.
    let jk_unphased = run(
        &d,
        &reference_with(&[("JK_838", "0/1"), ("JK_02N06", "0/1")]),
        None,
    );
    assert_eq!(
        jk_unphased["Kidd"][2], "medium",
        "{:?}",
        jk_unphased["Kidd"]
    );

    // Kidd: phased in cis with Jka (JK_838 REF is Jka, ALT is Jkb):
    // 0|1 at JK_838 (Jkb on hap 1) and 1|0 at JK_02N06 (null on hap 0 = Jka) => silences Jka => Jk(a-b+)!
    let mut jk_recs = reference_with(&[("JK_838", ""), ("JK_02N06", "")]);
    jk_recs.push(recf("JK_838", "GT:GQ:DP:PS", "0|1:50:30:200"));
    jk_recs.push(recf("JK_02N06", "GT:GQ:DP:PS", "1|0:50:30:200"));
    let jk_cis_a = run(&d, &jk_recs, None);
    assert_eq!(jk_cis_a["Kidd"][0], "Jk(a-b+)", "{:?}", jk_cis_a["Kidd"]);
    assert_eq!(jk_cis_a["Kidd"][2], "high", "{:?}", jk_cis_a["Kidd"]);
}

#[test]
fn abo_phase_detects_cis_c261delg_with_c803_or_c802() {
    let d = dir("abo-cis-phase");
    // ABO_261 ALT = functional insertion, REF = c.261delG.
    // 0|1 at ABO_261 (functional on hap 1, c.261delG on hap 0) + 1|0 at ABO_803 (c.803G>C on hap 0)
    // => c.803G>C sits on the c.261delG copy (hybrid O) => must be not determined (never B)!
    let hybrid_b = run(
        &d,
        &[
            recf("ABO_261", "GT:GQ:DP:PS", "0|1:50:30:900"),
            rec("ABO_802", "0/0"),
            recf("ABO_803", "GT:GQ:DP:PS", "1|0:50:30:900"),
            rec("ABO_796", "0/1"),
        ],
        None,
    );
    assert_eq!(
        hybrid_b["ABO"][0], "not determined",
        "{:?}",
        hybrid_b["ABO"]
    );

    // Control: normal B/O1 phased in cis with functional insertion (both 0|1 in PS 900) => B!
    let normal_b = run(
        &d,
        &[
            recf("ABO_261", "GT:GQ:DP:PS", "0|1:50:30:900"),
            rec("ABO_802", "0/0"),
            recf("ABO_803", "GT:GQ:DP:PS", "0|1:50:30:900"),
            rec("ABO_796", "0/1"),
        ],
        None,
    );
    assert_eq!(normal_b["ABO"][0], "B", "{:?}", normal_b["ABO"]);

    // c.802G>A on the c.261delG copy (0|1 at ABO_261, 1|0 at ABO_802) => not determined (never O)!
    let cis_o2 = run(
        &d,
        &[
            recf("ABO_261", "GT:GQ:DP:PS", "0|1:50:30:900"),
            recf("ABO_802", "GT:GQ:DP:PS", "1|0:50:30:900"),
            rec("ABO_803", "0/0"),
        ],
        None,
    );
    assert_eq!(cis_o2["ABO"][0], "not determined", "{:?}", cis_o2["ABO"]);
}

#[test]
fn rhd_multi_copy_fractional_depth_pure_pseudogene_ad_not_near_boundary() {
    let d = dir("rhd-2p6-pure-psi");
    let out = run(
        &d,
        &[
            recf("RHD_PSI_DUP", "GT:GQ:DP:AD", "1/1:50:30:0,30"),
            recf("RHD_PSI_609", "GT:GQ:DP:AD", "1/1:50:30:0,30"),
        ],
        Some(depth(&d, 2.6, &HashMap::new())),
    );
    assert_eq!(out["RhD"][0], "D-", "{:?}", out["RhD"]);
    assert_eq!(out["RhD"][2], "medium", "{:?}", out["RhD"]);
    assert!(
        !out["RhD"][3].contains("near the boundary"),
        "100% pseudogene AD at 2.6 copies should not be flagged near the boundary: {:?}",
        out["RhD"]
    );
}
