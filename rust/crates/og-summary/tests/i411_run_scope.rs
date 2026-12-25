//! What part of the genome a run covered (`scope` in summary.json), and the
//! partial mark on each genome-wide section of a run that covered less.
//!
//! A run on a part of the genome (`--intervals`, a sliced VCF or BAM) gives
//! ROH, archaic, ancestry, ancient-population, PRS, callability, telomere,
//! mosaic (MoChA) and mean-depth results that read as whole-genome results. The collector reads the contigs of the sample
//! VCF's records, writes them as `scope`, and marks each of those sections
//! "partial: covers N of 22 autosomes" when fewer than 22 are there.

use og_summary::collect::{Group, Input, post};
use pycompat::json::Value;
use std::fs;
use std::io::Write;
use std::path::PathBuf;

const REPO: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../../..");

/// The sections whose result is a share or a sum over the whole genome.
const GENOME_WIDE: [&str; 9] = [
    "callability",
    "prs",
    "ancestry_fine",
    "telomere",
    "roh",
    "archaic",
    "mosaic",
    "ancient",
    "coverage",
];

struct Dir(PathBuf);

impl Dir {
    fn new(tag: &str) -> Dir {
        let d = std::env::temp_dir().join(format!("og-run-scope-{}-{tag}", std::process::id()));
        let _ = fs::remove_dir_all(&d);
        fs::create_dir_all(&d).unwrap();
        Dir(d)
    }
    fn path(&self) -> String {
        self.0.to_str().unwrap().to_owned()
    }
    fn put(&self, rel: &str, body: &[u8]) {
        let p = self.0.join(rel);
        fs::create_dir_all(p.parent().unwrap()).unwrap();
        fs::write(&p, body).unwrap();
    }
    fn put_gz(&self, rel: &str, text: &str) {
        let mut e = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
        e.write_all(text.as_bytes()).unwrap();
        self.put(rel, &e.finish().unwrap());
    }
}

impl Drop for Dir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn collect(dir: &Dir) -> Value {
    post::collect(&Input {
        sample: "S".into(),
        sample_dir: dir.path(),
        declared_sex: None,
        assets: format!("{REPO}/assets"),
        group: Group::All,
        tables: format!("{REPO}/bin"),
    })
    .unwrap()
}

fn get<'a>(v: &'a Value, key: &str) -> Option<&'a Value> {
    match v {
        Value::Object(m) => m.get(key),
        _ => None,
    }
}

fn at<'a>(v: &'a Value, path: &[&str]) -> &'a Value {
    path.iter().fold(v, |v, k| {
        get(v, k).unwrap_or_else(|| panic!("no {k} in {v:?}"))
    })
}

fn st(v: &Value) -> &str {
    match v {
        Value::Str(s) => s,
        _ => panic!("not a string: {v:?}"),
    }
}

/// A sample folder whose sample VCF has records on `contigs`, with a result
/// in each genome-wide section, as the steps write them.
fn folder(tag: &str, contigs: &[&str]) -> Dir {
    let d = Dir::new(tag);
    let mut vcf = String::from(
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n",
    );
    for (i, c) in contigs.iter().enumerate() {
        for pos in [1_000_000, 2_000_000] {
            vcf.push_str(&format!(
                "{c}\t{}\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n",
                pos + i
            ));
        }
    }
    d.put_gz("vcf/S.vcf.gz", &vcf);
    // Step 11: bcftools roh's sites and one run on each chromosome called. It
    // reads a copy with the names chr1 to chr22, whatever the VCF calls them.
    let mut roh = String::from("# ST\n# RG\n");
    let named = |c: &str| format!("chr{}", c.trim_start_matches("chr"));
    for c in contigs {
        roh.push_str(&format!("ST\tS\t{}\t1000000\t1\t50\n", named(c)));
    }
    roh.push_str(&format!(
        "RG\tS\t{}\t1000000\t7000000\t6000001\t9\t50\n",
        named(contigs[0])
    ));
    d.put("vcf/S_roh.txt", roh.as_bytes());
    // Step 16b: the catalog's genes on the chromosomes the BAM has.
    let catalog = fs::read_to_string(format!("{REPO}/assets/callability_genes.tsv")).unwrap();
    let mut bed = String::from("#chrom\tstart\tend\tregion\t10X\n");
    for line in catalog.lines().filter(|l| !l.starts_with('#')).skip(1) {
        let f: Vec<&str> = line.split('\t').collect();
        let plain = f[2].trim_start_matches("chr");
        if f[3] != "." && contigs.iter().any(|c| c.trim_start_matches("chr") == plain) {
            let (a, b): (i64, i64) = (f[3].parse().unwrap(), f[4].parse().unwrap());
            bed.push_str(&format!("{}\t{a}\t{b}\t{}\t{}\n", f[2], f[0], b - a));
        }
    }
    d.put_gz("mosdepth/S_callability.bed.gz", &bed);
    d.put(
        "prs/S_prs_summary.tsv",
        b"Condition\tPGS_ID\tScore_SUM\tVariants_Matched\tVariants_Total\tPercentile\n\
          Coronary artery disease\tPGS000018\t0.5\t10\t100\tNA\n",
    );
    d.put(
        "ancestry_fine/S_ancestry_fine.tsv",
        b"level\tcode\tgroup\tfraction\tse\tlow\thigh\ncontinent\tEUR\tEurope\t1.0\t0.01\t0.98\t1.0\n",
    );
    d.put(
        "telomere/S/S/S_summary.tsv",
        b"PID\tsample\ttotal_reads\tread_lengths\tintratel_reads\ttel_content\nS\ttumor\t1000\t150\t10\t12.5\n",
    );
    d.put(
        "archaic/S_archaic.tsv",
        b"key\tvalue\npopulation\tEUR\nneanderthal_segments\t3\nneanderthal_bp\t300000\n\
          denisovan_segments\t0\ndenisovan_bp\t0\nanalysed_bp\t1000000\n\
          neanderthal_percent\t1.5\ndenisovan_percent\t0.0\n",
    );
    // Step 51: MoChA assessed the sample and reported no alteration.
    d.put(
        "mosaic/S_mocha_summary.tsv",
        b"metric\tvalue\nstatus\tassessed\nmessage\tno alteration\ncalls_mocha\t0\ncalls_reported\t0\n",
    );
    d.put(
        "mosaic/S_mocha.tsv",
        b"chrom\tstart\tend\tlength_mb\tarms\ttype\tcell_fraction\tn_hets\tlod_baf_phase\treported\treason\n",
    );
    // Step 44: the nearest ancient group in the PCA.
    d.put(
        "ancient/S_ancient.tsv",
        b"rank\tgroup\tn\tdistance\tdates\tcountry\tlocality\n1\tG\t5\t0.01\t3000 BP\tX\tY\n",
    );
    // Step 16b: mosdepth's summary, whose total row is the mean depth over
    // the contigs that have reads.
    let mut depth = String::from("chrom\tlength\tbases\tmean\tmin\tmax\n");
    for c in contigs {
        depth.push_str(&format!("{c}\t1000\t30000\t30.00\t0\t60\n"));
    }
    depth.push_str("total\t2000\t60000\t30.00\t0\t60\n");
    d.put("mosdepth/S.mosdepth.summary.txt", depth.as_bytes());
    d
}

fn autosomes() -> Vec<String> {
    (1..=22).map(|i| format!("chr{i}")).collect()
}

#[test]
fn a_run_on_chr20_and_chr22_is_partial_in_every_genome_wide_section() {
    let d = folder("two", &["chr20", "chr22"]);
    let v = collect(&d);
    let scope = at(&v, &["scope"]);
    assert_eq!(at(scope, &["autosomes_covered"]), &Value::Int(2));
    assert_eq!(
        at(scope, &["autosomes"]),
        &Value::Array(vec![Value::Str("chr20".into()), Value::Str("chr22".into())])
    );
    assert_eq!(at(scope, &["chrx"]), &Value::Bool(false));
    assert_eq!(at(scope, &["intervals"]), &Value::Null);
    assert_eq!(at(scope, &["partial"]), &Value::Bool(true));
    assert_eq!(
        st(at(scope, &["mark"])),
        "partial: covers 2 of 22 autosomes"
    );
    for key in GENOME_WIDE {
        let sec = at(&v, &["sections", key]);
        assert_eq!(st(at(sec, &["state"])), "ok", "{key}: {sec:?}");
        assert_eq!(
            st(at(sec, &["partial"])),
            "partial: covers 2 of 22 autosomes",
            "{key}"
        );
    }
    // A section about the calls themselves, not a share of the genome.
    let variants = at(&v, &["sections", "variants"]);
    assert_eq!(st(at(variants, &["state"])), "ok");
    assert!(get(variants, "partial").is_none());
}

#[test]
fn a_whole_genome_run_carries_no_partial_mark() {
    let mut names = autosomes();
    names.push("chrX".into());
    let plain: Vec<String> = names.iter().map(|c| c[3..].to_owned()).collect();
    for (tag, names) in [("chr", &names), ("plain", &plain)] {
        let contigs: Vec<&str> = names.iter().map(String::as_str).collect();
        let d = folder(tag, &contigs);
        let v = collect(&d);
        let scope = at(&v, &["scope"]);
        assert_eq!(at(scope, &["autosomes_covered"]), &Value::Int(22), "{tag}");
        assert_eq!(
            at(scope, &["autosomes"]),
            &Value::Array(autosomes().into_iter().map(Value::Str).collect()),
            "{tag}"
        );
        assert_eq!(at(scope, &["chrx"]), &Value::Bool(true), "{tag}");
        assert_eq!(at(scope, &["partial"]), &Value::Bool(false), "{tag}");
        assert_eq!(at(scope, &["mark"]), &Value::Null, "{tag}");
        for key in GENOME_WIDE {
            let sec = at(&v, &["sections", key]);
            assert_eq!(st(at(sec, &["state"])), "ok", "{tag} {key}: {sec:?}");
            assert!(get(sec, "partial").is_none(), "{tag} {key}");
        }
    }
}

/// One interval on each autosome, holding every site and run of
/// [`folder`]: the sample VCF and the ROH rows agree with it.
fn intervals_each() -> String {
    autosomes()
        .iter()
        .map(|c| format!("{c}:1-8000000"))
        .collect::<Vec<_>>()
        .join(" ")
}

/// ROH of an interval run: the runs seen stay, no genome-wide estimate.
fn assert_roh_withheld(v: &Value) {
    let roh = at(v, &["sections", "roh", "data"]);
    assert_eq!(at(roh, &["relationship"]), &Value::Null, "{roh:?}");
    assert_eq!(at(roh, &["upd_flag"]), &Value::Null, "{roh:?}");
    assert_eq!(at(roh, &["f_roh"]), &Value::Null, "{roh:?}");
    assert_eq!(at(roh, &["largest_recent"]), &Value::Null, "{roh:?}");
    assert!(
        matches!(at(roh, &["autosomal_over_5mb"]), Value::Array(a) if a.len() == 1),
        "{roh:?}"
    );
    assert_eq!(at(roh, &["scope", "partial"]), &Value::Bool(true));
    assert!(
        st(at(roh, &["scope", "note"])).starts_with("Interval-restricted run"),
        "{roh:?}"
    );
}

#[test]
fn intervals_the_run_manifest_records_make_a_whole_genome_run_partial() {
    let names = autosomes();
    let contigs: Vec<&str> = names.iter().map(String::as_str).collect();
    let d = folder("intervals", &contigs);
    let intervals = intervals_each();
    d.put(
        "run_manifest.tsv",
        format!("run\tintervals\t{intervals}\n").as_bytes(),
    );
    let v = collect(&d);
    let scope = at(&v, &["scope"]);
    assert_eq!(at(scope, &["autosomes_covered"]), &Value::Int(22));
    assert_eq!(st(at(scope, &["intervals"])), intervals);
    assert_eq!(at(scope, &["partial"]), &Value::Bool(true));
    let mark = format!("partial: limited to the run's intervals ({intervals})");
    assert_eq!(st(at(scope, &["mark"])), mark);
    for key in GENOME_WIDE {
        assert_eq!(st(at(&v, &["sections", key, "partial"])), mark, "{key}");
    }
    // ROH saw sites on every autosome, but only inside the intervals: no
    // genome-wide F_ROH, relationship band or UPD flag; the runs it saw stay.
    assert_roh_withheld(&v);
}

#[test]
fn an_interval_run_without_its_sample_vcf_still_withholds_the_roh_estimate() {
    let names = autosomes();
    let contigs: Vec<&str> = names.iter().map(String::as_str).collect();
    let d = folder("intervals-no-vcf", &contigs);
    fs::remove_file(d.0.join("vcf/S.vcf.gz")).unwrap();
    let intervals = intervals_each();
    d.put(
        "run_manifest.tsv",
        format!("run\tintervals\t{intervals}\n").as_bytes(),
    );
    let v = collect(&d);
    // No VCF to read: the scope stays unknown, but the intervals mark the run.
    assert!(get(&v, "scope").is_none(), "{:?}", get(&v, "scope"));
    let mark = format!("partial: limited to the run's intervals ({intervals})");
    assert_eq!(st(at(&v, &["sections", "roh", "state"])), "ok");
    assert_eq!(st(at(&v, &["sections", "roh", "partial"])), mark);
    assert_roh_withheld(&v);
}

#[test]
fn a_whole_genome_run_keeps_its_roh_relationship_band() {
    let names = autosomes();
    let contigs: Vec<&str> = names.iter().map(String::as_str).collect();
    let d = folder("roh-whole", &contigs);
    let v = collect(&d);
    let roh = at(&v, &["sections", "roh", "data"]);
    assert!(
        matches!(at(roh, &["relationship"]), Value::Str(_)),
        "{roh:?}"
    );
    assert!(!matches!(at(roh, &["f_roh"]), Value::Null), "{roh:?}");
}

/// The sections that list findings at sites.
const SITE_SCREENS: [&str; 4] = ["clinvar", "carrier", "acmg_sf", "cpsr"];

/// A Nextflow exome (`--model_type WES`) has calls on all 22 autosomes and
/// no interval row, so before the fix it read as a whole genome: no mark on
/// the genome-wide sections, and none on the ClinVar, carrier, ACMG
/// secondary-findings and CPSR screens, whose counts cover only the capture
/// targets.
#[test]
fn an_exome_run_is_partial_and_its_screens_say_so() {
    let names = autosomes();
    let contigs: Vec<&str> = names.iter().map(String::as_str).collect();
    let d = folder("exome", &contigs);
    d.put("run_manifest.tsv", b"run\tmodel_type\tWES\n");
    d.put(
        "clinvar/S_clinvar_hits.vcf",
        b"##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n",
    );
    d.put_gz(
        "cpsr/S.cpsr.grch38.classification.tsv.gz",
        "SAMPLE_ID\tGENOMIC_CHANGE\tCPSR_CLASSIFICATION\tCLASSIFICATION\nS\ta\tB\tVUS\n",
    );
    let v = collect(&d);
    let scope = at(&v, &["scope"]);
    assert_eq!(at(scope, &["autosomes_covered"]), &Value::Int(22));
    assert_eq!(at(scope, &["partial"]), &Value::Bool(true));
    let mark = "partial: exome, limited to the capture targets";
    assert_eq!(st(at(scope, &["mark"])), mark);
    for key in GENOME_WIDE {
        let sec = at(&v, &["sections", key]);
        if st(at(sec, &["state"])) == "ok" {
            assert_eq!(st(at(sec, &["partial"])), mark, "{key}");
        }
    }
    // Every section that lists findings at sites: a zero there covers the
    // capture targets only.
    for key in SITE_SCREENS {
        let sec = at(&v, &["sections", key]);
        assert_eq!(st(at(sec, &["state"])), "ok", "{key}: {sec:?}");
        assert_eq!(st(at(sec, &["partial"])), mark, "{key}");
    }
}

/// Without the sample VCF the contigs are not known, but the run manifest
/// still records an exome: `scope` is not known, but the sections are marked
/// from the manifest alone, the ClinVar screen included. A run limited to
/// intervals is marked the same way. A
/// whole-genome run without the VCF has no mark at all.
#[test]
fn an_exome_without_its_sample_vcf_still_marks_its_clinvar_screen() {
    let names = autosomes();
    let contigs: Vec<&str> = names.iter().map(String::as_str).collect();
    let mark = "partial: exome, limited to the capture targets";
    for (tag, manifest, expect) in [
        ("novcf-exome", &b"run\tmodel_type\tWES\n"[..], Some(mark)),
        (
            "novcf-intervals",
            &b"run\tintervals\tchr1:1-1000000\n"[..],
            Some("partial: limited to the run's intervals (chr1:1-1000000)"),
        ),
        ("novcf-wgs", &b"run\tmodel_type\tWGS\n"[..], None),
    ] {
        let d = folder(tag, &contigs);
        fs::remove_file(d.0.join("vcf/S.vcf.gz")).unwrap();
        d.put("run_manifest.tsv", manifest);
        d.put(
            "clinvar/S_clinvar_hits.vcf",
            b"##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n",
        );
        let v = collect(&d);
        assert!(get(&v, "scope").is_none(), "{tag}");
        let clinvar = at(&v, &["sections", "clinvar"]);
        assert_eq!(st(at(clinvar, &["state"])), "ok", "{tag}: {clinvar:?}");
        let Some(expect) = expect else {
            assert!(get(clinvar, "partial").is_none(), "{tag}: {clinvar:?}");
            continue;
        };
        let mut marked = 0;
        for key in GENOME_WIDE {
            let sec = at(&v, &["sections", key]);
            if st(at(sec, &["state"])) == "ok" {
                assert_eq!(st(at(sec, &["partial"])), expect, "{tag}: {key}");
                marked += 1;
            }
        }
        assert!(marked > 0, "{tag}: no genome-wide section ran");
        assert_eq!(get(clinvar, "partial").map(st), Some(expect), "{tag}");
    }
}

/// run-all.sh writes no `run model_type` row, so only mosdepth's summary
/// tells its exome: a capture's `total_region` is far shorter than `total`.
/// The run is marked as the manifest would mark it, from a coverage section
/// of this run only.
#[test]
fn an_exome_only_mosdepth_recognises_is_marked_too() {
    // Include X to isolate the capture-target mark from the X screen limit.
    let mut names = autosomes();
    names.push("chrX".into());
    let contigs: Vec<&str> = names.iter().map(String::as_str).collect();
    let mark = "partial: exome, limited to the capture targets";
    let depth = |region: u64| {
        format!(
            "chrom\tlength\tbases\tmean\tmin\tmax\ntotal\t3000000\t9000000\t3.00\t0\t60\n\
             total_region\t{region}\t9000000\t90.00\t0\t60\n"
        )
    };
    for (tag, region, stale, vcf, expect) in [
        ("cap", 60_000, false, true, Some(mark)),
        ("cap-novcf", 60_000, false, false, Some(mark)),
        // 500 bp windows tile the genome: no capture.
        ("cap-windows", 3_000_000, false, true, None),
        // An earlier run's coverage says nothing about this run.
        ("cap-stale", 60_000, true, true, None),
    ] {
        let d = folder(tag, &contigs);
        if !vcf {
            fs::remove_file(d.0.join("vcf/S.vcf.gz")).unwrap();
        }
        let summary = "mosdepth/S.mosdepth.summary.txt";
        d.put(summary, depth(region).as_bytes());
        d.put(
            "clinvar/S_clinvar_hits.vcf",
            b"##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n",
        );
        d.put_gz(
            "cpsr/S.cpsr.grch38.classification.tsv.gz",
            "SAMPLE_ID\tGENOMIC_CHANGE\tCPSR_CLASSIFICATION\tCLASSIFICATION\nS\ta\tB\tVUS\n",
        );
        if stale {
            let now = std::time::SystemTime::now();
            let started = now.duration_since(std::time::UNIX_EPOCH).unwrap().as_secs() - 60;
            d.put(
                "logs/run_status.tsv",
                format!("meta\tstarted_epoch\t{started}\nstep\t16b\tfailed (exit 1)\n").as_bytes(),
            );
            fs::File::options()
                .write(true)
                .open(d.0.join(summary))
                .unwrap()
                .set_modified(now - std::time::Duration::from_secs(3600))
                .unwrap();
        }
        let v = collect(&d);
        let coverage = at(&v, &["sections", "coverage"]);
        let state = if stale { "stale" } else { "ok" };
        assert_eq!(st(at(coverage, &["state"])), state, "{tag}: {coverage:?}");
        if vcf {
            let want = expect.map_or(Value::Null, |m| Value::Str(m.into()));
            assert_eq!(at(&v, &["scope", "mark"]), &want, "{tag}");
        }
        for key in SITE_SCREENS {
            let sec = at(&v, &["sections", key]);
            if !vcf && key != "clinvar" {
                continue;
            }
            assert_eq!(st(at(sec, &["state"])), "ok", "{tag} {key}: {sec:?}");
            assert_eq!(get(sec, "partial").map(st), expect, "{tag} {key}");
        }
    }
}

#[test]
fn scope_reaches_every_current_site_screen() {
    let mut names = autosomes();
    names.push("chrX".into());
    let contigs: Vec<&str> = names.iter().map(String::as_str).collect();
    for (tag, calls, manifest, expected) in [
        (
            "intervals",
            &contigs[..],
            "run\tintervals\tchr1:1-1000000\n",
            Some("partial: limited to the run's intervals (chr1:1-1000000)"),
        ),
        (
            "slice",
            &["20"][..],
            "",
            Some("partial: covers 1 of 22 autosomes"),
        ),
        ("whole", &contigs[..], "run\tmodel_type\tWGS\n", None),
    ] {
        let d = folder(&format!("screens-{tag}"), calls);
        d.put("run_manifest.tsv", manifest.as_bytes());
        d.put("clinvar/S_clinvar_hits.vcf", HEADER.as_bytes());
        d.put_gz(
            "cpsr/S.cpsr.grch38.classification.tsv.gz",
            "SAMPLE_ID\tGENOMIC_CHANGE\tCPSR_CLASSIFICATION\tCLASSIFICATION\nS\ta\tB\tVUS\n",
        );
        let v = collect(&d);
        for key in SITE_SCREENS {
            let sec = at(&v, &["sections", key]);
            assert_eq!(st(at(sec, &["state"])), "ok", "{tag} {key}");
            assert_eq!(get(sec, "partial").map(st), expected, "{tag} {key}");
        }
    }
}

const HEADER: &str =
    "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n";

#[test]
fn envelope_before_selection() {
    use og_summary::collect::clinvar::HitsVcf;
    let d = Dir::new("envelope");
    let read = |body: &str| {
        d.put("hits.vcf", body.as_bytes());
        HitsVcf::read(format!("{}/hits.vcf", d.path()), "hits.vcf".into())
            .read
            .is_ok()
    };
    let stamped =
        |n: &str| HEADER.replace("#CHROM", &format!("##PGP_CLINVAR_HIT_COUNT={n}\n#CHROM"));
    let row = "chr1\t1\t.\tA\tT\t.\t.\t.\tGT\t0/1\n";
    assert!(read(HEADER) && read(&stamped("0")) && read(&(stamped("1") + row)));
    for invalid in [
        stamped("1"),
        stamped("0") + row,
        stamped("bad"),
        stamped("+1"),
        stamped("0\n##PGP_CLINVAR_HIT_COUNT=0"),
        stamped("0\n##fileformat=VCFv4.2"),
        "##fileformat=VCFv4.2\n".into(),
        HEADER.lines().nth(1).unwrap().to_owned() + "\n",
        HEADER.replace("#CHROM", "#CHROMOSOME"),
        HEADER.to_string() + HEADER,
        HEADER.replace("\tS\n", "\tS\tS\n"),
    ] {
        assert!(!read(&invalid), "accepted {invalid}");
    }
}

#[test]
fn unreadable_screen_is_a_gap_even_in_a_legacy_header_cut() {
    let d = folder("cut", &["chr1"]);
    d.put("clinvar/S_clinvar_hits.vcf", b"##fileformat=VCFv4.2\n");
    let v = collect(&d);
    assert_eq!(st(at(&v, &["sections", "clinvar", "state"])), "unreadable");
    let Value::Array(gaps) = at(&v, &["not_run"]) else {
        panic!()
    };
    assert!(
        gaps.iter()
            .any(|g| st(g).contains("ClinVar") && st(g).contains("unreadable"))
    );
}

#[test]
fn without_a_readable_sample_vcf_no_scope_is_written_and_nothing_is_marked() {
    let d = folder("novcf", &["chr20"]);
    fs::remove_file(d.0.join("vcf/S.vcf.gz")).unwrap();
    let v = collect(&d);
    assert!(get(&v, "scope").is_none());
    for key in GENOME_WIDE {
        assert!(
            get(at(&v, &["sections", key]), "partial").is_none(),
            "{key}"
        );
    }
    // A VCF cut off mid-stream is no scope either: its contigs are unknown.
    let d = folder("badvcf", &["chr20"]);
    d.put("vcf/S.vcf.gz", b"\x1f\x8b\x08\x00\x00\x00\x00\x00\x00\x03");
    let v = collect(&d);
    assert!(get(&v, "scope").is_none());
}

/// Marks the ROH result (step 11) as from an earlier run: the run started
/// after every file was written, and step 11 failed in it.
fn roh_from_an_earlier_run(d: &Dir) {
    let started = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .unwrap()
        .as_secs()
        + 86_400;
    let mut status = format!("meta\tstarted_epoch\t{started}\n");
    for step in og_summary::collect::model::RUN_ALL_STEPS {
        let result = if *step == "11" {
            "failed (exit 1)"
        } else {
            "ok"
        };
        status.push_str(&format!("step\t{step}\t{result}\n"));
    }
    d.put("logs/run_status.tsv", status.as_bytes());
}

#[test]
fn a_stale_genome_wide_result_never_reads_as_complete() {
    // A whole-genome run whose ROH step failed shows the ROH result of an
    // earlier run. That run's scope was not recorded: it may have been a
    // chr22-only run, so the mark says the scope is not known.
    let names = autosomes();
    let contigs: Vec<&str> = names.iter().map(String::as_str).collect();
    for (tag, contigs, mark) in [
        ("stale-whole", contigs.clone(), None),
        (
            "stale-two",
            vec!["chr20", "chr22"],
            Some("partial: covers 2 of 22 autosomes"),
        ),
    ] {
        let d = folder(tag, &contigs);
        roh_from_an_earlier_run(&d);
        let v = collect(&d);
        let roh = at(&v, &["sections", "roh"]);
        assert_eq!(st(at(roh, &["state"])), "stale", "{tag}: {roh:?}");
        assert_eq!(
            st(at(roh, &["partial"])),
            "partial: not known, from an earlier run",
            "{tag}"
        );
        for key in GENOME_WIDE.iter().filter(|k| **k != "roh") {
            let sec = at(&v, &["sections", key]);
            assert_eq!(st(at(sec, &["state"])), "ok", "{tag} {key}: {sec:?}");
            assert_eq!(get(sec, "partial").map(st), mark, "{tag} {key}");
        }
    }
}

/// The sample VCF of `folder` at `rel` (compressed when it ends in `.gz`),
/// with `meta` added to its header, and a ClinVar screen of it that found
/// nothing.
fn chip_folder(tag: &str, meta: &str, rel: &str) -> Dir {
    let names = autosomes();
    let contigs: Vec<&str> = names.iter().map(String::as_str).collect();
    let d = folder(tag, &contigs);
    let mut vcf = format!(
        "##fileformat=VCFv4.2\n{meta}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
    );
    for (i, c) in contigs.iter().enumerate() {
        vcf.push_str(&format!(
            "{c}\t{}\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n",
            1_000_000 + i
        ));
    }
    if rel.ends_with(".gz") {
        d.put_gz(rel, &vcf);
    } else {
        // Only the plain VCF, as the chip converter can leave it.
        fs::remove_file(d.0.join("vcf/S.vcf.gz")).unwrap();
        d.put(rel, vcf.as_bytes());
    }
    d.put(
        "clinvar/S_clinvar_hits.vcf",
        format!(
            "##fileformat=VCFv4.2\n{meta}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
        )
        .as_bytes(),
    );
    d
}

const ARRAY_MARK: &str = "partial: genotyping array, only its preselected sites were typed";

fn says_array(lines: &Value) -> bool {
    match lines {
        Value::Array(a) => a.iter().any(|l| {
            matches!(l, Value::Str(s) if s.starts_with("Variants at positions the genotyping array does not type"))
        }),
        _ => panic!("not a list: {lines:?}"),
    }
}

#[test]
fn a_chip_vcf_on_all_autosomes_is_partial_and_its_empty_screen_is_not_a_negative() {
    for rel in ["vcf/S.vcf.gz", "vcf/S.vcf"] {
        chip_vcf_is_partial(rel);
    }
}

fn chip_vcf_is_partial(rel: &str) {
    let tag = format!("chip-{}", rel.replace(['/', '.'], "-"));
    let v = collect(&chip_folder(&tag, "##source=OwnGenome-chip-to-vcf\n", rel));
    assert!(
        says_array(at(&v, &["not_assessed"])),
        "{:?}",
        at(&v, &["not_assessed"])
    );
    let scope = at(&v, &["scope"]);
    assert_eq!(at(scope, &["autosomes_covered"]), &Value::Int(22), "{rel}");
    assert_eq!(at(scope, &["partial"]), &Value::Bool(true), "{rel}");
    assert_eq!(st(at(scope, &["mark"])), ARRAY_MARK, "{rel}");
    let clinvar = at(&v, &["sections", "clinvar"]);
    assert_eq!(st(at(clinvar, &["state"])), "ok", "{rel} {clinvar:?}");
    assert_eq!(st(at(clinvar, &["partial"])), ARRAY_MARK, "{rel}");
    for key in GENOME_WIDE {
        assert_eq!(
            st(at(&v, &["sections", key, "partial"])),
            ARRAY_MARK,
            "{rel} {key}"
        );
    }
}

#[test]
fn without_the_array_header_only_the_missing_x_limits_the_site_screen() {
    let v = collect(&chip_folder("nochip", "", "vcf/S.vcf.gz"));
    assert!(!says_array(at(&v, &["not_assessed"])));
    let scope = at(&v, &["scope"]);
    assert_eq!(at(scope, &["partial"]), &Value::Bool(false));
    let clinvar = at(&v, &["sections", "clinvar"]);
    assert_eq!(st(at(clinvar, &["state"])), "ok", "{clinvar:?}");
    assert_eq!(
        get(clinvar, "partial").map(st),
        Some("partial: no calls on chrX")
    );
}

#[test]
fn a_chip_vcf_cut_off_after_its_header_still_marks_its_screens() {
    let d = chip_folder(
        "chip-cut",
        "##source=OwnGenome-chip-to-vcf\n",
        "vcf/S.vcf.gz",
    );
    // A whole gzip member with the header, then a member cut off mid-stream:
    // the header reads, the records do not.
    let gz = |text: &str| {
        let mut e = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
        e.write_all(text.as_bytes()).unwrap();
        e.finish().unwrap()
    };
    let mut body = gz("##fileformat=VCFv4.2\n##source=OwnGenome-chip-to-vcf\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n");
    let records: String = autosomes()
        .iter()
        .map(|c| format!("{c}\t1000000\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n"))
        .collect();
    let cut = gz(&records);
    body.extend_from_slice(&cut[..cut.len() / 2]);
    d.put("vcf/S.vcf.gz", &body);
    let v = collect(&d);
    // The records were not read to their end, so the scope is not known...
    assert!(get(&v, "scope").is_none(), "{:?}", get(&v, "scope"));
    // ...but the array header was, so the empty screen is still not a
    // whole-genome negative.
    assert!(says_array(at(&v, &["not_assessed"])));
    let clinvar = at(&v, &["sections", "clinvar"]);
    assert_eq!(st(at(clinvar, &["state"])), "ok", "{clinvar:?}");
    assert_eq!(st(at(clinvar, &["partial"])), ARRAY_MARK);
    for key in GENOME_WIDE {
        let sec = at(&v, &["sections", key]);
        if st(at(sec, &["state"])) == "ok" {
            assert_eq!(st(at(sec, &["partial"])), ARRAY_MARK, "{key}");
        }
    }
}

/// ROH on an array reads every autosome, so the array mark alone keeps its
/// relationship band; intervals still withhold it, as on sequencing input.
#[test]
fn a_chip_vcf_keeps_its_roh_band_unless_the_run_was_limited_to_intervals() {
    let meta = "##source=OwnGenome-chip-to-vcf\n";
    let d = chip_folder("chip-roh", meta, "vcf/S.vcf.gz");
    let v = collect(&d);
    let roh = at(&v, &["sections", "roh"]);
    assert_eq!(st(at(roh, &["partial"])), ARRAY_MARK);
    assert!(
        matches!(at(roh, &["data", "relationship"]), Value::Str(_)),
        "{roh:?}"
    );
    d.put(
        "run_manifest.tsv",
        format!("run\tintervals\t{}\n", intervals_each()).as_bytes(),
    );
    let v = collect(&d);
    assert_eq!(st(at(&v, &["sections", "roh", "partial"])), ARRAY_MARK);
    assert_roh_withheld(&v);
    // The same without a VCF whose records can be read.
    fs::write(d.0.join("vcf/S.vcf.gz"), b"").unwrap();
    assert_roh_withheld(&collect(&d));
}

#[test]
fn review_missing_x_marks_only_site_screens() {
    let names = autosomes();
    let calls: Vec<_> = names.iter().map(String::as_str).collect();
    let d = folder("no-chrx", &calls);
    d.put("clinvar/S_clinvar_hits.vcf", HEADER.as_bytes());
    d.put_gz(
        "cpsr/S.cpsr.grch38.classification.tsv.gz",
        "SAMPLE_ID\tGENOMIC_CHANGE\tCPSR_CLASSIFICATION\tCLASSIFICATION\nS\ta\tB\tVUS\n",
    );
    let v = collect(&d);
    assert_eq!(at(&v, &["scope", "chrx"]), &Value::Bool(false));
    assert_eq!(at(&v, &["scope", "partial"]), &Value::Bool(false));
    for key in SITE_SCREENS {
        let sec = at(&v, &["sections", key]);
        assert_eq!(
            get(sec, "partial").map(st),
            Some("partial: no calls on chrX"),
            "{key}"
        );
    }
    for key in GENOME_WIDE {
        assert!(
            get(at(&v, &["sections", key]), "partial").is_none(),
            "{key}"
        );
    }
}

#[test]
fn review_latin1_source_in_a_complete_hits_file_is_readable() {
    let d = folder("latin-source", &["chr20"]);
    let mut bytes =
        b"##fileformat=VCFv4.2\n##source=M\xfcller\n##PGP_CLINVAR_HIT_COUNT=0\n".to_vec();
    bytes.extend_from_slice(HEADER.split_once('\n').unwrap().1.as_bytes());
    d.put("clinvar/S_clinvar_hits.vcf", &bytes);
    let v = collect(&d);
    assert_eq!(st(at(&v, &["sections", "clinvar", "state"])), "ok");
    assert_eq!(
        at(&v, &["sections", "clinvar", "data", "count"]),
        &Value::Int(0)
    );
}
