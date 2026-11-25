use std::fmt::Write as _;
use std::fs;
use std::path::PathBuf;
use std::sync::atomic::{AtomicUsize, Ordering};

struct Scratch(PathBuf);

impl Scratch {
    fn new() -> Self {
        static NEXT: AtomicUsize = AtomicUsize::new(0);
        let path = std::env::temp_dir().join(format!(
            "og-hg002-accuracy-{}-{}",
            std::process::id(),
            NEXT.fetch_add(1, Ordering::Relaxed)
        ));
        fs::create_dir(&path).unwrap();
        Self(path)
    }

    fn path(&self, name: &str) -> String {
        self.0.join(name).to_str().unwrap().to_owned()
    }

    fn file(&self, name: &str, text: &str) -> String {
        let path = self.path(name);
        fs::write(&path, text).unwrap();
        path
    }
}

impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn evidence(verb: &str, paths: &[&str]) -> (u8, String, String) {
    let args = std::iter::once(verb)
        .chain(paths.iter().copied())
        .map(str::to_owned)
        .collect::<Vec<_>>();
    let mut out = Vec::new();
    let mut err = Vec::new();
    let code = og_dev::evidence::cli(&args, &mut out, &mut err);
    (
        code,
        String::from_utf8(out).unwrap(),
        String::from_utf8(err).unwrap(),
    )
}

fn small_summary(query_tp: u64, truth_tp: u64, fp: u64, fn_: u64) -> String {
    let mut csv = String::from(
        "Type,Subtype,Subset,Filter,Genotype,QQ.Field,QQ,TRUTH.TP,QUERY.TP,TRUTH.FN,QUERY.FP\n",
    );
    for subset in ["*", "Difficult", "OutsideDifficult", "TandemRepeats"] {
        for class in ["SNP", "INDEL"] {
            // An ALL row, subtype, and threshold must never drive the gate.
            writeln!(csv, "{class},*,{subset},ALL,*,QUAL,*,1,1,999,999").unwrap();
            writeln!(csv, "{class},OTHER,{subset},PASS,*,QUAL,*,1,1,999,999").unwrap();
            writeln!(csv, "{class},*,{subset},PASS,*,QUAL,99,1,1,999,999").unwrap();
            writeln!(
                csv,
                "{class},*,{subset},PASS,*,QUAL,*,{truth_tp},{query_tp},{fn_},{fp}"
            )
            .unwrap();
        }
    }
    csv
}

fn floors() -> String {
    let mut tsv = String::from("benchmark\tregion\tclass\tprecision\trecall\tf1\n");
    for set in ["Q100 v5.0q", "GIAB v4.2.1"] {
        for region in ["All", "Difficult", "Outside difficult", "Tandem repeats"] {
            for class in ["SNV", "Indel"] {
                writeln!(tsv, "{set}\t{region}\t{class}\t0.995\t0.995\t0.995").unwrap();
            }
        }
    }
    tsv.push_str("Q100 v5.0q\tAll\tSV\t0.44\t0.66\t0.52\n");
    tsv
}

#[test]
fn gate_reads_every_pass_row_and_fails_below_precision_or_recall() {
    let dir = Scratch::new();
    let sv = dir.file("sv.json", r#"{"TP-base":2,"TP-comp":4,"FN":1,"FP":5}"#);
    let gate = dir.file("gate.tsv", &floors());
    let baseline = dir.file("base.csv", &small_summary(1000, 1000, 0, 0));
    let (code, out, err) = evidence("accuracy", &[&baseline, &baseline, &sv, &gate]);
    assert_eq!(code, 0, "{err}");
    assert_eq!(out.lines().count(), 19);
    assert!(out.contains("| Q100 v5.0q | All | SV | 0.444444 | 0.666667 | 0.533333 |"));

    let remove = dir.file("drop.csv", &small_summary(990, 990, 0, 10));
    let add = dir.file("add.csv", &small_summary(1000, 1000, 10, 0));
    for (file, metric) in [(remove, "recall"), (add, "precision")] {
        let (code, table, err) = evidence("accuracy", &[&baseline, &file, &sv, &gate]);
        assert_eq!(code, 1);
        assert_eq!(table.lines().count(), 19);
        assert!(err.contains("accuracy gate failed"));
        assert!(err.contains(&format!("GIAB v4.2.1 All SNV {metric}")));
    }
}

#[test]
fn gate_fails_on_incomplete_ambiguous_or_invalid_evidence() {
    let dir = Scratch::new();
    let baseline = small_summary(1000, 1000, 0, 0);
    let good = dir.file("base.csv", &baseline);
    let sv = dir.file("sv.json", r#"{"TP-base":2,"TP-comp":4,"FN":1,"FP":5}"#);
    let gate = dir.file("gate.tsv", &floors());
    let empty_floor = dir.file("empty.tsv", floors().lines().next().unwrap());
    let bad_floor = dir.file("bad.tsv", &floors().replace("0.995", "NaN"));
    let no_sv = dir.file("bad.json", r#"{"TP-base":0,"TP-comp":0,"FN":0,"FP":0}"#);
    let missing = dir.file("missing.csv", &baseline.replace("TandemRepeats", "Other"));
    let duplicate = dir.file(
        "dupe.csv",
        &format!("{baseline}SNP,*,*,PASS,*,QUAL,*,1000,1000,0,0\n"),
    );

    for (paths, message) in [
        ([&good, &good, &sv, &empty_floor], "missing floor"),
        ([&good, &good, &sv, &bad_floor], "invalid threshold"),
        ([&good, &good, &no_sv, &gate], "empty truth"),
        ([&good, &missing, &sv, &gate], "missing PASS row"),
        ([&duplicate, &good, &sv, &gate], "duplicate PASS row"),
    ] {
        let args = paths.map(String::as_str);
        let (code, out, err) = evidence("accuracy", &args);
        assert_eq!(code, 1);
        assert!(out.is_empty());
        assert!(err.contains(message), "{err}");
    }
}

#[test]
fn controls_change_one_percent_and_preserve_other_records() {
    let dir = Scratch::new();
    let header = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT";
    let mut query = format!("{header}\tHG002\n");
    let mut annotated = format!("{header}\tTRUTH\tQUERY\n");
    for i in 1..=200 {
        let p = i * 100;
        writeln!(query, "chr20\t{p}\t.\tA\tT\t80\tPASS\t.\tGT\t0/1").unwrap();
        writeln!(
            annotated,
            "chr20\t{p}\t.\tA\tT\t.\t.\t.\tGT:BD\t0/1:TP\t1|0:TP"
        )
        .unwrap();
    }
    writeln!(query, "chr20\t40000\t.\tA\tT\t80\tPASS\t.\tGT\t0/1").unwrap();
    writeln!(
        annotated,
        "chr20\t40000\t.\tA\tT\t.\t.\t.\tGT:BD\t./.:.\t0/1:FP"
    )
    .unwrap();

    let reference = dir.file("ref.fa", &format!(">chr20\n{}\n", "A".repeat(50_000)));
    dir.file("ref.fa.fai", "chr20\t50000\t7\t50000\t50001\n");
    let bed = dir.file("regions.bed", "chr20\t0\t50000\n");
    let query_path = dir.file("query.vcf", &query);
    let truth = dir.file("truth.vcf", &query);
    let annotation = dir.file("annotated.vcf", &annotated);
    let removed = dir.path("removed.vcf");
    let added = dir.path("added.vcf");
    let args = [
        &query_path,
        &annotation,
        &truth,
        &bed,
        &reference,
        &removed,
        &added,
    ];
    let (code, out, err) = evidence("accuracy-controls", &args.map(String::as_str));
    assert_eq!(code, 0, "{err}");
    assert_eq!(
        out,
        "Removed 2 of 200 true calls. Added 2 false calls to 201 assessed calls.\n"
    );

    let removed_text = fs::read_to_string(&removed).unwrap();
    let added_text = fs::read_to_string(&added).unwrap();
    assert_eq!(query.lines().count() - removed_text.lines().count(), 2);
    assert!(removed_text.contains("chr20\t40000\t"));
    assert_eq!(added_text.lines().count() - query.lines().count(), 2);
    assert!(added_text.starts_with(&query));
    for row in added_text[query.len()..].lines() {
        let f = row.split('\t').collect::<Vec<_>>();
        let p = f[1].parse::<u64>().unwrap();
        assert!(p % 100 > 20 && p % 100 < 80 || p > 20_020 && p.abs_diff(40_000) > 20);
        assert_eq!(&f[3..5], &["A", "C"]);
    }

    let mut bad = args;
    bad[6] = &query_path;
    let (code, _, err) = evidence("accuracy-controls", &bad.map(String::as_str));
    assert_eq!(code, 1);
    assert!(err.contains("must differ"));
    assert_eq!(fs::read_to_string(&query_path).unwrap(), query);
}
