//! A pair of rows the cohort kept with a caveat, from the status file
//! `og identity cohort decide --status-dir` marks to every surface: the
//! summary, both report heads, og-live and the facts export. Each reader has
//! its own test for each status code; this one carries the cohort's own mark
//! through all of them, from a row that was verified on its own inputs.

use std::fs;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::Command;

use og_facts::build::Genome;
use pycompat::json::{Dump, Value, dumps};

const REPO: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../..");

const PAIRS: &str = "#sample_a\tsample_b\trelatedness\tibs0\tibs2\tconcordance\thets_a\thets_b\thets_ab\tshared_hets\thom_alts_a\thom_alts_b\tshared_hom_alts\tn\tx_ibs0\tx_ibs2\texpected_relatedness\n";

fn og(args: &[&str]) -> (i32, String, String) {
    let out = Command::new(env!("CARGO_BIN_EXE_og"))
        .args(args)
        .output()
        .expect("og runs");
    (
        out.status.code().unwrap_or(-1),
        String::from_utf8(out.stdout).unwrap(),
        String::from_utf8(out.stderr).unwrap(),
    )
}

fn tmp(tag: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("og-identity-chain-{tag}-{}", std::process::id()));
    let _ = fs::remove_dir_all(&d);
    fs::create_dir_all(&d).unwrap();
    d
}

fn gz_vcf(path: &Path, sample: &str) {
    let mut e =
        flate2::write::GzEncoder::new(fs::File::create(path).unwrap(), flate2::Compression::fast());
    write!(
        e,
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}\nchr1\t1\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n"
    )
    .unwrap();
    e.finish().unwrap();
}

/// Every base `N`: the facts of an empty folder read no reference.
struct Blank;

impl Genome for Blank {
    fn get(&mut self, _chrom: &str, beg: u64, end: u64) -> Result<Vec<u8>, String> {
        Ok(vec![b'N'; end.saturating_sub(beg) as usize])
    }
}

/// Binds rows A and B of one run, each labelled `sample1`, in their own
/// tasks, then runs the cohort over both records with `relate`'s pairs
/// table `table` and the run's `flags`; the status files go to `status`.
fn cohort(g: &Path, status: &Path, table: &str, flags: &[&str]) -> (i32, String, String) {
    let gd = g.join("genome");
    let sites = g.join("sites.vcf");
    fs::write(
        &sites,
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t5\t.\tA\tG\t.\t.\t.\n",
    )
    .unwrap();
    fs::create_dir_all(gd.join(".owngenome-identity")).unwrap();
    fs::create_dir_all(status).unwrap();
    let mut ids = Vec::new();
    for s in ["A", "B"] {
        let own = g.join(format!("task-{s}"));
        fs::create_dir_all(&own).unwrap();
        let vcf = g.join(format!("{s}.vcf.gz"));
        gz_vcf(&vcf, "sample1");
        let sketch = g.join(format!("{s}.somalier"));
        let mut args = vec![
            "identity",
            "plan",
            "--genome-dir",
            own.to_str().unwrap(),
            "--sample",
            s,
            "--role",
            "vcf",
            "--input",
            vcf.to_str().unwrap(),
            "--sites",
            sites.to_str().unwrap(),
        ];
        let (code, plan, err) = og(&args);
        assert_eq!(code, 0, "{err}");
        let token = token_of(&plan);
        // The sketch stores a name that starts with the plan's prefix, as
        // `somalier extract --sample-prefix` writes it, under the exact head
        // og identity extract gives a VCF's sketch.
        let prefix = og_identity::exact::marked_prefix(
            &format!("og-{}-", &token[..32]),
            &og_identity::evidence::fingerprint(
                &vcf,
                &og_identity::record::file_sha256(&vcf).unwrap(),
                None,
                Some(&og_identity::record::query_digest(&sites).unwrap()),
            )
            .unwrap(),
            true,
        );
        let id = format!("{prefix}{s}");
        let mut bytes = vec![2u8, id.len() as u8];
        bytes.extend_from_slice(id.as_bytes());
        fs::write(&sketch, bytes).unwrap();
        ids.push(id);
        args[1] = "bind";
        args.extend(["--sketch", sketch.to_str().unwrap(), "--token", &token]);
        let (code, out, err) = og(&args);
        assert_eq!(code, 0, "{err}");
        // The row's own status, as identity_row writes it: here verified,
        // so the cohort's caveat must win over a verified row.
        let note = og_identity::bind::Status::Verified.words();
        assert!(out.contains("status\tsingle_source"), "{out}");
        fs::write(
            status.join(format!("{s}.identity.tsv")),
            format!("key\tvalue\nsample\t{s}\nidentity\tverified\ninputs\t2\nnote\t{note}\n"),
        )
        .unwrap();
        let _ = fs::remove_dir_all(gd.join(".owngenome-identity").join(s));
        fs::rename(
            own.join(".owngenome-identity").join(s),
            gd.join(".owngenome-identity").join(s),
        )
        .unwrap();
    }
    let roster = g.join("roster.txt");
    fs::write(&roster, "A\nB\n").unwrap();
    let pairs = g.join("ab.tsv");
    // relate names the pair by the two anchors' stored names.
    let rest: Vec<&str> = table.split('\t').skip(2).collect();
    fs::write(
        &pairs,
        format!("{PAIRS}{}\t{}\t{}", ids[0], ids[1], rest.join("\t")),
    )
    .unwrap();
    let p = format!("A:B={}", pairs.display());
    // The run's policy: its sites file, unless the flags say it has none.
    let policy = if flags.contains(&"--no-sites") {
        vec![]
    } else {
        vec!["--sites", sites.to_str().unwrap()]
    };
    let mut args = vec![
        "identity",
        "cohort",
        "plan",
        "--genome-dir",
        gd.to_str().unwrap(),
        "--roster",
        roster.to_str().unwrap(),
    ];
    args.extend_from_slice(&policy);
    if flags.contains(&"--no-sites") {
        args.push("--no-sites");
    }
    let (code, plan, err) = og(&args);
    assert_eq!(code, 0, "{err}");
    let token = token_of(&plan);
    args[2] = "decide";
    args.extend([
        "--pairs",
        &p,
        "--token",
        &token,
        "--status-dir",
        status.to_str().unwrap(),
    ]);
    args.extend(flags.iter().filter(|f| **f != "--no-sites"));
    og(&args)
}

/// The `token` line of a plan's output.
fn token_of(out: &str) -> String {
    out.lines()
        .find_map(|l| l.strip_prefix("token\t"))
        .unwrap_or_else(|| panic!("no token: {out}"))
        .to_owned()
}

/// What each surface says of sample A, whose status file is `status`.
struct Surfaces {
    summary: String,
    text: String,
    html: String,
    live: String,
    /// The facts export's `qc.identity`.
    facts: String,
}

fn surfaces(g: &Path, status: &Path) -> Surfaces {
    // The folder Nextflow publishes: the cohort's copy under qc/.
    let dir = g.join("A");
    fs::create_dir_all(dir.join("qc")).unwrap();
    fs::copy(status, dir.join("qc/A.identity.tsv")).unwrap();
    let value = og_summary::collect::post::collect(&og_summary::collect::Input {
        sample: "A".into(),
        sample_dir: dir.display().to_string(),
        declared_sex: None,
        assets: Path::new(REPO).join("assets").display().to_string(),
        group: og_summary::collect::Group::All,
        tables: Path::new(REPO).join("bin").display().to_string(),
    })
    .expect("collect");
    let json = dumps(&value, &Dump::default()).unwrap();
    fs::write(dir.join("summary.json"), &json).unwrap();
    let summary = og_render::model::Summary::parse(&json).expect("parse the summary");
    let text = og_render::text::report(&summary).expect("text report");
    let html = og_render::html::report(&summary).expect("HTML report");
    let live = dumps(
        &og_live::results::build("A", &value, None).expect("live results"),
        &Dump::default(),
    )
    .unwrap();
    let panels = og_facts::panels::Panels::load(&Path::new(REPO).join("assets")).unwrap();
    let built = og_facts::build::build("A", &dir, &panels, &mut Blank).expect("facts");
    let facts = match &built.doc {
        Value::Object(doc) => match doc.get("qc") {
            Some(Value::Object(qc)) => match qc.get("identity") {
                Some(Value::Str(s)) => s.clone(),
                _ => String::new(),
            },
            _ => String::new(),
        },
        _ => String::new(),
    };
    let Value::Object(root) = &value else {
        panic!("not an object")
    };
    let summary = match root.get("run") {
        Some(Value::Object(run)) => match run.get("input_identity") {
            Some(Value::Str(s)) => s.clone(),
            _ => String::new(),
        },
        _ => String::new(),
    };
    Surfaces {
        summary,
        text,
        html,
        live,
        facts,
    }
}

#[test]
fn a_pair_kept_under_the_override_reaches_every_surface() {
    let g = tmp("override");
    let status = g.join("status");
    // Too few heterozygous sites to tell: refused without the override,
    // kept with it.
    let thin = "a\tb\t0.962\t0\t6300\t0.9\t310\t300\t1\t1\t1\t1\t1\t6412\t0\t0\t-1\n";
    let (code, _, err) = cohort(&g, &status, thin, &[]);
    assert_eq!(code, 1, "{err}");
    let (code, out, err) = cohort(&g, &status, thin, &["--allow-unverified"]);
    assert_eq!(
        (code, out.as_str()),
        (
            0,
            "status\t1\tinconclusive_override\nstatus\t2\tinconclusive_override\npairs\t1\n"
        ),
        "{err}"
    );
    let s = surfaces(&g, &status.join("A.identity.tsv"));
    assert_eq!(s.summary, "inconclusive_override");
    let words = "Input identity: INCONCLUSIVE, accepted under the override";
    assert!(s.text.contains(words), "{}", s.text);
    assert!(s.html.contains(words), "the HTML head");
    assert!(
        s.live.contains("INCONCLUSIVE, accepted under the override")
            && s.live
                .contains("The inputs were not shown to be one person"),
        "{}",
        s.live
    );
    assert_eq!(s.facts, "inconclusive_override");
    for doc in [&s.text, &s.html, &s.live] {
        assert!(!doc.contains("Input identity: verified"));
    }
    let _ = fs::remove_dir_all(&g);
}

#[test]
fn a_pair_kept_without_a_comparison_reaches_every_surface() {
    let g = tmp("unchecked");
    let status = g.join("status");
    let any = "a\tb\t0.05\t0\t900\t0.9\t2000\t2000\t1\t1\t1\t1\t1\t6412\t0\t0\t-1\n";
    let (code, out, err) = cohort(&g, &status, any, &["--no-sites"]);
    assert_eq!(
        (code, out.as_str()),
        (
            0,
            "status\t1\tnot_checked\nstatus\t2\tnot_checked\npairs\t1\n"
        ),
        "{err}"
    );
    let s = surfaces(&g, &status.join("A.identity.tsv"));
    assert_eq!(s.summary, "not_checked");
    let words = "Input identity: NOT CHECKED";
    assert!(s.text.contains(words), "{}", s.text);
    assert!(s.html.contains(words), "the HTML head");
    assert!(
        s.live.contains("Whose data each input is was not checked"),
        "{}",
        s.live
    );
    assert_eq!(s.facts, "not_checked");
    for doc in [&s.text, &s.html, &s.live] {
        assert!(!doc.contains("Input identity: verified"));
    }
    let _ = fs::remove_dir_all(&g);
}
