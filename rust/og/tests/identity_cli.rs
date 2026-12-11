//! `og identity plan|bind|cohort|compare` as scripts/lib/identity.sh calls it: the
//! lines it prints, its exit codes, and the header it reads itself.

use std::fs;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::Command;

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
    let d = std::env::temp_dir().join(format!("og-identity-cli-{tag}-{}", std::process::id()));
    let _ = fs::remove_dir_all(&d);
    fs::create_dir_all(&d).unwrap();
    d
}

/// A somalier sites file of two sites, written beside the test's files.
fn sites(g: &Path) -> String {
    let p = g.join("sites.vcf");
    fs::write(
        &p,
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t5\t.\tA\tG\t.\t.\t.\nchr2\t7\t.\tC\tT\t.\t.\t.\n",
    )
    .unwrap();
    p.display().to_string()
}

/// A gzipped gVCF of one sample: a reference block, then a call.
fn gz_gvcf(path: &Path, sample: &str) {
    let mut e =
        flate2::write::GzEncoder::new(fs::File::create(path).unwrap(), flate2::Compression::fast());
    write!(
        e,
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}\nchr1\t1\t.\tA\t<*>\t.\t.\tEND=4\tGT\t0/0\nchr1\t5\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n"
    )
    .unwrap();
    e.finish().unwrap();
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

/// `out` without its `token` and `prefix` lines, and the token.
fn token_of(out: &str) -> (String, String) {
    let mut rest = String::new();
    let mut token = String::new();
    for l in out.lines() {
        if let Some(t) = l.strip_prefix("token\t") {
            token = t.to_owned();
        } else if let Some(p) = l.strip_prefix("prefix\t") {
            assert_eq!(p, prefix_of(&token), "{out}");
        } else {
            rest.push_str(l);
            rest.push('\n');
        }
    }
    assert_eq!(token.len(), 64, "{out}");
    (rest, token)
}

/// The prefix `og identity plan` prints for its token.
fn prefix_of(token: &str) -> String {
    format!("og-{}-", &token[..32])
}

/// A sketch in somalier 0.3.7's layout: a version byte, the stored name's
/// length, the name, then bytes standing for the counts.
fn write_sketch(path: &Path, name: &str) {
    let mut b = vec![2u8, name.len() as u8];
    b.extend_from_slice(name.as_bytes());
    b.extend_from_slice(b"counts");
    fs::write(path, b).unwrap();
}

/// The name a sketch stores.
fn stored(path: &str) -> String {
    let b = fs::read(path).unwrap();
    String::from_utf8(b[2..2 + usize::from(b[1])].to_vec()).unwrap()
}

/// A pairs table with its one pair named `a` and `b`, as `somalier relate`
/// names a pair by its sketches' stored names.
fn named(table: &str, a: &str, b: &str) -> String {
    table
        .lines()
        .map(|l| {
            if l.starts_with('#') {
                format!("{l}\n")
            } else {
                let rest: Vec<&str> = l.split('\t').skip(2).collect();
                format!("{a}\t{b}\t{}\n", rest.join("\t"))
            }
        })
        .collect()
}

/// A pairs table of files that cover the same sites: equal genotypes at a
/// share of the 6,412 sites that follows the relatedness.
fn table(rel: f64) -> String {
    let ibs2 = (6412.0 * (0.5 + 0.5 * rel)).round();
    format!("{PAIRS}a\tb\t{rel}\t0\t{ibs2}\t0.9\t2000\t2000\t1\t1\t1\t1\t1\t6412\t0\t0\t-1\n")
}

/// `og identity plan` then `bind` on one input, as identity_check runs them:
/// bind gets the plan's token, `sketch` when the plan asks for one, and
/// `extra` (the tables). Returns bind's exit code, stdout and stderr.
/// The sketch stores a name that starts with the plan's prefix, and each
/// table in `extra` is renamed to that sketch and the anchor the plan
/// names for its sample, as `somalier extract` and `relate` would write
/// them.
fn plan_bind(common: &[&str], sketch: &Path, extra: &[&str]) -> (i32, String, String) {
    let mut args = vec!["identity", "plan"];
    args.extend_from_slice(common);
    let (code, out, err) = og(&args);
    assert_eq!(code, 0, "{err}");
    let (rest, token) = token_of(&out);
    let id = format!("{}input", prefix_of(&token));
    args[1] = "bind";
    args.extend(["--token", token.as_str()]);
    if rest.contains("action\tsketch\n") {
        write_sketch(sketch, &id);
        args.extend(["--sketch", sketch.to_str().unwrap()]);
    }
    for arg in extra {
        let Some((with, file)) = arg.split_once('=') else {
            continue;
        };
        let anchor = rest
            .lines()
            .filter_map(|l| l.strip_prefix(&format!("compare\t{with}\t")))
            .find_map(|l| l.split('\t').next())
            .filter(|p| *p != "-");
        if let Some(anchor) = anchor {
            let text = fs::read_to_string(file).unwrap();
            fs::write(file, named(&text, &id, &stored(anchor))).unwrap();
        }
    }
    args.extend_from_slice(extra);
    og(&args)
}

const PAIRS: &str = "#sample_a\tsample_b\trelatedness\tibs0\tibs2\tconcordance\thets_a\thets_b\thets_ab\tshared_hets\thom_alts_a\thom_alts_b\tshared_hom_alts\tn\tx_ibs0\tx_ibs2\texpected_relatedness\n";

#[test]
fn help_and_usage_errors() {
    let (code, out, _) = og(&["identity", "--help"]);
    assert_eq!(code, 0);
    assert!(out.starts_with("usage: og identity plan"), "{out}");
    let (code, _, err) = og(&["identity", "nope"]);
    assert_eq!(code, 2);
    assert!(err.contains("unknown verb 'nope'"), "{err}");
    let (code, _, err) = og(&["identity", "plan", "--sample", "S"]);
    assert_eq!(code, 2);
    assert!(err.contains("--genome-dir is required"), "{err}");
    let g = tmp("usage");
    let vcf = g.join("in.vcf.gz");
    gz_vcf(&vcf, "S");
    let (code, _, err) = og(&[
        "identity",
        "plan",
        "--genome-dir",
        g.to_str().unwrap(),
        "--sample",
        "S",
        "--role",
        "vcf",
        "--input",
        vcf.to_str().unwrap(),
    ]);
    assert_eq!(code, 2);
    assert!(err.contains("give --sites FILE or --no-sites"), "{err}");
    let _ = fs::remove_dir_all(&g);
}

#[test]
fn plan_then_bind_a_vcf_read_by_og_itself() {
    let g = tmp("plan-bind");
    let vcf = g.join("in.vcf.gz");
    gz_vcf(&vcf, "KIT7");
    let gd = g.join("genome");
    fs::create_dir_all(&gd).unwrap();
    let sites = sites(&g);
    let common = |verb: &str| -> Vec<String> {
        [
            "identity",
            verb,
            "--genome-dir",
            gd.to_str().unwrap(),
            "--sample",
            "S",
            "--role",
            "vcf",
            "--input",
            vcf.to_str().unwrap(),
            "--run",
            "r1",
            "--sites",
            sites.as_str(),
        ]
        .map(String::from)
        .to_vec()
    };
    let args = common("plan");
    let (code, out, err) = og(&args.iter().map(String::as_str).collect::<Vec<_>>());
    assert_eq!(code, 0, "{err}");
    let (out, token) = token_of(&out);
    assert_eq!(
        out,
        "label\tKIT7\nverdict\tnew-alias\nkind\twgs-vcf\naction\tsketch\n"
    );
    let sketch = g.join("x.somalier");
    write_sketch(&sketch, &format!("{}x", prefix_of(&token)));
    // bind needs the plan's token.
    let mut args = common("bind");
    args.extend(["--sketch".into(), sketch.to_str().unwrap().into()]);
    let (code, _, err) = og(&args.iter().map(String::as_str).collect::<Vec<_>>());
    assert_eq!(code, 2, "{err}");
    assert!(err.contains("--token is required"), "{err}");
    let mut wrong = args.clone();
    wrong.extend(["--token".into(), "0".repeat(64)]);
    let (code, _, err) = og(&wrong.iter().map(String::as_str).collect::<Vec<_>>());
    assert_eq!(code, 1, "{err}");
    assert!(err.contains("changed while it was being checked"), "{err}");
    args.extend(["--token".into(), token]);
    let (code, out, err) = og(&args.iter().map(String::as_str).collect::<Vec<_>>());
    assert_eq!(code, 0, "{err}");
    assert_eq!(
        out,
        format!(
            "label\tKIT7\nverdict\tnew-alias\nkind\twgs-vcf\nstatus\tsingle_source\nnote\t{}\n",
            og_identity::bind::Status::SingleSource.words()
        )
    );
    assert_eq!(
        err,
        "NOTICE: sample 'S': binding input label 'KIT7' as an alias of 'S'\n"
    );
    // Bound: the same file again needs nothing.
    let args = common("plan");
    let (_, out, _) = og(&args.iter().map(String::as_str).collect::<Vec<_>>());
    assert_eq!(
        token_of(&out).0,
        "label\tKIT7\nverdict\tknown-alias\nkind\twgs-vcf\naction\tnone\n"
    );
    // A new file names the anchor to compare with.
    let vcf2 = g.join("in2.g.vcf.gz");
    gz_gvcf(&vcf2, "S");
    let args = [
        "identity",
        "plan",
        "--genome-dir",
        gd.to_str().unwrap(),
        "--sample",
        "S",
        "--role",
        "gvcf",
        "--input",
        vcf2.to_str().unwrap(),
        "--sites",
        sites.as_str(),
    ];
    let (_, out, _) = og(&args);
    let (_, token) = token_of(&out);
    let compare: Vec<&str> = out.lines().filter(|l| l.starts_with("compare\t")).collect();
    let anchor = stored(compare[0].split('\t').nth(2).unwrap());
    assert_eq!(compare.len(), 1, "{out}");
    // A gVCF against the variants-only anchor: relate --unknown.
    assert!(
        compare[0].starts_with("compare\tS\t") && compare[0].ends_with(".somalier\tunknown"),
        "{out}"
    );
    // Another person: refused with exit 1 and og's ERROR line.
    let pairs = g.join("p.pairs.tsv");
    fs::write(
        &pairs,
        named(
            &format!(
                "{PAIRS}a\tb\t0.04\t300\t900\t0.4\t2000\t2000\t1\t1\t1\t1\t1\t5000\t0\t0\t-1\n"
            ),
            &format!("{}in2", prefix_of(&token)),
            &anchor,
        ),
    )
    .unwrap();
    let pairs_arg = format!("S={}", pairs.display());
    let mut args = args.to_vec();
    args[1] = "bind";
    // An unknown pair: the same table stands for the one related without
    // --unknown (files that cover the same sites).
    args.extend([
        "--pairs", &pairs_arg, "--joint", &pairs_arg, "--token", &token,
    ]);
    let (code, out, err) = og(&args);
    assert_eq!(code, 1);
    assert!(out.is_empty());
    assert!(
        err.starts_with("ERROR: sample 'S': ") && err.contains("is not the same person"),
        "{err}"
    );
    let _ = fs::remove_dir_all(&g);
}

#[test]
fn a_transposed_label_is_refused_at_plan() {
    let g = tmp("transposed");
    let vcf = g.join("b.vcf.gz");
    gz_vcf(&vcf, "A");
    let roster = g.join("roster.txt");
    fs::write(&roster, "A\nB\n").unwrap();
    let (code, _, err) = og(&[
        "identity",
        "plan",
        "--genome-dir",
        g.join("genome").to_str().unwrap(),
        "--sample",
        "B",
        "--role",
        "vcf",
        "--input",
        vcf.to_str().unwrap(),
        "--roster",
        roster.to_str().unwrap(),
        "--no-sites",
    ]);
    assert_eq!(code, 1);
    assert!(
        err.contains("names sample 'A', which is another sample here"),
        "{err}"
    );
    // A stale header sidecar beside the VCF, naming the row's own sample:
    // og reads the VCF's own header, so the sidecar cannot hide the swap.
    let side = g.join("b.header.txt");
    fs::write(
        &side,
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tB\n",
    )
    .unwrap();
    let zeros = "0".repeat(64);
    let genome = g.join("genome");
    for verb in ["plan", "bind"] {
        let mut args = vec![
            "identity",
            verb,
            "--genome-dir",
            genome.to_str().unwrap(),
            "--sample",
            "B",
            "--role",
            "vcf",
            "--input",
            vcf.to_str().unwrap(),
            "--roster",
            roster.to_str().unwrap(),
            "--header",
            side.to_str().unwrap(),
            "--no-sites",
        ];
        if verb == "bind" {
            args.extend(["--token", zeros.as_str()]);
        }
        let (code, out, err) = og(&args);
        assert_eq!(code, 1, "{verb}: {out}{err}");
        assert!(
            err.contains("--header is read for a CRAM only"),
            "{verb}: {err}"
        );
    }
    assert!(
        !g.join("genome")
            .join(".owngenome-identity")
            .join("B")
            .exists()
    );
    let _ = fs::remove_dir_all(&g);
}

/// A BAM whose header text is `sam`.
fn bam_file(path: &Path, sam: &str) {
    let mut raw = b"BAM\x01".to_vec();
    raw.extend_from_slice(&(sam.len() as u32).to_le_bytes());
    raw.extend_from_slice(sam.as_bytes());
    raw.extend_from_slice(&0u32.to_le_bytes());
    let mut e =
        flate2::write::GzEncoder::new(fs::File::create(path).unwrap(), flate2::Compression::fast());
    e.write_all(&raw).unwrap();
    e.finish().unwrap();
}

#[test]
fn the_format_and_header_come_from_the_bytes_and_a_sidecar_is_checked() {
    let g = tmp("format");
    let genome = g.join("genome");
    let roster = g.join("roster.txt");
    fs::write(&roster, "A\nB\n").unwrap();
    // A BAM whose own read group names A, named like a CRAM, with a stale
    // sidecar that names B.
    let bam = g.join("b.cram");
    bam_file(&bam, "@HD\tVN:1.6\n@RG\tID:1\tSM:A\n");
    let side = g.join("b.header.txt");
    fs::write(&side, "@HD\tVN:1.6\n@RG\tID:1\tSM:B\n").unwrap();
    let zeros = "0".repeat(64);
    let run = |verb: &str, role: &str, input: &Path, header: Option<&Path>| {
        let mut args = vec![
            "identity".to_owned(),
            verb.to_owned(),
            "--genome-dir".into(),
            genome.display().to_string(),
            "--sample".into(),
            "B".into(),
            "--role".into(),
            role.into(),
            "--input".into(),
            input.display().to_string(),
            "--roster".into(),
            roster.display().to_string(),
            "--no-sites".into(),
        ];
        if let Some(h) = header {
            args.extend(["--header".into(), h.display().to_string()]);
        }
        if verb == "bind" {
            args.extend(["--token".into(), zeros.clone()]);
        }
        let args: Vec<&str> = args.iter().map(String::as_str).collect();
        og(&args)
    };
    // Given as a CRAM: the bytes are a BAM, so the role is refused and the
    // sidecar is never read; nothing is recorded.
    for verb in ["plan", "bind"] {
        let (code, out, err) = run(verb, "cram", &bam, Some(&side));
        assert_eq!(code, 1, "{verb}: {out}{err}");
        assert!(
            err.contains("was given as a CRAM, but its bytes are a BAM"),
            "{verb}: {err}"
        );
    }
    assert!(!genome.join(".owngenome-identity").join("B").exists());
    // Given as the BAM it is: its own header names A, another row here.
    let (code, _, err) = run("plan", "bam", &bam, None);
    assert_eq!(code, 1, "{err}");
    assert!(err.contains("names sample 'A'"), "{err}");
    // A CRAM's bytes (samtools 1.25 wrote it; its read group names S): og
    // reads its header itself. A sidecar is a claim checked against it.
    let cram = g.join("c.cram");
    fs::copy(
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/fixtures/identity-index/s.cram"),
        &cram,
    )
    .unwrap();
    let (code, out, err) = run("plan", "cram", &cram, None);
    assert_eq!(code, 0, "{err}");
    assert!(out.contains("label\tS\n"), "{out}");
    for verb in ["plan", "bind"] {
        let (code, out, err) = run(verb, "cram", &cram, Some(&side));
        assert_eq!(code, 1, "{verb}: {out}{err}");
        assert!(
            err.contains("names other read-group samples than the CRAM's own header"),
            "{verb}: {err}"
        );
    }
    assert!(!genome.join(".owngenome-identity").join("B").exists());
    let same = g.join("c.header.txt");
    fs::write(
        &same,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:2000\n@RG\tID:rg\tSM:S\n@PG\tID:samtools\tPN:samtools\n",
    )
    .unwrap();
    let (code, out, err) = run("plan", "cram", &cram, Some(&same));
    assert_eq!(code, 0, "{err}");
    assert!(out.contains("label\tS\n"), "{out}");
    // A VCF given as a BAM, and as a gVCF: refused by its bytes.
    let vcf = g.join("v.vcf.gz");
    gz_vcf(&vcf, "B");
    for (role, given) in [("bam", "BAM"), ("gvcf", "gVCF")] {
        let (code, _, err) = run("plan", role, &vcf, None);
        assert_eq!(code, 1, "{role}: {err}");
        assert!(
            err.contains(&format!("was given as a {given}, but its bytes are a VCF")),
            "{role}: {err}"
        );
    }
    let _ = fs::remove_dir_all(&g);
}

#[test]
fn the_evidence_verb_prints_what_the_fingerprint_reads() {
    let g = tmp("evidence");
    let vcf = g.join("s.vcf.gz");
    gz_vcf(&vcf, "S");
    let chr = sites(&g);
    // The same sites with chr dropped: one layout, another query.
    let nochr = g.join("sites-nochr.vcf");
    fs::write(
        &nochr,
        fs::read_to_string(&chr).unwrap().replace("\nchr", "\n"),
    )
    .unwrap();
    let evidence = |sites: &str| {
        let (code, out, err) = og(&[
            "identity",
            "evidence",
            "--input",
            vcf.to_str().unwrap(),
            "--sites",
            sites,
        ]);
        assert_eq!(code, 0, "{err}");
        out
    };
    let a = evidence(&chr);
    let whats: Vec<&str> = a.lines().map(|l| l.split('\t').next().unwrap()).collect();
    assert_eq!(
        whats,
        ["content", "index", "reference", "sites", "fingerprint"]
    );
    assert!(a.contains("index\t-\t-\t-\n"), "no index yet: {a}");
    // An index htslib opens is named, with its form and path.
    let tbi = g.join("s.vcf.gz.tbi");
    fs::write(&tbi, "an index").unwrap();
    let b = evidence(&chr);
    assert!(
        b.contains(&format!("index\t+.tbi\t{}\t", tbi.display())),
        "{b}"
    );
    let n = evidence(nochr.to_str().unwrap());
    let line = |out: &str, what: &str| {
        out.lines()
            .find(|l| l.starts_with(what))
            .unwrap()
            .to_owned()
    };
    assert_ne!(line(&b, "sites\t"), line(&n, "sites\t"));
    assert_ne!(line(&b, "fingerprint\t"), line(&n, "fingerprint\t"));
    let _ = fs::remove_dir_all(&g);
}

#[test]
fn an_input_bound_on_chr_names_is_checked_again_on_a_copy_without_chr() {
    // somalier asks htslib for each site by the contig name its sites file
    // gives: chr1 and 1 read other records of one VCF. The same panel
    // without chr is another query, so a binding made on one is not reused
    // on the other.
    let g = tmp("query");
    let vcf = g.join("in.vcf.gz");
    gz_vcf(&vcf, "S");
    let gd = g.join("genome");
    fs::create_dir_all(&gd).unwrap();
    let chr = sites(&g);
    let nochr = g.join("sites-nochr.vcf");
    fs::write(
        &nochr,
        fs::read_to_string(&chr).unwrap().replace("\nchr", "\n"),
    )
    .unwrap();
    let common = |sites: &str| -> Vec<String> {
        [
            "--genome-dir",
            gd.to_str().unwrap(),
            "--sample",
            "S",
            "--role",
            "vcf",
            "--input",
            vcf.to_str().unwrap(),
            "--run",
            "r1",
            "--sites",
            sites,
        ]
        .map(String::from)
        .to_vec()
    };
    let plan = |sites: &str| {
        let mut args = vec!["identity".to_owned(), "plan".to_owned()];
        args.extend(common(sites));
        let (code, out, err) = og(&args.iter().map(String::as_str).collect::<Vec<_>>());
        assert_eq!(code, 0, "{err}");
        token_of(&out)
    };
    let c = common(&chr);
    let (code, _, err) = plan_bind(
        &c.iter().map(String::as_str).collect::<Vec<_>>(),
        &g.join("x.somalier"),
        &[],
    );
    assert_eq!(code, 0, "{err}");
    let (again, _) = plan(&chr);
    assert!(
        again.contains("action\tnone\n"),
        "bound on chr names: {again}"
    );
    let (other, _) = plan(nochr.to_str().unwrap());
    assert!(
        other.contains("action\tsketch\n"),
        "the copy without chr reused the binding made on chr names: {other}"
    );
    let _ = fs::remove_dir_all(&g);
}

#[test]
fn the_helper_verbs_print_the_one_rule() {
    // cpsr-id: CPSR's 3..40 characters, counted in characters.
    for (name, want) in [
        ("A", "A_cpsr"),
        ("S1", "S1_cpsr"),
        ("abc", "abc"),
        (&*"a".repeat(40), &*"a".repeat(40)),
        (&*"b".repeat(41), &*"b".repeat(40)),
    ] {
        let (code, out, err) = og(&["identity", "cpsr-id", name]);
        assert_eq!(
            (code, out.as_str()),
            (0, format!("{want}\n").as_str()),
            "{err}"
        );
    }
    let (code, _, _) = og(&["identity", "cpsr-id"]);
    assert_eq!(code, 2);
    // roster: the first column, CRLF line ends, a header row, comments and
    // blank lines.
    let g = tmp("verbs");
    let r = g.join("roster.tsv");
    fs::write(&r, "sample\tfastq_1\r\nA\tx.fq\r\n# note\r\n\r\nB\r\n").unwrap();
    let (code, out, err) = og(&["identity", "roster", r.to_str().unwrap()]);
    assert_eq!((code, out.as_str()), (0, "A\nB\n"), "{err}");
    // anchor-role: nothing for a sample with no record, else the anchor's
    // role.
    let gd = g.join("genome");
    fs::create_dir_all(&gd).unwrap();
    let role = |s: &str| {
        og(&[
            "identity",
            "anchor-role",
            "--genome-dir",
            gd.to_str().unwrap(),
            "--sample",
            s,
        ])
    };
    assert_eq!(role("S"), (0, String::new(), String::new()));
    let vcf = g.join("s.g.vcf.gz");
    gz_gvcf(&vcf, "S");
    let (code, out, err) = og(&[
        "identity",
        "plan",
        "--genome-dir",
        gd.to_str().unwrap(),
        "--sample",
        "S",
        "--role",
        "gvcf",
        "--input",
        vcf.to_str().unwrap(),
        "--no-sites",
    ]);
    assert_eq!(code, 0, "{err}");
    let (_, token) = token_of(&out);
    let (code, _, err) = og(&[
        "identity",
        "bind",
        "--genome-dir",
        gd.to_str().unwrap(),
        "--sample",
        "S",
        "--role",
        "gvcf",
        "--input",
        vcf.to_str().unwrap(),
        "--no-sites",
        "--token",
        &token,
    ]);
    assert_eq!(code, 0, "{err}");
    assert_eq!(role("S"), (0, "gvcf\n".into(), String::new()));
    let _ = fs::remove_dir_all(&g);
}

#[test]
fn compare_prints_the_verdict() {
    let g = tmp("compare");
    let p = g.join("p.tsv");
    fs::write(
        &p,
        format!("{PAIRS}a\tb\t0.97\t0\t6350\t0.9\t2000\t2000\t1\t1\t1\t1\t1\t6412\t0\t0\t-1\n"),
    )
    .unwrap();
    let (code, out, _) = og(&["identity", "compare", p.to_str().unwrap()]);
    assert_eq!(code, 0);
    assert_eq!(out, "verdict\tsame\nrelatedness\t0.9700\nsites\t6412\n");
    // A --unknown table of one person with reciprocal dropout, and the same
    // pair without --unknown: the sites both genotyped agree.
    let u = g.join("u.tsv");
    fs::write(
        &u,
        format!("{PAIRS}a\tb\t0.55\t0\t16500\t0.9\t1000\t1000\t1\t700\t1\t1\t1\t17766\t0\t0\t-1\n"),
    )
    .unwrap();
    let j = g.join("j.tsv");
    fs::write(
        &j,
        format!("{PAIRS}a\tb\t0.99\t0\t1386\t0.9\t700\t700\t1\t700\t1\t1\t1\t1400\t0\t0\t-1\n"),
    )
    .unwrap();
    let (code, out, _) = og(&[
        "identity",
        "compare",
        u.to_str().unwrap(),
        j.to_str().unwrap(),
    ]);
    assert_eq!(code, 0);
    assert_eq!(
        out,
        "verdict\tinconclusive\nrelatedness\tNA\nsites\t17766\n"
    );
    fs::write(
        &p,
        format!("{PAIRS}a\tb\t0.97\t0\t900\t0.9\t2000\t2000\t1\t1\t1\t1\t1\t412\t0\t0\t-1\n"),
    )
    .unwrap();
    let (_, out, _) = og(&["identity", "compare", p.to_str().unwrap()]);
    assert_eq!(out, "verdict\tinconclusive\nrelatedness\tNA\nsites\t412\n");
    let _ = fs::remove_dir_all(&g);
}

#[test]
fn cohort_settles_two_rows_that_share_a_placeholder() {
    let g = tmp("cohort");
    let gd = g.join("genome");
    fs::create_dir_all(&gd).unwrap();
    let sites = sites(&g);
    // Nextflow binds each row in its own task, against its own record only;
    // the cohort step then reads all of the run's records together.
    for (s, f) in [("A", "a.vcf.gz"), ("B", "b.vcf.gz")] {
        let own = g.join(format!("task-{s}"));
        fs::create_dir_all(&own).unwrap();
        let vcf = g.join(f);
        gz_vcf(&vcf, "sample1");
        let sketch = g.join(format!("{s}.somalier"));
        let (code, _, err) = plan_bind(
            &[
                "--genome-dir",
                own.to_str().unwrap(),
                "--sample",
                s,
                "--role",
                "vcf",
                "--input",
                vcf.to_str().unwrap(),
                "--sites",
                sites.as_str(),
            ],
            &sketch,
            &[],
        );
        assert_eq!(code, 0, "{err}");
        let to = gd.join(".owngenome-identity");
        fs::create_dir_all(&to).unwrap();
        fs::rename(own.join(".owngenome-identity").join(s), to.join(s)).unwrap();
    }
    let roster = g.join("roster.txt");
    fs::write(&roster, "A\nB\n").unwrap();
    let base = [
        "identity",
        "cohort",
        "plan",
        "--genome-dir",
        gd.to_str().unwrap(),
        "--roster",
        roster.to_str().unwrap(),
        "--sites",
        sites.as_str(),
    ];
    let (code, out, err) = og(&base);
    assert_eq!(code, 0, "{err}");
    let (out, token) = token_of(&out);
    let f: Vec<&str> = out.trim_end().split('\t').collect();
    assert_eq!(
        (f[0], f[1], f[2], f[5]),
        ("pair", "A", "B", "unknown"),
        "{out}"
    );
    assert!(
        f[3].ends_with(".somalier") && f[4].ends_with(".somalier"),
        "{out}"
    );
    let pairs = g.join("ab.tsv");
    let (id_a, id_b) = (stored(f[3]), stored(f[4]));
    let decide = |rel: f64, token: &str| {
        fs::write(&pairs, named(&table(rel), &id_a, &id_b)).unwrap();
        let mut args = base.to_vec();
        args[2] = "decide";
        let p = format!("A:B={}", pairs.display());
        args.extend(["--pairs", &p, "--joint", &p, "--token", token]);
        og(&args)
    };
    let (code, out, err) = decide(0.05, &token);
    assert_eq!((code, out.as_str()), (0, "pairs\t1\n"), "{err}");
    assert!(err.contains("the genotypes show two people"), "{err}");
    let (code, _, err) = decide(0.99, &token);
    assert_eq!(code, 1);
    assert!(
        err.starts_with(
            "ERROR: sample 'B': its input labelled 'sample1' is the same person as sample 'A'"
        ),
        "{err}"
    );
    // Too few sites, under the override: both samples' status files, the
    // copies the reports read, say so.
    let status = g.join("status");
    fs::create_dir_all(&status).unwrap();
    for s in ["A", "B"] {
        fs::write(
            status.join(format!("{s}.identity.tsv")),
            format!(
                "key\tvalue\nsample\t{s}\nidentity\tsingle_source\ninputs\t1\nnote\tone input\n"
            ),
        )
        .unwrap();
    }
    fs::write(
        &pairs,
        named(
            &format!("{PAIRS}a\tb\t0.99\t0\t900\t0.9\t2000\t2000\t1\t1\t1\t1\t1\t300\t0\t0\t-1\n"),
            &id_a,
            &id_b,
        ),
    )
    .unwrap();
    let mut args = base.to_vec();
    args[2] = "decide";
    let p = format!("A:B={}", pairs.display());
    args.extend(["--pairs", &p, "--joint", &p, "--token", &token]);
    let (code, _, err) = og(&args);
    assert_eq!(code, 1, "too few sites without the override: {err}");
    let st = status.to_str().unwrap();
    args.extend(["--allow-unverified", "--status-dir", st]);
    let (code, out, err) = og(&args);
    assert_eq!(
        (code, out.as_str()),
        (
            0,
            "status\tA\tinconclusive_override\nstatus\tB\tinconclusive_override\npairs\t1\n"
        ),
        "{err}"
    );
    for s in ["A", "B"] {
        let text = fs::read_to_string(status.join(format!("{s}.identity.tsv"))).unwrap();
        assert!(text.contains("identity\tinconclusive_override\n"), "{text}");
        assert!(
            text.contains("note\tINCONCLUSIVE, accepted under the override: "),
            "{text}"
        );
    }
    // B's anchor sketched again after the plan: its table may be of the old
    // sketch, so nothing is settled.
    let kept = fs::read_dir(gd.join(".owngenome-identity").join("B"))
        .unwrap()
        .flatten()
        .map(|e| e.path())
        .find(|p| p.extension().is_some_and(|x| x == "somalier"))
        .unwrap();
    fs::write(&kept, "another sketch").unwrap();
    let (code, _, err) = decide(0.05, &token);
    assert_eq!(code, 1, "{err}");
    assert!(
        err.contains("changed while the run's shared labels were being checked"),
        "{err}"
    );
    let _ = fs::remove_dir_all(&g);
}

#[test]
fn a_cohort_retry_on_another_panel_is_not_related_on_the_old_sketches() {
    // Run 1, panel P: rows A and B each give a gVCF (the anchor) and a VCF,
    // both labelled sample1, of two people. Run 2 gives only the VCFs,
    // already bound, with one site of the panel moved (P'). Both anchors
    // still hold sketches made on P; relate on P' would read other loci.
    // (Sites only reordered are the same panel: somalier sorts them.)
    let g = tmp("cohort-panel");
    let gd = g.join("genome");
    fs::create_dir_all(&gd).unwrap();
    let sites = sites(&g);
    let reordered = g.join("sites-moved.vcf");
    fs::write(
        &reordered,
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t5\t.\tA\tG\t.\t.\t.\nchr2\t9\t.\tC\tT\t.\t.\t.\n",
    )
    .unwrap();
    let reordered = reordered.display().to_string();
    let same = g.join("same.tsv");
    fs::write(&same, table(0.98)).unwrap();
    let to = gd.join(".owngenome-identity");
    fs::create_dir_all(&to).unwrap();
    for s in ["A", "B"] {
        let own = g.join(format!("task-{s}"));
        fs::create_dir_all(&own).unwrap();
        let sketch = g.join(format!("{s}.somalier"));
        for role in ["gvcf", "vcf"] {
            let f = g.join(format!("{s}.{role}.gz"));
            if role == "gvcf" {
                gz_gvcf(&f, "sample1");
            } else {
                gz_vcf(&f, "sample1");
            }
            let p = format!("{s}={}", same.display());
            let (code, _, err) = plan_bind(
                &[
                    "--genome-dir",
                    own.to_str().unwrap(),
                    "--sample",
                    s,
                    "--role",
                    role,
                    "--input",
                    f.to_str().unwrap(),
                    "--sites",
                    sites.as_str(),
                ],
                &sketch,
                &["--pairs", &p, "--joint", &p],
            );
            assert_eq!(code, 0, "{err}");
        }
        fs::rename(own.join(".owngenome-identity").join(s), to.join(s)).unwrap();
    }
    // Run 2: the VCFs again, on P': bound already, nothing to compare.
    for s in ["A", "B"] {
        let f = g.join(format!("{s}.vcf.gz"));
        let (code, out, err) = og(&[
            "identity",
            "plan",
            "--genome-dir",
            gd.to_str().unwrap(),
            "--sample",
            s,
            "--role",
            "vcf",
            "--input",
            f.to_str().unwrap(),
            "--sites",
            reordered.as_str(),
        ]);
        assert_eq!(code, 0, "{err}");
        assert!(out.contains("action\tnone\n"), "{out}");
    }
    let roster = g.join("roster.txt");
    fs::write(&roster, "A\nB\n").unwrap();
    let cohort = |mode: &str, panel: &str, extra: &[&str]| {
        let mut args = vec![
            "identity",
            "cohort",
            mode,
            "--genome-dir",
            gd.to_str().unwrap(),
            "--roster",
            roster.to_str().unwrap(),
            "--sites",
            panel,
        ];
        args.extend_from_slice(extra);
        og(&args)
    };
    let two = g.join("two.tsv");
    let two_arg = format!("A:B={}", two.display());
    // P': the pair is not related, and cannot be settled.
    let (code, out, err) = cohort("plan", &reordered, &[]);
    assert_eq!(code, 0, "{err}");
    let (rest, token) = token_of(&out);
    let f: Vec<&str> = rest.trim_end().split('\t').collect();
    fs::write(&two, named(&table(0.05), &stored(f[3]), &stored(f[4]))).unwrap();
    assert!(rest.trim_end().ends_with("\tnone"), "{rest}");
    let (code, _, err) = cohort("decide", &reordered, &["--token", &token]);
    assert_eq!(code, 1, "{err}");
    assert!(err.contains("another somalier sites file"), "{err}");
    // The refusal names the rows whose first input to give again.
    assert!(
        err.contains(
            "give the first inputs of sample 'B' and sample 'A' again on their rows so they are sketched with this one"
        ),
        "{err}"
    );
    // A table made anyway on P' does not change that.
    let (code, _, err) = cohort(
        "decide",
        &reordered,
        &["--token", &token, "--pairs", &two_arg, "--joint", &two_arg],
    );
    assert_eq!(code, 1, "{err}");
    // The token of one panel does not pass for the other.
    let (code, out, _) = cohort("plan", &sites, &[]);
    assert_eq!(code, 0);
    let (rest, same_token) = token_of(&out);
    assert_ne!(same_token, token);
    let (code, _, err) = cohort(
        "decide",
        &sites,
        &["--token", &token, "--pairs", &two_arg, "--joint", &two_arg],
    );
    assert_eq!(code, 1, "{err}");
    assert!(err.contains("changed while"), "{err}");
    // The same panel: related, two people.
    assert!(rest.trim_end().ends_with("\tplain"), "{rest}");
    let (code, _, err) = cohort(
        "decide",
        &sites,
        &["--token", &same_token, "--pairs", &two_arg],
    );
    assert_eq!(code, 0, "{err}");
    assert!(err.contains("the genotypes show two people"), "{err}");
    let _ = fs::remove_dir_all(&g);
}
