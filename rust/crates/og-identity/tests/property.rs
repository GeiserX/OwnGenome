//! Generated worlds over the three inputs every identity rule reads, each
//! checked against one independent rule written out here.
//!
//! - Labels ([`every_path_reads_the_same_labels`]): each world binds a few
//!   samples through the real plan and bind, then asks every path that
//!   reads labels the same questions: bind's plan (the holders it pairs a
//!   new input with, and the roster check), the cohort plan, and the output
//!   check in each form. The rule: a sample holds its declared name and the
//!   labels of the inputs its latest attempt staged; a file in CPSR's form
//!   may also carry CPSR's id of each. An output also needs its producer's
//!   record when another sample ever held the label it names.
//! - The declared role ([`a_file_is_read_as_its_bytes_whatever_role_it_is_given`]):
//!   every format of bytes, given as every role, with and without a CRAM
//!   header sidecar. A file is planned only as the format its bytes are,
//!   and a header given beside a CRAM is a claim checked against its own.
//! - The evidence fingerprint ([`the_fingerprint_follows_every_file_extraction_opens`]):
//!   each world lays out index files at the names htslib tries, the
//!   reference with its `.fai` and `.gzi`, and the sites copy with `chr`
//!   contig names or without, then changes them one at a time. Through
//!   plan, two states get the same fingerprint exactly when the rule says
//!   extraction reads the same files and queries the same contig names.
//! - The settlement key ([`a_saved_decision_stands_only_on_its_key`]):
//!   two samples that share a kit label are bound over several runs, each
//!   with a drawn panel (or none), override, evidence change, and whether
//!   each anchor file is staged (an anchor left out keeps its old sketch,
//!   or none). Whether a saved decision is reused, whether the bind is
//!   refused, the saved verdict word and the status follow the rule; no
//!   pairing passes without a comparison, and a run with no sites file
//!   never shows a sample as checked.
//! - A last part enumerates panel changes for anchor and non-anchor inputs.
//!
//! The expected answers never come from og-identity: the rule is written
//! out here, CPSR's id among it. Five controls break one part on purpose,
//! each for a gap a review found, and each must make its part report a
//! miss ([`Control`]).
//!
//! Deterministic: fixed seeds and a fixed number of worlds. A failure
//! names the path, the world and the case.

use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::path::{Path, PathBuf};

use og_identity::IdentityError;
use og_identity::bind::{self, Evidence, Policy, Request};
use og_identity::cohort;
use og_identity::header::Format;
use og_identity::label::{Role, Verdict};
use og_identity::output::{self, Form};
use og_identity::record::{self, Binding};

/// The seed and the number of worlds of each part. Change none without
/// saying so in the design note: the reproductions it finds are reported
/// against them.
const SEED: u64 = 0x5EED_0B5E;
const WORLDS: usize = 300;
const FINGERPRINT_WORLDS: usize = 400;
const KEY_WORLDS: usize = 150;
/// The worlds of the labels part each control runs.
const CONTROL_WORLDS: usize = 20;

/// A 64-bit linear congruential generator (Knuth's MMIX constants).
struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        self.0 >> 33
    }

    fn below(&mut self, n: usize) -> usize {
        (self.next() % n as u64) as usize
    }

    fn coin(&mut self) -> bool {
        self.below(2) == 0
    }
}

/// The names a world draws from: plain names, the literal `sample` (a
/// roster header in other files), a name and its CPSR id (`S1` and
/// `S1_cpsr`), two names over 40 characters that CPSR cuts to one id, and
/// a vendor kit name.
fn pool() -> Vec<String> {
    vec![
        "A".into(),
        "sample".into(),
        "S1".into(),
        "S1_cpsr".into(),
        format!("{}one", "x".repeat(40)),
        format!("{}two", "x".repeat(40)),
        "KIT".into(),
    ]
}

struct Dir(PathBuf);

impl Dir {
    fn new(tag: &str) -> Dir {
        let d = std::env::temp_dir().join(format!("og-identity-prop-{tag}-{}", std::process::id()));
        let _ = fs::remove_dir_all(&d);
        fs::create_dir_all(&d).unwrap();
        Dir(d)
    }
}

impl Drop for Dir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn vcf_header(sample: &str) -> String {
    format!(
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}\n"
    )
}

fn bam_header(sm: Option<&str>) -> String {
    let mut h = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:248956422\n".to_string();
    match sm {
        Some(sm) => h.push_str(&format!("@RG\tID:rg0\tSM:{sm}\n")),
        None => h.push_str("@RG\tID:rg0\tPL:ILLUMINA\n"),
    }
    h
}

/// A BAM's bytes: BGZF-like gzip over the magic, the SAM text and `tail`.
fn bam_bytes(sam: &str, tail: &[u8]) -> Vec<u8> {
    let mut raw = b"BAM\x01".to_vec();
    raw.extend_from_slice(&(sam.len() as u32).to_le_bytes());
    raw.extend_from_slice(sam.as_bytes());
    raw.extend_from_slice(tail);
    let mut gz = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
    std::io::Write::write_all(&mut gz, &raw).unwrap();
    gz.finish().unwrap()
}

/// A CRAM 3.0 file definition and a header container whose one block holds
/// `sam` raw, as og reads a CRAM's header (the CRCs are not read).
fn cram_bytes(sam: &str) -> Vec<u8> {
    let mut block = (sam.len() as u32).to_le_bytes().to_vec();
    block.extend_from_slice(sam.as_bytes());
    let itf8 = |n: usize| -> Vec<u8> {
        assert!(n < 0x4000);
        if n < 0x80 {
            vec![n as u8]
        } else {
            vec![0x80 | (n >> 8) as u8, n as u8]
        }
    };
    let mut b = b"CRAM\x03\x00".to_vec();
    b.extend_from_slice(&[0u8; 20]);
    b.extend_from_slice(&0u32.to_le_bytes());
    b.extend_from_slice(&[0, 0, 0, 0, 0, 0, 1, 1, 0]);
    b.extend_from_slice(&[0u8; 4]);
    b.extend_from_slice(&[0, 0, 0]);
    b.extend(itf8(block.len()));
    b.extend(itf8(block.len()));
    b.extend_from_slice(&block);
    b.extend_from_slice(&[0u8; 4]);
    b
}

/// A gVCF reference block, as a gVCF opens with.
const BLOCK: &str = "chr1\t1\t.\tN\t<*>\t.\t.\tEND=100\tGT\t0/0\n";

/// The bytes of a file in `format` that holds `header`, then `tail` so
/// files stay distinct: og reads every fact from the bytes.
fn bytes_of(format: Format, header: &str, tail: &str) -> Vec<u8> {
    match format {
        Format::Bam => bam_bytes(header, tail.as_bytes()),
        Format::Cram => [cram_bytes(header), tail.as_bytes().to_vec()].concat(),
        Format::Vcf => format!("{header}{tail}").into_bytes(),
        Format::Gvcf => format!("{header}{BLOCK}{tail}").into_bytes(),
    }
}

/// Writes `path` as a file of the format `role` claims.
fn write_as(role: Role, path: &Path, header: &str, tail: &str) {
    fs::write(path, bytes_of(Format::of_role(role), header, tail)).unwrap();
}

/// A request in a run with `panel` as its sites panel. A CRAM's header is
/// also given beside it, as the pipeline gives `samtools view -H`.
#[allow(clippy::too_many_arguments)]
fn req<'a>(
    g: &'a Path,
    sample: &'a str,
    role: Role,
    input: &'a Path,
    header: &'a str,
    roster: Option<&'a str>,
    attempt: Option<&'a str>,
    panel: Option<&str>,
) -> Request<'a> {
    Request {
        genome_dir: g,
        sample,
        role,
        input,
        cram_header: (role == Role::Cram).then_some(header),
        roster,
        column: None,
        run: "run1",
        reference: None,
        sites: None,
        attempt,
        policy: Policy {
            panel: panel.map(str::to_owned),
            allow_unverified: false,
        },
    }
}

/// `r` in a run whose sites file is panel `n` of `ps` (`None`: no sites
/// file); the panel is that file's digest, as the pipeline passes it.
fn on<'a>(mut r: Request<'a>, ps: &'a Panels, n: Option<usize>) -> Request<'a> {
    r.sites = n.map(|p| ps.files[p][0].as_path());
    r.policy.panel = n.map(|p| ps.digest[p].clone());
    r
}

/// The pairs [`cohort::plan`] finds that share a label.
fn shared_pairs(g: &Path, roster: &[String]) -> BTreeSet<(String, String)> {
    cohort::plan(g, roster, None)
        .unwrap()
        .into_iter()
        .filter(|p| p.label.is_some())
        .map(|p| (p.a, p.b))
        .collect()
}

// --- the rule, written out -------------------------------------------------

/// What the world knows of one sample: its name, the labels of every input
/// it bound, and those of its latest attempt.
#[derive(Debug, Clone)]
struct Spec {
    name: String,
    every: BTreeSet<String>,
    latest: BTreeSet<String>,
}

/// How a query names its attempt.
#[derive(Debug, Clone, Copy)]
enum Try {
    /// No attempt (the step scripts): every input is current.
    None,
    /// The sample's latest attempt, continued.
    Latest,
    /// A new attempt that has staged nothing yet.
    Fresh,
}

fn spec_labels(s: &Spec, t: Try) -> BTreeSet<String> {
    let mut out = match t {
        Try::None => s.every.clone(),
        Try::Latest => s.latest.clone(),
        Try::Fresh => BTreeSet::new(),
    };
    out.insert(s.name.clone());
    out
}

/// A part broken on purpose, to show the test can fail; `None` is the real
/// run. Each control is one gap a review found in an earlier version of
/// this test, and its own test below must see the part report a miss.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Control {
    None,
    /// (a) The rule without CPSR's 40-character cut.
    NoCut,
    /// (b) The roster check given an unrelated error in place of an
    /// accepted plan.
    RosterError,
    /// (c) The secondary input given the anchor's role, so it replaces the
    /// anchor and is not a non-anchor input at all.
    SecondIsAnchor,
    /// (d) The rule trusts the declared role: a file is read as the format
    /// its role claims, and a CRAM role's sidecar stands for its header.
    RoleTrusted,
    /// (e) The rule takes the sites file's layout for what extraction
    /// queries, so a copy without `chr` reads the same records.
    QueryIsLayout,
}

/// CPSR's id for `label`, from PCGR 2.3.2's limits of 3 to 40 characters:
/// a shorter name gets `_cpsr` added, a longer one keeps its first 40
/// characters.
fn rule_cpsr_id(label: &str, control: Control) -> String {
    let n = label.chars().count();
    if n < 3 {
        format!("{label}_cpsr")
    } else if n > 40 && control != Control::NoCut {
        label.chars().take(40).collect()
    } else {
        label.to_owned()
    }
}

fn spec_forms(labels: &BTreeSet<String>, form: Form, control: Control) -> BTreeSet<String> {
    labels
        .iter()
        .flat_map(|l| match form {
            Form::Plain => vec![l.clone()],
            Form::Cpsr => vec![l.clone(), rule_cpsr_id(l, control)],
        })
        .collect()
}

/// The names the output check is asked about: the pool, and CPSR ids
/// written out by hand (`A_cpsr`, and the 40 characters both long names
/// share).
fn output_queries() -> Vec<String> {
    let mut q = pool();
    q.push("A_cpsr".into());
    q.push("x".repeat(40));
    q
}

// --- the worlds --------------------------------------------------------------

/// A mismatch between a path and the rule.
#[derive(Default)]
struct Report {
    cases: usize,
    misses: BTreeMap<&'static str, (usize, String)>,
    /// The review reproductions the misses match.
    caught: BTreeSet<&'static str>,
}

impl Report {
    fn check(&mut self, path: &'static str, ok: bool, what: impl FnOnce() -> String) {
        self.cases += 1;
        if !ok {
            let e = self.misses.entry(path).or_insert_with(|| (0, what()));
            e.0 += 1;
        }
    }

    /// Notes that a miss matches the reproduction `name`.
    fn caught(&mut self, hit: bool, name: &'static str) {
        if hit {
            self.caught.insert(name);
        }
    }

    /// Prints the misses and fails on any.
    fn assert_clean(&self, part: &str) {
        for (path, (n, first)) in &self.misses {
            eprintln!("MISS {path}: {n} cases; first: {first}");
        }
        for c in &self.caught {
            eprintln!("CAUGHT {c}");
        }
        assert!(
            self.misses.is_empty(),
            "{part}: {} paths disagree with the rule",
            self.misses.len()
        );
    }
}

/// Binds one input under no sites panel, as a run without the sites file
/// does: the label rules decide, nothing is compared.
fn bind_one(r: &Request) {
    let p = bind::plan(r).unwrap_or_else(|e| panic!("plan {}: {e}", r.sample));
    let e = Evidence {
        token: p.token.clone(),
        ..Evidence::default()
    };
    bind::bind(r, &e).unwrap_or_else(|e| panic!("bind {}: {e}", r.sample));
}

/// Builds a world of three samples and returns what it knows of each.
fn world(rng: &mut Rng, g: &Path, w: usize) -> Vec<Spec> {
    let pool = pool();
    let mut names: Vec<String> = Vec::new();
    while names.len() < 3 {
        let n = pool[rng.below(pool.len())].clone();
        if !names.contains(&n) {
            names.push(n);
        }
    }
    let mut specs = Vec::new();
    for (k, name) in names.iter().enumerate() {
        let pick = |rng: &mut Rng| pool[rng.below(pool.len())].clone();
        let anchor_label = rng.coin().then(|| pick(rng));
        let vcf_label = pick(rng);
        let bh = bam_header(anchor_label.as_deref());
        let vh = vcf_header(&vcf_label);
        let fb = g.join(format!("in/{w}-{k}.bam"));
        let fv = g.join(format!("in/{w}-{k}.vcf"));
        fs::create_dir_all(fb.parent().unwrap()).unwrap();
        write_as(Role::Bam, &fb, &bh, &format!("{w} {k} anchor"));
        write_as(Role::Vcf, &fv, &vh, &format!("{w} {k} vcf"));
        let a1 = format!("a1-{w}");
        bind_one(&req(g, name, Role::Bam, &fb, &bh, None, Some(&a1), None));
        bind_one(&req(g, name, Role::Vcf, &fv, &vh, None, Some(&a1), None));
        let mut every: BTreeSet<String> = anchor_label.iter().cloned().collect();
        every.insert(vcf_label.clone());
        let mut latest = every.clone();
        if rng.coin() {
            // A retry: it stages some of the first try's inputs, and maybe
            // a new one.
            let a2 = format!("a2-{w}");
            latest.clear();
            if rng.coin() {
                bind_one(&req(g, name, Role::Bam, &fb, &bh, None, Some(&a2), None));
                latest.extend(anchor_label.clone());
            }
            if rng.coin() {
                bind_one(&req(g, name, Role::Vcf, &fv, &vh, None, Some(&a2), None));
                latest.insert(vcf_label.clone());
            }
            if rng.coin() {
                let l = pick(rng);
                let h = vcf_header(&l);
                let f = g.join(format!("in/{w}-{k}.g.vcf"));
                write_as(Role::Gvcf, &f, &h, &format!("{w} {k} gvcf"));
                bind_one(&req(g, name, Role::Gvcf, &f, &h, None, Some(&a2), None));
                every.insert(l.clone());
                latest.insert(l);
            }
            // A retry that bound nothing leaves the first try's record
            // current: no attempt was saved under a2.
            let saved = Binding::load(g, name).unwrap();
            if saved.attempt.as_ref().is_none_or(|a| a.id != a2) {
                latest = every.clone();
                latest.retain(|l| Some(l) == anchor_label.as_ref() || *l == vcf_label);
            }
        }
        specs.push(Spec {
            name: name.clone(),
            every,
            latest,
        });
    }
    specs
}

#[test]
fn every_path_reads_the_same_labels() {
    let report = labels_property(WORLDS, Control::None);
    eprintln!(
        "labels property: seed {SEED:#x}, {WORLDS} worlds, {} cases",
        report.cases
    );
    report.assert_clean("labels property");
}

#[test]
fn control_a_without_the_40_character_cut_the_labels_part_fails() {
    let report = labels_property(CONTROL_WORLDS, Control::NoCut);
    assert!(
        report.misses.contains_key("output check: cpsr"),
        "the labels part did not see the rule lose CPSR's cut: {:?}",
        report.misses.keys()
    );
}

#[test]
fn control_b_an_unrelated_error_fails_the_roster_check() {
    let report = labels_property(CONTROL_WORLDS, Control::RosterError);
    assert!(
        report.misses.contains_key("plan: roster"),
        "the roster check took an unrelated error for success: {:?}",
        report.misses.keys()
    );
}

/// The labels part over `worlds` worlds, with `control` broken.
fn labels_property(worlds: usize, control: Control) -> Report {
    let mut rng = Rng(SEED);
    let mut report = Report::default();
    let pool = pool();
    let root = Dir::new(&format!("worlds-{control:?}"));
    for w in 0..worlds {
        let g = root.0.join(format!("w{w}"));
        fs::create_dir_all(&g).unwrap();
        let specs = world(&mut rng, &g, w);
        let names: Vec<String> = specs.iter().map(|s| s.name.clone()).collect();
        let roster_text = names.join("\n") + "\n";
        let others_of = |q: String| specs.iter().filter(move |s| s.name != q);

        // bind's plan: a new VCF for one sample, under each attempt form.
        let q = &specs[rng.below(3)];
        let mut queries: Vec<String> = pool.clone();
        queries.push(String::new());
        for x in &queries {
            for t in [Try::None, Try::Latest, Try::Fresh] {
                let h = vcf_header(x);
                let f = g.join(format!("in/q-{w}.vcf"));
                fs::write(&f, format!("{h}query")).unwrap();
                let saved = Binding::load(&g, &q.name).unwrap();
                let latest_id = saved.attempt.as_ref().map(|a| a.id.clone());
                let attempt = match t {
                    Try::None => None,
                    Try::Latest => latest_id.clone(),
                    Try::Fresh => Some(format!("fresh-{w}")),
                };
                // A record with no saved attempt has every input current.
                let t = if matches!(t, Try::Latest) && latest_id.is_none() {
                    Try::None
                } else {
                    t
                };
                let held = spec_labels(q, t);
                let mut with_x = held.clone();
                with_x.insert(x.clone());
                let holders: Vec<String> = others_of(q.name.clone())
                    .filter(|o| !spec_labels(o, Try::Latest).is_disjoint(&with_x))
                    .map(|o| o.name.clone())
                    .collect();
                let base = if *x == q.name {
                    Verdict::Declared
                } else if held.contains(x) {
                    Verdict::KnownAlias
                } else {
                    Verdict::NewAlias
                };
                let want = if holders.is_empty() {
                    base
                } else {
                    let mut h = holders.clone();
                    h.sort();
                    Verdict::Shared(h)
                };
                // Without the roster: the holders rule.
                let r = req(
                    &g,
                    &q.name,
                    Role::Vcf,
                    &f,
                    &h,
                    None,
                    attempt.as_deref(),
                    None,
                );
                let got = bind::plan(&r);
                if x.is_empty() {
                    let ok = matches!(got, Err(IdentityError::EmptyLabel { .. }));
                    report.check("plan: an empty sample column", ok, || {
                        format!("world {w}: sample {} got {got:?}", q.name)
                    });
                    report.caught(!ok, "rvg76 E1e: an empty sample column");
                    continue;
                }
                let got = got.map(|p| p.verdict);
                let ok = got.as_ref().ok() == Some(&want);
                report.caught(
                    !ok && !matches!(t, Try::None)
                        && spec_labels(q, Try::None) != spec_labels(q, t),
                    "rv41: a retry reads labels of inputs it did not stage (plan)",
                );
                report.caught(
                    !ok && others_of(q.name.clone()).any(|o| with_x.contains(&o.name)),
                    "rvg76 E4b: a label that is another row's declared name (plan)",
                );
                report.check("plan: holders", ok, || {
                    format!("world {w} {t:?}: sample {} label {x}: want {want:?}, got {got:?}; specs {specs:?}", q.name)
                });
                // With the roster: another row's declared name is refused.
                let r = req(
                    &g,
                    &q.name,
                    Role::Vcf,
                    &f,
                    &h,
                    Some(&roster_text),
                    attempt.as_deref(),
                    None,
                );
                let transposed = *x != q.name && names.contains(x);
                let got = if control == Control::RosterError && !transposed {
                    Err(IdentityError::Failed(og_identity::Refusal::new(
                        "control: an unrelated error",
                    )))
                } else {
                    bind::plan(&r)
                };
                // Refused as transposed exactly when the label is another
                // row's name; every other label is planned.
                let ok = if transposed {
                    matches!(got, Err(IdentityError::Transposed { .. }))
                } else {
                    got.is_ok()
                };
                report.caught(!ok && x == "sample", "rvg76 E2b: a roster row named sample");
                report.check("plan: roster", ok, || {
                    format!(
                        "world {w}: sample {} label {x} roster {names:?}: got {got:?}",
                        q.name
                    )
                });
            }
        }

        // The cohort: rows that share a label.
        let want: BTreeSet<(String, String)> = specs
            .iter()
            .enumerate()
            .flat_map(|(i, a)| {
                specs[i + 1..]
                    .iter()
                    .filter(move |b| {
                        !spec_labels(a, Try::Latest).is_disjoint(&spec_labels(b, Try::Latest))
                    })
                    .map(move |b| (a.name.clone(), b.name.clone()))
            })
            .collect();
        let got = shared_pairs(&g, &names);
        let spec = |n: &str| specs.iter().find(|s| s.name == n).unwrap();
        for (a, b) in want.difference(&got) {
            let (a, b) = (spec(a), spec(b));
            let (la, lb) = (spec_labels(a, Try::Latest), spec_labels(b, Try::Latest));
            let shared: BTreeSet<_> = la.intersection(&lb).collect();
            report.caught(
                shared.contains(&a.name) || shared.contains(&b.name),
                "rvg76 E4b: rows that share a declared name (cohort)",
            );
        }
        for (a, b) in got.difference(&want) {
            let (a, b) = (spec(a), spec(b));
            report.caught(
                !a.every.is_disjoint(&b.every),
                "rv41: the cohort pairs on inputs a retry did not stage",
            );
        }
        report.check("cohort plan", got == want, || {
            format!("world {w}: want {want:?}, got {got:?}; specs {specs:?}")
        });

        // The output check, in each form, for every name.
        for s in &specs {
            let b = Binding::load(&g, &s.name).unwrap();
            let file = record::dir(&g, &s.name).join("out.txt");
            fs::write(&file, "x").unwrap();
            for form in [Form::Plain, Form::Cpsr] {
                let mine = spec_forms(&spec_labels(s, Try::Latest), form, control);
                for y in &output_queries() {
                    let shared = others_of(s.name.clone()).any(|o| {
                        // Every label the other sample ever held: its old
                        // output still names one it has since retired.
                        spec_forms(&spec_labels(o, Try::None), form, control).contains(y)
                    });
                    let got =
                        output::check_label(&g, &og_identity::At::default(), &b, &file, y, form);
                    let ok = match &got {
                        Err(IdentityError::ForeignOutput { .. }) => !mine.contains(y),
                        Err(IdentityError::Unprovenanced { .. }) => mine.contains(y) && shared,
                        Ok(()) => mine.contains(y) && !shared,
                        Err(_) => false,
                    };
                    let stem = "x".repeat(40);
                    report.caught(
                        !ok && matches!(form, Form::Cpsr) && y == "S1_cpsr",
                        "rvg76 E11c: S1's CPSR id is the name S1_cpsr",
                    );
                    report.caught(
                        !ok && matches!(form, Form::Cpsr) && *y == stem,
                        "rv41: two long names cut to one CPSR id",
                    );
                    report.caught(
                        !ok && s.every.contains(y) && !s.latest.contains(y),
                        "rv41: the output check allows a label of an input the retry did not stage",
                    );
                    report.check(
                        match form {
                            Form::Plain => "output check: plain",
                            Form::Cpsr => "output check: cpsr",
                        },
                        ok,
                        || {
                            format!(
                                "world {w}: sample {} names {y}: got {got:?}; specs {specs:?}",
                                s.name
                            )
                        },
                    );
                }
            }
        }
        let _ = fs::remove_dir_all(&g);
    }
    report
}

// --- panel changes, enumerated ------------------------------------------------

/// A sketch in somalier 0.3.7's layout, storing `name`.
fn sketch_bytes(name: &str) -> Vec<u8> {
    let mut b = vec![2u8, name.len() as u8];
    b.extend_from_slice(name.as_bytes());
    b.extend_from_slice(b"counts");
    b
}

/// Binds `r` under `panel` with a sketch, and with the pairs table `same`
/// for each anchor the plan compares with, all made under the plan.
fn bind_sketched(r: &Request, g: &Path, tag: &str) {
    let p = bind::plan(r).unwrap();
    let sketch = g.join(format!("work/{tag}.somalier"));
    fs::create_dir_all(sketch.parent().unwrap()).unwrap();
    // A VCF without reference blocks: the name `og identity exact-sketch`
    // gives its sketch.
    let head = if matches!(
        p.kind,
        og_identity::genotype::Kind::Vcf | og_identity::genotype::Kind::Chip
    ) {
        p.exact_prefix()
    } else {
        p.sketch_prefix()
    };
    let id = format!("{head}input");
    fs::write(&sketch, sketch_bytes(&id)).unwrap();
    let mut tables = BTreeMap::new();
    for c in &p.compare {
        let anchor = record::sketch_id(c.sketch.as_ref().unwrap()).unwrap();
        let text = fs::read_to_string(
            Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/same.pairs.tsv"),
        )
        .unwrap();
        let mut lines: Vec<String> = text.lines().map(str::to_owned).collect();
        let row = lines.iter().position(|l| !l.starts_with('#')).unwrap();
        let rest: Vec<&str> = lines[row].split('\t').skip(2).collect();
        lines[row] = format!("{id}\t{anchor}\t{}", rest.join("\t"));
        tables.insert(c.with.clone(), lines.join("\n") + "\n");
    }
    let e = Evidence {
        token: p.token.clone(),
        sketch: Some(sketch),
        pairs: tables,
    };
    bind::bind(r, &e).unwrap_or_else(|e| panic!("{tag}: {e}"));
}

#[test]
fn a_saved_verdict_stands_only_on_the_panel_it_was_decided_on() {
    let (cases, misses) = panel_property(Control::None);
    eprintln!("panel property: {cases} cases (full enumeration)");
    assert!(misses.is_empty(), "{misses:#?}");
}

#[test]
fn control_c_a_secondary_input_that_becomes_the_anchor_fails_the_panel_part() {
    let (_, misses) = panel_property(Control::SecondIsAnchor);
    assert!(
        misses.iter().any(|m| m.contains("is the anchor")),
        "the panel part tested an anchor as a non-anchor input: {misses:#?}"
    );
}

/// The panel part, every case, with `control` broken.
fn panel_property(control: Control) -> (usize, Vec<String>) {
    let mut misses = Vec::new();
    let mut cases = 0;
    for anchor_role in [Role::Bam, Role::Vcf] {
        // The secondary input has another role than the anchor, so it is
        // compared with the anchor and never replaces it.
        let second_role = match (control, anchor_role) {
            (Control::SecondIsAnchor, r) => r,
            (_, Role::Bam) => Role::Vcf,
            _ => Role::Gvcf,
        };
        for non_anchor in [false, true] {
            for run in [Some(0), Some(1), None] {
                cases += 1;
                let d = Dir::new(&format!("panels-{control:?}"));
                let g = &d.0;
                let ps = panels(g);
                let ah = match anchor_role {
                    Role::Bam => bam_header(Some("S")),
                    _ => vcf_header("S"),
                };
                let fa = g.join("in/anchor");
                fs::create_dir_all(fa.parent().unwrap()).unwrap();
                write_as(anchor_role, &fa, &ah, "anchor");
                let ra = on(
                    req(g, "S", anchor_role, &fa, &ah, None, None, None),
                    &ps,
                    Some(0),
                );
                bind_sketched(&ra, g, "anchor");
                let vh = match second_role {
                    Role::Bam => bam_header(Some("S")),
                    _ => vcf_header("S"),
                };
                let fv = g.join("in/second");
                write_as(second_role, &fv, &vh, "second");
                let rv = on(
                    req(g, "S", second_role, &fv, &vh, None, None, None),
                    &ps,
                    Some(0),
                );
                if non_anchor {
                    bind_sketched(&rv, g, "second");
                    let b = Binding::load(g, "S").unwrap();
                    let anchor = b.anchor_input().unwrap();
                    if anchor.path == fv.display().to_string() {
                        misses.push(format!(
                            "anchor {anchor_role:?}, second {second_role:?}: the secondary input is the anchor"
                        ));
                    }
                }
                let (f, h, role) = if non_anchor {
                    (&fv, &vh, second_role)
                } else {
                    (&fa, &ah, anchor_role)
                };
                let p =
                    bind::plan(&on(req(g, "S", role, f, h, None, None, None), &ps, run)).unwrap();
                let want = run == Some(0);
                if p.already != want {
                    eprintln!(
                        "CAUGHT {}",
                        match (non_anchor, run) {
                            (true, Some(_)) =>
                                "rvg76 E8a: a non-anchor verdict reused on another panel",
                            (false, Some(_)) => "an anchor reused on another panel",
                            (_, None) => "rv41: a run with no sites reuses a saved comparison",
                        }
                    );
                    misses.push(format!(
                        "anchor {anchor_role:?}, second {second_role:?}, {} input, run panel {run:?}: already {}",
                        if non_anchor { "non-anchor" } else { "anchor" },
                        p.already
                    ));
                }
            }
        }
    }
    (cases, misses)
}

// --- the declared role against the bytes ----------------------------------------

const FORMATS: [Format; 4] = [Format::Bam, Format::Cram, Format::Vcf, Format::Gvcf];
const ROLES: [Role; 4] = [Role::Bam, Role::Cram, Role::Vcf, Role::Gvcf];

/// A header given beside the file (`samtools view -H`): none, one that
/// names the sample the bytes' own header names (`A`), or a stale one that
/// names `B`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Sidecar {
    None,
    Same,
    Stale,
}

/// What the rule does with a file whose bytes are `format`, given as
/// `role`, with `sidecar`; the bytes' own header names `A`, the sample.
/// `Ok(label)`: planned, with that label. `Err(why)`: refused.
fn role_rule(
    format: Format,
    role: Role,
    sidecar: Sidecar,
    control: Control,
) -> Result<&'static str, &'static str> {
    if control == Control::RoleTrusted {
        // The control reads the file as its role claims, with the sidecar
        // as a CRAM role's header: the stale sidecar of rv50's case B.
        return match (Format::of_role(role), sidecar) {
            (Format::Cram, Sidecar::None) => Err("no CRAM header"),
            (Format::Cram, Sidecar::Stale) => Ok("B"),
            (Format::Cram, Sidecar::Same) => Ok("A"),
            (_, Sidecar::None) => Ok("A"),
            (_, _) => Err("a sidecar on a file og reads itself"),
        };
    }
    if Format::of_role(role) != format {
        return Err("wrong format");
    }
    match (format, sidecar) {
        (_, Sidecar::None) | (Format::Cram, Sidecar::Same) => Ok("A"),
        (Format::Cram, Sidecar::Stale) => Err("a stale sidecar"),
        (_, _) => Err("a sidecar on a file og reads itself"),
    }
}

#[test]
fn a_file_is_read_as_its_bytes_whatever_role_it_is_given() {
    let report = role_property(Control::None);
    eprintln!("role property: {} cases (full enumeration)", report.cases);
    report.assert_clean("role property");
}

#[test]
fn control_d_a_trusted_role_fails_the_role_part() {
    let report = role_property(Control::RoleTrusted);
    assert!(
        report.misses.contains_key("role: plan"),
        "the role part did not see a file read as its declared role: {:?}",
        report.misses.keys()
    );
}

/// Every format, given as every role, with each kind of sidecar, through
/// plan and bind: planned exactly when the rule plans it, with the label it
/// names, and never bound when refused.
fn role_property(control: Control) -> Report {
    let mut report = Report::default();
    let root = Dir::new(&format!("roles-{control:?}"));
    for (i, format) in FORMATS.into_iter().enumerate() {
        for role in ROLES {
            for sidecar in [Sidecar::None, Sidecar::Same, Sidecar::Stale] {
                let g = root.0.join(format!("{i}-{}-{sidecar:?}", role.as_str()));
                let input = g.join("in/x");
                fs::create_dir_all(input.parent().unwrap()).unwrap();
                let header = if format.is_alignment() {
                    bam_header(Some("A"))
                } else {
                    vcf_header("A")
                };
                fs::write(&input, bytes_of(format, &header, "content\n")).unwrap();
                let stale = bam_header(Some("B"));
                let same = format!("{}@PG\tID:samtools\n", bam_header(Some("A")));
                let r = Request {
                    cram_header: match sidecar {
                        Sidecar::None => None,
                        Sidecar::Same => Some(same.as_str()),
                        Sidecar::Stale => Some(stale.as_str()),
                    },
                    ..req(&g, "A", role, &input, &header, None, None, None)
                };
                let want = role_rule(format, role, sidecar, control);
                let got = bind::plan(&r);
                let ok = match (&want, &got) {
                    (Ok(l), Ok(p)) => p.label.as_deref() == Some(*l),
                    (Err("wrong format"), Err(IdentityError::WrongFormat { given, found, .. })) => {
                        *given == Format::of_role(role).as_str() && *found == format.as_str()
                    }
                    (Err(w), Err(e)) => {
                        *w != "wrong format" && !matches!(e, IdentityError::WrongFormat { .. })
                    }
                    _ => false,
                };
                report.caught(
                    !ok && format == Format::Bam && role == Role::Cram && sidecar == Sidecar::Stale,
                    "rv50 B: a BAM given as a CRAM is bound under a stale sidecar",
                );
                let case = || {
                    format!(
                        "{} bytes given as {}, sidecar {sidecar:?}: want {want:?}, got {:?}",
                        format.as_str(),
                        role.as_str(),
                        got.as_ref().map(|p| p.label.clone())
                    )
                };
                report.check("role: plan", ok, case);
                // Bind refuses what plan refuses, and writes nothing.
                if want.is_err() {
                    let e = Evidence::default();
                    let bound = bind::bind(&r, &e);
                    let none = Binding::load(&g, "A")
                        .map(|b| b.inputs.is_empty())
                        .unwrap_or(true);
                    report.check("role: bind", bound.is_err() && none, || {
                        format!(
                            "{} bytes given as {}: bound {bound:?}",
                            format.as_str(),
                            role.as_str()
                        )
                    });
                }
            }
        }
    }
    report
}

// --- the evidence fingerprint ---------------------------------------------------

/// An input a fingerprint world lays out: its role (its bytes are of the
/// format the role claims), its name, the names htslib tries for its index
/// in htslib's order (`tests/htslib_index.rs` holds this order to htslib's
/// and somalier's), and a name htslib never tries for it.
struct Layout {
    role: Role,
    name: &'static str,
    tries: [&'static str; 4],
    foreign: &'static str,
}

const LAYOUTS: [Layout; 6] = [
    Layout {
        role: Role::Vcf,
        name: "s.vcf.gz",
        tries: ["s.vcf.gz.csi", "s.vcf.csi", "s.vcf.gz.tbi", "s.vcf.tbi"],
        foreign: "s.vcf.gz.bai",
    },
    Layout {
        role: Role::Gvcf,
        name: "s.g.vcf.gz",
        tries: [
            "s.g.vcf.gz.csi",
            "s.g.vcf.csi",
            "s.g.vcf.gz.tbi",
            "s.g.vcf.tbi",
        ],
        foreign: "s.g.vcf.gz.crai",
    },
    Layout {
        role: Role::Bam,
        name: "s.bam",
        tries: ["s.bam.csi", "s.csi", "s.bam.bai", "s.bai"],
        foreign: "s.bam.tbi",
    },
    Layout {
        role: Role::Cram,
        name: "s.cram",
        tries: ["s.cram.csi", "s.csi", "s.cram.crai", "s.crai"],
        foreign: "s.cram.bai",
    },
    Layout {
        // A CRAM named as a BAM: its index follows the bytes, not the name.
        role: Role::Cram,
        name: "s.bam",
        tries: ["s.bam.csi", "s.csi", "s.bam.crai", "s.crai"],
        foreign: "s.bam.bai",
    },
    Layout {
        // No extension, in a folder with one.
        role: Role::Vcf,
        name: "d.v2/s",
        tries: ["d.v2/s.csi", "d.csi", "d.v2/s.tbi", "d.tbi"],
        foreign: "d.v2/s.bai",
    },
];

/// Two sites panels, each as the run's file (`chr` names), its copy without
/// `chr` (the same panel), and a copy with one site left out (another
/// panel), as `identity.sh` may find a stale copy.
struct Panels {
    files: [[PathBuf; 3]; 2],
    digest: [String; 2],
}

fn panels(d: &Path) -> Panels {
    let sites = [
        vec![
            ("1", "1000", "A", "G"),
            ("1", "2000", "C", "T"),
            ("2", "500", "G", "A"),
        ],
        vec![
            ("1", "1000", "A", "G"),
            ("3", "700", "T", "C"),
            ("4", "900", "A", "C"),
        ],
    ];
    let head = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
    let write = |name: String, rows: &[(&str, &str, &str, &str)], chr: &str| {
        let p = d.join(name);
        let body: String = rows
            .iter()
            .map(|(c, pos, r, a)| format!("{chr}{c}\t{pos}\t.\t{r}\t{a}\t.\t.\t.\n"))
            .collect();
        fs::write(&p, format!("{head}{body}")).unwrap();
        p
    };
    let files = [0, 1].map(|i| {
        [
            write(format!("sites-{i}.vcf"), &sites[i], "chr"),
            write(format!("sites-{i}-nochr.vcf"), &sites[i], ""),
            write(format!("sites-{i}-stale.vcf"), &sites[i][..2], ""),
        ]
    });
    let digest = [0, 1].map(|i| record::panel_digest(&files[i][0]).unwrap());
    Panels { files, digest }
}

/// What a fingerprint world holds: a version for each file (`None`: the
/// file is absent), whether the run gives the reference, and the run's
/// panel (`None`: no sites file).
#[derive(Debug, Clone, Default)]
struct Files {
    content: u32,
    index: [Option<u32>; 4],
    foreign: Option<u32>,
    reference: u32,
    given_reference: bool,
    fai: Option<u32>,
    gzi: Option<u32>,
    panel: Option<usize>,
    /// The sites file names its contigs `chr1` (else `1`).
    chr: bool,
}

/// The rule: what `somalier extract` reads for the input. With no sites
/// file nothing is extracted, so only the content counts. Otherwise the
/// first index htslib tries that exists, the reference with its `.fai` and
/// `.gzi` when the run gives one, and the sites it queries: the panel, by
/// the contig names its file gives (somalier asks htslib for `chr1:1000`
/// or `1:1000` as written, and a file answers only one of them).
fn extraction_reads(f: &Files, control: Control) -> String {
    match f.panel {
        None => format!("content {}", f.content),
        Some(p) => {
            let index = (0..4).find_map(|k| f.index[k].map(|v| (k, v)));
            let reference = f.given_reference.then_some((f.reference, f.fai, f.gzi));
            let chr = f.chr && control != Control::QueryIsLayout;
            format!(
                "content {} index {index:?} reference {reference:?} panel {p} chr {chr}",
                f.content
            )
        }
    }
}

/// `r` reading `reference` and the sites file `sites`.
fn with_files<'a>(
    r: Request<'a>,
    reference: Option<&'a Path>,
    sites: Option<&'a Path>,
) -> Request<'a> {
    Request {
        reference,
        sites,
        ..r
    }
}

#[test]
fn the_fingerprint_follows_every_file_extraction_opens() {
    let report = fingerprint_property(FINGERPRINT_WORLDS, Control::None);
    eprintln!(
        "fingerprint property: seed {:#x}, {FINGERPRINT_WORLDS} worlds, {} cases",
        SEED ^ 0xF1,
        report.cases
    );
    report.assert_clean("fingerprint property");
}

#[test]
fn control_e_a_query_taken_for_its_layout_fails_the_fingerprint_part() {
    let report = fingerprint_property(CONTROL_WORLDS * 4, Control::QueryIsLayout);
    assert!(
        report.misses.contains_key("fingerprint: one per state"),
        "the fingerprint part did not see a chr and a no-chr query read alike: {:?}",
        report.misses.keys()
    );
}

/// The fingerprint part over `worlds` worlds, with `control` broken.
fn fingerprint_property(worlds: usize, control: Control) -> Report {
    let mut rng = Rng(SEED ^ 0xF1);
    let mut report = Report::default();
    let root = Dir::new(&format!("fingerprint-{control:?}"));
    let ps = panels(&root.0);
    let version = std::cell::Cell::new(0u32);
    let fresh = || {
        version.set(version.get() + 1);
        version.get()
    };
    for w in 0..worlds {
        let lay = &LAYOUTS[rng.below(LAYOUTS.len())];
        let g = root.0.join(format!("w{w}"));
        let at = g.join("in");
        let input = at.join(lay.name);
        fs::create_dir_all(input.parent().unwrap()).unwrap();
        let header = if lay.role.is_alignment() {
            bam_header(Some("S"))
        } else {
            vcf_header("S")
        };
        let reference = at.join("ref.fa");
        let side = |ext: &str| at.join(format!("ref.fa.{ext}"));
        let mut f = Files::default();
        // Writes `path` with fresh bytes, or removes it.
        let put = |path: &Path, on: bool| -> Option<u32> {
            if on {
                let v = fresh();
                fs::write(path, format!("v{v}")).unwrap();
                Some(v)
            } else {
                let _ = fs::remove_file(path);
                None
            }
        };
        let write_input = |v: u32| {
            write_as(lay.role, &input, &header, &format!("content {v}\n"));
        };
        write_input(0);
        f.reference = put(&reference, true).unwrap();
        f.given_reference = rng.coin();
        f.fai = put(&side("fai"), rng.coin());
        f.gzi = put(&side("gzi"), rng.below(4) == 0);
        for k in 0..4 {
            f.index[k] = put(&at.join(lay.tries[k]), rng.below(3) == 0);
        }
        f.foreign = put(&at.join(lay.foreign), rng.coin());
        f.panel = [None, Some(0), Some(1)][rng.below(3)];
        f.chr = rng.coin();
        let mut seen_state: BTreeMap<String, String> = BTreeMap::new();
        let mut seen_print: BTreeMap<String, String> = BTreeMap::new();
        for step in 0..12 {
            let change = if step == 0 {
                "start"
            } else {
                match rng.below(12) {
                    0 => {
                        let k = rng.below(4);
                        f.index[k] = put(&at.join(lay.tries[k]), true);
                        if k % 2 == 1 {
                            "a bare-stem index"
                        } else {
                            "an index"
                        }
                    }
                    1 => {
                        let k = rng.below(4);
                        f.index[k] = put(&at.join(lay.tries[k]), false);
                        if k % 2 == 1 {
                            "a bare-stem index"
                        } else {
                            "an index"
                        }
                    }
                    2 => {
                        f.foreign = put(&at.join(lay.foreign), rng.coin());
                        "a foreign index"
                    }
                    3 | 4 => {
                        f.fai = put(&side("fai"), rng.below(3) != 0);
                        "the .fai"
                    }
                    5 => {
                        f.gzi = put(&side("gzi"), rng.coin());
                        "the .gzi"
                    }
                    6 => {
                        f.reference = put(&reference, true).unwrap();
                        "the reference"
                    }
                    7 => {
                        f.given_reference = !f.given_reference;
                        "the reference given"
                    }
                    8 | 9 => {
                        f.panel = [None, Some(0), Some(1)][rng.below(3)];
                        "the panel"
                    }
                    10 => {
                        f.chr = !f.chr;
                        "the query's contig names"
                    }
                    _ => {
                        f.content = fresh();
                        write_input(f.content);
                        "the content"
                    }
                }
            };
            let state = extraction_reads(&f, control);
            let given = f.given_reference.then_some(reference.as_path());
            let request = |sites| {
                with_files(
                    req(
                        &g,
                        "S",
                        lay.role,
                        &input,
                        &header,
                        None,
                        None,
                        f.panel.map(|p| ps.digest[p].as_str()),
                    ),
                    given,
                    sites,
                )
            };
            // The run's sites file or its copy without `chr`: the same
            // panel, queried by other contig names.
            let sites = f.panel.map(|p| ps.files[p][usize::from(!f.chr)].as_path());
            let print = match bind::plan(&request(sites)) {
                Ok(p) => p.evidence,
                Err(e) => {
                    report.check("fingerprint: plan", false, || {
                        format!("world {w} {}: {e}", lay.name)
                    });
                    continue;
                }
            };
            report.check("fingerprint: plan", true, String::new);
            let same_state = seen_state.get(&state).is_none_or(|p| *p == print);
            let same_print = seen_print.get(&print).is_none_or(|s| *s == state);
            let ok = same_state && same_print;
            report.caught(
                !ok && change == "a bare-stem index",
                "rv41: the bare-stem CSI is not evidence",
            );
            report.caught(
                !ok && change == "the .fai",
                "rv41: a changed .fai is not evidence",
            );
            report.caught(
                !ok && change == "the query's contig names",
                "rv50 A: a switch from chr1 to 1 is not evidence",
            );
            report.caught(
                !ok && change == "an index",
                "an index htslib opens is not evidence, or one it skips is",
            );
            report.check("fingerprint: one per state", ok, || {
                format!(
                    "world {w} {} after {change}: state {state}, print {print}; seen {:?} / {:?}",
                    lay.name,
                    seen_state.get(&state),
                    seen_print.get(&print)
                )
            });
            seen_state.insert(state.clone(), print.clone());
            seen_print.insert(print, state);
            // A sites copy left from another panel is refused.
            if let Some(p) = f.panel {
                let stale = bind::plan(&request(Some(&ps.files[p][2])));
                let ok = stale.is_err();
                report.caught(!ok, "a sites copy of another panel is used");
                report.check("fingerprint: a stale sites copy", ok, || {
                    format!("world {w} {}: {stale:?}", lay.name)
                });
            }
        }
        let _ = fs::remove_dir_all(&g);
    }
    report
}

// --- the settlement key ------------------------------------------------------------

/// One input as the rule saw it when it was bound.
#[derive(Debug, Clone, PartialEq)]
struct Rec {
    /// The file's content version (an anchor's never changes).
    content: u32,
    /// Its fingerprint, and the key its verdict rests on.
    print: String,
    key: String,
    /// The run's panel, and whether a sketch was kept (an anchor bound
    /// with the sites file).
    panel: Option<usize>,
    sketched: bool,
    word: &'static str,
}

/// The rule's view of one sample of a key world: an anchor (a BAM, CRAM
/// or gVCF named after the sample) and a second input, a VCF labelled with
/// the kit name both samples carry.
#[derive(Debug, Clone, Default)]
struct Held {
    anchor_index: u32,
    second_index: u32,
    second_content: u32,
    anchor: Option<Rec>,
    second: Option<Rec>,
    /// The key of each pairing settled with the other sample.
    settled: BTreeSet<String>,
}

/// What the rule does with one input.
#[derive(Debug, Clone, PartialEq)]
enum Want {
    Reuse,
    Refuse,
    /// Bound as this record, settling the pairing with the other sample
    /// under this key if it was compared.
    Bind(Rec, Option<String>),
}

/// The rule's fingerprint: with no sites file only the content.
fn print(file: &str, content: u32, index: u32, fai: u32, q: Option<usize>) -> String {
    match q {
        None => format!("{file} c{content}"),
        Some(p) => format!("{file} c{content} i{index} f{fai} p{p}"),
    }
}

/// What the rule does with sample `x`'s anchor (or its second input) in a
/// run with panel `q` (or no sites file) and the override `ov`. `few_hets`:
/// the second input's comparison with its own anchor cannot decide.
fn rule(
    h: &[Held; 2],
    x: usize,
    second: bool,
    q: Option<usize>,
    ov: bool,
    fai: u32,
    few_hets: bool,
) -> Want {
    let (me, them) = (&h[x], &h[1 - x]);
    let (file, content, index) = if second {
        ("second", me.second_content, me.second_index)
    } else {
        ("anchor", 0, me.anchor_index)
    };
    let mine = print(&format!("{x} {file}"), content, index, fai, q);
    let anchor = me.anchor.as_ref();
    // An anchor's verdict rests on itself; a second input's on its anchor.
    let key = match (second, anchor) {
        (true, Some(a)) => format!("{mine} | {} | {q:?}", a.print),
        _ => format!("{mine} | {q:?}"),
    };
    // The other sample holds the kit label once its second input is bound;
    // this sample carries it through its own second input, or this input
    // is that second input. The pairing is open unless it was settled
    // under the key of this input against the other's current anchor.
    let holder = them.second.is_some() && (second || me.second.is_some());
    let theirs = them
        .anchor
        .as_ref()
        .map(|a| format!("{mine} | {} | {q:?}", a.print));
    let open = holder && !theirs.as_ref().is_some_and(|k| me.settled.contains(k));
    let saved = if second {
        me.second
            .as_ref()
            .filter(|s| s.content == me.second_content)
    } else {
        anchor
    };
    // A saved decision stands on its key, without the override it needed,
    // and with every pairing settled; a run with no sites file keeps an
    // input it left not checked.
    if let Some(s) = saved
        && s.key == key
        && (ov || s.word != "unverified-override")
        && (!open || (q.is_none() && s.word == "not-checked"))
    {
        return Want::Reuse;
    }
    // The comparisons: a second input with its own anchor, and either
    // input with the other sample's anchor while the pairing is open.
    let mut targets: Vec<(bool, &Rec)> = Vec::new();
    if second {
        targets.push((true, anchor.expect("anchors are bound first")));
    }
    if open {
        targets.push((false, them.anchor.as_ref().expect("a holder has an anchor")));
    }
    let mut settle = None;
    let word = if q.is_none() {
        // Nothing is compared, and nothing is refused.
        if targets.is_empty() {
            "anchor-unchecked"
        } else {
            "not-checked"
        }
    } else {
        // A pair is related only against a sketch on this run's panel;
        // every other pairing cannot be decided.
        let mut unsure = false;
        for (own, t) in &targets {
            if !(t.sketched && t.panel == q) {
                unsure = true;
            } else if *own {
                unsure |= few_hets;
            } else {
                settle = theirs.clone();
            }
        }
        if unsure && !ov {
            return Want::Refuse;
        }
        if unsure {
            "unverified-override"
        } else if second {
            "same"
        } else {
            "anchor"
        }
    };
    Want::Bind(
        Rec {
            content,
            print: mine,
            key,
            panel: q,
            sketched: !second && q.is_some(),
            word,
        },
        settle,
    )
}

/// The rule's status of a sample, over both its inputs. A second input's
/// `same` counts only while it was decided against the current anchor, on
/// the anchor's panel: an anchor bound again on another panel leaves it
/// standing for nothing (rv54).
fn status_of(h: &Held) -> bind::Status {
    let words: Vec<&str> = h.anchor.iter().chain(&h.second).map(|r| r.word).collect();
    let stale = h.second.as_ref().is_some_and(|s| {
        s.word == "same"
            && h.anchor.as_ref().is_some_and(|a| {
                s.panel != a.panel || !s.key.contains(&format!(" | {} | ", a.print))
            })
    });
    if words.contains(&"unverified-override") {
        bind::Status::InconclusiveOverride
    } else if !h.anchor.as_ref().is_some_and(|a| a.sketched)
        || words.contains(&"not-checked")
        || stale
    {
        bind::Status::NotChecked
    } else if words.contains(&"same") {
        bind::Status::Verified
    } else {
        bind::Status::SingleSource
    }
}

/// A pairs table from `tests/data/NAME.pairs.tsv`, naming `a` and `b`.
fn table(name: &str, a: &str, b: &str) -> String {
    let text = fs::read_to_string(
        Path::new(env!("CARGO_MANIFEST_DIR")).join(format!("tests/data/{name}.pairs.tsv")),
    )
    .unwrap();
    let mut lines: Vec<String> = text.lines().map(str::to_owned).collect();
    let row = lines.iter().position(|l| !l.starts_with('#')).unwrap();
    let rest: Vec<&str> = lines[row].split('\t').skip(2).collect();
    lines[row] = format!("{a}\t{b}\t{}", rest.join("\t"));
    lines.join("\n") + "\n"
}

/// The evidence a run with a sites file gives for plan `p`: a sketch made
/// under it, and for each comparison that runs, `own` against the sample's
/// anchor ("same", or "few-hets": cannot tell) and two people against
/// another sample's.
fn sketched(p: &bind::Plan, g: &Path, tag: &str, own: &str) -> Evidence {
    let sketch = g.join(format!("work/{tag}.somalier"));
    fs::create_dir_all(sketch.parent().unwrap()).unwrap();
    // A VCF without reference blocks: the name `og identity exact-sketch`
    // gives its sketch.
    let head = if matches!(
        p.kind,
        og_identity::genotype::Kind::Vcf | og_identity::genotype::Kind::Chip
    ) {
        p.exact_prefix()
    } else {
        p.sketch_prefix()
    };
    let id = format!("{head}input");
    fs::write(&sketch, sketch_bytes(&id)).unwrap();
    let mut pairs = BTreeMap::new();
    for c in p.compare.iter().filter(|c| c.runs()) {
        let anchor = record::sketch_id(c.sketch.as_ref().unwrap()).unwrap();
        let t = if c.own { own } else { "distinct.joint" };
        pairs.insert(c.with.clone(), table(t, &id, &anchor));
    }
    Evidence {
        token: p.token.clone(),
        sketch: Some(sketch),
        pairs,
    }
}

#[test]
fn a_saved_decision_stands_only_on_its_key() {
    let mut rng = Rng(SEED ^ 0xCE);
    let mut report = Report::default();
    let root = Dir::new("keys");
    let ps = panels(&root.0);
    for w in 0..KEY_WORLDS {
        let g = root.0.join(format!("w{w}"));
        let at = g.join("in");
        fs::create_dir_all(&at).unwrap();
        let reference = at.join("ref.fa");
        fs::write(&reference, ">chr1\nACGT\n").unwrap();
        let fai = at.join("ref.fa.fai");
        let mut fai_v = 0u32;
        fs::write(&fai, "f0").unwrap();
        // Each sample: an anchor named after it (BAM, CRAM or gVCF) and a
        // VCF whose label is the kit name both carry. `few_hets`: its own
        // comparison cannot decide.
        let names = ["S", "T"];
        let mut held = [Held::default(), Held::default()];
        let mut setup = Vec::new();
        for name in names {
            let (role, file, ext) = match rng.below(3) {
                0 => (Role::Bam, format!("{name}.bam"), "bai"),
                1 => (Role::Cram, format!("{name}.cram"), "crai"),
                _ => (Role::Gvcf, format!("{name}.g.vcf.gz"), "tbi"),
            };
            let ah = if role.is_alignment() {
                bam_header(Some(name))
            } else {
                vcf_header(name)
            };
            let anchor = at.join(&file);
            write_as(role, &anchor, &ah, "anchor");
            fs::write(at.join(format!("{file}.{ext}")), "i0").unwrap();
            let second = at.join(format!("{name}.vcf.gz"));
            let vh = vcf_header("KIT");
            fs::write(&second, format!("{vh}content 0")).unwrap();
            fs::write(at.join(format!("{name}.vcf.gz.tbi")), "i0").unwrap();
            let few_hets = rng.below(3) == 0;
            setup.push((role, anchor, ah, ext, second, vh, few_hets));
        }
        let mut v = 0u32;
        for run in 0..6 {
            let q = [None, Some(0), Some(1)][rng.below(3)];
            let ov = rng.below(3) == 0;
            // Whether each anchor file is staged in this run. A run that
            // leaves it out meets the anchor as an earlier run bound it,
            // sketched on another panel or with no sketch at all. The first
            // run stages both, so each sample has an anchor.
            let staged = [run == 0 || rng.below(4) != 0, run == 0 || rng.below(4) != 0];
            // Evidence that changes between runs.
            for (x, s) in setup.iter().enumerate() {
                if rng.below(4) == 0 {
                    v += 1;
                    fs::write(format!("{}.{}", s.1.display(), s.3), format!("i{v}")).unwrap();
                    held[x].anchor_index = v;
                }
                if rng.below(4) == 0 {
                    v += 1;
                    fs::write(format!("{}.tbi", s.4.display()), format!("i{v}")).unwrap();
                    held[x].second_index = v;
                }
                if rng.below(6) == 0 {
                    v += 1;
                    fs::write(&s.4, format!("{}content {v}", s.5)).unwrap();
                    held[x].second_content = v;
                }
            }
            if rng.below(4) == 0 {
                v += 1;
                fs::write(&fai, format!("f{v}")).unwrap();
                fai_v = v;
            }
            let request = |x: usize, second: bool| {
                let s = &setup[x];
                let (role, input, header) = if second {
                    (Role::Vcf, &s.4, &s.5)
                } else {
                    (s.0, &s.1, &s.2)
                };
                Request {
                    reference: Some(reference.as_path()),
                    sites: q.map(|p| ps.files[p][0].as_path()),
                    policy: Policy {
                        panel: q.map(|p| ps.digest[p].clone()),
                        allow_unverified: ov,
                    },
                    ..req(&g, names[x], role, input, header, None, None, None)
                }
            };
            // The staged anchors first, then the second inputs.
            for second in [false, true] {
                for x in 0..2 {
                    if !second && !staged[x] {
                        continue;
                    }
                    let what = if second { "second" } else { "anchor" };
                    let case = |held: &[Held; 2]| {
                        format!(
                            "world {w} run {run} {} {what}: q {q:?} ov {ov} staged {staged:?}; held {held:?}",
                            names[x]
                        )
                    };
                    let few_hets = setup[x].6;
                    let want = rule(&held, x, second, q, ov, fai_v, few_hets);
                    let r = request(x, second);
                    let p = match bind::plan(&r) {
                        Ok(p) => p,
                        Err(e) => {
                            report.check("key: plan", false, || format!("{}: {e}", case(&held)));
                            continue;
                        }
                    };
                    report.check("key: reused", p.already == (want == Want::Reuse), || {
                        format!("{}: want {want:?}, already {}", case(&held), p.already)
                    });
                    if !p.already {
                        let e = if q.is_some() {
                            let own = if few_hets { "few-hets" } else { "same" };
                            sketched(&p, &g, &format!("w{w}-r{run}-{}-{what}", names[x]), own)
                        } else {
                            Evidence {
                                token: p.token.clone(),
                                ..Evidence::default()
                            }
                        };
                        let got = bind::bind(&r, &e);
                        let ok = matches!(
                            (&want, &got),
                            (Want::Refuse, Err(IdentityError::Unverified { .. }))
                                | (Want::Bind(..), Ok(_))
                        );
                        report.check("key: bound or refused", ok, || {
                            format!("{}: want {want:?}, got {got:?}", case(&held))
                        });
                    }
                    if let Want::Bind(rec, settle) = want {
                        let slot = if second {
                            &mut held[x].second
                        } else {
                            &mut held[x].anchor
                        };
                        *slot = Some(rec);
                        if let Some(k) = settle {
                            held[x].settled.insert(k);
                        }
                    }
                    // The record says what the rule says: the input's word,
                    // and the sample's status.
                    let b = Binding::load(&g, names[x]).unwrap();
                    let role = if second { "vcf" } else { setup[x].0.as_str() };
                    let rec = if second {
                        &held[x].second
                    } else {
                        &held[x].anchor
                    };
                    let word = b
                        .inputs
                        .iter()
                        .find(|i| i.role == role)
                        .map(|i| i.verdict.as_str());
                    report.check(
                        "key: the saved word",
                        word == rec.as_ref().map(|r| r.word),
                        || format!("{}: saved {word:?}", case(&held)),
                    );
                    let got = bind::Status::of(&b);
                    let want = status_of(&held[x]);
                    report.check("key: the status", got == want, || {
                        format!("{}: want {want:?}, got {got:?}", case(&held))
                    });
                    // A run with no sites file never shows a sample as checked
                    // once its second input went through it: the status is a
                    // caveat (not checked, or an override an earlier run made).
                    if second && q.is_none() {
                        report.check("key: no sites, never checked", got.caveat(), || {
                            format!("{}: {got:?}", case(&held))
                        });
                    }
                }
            }
        }
        let _ = fs::remove_dir_all(&g);
    }
    eprintln!(
        "key property: seed {:#x}, {KEY_WORLDS} worlds of 6 runs, {} cases",
        SEED ^ 0xCE,
        report.cases
    );
    report.assert_clean("key property");
}
