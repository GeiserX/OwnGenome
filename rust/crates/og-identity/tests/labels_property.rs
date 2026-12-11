//! Generated worlds over the inputs every identity rule reads: a sample's
//! labels in each form, its current inputs, and the key a saved decision
//! stands on. Each world binds a few samples through the real plan and
//! bind, then asks every path that reads labels the same questions: bind's
//! plan (the holders it pairs a new input with, and the roster check), the
//! cohort plan, and the output check in each form. The answers must match
//! one independent rule, written out here: a sample holds its declared name
//! and the labels of the inputs its latest attempt staged; a file in CPSR's
//! form may also carry CPSR's id of each. A last part enumerates panel
//! changes for anchor and non-anchor inputs.
//!
//! Deterministic: a fixed seed and a fixed number of worlds. A failure
//! names the path, the world and the case.

use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::path::{Path, PathBuf};

use og_identity::IdentityError;
use og_identity::bind::{self, Assay, Evidence, Policy, Request};
use og_identity::cohort;
use og_identity::label::{Role, Verdict};
use og_identity::output::{self, Form, cpsr_id};
use og_identity::record::{self, Binding};

/// The seed and the number of worlds. Change neither without saying so in
/// the design note: the reproductions it finds are reported against them.
const SEED: u64 = 0x5EED_0B5E;
const WORLDS: usize = 300;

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

/// A request in a run with `panel` as its sites panel.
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
        header,
        roster,
        run: "run1",
        assay: Assay::Wgs,
        reference: None,
        sites: None,
        attempt,
        policy: Policy {
            panel: panel.map(str::to_owned),
            allow_unverified: false,
        },
    }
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

fn spec_forms(labels: &BTreeSet<String>, form: Form) -> BTreeSet<String> {
    labels
        .iter()
        .flat_map(|l| match form {
            Form::Plain => vec![l.clone()],
            Form::Cpsr => vec![l.clone(), cpsr_id(l)],
        })
        .collect()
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
        fs::write(&fb, format!("{bh}{w} {k} anchor")).unwrap();
        fs::write(&fv, format!("{vh}{w} {k} vcf")).unwrap();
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
                fs::write(&f, format!("{h}{w} {k} gvcf")).unwrap();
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
    let mut rng = Rng(SEED);
    let mut report = Report::default();
    let pool = pool();
    let root = Dir::new("worlds");
    for w in 0..WORLDS {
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
                let got = bind::plan(&r);
                let ok = matches!(got, Err(IdentityError::Transposed { .. })) == transposed;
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
                let mine = spec_forms(&spec_labels(s, Try::Latest), form);
                for y in pool
                    .iter()
                    .chain(pool.iter().map(|l| cpsr_id(l)).collect::<Vec<_>>().iter())
                {
                    let shared = others_of(s.name.clone())
                        .any(|o| spec_forms(&spec_labels(o, Try::Latest), form).contains(y));
                    let got = output::check_label(&g, &b, &file, y, form);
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
    eprintln!(
        "labels property: seed {SEED:#x}, {WORLDS} worlds, {} cases",
        report.cases
    );
    for (path, (n, first)) in &report.misses {
        eprintln!("MISS {path}: {n} cases; first: {first}");
    }
    for c in &report.caught {
        eprintln!("CAUGHT {c}");
    }
    assert!(
        report.misses.is_empty(),
        "{} paths disagree with the rule",
        report.misses.len()
    );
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
    let id = format!("{}input", p.sketch_prefix());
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
        joint: tables.clone(),
        pairs: tables,
    };
    bind::bind(r, &e).unwrap_or_else(|e| panic!("{tag}: {e}"));
}

#[test]
fn a_saved_verdict_stands_only_on_the_panel_it_was_decided_on() {
    let mut misses = Vec::new();
    let mut cases = 0;
    for anchor_role in [Role::Bam, Role::Vcf] {
        for non_anchor in [false, true] {
            for run in [Some("panel-1"), Some("panel-2"), None] {
                cases += 1;
                let d = Dir::new("panels");
                let g = &d.0;
                let ah = match anchor_role {
                    Role::Bam => bam_header(Some("S")),
                    _ => vcf_header("S"),
                };
                let fa = g.join("in/anchor");
                fs::create_dir_all(fa.parent().unwrap()).unwrap();
                fs::write(&fa, format!("{ah}anchor")).unwrap();
                let ra = req(g, "S", anchor_role, &fa, &ah, None, None, Some("panel-1"));
                bind_sketched(&ra, g, "anchor");
                let vh = vcf_header("S");
                let fv = g.join("in/second.vcf");
                fs::write(&fv, format!("{vh}second")).unwrap();
                let rv = req(g, "S", Role::Vcf, &fv, &vh, None, None, Some("panel-1"));
                if non_anchor {
                    bind_sketched(&rv, g, "second");
                }
                let (f, h, role) = if non_anchor {
                    (&fv, &vh, Role::Vcf)
                } else {
                    (&fa, &ah, anchor_role)
                };
                let p = bind::plan(&req(g, "S", role, f, h, None, None, run)).unwrap();
                let want = run == Some("panel-1");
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
                        "anchor {anchor_role:?}, {} input, run panel {run:?}: already {}",
                        if non_anchor { "non-anchor" } else { "anchor" },
                        p.already
                    ));
                }
            }
        }
    }
    eprintln!("panel property: {cases} cases (full enumeration)");
    assert!(misses.is_empty(), "{misses:#?}");
}
