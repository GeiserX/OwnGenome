//! The sample binding end to end, on temporary genome folders: the label
//! rules, the genotype rule on somalier pairs tables (tests/data, in the
//! layout somalier 0.3.7's `relate` writes), shared vendor labels, the
//! record and its stamps, and what the messages may print.

use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};

use og_identity::bind::{self, Evidence, Policy, Request, Status};
use og_identity::evidence::{self, Form};
use og_identity::genotype::{self, Kind, Method};
use og_identity::label::{Role, Verdict};
use og_identity::pair::{self, Outcome, pair_status};
use og_identity::record::{self, Binding, PRIVATE_DIR};
use og_identity::{IdentityError, Unsure};

fn data(name: &str) -> String {
    fs::read_to_string(
        Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/data")
            .join(name),
    )
    .unwrap()
}

struct Genome {
    dir: PathBuf,
    /// Two somalier sites panels, each a file: a run's panel is read from
    /// the bytes of the sites file it gives.
    sites: [PathBuf; 2],
}

impl Genome {
    fn new(tag: &str) -> Genome {
        let dir =
            std::env::temp_dir().join(format!("og-identity-bind-{tag}-{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        let sites = [5, 6].map(|pos| {
            let p = dir.join(format!("sites-{pos}.vcf"));
            fs::write(
                &p,
                format!("##fileformat=VCFv4.2\nchr1\t{pos}\t.\tA\tG\t.\t.\t.\nchr2\t7\t.\tC\tT\t.\t.\t.\n"),
            )
            .unwrap();
            p
        });
        Genome { dir, sites }
    }

    /// The layout of panel `n` (0 or 1), as og identity reads it.
    fn panel(&self, n: usize) -> String {
        record::panel_digest(&self.sites[n]).unwrap()
    }

    /// A file standing for an input; its size is part of the stamp.
    fn input(&self, name: &str, body: &str) -> PathBuf {
        let p = self.dir.join("inputs").join(name);
        fs::create_dir_all(p.parent().unwrap()).unwrap();
        fs::write(&p, body).unwrap();
        p
    }

    /// A sketch file; [`bind_now`] names it for the plan.
    fn sketch(&self, name: &str) -> PathBuf {
        let p = self.dir.join("work").join(name);
        fs::create_dir_all(p.parent().unwrap()).unwrap();
        fs::write(&p, sketch_bytes("unnamed")).unwrap();
        p
    }
}

impl Drop for Genome {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.dir);
    }
}

/// A sketch in somalier 0.3.7's layout: a version byte, the stored name's
/// length, the name, then (here) a few bytes standing for the counts.
fn sketch_bytes(name: &str) -> Vec<u8> {
    let mut b = vec![2u8, name.len() as u8];
    b.extend_from_slice(name.as_bytes());
    b.extend_from_slice(b"counts");
    b
}

/// `text` with its one pair renamed `a` and `b`, as `somalier relate`
/// names a pair by its sketches' stored names.
fn renamed(text: &str, a: &str, b: &str) -> String {
    let mut lines: Vec<String> = text.lines().map(str::to_owned).collect();
    let row = lines
        .iter()
        .position(|l| !l.starts_with('#') && !l.trim().is_empty())
        .unwrap();
    let rest: Vec<&str> = lines[row].split('\t').skip(2).collect();
    lines[row] = format!("{a}\t{b}\t{}", rest.join("\t"));
    lines.join("\n") + "\n"
}

/// `e` made under `p`, as `identity_check` makes it: the sketch stores a
/// name that starts with the plan's prefix (and, for a VCF without
/// reference blocks, the mark `og identity exact-sketch` adds), and each
/// table names that sketch and the planned anchor's.
fn made_under(p: &bind::Plan, e: &mut Evidence) {
    e.token = p.token.clone();
    let head = if matches!(p.kind, Kind::Vcf | Kind::Chip) {
        p.exact_prefix()
    } else {
        p.sketch_prefix()
    };
    let id = format!("{head}input");
    if let Some(s) = &e.sketch {
        fs::write(s, sketch_bytes(&id)).unwrap();
    }
    for c in &p.compare {
        let Some(anchor) = c.sketch.as_ref().and_then(|s| record::sketch_id(s).ok()) else {
            continue;
        };
        if let Some(text) = e.pairs.get_mut(&c.with) {
            *text = renamed(text, &id, &anchor);
        }
    }
}

fn vcf_header(sample: &str) -> String {
    format!(
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}\n"
    )
}

fn bam_header(rg: &[&str]) -> String {
    let mut h = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:248956422\n".to_string();
    for (i, sm) in rg.iter().enumerate() {
        if sm.is_empty() {
            h.push_str(&format!("@RG\tID:rg{i}\tPL:ILLUMINA\n"));
        } else {
            h.push_str(&format!("@RG\tID:rg{i}\tSM:{sm}\n"));
        }
    }
    h
}

/// A BAM holding `sam` as its header text, then `tail` (standing for the
/// reads, so two files with one header differ).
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

/// Puts `header` into `input` the way a real file of `role` holds it,
/// keeping the file's own bytes after it so files stay distinct: og reads
/// every fact from the bytes. A file already in that format is kept as it
/// is, so a request made twice reads one file.
fn materialize(role: Role, input: &Path, header: &str) {
    let body = fs::read(input).unwrap_or_default();
    let new = match role {
        Role::Cram if !body.starts_with(b"CRAM") => Some([cram_bytes(header), body].concat()),
        Role::Bam if !body.starts_with(&[0x1f, 0x8b]) => Some(bam_bytes(header, &body)),
        Role::Vcf | Role::Gvcf if !body.starts_with(b"#") => {
            let block = if role == Role::Gvcf { BLOCK } else { "" };
            Some([header.as_bytes(), block.as_bytes(), &body].concat())
        }
        Role::Vcf | Role::Gvcf => {
            let text = String::from_utf8_lossy(&body);
            let end = text.find("\n#CHROM").map_or(0, |i| {
                i + 1
                    + text[i + 1..]
                        .find('\n')
                        .map_or(text.len() - i - 1, |j| j + 1)
            });
            assert_eq!(
                &text[..end],
                header,
                "{}: the file's own header differs from the one the test gives",
                input.display()
            );
            (role == Role::Gvcf && !text.contains("\tEND="))
                .then(|| [&body[..end], BLOCK.as_bytes(), &body[end..]].concat())
        }
        _ => None,
    };
    if let Some(bytes) = new {
        fs::write(input, bytes).unwrap();
    }
}

fn req<'a>(
    g: &'a Genome,
    sample: &'a str,
    role: Role,
    input: &'a Path,
    header: &'a str,
) -> Request<'a> {
    materialize(role, input, header);
    Request {
        genome_dir: &g.dir,
        sample,
        role,
        input,
        cram_header: (role == Role::Cram).then_some(header),
        roster: None,
        column: None,
        run: "run1",
        reference: None,
        sites: Some(&g.sites[0]),
        attempt: None,
        policy: Policy {
            panel: Some(g.panel(0)),
            allow_unverified: false,
        },
    }
}

/// `r` in a run whose sites file is `g`'s panel `n`.
fn on_panel<'a>(mut r: Request<'a>, g: &'a Genome, n: usize) -> Request<'a> {
    r.sites = Some(&g.sites[n]);
    r.policy.panel = Some(g.panel(n));
    r
}

/// `r` in a run with no somalier sites file.
fn ns(mut r: Request<'_>) -> Request<'_> {
    r.policy.panel = None;
    r
}

/// `r` under the override.
fn allow(mut r: Request<'_>, yes: bool) -> Request<'_> {
    r.policy.allow_unverified = yes;
    r
}

/// The sketch and pairs tables, related without `--unknown`. [`bind_now`]
/// adds the plan's token.
fn ev(sketch: Option<PathBuf>, pairs: &[(&str, &str)]) -> Evidence {
    Evidence {
        token: String::new(),
        sketch,
        pairs: pairs
            .iter()
            .map(|(s, f)| (s.to_string(), data(f)))
            .collect::<BTreeMap<_, _>>(),
    }
}

/// Plans `r` and binds `e` made under the plan, as `identity_check` does
/// when nothing changes in between.
fn bind_now(r: &Request, e: &Evidence) -> Result<bind::Outcome, IdentityError> {
    let mut e = e.clone();
    made_under(&bind::plan(r)?, &mut e);
    bind::bind(r, &e)
}

/// No sketch and no comparison: a run with no somalier sites file.
fn no_sites() -> Evidence {
    ev(None, &[])
}

/// Binds `sample`'s first input, a VCF labelled `label`, with a sketch.
fn anchor(g: &Genome, sample: &str, label: &str) {
    let h = vcf_header(label);
    let f = g.input(&format!("{sample}-anchor.vcf"), &h);
    let o = bind_now(
        &req(g, sample, Role::Vcf, &f, &h),
        &ev(Some(g.sketch("a.somalier")), &[]),
    )
    .unwrap();
    assert_eq!(o.status, Status::SingleSource);
}

// --- the label rules --------------------------------------------------------

#[test]
fn a_bam_with_two_samples_in_its_read_groups_is_refused() {
    let g = Genome::new("two-sm");
    let h = bam_header(&["HG002", "HG003"]);
    let f = g.input("s.bam", "x");
    let e = bind::plan(&req(&g, "S", Role::Bam, &f, &h)).unwrap_err();
    assert!(matches!(e, IdentityError::TwoSamples { .. }));
    assert!(
        e.to_string().contains(
            "column bam: the file has read groups for 2 samples. Split it with 'samtools split'"
        ) && !e.to_string().contains("HG00"),
        "{e}"
    );
    // Nothing is written on a refusal.
    assert!(!g.dir.join(PRIVATE_DIR).exists());
}

#[test]
fn read_groups_that_mix_a_named_and_an_unnamed_sample_are_refused() {
    let g = Genome::new("mixed-sm");
    let h = bam_header(&["HG002", ""]);
    let f = g.input("s.bam", "x");
    let e = bind::plan(&req(&g, "S", Role::Bam, &f, &h)).unwrap_err();
    assert!(matches!(e, IdentityError::MixedReadGroups { .. }), "{e}");
}

#[test]
fn several_read_groups_of_one_sample_and_a_bam_without_sm_pass() {
    let g = Genome::new("one-sm");
    let h = bam_header(&["KIT1", "KIT1"]);
    let f = g.input("s.bam", "x");
    let p = bind::plan(&req(&g, "S", Role::Bam, &f, &h)).unwrap();
    assert_eq!(p.label.as_deref(), Some("KIT1"));
    assert_eq!(p.verdict, Verdict::NewAlias);
    let h = bam_header(&[""]);
    let f = g.input("u.bam", "x");
    let p = bind::plan(&req(&g, "S", Role::Bam, &f, &h)).unwrap();
    assert_eq!((p.label, p.verdict), (None, Verdict::Unlabelled));
}

#[test]
fn a_single_sample_vcf_needs_exactly_one_column() {
    let g = Genome::new("columns");
    let f = g.input("s.vcf", "x");
    let none = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
    let e = bind::plan(&req(&g, "S", Role::Vcf, &f, none)).unwrap_err();
    assert!(matches!(e, IdentityError::Columns { count: 0, .. }));
    assert!(e.to_string().contains("has 0 sample columns"), "{e}");
    let two = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\n";
    let f = g.input("s2.vcf", "x");
    let e = bind::plan(&req(&g, "S", Role::Gvcf, &f, two)).unwrap_err();
    assert!(matches!(e, IdentityError::Columns { count: 2, .. }));
}

#[test]
fn a_label_that_is_another_rows_declared_name_is_refused() {
    // Row B's VCF names A, another row of the same samplesheet.
    let g = Genome::new("transposed");
    let h = vcf_header("A");
    let f = g.input("b.vcf", &h);
    let mut r = req(&g, "B", Role::Vcf, &f, &h);
    r.roster = Some("sample\nA\nB\n");
    let e = bind::plan(&r).unwrap_err();
    assert!(matches!(
        e,
        IdentityError::Transposed {
            other: og_identity::Other::Row(_),
            ..
        }
    ));
    assert!(e.to_string().contains("the file names the sample of samplesheet row 2, another row here. Check that the two rows' files are not swapped."), "{e}");
}

#[test]
fn a_declared_name_from_an_earlier_run_is_settled_by_genotypes() {
    // docs/vcf-first.md suggests LABEL=sample1, so an old folder may be
    // called sample1 while a new vendor VCF carries that placeholder.
    let g = Genome::new("historical");
    anchor(&g, "sample1", "sample1");
    let h = vcf_header("sample1");
    let f = g.input("b.vcf", &format!("{h}B"));
    let p = bind::plan(&req(&g, "B", Role::Vcf, &f, &h)).unwrap();
    assert_eq!(p.verdict, Verdict::Shared(vec!["sample1".into()]));
    assert!(!p.compare[0].own && p.compare[0].method == Method::Plain);
    let o = bind_now(
        &req(&g, "B", Role::Vcf, &f, &h),
        &ev(
            Some(g.sketch("b.somalier")),
            &[("sample1", "unrelated.pairs.tsv")],
        ),
    )
    .unwrap();
    assert_eq!(o.status, Status::SingleSource);
    let e = bind_now(
        &req(&g, "C", Role::Vcf, &f, &h),
        &ev(
            Some(g.sketch("c.somalier")),
            &[("sample1", "same.pairs.tsv"), ("B", "unrelated.pairs.tsv")],
        ),
    )
    .unwrap_err();
    assert!(matches!(e, IdentityError::SameAsOther { .. }), "{e}");
    // A folder from before the check has no anchor: it cannot be settled.
    let g2 = Genome::new("historical-folder");
    fs::create_dir_all(g2.dir.join("A/vcf")).unwrap();
    let h2 = vcf_header("A");
    let f2 = g2.input("b.vcf", &h2);
    let e = bind_now(
        &req(&g2, "B", Role::Vcf, &f2, &h2),
        &ev(Some(g2.sketch("b.somalier")), &[]),
    )
    .unwrap_err();
    assert!(
        matches!(
            e,
            IdentityError::Unverified {
                why: Unsure::NoAnchor,
                ..
            }
        ),
        "{e}"
    );
    assert!(
        e.to_string().contains("no genotype record to compare with"),
        "{e}"
    );
}

#[test]
fn a_new_vendor_label_becomes_a_logged_alias() {
    let g = Genome::new("new-alias");
    let h = vcf_header("KIT123");
    let f = g.input("b.vcf", &h);
    let o = bind_now(
        &req(&g, "B", Role::Vcf, &f, &h),
        &ev(Some(g.sketch("b.somalier")), &[]),
    )
    .unwrap();
    assert_eq!(o.verdict, Verdict::NewAlias);
    assert_eq!(
        o.notices,
        [
            "NOTICE: a samplesheet row, column vcf: the file's label is new; it is kept as an alias of the row's sample"
        ]
    );
    let b = Binding::load(&g.dir, "B").unwrap();
    assert_eq!(
        evidence::labels(&b)
            .observed
            .into_iter()
            .collect::<Vec<_>>(),
        ["KIT123"]
    );
    assert_eq!(b.anchor, Some(0));
    assert_eq!(b.inputs[0].verdict, "anchor");
    // The declared name itself passes with no alias.
    let g2 = Genome::new("declared");
    let h2 = vcf_header("B");
    let f2 = g2.input("b.vcf", &h2);
    let o = bind_now(&req(&g2, "B", Role::Vcf, &f2, &h2), &ev(None, &[])).unwrap();
    assert_eq!(
        (o.verdict, o.status),
        (Verdict::Declared, Status::NotChecked)
    );
    assert!(o.notices.is_empty());
    // The run has the sites file, but no sketch came: the same file again
    // is asked for one, so the anchor is never left unchecked for good.
    let r = req(&g2, "B", Role::Vcf, &f2, &h2);
    let p = bind::plan(&r).unwrap();
    assert!(!p.already && p.first && p.wants_sketch(), "{p:?}");
    let o = bind_now(&r, &ev(Some(g2.sketch("b.somalier")), &[])).unwrap();
    assert_eq!(o.status, Status::SingleSource);
    assert!(bind::plan(&r).unwrap().already);
    // A run with no sites file has no sketch to ask for.
    let g3 = Genome::new("declared-no-sites");
    let f3 = g3.input("b.vcf", &h2);
    let r = ns(req(&g3, "B", Role::Vcf, &f3, &h2));
    bind_now(&r, &no_sites()).unwrap();
    assert!(bind::plan(&r).unwrap().already);
}

// --- the genotype rule ------------------------------------------------------

#[test]
fn compare_reads_one_person_a_relative_a_stranger_and_too_few_sites() {
    // The status of two dense inputs, as `og identity compare` reads it:
    // only pair_status turns a pairs table into a status.
    let of = |f: &str| {
        let t = data(f);
        pair_status(pair::Evidence {
            own: true,
            kinds: (Kind::Dense, Kind::Dense),
            pairing: genotype::Pairing::Relate,
            table: Some(&t),
        })
        .unwrap()
        .outcome()
    };
    assert!(matches!(
        of("same.pairs.tsv"),
        Outcome::Same { sites: 6412, .. }
    ));
    // A parent is about 0.5: a different person.
    assert!(matches!(of("parent.pairs.tsv"), Outcome::Different { .. }));
    assert!(matches!(
        of("unrelated.pairs.tsv"),
        Outcome::Different { .. }
    ));
    // 412 shared sites cannot tell, however high the relatedness.
    assert_eq!(
        of("thin.pairs.tsv"),
        Outcome::Unsure {
            why: Unsure::Sites(412),
            sites: Some(412)
        }
    );
}

#[test]
fn a_second_input_of_the_same_person_is_bound_and_another_person_is_refused() {
    let g = Genome::new("second");
    let bam = bam_header(&["HG002"]);
    let fb = g.input("s.bam", &bam);
    bind_now(
        &req(&g, "S", Role::Bam, &fb, &bam),
        &ev(Some(g.sketch("s.somalier")), &[]),
    )
    .unwrap();

    let vcf = vcf_header("HG002");
    let fv = g.input("s.vcf", &vcf);
    let p = bind::plan(&req(&g, "S", Role::Vcf, &fv, &vcf)).unwrap();
    assert!(p.wants_sketch() && !p.first);
    assert_eq!(p.compare.len(), 1);
    assert!(p.compare[0].own && p.compare[0].sketch.as_ref().unwrap().is_file());

    // Another person's VCF under the sample's own label.
    let e = bind_now(
        &req(&g, "S", Role::Vcf, &fv, &vcf),
        &ev(
            Some(g.sketch("v.somalier")),
            &[("S", "unrelated.pairs.tsv")],
        ),
    )
    .unwrap_err();
    assert_eq!(
        e.to_string(),
        "a samplesheet row, column vcf: the file is not the same person as the row's first input (relatedness 0.08 over 6,412 sites; 0.9 needed). Give the row's own file."
    );
    // A relative is refused too.
    assert!(matches!(
        bind_now(
            &req(&g, "S", Role::Vcf, &fv, &vcf),
            &ev(Some(g.sketch("v.somalier")), &[("S", "parent.pairs.tsv")])
        ),
        Err(IdentityError::NotOnePerson { .. })
    ));
    // Too few hets to tell is refused unless the operator overrides it.
    let e = bind_now(
        &req(&g, "S", Role::Vcf, &fv, &vcf),
        &ev(None, &[("S", "few-hets.pairs.tsv")]),
    )
    .unwrap_err();
    assert!(
        e.to_string().contains(
            "too few genotypes were read (300 heterozygous sites on one side, 500 needed)"
        ),
        "{e}"
    );
    assert!(e.to_string().contains("--allow_unverified_identity"), "{e}");
    assert_eq!(
        Binding::load(&g.dir, "S").unwrap().inputs.len(),
        1,
        "a refusal writes nothing"
    );

    let o = bind_now(
        &req(&g, "S", Role::Vcf, &fv, &vcf),
        &ev(None, &[("S", "same.pairs.tsv")]),
    )
    .unwrap();
    assert_eq!(o.status, Status::Verified);
    let b = Binding::load(&g.dir, "S").unwrap();
    assert_eq!(b.inputs[1].verdict, "same");
    assert_eq!(b.inputs[1].sketch, None, "only the anchor's sketch is kept");
}

#[test]
fn an_empty_vcf_is_not_checked_and_never_called_another_person() {
    // relate runs without --unknown, so an empty VCF shares no called site
    // with the anchor: too few to tell, kept as not checked.
    let g = Genome::new("empty");
    anchor(&g, "S", "S");
    let vcf = vcf_header("S");
    let fv = g.input("empty.vcf", &format!("{vcf}empty"));
    let o = bind_now(
        &req(&g, "S", Role::Vcf, &fv, &vcf),
        &ev(Some(g.sketch("e.somalier")), &[("S", "empty.pairs.tsv")]),
    )
    .unwrap();
    assert_eq!(o.status, Status::NotChecked);
    assert!(
        o.notices
            .iter()
            .any(|n| n.contains("they share 0 of the 1,000 a check needs")),
        "{:?}",
        o.notices
    );
}

/// The lead's condition, at the edge: a variants-only VCF that shares one
/// site fewer than the minimum with the sample's BAM is not checked, never
/// verified on thin evidence, and the WARNING says why and what gives a
/// full check. At the minimum it is checked: verified, or refused as
/// another person. A dense pair on too few sites is inconclusive, as before.
#[test]
fn a_variants_only_vcf_under_the_minimum_of_called_sites_is_not_checked() {
    let table = |n: i64, rel: &str, ibs2: i64| {
        format!(
            "#sample_a\tsample_b\trelatedness\tibs0\tibs2\tconcordance\thets_a\thets_b\thets_ab\tshared_hets\thom_alts_a\thom_alts_b\tshared_hom_alts\tn\tx_ibs0\tx_ibs2\texpected_relatedness\n\
             new\tanchor\t{rel}\t0\t{ibs2}\t0.99\t600\t600\t1200\t590\t300\t300\t295\t{n}\t0\t0\t-1\n"
        )
    };
    let bind_vcf = |tag: &str, n: i64, rel: &str, ibs2: i64, role: Role| {
        let g = Genome::new(tag);
        let bam = bam_header(&["S"]);
        let fb = g.input("s.bam", &bam);
        bind_now(
            &req(&g, "S", Role::Bam, &fb, &bam),
            &ev(Some(g.sketch("s.somalier")), &[]),
        )
        .unwrap();
        let vcf = vcf_header("S");
        let fv = g.input("s.vcf", &vcf);
        let r = req(&g, "S", role, &fv, &vcf);
        let mut e = ev(Some(g.sketch("v.somalier")), &[]);
        e.pairs.insert("S".into(), table(n, rel, ibs2));
        let out = bind_now(&r, &e);
        let rec = Binding::load(&g.dir, "S").unwrap();
        (out, rec)
    };
    assert_eq!(og_identity::MIN_IDENTITY_SITES, 1000);
    // One under: not checked, with its reason and the way to a full check.
    let (o, rec) = bind_vcf("edge-999", 999, "0.99", 990, Role::Vcf);
    let o = o.unwrap();
    assert_eq!(o.status, Status::NotChecked);
    assert_eq!(rec.inputs[1].verdict, "not-checked");
    let w = o.notices.join("\n");
    assert!(
        w.contains("a VCF lists only its variant calls, so og compares it only at the sites both inputs called, and they share 999 of the 1,000 a check needs"),
        "{w}"
    );
    assert!(
        w.contains("Give the gVCF, BAM or CRAM for a full check"),
        "{w}"
    );
    // Another person's genotypes under the minimum: still not refused.
    let (o, _) = bind_vcf("edge-999-other", 999, "0.10", 500, Role::Vcf);
    assert_eq!(o.unwrap().status, Status::NotChecked);
    // At the minimum: checked.
    let (o, _) = bind_vcf("edge-1000", 1000, "0.99", 990, Role::Vcf);
    assert_eq!(o.unwrap().status, Status::Verified);
    let (o, _) = bind_vcf("edge-1000-other", 1000, "0.10", 500, Role::Vcf);
    assert!(
        matches!(o, Err(IdentityError::NotOnePerson { .. })),
        "{o:?}"
    );
    // A gVCF is dense: under the minimum it is inconclusive, refused.
    let gvcf = |tag| bind_vcf(tag, 999, "0.99", 990, Role::Gvcf).0;
    assert!(
        matches!(
            gvcf("edge-gvcf"),
            Err(IdentityError::Unverified {
                why: Unsure::Sites(999),
                ..
            })
        ),
        "a dense pair is never thin"
    );
}

#[test]
fn the_override_accepts_a_pairing_that_cannot_be_settled_and_says_so() {
    let g = Genome::new("override");
    anchor(&g, "S", "S");
    let vcf = vcf_header("S");
    let fv = g.input("s2.vcf", &format!("{vcf}more"));
    let e = ev(None, &[("S", "few-hets.pairs.tsv")]);
    let o = bind_now(&allow(req(&g, "S", Role::Gvcf, &fv, &vcf), true), &e).unwrap();
    assert_eq!(o.status, Status::InconclusiveOverride);
    assert!(
        o.notices.iter().any(|n| n.contains("identity override")),
        "{:?}",
        o.notices
    );
}

#[test]
fn without_a_sites_file_a_pairing_is_accepted_as_not_checked() {
    let g = Genome::new("no-sites");
    let bam = bam_header(&["S"]);
    let fb = g.input("s.bam", &bam);
    let o = bind_now(&ns(req(&g, "S", Role::Bam, &fb, &bam)), &no_sites()).unwrap();
    assert_eq!(o.status, Status::NotChecked);
    let vcf = vcf_header("KIT9");
    let fv = g.input("s.vcf", &vcf);
    let p = bind::plan(&req(&g, "S", Role::Vcf, &fv, &vcf)).unwrap();
    assert_eq!(p.compare[0].sketch, None);
    // Nothing ran, so nothing is refused: the pairing is bound as not
    // checked, and the WARNING says how to turn the check on.
    let o = bind_now(&ns(req(&g, "S", Role::Vcf, &fv, &vcf)), &no_sites()).unwrap();
    assert_eq!(o.status, Status::NotChecked);
    let w = o
        .notices
        .iter()
        .find(|n| n.starts_with("WARNING: a samplesheet row, column vcf: "))
        .unwrap_or_else(|| panic!("{:?}", o.notices));
    assert!(
        w.contains(
            "was not checked against the row's first input: the run has no somalier sites file"
        ),
        "{w}"
    );
    assert!(
        w.contains("./scripts/setup.sh --sample-qc-data")
            && w.contains("--somalier_sites (SOMALIER_SITES for the scripts)"),
        "{w}"
    );
    let b = Binding::load(&g.dir, "S").unwrap();
    assert_eq!(
        b.inputs
            .iter()
            .map(|i| i.verdict.as_str())
            .collect::<Vec<_>>(),
        ["anchor-unchecked", "not-checked"]
    );
    // The label rules still apply: a roster collision is refused.
    let swapped = vcf_header("T");
    let ft = g.input("t.vcf", &swapped);
    let mut r = req(&g, "S", Role::Gvcf, &ft, &swapped);
    r.roster = Some("S\nT\n");
    let e = bind_now(&ns(r), &no_sites()).unwrap_err();
    assert!(matches!(e, IdentityError::Transposed { .. }), "{e}");
}

#[test]
fn a_sketched_anchor_in_a_run_without_sites_file_is_still_not_checked() {
    // The anchor was bound with the sites file; this run has none.
    let g = Genome::new("no-sites-later");
    anchor(&g, "S", "S");
    let vcf = vcf_header("S");
    let fv = g.input("s2.vcf", &format!("{vcf}later"));
    let o = bind_now(&ns(req(&g, "S", Role::Gvcf, &fv, &vcf)), &no_sites()).unwrap();
    assert_eq!(
        o.status,
        Status::NotChecked,
        "never verified, never single source"
    );
    assert!(
        o.notices
            .iter()
            .any(|n| n.contains("the run has no somalier sites file"))
    );
}

/// The pairing rule found the anchor's sketch on another panel.
fn on_another_panel(c: &bind::Compare) -> bool {
    matches!(c.pairing, genotype::Pairing::Cannot(Unsure::Panel(_)))
}

/// Unsketched as the pairing rule says: an anchor with no sketch, in a run
/// that has the sites file.
fn unsketched(e: &IdentityError) -> bool {
    matches!(
        e,
        IdentityError::Unverified {
            why: Unsure::Unsketched(_),
            ..
        }
    )
}

#[test]
fn an_anchor_bound_without_sites_file_is_never_paired_unchecked() {
    let g = Genome::new("unsketched-anchor");
    let bam = bam_header(&["S"]);
    let fb = g.input("s.bam", &bam);
    bind_now(&ns(req(&g, "S", Role::Bam, &fb, &bam)), &no_sites()).unwrap();
    // This run has the sites file, but the anchor has no sketch: the
    // pairing is refused, and nothing is bound.
    let vcf = vcf_header("S");
    let fv = g.input("s.vcf", &vcf);
    let e = bind_now(
        &req(&g, "S", Role::Vcf, &fv, &vcf),
        &ev(Some(g.sketch("v.somalier")), &[]),
    )
    .unwrap_err();
    assert!(unsketched(&e), "{e}");
    assert!(
        e.to_string()
            .contains("Give the first input of a samplesheet row again on its row in this run"),
        "{e}"
    );
    assert_eq!(Binding::load(&g.dir, "S").unwrap().inputs.len(), 1);
    // Under the override it is kept, as inconclusive, never verified.
    let o = bind_now(
        &allow(req(&g, "S", Role::Vcf, &fv, &vcf), true),
        &ev(Some(g.sketch("v.somalier")), &[]),
    )
    .unwrap();
    assert_eq!(o.status, Status::InconclusiveOverride);
    // The anchor's own file again: sketched, and the VCF is compared with it.
    let p = bind::plan(&req(&g, "S", Role::Bam, &fb, &bam)).unwrap();
    assert!(!p.already && p.first && p.wants_sketch(), "{p:?}");
    bind_now(
        &req(&g, "S", Role::Bam, &fb, &bam),
        &ev(Some(g.sketch("b.somalier")), &[]),
    )
    .unwrap();
    let p = bind::plan(&req(&g, "S", Role::Vcf, &fv, &vcf)).unwrap();
    assert!(!p.already && p.compare[0].runs(), "{p:?}");
    let o = bind_now(
        &req(&g, "S", Role::Vcf, &fv, &vcf),
        &ev(Some(g.sketch("v.somalier")), &[("S", "same.pairs.tsv")]),
    )
    .unwrap();
    assert_eq!(o.status, Status::Verified);
}

#[test]
fn with_a_sites_file_a_missing_comparison_is_an_error_not_a_pass() {
    let g = Genome::new("missing-pairs");
    anchor(&g, "S", "S");
    let vcf = vcf_header("S");
    let fv = g.input("s2.vcf", &format!("{vcf}x"));
    let e = bind_now(
        &req(&g, "S", Role::Gvcf, &fv, &vcf),
        &ev(Some(g.sketch("v.somalier")), &[]),
    )
    .unwrap_err();
    assert!(e.to_string().contains("no somalier comparison"), "{e}");
}

#[test]
fn the_status_words_never_read_alike() {
    // verified, not checked and the override each have their own head
    // word, and a caveat never reads as verified.
    let heads: Vec<&str> = Status::ALL
        .iter()
        .map(|s| s.words().split(':').next().unwrap())
        .collect();
    assert_eq!(
        heads,
        [
            "verified",
            "one input",
            "NOT CHECKED",
            "INCONCLUSIVE, accepted under the override"
        ]
    );
    for s in Status::ALL {
        assert_eq!(Status::parse(s.as_str()), Some(s));
        if s.caveat() {
            assert!(!s.words().to_lowercase().starts_with("verified"), "{s:?}");
        }
    }
    assert!(Status::NotChecked.caveat() && Status::InconclusiveOverride.caveat());
    assert!(!Status::Verified.caveat() && !Status::SingleSource.caveat());
}

// --- shared vendor labels -----------------------------------------------------

#[test]
fn two_people_with_the_same_vendor_label_are_both_accepted() {
    // A and B came from one vendor, which stamps every kit "sample1".
    let g = Genome::new("shared-two-people");
    anchor(&g, "A", "sample1");
    let h = vcf_header("sample1");
    let f = g.input("b.vcf", &format!("{h} B's own file"));
    let p = bind::plan(&req(&g, "B", Role::Vcf, &f, &h)).unwrap();
    assert_eq!(p.verdict, Verdict::Shared(vec!["A".into()]));
    assert!(p.first && p.wants_sketch());
    assert_eq!(p.compare.len(), 1);
    assert!(!p.compare[0].own && p.compare[0].with == "A");
    let o = bind_now(
        &req(&g, "B", Role::Vcf, &f, &h),
        &ev(
            Some(g.sketch("b.somalier")),
            &[("A", "unrelated.pairs.tsv")],
        ),
    )
    .unwrap();
    assert_eq!(o.status, Status::SingleSource);
    assert!(
        o.notices[0].contains(
            "the file's label is also a label of a sample bound in an earlier run, which carries the same label; the genotypes show two people"
        ),
        "{:?}",
        o.notices
    );
    let b = Binding::load(&g.dir, "B").unwrap();
    assert!(b.settled[0].how == "different" && b.anchor == Some(0));
    // A relative with the same vendor label is a different person too.
    let g2 = Genome::new("shared-relative");
    anchor(&g2, "A", "sample1");
    let f2 = g2.input("b.vcf", &format!("{h} B"));
    assert!(
        bind_now(
            &req(&g2, "B", Role::Vcf, &f2, &h),
            &ev(Some(g2.sketch("b.somalier")), &[("A", "parent.pairs.tsv")])
        )
        .is_ok()
    );
}

#[test]
fn a_shared_label_on_the_same_person_as_the_other_sample_is_refused() {
    let g = Genome::new("shared-same-person");
    anchor(&g, "A", "sample1");
    let h = vcf_header("sample1");
    let f = g.input("b.vcf", &format!("{h} A's file again"));
    let e = bind_now(
        &req(&g, "B", Role::Vcf, &f, &h),
        &ev(Some(g.sketch("b.somalier")), &[("A", "same.pairs.tsv")]),
    )
    .unwrap_err();
    assert!(matches!(e, IdentityError::SameAsOther { .. }));
    assert!(
        e.to_string()
            .contains("is the same person as a sample bound in an earlier run (relatedness 0.98 over 6,412 sites)"),
        "{e}"
    );
    // Cannot tell: refused unless overridden (question 1).
    let e = bind_now(
        &req(&g, "B", Role::Vcf, &f, &h),
        &ev(Some(g.sketch("b.somalier")), &[("A", "few-hets.pairs.tsv")]),
    )
    .unwrap_err();
    assert!(
        matches!(
            e,
            IdentityError::Unverified {
                why: Unsure::Hets(300),
                ..
            }
        ),
        "{e}"
    );
    assert!(!record::dir(&g.dir, "B").join("binding.json").exists());
}

#[test]
fn a_roster_collision_is_refused_even_with_genotypes_that_differ() {
    // Only a label of another sample is settled by genotypes; another row's
    // declared name in this run is a transposition, whatever the pairs say.
    let g = Genome::new("declared-collision");
    anchor(&g, "A", "sample1");
    let h = vcf_header("A");
    let f = g.input("b.vcf", &h);
    let mut r = req(&g, "B", Role::Vcf, &f, &h);
    r.roster = Some("A\nB\n");
    let e = bind_now(
        &r,
        &ev(
            Some(g.sketch("b.somalier")),
            &[("A", "unrelated.pairs.tsv")],
        ),
    )
    .unwrap_err();
    assert!(matches!(e, IdentityError::Transposed { .. }), "{e}");
}

// --- the metric per pair type ------------------------------------------------

#[test]
fn each_pair_type_gets_the_comparison_its_inputs_support() {
    let g = Genome::new("methods");
    let bam = bam_header(&["S"]);
    let fb = g.input("s.bam", &bam);
    bind_now(
        &req(&g, "S", Role::Bam, &fb, &bam),
        &ev(Some(g.sketch("s.somalier")), &[]),
    )
    .unwrap();
    let method = |role: Role, header: &str| {
        let f = g.input("n", &format!("{header}{role:?}"));
        let p = bind::plan(&req(&g, "S", role, &f, header)).unwrap();
        (p.kind, p.compare[0].method)
    };
    // BAM against BAM or gVCF: relate as it is.
    assert_eq!(method(Role::Bam, &bam), (Kind::Dense, Method::Plain));
    assert_eq!(
        method(Role::Gvcf, &vcf_header("S")),
        (Kind::Dense, Method::Plain)
    );
    // A variants-only VCF: relate as it is too, without --unknown, so only
    // the sites both inputs called count.
    assert_eq!(
        method(Role::Vcf, &vcf_header("S")),
        (Kind::Vcf, Method::Plain)
    );
    // A chip VCF: no comparison.
    let chip = "##fileformat=VCFv4.2\n##source=OwnGenome-chip-to-vcf\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n";
    assert_eq!(method(Role::Vcf, chip), (Kind::Chip, Method::Cannot));
    // Paired with the BAM, a chip cannot be settled: refused unless overridden.
    let fc = g.input("chip.vcf", chip);
    let p = bind::plan(&req(&g, "S", Role::Vcf, &fc, chip)).unwrap();
    assert!(!p.wants_sketch(), "nothing to relate");
    let e = bind_now(&req(&g, "S", Role::Vcf, &fc, chip), &ev(None, &[])).unwrap_err();
    assert!(
        matches!(
            e,
            IdentityError::Unverified {
                why: Unsure::Sparse,
                ..
            }
        ),
        "{e}"
    );
    assert!(
        e.to_string()
            .contains("a chip VCF (chip-to-vcf's output) leaves out every site not on the array"),
        "{e}"
    );
    // Two VCFs are compared at the sites both called, with the same cutoffs.
    let g2 = Genome::new("methods-vcf");
    anchor(&g2, "V", "V");
    let f2 = g2.input("v2.vcf", "other file");
    let p = bind::plan(&req(&g2, "V", Role::Vcf, &f2, &vcf_header("V"))).unwrap();
    assert_eq!(p.compare[0].method, Method::Plain);
}

#[test]
fn two_chips_sharing_a_placeholder_share_it_without_a_comparison() {
    let g = Genome::new("chips");
    let chip = |s: &str| {
        format!(
            "##fileformat=VCFv4.2\n##source=OwnGenome-chip-to-vcf\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{s}\n"
        )
    };
    let h = chip("sample1");
    let fa = g.input("a.vcf", &format!("{h}a"));
    bind_now(
        &req(&g, "A", Role::Vcf, &fa, &h),
        &ev(Some(g.sketch("a.somalier")), &[]),
    )
    .unwrap();
    let fb = g.input("b.vcf", &format!("{h}b"));
    let o = bind_now(
        &req(&g, "B", Role::Vcf, &fb, &h),
        &ev(Some(g.sketch("b.somalier")), &[]),
    )
    .unwrap();
    assert!(o.notices[0].contains("both are chips"), "{:?}", o.notices);
    // Nothing was compared: the shared placeholder never reads as verified.
    assert_eq!(o.status, Status::SingleSource);
    assert_eq!(Binding::load(&g.dir, "B").unwrap().settled[0].how, "chips");
    // A genome VCF under a chip's placeholder cannot be settled.
    let fc = g.input("c.vcf", "c");
    let e = bind_now(
        &req(&g, "C", Role::Vcf, &fc, &vcf_header("sample1")),
        &ev(Some(g.sketch("c.somalier")), &[]),
    )
    .unwrap_err();
    assert!(
        matches!(
            e,
            IdentityError::Unverified {
                why: Unsure::Sparse,
                ..
            }
        ),
        "{e}"
    );
}

// --- the record and its stamps -------------------------------------------------

#[test]
fn a_bound_input_with_the_same_stamp_needs_nothing_and_a_changed_one_is_bound_again() {
    let g = Genome::new("stamps");
    let h = vcf_header("KIT1");
    let f = g.input("s.vcf", &format!("{h}chr1\t1\n"));
    bind_now(
        &req(&g, "S", Role::Vcf, &f, &h),
        &ev(Some(g.sketch("s.somalier")), &[]),
    )
    .unwrap();
    let p = bind::plan(&req(&g, "S", Role::Vcf, &f, &h)).unwrap();
    assert!(p.already && !p.wants_sketch() && p.compare.is_empty());
    let o = bind_now(&req(&g, "S", Role::Vcf, &f, &h), &ev(None, &[])).unwrap();
    assert_eq!(o.verdict, Verdict::KnownAlias);
    assert_eq!(Binding::load(&g.dir, "S").unwrap().inputs.len(), 1);
    // The file was replaced: another size, so it is bound again and compared.
    fs::write(&f, format!("{h}chr1\t1\nchr1\t2\n")).unwrap();
    let p = bind::plan(&req(&g, "S", Role::Vcf, &f, &h)).unwrap();
    assert!(!p.already && p.compare.len() == 1 && p.compare[0].own);
    // The same size with another header is bound again too.
    let g2 = Genome::new("stamps-header");
    let f2 = g2.input("s.vcf", &format!("{}chr1\t1\n", vcf_header("KIT1")));
    bind_now(
        &req(&g2, "S", Role::Vcf, &f2, &vcf_header("KIT1")),
        &ev(None, &[]),
    )
    .unwrap();
    fs::write(&f2, format!("{}chr1\t1\n", vcf_header("KIT2"))).unwrap();
    assert!(
        !bind::plan(&req(&g2, "S", Role::Vcf, &f2, &vcf_header("KIT2")))
            .unwrap()
            .already
    );
}

#[test]
fn the_record_round_trips_keeps_its_sketch_privately_and_holds_no_genotype() {
    let g = Genome::new("record");
    let h = bam_header(&["KIT1"]);
    let f = g.input("s.bam", &h);
    bind_now(
        &req(&g, "S", Role::Bam, &f, &h),
        &ev(Some(g.sketch("s.somalier")), &[]),
    )
    .unwrap();
    let b = Binding::load(&g.dir, "S").unwrap();
    assert_eq!(
        Binding::from_json(&b.to_json().to_string(), "S").unwrap(),
        b
    );
    let name = b.inputs[0].sketch.clone().unwrap();
    assert!(
        name.starts_with("bam-") && name.ends_with(".somalier"),
        "{name}"
    );
    let kept = record::dir(&g.dir, "S").join(&name);
    assert_eq!(
        fs::read(kept).unwrap(),
        fs::read(g.dir.join("work/s.somalier")).unwrap()
    );
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        for d in [g.dir.join(PRIVATE_DIR), record::dir(&g.dir, "S")] {
            let mode = fs::metadata(&d).unwrap().permissions().mode();
            assert_eq!(
                mode & 0o077,
                0,
                "{} is open to others: {mode:o}",
                d.display()
            );
        }
    }
    let text = fs::read_to_string(record::dir(&g.dir, "S").join("binding.json")).unwrap();
    for key in [
        "\"declared\"",
        "\"aliases\"",
        "\"anchor\"",
        "\"inputs\"",
        "\"header_sha256\"",
    ] {
        assert!(text.contains(key), "{key} missing: {text}");
    }
    for word in ["GT", "0/1", "1/1", "genotype"] {
        assert!(!text.contains(word), "the record holds '{word}': {text}");
    }
}

// --- messages ------------------------------------------------------------------

#[test]
fn no_message_names_a_sketch_the_private_folder_or_a_genotype() {
    let g = Genome::new("messages");
    anchor(&g, "A", "sample1");
    anchor(&g, "S", "S");
    let mut messages = Vec::new();
    let vcf = vcf_header("S");
    let fv = g.input("s2.vcf", "other");
    for (pairs, allow_it) in [
        ("unrelated.pairs.tsv", false),
        ("parent.pairs.tsv", false),
        ("few-hets.pairs.tsv", false),
        ("thin.pairs.tsv", false),
        ("few-hets.pairs.tsv", true),
    ] {
        let yes = allow_it;
        let e = ev(Some(g.sketch("n.somalier")), &[("S", pairs)]);
        match bind_now(&allow(req(&g, "S", Role::Vcf, &fv, &vcf), yes), &e) {
            Ok(o) => messages.extend(o.notices),
            Err(e) => messages.push(e.to_string()),
        }
    }
    let shared = vcf_header("sample1");
    let fb = g.input("b.vcf", "b");
    for pairs in ["same.pairs.tsv", "unrelated.pairs.tsv"] {
        match bind_now(
            &req(&g, "B", Role::Vcf, &fb, &shared),
            &ev(Some(g.sketch("b.somalier")), &[("A", pairs)]),
        ) {
            Ok(o) => messages.extend(o.notices),
            Err(e) => messages.push(e.to_string()),
        }
    }
    let fn_ = g.input("n.bam", "n");
    let _ = bind_now(
        &req(&g, "N", Role::Bam, &fn_, &bam_header(&["X", "Y"])),
        &ev(None, &[]),
    )
    .map_err(|e| messages.push(e.to_string()));
    let fw = g.input("w.vcf", "w");
    if let Ok(o) = bind_now(&ns(req(&g, "S", Role::Vcf, &fw, &vcf)), &no_sites()) {
        messages.extend(o.notices);
    }
    assert!(messages.len() >= 8, "{messages:?}");
    for m in &messages {
        for bad in [".somalier", PRIVATE_DIR, "0/1", "1/1", "GT:"] {
            assert!(!m.contains(bad), "a message names '{bad}': {m}");
        }
    }
}

// --- reuse: the bytes, the panel and the run's policy -------------------------

#[test]
fn a_saved_alias_does_not_beat_a_row_of_this_run() {
    let g = Genome::new("alias-then-row");
    // Run 1 lists A alone: A's input labelled 'B' is kept as A's alias.
    let h = vcf_header("B");
    let f = g.input("a.vcf", &h);
    let o = bind_now(
        &req(&g, "A", Role::Vcf, &f, &h),
        &ev(Some(g.sketch("a.somalier")), &[]),
    )
    .unwrap();
    assert_eq!(o.verdict, Verdict::NewAlias);
    // Run 2 lists A and B: the same file under A names another row.
    let mut r = req(&g, "A", Role::Vcf, &f, &h);
    r.roster = Some("A\nB\n");
    let e = bind::plan(&r).unwrap_err();
    assert!(
        matches!(
            e,
            IdentityError::Transposed {
                other: og_identity::Other::Row(_),
                ..
            }
        ),
        "{e}"
    );
    assert!(bind_now(&r, &ev(None, &[])).is_err());
}

#[test]
fn a_file_with_the_same_header_and_size_but_other_genotypes_is_bound_again() {
    let g = Genome::new("same-size");
    let h = vcf_header("S");
    let f = g.input(
        "s.vcf",
        &format!("{h}chr1\t10\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n"),
    );
    bind_now(
        &req(&g, "S", Role::Vcf, &f, &h),
        &ev(Some(g.sketch("s.somalier")), &[]),
    )
    .unwrap();
    assert!(
        bind::plan(&req(&g, "S", Role::Vcf, &f, &h))
            .unwrap()
            .already
    );
    // Replaced in place by another person's file of the same length.
    fs::write(&f, format!("{h}chr1\t10\t.\tA\tG\t50\tPASS\t.\tGT\t1/1\n")).unwrap();
    let p = bind::plan(&req(&g, "S", Role::Vcf, &f, &h)).unwrap();
    assert!(!p.already && !p.first, "{p:?}");
    assert!(p.compare[0].own && p.compare[0].runs());
    let e = bind_now(
        &req(&g, "S", Role::Vcf, &f, &h),
        &ev(
            Some(g.sketch("s2.somalier")),
            &[("S", "unrelated.pairs.tsv")],
        ),
    )
    .unwrap_err();
    assert!(matches!(e, IdentityError::NotOnePerson { .. }), "{e}");
}

#[test]
fn a_pairing_bound_without_sites_is_checked_once_the_run_has_them() {
    let g = Genome::new("sites-later");
    let bam = bam_header(&["S"]);
    let fb = g.input("s.bam", &bam);
    let vcf = vcf_header("S");
    let fv = g.input("s.vcf", &vcf);
    bind_now(&ns(req(&g, "S", Role::Bam, &fb, &bam)), &no_sites()).unwrap();
    let o = bind_now(&ns(req(&g, "S", Role::Vcf, &fv, &vcf)), &no_sites()).unwrap();
    assert_eq!(o.status, Status::NotChecked);
    // The same files in a run without sites: nothing more to do.
    assert!(
        bind::plan(&ns(req(&g, "S", Role::Bam, &fb, &bam)))
            .unwrap()
            .already
    );
    // With the sites file the BAM is sketched as the anchor again ...
    let p = bind::plan(&req(&g, "S", Role::Bam, &fb, &bam)).unwrap();
    assert!(!p.already && p.first && p.wants_sketch(), "{p:?}");
    let o = bind_now(
        &req(&g, "S", Role::Bam, &fb, &bam),
        &ev(Some(g.sketch("b.somalier")), &[]),
    )
    .unwrap();
    assert!(
        o.notices.iter().any(|n| n.contains("is bound again")),
        "{:?}",
        o.notices
    );
    // ... and the VCF is compared with it.
    let p = bind::plan(&req(&g, "S", Role::Vcf, &fv, &vcf)).unwrap();
    assert!(!p.already && !p.first && p.compare[0].runs(), "{p:?}");
    let o = bind_now(
        &req(&g, "S", Role::Vcf, &fv, &vcf),
        &ev(Some(g.sketch("v.somalier")), &[("S", "same.pairs.tsv")]),
    )
    .unwrap();
    assert_eq!(o.status, Status::Verified);
    let b = Binding::load(&g.dir, "S").unwrap();
    assert_eq!(b.inputs.len(), 2);
    assert_eq!(b.anchor_input().unwrap().role, "bam");
}

#[test]
fn a_pairing_kept_under_the_override_is_checked_again_without_it() {
    let g = Genome::new("override-gone");
    anchor(&g, "S", "S");
    let vcf = vcf_header("S");
    let fv = g.input("s2.vcf", &format!("{vcf}more"));
    let e = ev(Some(g.sketch("t.somalier")), &[("S", "few-hets.pairs.tsv")]);
    bind_now(&allow(req(&g, "S", Role::Gvcf, &fv, &vcf), true), &e).unwrap();
    assert!(
        bind::plan(&allow(req(&g, "S", Role::Gvcf, &fv, &vcf), true))
            .unwrap()
            .already
    );
    // Without the override the same file is compared again, and refused.
    let p = bind::plan(&req(&g, "S", Role::Gvcf, &fv, &vcf)).unwrap();
    assert!(!p.already);
    let err = bind_now(&req(&g, "S", Role::Gvcf, &fv, &vcf), &e).unwrap_err();
    assert!(matches!(err, IdentityError::Unverified { .. }), "{err}");
}

#[test]
fn an_anchor_sketched_on_another_panel_cannot_settle_anything() {
    let g = Genome::new("panel");
    let h = vcf_header("S");
    let fa = g.input("a.vcf", &h);
    bind_now(
        &req(&g, "S", Role::Vcf, &fa, &h),
        &ev(Some(g.sketch("a.somalier")), &[]),
    )
    .unwrap();
    fn other<'a>(r: Request<'a>, g: &'a Genome) -> Request<'a> {
        on_panel(r, g, 1)
    }
    // A new input on another panel: nothing to relate, so it is refused as
    // inconclusive, or kept under the override.
    let fv = g.input("b.vcf", &format!("{h}b"));
    let p = bind::plan(&other(req(&g, "S", Role::Gvcf, &fv, &h), &g)).unwrap();
    assert!(on_another_panel(&p.compare[0]) && !p.compare[0].runs());
    let e = bind_now(
        &other(req(&g, "S", Role::Gvcf, &fv, &h), &g),
        &ev(None, &[]),
    )
    .unwrap_err();
    assert!(
        matches!(
            e,
            IdentityError::Unverified {
                why: Unsure::Panel(_),
                ..
            }
        ),
        "{e}"
    );
    assert!(e.to_string().contains("another somalier sites file"), "{e}");
    // The anchor's own file again: sketched on this panel.
    let p = bind::plan(&other(req(&g, "S", Role::Vcf, &fa, &h), &g)).unwrap();
    assert!(!p.already && p.first && p.wants_sketch(), "{p:?}");
    bind_now(
        &other(req(&g, "S", Role::Vcf, &fa, &h), &g),
        &ev(Some(g.sketch("a2.somalier")), &[]),
    )
    .unwrap();
    let b = Binding::load(&g.dir, "S").unwrap();
    assert_eq!(
        b.anchor_input().unwrap().panel.as_deref(),
        Some(g.panel(1).as_str())
    );
    let p = bind::plan(&other(req(&g, "S", Role::Gvcf, &fv, &h), &g)).unwrap();
    assert!(p.compare[0].runs());
}

#[test]
fn a_first_input_compared_with_an_unsketched_holder_is_refused_unless_overridden() {
    let g = Genome::new("first-unsketched-holder");
    // A's anchor, labelled kit1, was bound without the sites file.
    let ha = vcf_header("kit1");
    let fa = g.input("a.vcf", &ha);
    bind_now(&ns(req(&g, "A", Role::Vcf, &fa, &ha)), &no_sites()).unwrap();
    // B's first input carries kit1 too, in a run with the sites file.
    let fb = g.input("b.vcf", &format!("{ha}b"));
    let e = bind_now(
        &req(&g, "B", Role::Vcf, &fb, &ha),
        &ev(Some(g.sketch("b.somalier")), &[]),
    )
    .unwrap_err();
    assert!(unsketched(&e), "{e}");
    assert!(
        Binding::load(&g.dir, "B").is_err()
            || Binding::load(&g.dir, "B").unwrap().inputs.is_empty()
    );
    let o = bind_now(
        &allow(req(&g, "B", Role::Vcf, &fb, &ha), true),
        &ev(Some(g.sketch("b.somalier")), &[]),
    )
    .unwrap();
    assert_eq!(o.status, Status::InconclusiveOverride, "{:?}", o.notices);
    let b = Binding::load(&g.dir, "B").unwrap();
    assert_eq!(b.inputs[0].verdict, "unverified-override");
    assert!(b.anchor_input().unwrap().sketch.is_some());
    // A's file bound again with the sites file: sketched, and compared with
    // B, which holds kit1 too; then B is compared with A.
    bind_now(
        &req(&g, "A", Role::Vcf, &fa, &ha),
        &ev(
            Some(g.sketch("a.somalier")),
            &[("B", "unrelated.pairs.tsv")],
        ),
    )
    .unwrap();
    let p = bind::plan(&req(&g, "B", Role::Vcf, &fb, &ha)).unwrap();
    assert!(
        !p.already && p.compare.iter().any(|c| c.with == "A" && c.runs()),
        "{p:?}"
    );
}

#[test]
fn a_bind_with_no_attempt_after_an_attempt_makes_every_input_current_on_disk() {
    let g = Genome::new("attempt-cleared");
    fn at<'a>(mut r: Request<'a>, id: Option<&'a str>) -> Request<'a> {
        r.attempt = id;
        r
    }
    let hy = vcf_header("S");
    let fy = g.input("y.vcf", &hy);
    let hx = vcf_header("kitX");
    let fx = g.input("x.vcf", &hx);
    // Attempt 1 binds both; attempt 2 stages only Y, so kitX is not current.
    bind_now(
        &at(req(&g, "S", Role::Vcf, &fy, &hy), Some("a1")),
        &ev(Some(g.sketch("y.somalier")), &[]),
    )
    .unwrap();
    bind_now(
        &at(req(&g, "S", Role::Gvcf, &fx, &hx), Some("a1")),
        &ev(Some(g.sketch("x.somalier")), &[("S", "same.pairs.tsv")]),
    )
    .unwrap();
    let held = |g: &Genome| {
        evidence::labels(&Binding::load(&g.dir, "S").unwrap())
            .observed
            .into_iter()
            .collect::<Vec<_>>()
    };
    assert!(held(&g).contains(&"kitX".to_string()));
    let o = bind_now(
        &at(req(&g, "S", Role::Vcf, &fy, &hy), Some("a2")),
        &ev(Some(g.sketch("y.somalier")), &[]),
    )
    .unwrap();
    assert!(!held(&g).contains(&"kitX".to_string()), "{:?}", o.notices);
    // Y again, unchanged, by a caller that names no attempt (a step
    // script): every input is current again, and the record on disk says
    // so, so the next check sees kitX.
    let p = bind::plan(&req(&g, "S", Role::Vcf, &fy, &hy)).unwrap();
    assert!(p.already, "{p:?}");
    bind_now(&req(&g, "S", Role::Vcf, &fy, &hy), &ev(None, &[])).unwrap();
    assert!(Binding::load(&g.dir, "S").unwrap().attempt.is_none());
    assert!(held(&g).contains(&"kitX".to_string()));
}

// --- two people need a mismatch both inputs called --------------------------

#[test]
fn one_person_with_reciprocal_dropout_is_one_person_to_the_binding() {
    // A's and B's files carry one vendor label and are one person, each
    // missing calls the other has. relate runs without --unknown, so an
    // absent call is never read as hom-ref: the 1,400 sites both files
    // called agree, and one person under two samples is refused.
    let g = Genome::new("dropout-shared");
    anchor(&g, "A", "sample1");
    let h = vcf_header("sample1");
    let f = g.input("b.vcf", &format!("{h} A's file with other gaps"));
    let r = req(&g, "B", Role::Vcf, &f, &h);
    assert_eq!(bind::plan(&r).unwrap().compare[0].method, Method::Plain);
    let e = bind_now(
        &r,
        &ev(
            Some(g.sketch("b.somalier")),
            &[("A", "dropout.joint.pairs.tsv")],
        ),
    )
    .unwrap_err();
    assert!(matches!(e, IdentityError::SameAsOther { .. }), "{e}");
    assert!(!record::dir(&g.dir, "B").join("binding.json").exists());
    // Two people on the same partly covered files: the sites both called
    // differ, so both rows keep the label.
    let o = bind_now(
        &r,
        &ev(
            Some(g.sketch("b.somalier")),
            &[("A", "distinct.joint.pairs.tsv")],
        ),
    )
    .unwrap();
    assert!(
        o.notices[0].contains("the genotypes show two people"),
        "{:?}",
        o.notices
    );
}

#[test]
fn reciprocal_dropout_against_the_samples_own_anchor_is_the_same_person() {
    // The sample's own second file, with the same dropout: compared at the
    // sites both called, it is the same person and is verified.
    let g = Genome::new("dropout-own");
    anchor(&g, "S", "S");
    let h = vcf_header("S");
    let f = g.input("s2.vcf", &format!("{h} other gaps"));
    let o = bind_now(
        &req(&g, "S", Role::Vcf, &f, &h),
        &ev(
            Some(g.sketch("s2.somalier")),
            &[("S", "dropout.joint.pairs.tsv")],
        ),
    )
    .unwrap();
    assert_eq!(o.status, Status::Verified);
    // Another person's file: refused as another person.
    let f2 = g.input("s3.vcf", &format!("{h} someone else"));
    let e = bind_now(
        &req(&g, "S", Role::Vcf, &f2, &h),
        &ev(
            Some(g.sketch("s3.somalier")),
            &[("S", "distinct.joint.pairs.tsv")],
        ),
    )
    .unwrap_err();
    assert!(matches!(e, IdentityError::NotOnePerson { .. }), "{e}");
}

// --- evidence tied to what plan read ----------------------------------------

#[test]
fn a_same_label_file_replaced_between_plan_and_bind_is_refused() {
    let g = Genome::new("token-input");
    anchor(&g, "S", "S");
    let h = vcf_header("S");
    let f = g.input("s2.vcf", &format!("{h}chr1\t1\t0/1\n"));
    let r = req(&g, "S", Role::Vcf, &f, &h);
    let token = bind::plan(&r).unwrap().token;
    // somalier read the sample's own file and found one person; another
    // person's file, with the same label and size, then took its place.
    fs::write(&f, format!("{h}chr1\t1\t1/1\n")).unwrap();
    let mut e = ev(Some(g.sketch("s2.somalier")), &[("S", "same.pairs.tsv")]);
    e.token = token.clone();
    let err = bind::bind(&r, &e).unwrap_err();
    assert!(matches!(err, IdentityError::Changed { .. }), "{err}");
    assert!(
        err.to_string()
            .contains("changed while it was being checked; nothing was bound. Run the step again."),
        "{err}"
    );
    assert_eq!(Binding::load(&g.dir, "S").unwrap().inputs.len(), 1);
    // Left alone, the file is bound with the plan's token.
    fs::write(&f, format!("{h}chr1\t1\t0/1\n")).unwrap();
    made_under(&bind::plan(&r).unwrap(), &mut e);
    assert_eq!(e.token, token);
    assert_eq!(bind::bind(&r, &e).unwrap().status, Status::Verified);
    // No token, no binding.
    let f3 = g.input("s3.vcf", &format!("{h}chr1\t1\t0/1\nx\n"));
    let r3 = req(&g, "S", Role::Vcf, &f3, &h);
    let mut e3 = ev(Some(g.sketch("s3.somalier")), &[("S", "same.pairs.tsv")]);
    e3.token = String::new();
    assert!(matches!(
        bind::bind(&r3, &e3),
        Err(IdentityError::Changed { .. })
    ));
}

#[test]
fn an_anchor_or_sites_file_changed_between_plan_and_bind_is_refused() {
    let g = Genome::new("token-anchor");
    anchor(&g, "S", "S");
    let h = vcf_header("S");
    let f = g.input("s2.vcf", &format!("{h}more"));
    let r = req(&g, "S", Role::Vcf, &f, &h);
    let p = bind::plan(&r).unwrap();
    let mut e = ev(Some(g.sketch("s2.somalier")), &[("S", "same.pairs.tsv")]);
    made_under(&p, &mut e);
    // The anchor was sketched again by another run: the pairs table was
    // made from the old sketch.
    let kept = p.compare[0].sketch.clone().unwrap();
    let before = fs::read(&kept).unwrap();
    fs::write(&kept, b"another sketch").unwrap();
    assert!(matches!(
        bind::bind(&r, &e),
        Err(IdentityError::Changed { .. })
    ));
    fs::write(&kept, &before).unwrap();
    // The anchor's record now names another file.
    let mut b = Binding::load(&g.dir, "S").unwrap();
    let was = b.inputs[0].clone();
    b.inputs[0].content_sha256 = "f".repeat(64);
    b.inputs[0].evidence = Some("f".repeat(64));
    b.save(&g.dir).unwrap();
    assert!(matches!(
        bind::bind(&r, &e),
        Err(IdentityError::Changed { .. })
    ));
    b.inputs[0] = was;
    b.save(&g.dir).unwrap();
    // The run's sites file changed: bind reads another panel.
    let r2 = on_panel(r.clone(), &g, 1);
    assert!(matches!(
        bind::bind(&r2, &e),
        Err(IdentityError::Changed { .. })
    ));
    // Nothing changed: bound.
    assert_eq!(bind::bind(&r, &e).unwrap().status, Status::Verified);
}

// --- a shared label kept without a comparison is compared later -------------

/// B's first input carries A's label, bound in a run without the sites file.
fn shared_without_sites(tag: &str) -> (Genome, PathBuf, String) {
    let g = Genome::new(tag);
    anchor(&g, "A", "sample1");
    let h = vcf_header("sample1");
    let f = g.input("b.vcf", &format!("{h} B's kit"));
    let o = bind_now(&ns(req(&g, "B", Role::Vcf, &f, &h)), &no_sites()).unwrap();
    assert_eq!(o.status, Status::NotChecked);
    let b = Binding::load(&g.dir, "B").unwrap();
    assert!(evidence::labels(&b).observed.contains("sample1") && b.settled.is_empty());
    (g, f, h)
}

#[test]
fn a_label_shared_without_sites_is_refused_once_the_run_shows_one_person() {
    let (g, f, h) = shared_without_sites("shared-later-one");
    // The run now has the sites file: B's input is bound again, and its
    // label, now B's alias, is still compared with A's anchor.
    let r = req(&g, "B", Role::Vcf, &f, &h);
    let p = bind::plan(&r).unwrap();
    assert_eq!(p.verdict, Verdict::Shared(vec!["A".into()]), "{p:?}");
    assert!(
        p.compare
            .iter()
            .any(|c| !c.own && c.with == "A" && c.runs())
    );
    let e = bind_now(
        &r,
        &ev(Some(g.sketch("b.somalier")), &[("A", "same.pairs.tsv")]),
    )
    .unwrap_err();
    assert!(matches!(e, IdentityError::SameAsOther { .. }), "{e}");
    // The same under the override: a pairing kept under it settles nothing,
    // so a run without it compares again.
    let (g, f, h) = shared_without_sites("shared-override-one");
    let unsure = ev(Some(g.sketch("b.somalier")), &[("A", "few-hets.pairs.tsv")]);
    bind_now(&allow(req(&g, "B", Role::Vcf, &f, &h), true), &unsure).unwrap();
    assert!(Binding::load(&g.dir, "B").unwrap().settled.is_empty());
    let r = req(&g, "B", Role::Vcf, &f, &h);
    assert_eq!(
        bind::plan(&r).unwrap().verdict,
        Verdict::Shared(vec!["A".into()])
    );
    let e = bind_now(
        &r,
        &ev(Some(g.sketch("b.somalier")), &[("A", "same.pairs.tsv")]),
    )
    .unwrap_err();
    assert!(matches!(e, IdentityError::SameAsOther { .. }), "{e}");
}

#[test]
fn a_label_shared_without_sites_is_settled_once_the_run_shows_two_people() {
    let (g, f, h) = shared_without_sites("shared-later-two");
    let r = req(&g, "B", Role::Vcf, &f, &h);
    let o = bind_now(
        &r,
        &ev(
            Some(g.sketch("b.somalier")),
            &[("A", "unrelated.pairs.tsv")],
        ),
    )
    .unwrap();
    assert_eq!(o.status, Status::SingleSource);
    let b = Binding::load(&g.dir, "B").unwrap();
    let s = &b.settled;
    assert_eq!(
        (s.len(), s[0].with.as_str(), s[0].how.as_str()),
        (1, "A", "different")
    );
    // The same file again: settled, nothing to compare.
    let p = bind::plan(&r).unwrap();
    assert!(p.already && p.compare.is_empty(), "{p:?}");
    // A's anchor is another file now: the settlement no longer stands.
    replace_anchor(&g, "A");
    let p = bind::plan(&r).unwrap();
    assert_eq!(p.verdict, Verdict::Shared(vec!["A".into()]));
}

#[test]
fn a_settlement_covers_only_the_input_it_was_made_for() {
    // rv41: B's first KIT file was settled against A. B's next file under
    // the label is another file: it is compared with A too, not passed on
    // the old file's settlement.
    let (g, _f, h) = settled_pair("settled-one-input");
    let f2 = g.input("b2.vcf", &format!("{h} B's second kit"));
    let p = bind::plan(&req(&g, "B", Role::Vcf, &f2, &h)).unwrap();
    assert_eq!(p.verdict, Verdict::Shared(vec!["A".into()]), "{p:?}");
    assert!(
        p.compare
            .iter()
            .any(|c| !c.own && c.with == "A" && c.runs()),
        "{p:?}"
    );
    let e = bind_now(
        &req(&g, "B", Role::Vcf, &f2, &h),
        &ev(
            Some(g.sketch("b2.somalier")),
            &[("A", "same.pairs.tsv"), ("B", "same.pairs.tsv")],
        ),
    )
    .unwrap_err();
    assert!(matches!(e, IdentityError::SameAsOther { .. }), "{e}");
}

/// A and B share the vendor label "sample1" and were settled as two
/// people; B's one input, `b.vcf`, is its anchor.
fn settled_pair(tag: &str) -> (Genome, PathBuf, String) {
    let g = Genome::new(tag);
    anchor(&g, "A", "sample1");
    let h = vcf_header("sample1");
    let f = g.input("b.vcf", &format!("{h} B's kit"));
    bind_now(
        &req(&g, "B", Role::Vcf, &f, &h),
        &ev(
            Some(g.sketch("b.somalier")),
            &[("A", "unrelated.pairs.tsv")],
        ),
    )
    .unwrap();
    // Run again on the same file: settled, so nothing to compare.
    let p = bind::plan(&req(&g, "B", Role::Vcf, &f, &h)).unwrap();
    assert!(p.already && p.compare.is_empty(), "{p:?}");
    assert_eq!(p.verdict, Verdict::KnownAlias);
    (g, f, h)
}

/// A's anchor is replaced by another file under the same label.
fn replace_anchor(g: &Genome, sample: &str) {
    let mut a = Binding::load(&g.dir, sample).unwrap();
    let i = a.anchor.unwrap();
    a.inputs[i].content_sha256 = "e".repeat(64);
    a.inputs[i].evidence = Some("e".repeat(64));
    a.save(&g.dir).unwrap();
}

#[test]
fn a_bound_input_is_compared_again_once_the_holders_anchor_changes() {
    // The same person as A's new anchor: B's bound file is refused, not
    // reused unchecked.
    let (g, f, h) = settled_pair("reuse-anchor-one");
    replace_anchor(&g, "A");
    let r = req(&g, "B", Role::Vcf, &f, &h);
    let p = bind::plan(&r).unwrap();
    assert_eq!(p.verdict, Verdict::Shared(vec!["A".into()]), "{p:?}");
    assert!(!p.already && p.again.is_some(), "{p:?}");
    assert!(
        p.compare
            .iter()
            .any(|c| !c.own && c.with == "A" && c.runs()),
        "{p:?}"
    );
    let e = bind_now(
        &r,
        &ev(Some(g.sketch("b.somalier")), &[("A", "same.pairs.tsv")]),
    )
    .unwrap_err();
    assert!(matches!(e, IdentityError::SameAsOther { .. }), "{e}");
    // Two people: settled against A's new anchor, then reused.
    let (g, f, h) = settled_pair("reuse-anchor-two");
    replace_anchor(&g, "A");
    let r = req(&g, "B", Role::Vcf, &f, &h);
    let o = bind_now(
        &r,
        &ev(
            Some(g.sketch("b.somalier")),
            &[("A", "unrelated.pairs.tsv")],
        ),
    )
    .unwrap();
    assert!(
        o.notices
            .iter()
            .any(|n| n.contains("is bound again: another sample holds one of its labels")),
        "{:?}",
        o.notices
    );
    let b = Binding::load(&g.dir, "B").unwrap();
    // One settlement per key: the one made on A's old anchor no longer
    // matches anything current, and the new one is A's too.
    let s = &b.settled;
    assert!(s.iter().all(|x| x.with == "A"), "{s:?}");
    assert_eq!((s.len(), s[1].how.as_str()), (2, "different"));
    assert_eq!((b.inputs.len(), b.anchor), (1, Some(0)));
    let p = bind::plan(&r).unwrap();
    assert!(p.already && p.compare.is_empty(), "{p:?}");
}

#[test]
fn a_bound_input_is_compared_with_a_holder_that_came_since() {
    // C takes the label under the override, on a pairing with B that could
    // not be settled: C is the same person as B.
    let (g, f, h) = settled_pair("reuse-new-holder-one");
    let fc = g.input("c.vcf", &format!("{h} C's kit"));
    bind_now(
        &allow(req(&g, "C", Role::Vcf, &fc, &h), true),
        &ev(
            Some(g.sketch("c.somalier")),
            &[("A", "unrelated.pairs.tsv"), ("B", "few-hets.pairs.tsv")],
        ),
    )
    .unwrap();
    let r = req(&g, "B", Role::Vcf, &f, &h);
    let p = bind::plan(&r).unwrap();
    // A stays settled; C is compared.
    assert_eq!(p.verdict, Verdict::Shared(vec!["C".into()]), "{p:?}");
    assert!(!p.already, "{p:?}");
    assert!(
        p.compare.iter().all(|c| c.with == "C") && p.compare.iter().any(|c| c.runs()),
        "{p:?}"
    );
    let e = bind_now(
        &r,
        &ev(Some(g.sketch("b.somalier")), &[("C", "same.pairs.tsv")]),
    )
    .unwrap_err();
    assert!(matches!(e, IdentityError::SameAsOther { .. }), "{e}");
    // C is another person: B settles with C as well, and is reused after.
    let (g, f, h) = settled_pair("reuse-new-holder-two");
    let fc = g.input("c.vcf", &format!("{h} C's kit"));
    bind_now(
        &req(&g, "C", Role::Vcf, &fc, &h),
        &ev(
            Some(g.sketch("c.somalier")),
            &[("A", "unrelated.pairs.tsv"), ("B", "parent.pairs.tsv")],
        ),
    )
    .unwrap();
    let r = req(&g, "B", Role::Vcf, &f, &h);
    bind_now(
        &r,
        &ev(Some(g.sketch("b.somalier")), &[("C", "parent.pairs.tsv")]),
    )
    .unwrap();
    let b = Binding::load(&g.dir, "B").unwrap();
    let with: Vec<&str> = b.settled.iter().map(|s| s.with.as_str()).collect();
    assert_eq!(with, ["A", "C"]);
    let p = bind::plan(&r).unwrap();
    assert!(p.already && p.compare.is_empty(), "{p:?}");
    assert_eq!(p.verdict, Verdict::KnownAlias);
}

#[test]
fn without_sites_a_bound_input_shows_a_holder_that_came_since_as_not_checked() {
    // B was verified against A; C takes the label in a run with no sites
    // file. B's next run has none either: B is not checked against C.
    let (g, f, h) = settled_pair("reuse-new-holder-no-sites");
    assert_eq!(
        Status::of(&Binding::load(&g.dir, "B").unwrap()),
        Status::SingleSource
    );
    let fc = g.input("c.vcf", &format!("{h} C's kit"));
    bind_now(&ns(req(&g, "C", Role::Vcf, &fc, &h)), &no_sites()).unwrap();
    let r = ns(req(&g, "B", Role::Vcf, &f, &h));
    let o = bind_now(&r, &no_sites()).unwrap();
    assert_eq!(o.status, Status::NotChecked);
    assert!(
        o.notices
            .iter()
            .any(|n| n.contains("was not checked against a sample bound in an earlier run")),
        "{:?}",
        o.notices
    );
    // Nothing more can run without sites: the next such run reuses it.
    let p = bind::plan(&r).unwrap();
    assert!(p.already && p.compare.is_empty(), "{p:?}");
}

// --- evidence carries the token it was made under ---------------------------

/// S's anchor, and a second VCF of S with its plan and evidence made under
/// that plan.
fn second_input(tag: &str) -> (Genome, PathBuf, String, bind::Plan, Evidence) {
    let g = Genome::new(tag);
    anchor(&g, "S", "S");
    let h = vcf_header("S");
    let f = g.input("s2.vcf", &format!("{h}second"));
    let p = bind::plan(&req(&g, "S", Role::Vcf, &f, &h)).unwrap();
    let mut e = ev(Some(g.sketch("s2.somalier")), &[("S", "same.pairs.tsv")]);
    made_under(&p, &mut e);
    (g, f, h, p, e)
}

#[test]
fn a_stale_pairs_table_with_a_current_token_is_refused() {
    let (g, f, h, p, e) = second_input("stale-table");
    let r = req(&g, "S", Role::Vcf, &f, &h);
    let input_id = format!("{}input", p.sketch_prefix());
    // A table from another check of this sample: the current token, a
    // table that says one person, but of another sketch of the input.
    let mut stale = e.clone();
    stale.pairs.insert(
        "S".into(),
        renamed(&data("same.pairs.tsv"), "og-0000-input", "anchor"),
    );
    let err = bind::bind(&r, &stale).unwrap_err();
    assert!(matches!(err, IdentityError::Stale { .. }), "{err}");
    assert!(
        err.to_string()
            .contains("the somalier pairs table for the row's first input given for"),
        "{err}"
    );
    // The input's sketch, but another anchor's.
    stale.pairs.insert(
        "S".into(),
        renamed(&data("same.pairs.tsv"), &input_id, "og-0000-other"),
    );
    assert!(matches!(
        bind::bind(&r, &stale),
        Err(IdentityError::Stale { .. })
    ));
    // Nothing was bound; the tables made under the plan are.
    assert_eq!(Binding::load(&g.dir, "S").unwrap().inputs.len(), 1);
    assert_eq!(bind::bind(&r, &e).unwrap().status, Status::Verified);
}

#[test]
fn a_sketch_made_under_another_plan_is_refused() {
    let (g, f, h, _, e) = second_input("stale-sketch");
    let r = req(&g, "S", Role::Vcf, &f, &h);
    // The tables name this plan's sketch, but the sketch given stores
    // another plan's prefix.
    let other = g.sketch("other.somalier");
    fs::write(
        &other,
        sketch_bytes("og-ffffffffffffffffffffffffffffffff-input"),
    )
    .unwrap();
    let mut stale = e.clone();
    stale.sketch = Some(other);
    let err = bind::bind(&r, &stale).unwrap_err();
    assert!(
        matches!(err, IdentityError::Stale { with: None, .. }),
        "{err}"
    );
    // A first input's sketch from another plan never becomes the anchor.
    let g2 = Genome::new("stale-first");
    let h2 = vcf_header("T");
    let f2 = g2.input("t.vcf", &h2);
    let r2 = req(&g2, "T", Role::Vcf, &f2, &h2);
    let s2 = g2.sketch("t.somalier");
    fs::write(&s2, sketch_bytes("og-ffffffffffffffffffffffffffffffff-t")).unwrap();
    let mut e2 = ev(Some(s2), &[]);
    e2.token = bind::plan(&r2).unwrap().token;
    assert!(matches!(
        bind::bind(&r2, &e2),
        Err(IdentityError::Stale { .. })
    ));
    assert!(!record::dir(&g2.dir, "T").join("binding.json").exists());
}

#[test]
fn an_index_replaced_on_its_own_between_plan_and_bind_is_refused() {
    let (g, f, h, _, e) = second_input("index");
    let r = req(&g, "S", Role::Vcf, &f, &h);
    let tbi = PathBuf::from(format!("{}.tbi", f.display()));
    fs::write(&tbi, "index one").unwrap();
    let mut e = e.clone();
    made_under(&bind::plan(&r).unwrap(), &mut e);
    // Only the index changes: the input, its header and the anchor do not.
    fs::write(&tbi, "index two").unwrap();
    let err = bind::bind(&r, &e).unwrap_err();
    assert!(matches!(err, IdentityError::Changed { .. }), "{err}");
    // A BAM's index in place of its extension counts too.
    let g2 = Genome::new("index-bam");
    let hb = bam_header(&["KIT1"]);
    let bam = g2.input("t.bam", "bam bytes");
    let bai = g2.dir.join("inputs/t.bai");
    fs::write(&bai, "bai one").unwrap();
    let rb = req(&g2, "T", Role::Bam, &bam, &hb);
    let t1 = bind::plan(&rb).unwrap().token;
    fs::write(&bai, "bai two").unwrap();
    assert_ne!(bind::plan(&rb).unwrap().token, t1);
    // Left alone, bound.
    fs::write(&tbi, "index one").unwrap();
    assert_eq!(bind::bind(&r, &e).unwrap().status, Status::Verified);
}

#[test]
fn a_reference_swapped_between_extract_and_bind_is_refused() {
    let (g, f, h, _, e) = second_input("reference");
    let fasta = g.input("ref.fa", ">chr1\nACGT\n");
    let mut r = req(&g, "S", Role::Vcf, &f, &h);
    r.reference = Some(&fasta);
    let mut e = e.clone();
    made_under(&bind::plan(&r).unwrap(), &mut e);
    // somalier read the reference; another took its place before bind.
    fs::write(&fasta, ">chr1\nTTTT\n").unwrap();
    let err = bind::bind(&r, &e).unwrap_err();
    assert!(matches!(err, IdentityError::Changed { .. }), "{err}");
    fs::write(&fasta, ">chr1\nACGT\n").unwrap();
    assert_eq!(bind::bind(&r, &e).unwrap().status, Status::Verified);
}

// --- a decision stands only for the kind and anchor it was made on ----------

#[test]
fn a_decision_reopens_only_when_the_bytes_read_as_another_kind() {
    // S's anchor is its gVCF; its VCF was verified against it.
    let g = Genome::new("kind-change");
    let h = vcf_header("S");
    let gv = g.input("s.g.vcf", &format!("{h}gvcf"));
    bind_now(
        &req(&g, "S", Role::Gvcf, &gv, &h),
        &ev(Some(g.sketch("g.somalier")), &[]),
    )
    .unwrap();
    let f = g.input("s.vcf", &format!("{h}calls"));
    let r = req(&g, "S", Role::Vcf, &f, &h);
    let o = bind_now(
        &r,
        &ev(Some(g.sketch("s.somalier")), &[("S", "same.pairs.tsv")]),
    )
    .unwrap();
    assert_eq!(o.status, Status::Verified);
    // The same bytes read as the same kind: the decision stands.
    let p = bind::plan(&r).unwrap();
    assert!(p.already && p.kind == Kind::Vcf, "{p:?}");
    // A record made when the bytes read as another kind: compared again.
    let mut b = Binding::load(&g.dir, "S").unwrap();
    b.inputs[1].kind = Kind::Chip.as_str().into();
    b.save(&g.dir).unwrap();
    let p = bind::plan(&r).unwrap();
    assert!(!p.already && p.again.is_some(), "{p:?}");
    assert!(
        p.again
            .unwrap()
            .contains("its bytes now read as another kind of input"),
        "{p:?}"
    );
}

// --- a label alone never settles identity -----------------------------------

/// A bound a VCF labelled KIT7 as its alias.
fn kit7_holder(tag: &str) -> Genome {
    let g = Genome::new(tag);
    anchor(&g, "A", "KIT7");
    g
}

#[test]
fn a_declared_name_another_sample_holds_is_compared_and_the_same_person_refused() {
    // A later run declares a sample KIT7 and gives a file under that name:
    // the label alone does not make it KIT7's, as A holds it.
    let g = kit7_holder("declared-same");
    let h = vcf_header("KIT7");
    let f = g.input("k.vcf", &format!("{h}A's file again"));
    let r = req(&g, "KIT7", Role::Vcf, &f, &h);
    let p = bind::plan(&r).unwrap();
    assert_eq!(p.verdict, Verdict::Shared(vec!["A".into()]), "{p:?}");
    let err = bind_now(
        &r,
        &ev(Some(g.sketch("k.somalier")), &[("A", "same.pairs.tsv")]),
    )
    .unwrap_err();
    assert!(matches!(err, IdentityError::SameAsOther { .. }), "{err}");
}

#[test]
fn a_declared_name_another_sample_holds_is_kept_for_two_people() {
    let g = kit7_holder("declared-two");
    let h = vcf_header("KIT7");
    let f = g.input("k.vcf", &format!("{h}KIT7's own file"));
    let r = req(&g, "KIT7", Role::Vcf, &f, &h);
    let o = bind_now(
        &r,
        &ev(
            Some(g.sketch("k.somalier")),
            &[("A", "unrelated.pairs.tsv")],
        ),
    )
    .unwrap();
    assert!(
        o.notices
            .iter()
            .any(|n| n.contains("the genotypes show two people")),
        "{o:?}"
    );
    // Settled on the files both hold: the next run reuses it, as declared.
    let p = bind::plan(&r).unwrap();
    assert!(p.already && p.compare.is_empty(), "{p:?}");
    assert_eq!(p.verdict, Verdict::Declared);
}

#[test]
fn a_reheadered_file_replaces_its_anchor_and_drops_the_old_label() {
    // S's first file came as sample1; S gives it again reheadered to S.
    let g = Genome::new("reheader");
    anchor(&g, "S", "sample1");
    let old_sketch = Binding::load(&g.dir, "S")
        .unwrap()
        .anchor_input()
        .unwrap()
        .sketch
        .clone()
        .unwrap();
    let h = vcf_header("S");
    let f = g.input("s-reheadered.vcf", &format!("{h}reheadered"));
    let o = bind_now(
        &req(&g, "S", Role::Vcf, &f, &h),
        &ev(Some(g.sketch("s.somalier")), &[("S", "same.pairs.tsv")]),
    )
    .unwrap();
    assert_eq!(o.status, Status::Verified);
    let b = Binding::load(&g.dir, "S").unwrap();
    assert_eq!(b.inputs.len(), 1, "{b:?}");
    assert_eq!(b.anchor_input().unwrap().path, f.display().to_string());
    assert!(!evidence::labels(&b).observed.contains("sample1"), "{b:?}");
    assert!(!record::dir(&g.dir, "S").join(old_sketch).exists());
    // Nobody holds sample1 now: another sample's sample1 kit pairs with
    // no one.
    let hb = vcf_header("sample1");
    let fb = g.input("b.vcf", &format!("{hb}B"));
    let p = bind::plan(&req(&g, "B", Role::Vcf, &fb, &hb)).unwrap();
    assert_eq!(p.verdict, Verdict::NewAlias);
    assert!(p.compare.is_empty(), "{p:?}");
}

#[test]
fn a_reheadered_file_replaces_its_anchor_with_another_sample_left_unchecked() {
    // A and B both came labelled KIT, and B's VCF shares too few called
    // sites with A's to tell. A gives its file again, reheadered to A.
    let g = Genome::new("reheader-thin-other");
    anchor(&g, "B", "KIT");
    let h = vcf_header("KIT");
    let f = g.input("a.vcf", &format!("{h}A"));
    let o = bind_now(
        &req(&g, "A", Role::Vcf, &f, &h),
        &ev(Some(g.sketch("a1.somalier")), &[("B", "thin.pairs.tsv")]),
    )
    .unwrap();
    assert_eq!(o.status, Status::NotChecked);
    let h = vcf_header("A");
    let f = g.input("a-reheadered.vcf", &format!("{h}A again"));
    let r = req(&g, "A", Role::Vcf, &f, &h);
    let o = bind_now(
        &r,
        &ev(
            Some(g.sketch("a2.somalier")),
            &[("A", "same.pairs.tsv"), ("B", "thin.pairs.tsv")],
        ),
    )
    .unwrap();
    // The pairing with B is still named as not checked.
    assert_eq!(o.status, Status::NotChecked);
    let b = Binding::load(&g.dir, "A").unwrap();
    assert_eq!(b.inputs.len(), 1, "{b:?}");
    let a = b.anchor_input().unwrap();
    assert_eq!(a.path, f.display().to_string());
    assert_eq!(a.unchecked.len(), 1, "{b:?}");
    assert_eq!(a.unchecked[0].with.as_deref(), Some("B"));
    // The old label is no longer A's, so nothing pairs on it again.
    assert!(!evidence::labels(&b).observed.contains("KIT"), "{b:?}");
    let p = bind::plan(&r).unwrap();
    assert!(p.compare.is_empty(), "{p:?}");
}

#[test]
fn a_newer_file_that_is_not_shown_to_be_the_person_keeps_the_anchor() {
    // A newer VCF compared on too few called sites is not checked, so it
    // does not replace the anchor, and the old label stays held.
    let g = Genome::new("keep-anchor");
    anchor(&g, "S", "sample1");
    let h = vcf_header("S");
    let f = g.input("s2.vcf", &format!("{h}thin"));
    bind_now(
        &allow(req(&g, "S", Role::Vcf, &f, &h), true),
        &ev(Some(g.sketch("s.somalier")), &[("S", "thin.pairs.tsv")]),
    )
    .unwrap();
    let b = Binding::load(&g.dir, "S").unwrap();
    assert_eq!(b.inputs.len(), 2, "{b:?}");
    assert!(evidence::labels(&b).observed.contains("sample1"));
}

// --- the evidence every extraction reads, and its keys ------------------------

#[test]
fn a_roster_row_named_sample_is_another_rows_name() {
    // rvg76 E2b: a one-column roster lists A and a row named `sample`.
    let g = Genome::new("roster-sample");
    let h = vcf_header("sample");
    let f = g.input("a.vcf", &h);
    let mut r = req(&g, "A", Role::Vcf, &f, &h);
    r.roster = Some("A\nsample\n");
    let e = bind::plan(&r).unwrap_err();
    assert!(
        matches!(
            e,
            IdentityError::Transposed {
                other: og_identity::Other::Row(_),
                ..
            }
        ),
        "{e}"
    );
}

/// S's BAM anchor and a VCF of S compared with it, both on panel-1.
fn bam_and_vcf(tag: &str) -> (Genome, PathBuf, String, PathBuf, String) {
    let g = Genome::new(tag);
    let bh = bam_header(&["S"]);
    let fb = g.input("s.bam", &format!("{bh}reads"));
    bind_now(
        &req(&g, "S", Role::Bam, &fb, &bh),
        &ev(Some(g.sketch("b.somalier")), &[]),
    )
    .unwrap();
    let vh = vcf_header("S");
    let fv = g.input("s.vcf", &format!("{vh}calls"));
    let o = bind_now(
        &req(&g, "S", Role::Vcf, &fv, &vh),
        &ev(Some(g.sketch("v.somalier")), &[("S", "same.pairs.tsv")]),
    )
    .unwrap();
    assert_eq!(o.status, Status::Verified);
    (g, fb, bh, fv, vh)
}

/// rvg93: a VCF compared on its raw sketch is refused whether or not the
/// sketch itself is given: the input's name in every pairs table must carry
/// the mark `og identity exact-sketch` adds.
#[test]
fn a_vcf_compared_on_its_raw_sketch_is_refused_with_or_without_the_sketch() {
    let g = Genome::new("raw-vcf-sketch");
    let bh = bam_header(&["S"]);
    let fb = g.input("s.bam", &format!("{bh}reads"));
    bind_now(
        &req(&g, "S", Role::Bam, &fb, &bh),
        &ev(Some(g.sketch("b.somalier")), &[]),
    )
    .unwrap();
    let vh = vcf_header("S");
    let fv = g.input("s.vcf", &format!("{vh}calls"));
    let r = req(&g, "S", Role::Vcf, &fv, &vh);
    let p = bind::plan(&r).unwrap();
    // The raw sketch's name: the plan's prefix, no mark.
    let raw = format!("{}input", p.sketch_prefix());
    for given in [None, Some(g.sketch("v.somalier"))] {
        let mut e = ev(given.clone(), &[("S", "same.pairs.tsv")]);
        e.token = p.token.clone();
        if let Some(s) = &given {
            fs::write(s, sketch_bytes(&raw)).unwrap();
        }
        for c in &p.compare {
            let anchor = record::sketch_id(c.sketch.as_ref().unwrap()).unwrap();
            let text = e.pairs.get_mut(&c.with).unwrap();
            *text = renamed(text, &raw, &anchor);
        }
        let err = bind::bind(&r, &e).unwrap_err();
        assert!(
            err.to_string()
                .contains("the sketch of the VCF was not made exact"),
            "sketch given: {}: {err}",
            given.is_some()
        );
    }
    // The same comparison on the marked sketch binds, sketch given or not.
    let o = bind_now(&r, &ev(None, &[("S", "same.pairs.tsv")])).unwrap();
    assert_eq!(o.status, Status::Verified);
}

/// rv64: a sample whose name starts with '.' keeps its record in a hidden
/// folder, which the scans of a retry skip, so the row would lose its
/// anchor. plan refuses it, naming the row, before anything is written.
#[test]
fn a_sample_name_that_starts_with_a_dot_is_refused_before_anything_is_written() {
    let g = Genome::new("dot-sample");
    let vh = vcf_header(".S");
    let fv = g.input("s.vcf", &format!("{vh}calls"));
    let mut r = req(&g, ".S", Role::Vcf, &fv, &vh);
    let roster = "A\n.S\n";
    r.roster = Some(roster);
    let e = bind::plan(&r).unwrap_err();
    assert_eq!(
        e.to_string(),
        "samplesheet row 2: the sample name starts with '.', which would hide the sample's identity record from the next run; start it with a letter or digit"
    );
    assert!(!g.dir.join(".owngenome-identity").exists());
    // The control: the same file under a name without the dot is planned.
    let vh = vcf_header("S");
    let fv = g.input("s2.vcf", &format!("{vh}calls"));
    assert!(bind::plan(&req(&g, "S", Role::Vcf, &fv, &vh)).is_ok());
}

#[test]
fn a_raw_sketch_whose_label_looks_marked_is_refused() {
    // rv64 and rvg99: somalier names a VCF's sketch after the plan's prefix
    // and the VCF's own sample column, so a sample called `exact-...` gave
    // a raw sketch the old mark. The marked head comes before the token,
    // where no label reaches: a raw name never starts with it.
    let g = Genome::new("raw-marked-label");
    let bh = bam_header(&["S"]);
    let fb = g.input("s.bam", &format!("{bh}reads"));
    bind_now(
        &req(&g, "S", Role::Bam, &fb, &bh),
        &ev(Some(g.sketch("b.somalier")), &[]),
    )
    .unwrap();
    let vh = vcf_header("S");
    let fv = g.input("s.vcf", &format!("{vh}calls"));
    let r = req(&g, "S", Role::Vcf, &fv, &vh);
    let p = bind::plan(&r).unwrap();
    let labels = [
        "exact-S".to_owned(),
        "og.exact-S".to_owned(),
        format!("{}S", p.exact_prefix()),
    ];
    for label in &labels {
        let raw = format!("{}{label}", p.sketch_prefix());
        assert!(!raw.starts_with(&p.exact_prefix()), "{raw}");
        for given in [None, Some(g.sketch("v.somalier"))] {
            let mut e = ev(given.clone(), &[("S", "same.pairs.tsv")]);
            e.token = p.token.clone();
            if let Some(s) = &given {
                fs::write(s, sketch_bytes(&raw)).unwrap();
            }
            for c in &p.compare {
                let anchor = record::sketch_id(c.sketch.as_ref().unwrap()).unwrap();
                let text = e.pairs.get_mut(&c.with).unwrap();
                *text = renamed(text, &raw, &anchor);
            }
            let err = bind::bind(&r, &e).unwrap_err();
            assert!(
                err.to_string()
                    .contains("the sketch of the VCF was not made exact"),
                "label {label}, sketch given: {}: {err}",
                given.is_some()
            );
        }
    }
}

#[test]
fn a_non_anchor_input_is_compared_again_on_another_panel() {
    // rvg76 E8a: the VCF's verdict was made against a sketch on panel-1.
    let (g, _fb, _bh, fv, vh) = bam_and_vcf("panel-non-anchor");
    let r = req(&g, "S", Role::Vcf, &fv, &vh);
    assert!(bind::plan(&r).unwrap().already);
    let r = on_panel(r, &g, 1);
    let p = bind::plan(&r).unwrap();
    assert!(!p.already, "{p:?}");
    assert!(p.compare[0].own && on_another_panel(&p.compare[0]), "{p:?}");
    let e = bind_now(&r, &ev(Some(g.sketch("v2.somalier")), &[])).unwrap_err();
    assert!(
        matches!(
            e,
            IdentityError::Unverified {
                why: Unsure::Panel(_),
                ..
            }
        ),
        "{e}"
    );
}

#[test]
fn a_run_without_sites_reports_a_saved_comparison_as_not_checked() {
    // rv41: the same BAM and VCF in a run with no sites file. Nothing is
    // compared, so nothing reads as verified.
    let (g, fb, bh, fv, vh) = bam_and_vcf("no-sites-retry");
    bind_now(&ns(req(&g, "S", Role::Bam, &fb, &bh)), &no_sites()).unwrap();
    let p = bind::plan(&ns(req(&g, "S", Role::Vcf, &fv, &vh))).unwrap();
    assert!(!p.already, "{p:?}");
    let o = bind_now(&ns(req(&g, "S", Role::Vcf, &fv, &vh)), &no_sites()).unwrap();
    assert_eq!(o.status, Status::NotChecked);
    assert_eq!(
        Status::of(&Binding::load(&g.dir, "S").unwrap()),
        Status::NotChecked
    );
}

/// Plans `r`, runs `change`, then binds the evidence made under the plan.
fn bind_after(
    r: &Request,
    e: &Evidence,
    change: impl FnOnce(),
) -> Result<bind::Outcome, IdentityError> {
    let mut e = e.clone();
    made_under(&bind::plan(r).unwrap(), &mut e);
    change();
    bind::bind(r, &e)
}

#[test]
fn an_index_htslib_finds_under_the_bare_stem_is_evidence() {
    // rv41: htslib tries s.vcf.csi for s.vcf.gz, and s.csi for s.bam.
    let g = Genome::new("bare-stem");
    let h = vcf_header("S");
    let f = g.input("s.vcf.gz", &h);
    let e = bind_after(
        &req(&g, "S", Role::Vcf, &f, &h),
        &ev(Some(g.sketch("s.somalier")), &[]),
        || fs::write(g.dir.join("inputs/s.vcf.csi"), "index").unwrap(),
    )
    .unwrap_err();
    assert!(matches!(e, IdentityError::Changed { .. }), "{e}");
    let bh = bam_header(&["T"]);
    let fb = g.input("t.bam", &bh);
    let e = bind_after(
        &req(&g, "T", Role::Bam, &fb, &bh),
        &ev(Some(g.sketch("t.somalier")), &[]),
        || fs::write(g.dir.join("inputs/t.csi"), "index").unwrap(),
    )
    .unwrap_err();
    assert!(matches!(e, IdentityError::Changed { .. }), "{e}");
}

#[test]
fn a_reference_fai_changed_between_plan_and_bind_is_refused() {
    // rv41 and rvg76 E6b: somalier reads the reference through its .fai.
    let g = Genome::new("fai-swap");
    let fa = g.input("ref.fa", ">chr1\nACGT\n");
    let fai = g.input("ref.fa.fai", "chr1\t4\t6\t4\t5\n");
    let h = vcf_header("S");
    let f = g.input("s.vcf", &h);
    let mut r = req(&g, "S", Role::Vcf, &f, &h);
    r.reference = Some(&fa);
    let e = bind_after(&r, &ev(Some(g.sketch("s.somalier")), &[]), || {
        fs::write(&fai, "chr1\t4\t7\t4\t5\n").unwrap()
    })
    .unwrap_err();
    assert!(matches!(e, IdentityError::Changed { .. }), "{e}");
}

#[test]
fn an_index_or_reference_changed_between_runs_reopens_the_binding() {
    // rv41 scope question, now detected: the same file and panel, with
    // another index or reference beside it in the next run.
    let g = Genome::new("cross-run");
    let fa = g.input("ref.fa", ">chr1\nACGT\n");
    let fai = g.input("ref.fa.fai", "chr1\t4\t6\t4\t5\n");
    let h = vcf_header("S");
    let f = g.input("s.vcf.gz", &h);
    let mut r = req(&g, "S", Role::Vcf, &f, &h);
    r.reference = Some(&fa);
    bind_now(&r, &ev(Some(g.sketch("s.somalier")), &[])).unwrap();
    assert!(bind::plan(&r).unwrap().already);
    fs::write(&fai, "chr1\t4\t7\t4\t5\n").unwrap();
    assert!(!bind::plan(&r).unwrap().already);
    fs::write(&fai, "chr1\t4\t6\t4\t5\n").unwrap();
    assert!(bind::plan(&r).unwrap().already);
    fs::write(&fa, ">chr1\nACGA\n").unwrap();
    assert!(!bind::plan(&r).unwrap().already);
    fs::write(&fa, ">chr1\nACGT\n").unwrap();
    fs::write(g.dir.join("inputs/s.vcf.gz.tbi"), "index").unwrap();
    assert!(!bind::plan(&r).unwrap().already);
}

// --- facts from the bytes ---------------------------------------------------

#[test]
fn a_switch_of_the_queried_contig_names_makes_the_input_new() {
    // One chr1 VCF, sketched with a sites file naming chr1. A copy of the
    // sites file that drops chr has the same layout, so sketches compare,
    // but extraction asks for `1:POS` and reads other records: the bound
    // input is not the same evidence.
    let g = Genome::new("query");
    let chr = g.input(
        "sites.vcf",
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t5\t.\tA\tG\t.\t.\t.\nchr2\t7\t.\tC\tT\t.\t.\t.\n",
    );
    let nochr = g.input(
        "sites-nochr.vcf",
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n1\t5\t.\tA\tG\t.\t.\t.\n2\t7\t.\tC\tT\t.\t.\t.\n",
    );
    let panel = record::panel_digest(&chr).unwrap();
    assert_eq!(panel, record::panel_digest(&nochr).unwrap());
    assert_ne!(
        record::query_digest(&chr).unwrap(),
        record::query_digest(&nochr).unwrap()
    );
    let h = vcf_header("S");
    let f = g.input(
        "s.vcf",
        &format!("{h}chr1\t5\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n"),
    );
    fn with<'a>(mut r: Request<'a>, panel: &str, sites: &'a Path) -> Request<'a> {
        r.policy.panel = Some(panel.to_owned());
        r.sites = Some(sites);
        r
    }
    let on_chr = with(req(&g, "S", Role::Vcf, &f, &h), &panel, &chr);
    bind_now(&on_chr, &ev(Some(g.sketch("s.somalier")), &[])).unwrap();
    let same = bind::plan(&on_chr).unwrap();
    assert!(same.already, "{same:?}");
    let other = bind::plan(&with(req(&g, "S", Role::Vcf, &f, &h), &panel, &nochr)).unwrap();
    assert!(!other.already, "{other:?}");
    assert_ne!(other.evidence, same.evidence);
    assert_ne!(other.token, same.token);
}

#[test]
fn a_file_is_bound_as_what_its_bytes_are() {
    let g = Genome::new("bytes");
    // A BAM whose own read group names A, given as a CRAM with a stale
    // sidecar naming S: refused by its bytes, never read as S's.
    let own = bam_header(&["A"]);
    let f = g.input("s.cram", "");
    fs::write(&f, bam_bytes(&own, b"reads")).unwrap();
    let mut r = req(&g, "S", Role::Bam, &f, &own);
    r.role = Role::Cram;
    r.cram_header = Some("@HD\tVN:1.6\n@RG\tID:rg0\tSM:S\n");
    let e = bind::plan(&r).unwrap_err();
    assert!(
        matches!(
            e,
            IdentityError::WrongFormat {
                given: "CRAM",
                found: "BAM",
                ..
            }
        ),
        "{e}"
    );
    // A sidecar beside a BAM given as the BAM it is: refused too.
    r.role = Role::Bam;
    assert!(
        bind::plan(&r)
            .unwrap_err()
            .to_string()
            .contains("--header is read for a CRAM only"),
    );
    // A CRAM whose own header names A: og reads it from the bytes. A stale
    // sidecar naming S is refused; one naming A is only checked.
    let c = g.input("c.cram", "");
    fs::write(&c, [cram_bytes(&own), b"slices".to_vec()].concat()).unwrap();
    let mut r = req(&g, "S", Role::Cram, &c, &own);
    r.cram_header = Some("@HD\tVN:1.6\n@RG\tID:rg0\tSM:S\n");
    let e = bind::plan(&r).unwrap_err().to_string();
    assert!(e.contains("names other read-group samples"), "{e}");
    r.cram_header = None;
    assert_eq!(bind::plan(&r).unwrap().label.as_deref(), Some("A"));
    // A VCF with reference blocks is a gVCF, whatever it is given as, and
    // one without them is no gVCF.
    let h = vcf_header("S");
    let gv = g.input("g.vcf", &format!("{h}{BLOCK}"));
    let mut r = req(&g, "S", Role::Gvcf, &gv, &h);
    assert_eq!(bind::plan(&r).unwrap().kind, Kind::Dense);
    r.role = Role::Vcf;
    assert!(matches!(
        bind::plan(&r),
        Err(IdentityError::WrongFormat {
            given: "VCF",
            found: "gVCF",
            ..
        })
    ));
    let v = g.input(
        "v.vcf",
        &format!("{h}chr1\t5\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n"),
    );
    let mut r = req(&g, "S", Role::Vcf, &v, &h);
    r.role = Role::Gvcf;
    assert!(matches!(
        bind::plan(&r),
        Err(IdentityError::WrongFormat {
            given: "gVCF",
            found: "VCF",
            ..
        })
    ));
    assert!(!g.dir.join(PRIVATE_DIR).join("S").exists());
}

#[test]
fn a_gvcfblock_header_line_alone_never_makes_a_file_dense() {
    // rv54: identical call rows, one file with a stale ##GVCFBlock header
    // line and no reference block. Its bytes are a variants-only VCF: at
    // 412 called sites it is not checked. Given as a gVCF it is refused
    // (the bytes are a VCF). An authentic gVCF, with a reference block,
    // is dense: at 412 sites it is inconclusive, refused.
    let thin = data("thin.pairs.tsv");
    assert!(thin.contains("\t412\t"), "the thin table holds 412 sites");
    let bind_second = |tag: &str, role: Role, header: &str| {
        let g = Genome::new(tag);
        let bam = bam_header(&["S"]);
        let fb = g.input("s.bam", &bam);
        bind_now(
            &req(&g, "S", Role::Bam, &fb, &bam),
            &ev(Some(g.sketch("s.somalier")), &[]),
        )
        .unwrap();
        let f = g.input("s.vcf", "chr1\t5\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n");
        let r = req(&g, "S", role, &f, header);
        let fmt = og_identity::header::detect(&f).unwrap().0;
        let out = bind_now(
            &r,
            &ev(Some(g.sketch("v.somalier")), &[("S", "thin.pairs.tsv")]),
        );
        (fmt, out)
    };
    let stale = vcf_header("S").replacen(
        "#CHROM",
        "##GVCFBlock0-20=minGQ=0(inclusive),maxGQ=20(exclusive)\n#CHROM",
        1,
    );
    let (fmt, o) = bind_second("stale-gvcfblock", Role::Vcf, &stale);
    assert_eq!(fmt, og_identity::header::Format::Vcf);
    let o = o.unwrap();
    assert_eq!(o.status, Status::NotChecked);
    assert!(
        o.notices.join("\n").contains("they share 412 of the 1,000"),
        "{:?}",
        o.notices
    );
    // The same file given as a gVCF: its bytes say otherwise.
    let g = Genome::new("stale-gvcfblock-role");
    let f = g.input(
        "s.vcf",
        &format!("{stale}chr1\t5\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n"),
    );
    let e = og_identity::header::of(&og_identity::At::default(), &f, Role::Gvcf, None).unwrap_err();
    assert!(
        matches!(e, IdentityError::WrongFormat { found: "VCF", .. }),
        "{e}"
    );
    // The control: the same rows behind a reference block.
    let (fmt, o) = bind_second("authentic-gvcf", Role::Gvcf, &vcf_header("S"));
    assert_eq!(fmt, og_identity::header::Format::Gvcf);
    assert!(
        matches!(
            o,
            Err(IdentityError::Unverified {
                why: Unsure::Sites(412),
                ..
            })
        ),
        "{o:?}"
    );
}

#[test]
fn an_anchor_bound_again_on_a_new_panel_leaves_no_old_verdict_standing() {
    // rv54: a VCF anchor and its gVCF bound on panel P, verified. Then only
    // the anchor is bound again, on panel Q, with no attempt: its sketch is
    // remade on Q, and the gVCF's verdict, made against the anchor's P
    // sketch, says nothing now. The sample is not checked until the gVCF is
    // compared again. The control: the anchor again on P, reused.
    let setup = |tag: &str| {
        let g = Genome::new(tag);
        let h = vcf_header("S");
        let fa = g.input("a.vcf", &h);
        bind_now(
            &req(&g, "S", Role::Vcf, &fa, &h),
            &ev(Some(g.sketch("a.somalier")), &[]),
        )
        .unwrap();
        let fg = g.input("a.g.vcf", &format!("{h}g"));
        let o = bind_now(
            &req(&g, "S", Role::Gvcf, &fg, &h),
            &ev(Some(g.sketch("g.somalier")), &[("S", "same.pairs.tsv")]),
        )
        .unwrap();
        assert_eq!(o.status, Status::Verified);
        (g, fa, fg, h)
    };
    // The control: the same panel, nothing changed.
    let (g, fa, _, h) = setup("resketch-same");
    let r = req(&g, "S", Role::Vcf, &fa, &h);
    assert!(bind::plan(&r).unwrap().already);
    assert_eq!(bind_now(&r, &no_sites()).unwrap().status, Status::Verified);
    // The anchor alone on panel Q (sites file 1).
    let (g, fa, fg, h) = setup("resketch-new-panel");
    let r = on_panel(req(&g, "S", Role::Vcf, &fa, &h), &g, 1);
    let p = bind::plan(&r).unwrap();
    assert!(p.first && p.wants_sketch(), "{p:?}");
    let o = bind_now(&r, &ev(Some(g.sketch("a2.somalier")), &[])).unwrap();
    assert_eq!(o.status, Status::NotChecked, "{:?}", o.notices);
    let b = Binding::load(&g.dir, "S").unwrap();
    assert_eq!(Status::of(&b), Status::NotChecked);
    // The gVCF given again on Q is compared again, and verified.
    let r = on_panel(req(&g, "S", Role::Gvcf, &fg, &h), &g, 1);
    let p = bind::plan(&r).unwrap();
    assert!(!p.already && p.compare[0].runs(), "{p:?}");
    let o = bind_now(
        &r,
        &ev(Some(g.sketch("g2.somalier")), &[("S", "same.pairs.tsv")]),
    )
    .unwrap();
    assert_eq!(o.status, Status::Verified);
}

// --- labels a sample has retired, and the output check ------------------------

/// The saved `current` flag of `sample`'s alias `label`.
fn alias_flag(g: &Genome, sample: &str, label: &str) -> Option<bool> {
    let text = fs::read_to_string(record::dir(&g.dir, sample).join("binding.json")).unwrap();
    let v: serde_json::Value = serde_json::from_str(&text).unwrap();
    v["aliases"]
        .as_array()
        .unwrap()
        .iter()
        .find(|a| a["label"] == label)
        .and_then(|a| a["current"].as_bool())
}

#[test]
fn an_output_under_a_label_another_sample_retired_needs_the_producers_record() {
    // A's file came as KIT_LONG (or K1, whose CPSR id is K1_cpsr), then
    // reheadered to A. B's kit then carries the same label. A's old output
    // put in B's folder names it still.
    for (label, form, named) in [
        ("KIT_LONG", Form::Plain, "KIT_LONG"),
        ("K1", Form::Cpsr, "K1_cpsr"),
    ] {
        let g = Genome::new(&format!("retired-{label}"));
        anchor(&g, "A", label);
        let h = vcf_header("A");
        let f = g.input("a-reheadered.vcf", &format!("{h}reheadered"));
        bind_now(
            &req(&g, "A", Role::Vcf, &f, &h),
            &ev(Some(g.sketch("a.somalier")), &[("A", "same.pairs.tsv")]),
        )
        .unwrap();
        // A holds the label no more: B is paired with no one.
        let hb = vcf_header(label);
        let fb = g.input("b.vcf", &format!("{hb}B"));
        let rb = req(&g, "B", Role::Vcf, &fb, &hb);
        assert!(bind::plan(&rb).unwrap().compare.is_empty());
        bind_now(&rb, &ev(Some(g.sketch("b.somalier")), &[])).unwrap();
        let b = Binding::load(&g.dir, "B").unwrap();
        let out = g.input("b.out", "A's findings");
        let at = og_identity::At::default();
        let e = og_identity::output::check_label(&g.dir, &at, &b, &out, named, form).unwrap_err();
        assert!(matches!(e, IdentityError::Unprovenanced { .. }), "{e}");
        // With its producer's record B's own output passes.
        fs::write(&out, "B's findings").unwrap();
        og_identity::output::produced(&g.dir, "B", &out, &b.inputs[0].content_sha256).unwrap();
        og_identity::output::check_label(&g.dir, &at, &b, &out, named, form).unwrap();
        // The saved record keeps the label, marked.
        assert_eq!(alias_flag(&g, "A", label), Some(false));
        assert_eq!(alias_flag(&g, "B", label), Some(true));
    }
}

// --- a gVCF's first block, however late -----------------------------------------

#[test]
fn a_block_after_any_number_of_calls_makes_the_file_a_gvcf() {
    let g = Genome::new("late-block");
    let h = vcf_header("S");
    let calls: String = (1..=2500)
        .map(|p| format!("chr1\t{}\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n", p * 10))
        .collect();
    let block = "chr1\t25010\t.\tA\t<NON_REF>\t.\t.\tEND=25900\tGT\t0/0\n";
    let f = g.input("late.vcf", &format!("{h}{calls}{block}"));
    let p = bind::plan(&req(&g, "S", Role::Gvcf, &f, &h)).unwrap();
    assert_eq!(p.kind, Kind::Dense);
    let e = bind::plan(&req(&g, "S", Role::Vcf, &f, &h)).unwrap_err();
    assert!(
        matches!(e, IdentityError::WrongFormat { found: "gVCF", .. }),
        "{e}"
    );
}

// --- a sketch that cannot be kept -----------------------------------------------

#[cfg(unix)]
#[test]
fn a_sketch_that_cannot_be_kept_leaves_the_record_and_its_sketch_as_they_were() {
    use std::os::unix::fs::PermissionsExt;
    // S's anchor, then the same file in a run with another panel: it is
    // sketched again. The new sketch cannot be written, over the old one
    // (read-only) or beside it (a folder has the name).
    let g = Genome::new("sketch-not-kept");
    anchor(&g, "S", "S");
    let dir = record::dir(&g.dir, "S");
    let saved = fs::read(dir.join("binding.json")).unwrap();
    let name = Binding::load(&g.dir, "S").unwrap().inputs[0]
        .sketch
        .clone()
        .unwrap();
    let old = dir.join(&name);
    let old_bytes = fs::read(&old).unwrap();
    fs::set_permissions(&old, fs::Permissions::from_mode(0o444)).unwrap();
    let blocked = dir.join(name.replace(".somalier", "-2.somalier"));
    fs::create_dir(&blocked).unwrap();
    fs::write(blocked.join("x"), "x").unwrap();
    let h = vcf_header("S");
    let f = g.dir.join("inputs/S-anchor.vcf");
    let r = on_panel(req(&g, "S", Role::Vcf, &f, &h), &g, 1);
    let e = bind_now(&r, &ev(Some(g.sketch("s2.somalier")), &[])).unwrap_err();
    assert!(
        e.to_string().contains("cannot keep the sample's sketch"),
        "{e}"
    );
    assert!(
        fs::read(dir.join("binding.json")).unwrap() == saved,
        "the record changed: {:?}",
        Binding::load(&g.dir, "S").unwrap()
    );
    assert_eq!(fs::read(&old).unwrap(), old_bytes);
    let names = || {
        let mut n: Vec<String> = fs::read_dir(&dir)
            .unwrap()
            .map(|e| e.unwrap().file_name().into_string().unwrap())
            .collect();
        n.sort();
        n
    };
    assert_eq!(
        names().len(),
        3,
        "a part of a sketch is left: {:?}",
        names()
    );
    // Once it can be written, the new sketch takes the old one's place.
    fs::remove_dir_all(&blocked).unwrap();
    bind_now(&r, &ev(Some(g.sketch("s2.somalier")), &[])).unwrap();
    let b = Binding::load(&g.dir, "S").unwrap();
    let new = b.anchor_input().unwrap().sketch.clone().unwrap();
    assert_eq!(b.anchor_input().unwrap().panel, Some(g.panel(1)));
    assert_eq!(names(), ["binding.json".to_owned(), new.clone()]);
    assert_eq!(
        fs::read(dir.join(new)).unwrap(),
        fs::read(g.dir.join("work/s2.somalier")).unwrap()
    );
    // And back on the first panel: one sketch, the record's.
    let r = on_panel(r, &g, 0);
    bind_now(&r, &ev(Some(g.sketch("s3.somalier")), &[])).unwrap();
    let b = Binding::load(&g.dir, "S").unwrap();
    let new = b.anchor_input().unwrap().sketch.clone().unwrap();
    assert_eq!(names(), ["binding.json".to_owned(), new]);
}

// --- a holder that cannot be read -----------------------------------------------

#[cfg(unix)]
#[test]
fn a_holder_that_cannot_be_read_is_refused_never_taken_as_absent() {
    use std::os::unix::fs::PermissionsExt;
    let mode = |p: &Path, m: u32| fs::set_permissions(p, fs::Permissions::from_mode(m)).unwrap();
    let g = Genome::new("unreadable-holder");
    anchor(&g, "A", "sample1");
    anchor(&g, "B", "KITB");
    fs::create_dir_all(g.dir.join("C/vcf")).unwrap();
    let h = vcf_header("sample1");
    let f = g.input("b2.vcf", &format!("{h}B2"));
    let r = req(&g, "B", Role::Gvcf, &f, &h);
    let b = Binding::load(&g.dir, "B").unwrap();
    let out = g.input("b.out", "x");
    let check = || {
        let at = og_identity::At::default();
        og_identity::output::check_label(&g.dir, &at, &b, &out, "KITB", Form::Plain)
    };
    assert!(bind::plan(&r).unwrap().compare.len() == 2 && check().is_ok());
    // A's record, the folder of the records, and a sample folder.
    for (dir, closed) in [
        (record::dir(&g.dir, "A"), 0o000),
        (g.dir.join(record::PRIVATE_DIR), 0o300),
        (g.dir.join("C"), 0o000),
    ] {
        mode(&dir, closed);
        // Root reads it all the same: nothing to test.
        let root = fs::read_dir(&dir).is_ok();
        let (planned, checked) = (bind::plan(&r), check());
        mode(&dir, 0o700);
        if root {
            continue;
        }
        for got in [planned.map(|_| ()), checked] {
            let e = got.expect_err("a holder og cannot read was left out");
            assert!(
                e.to_string()
                    .contains("cannot read the folders of the other samples"),
                "{e}"
            );
        }
    }
    assert!(bind::plan(&r).is_ok() && check().is_ok());
}

// --- a name that is no single folder name ---------------------------------------

#[test]
fn a_sample_name_that_is_no_one_folder_name_is_refused_everywhere() {
    let g = Genome::new("bad-names");
    let h = vcf_header("S");
    let f = g.input("s.vcf", &format!("{h}calls"));
    for bad in ["", "a/b", "../x", "a/../b", "a b", "a\tb", "..", "."] {
        assert!(Binding::load(&g.dir, bad).is_err(), "load {bad:?}");
        assert!(Binding::new(bad).save(&g.dir).is_err(), "save {bad:?}");
        assert!(
            og_identity::output::produced(&g.dir, bad, &f, "0").is_err(),
            "produced {bad:?}"
        );
        let e = bind::plan(&req(&g, bad, Role::Vcf, &f, &h)).unwrap_err();
        assert!(
            e.to_string()
                .starts_with("a samplesheet row: the sample name "),
            "{bad:?}: {e}"
        );
    }
    // Another row's name, in the roster: its row is named.
    let mut r = req(&g, "S", Role::Vcf, &f, &h);
    r.roster = Some("S\nA/B\n");
    let e = bind::plan(&r).unwrap_err().to_string();
    assert!(e.starts_with("samplesheet row 2: the sample name "), "{e}");
    let rows = ["S", "A/B"].map(String::from);
    let e = og_identity::cohort::plan(&g.dir, &rows, None).unwrap_err();
    assert!(
        e.to_string()
            .starts_with("samplesheet row 2: the sample name "),
        "{e}"
    );
    assert!(!g.dir.join(record::PRIVATE_DIR).exists());
    assert!(!g.dir.join("x").exists());
    // Every name the samplesheet allows stays one.
    for good in ["S", "s.1", "a_b-c", "-h", "0"] {
        Binding::new(good).save(&g.dir).unwrap();
        assert_eq!(Binding::load(&g.dir, good).unwrap().declared, good);
    }
}

// --- a reused verdict keeps its caveats -----------------------------------------

#[test]
fn a_reused_unchecked_or_overridden_input_warns_again() {
    let warned = |o: &bind::Outcome| -> Vec<String> {
        o.notices
            .iter()
            .filter(|n| n.starts_with("WARNING: "))
            .cloned()
            .collect()
    };
    // No sites file; a VCF on too few called sites; the override.
    for (tag, sites, pairs) in [
        ("no-sites", false, "same.pairs.tsv"),
        ("thin", true, "thin.pairs.tsv"),
        ("override", true, "thin.pairs.tsv"),
    ] {
        let g = Genome::new(&format!("warn-again-{tag}"));
        // On too few sites a variants-only VCF is kept as not checked; two
        // dense inputs, a BAM and a gVCF, need the override.
        let over = tag == "override";
        let role = if over {
            let bh = bam_header(&["S"]);
            let fb = g.input("s.bam", "reads");
            let e = ev(Some(g.sketch("s.somalier")), &[]);
            bind_now(&req(&g, "S", Role::Bam, &fb, &bh), &e).unwrap();
            Role::Gvcf
        } else {
            anchor(&g, "S", "S");
            Role::Vcf
        };
        let h = vcf_header("S");
        let f = g.input("second.vcf", &format!("{h}second"));
        let mut r = allow(req(&g, "S", role, &f, &h), over);
        let mut e = ev(Some(g.sketch("v.somalier")), &[("S", pairs)]);
        if !sites {
            r = ns(r);
            e = no_sites();
        }
        let first = bind_now(&r, &e).unwrap();
        assert_eq!(warned(&first).len(), 1, "{tag}: {:?}", first.notices);
        assert!(bind::plan(&r).unwrap().already, "{tag}");
        let again = bind_now(&r, &no_sites()).unwrap();
        assert_eq!(again.status, first.status, "{tag}");
        assert_eq!(warned(&again), warned(&first), "{tag}");
        // A reuse of a reuse says it too.
        let third = bind_now(&r, &no_sites()).unwrap();
        assert_eq!(warned(&third), warned(&first), "{tag}");
    }
}

// --- a link whose target is gone ------------------------------------------------

#[cfg(unix)]
#[test]
fn a_record_whose_link_lost_its_target_is_refused_never_taken_as_absent() {
    use std::os::unix::fs::symlink;
    // A came as KIT1 and was reheadered, so an output naming KIT1 in B's
    // folder needs a producer's record while A's record is known.
    let g = Genome::new("dangling");
    anchor(&g, "A", "KIT1");
    anchor(&g, "B", "KITB");
    let h = vcf_header("KIT1");
    let f = g.input("b2.vcf", &format!("{h}B2"));
    let r = req(&g, "B", Role::Gvcf, &f, &h);
    let b = Binding::load(&g.dir, "B").unwrap();
    let out = g.input("b.out", "x");
    let check = || {
        let at = og_identity::At::default();
        og_identity::output::check_label(&g.dir, &at, &b, &out, "KITB", Form::Plain)
    };
    let a = record::dir(&g.dir, "A");
    fs::create_dir_all(g.dir.join("C/vcf")).unwrap();
    let aside = g.dir.join("work/aside");
    fs::create_dir_all(g.dir.join("work")).unwrap();
    // A's record, A's record folder, and a sample folder.
    for (path, of_a) in [
        (a.join("binding.json"), true),
        (a.clone(), true),
        (g.dir.join("C"), false),
    ] {
        fs::rename(&path, &aside).unwrap();
        symlink(&aside, &path).unwrap();
        // The link works: it is read as the file it names.
        assert_eq!(Binding::load(&g.dir, "A").unwrap().inputs.len(), 1);
        assert!(bind::plan(&r).is_ok() && check().is_ok());
        // Its target goes.
        fs::rename(&aside, g.dir.join("work/gone")).unwrap();
        assert_eq!(Binding::load(&g.dir, "A").is_err(), of_a, "load");
        for got in [bind::plan(&r).map(|_| ()), check()] {
            let e = got.expect_err("a holder whose link lost its target was left out");
            assert!(
                e.to_string()
                    .contains("cannot read the folders of the other samples"),
                "{e}"
            );
        }
        fs::remove_file(&path).unwrap();
        fs::rename(g.dir.join("work/gone"), &path).unwrap();
    }
    assert!(bind::plan(&r).is_ok() && check().is_ok());
    // Nothing there at all is a sample with no record.
    assert!(Binding::load(&g.dir, "D").unwrap().inputs.is_empty());
}

// --- the holders a reused input is warned about ----------------------------------

#[test]
fn a_reused_input_warns_of_the_samples_that_hold_its_label_now() {
    // No run has the sites file. B's second file shares KIT1 with A; then A
    // retires the label, C takes it, and C retires it too.
    let g = Genome::new("holders-now");
    let roster = "A\nB\nC\n";
    let bind = |sample: &str, name: &str, label: &str, attempt: &str| {
        let h = vcf_header(label);
        let f = g.input(name, &format!("{h}{name}"));
        let role = if name.contains("second") {
            Role::Gvcf
        } else {
            Role::Vcf
        };
        let mut r = ns(req(&g, sample, role, &f, &h));
        r.roster = Some(roster);
        r.attempt = Some(attempt);
        bind_now(&r, &no_sites()).unwrap()
    };
    let warned = |o: &bind::Outcome| -> Vec<String> {
        o.notices
            .iter()
            .filter(|n| n.starts_with("WARNING: "))
            .map(|n| {
                assert!(n.contains("the run has no somalier sites file"), "{n}");
                let rest = n.split("was not checked against ").nth(1).unwrap();
                rest.split(':').next().unwrap().to_owned()
            })
            .collect()
    };
    let own = "the row's first input";
    let holds = |row: usize| format!("samplesheet row {row}, which carries the same label");
    bind("A", "a.vcf", "KIT1", "a1");
    bind("B", "b.vcf", "B", "b1");
    let first = bind("B", "b-second.vcf", "KIT1", "b1");
    assert_eq!(warned(&first), [own.to_owned(), holds(1)]);
    // The same holders: reused, with the same words.
    let again = bind("B", "b-second.vcf", "KIT1", "b1");
    assert_eq!(warned(&again), warned(&first));
    bind("A", "a-new.vcf", "A", "a2");
    bind("C", "c.vcf", "KIT1", "c1");
    for _ in 0..2 {
        let o = bind("B", "b-second.vcf", "KIT1", "b1");
        assert_eq!(warned(&o), [own.to_owned(), holds(3)]);
        assert_eq!(o.status, Status::NotChecked);
    }
    bind("C", "c-new.vcf", "C", "c2");
    for _ in 0..2 {
        let o = bind("B", "b-second.vcf", "KIT1", "b1");
        assert_eq!(warned(&o), [own.to_owned()]);
        assert_eq!(o.status, Status::NotChecked);
    }
}

#[test]
fn an_input_is_bound_again_once_the_sample_it_was_not_checked_against_lets_its_label_go() {
    // B's file shares KIT1 with A and could not be checked against it: too
    // few called sites, or no sites file. A then retires the label.
    for (tag, sites, second, status, word) in [
        ("first", true, false, Status::SingleSource, "anchor"),
        ("later", true, true, Status::Verified, "same"),
        (
            "no-sites",
            false,
            false,
            Status::NotChecked,
            "anchor-unchecked",
        ),
    ] {
        let g = Genome::new(&format!("let-go-{tag}"));
        let bind = |sample: &str, name: &str, role: Role, label: &str, attempt: &str, t: &[_]| {
            let h = vcf_header(label);
            let f = g.input(name, &format!("{h}{name}"));
            let mut r = req(&g, sample, role, &f, &h);
            r.roster = Some("A\nB\n");
            r.attempt = Some(attempt);
            let mut e = ev(Some(g.sketch(&format!("{name}.somalier"))), t);
            if !sites {
                r = ns(r);
                e = no_sites();
            }
            let reused = bind::plan(&r).unwrap().already;
            (reused, bind_now(&r, &e).unwrap())
        };
        let warned = |o: &bind::Outcome| {
            let w = |n: &&String| n.starts_with("WARNING: ");
            o.notices.iter().filter(w).count()
        };
        let b = |t: &[_]| {
            if second {
                bind("B", "b.g.vcf", Role::Gvcf, "B", "b1", &[]);
            }
            bind("B", "b.vcf", Role::Vcf, "KIT1", "b1", t)
        };
        let of_b = || {
            let b = Binding::load(&g.dir, "B").unwrap();
            let i = b.inputs.iter().find(|i| i.role == "vcf").unwrap().clone();
            (i.verdict, i.unchecked.len())
        };
        bind("A", "a.vcf", Role::Vcf, "KIT1", "a1", &[]);
        let tables = [("A", "thin.pairs.tsv"), ("B", "same.pairs.tsv")];
        let (_, o) = b(&tables);
        assert_eq!((o.status, warned(&o)), (Status::NotChecked, 1), "{tag}");
        assert_eq!(of_b(), ("not-checked".to_owned(), 1), "{tag}");
        // The same file under A, reheadered: A is one person still.
        bind(
            "A",
            "a-new.vcf",
            Role::Vcf,
            "A",
            "a2",
            &[("A", "same.pairs.tsv")],
        );
        // Bound again, once: the next retry reuses what this one decided.
        for reused in [false, true, true] {
            let (already, o) = b(&tables);
            assert_eq!(already, reused, "{tag}");
            assert_eq!((o.status, warned(&o)), (status, 0), "{tag}");
            assert_eq!(of_b(), (word.to_owned(), 0), "{tag}");
        }
    }
}
