//! Binding an input to a sample: the label rules, the stamp and the genotype
//! rule, in two calls.
//!
//! [`plan`] reads the label, refuses a transposition, and says what the
//! genotype rule needs: nothing (the input is bound already: same stamp,
//! and its decision still stands under the run's [`Policy`]), or a sketch
//! of the input, compared with each listed anchor sketch by the listed
//! [`Method`]. The caller runs `somalier extract` and
//! `somalier relate` (in their image) and calls [`bind`] with the sketch and
//! the pairs tables. [`bind`] plans again, decides, and writes the record.
//!
//! - The first input of a sample sets its anchor.
//! - A later new input is compared with the sample's anchor: same person,
//!   or refused.
//! - A label held by another sample (an alias, or a declared name from an
//!   earlier run) is compared with that sample's anchor: a different person
//!   shares it; the same person is refused. Two chips share it with no
//!   comparison: a chip needs no genotype rule.
//! - A comparison that ran and could not decide (too few sites or hets, an
//!   exome or chip VCF, a holder with no record) is refused unless the
//!   operator overrides it.
//! - Without somalier's sites file no comparison runs: the label rules
//!   still apply, the input is accepted as not checked, and a WARNING says
//!   how to turn the check on. A refusal needs a check that ran.
//! - Sketches compare only when made on the same sites panel; an anchor
//!   sketched on another cannot settle anything.
//! - A decision made without a comparison, under the override, or on
//!   another panel is made again when the run can compare, has no override,
//!   or has another panel. A label shared with another sample is compared
//!   with it again unless it was settled (two people, or two chips) on the
//!   files both still hold. This holds for an input bound before too: a
//!   holder that came since, or whose anchor changed, reopens it.
//! - Two people need a mismatch at sites both inputs genotyped
//!   ([`crate::genotype`]): a `--unknown` comparison comes with its joint
//!   table ([`Evidence::joint`]).
//! - [`Plan::token`] ties the evidence to what `plan` read: [`bind`] plans
//!   again and refuses when the token differs, so a file, a sites file or
//!   an anchor that changed in between is never paired with a sketch or a
//!   table made from other bytes.

use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};

use crate::genotype::{self, Kind, Method, Verdict as Gt};
use crate::label::{self, Role, Verdict};
use crate::record::{self, Binding, Input, Settled, Stamp};

/// What the run compares with and allows.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Policy {
    /// The digest of the run's somalier sites panel
    /// ([`record::panel_digest`]); `None`: the run has no sites file, so no
    /// comparison can run.
    pub panel: Option<String>,
    /// The operator accepts a pairing the genotypes cannot settle.
    pub allow_unverified: bool,
}
use crate::{IdentityError, Unsure};

/// What the run says of its inputs' coverage.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Assay {
    #[default]
    Wgs,
    Exome,
}

impl Assay {
    pub fn parse(s: &str) -> Option<Assay> {
        match s {
            "wgs" => Some(Assay::Wgs),
            "exome" => Some(Assay::Exome),
            _ => None,
        }
    }
}

/// The header line chip-to-vcf writes (`scripts/chip-to-vcf.sh`).
pub const CHIP_SOURCE: &str = "##source=OwnGenome-chip-to-vcf";

/// What an input's sketch knows of hom-ref sites.
pub fn kind(role: Role, header: &str, assay: Assay) -> Kind {
    match role {
        Role::Bam | Role::Cram | Role::Gvcf => Kind::Dense,
        Role::Vcf if header.lines().any(|l| l.trim_end() == CHIP_SOURCE) => Kind::Chip,
        Role::Vcf if assay == Assay::Exome => Kind::ExomeVcf,
        Role::Vcf => Kind::WgsVcf,
    }
}

/// One input to bind.
#[derive(Debug, Clone)]
pub struct Request<'a> {
    pub genome_dir: &'a Path,
    pub sample: &'a str,
    pub role: Role,
    /// The input as the message names it, and the file its size is read from.
    pub input: &'a Path,
    /// Its header text (`samtools view -H`, or the VCF's `#` lines).
    pub header: &'a str,
    /// The run's roster: one declared sample per line.
    pub roster: Option<&'a str>,
    /// The run that binds it, kept in the record.
    pub run: &'a str,
    pub assay: Assay,
    pub policy: Policy,
}

/// One comparison the genotype rule needs.
#[derive(Debug, Clone, PartialEq)]
pub struct Compare {
    /// The sample whose anchor the input is compared with.
    pub with: String,
    /// This sample's own anchor (else another sample sharing the label).
    pub own: bool,
    /// The anchor's sketch; `None` when that anchor was bound without one.
    pub sketch: Option<PathBuf>,
    /// The anchor's kind.
    pub kind: Kind,
    /// How to relate the input's sketch with the anchor's.
    pub method: Method,
    /// That sample has an anchor (a sample known only by its folder has none).
    pub anchored: bool,
    /// The anchor's sketch, if any, was made on the run's sites panel.
    pub same_panel: bool,
    /// The content sha256 of the anchor's file, if any.
    pub anchor_content: Option<String>,
}

impl Compare {
    /// `somalier relate` is to run for this pair.
    pub fn runs(&self) -> bool {
        self.method != Method::Cannot && self.sketch.is_some() && self.same_panel
    }
}

/// What binding an input needs.
#[derive(Debug, Clone, PartialEq)]
pub struct Plan {
    pub label: Option<String>,
    pub verdict: Verdict,
    pub kind: Kind,
    pub stamp: Stamp,
    /// Bound already, with the same stamp, by a decision that still stands:
    /// nothing more to do.
    pub already: bool,
    /// Bound before with the same stamp, by a decision this run makes
    /// again: why.
    pub again: Option<&'static str>,
    /// The sample has no anchor yet: this input sets it.
    pub first: bool,
    pub compare: Vec<Compare>,
    /// A sha256 over what the plan read: the input's stamp, the policy, the
    /// label decision and each comparison's anchor and sketch. [`bind`]
    /// takes it back in [`Evidence::token`].
    pub token: String,
}

impl Plan {
    /// A sketch of the input is wanted: for the anchor, or to compare.
    pub fn wants_sketch(&self) -> bool {
        !self.already && (self.first || self.compare.iter().any(Compare::runs))
    }
}

/// What the caller ran for the genotype rule.
#[derive(Debug, Clone, Default)]
pub struct Evidence {
    /// The token of the [`plan`] the evidence was made for.
    pub token: String,
    /// The input's sketch (`somalier extract`), when one was made.
    pub sketch: Option<PathBuf>,
    /// The `somalier relate` pairs table of the input against each sample's
    /// anchor, by that sample's name.
    pub pairs: BTreeMap<String, String>,
    /// For a `--unknown` comparison, the same pair related without
    /// `--unknown`: the sites both inputs genotyped.
    pub joint: BTreeMap<String, String>,
}

/// The identity status a report shows for a sample. Each has its own code
/// and its own words, and no two read alike: a report must never show an
/// input that was not checked, or one accepted under the override, as
/// verified.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Status {
    /// Two sources were compared and are one person.
    Verified,
    /// One source, with a sketch: labels checked, nothing to compare yet.
    SingleSource,
    /// No comparison ran (no sites file when an input was bound): labels
    /// only.
    NotChecked,
    /// The genotypes could not settle a pairing, and the operator accepted
    /// it.
    InconclusiveOverride,
}

impl Status {
    pub const ALL: [Status; 4] = [
        Status::Verified,
        Status::SingleSource,
        Status::NotChecked,
        Status::InconclusiveOverride,
    ];

    /// The code in the status file, the summary and facts.
    pub fn as_str(self) -> &'static str {
        match self {
            Status::Verified => "verified",
            Status::SingleSource => "single_source",
            Status::NotChecked => "not_checked",
            Status::InconclusiveOverride => "inconclusive_override",
        }
    }

    pub fn parse(s: &str) -> Option<Status> {
        Status::ALL.into_iter().find(|v| v.as_str() == s)
    }

    /// What the status means, for the reports, og-live and the status file.
    /// Each starts with its own head word.
    pub fn words(self) -> &'static str {
        match self {
            Status::Verified => {
                "verified: somalier's genotypes show the sample's inputs are one person"
            }
            Status::SingleSource => {
                "one input: its label was read and its genotypes kept; there was no second input to compare them with"
            }
            Status::NotChecked => {
                "NOT CHECKED: the genotypes were not compared, because somalier's sites file was missing when an input was bound; only the labels were read. To check, install it (setup.sh --sample-qc-data) and pass --somalier_sites (SOMALIER_SITES for the scripts)"
            }
            Status::InconclusiveOverride => {
                "INCONCLUSIVE, accepted under the override: the genotype check could not tie the inputs to one person, and the run was told to accept them (--allow_unverified_identity, OG_IDENTITY_UNVERIFIED=accept for the scripts)"
            }
        }
    }

    /// A status the reports flag: the inputs were not shown to be one
    /// person, though there was more than one or none was sketched.
    pub fn caveat(self) -> bool {
        matches!(self, Status::NotChecked | Status::InconclusiveOverride)
    }

    /// The status of a sample's record.
    pub fn of(b: &Binding) -> Status {
        if b.inputs.iter().any(|i| i.verdict == "unverified-override") {
            Status::InconclusiveOverride
        } else if b.anchor_input().is_none_or(|a| a.sketch.is_none())
            || b.inputs.iter().any(|i| i.verdict == "not-checked")
        {
            Status::NotChecked
        } else if b.inputs.iter().any(|i| i.verdict == "same") {
            // Only a comparison of the sample's own inputs that ran and
            // passed. A shared label settled against another sample, or two
            // chips sharing one with no comparison, says nothing about this
            // sample's inputs being one person.
            Status::Verified
        } else {
            Status::SingleSource
        }
    }
}

/// Why no comparison ran for one pair.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum NotRun {
    /// The run has no sites file.
    NoSites,
    /// The anchor was bound without one, so it has no sketch.
    AnchorUnsketched,
}

/// The WARNING of an input bound with no comparison.
pub fn not_checked_warning(sample: &str, input: &str, whom: &str, unsketched: bool) -> String {
    let why = if unsketched {
        "its first input was bound without somalier's sites file, so there is no sketch to compare with"
    } else {
        "the run has no somalier sites file"
    };
    format!(
        "WARNING: sample '{sample}': {input} was not checked against {whom}: {why}. Its label was read; its genotypes were not compared, and every report shows the sample as not checked. To turn the check on, install the sites file (./scripts/setup.sh --sample-qc-data) and pass it with --somalier_sites (SOMALIER_SITES for the scripts)."
    )
}

/// What a bind did.
#[derive(Debug, Clone, PartialEq)]
pub struct Outcome {
    pub label: Option<String>,
    pub verdict: Verdict,
    pub kind: Kind,
    pub status: Status,
    /// Lines for the log: labels and relatedness only.
    pub notices: Vec<String>,
}

/// The file name a sketch keeps in the record folder.
fn sketch_name(role: Role, stamp: &Stamp) -> String {
    format!(
        "{}-{}-{}.somalier",
        role.as_str(),
        &stamp.content_sha256[..16],
        stamp.size
    )
}

/// Why the decision kept for `i` does not stand under `policy`, if so.
fn stale(i: &Input, policy: &Policy) -> Option<&'static str> {
    match i.verdict.as_str() {
        "anchor-unchecked" | "not-checked" if policy.panel.is_some() => {
            Some("it was bound without a genotype comparison, and this run can compare")
        }
        "unverified-override" if !policy.allow_unverified => {
            Some("it was accepted under the identity override, and this run has none")
        }
        "anchor" if policy.panel.is_some() && i.panel != policy.panel => {
            Some("its sketch was made with another somalier sites file")
        }
        _ => None,
    }
}

/// The anchor of `b` as a comparison for an input of kind `kind`.
fn anchor_compare(
    genome_dir: &Path,
    b: &Binding,
    own: bool,
    kind: Kind,
    policy: &Policy,
) -> Option<Compare> {
    let a = b.anchor_input()?;
    let anchor_kind = Kind::parse(&a.kind).unwrap_or(Kind::Dense);
    Some(Compare {
        with: b.declared.clone(),
        own,
        sketch: a
            .sketch
            .as_ref()
            .map(|s| record::dir(genome_dir, &b.declared).join(s)),
        kind: anchor_kind,
        method: Method::of(kind, anchor_kind),
        anchored: true,
        same_panel: a.sketch.is_none() || policy.panel.is_none() || a.panel == policy.panel,
        anchor_content: Some(a.content_sha256.clone()),
    })
}

/// The sha256 of a sketch file's bytes, or `-` when it cannot be read.
fn file_digest(p: &Path) -> String {
    fs::read(p).map_or_else(|_| "-".to_owned(), |b| record::sha256_hex(&b))
}

/// [`Plan::token`]: a sha256 over every fact the plan's comparisons rest
/// on.
fn token(req: &Request, p: &Plan) -> String {
    let mut t = format!(
        "og-identity-plan-v1\nsample\t{}\nrole\t{}\nstamp\t{}\t{}\t{}\nlabel\t{:?}\nverdict\t{:?}\nkind\t{}\npanel\t{:?}\nallow\t{}\nalready\t{}\nagain\t{:?}\nfirst\t{}\n",
        req.sample,
        req.role.as_str(),
        p.stamp.size,
        p.stamp.header_sha256,
        p.stamp.content_sha256,
        p.label,
        p.verdict,
        p.kind.as_str(),
        req.policy.panel,
        req.policy.allow_unverified,
        p.already,
        p.again,
        p.first,
    );
    for c in &p.compare {
        t.push_str(&format!(
            "compare\t{}\t{}\t{}\t{}\t{}\t{}\t{:?}\t{}\n",
            c.with,
            c.own,
            c.anchored,
            c.kind.as_str(),
            c.method.as_str(),
            c.same_panel,
            c.anchor_content,
            c.sketch
                .as_deref()
                .map_or_else(|| "-".to_owned(), file_digest),
        ));
    }
    record::sha256_hex(t.as_bytes())
}

/// Reads the label, applies the label rules and says what the genotype rule
/// needs.
pub fn plan(req: &Request) -> Result<Plan, IdentityError> {
    plan_record(req).map(|(p, _)| p)
}

/// [`plan`], with the sample's record as the plan sees it: an input bound
/// before by a decision that no longer stands is dropped from it.
fn plan_record(req: &Request) -> Result<(Plan, Binding), IdentityError> {
    let input = req.input.display().to_string();
    let label = if req.role.is_alignment() {
        label::alignment_label(req.sample, &input, req.header)?
    } else {
        Some(label::vcf_label(req.sample, &input, req.header)?)
    };
    let mut binding = Binding::load(req.genome_dir, req.sample)?;
    let others = record::others(req.genome_dir, req.sample, req.roster)?;
    let verdict = label::decide(
        req.sample,
        &input,
        label.as_deref(),
        &binding.alias_labels(),
        &others,
    )?;
    let kind = kind(req.role, req.header, req.assay);
    let stamp = Stamp::of(req.input, req.header.as_bytes())?;
    let mut already = false;
    let mut again = None;
    if let Some(i) = binding.bound(req.role.as_str(), &stamp) {
        match stale(&binding.inputs[i], &req.policy) {
            None => already = true,
            Some(why) => {
                binding.forget(i);
                again = Some(why);
            }
        }
    }
    // A holder of a label this sample shares is compared again unless the
    // label was settled against it on the files both still hold.
    let verdict = match verdict {
        Verdict::Shared(holders) => {
            let mut open = Vec::new();
            for h in holders {
                let theirs = Binding::load(req.genome_dir, &h)?;
                if !label
                    .as_deref()
                    .is_some_and(|l| binding.settled_with(l, &theirs))
                {
                    open.push(h);
                }
            }
            if open.is_empty() {
                Verdict::KnownAlias
            } else {
                Verdict::Shared(open)
            }
        }
        v => v,
    };
    // A bound input is reused only while every holder of its label is
    // settled: a holder that came since, or whose anchor changed, is
    // compared with it again. Without a sites file an input already bound
    // as not checked stays so, as nothing could run.
    if already
        && matches!(verdict, Verdict::Shared(_))
        && let Some(i) = binding.bound(req.role.as_str(), &stamp)
        && !(req.policy.panel.is_none()
            && matches!(
                binding.inputs[i].verdict.as_str(),
                "not-checked" | "anchor-unchecked"
            ))
    {
        binding.forget(i);
        already = false;
        again = Some(
            "another sample holds its label, and it was not compared with that sample's current files",
        );
    }
    let first = binding.anchor.is_none();
    let mut compare = Vec::new();
    if !already {
        compare.extend(anchor_compare(
            req.genome_dir,
            &binding,
            true,
            kind,
            &req.policy,
        ));
        if let Verdict::Shared(holders) = &verdict {
            for other in holders {
                let b = Binding::load(req.genome_dir, other)?;
                // A sample known only by its folder has no anchor yet.
                compare.push(
                    anchor_compare(req.genome_dir, &b, false, kind, &req.policy).unwrap_or(
                        Compare {
                            with: other.clone(),
                            own: false,
                            sketch: None,
                            kind: Kind::Dense,
                            method: Method::of(kind, Kind::Dense),
                            anchored: false,
                            same_panel: true,
                            anchor_content: None,
                        },
                    ),
                );
            }
        }
    }
    let mut plan = Plan {
        label,
        verdict,
        kind,
        stamp,
        already,
        again,
        first,
        compare,
        token: String::new(),
    };
    plan.token = token(req, &plan);
    Ok((plan, binding))
}

/// Plans again, applies the genotype rule to `ev` and writes the record.
pub fn bind(req: &Request, ev: &Evidence) -> Result<Outcome, IdentityError> {
    let (p, mut binding) = plan_record(req)?;
    let input = req.input.display().to_string();
    // The evidence was made for another plan: the input, the sites file or
    // an anchor changed since.
    if ev.token != p.token {
        return Err(IdentityError::Changed {
            sample: req.sample.to_owned(),
            input,
        });
    }
    let mut notices = Vec::new();
    if p.already {
        return Ok(Outcome {
            label: p.label,
            verdict: p.verdict,
            kind: p.kind,
            status: Status::of(&binding),
            notices,
        });
    }
    if let Some(why) = p.again {
        notices.push(format!(
            "NOTICE: sample '{}': {input} is bound again: {why}",
            req.sample
        ));
    }
    let label_text = p.label.clone().unwrap_or_default();
    let mut overridden = false;
    let mut not_run = Vec::new();
    let mut same_as_anchor = false;
    let mut settled = Vec::new();
    let settlement = |c: &Compare, how: &str| Settled {
        with: c.with.clone(),
        theirs: c.anchor_content.clone().unwrap_or_default(),
        ours: p.stamp.content_sha256.clone(),
        how: how.to_owned(),
    };
    for c in &p.compare {
        let other = (!c.own).then(|| c.with.clone());
        let unverified = |why: Unsure| IdentityError::Unverified {
            sample: req.sample.to_owned(),
            input: input.clone(),
            other: other.clone(),
            why,
        };
        // Two chips share a placeholder with no comparison (a chip alone
        // needs no genotype rule).
        if !c.own && p.kind == Kind::Chip && c.kind == Kind::Chip {
            notices.push(format!(
                "NOTICE: sample '{}': input label '{label_text}' is also a label of '{}'; both are chips, which no genotype check can compare, so it is kept as a shared label",
                req.sample, c.with
            ));
            settled.push(settlement(c, "chips"));
            continue;
        }
        let whom = if c.own {
            "the sample's first input".to_owned()
        } else {
            format!("sample '{}', which carries the same label", c.with)
        };
        // No sites file: nothing ran, so nothing is refused.
        if req.policy.panel.is_none() {
            not_run.push((whom, NotRun::NoSites));
            continue;
        }
        let verdict = if c.method == Method::Cannot {
            Err(Unsure::Sparse)
        } else if !c.same_panel {
            Err(Unsure::Panel)
        } else {
            match (&c.sketch, ev.pairs.get(&c.with)) {
                // A pairs table is the sketch compared; the sketch itself is
                // needed only to keep as the anchor.
                (Some(_), Some(text)) => {
                    // A --unknown table counts imputed sites: two people
                    // need a mismatch at the sites both inputs genotyped.
                    let joint = match (c.method, ev.joint.get(&c.with)) {
                        (Method::Unknown, None) => {
                            return Err(IdentityError::Io(format!(
                                "sample '{}': no somalier comparison of {input} with sample '{}' without --unknown was given (og identity bind needs --joint {}=PAIRS.tsv beside --pairs)",
                                req.sample, c.with, c.with
                            )));
                        }
                        (Method::Unknown, Some(j)) => Some(j.as_str()),
                        _ => None,
                    };
                    match genotype::from_pairs(text, joint)? {
                        v @ Gt::Inconclusive { .. } => Err(v.unsure().expect("inconclusive")),
                        v => Ok(v),
                    }
                }
                _ if !c.anchored => Err(Unsure::NoAnchor),
                (None, _) => {
                    not_run.push((whom, NotRun::AnchorUnsketched));
                    continue;
                }
                (Some(_), None) => {
                    return Err(IdentityError::Io(format!(
                        "sample '{}': no somalier comparison of {input} with sample '{}' was given (og identity bind needs --pairs {}=PAIRS.tsv, or --no-sites when the run has no sites file)",
                        req.sample, c.with, c.with
                    )));
                }
            }
        };
        match (c.own, verdict) {
            (true, Ok(Gt::Same { .. })) => same_as_anchor = true,
            (true, Ok(Gt::Different { relatedness, sites })) => {
                return Err(IdentityError::NotOnePerson {
                    sample: req.sample.to_owned(),
                    input,
                    relatedness,
                    sites,
                });
            }
            (false, Ok(Gt::Same { relatedness, sites })) => {
                return Err(IdentityError::SameAsOther {
                    sample: req.sample.to_owned(),
                    input,
                    other: c.with.clone(),
                    relatedness,
                    sites,
                });
            }
            (false, Ok(Gt::Different { relatedness, sites })) => {
                notices.push(format!(
                    "NOTICE: sample '{}': input label '{label_text}' is also a label of '{}'; the genotypes show two people (relatedness {relatedness:.2} over {} sites), so it is kept as a shared label",
                    req.sample,
                    c.with,
                    crate::thousands(sites)
                ));
                settled.push(settlement(c, "different"));
            }
            (_, Ok(Gt::Inconclusive { .. })) => unreachable!("mapped to Unsure above"),
            (_, Err(why)) => {
                if !req.policy.allow_unverified {
                    return Err(unverified(why));
                }
                overridden = true;
            }
        }
    }
    if overridden {
        notices.push(format!(
            "WARNING: sample '{}': {input} was bound under the identity override; the genotypes did not show whose it is",
            req.sample
        ));
    }
    for (whom, why) in &not_run {
        notices.push(not_checked_warning(
            req.sample,
            &input,
            whom,
            *why == NotRun::AnchorUnsketched,
        ));
    }
    let mut sketch = None;
    if p.first
        && let Some(src) = &ev.sketch
    {
        let name = sketch_name(req.role, &p.stamp);
        binding.save(req.genome_dir)?;
        let dest = record::dir(req.genome_dir, req.sample).join(&name);
        fs::copy(src, &dest)
            .map_err(|e| IdentityError::Io(format!("cannot keep the sample's sketch: {e}")))?;
        sketch = Some(name);
    }
    // The word comes from the comparisons that ran: a pairing left
    // unchecked stays not checked, even on the input that sets the anchor.
    let verdict_word = if overridden {
        "unverified-override"
    } else if !not_run.is_empty() {
        "not-checked"
    } else if p.first {
        if sketch.is_some() {
            "anchor"
        } else {
            "anchor-unchecked"
        }
    } else if same_as_anchor {
        "same"
    } else {
        "known"
    };
    if let Some(l) = &p.label {
        match &p.verdict {
            Verdict::NewAlias => {
                notices.push(format!(
                    "NOTICE: sample '{}': binding input label '{l}' as an alias of '{}'",
                    req.sample, req.sample
                ));
                binding.add_alias(l, req.role.as_str(), req.run);
            }
            Verdict::Shared(_) => {
                binding.add_alias(l, req.role.as_str(), req.run);
                for s in settled {
                    binding.settle(l, s);
                }
            }
            _ => {}
        }
    }
    binding.inputs.push(Input {
        role: req.role.as_str().to_owned(),
        kind: p.kind.as_str().to_owned(),
        path: input,
        size: p.stamp.size,
        header_sha256: p.stamp.header_sha256.clone(),
        content_sha256: p.stamp.content_sha256.clone(),
        label: p.label.clone(),
        verdict: verdict_word.to_owned(),
        sketch,
        panel: req.policy.panel.clone(),
        run: req.run.to_owned(),
    });
    if p.first {
        binding.anchor = Some(binding.inputs.len() - 1);
    }
    binding.save(req.genome_dir)?;
    Ok(Outcome {
        label: p.label,
        verdict: p.verdict,
        kind: p.kind,
        status: Status::of(&binding),
        notices,
    })
}
