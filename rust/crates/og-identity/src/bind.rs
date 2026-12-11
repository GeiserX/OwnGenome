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
//! - A comparison that ran and could not decide (too few sites or hets, a
//!   chip VCF, a holder with no record) is refused unless the operator
//!   overrides it. A variants-only VCF that shares too few called sites is
//!   the exception: it is kept as not checked ([`genotype::thin`]).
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
//! - What a sketch knows of the sites it did not call comes from the
//!   input's bytes ([`kind`]). `relate` runs without `--unknown`, so only
//!   the sites both inputs called count, and two people need a mismatch
//!   there ([`crate::genotype`]).
//! - [`Plan::token`] ties the evidence to what `plan` read: [`bind`] plans
//!   again and refuses when the token differs, so a file, a sites file, an
//!   index, the reference or an anchor that changed in between is never
//!   paired with a sketch or a table made from other bytes.
//! - Every input rests on three things computed in [`crate::evidence`]
//!   only: the labels each sample holds, the input's evidence fingerprint,
//!   and the key of each decision. A saved verdict or settlement is reused
//!   only while its key is the current one, so a changed file, index,
//!   reference, sites panel, anchor or method, or a run without the sites
//!   file, makes the decision again.
//! - The evidence carries the token it was made under: the caller passes
//!   [`Plan::sketch_prefix`] to `somalier extract --sample-prefix`, so the
//!   name the sketch stores starts with it, and `relate` writes that name
//!   and the anchor sketch's into each pairs table. [`bind`] reads them:
//!   a sketch made under another plan, or a table that does not name this
//!   input's sketch and the planned anchor's, is refused.
//! - A sample holds a label only through its current inputs, one per role:
//!   a newer file of a role replaces the older one once bound, and the
//!   anchor only when the newer file was compared with it and is the same
//!   person (it then becomes the anchor).

use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};

use crate::evidence;
use crate::genotype::{self, Kind, Method, Pairing, Side, Verdict as Gt};
use crate::header::{self, Format};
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

/// The header line chip-to-vcf writes (`scripts/chip-to-vcf.sh`).
pub const CHIP_SOURCE: &str = "##source=OwnGenome-chip-to-vcf";

/// What an input's sketch knows of the sites it did not call, by its
/// format and header, both read from its bytes ([`header::detect`]). A
/// run's claim of coverage (`og identity --assay`) plays no part: the bytes
/// alone show it, through a BAM's or CRAM's reads or a gVCF's reference
/// blocks, and a VCF without them is compared only at the sites both
/// inputs called.
pub fn kind(format: Format, header: &str) -> Kind {
    match format {
        Format::Bam | Format::Cram | Format::Gvcf => Kind::Dense,
        Format::Vcf if header.lines().any(|l| l.trim_end() == CHIP_SOURCE) => Kind::Chip,
        Format::Vcf => Kind::Vcf,
    }
}

/// One input to bind.
#[derive(Debug, Clone)]
pub struct Request<'a> {
    pub genome_dir: &'a Path,
    pub sample: &'a str,
    /// The role it was given as: a claim, checked against its bytes.
    pub role: Role,
    /// The input as the message names it, and the file every fact about it
    /// is read from.
    pub input: &'a Path,
    /// A CRAM header its caller gave (`samtools view -H`): a claim checked
    /// against the CRAM's own header, never read in its place; refused for
    /// any other file ([`header::of`]).
    pub cram_header: Option<&'a str>,
    /// The run's roster: one declared sample per line.
    pub roster: Option<&'a str>,
    /// The run that binds it, kept in the record.
    pub run: &'a str,
    /// The reference FASTA `somalier extract` reads, if any: part of the
    /// input's evidence fingerprint.
    pub reference: Option<&'a Path>,
    /// The sites file `somalier extract` reads for this input (the run's,
    /// or a copy with `chr` dropped). A run with a panel must give it: the
    /// panel is checked against its bytes, and the query read from them.
    pub sites: Option<&'a Path>,
    /// The attempt that binds it (one `identity_row`), if the caller names
    /// its attempts: the inputs one attempt binds are the sample's current
    /// ones ([`evidence::current`]).
    pub attempt: Option<&'a str>,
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
    /// Whether the pair can be related in this run ([`genotype::pairing`]):
    /// that sample has an anchor, sketched on the run's panel.
    pub pairing: Pairing,
    /// The anchor's evidence fingerprint, if that sample has an anchor.
    pub anchor_evidence: Option<String>,
    /// The key a decision of this pair is kept under ([`evidence::key`]).
    pub key: String,
}

impl Compare {
    /// `somalier relate` is to run for this pair: the one rule
    /// ([`genotype::pairing`]) says it can be related.
    pub fn runs(&self) -> bool {
        self.pairing == Pairing::Relate
    }

    /// The method `og identity plan` prints: `none` for sketches on two
    /// panels.
    pub fn method_shown(&self, kind: Kind) -> Method {
        genotype::method_shown(self.pairing, kind, self.kind)
    }
}

/// What binding an input needs.
#[derive(Debug, Clone, PartialEq)]
pub struct Plan {
    pub label: Option<String>,
    pub verdict: Verdict,
    pub kind: Kind,
    pub stamp: Stamp,
    /// The input's evidence fingerprint ([`evidence::fingerprint`]).
    pub evidence: String,
    /// The key its own verdict is decided on: as the sample's anchor, or
    /// compared with it.
    pub key: String,
    /// Bound already, with the same stamp, by a decision that still stands:
    /// nothing more to do.
    pub already: bool,
    /// Bound before with the same stamp, by a decision this run makes
    /// again: why.
    pub again: Option<&'static str>,
    /// The sample has no anchor yet: this input sets it.
    pub first: bool,
    pub compare: Vec<Compare>,
    /// A sha256 over what the plan read: the input's stamp and evidence
    /// fingerprint, the policy, the label decision and each comparison's
    /// key and sketch. [`bind`] takes it back in [`Evidence::token`].
    pub token: String,
}

impl Plan {
    /// A sketch of the input is wanted: for the anchor, or to compare.
    pub fn wants_sketch(&self) -> bool {
        !self.already && (self.first || self.compare.iter().any(Compare::runs))
    }

    /// What the name the input's sketch stores starts with:
    /// `og-<first 32 hex of the token>-`, for `somalier extract
    /// --sample-prefix`.
    pub fn sketch_prefix(&self) -> String {
        format!("og-{}-", &self.token[..32])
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
    /// anchor, by that sample's name: related without `--unknown`, so it
    /// counts only the sites both inputs called.
    pub pairs: BTreeMap<String, String>,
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
    /// No comparison ran (no sites file when an input was bound), or one
    /// ran on too few sites to tell (a variants-only VCF that shares fewer
    /// called sites than [`crate::MIN_IDENTITY_SITES`] with the other
    /// input): labels only.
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
                "NOT CHECKED: the genotypes were not compared, or too few sites were to tell; only the labels were read. Without somalier's sites file, install it (setup.sh --sample-qc-data) and pass --somalier_sites (SOMALIER_SITES for the scripts); for a VCF that lists only its variant calls, give the gVCF, BAM or CRAM for a full check"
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

    /// The status of a sample's record, over its current inputs
    /// ([`evidence::current`]): an input the latest attempt left out shows
    /// nothing about this run.
    pub fn of(b: &Binding) -> Status {
        let current = evidence::current(b);
        if current.iter().any(|i| i.verdict == "unverified-override") {
            Status::InconclusiveOverride
        } else if b.anchor_input().is_none_or(|a| a.sketch.is_none())
            || current.iter().any(|i| i.verdict == "not-checked")
        {
            Status::NotChecked
        } else if current.iter().any(|i| i.verdict == "same") {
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

/// The WARNING of an input bound with no comparison: the run has no
/// sites file.
pub fn not_checked_warning(sample: &str, input: &str, whom: &str) -> String {
    format!(
        "WARNING: sample '{sample}': {input} was not checked against {whom}: the run has no somalier sites file. Its label was read; its genotypes were not compared, and every report shows the sample as not checked. To turn the check on, install the sites file (./scripts/setup.sh --sample-qc-data) and pass it with --somalier_sites (SOMALIER_SITES for the scripts)."
    )
}

/// The WARNING of an input compared on too few sites: a pair with a
/// variants-only VCF that shares `sites` called sites, fewer than the
/// minimum ([`genotype::thin`]).
pub fn thin_warning(sample: &str, input: &str, whom: &str, sites: i128) -> String {
    format!(
        "WARNING: sample '{sample}': {input} was not checked against {whom}: a VCF lists only its variant calls, so og compares it only at the sites both inputs called, and they share {} of the {} a check needs. It is kept as not checked, and every report shows the sample so. Give the sample's gVCF, BAM or CRAM for a full check.",
        crate::thousands(sites),
        crate::thousands(crate::MIN_IDENTITY_SITES)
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

/// The input being bound as one side of a pairing: sketched now, on the
/// run's panel.
fn this_side(kind: Kind, policy: &Policy) -> Side<'_> {
    Side {
        kind,
        anchored: true,
        sketched: true,
        panel: policy.panel.as_deref(),
    }
}

/// A sample's anchor as one side of a pairing, as its record keeps it.
pub fn anchor_side(b: &Binding) -> Side<'_> {
    match b.anchor_input() {
        Some(a) => Side {
            kind: Kind::parse(&a.kind).unwrap_or(Kind::Dense),
            anchored: true,
            sketched: a.sketch.is_some(),
            panel: a.panel.as_deref(),
        },
        None => Side::NONE,
    }
}

/// The anchor of `b` as a comparison for an input of kind `kind` whose
/// evidence fingerprint is `ev`.
fn anchor_compare(
    genome_dir: &Path,
    b: &Binding,
    own: bool,
    kind: Kind,
    ev: &str,
    policy: &Policy,
) -> Option<Compare> {
    let a = b.anchor_input()?;
    let side = anchor_side(b);
    let anchor_ev = a
        .evidence
        .clone()
        .unwrap_or_else(|| a.content_sha256.clone());
    Some(Compare {
        with: b.declared.clone(),
        own,
        sketch: a
            .sketch
            .as_ref()
            .map(|s| record::dir(genome_dir, &b.declared).join(s)),
        kind: side.kind,
        method: Method::of(kind, side.kind),
        pairing: genotype::pairing(policy.panel.as_deref(), this_side(kind, policy), side),
        key: evidence::compare_key(ev, kind, &anchor_ev, side.kind, own, policy),
        anchor_evidence: Some(anchor_ev),
    })
}

/// [`Plan::token`]: a sha256 over every fact the plan's comparisons rest
/// on: the input's evidence fingerprint (its index, the reference and the
/// sites file extraction reads among them), each comparison's key and the
/// anchor sketch's bytes.
fn token(req: &Request, p: &Plan) -> String {
    let mut t = format!(
        "og-identity-plan-v5\nsample\t{}\nrole\t{}\nstamp\t{}\t{}\t{}\nevidence\t{}\nkey\t{}\nlabel\t{:?}\nverdict\t{:?}\nkind\t{}\npanel\t{:?}\nallow\t{}\nalready\t{}\nagain\t{:?}\nfirst\t{}\n",
        req.sample,
        req.role.as_str(),
        p.stamp.size,
        p.stamp.header_sha256,
        p.stamp.content_sha256,
        p.evidence,
        p.key,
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
            "compare\t{}\t{}\t{}\t{}\t{:?}\t{}\t{}\n",
            c.with,
            c.own,
            c.kind.as_str(),
            c.method.as_str(),
            c.pairing,
            c.key,
            c.sketch
                .as_deref()
                .map_or_else(|| "-".to_owned(), evidence::file_digest),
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
    // Every fact comes from the bytes: the format (the role is a claim
    // checked against it) and the header, a CRAM's only from its sidecar.
    let (format, header) = header::of(req.sample, req.input, req.role, req.cram_header)?;
    let label = if format.is_alignment() {
        label::alignment_label(req.sample, &input, &header)?
    } else {
        Some(label::vcf_label(req.sample, &input, &header)?)
    };
    let mut binding = Binding::load(req.genome_dir, req.sample)?;
    binding.begin(req.attempt);
    let others = record::others(req.genome_dir, req.sample, req.roster)?;
    let kind = kind(format, &header);
    let stamp = Stamp::of(req.input, header.as_bytes())?;
    // The sites file extraction reads must be the run's panel: a copy made
    // for another panel would sketch other loci under this one's name.
    if let (Some(panel), Some(sites)) = (&req.policy.panel, req.sites)
        && record::panel_digest(sites)? != *panel
    {
        return Err(IdentityError::Io(format!(
            "sample '{}': the somalier sites file read for {input} is not the run's sites file; nothing was bound. Run again.",
            req.sample
        )));
    }
    // What extraction queries: the sites file's contig names exactly as
    // written, so a copy that drops `chr` reads other records under the
    // same layout. Both come from the file's bytes: a panel with no file
    // to read it from is refused.
    let query = match (&req.policy.panel, req.sites) {
        (Some(_), Some(sites)) => Some(record::query_digest(sites)?),
        (Some(_), None) => {
            return Err(IdentityError::Io(format!(
                "sample '{}': the run has a somalier sites panel, but no sites file was given for {input}; og reads the panel and the query from that file's bytes. Nothing was bound.",
                req.sample
            )));
        }
        (None, _) => None,
    };
    let ev = evidence::fingerprint(
        req.input,
        &stamp.content_sha256,
        req.reference,
        query.as_deref(),
    )?;
    // The key this input's own verdict rests on: as the anchor, or compared
    // with the sample's anchor.
    let own_key = |b: &Binding| match b.anchor_input() {
        Some(a) => evidence::compare_key(
            &ev,
            kind,
            a.evidence.as_deref().unwrap_or(&a.content_sha256),
            Kind::parse(&a.kind).unwrap_or(Kind::Dense),
            true,
            &req.policy,
        ),
        None => evidence::anchor_key(&ev, kind, &req.policy),
    };
    let mut already = false;
    let mut again = None;
    if let Some(i) = binding.bound(req.role.as_str(), &stamp) {
        let current = if binding.anchor == Some(i) {
            evidence::anchor_key(&ev, kind, &req.policy)
        } else {
            own_key(&binding)
        };
        match evidence::still_holds(&binding.inputs[i], &current, kind, &req.policy) {
            None => already = true,
            Some(why) => {
                binding.forget(i);
                again = Some(why);
            }
        }
    }
    let (base, holders) = label::decide(
        req.sample,
        &input,
        label.as_deref(),
        &evidence::labels(&binding),
        &others,
    )?;
    // A holder of a label this sample holds is compared again unless the
    // pairing was settled under the current key: this input, the holder's
    // current anchor, the run's panel and method.
    let mut open = Vec::new();
    for h in holders {
        let theirs = Binding::load(req.genome_dir, &h)?;
        let settled = anchor_compare(req.genome_dir, &theirs, false, kind, &ev, &req.policy)
            .is_some_and(|c| binding.settled_with(&h, &c.key));
        if !settled {
            open.push(h);
        }
    }
    let verdict = if open.is_empty() {
        base
    } else {
        Verdict::Shared(open)
    };
    // A bound input is reused only while every holder is settled: a holder
    // that came since, or whose anchor changed, is compared with it again.
    // A run with no sites file can compare nothing: an input it bound as
    // not checked, under the same key, stays not checked.
    if already
        && matches!(verdict, Verdict::Shared(_))
        && let Some(i) = binding.bound(req.role.as_str(), &stamp)
        && !(req.policy.panel.is_none() && binding.inputs[i].verdict == "not-checked")
    {
        binding.forget(i);
        already = false;
        again = Some(
            "another sample holds one of its labels, and it was not compared with that sample's current files",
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
            &ev,
            &req.policy,
        ));
        if let Verdict::Shared(holders) = &verdict {
            for other in holders {
                let b = Binding::load(req.genome_dir, other)?;
                // A sample known only by its folder has no anchor yet.
                compare.push(
                    anchor_compare(req.genome_dir, &b, false, kind, &ev, &req.policy).unwrap_or(
                        Compare {
                            with: other.clone(),
                            own: false,
                            sketch: None,
                            kind: Kind::Dense,
                            method: Method::of(kind, Kind::Dense),
                            pairing: genotype::pairing(
                                req.policy.panel.as_deref(),
                                this_side(kind, &req.policy),
                                Side::NONE,
                            ),
                            anchor_evidence: None,
                            key: evidence::compare_key(
                                &ev,
                                kind,
                                "-",
                                Kind::Dense,
                                false,
                                &req.policy,
                            ),
                        },
                    ),
                );
            }
        }
    }
    let key = own_key(&binding);
    let mut plan = Plan {
        label,
        verdict,
        kind,
        stamp,
        evidence: ev,
        key,
        already,
        again,
        first,
        compare,
        token: String::new(),
    };
    plan.token = token(req, &plan);
    Ok((plan, binding))
}

/// Refuses evidence not made under `p`: a sketch whose stored name does
/// not carry the plan's token, and a pairs table that does not name the
/// input's sketch and the planned anchor's. Only a comparison
/// that runs reads a table.
fn check_evidence(
    req: &Request,
    p: &Plan,
    ev: &Evidence,
    input: &str,
) -> Result<(), IdentityError> {
    let prefix = p.sketch_prefix();
    let stale = |what: String| IdentityError::Stale {
        sample: req.sample.to_owned(),
        input: input.to_owned(),
        what,
    };
    let input_id = match &ev.sketch {
        Some(s) => {
            let id = record::sketch_id(s)?;
            if !id.starts_with(&prefix) {
                return Err(stale("sketch".into()));
            }
            Some(id)
        }
        None => None,
    };
    let is_input = |n: &str| match &input_id {
        Some(id) => n == id,
        None => n.starts_with(&prefix),
    };
    for c in p.compare.iter().filter(|c| c.runs()) {
        let Some(anchor_sketch) = &c.sketch else {
            continue;
        };
        let anchor_id = record::sketch_id(anchor_sketch)?;
        let Some(text) = ev.pairs.get(&c.with) else {
            continue;
        };
        let (a, b) = genotype::pair_names(text)?;
        if !((is_input(&a) && b == anchor_id) || (is_input(&b) && a == anchor_id)) {
            return Err(stale(format!("pairs table for sample '{}'", c.with)));
        }
    }
    Ok(())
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
        // Reused: it is one of the inputs this attempt holds. A bind with
        // no attempt ends the saved one, so every input is current again:
        // the record is written either way.
        binding.in_attempt(&p.stamp.content_sha256);
        binding.save(req.genome_dir)?;
        return Ok(Outcome {
            label: p.label,
            verdict: p.verdict,
            kind: p.kind,
            status: Status::of(&binding),
            notices,
        });
    }
    check_evidence(req, &p, ev, &input)?;
    if let Some(why) = p.again {
        notices.push(format!(
            "NOTICE: sample '{}': {input} is bound again: {why}",
            req.sample
        ));
    }
    let label_text = p.label.clone().unwrap_or_default();
    let mut overridden = false;
    let mut not_run = Vec::new();
    let mut thin = Vec::new();
    let mut same_as_anchor = false;
    let mut settled = Vec::new();
    let settlement = |c: &Compare, how: &str| Settled {
        with: c.with.clone(),
        how: how.to_owned(),
        panel: (how != "chips").then(|| req.policy.panel.clone()).flatten(),
        key: c.key.clone(),
    };
    for c in &p.compare {
        let other = (!c.own).then(|| c.with.clone());
        let unverified = |why: Unsure| IdentityError::Unverified {
            sample: req.sample.to_owned(),
            input: input.clone(),
            other: other.clone(),
            why,
        };
        // Two samples' chips share a placeholder with no comparison: the
        // one exception ([`genotype::chips_share`]).
        if genotype::chips_share(c.own, p.kind, c.kind) {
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
        // One rule decided at plan whether the pair is related: without a
        // sites file nothing runs and nothing is refused; with one, a
        // pairing no comparison can settle is inconclusive
        // ([`genotype::pairing`]).
        let verdict = match c.pairing {
            Pairing::NoSites => {
                not_run.push(whom);
                continue;
            }
            Pairing::Cannot(why) => Err(why),
            Pairing::Relate => {
                let Some(text) = ev.pairs.get(&c.with) else {
                    return Err(IdentityError::Io(format!(
                        "sample '{}': no somalier comparison of {input} with sample '{}' was given (og identity bind needs --pairs {}=PAIRS.tsv, or --no-sites when the run has no sites file)",
                        req.sample, c.with, c.with
                    )));
                };
                let v = genotype::from_pairs(text)?;
                // A variants-only VCF on too few called sites: not
                // checked, never verified and never refused for it.
                if let Some(n) = genotype::thin(&v, p.kind, c.kind) {
                    thin.push((whom, n));
                    continue;
                }
                match v {
                    Gt::Inconclusive { .. } => Err(v.unsure().expect("inconclusive")),
                    v => Ok(v),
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
    for whom in &not_run {
        notices.push(not_checked_warning(req.sample, &input, whom));
    }
    for (whom, n) in &thin {
        notices.push(thin_warning(req.sample, &input, whom, *n));
    }
    let role = req.role.as_str();
    // The newer file of a role replaces the anchor only when it was
    // compared with it and is the same person; it then becomes the anchor.
    let replaces_anchor = same_as_anchor
        && !overridden
        && not_run.is_empty()
        && thin.is_empty()
        && ev.sketch.is_some()
        && binding.anchor_input().is_some_and(|a| a.role == role);
    let mut sketch = None;
    if (p.first || replaces_anchor)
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
    } else if !not_run.is_empty() || !thin.is_empty() {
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
        // Every later input is compared with the anchor, so this is not
        // reached; were it, nothing showed the input is the person's.
        "not-checked"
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
            Verdict::Shared(_) if l != req.sample => {
                binding.add_alias(l, req.role.as_str(), req.run);
            }
            _ => {}
        }
    }
    for s in settled {
        binding.settle(s);
    }
    // One current file per role: the older ones of this role go, the anchor
    // only when this file replaces it. Their labels and settlements go
    // with them.
    let mut gone_sketch = None;
    let mut i = 0;
    while i < binding.inputs.len() {
        if binding.inputs[i].role == role && (binding.anchor != Some(i) || replaces_anchor) {
            if let Some(s) = binding.forget(i) {
                gone_sketch = Some(s);
            }
        } else {
            i += 1;
        }
    }
    // The key its verdict rests on: as the anchor it now is, or compared
    // with the sample's anchor.
    let key = if p.first || replaces_anchor {
        evidence::anchor_key(&p.evidence, p.kind, &req.policy)
    } else {
        p.key.clone()
    };
    binding.inputs.push(Input {
        role: role.to_owned(),
        kind: p.kind.as_str().to_owned(),
        path: input,
        size: p.stamp.size,
        header_sha256: p.stamp.header_sha256.clone(),
        content_sha256: p.stamp.content_sha256.clone(),
        label: p.label.clone(),
        verdict: verdict_word.to_owned(),
        sketch: sketch.clone(),
        panel: req.policy.panel.clone(),
        evidence: Some(p.evidence.clone()),
        key: Some(key),
        run: req.run.to_owned(),
    });
    if p.first || replaces_anchor {
        binding.anchor = Some(binding.inputs.len() - 1);
    }
    binding.in_attempt(&p.stamp.content_sha256);
    binding.save(req.genome_dir)?;
    // The replaced anchor's sketch is no longer anyone's.
    if let Some(old) = gone_sketch
        && sketch.as_deref() != Some(old.as_str())
    {
        let _ = fs::remove_file(record::dir(req.genome_dir, req.sample).join(old));
    }
    Ok(Outcome {
        label: p.label,
        verdict: p.verdict,
        kind: p.kind,
        status: Status::of(&binding),
        notices,
    })
}
