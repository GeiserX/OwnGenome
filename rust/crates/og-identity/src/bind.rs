//! Binding an input to a sample: the label rules, the stamp and the genotype
//! rule, in two calls.
//!
//! [`plan`] reads the label, refuses a transposition, and says what the
//! genotype rule needs: nothing (the input is bound already, same stamp),
//! or a sketch of the input, compared with each listed anchor sketch by the
//! listed [`Method`]. The caller runs `somalier extract` and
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
//! - Too few sites, no sketch to compare (no sites file), or an exome or
//!   chip VCF in a comparison is refused unless the operator overrides it.

use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};

use crate::genotype::{self, Kind, Method, Verdict as Gt};
use crate::label::{self, Role, Verdict};
use crate::record::{self, Binding, Input, Stamp};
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
}

/// What binding an input needs.
#[derive(Debug, Clone, PartialEq)]
pub struct Plan {
    pub label: Option<String>,
    pub verdict: Verdict,
    pub kind: Kind,
    pub stamp: Stamp,
    /// Bound already, with the same stamp: nothing more to do.
    pub already: bool,
    /// The sample has no anchor yet: this input sets it.
    pub first: bool,
    pub compare: Vec<Compare>,
}

impl Plan {
    /// A sketch of the input is wanted: for the anchor, or to compare.
    pub fn wants_sketch(&self) -> bool {
        !self.already
            && (self.first
                || self
                    .compare
                    .iter()
                    .any(|c| c.method != Method::Cannot && c.sketch.is_some()))
    }
}

/// What the caller ran for the genotype rule.
#[derive(Debug, Clone, Default)]
pub struct Evidence {
    /// The input's sketch (`somalier extract`), when one was made.
    pub sketch: Option<PathBuf>,
    /// The `somalier relate` pairs table of the input against each sample's
    /// anchor, by that sample's name.
    pub pairs: BTreeMap<String, String>,
    /// The operator accepts a pairing the genotypes cannot settle.
    pub allow_unverified: bool,
}

/// The identity status a report shows for a sample.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Status {
    /// Two sources were compared and are one person.
    Checked,
    /// One source, with a sketch: labels checked, nothing to compare yet.
    SingleSource,
    /// No sketch (no sites file): labels only.
    NotChecked,
    /// The operator accepted a pairing the genotypes could not settle.
    Override,
}

impl Status {
    pub fn as_str(self) -> &'static str {
        match self {
            Status::Checked => "checked",
            Status::SingleSource => "single_source",
            Status::NotChecked => "not_checked",
            Status::Override => "override",
        }
    }

    /// The status of a sample's record.
    pub fn of(b: &Binding) -> Status {
        if b.inputs.iter().any(|i| i.verdict == "unverified-override") {
            Status::Override
        } else if b.anchor_input().is_none_or(|a| a.sketch.is_none()) {
            Status::NotChecked
        } else if b.inputs.iter().any(|i| i.verdict == "same") || b.aliases.iter().any(|a| a.shared)
        {
            Status::Checked
        } else {
            Status::SingleSource
        }
    }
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
        &stamp.header_sha256[..16],
        stamp.size
    )
}

/// The anchor of `b` as a comparison for an input of kind `kind`.
fn anchor_compare(genome_dir: &Path, b: &Binding, own: bool, kind: Kind) -> Option<Compare> {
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
    })
}

/// Reads the label, applies the label rules and says what the genotype rule
/// needs.
pub fn plan(req: &Request) -> Result<Plan, IdentityError> {
    let input = req.input.display().to_string();
    let label = if req.role.is_alignment() {
        label::alignment_label(req.sample, &input, req.header)?
    } else {
        Some(label::vcf_label(req.sample, &input, req.header)?)
    };
    let binding = Binding::load(req.genome_dir, req.sample)?;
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
    let already = binding.bound(req.role.as_str(), &stamp).is_some();
    let first = binding.anchor.is_none();
    let mut compare = Vec::new();
    if !already {
        compare.extend(anchor_compare(req.genome_dir, &binding, true, kind));
        if let Verdict::Shared(holders) = &verdict {
            for other in holders {
                let b = Binding::load(req.genome_dir, other)?;
                // A sample known only by its folder has no anchor yet.
                compare.push(
                    anchor_compare(req.genome_dir, &b, false, kind).unwrap_or(Compare {
                        with: other.clone(),
                        own: false,
                        sketch: None,
                        kind: Kind::Dense,
                        method: Method::of(kind, Kind::Dense),
                        anchored: false,
                    }),
                );
            }
        }
    }
    Ok(Plan {
        label,
        verdict,
        kind,
        stamp,
        already,
        first,
        compare,
    })
}

/// Plans again, applies the genotype rule to `ev` and writes the record.
pub fn bind(req: &Request, ev: &Evidence) -> Result<Outcome, IdentityError> {
    let p = plan(req)?;
    let input = req.input.display().to_string();
    let mut binding = Binding::load(req.genome_dir, req.sample)?;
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
    let label_text = p.label.clone().unwrap_or_default();
    let mut overridden = false;
    let mut same_as_anchor = false;
    let mut shared = false;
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
            shared = true;
            continue;
        }
        let verdict = if c.method == Method::Cannot {
            Err(Unsure::Sparse)
        } else {
            match (&c.sketch, ev.pairs.get(&c.with)) {
                // A pairs table is the sketch compared; the sketch itself is
                // needed only to keep as the anchor.
                (Some(_), Some(text)) => match genotype::from_pairs(text)? {
                    v @ Gt::Inconclusive { .. } => Err(v.unsure().expect("inconclusive")),
                    v => Ok(v),
                },
                _ if !c.anchored => Err(Unsure::NoAnchor),
                _ => Err(Unsure::NoSites),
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
                shared = true;
            }
            (_, Ok(Gt::Inconclusive { .. })) => unreachable!("mapped to Unsure above"),
            (_, Err(why)) => {
                if !ev.allow_unverified {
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
    let verdict_word = if overridden {
        "unverified-override"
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
                binding.add_alias(l, req.role.as_str(), false, req.run);
            }
            Verdict::Shared(_) => binding.add_alias(l, req.role.as_str(), shared, req.run),
            _ => {}
        }
    }
    binding.inputs.push(Input {
        role: req.role.as_str().to_owned(),
        kind: p.kind.as_str().to_owned(),
        path: input,
        size: p.stamp.size,
        header_sha256: p.stamp.header_sha256.clone(),
        label: p.label.clone(),
        verdict: verdict_word.to_owned(),
        sketch,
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
