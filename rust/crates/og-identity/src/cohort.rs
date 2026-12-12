//! Labels shared within one Nextflow run. Each row is bound on its own
//! (`IDENTITY_BIND`), against the records of earlier runs only, so two rows
//! of one run that carry the same vendor placeholder have no anchor to
//! compare with yet. The cohort step reads the run's records once all rows
//! are bound and settles each such pair by the same rules as [`crate::bind`]:
//! two people share the label, one person under two rows is refused, two
//! chips share it with no comparison, and a pair the genotypes cannot
//! settle is refused unless the operator overrides it. Every pair's status
//! comes from [`pair_status`], the thin rule first: a pair with a
//! variants-only VCF that shares too few called sites is kept as not
//! checked, whether or not the two rows share a label, and both rows show
//! it. Without a sites file nothing is compared, and a shared label is kept
//! as not checked, with a WARNING. With one, a pair is related only when
//! the one rule ([`genotype::pairing`]) says so: both anchors on record and
//! sketched on the run's panel. An anchor with no sketch, or one sketched
//! on another panel, makes the pair inconclusive: refused, naming the row
//! whose first input to give again, or kept under the override.
//! [`token`] ties `decide` to the records `plan` read.
//! Both samples of a pair kept under the override, or kept unchecked, get
//! that caveat as their status ([`mark`]), as a row's own would: the
//! cohort's verdict is final before any status file is published.
//! Rows pair on the labels their current inputs carry, never on an alias a
//! replaced file once carried, and each pairs table must name the two
//! anchors' sketches. A message names the two rows by their samplesheet
//! positions, never by a sample's name or a label.

use std::collections::BTreeMap;
use std::fmt;
use std::path::{Path, PathBuf};

use crate::bind::{Status, anchor_side};
use crate::evidence::{self, Form};
use crate::genotype::{self, Kind, Method, Pairing};
use crate::pair::{self, Outcome, PairStatus, pair_status};
use crate::record::{self, Binding};
use crate::{At, IdentityError, Other, Refusal};

/// Two rows of the run: a label they share, or anchors `relate` can compare.
#[derive(Debug, Clone, PartialEq)]
pub struct Pair {
    pub a: String,
    pub b: String,
    /// The two rows' positions in the samplesheet, from 1: what a message
    /// names.
    pub rows: (usize, usize),
    /// A label both hold ([`evidence::labels`]); `None`: they share none,
    /// and the pair is related only to find one person under two rows.
    pub label: Option<String>,
    pub sketch_a: Option<PathBuf>,
    pub sketch_b: Option<PathBuf>,
    pub kinds: (Kind, Kind),
    pub method: Method,
    /// Whether the pair can be related ([`genotype::pairing`], with `b` as
    /// the side a refusal names and `a` as the other).
    pub pairing: Pairing,
    /// The evidence fingerprint of each anchor, if any.
    pub evidence_a: Option<String>,
    pub evidence_b: Option<String>,
}

impl Pair {
    /// The key of its pairs table: `A:B`.
    pub fn key(&self) -> String {
        format!("{}:{}", self.a, self.b)
    }

    /// `samplesheet rows A and B`.
    fn rows(&self) -> String {
        format!("samplesheet rows {} and {}", self.rows.0, self.rows.1)
    }
}

/// An anchor's sketch and evidence fingerprint.
fn anchor(genome_dir: &Path, b: &Binding) -> (Option<PathBuf>, Option<String>) {
    match b.anchor_input() {
        Some(a) => (
            a.sketch
                .as_ref()
                .map(|s| record::dir(genome_dir, &b.declared).join(s)),
            Some(
                a.evidence
                    .clone()
                    .unwrap_or_else(|| a.content_sha256.clone()),
            ),
        ),
        None => (None, None),
    }
}

/// Every pair of the roster's samples that share a label, each pair once,
/// and every other pair whose anchors `relate` can compare: one person
/// under two rows that share no label is found too. `active`: the digest of
/// the run's sites panel ([`record::panel_digest`]), `None` without a sites
/// file. somalier orients each site by the sites file `relate` is given, so
/// a pair whose anchors were sketched on another panel is not related.
pub fn plan(
    genome_dir: &Path,
    roster: &[String],
    active: Option<&str>,
) -> Result<Vec<Pair>, IdentityError> {
    let mut records = Vec::new();
    let mut seen = std::collections::BTreeSet::new();
    // A row named twice is one sample, never a pair with itself; it is
    // named by its first row.
    for (i, s) in roster.iter().enumerate() {
        if seen.insert(s.as_str()) {
            records.push((i + 1, Binding::load(genome_dir, s)?));
        }
    }
    let mut out = Vec::new();
    for (i, (row_a, a)) in records.iter().enumerate() {
        for (row_b, b) in &records[i + 1..] {
            let label = evidence::labels(a).shared_with(&evidence::labels(b), Form::Plain);
            let (side_a, side_b) = (anchor_side(a), anchor_side(b));
            // The one rule, as bind applies it: `b` is the side a refusal
            // names.
            let pairing = genotype::pairing(active, side_b, side_a);
            if label.is_none() && pairing != Pairing::Relate {
                continue;
            }
            let (sketch_a, evidence_a) = anchor(genome_dir, a);
            let (sketch_b, evidence_b) = anchor(genome_dir, b);
            out.push(Pair {
                a: a.declared.clone(),
                b: b.declared.clone(),
                rows: (*row_a, *row_b),
                label,
                sketch_a,
                sketch_b,
                kinds: (side_a.kind, side_b.kind),
                method: genotype::method_shown(pairing, side_a.kind, side_b.kind),
                pairing,
                evidence_a,
                evidence_b,
            });
        }
    }
    Ok(out)
}

/// A sha256 over the pairs [`plan`] found and the files they rest on:
/// each anchor's content digest and sketch bytes, and the run's panel.
/// `og identity cohort plan` prints it and `decide` refuses another.
pub fn token(pairs: &[Pair], active: Option<&str>) -> String {
    let digest = |p: &Option<PathBuf>| {
        p.as_deref().map_or_else(
            || "-".to_owned(),
            |p| std::fs::read(p).map_or_else(|_| "-".to_owned(), |b| record::sha256_hex(&b)),
        )
    };
    let mut t = format!("og-identity-cohort-v2\nactive\t{active:?}\n");
    for p in pairs {
        t.push_str(&format!(
            "pair\t{}\t{}\t{:?}\t{}\t{}\t{}\t{:?}\t{:?}\t{:?}\t{}\t{}\n",
            p.a,
            p.b,
            p.label,
            p.kinds.0.as_str(),
            p.kinds.1.as_str(),
            p.method.as_str(),
            p.pairing,
            p.evidence_a,
            p.evidence_b,
            digest(&p.sketch_a),
            digest(&p.sketch_b),
        ));
    }
    record::sha256_hex(t.as_bytes())
}

/// A pair the cohort keeps: the notice for the log, and whether it was
/// kept with a caveat both samples' status must show. Only [`decide`]
/// builds one, from the pair's status [`pair_status`] gave: its fields are
/// private to this module.
#[derive(Debug, Clone, PartialEq)]
pub struct Kept {
    notice: String,
    /// `inconclusive_override` or `not_checked` for both samples, if so.
    caveat: Option<Status>,
}

impl Kept {
    /// The caveat both samples' status must show, if any.
    pub fn caveat(&self) -> Option<Status> {
        self.caveat
    }
}

/// The caveat a sample's status file takes from the cohort: the strongest
/// one [`decide`] kept for a pair of the sample. Only [`marks`] builds one,
/// from what [`decide`] kept, so a status file is written from a pair's
/// status and nothing else.
///
/// ```compile_fail,E0451
/// use og_identity::bind::Status;
/// use og_identity::cohort::Mark;
/// let forged = Mark { status: Status::Verified };
/// ```
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Mark {
    status: Status,
}

impl Mark {
    /// The caveat's status code.
    pub fn status(self) -> Status {
        self.status
    }
}

/// The caveat each sample of a kept pair takes: `inconclusive_override`
/// over `not_checked` when its pairs gave both.
pub fn marks<'a>(kept: impl IntoIterator<Item = (&'a Pair, &'a Kept)>) -> BTreeMap<String, Mark> {
    let mut out: BTreeMap<String, Mark> = BTreeMap::new();
    for (p, k) in kept {
        let Some(status) = k.caveat else {
            continue;
        };
        for s in [&p.a, &p.b] {
            let m = out.entry(s.clone()).or_insert(Mark { status });
            if rank(status) > rank(m.status) {
                m.status = status;
            }
        }
    }
    out
}

impl std::ops::Deref for Kept {
    type Target = str;
    fn deref(&self) -> &str {
        &self.notice
    }
}

impl fmt::Display for Kept {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.notice)
    }
}

/// The pairs table `relate` wrote for a pair the one rule relates; `None`
/// for one it does not. The table must name the two anchors' sketches.
fn table<'a>(
    p: &Pair,
    tables: &'a BTreeMap<String, String>,
) -> Result<Option<&'a str>, IdentityError> {
    // The one rule decided at plan whether the pair can be related
    // ([`genotype::pairing`]).
    if p.pairing != Pairing::Relate {
        return Ok(None);
    }
    let Some(t) = tables.get(&p.key()) else {
        return Err(IdentityError::Failed(
            Refusal::new("no somalier comparison of their inputs was given (og identity cohort decide needs --pairs A:B=PAIRS.tsv for each pair cohort plan prints, or --no-sites when the run has no sites file)")
                .rows(&[p.rows.0, p.rows.1]),
        ));
    };
    let sketch = |s: &Option<PathBuf>| crate::exact::anchor_id(s.as_deref().expect("sketched"));
    let (id_a, id_b) = (sketch(&p.sketch_a)?, sketch(&p.sketch_b)?);
    if !genotype::names_pair(t, &id_a, &id_b)? {
        return Err(IdentityError::Failed(
            Refusal::new("a somalier pairs table given for them names other sketches (another run or another pair); nothing was settled. Run again.")
                .rows(&[p.rows.0, p.rows.1]),
        ));
    }
    Ok(Some(t))
}

/// Two rows that share no label: refused when their anchors are one
/// person's genotypes, unless the operator overrides it (identical twins),
/// and then both show the override; kept as not checked, with its caveat,
/// when a variants-only VCF shares too few called sites to tell; nothing to
/// say otherwise.
fn unshared(p: &Pair, status: PairStatus, allow_unverified: bool) -> Result<Kept, IdentityError> {
    match status.outcome() {
        Outcome::Same { relatedness, sites } if allow_unverified => Ok(Kept {
            notice: format!(
                "WARNING: {}: their inputs are one person's genotypes (relatedness {relatedness:.2} over {} sites) under two rows, and were kept under the identity override; both show the status {}",
                p.rows(),
                crate::thousands(sites),
                Status::InconclusiveOverride.as_str()
            ),
            caveat: Some(Status::InconclusiveOverride),
        }),
        Outcome::Same { relatedness, sites } => Err(IdentityError::OneGenomeTwoRows {
            a: p.rows.0,
            b: p.rows.1,
            relatedness,
            sites,
        }),
        Outcome::NotChecked(caveat) => Ok(Kept {
            notice: format!(
                "WARNING: {}: their inputs were not checked for one person's genotypes under two rows: {} Both show the status {}.",
                p.rows(),
                caveat.message(),
                Status::NotChecked.as_str()
            ),
            caveat: Some(Status::NotChecked),
        }),
        _ => Ok(Kept {
            notice: String::new(),
            caveat: None,
        }),
    }
}

/// The verdict of each pair: what is kept (with an empty notice for two
/// rows that share no label and are two people), or the refusal. Whether
/// the run has the sites file, and so whether a pair was related, is the
/// pair's own [`Pair::pairing`], decided at [`plan`].
pub fn decide(
    pairs: &[Pair],
    tables: &BTreeMap<String, String>,
    allow_unverified: bool,
) -> Vec<Result<Kept, IdentityError>> {
    pairs
        .iter()
        .map(|p| decide_one(p, tables, allow_unverified))
        .collect()
}

fn decide_one(
    p: &Pair,
    tables: &BTreeMap<String, String>,
    allow_unverified: bool,
) -> Result<Kept, IdentityError> {
    let status = pair_status(pair::Evidence {
        own: false,
        kinds: p.kinds,
        pairing: p.pairing,
        table: table(p, tables)?,
    })?;
    if p.label.is_none() {
        return unshared(p, status, allow_unverified);
    }
    let kept = |notice: String| Kept {
        notice,
        caveat: None,
    };
    // `b` is the row a refusal names, `a` the other.
    let at = At {
        row: Some(p.rows.1),
        column: None,
    };
    let other = Other::Row(p.rows.0);
    match status.outcome() {
        Outcome::Chips => Ok(kept(format!(
            "NOTICE: {} share a label; both are chips, which no genotype check can compare, so it is kept as a shared label",
            p.rows()
        ))),
        // Without a sites file nothing is compared; a variants-only VCF on
        // too few called sites is not checked either. Kept, never refused
        // for it, and both rows show it.
        Outcome::NotChecked(caveat) => Ok(Kept {
            notice: format!(
                "WARNING: {} share a label, and were not checked against each other: {} The label is kept as shared; both show the status {}.",
                p.rows(),
                caveat.message(),
                Status::NotChecked.as_str()
            ),
            caveat: Some(Status::NotChecked),
        }),
        Outcome::Same { relatedness, sites } => Err(IdentityError::SameAsOther {
            at,
            other,
            relatedness,
            sites,
        }),
        Outcome::Different { relatedness, sites } => Ok(kept(format!(
            "NOTICE: {} share a label; the genotypes show two people (relatedness {relatedness:.2} over {} sites), so it is kept as a shared label",
            p.rows(),
            crate::thousands(sites)
        ))),
        // A pair the rule cannot relate (an anchor with no sketch on this
        // run's panel among them), or one relate could not settle:
        // refused, or kept under the override.
        Outcome::Unsure { why, .. } if allow_unverified => Ok(Kept {
            notice: format!(
                "WARNING: {} share a label and were kept under the identity override ({}); both show the status {}",
                p.rows(),
                why.short(),
                Status::InconclusiveOverride.as_str()
            ),
            caveat: Some(Status::InconclusiveOverride),
        }),
        Outcome::Unsure { why, .. } => Err(IdentityError::Unverified {
            at,
            other: Some(other),
            why,
        }),
    }
}

/// The caveat a cohort verdict carries over a sample's own status: the
/// override over not checked over the rest.
fn rank(s: Status) -> u8 {
    match s {
        Status::InconclusiveOverride => 2,
        Status::NotChecked => 1,
        Status::Verified | Status::SingleSource => 0,
    }
}

/// Marks a sample's status file (`<sample>.identity.tsv`, as identity_row
/// writes it) with `caveat` (`inconclusive_override` or `not_checked`)
/// unless it already shows that or a stronger one: its `identity` and
/// `note` rows become the caveat's code and words, every other row is kept.
/// It always gets a `cohort` row with the strongest caveat the cohort gave
/// it, even when its own status already shows it: a sample of one input
/// whose shared label was kept unchecked is paired, not a lone source, and
/// the run log warns for it. Called for both samples of each pair the
/// cohort kept with a caveat, so a report never shows them as one input or
/// verified, even when the row's own inputs were verified. Returns the
/// status the file shows.
pub fn mark(path: &Path, caveat: Mark) -> Result<Status, IdentityError> {
    let caveat = caveat.status;
    // A status file is named after its sample: no message names its path.
    let text = std::fs::read_to_string(path)
        .map_err(|e| IdentityError::Failed(Refusal::new("cannot read a status file").cause(&e)))?;
    let current = text
        .lines()
        .find_map(|l| l.strip_prefix("identity\t"))
        .ok_or_else(|| {
            IdentityError::Failed(Refusal::new("a status file has no identity row to mark"))
        })?;
    let current = Status::parse(current).ok_or_else(|| {
        IdentityError::Failed(Refusal::new(
            "a status file shows an unknown identity status",
        ))
    })?;
    let cohort = text
        .lines()
        .find_map(|l| l.strip_prefix("cohort\t"))
        .and_then(Status::parse)
        .filter(|c| rank(*c) >= rank(caveat))
        .unwrap_or(caveat);
    let shown = if rank(current) >= rank(caveat) {
        current
    } else {
        caveat
    };
    let (mut note, mut row) = (false, false);
    let mut out = String::new();
    for line in text.lines() {
        match line.split_once('\t') {
            Some(("identity", _)) => out.push_str(&format!("identity\t{}\n", shown.as_str())),
            Some(("note", _)) if shown != current => {
                note = true;
                out.push_str(&format!("note\t{}\n", shown.words()));
            }
            Some(("note", _)) => {
                note = true;
                out.push_str(line);
                out.push('\n');
            }
            Some(("cohort", _)) => {
                row = true;
                out.push_str(&format!("cohort\t{}\n", cohort.as_str()));
            }
            _ => {
                out.push_str(line);
                out.push('\n');
            }
        }
    }
    if !note {
        out.push_str(&format!("note\t{}\n", shown.words()));
    }
    if !row {
        out.push_str(&format!("cohort\t{}\n", cohort.as_str()));
    }
    og_io::write_atomic(path, out.as_bytes())
        .map_err(|e| IdentityError::Failed(Refusal::new("cannot write a status file").cause(&e)))?;
    Ok(shown)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::record::Input;
    use crate::{Unsure, Whose};

    fn tmp(tag: &str) -> PathBuf {
        let d =
            std::env::temp_dir().join(format!("og-identity-cohort-{tag}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        d
    }

    const PREFIX: &str = "og.bound-0123456789abcdef0123456789abcdef-";

    fn row(g: &Path, sample: &str, label: &str, kind: Kind) {
        let mut b = Binding::new(sample);
        b.add_alias(label, "vcf", "r");
        b.inputs.push(Input {
            role: "vcf".into(),
            kind: kind.as_str().into(),
            path: "x".into(),
            size: 1,
            header_sha256: "0".repeat(64),
            content_sha256: "0".repeat(64),
            label: Some(label.into()),
            verdict: "anchor".into(),
            sketch: Some("s.somalier".into()),
            panel: Some("p".into()),
            evidence: None,
            key: None,
            run: "r".into(),
        });
        b.anchor = Some(0);
        b.save(g).unwrap();
        // A sketch in somalier's layout, storing the sample's name in lower
        // case, as the tables below name it.
        let name = format!("{PREFIX}{}", sample.to_lowercase());
        let mut bytes = vec![2u8, name.len() as u8];
        bytes.extend_from_slice(name.as_bytes());
        std::fs::write(record::dir(g, sample).join("s.somalier"), bytes).unwrap();
    }

    const HEAD: &str = "#sample_a\tsample_b\trelatedness\tibs0\tibs2\tconcordance\thets_a\thets_b\thets_ab\tshared_hets\thom_alts_a\thom_alts_b\tshared_hom_alts\tn\tx_ibs0\tx_ibs2\texpected_relatedness\n";

    /// A pairs table of files that cover the same sites: the share of
    /// sites with equal genotypes follows the relatedness.
    fn table(rel: &str, n: &str) -> String {
        let r: f64 = rel.parse().unwrap();
        let ibs2 = (n.parse::<f64>().unwrap() * (0.5 + 0.5 * r)).round();
        format!(
            "{HEAD}{PREFIX}a\t{PREFIX}b\t{rel}\t0\t{ibs2}\t1\t2000\t2000\t1\t1\t1\t1\t1\t{n}\t0\t0\t-1\n"
        )
    }

    /// The run's sites panel in these tests.
    const P: Option<&str> = Some("p");
    const NONE: &BTreeMap<String, String> = &BTreeMap::new();

    #[test]
    fn a_pair_kept_with_a_caveat_marks_each_status_file() {
        let g = tmp("mark");
        let f = g.join("A.identity.tsv");
        let file = |st: Status| {
            format!(
                "key\tvalue\nsample\tA\nidentity\t{}\ninputs\t2\nnote\t{}\n",
                st.as_str(),
                st.words()
            )
        };
        let marked =
            |st: Status, cohort: Status| format!("{}cohort\t{}\n", file(st), cohort.as_str());
        // A row verified on its own inputs still shows the cohort's caveat.
        for own in [Status::Verified, Status::SingleSource] {
            std::fs::write(&f, file(own)).unwrap();
            assert_eq!(
                mark(
                    &f,
                    Mark {
                        status: Status::NotChecked
                    }
                )
                .unwrap(),
                Status::NotChecked
            );
            assert_eq!(
                std::fs::read_to_string(&f).unwrap(),
                marked(Status::NotChecked, Status::NotChecked)
            );
            let st = Status::InconclusiveOverride;
            assert_eq!(mark(&f, Mark { status: st }).unwrap(), st);
            assert_eq!(std::fs::read_to_string(&f).unwrap(), marked(st, st));
        }
        // The stronger caveat stays, in both rows.
        assert_eq!(
            mark(
                &f,
                Mark {
                    status: Status::NotChecked
                }
            )
            .unwrap(),
            Status::InconclusiveOverride
        );
        assert_eq!(
            std::fs::read_to_string(&f).unwrap(),
            marked(Status::InconclusiveOverride, Status::InconclusiveOverride)
        );
        // A row of one input bound without sites is not checked on its own;
        // its label kept unchecked with another row still adds the cohort
        // row, so the run warns for it, its own words kept.
        let lone =
            "key\tvalue\nsample\tA\nidentity\tnot_checked\ninputs\t1\nnote\tNOT CHECKED: own\n";
        std::fs::write(&f, lone).unwrap();
        assert_eq!(
            mark(
                &f,
                Mark {
                    status: Status::NotChecked
                }
            )
            .unwrap(),
            Status::NotChecked
        );
        assert_eq!(
            std::fs::read_to_string(&f).unwrap(),
            format!("{lone}cohort\tnot_checked\n")
        );
        // A row that shows the override on its own, kept unchecked by the
        // cohort: its status stays, the cohort row says what the cohort did.
        let own = file(Status::InconclusiveOverride);
        std::fs::write(&f, &own).unwrap();
        assert_eq!(
            mark(
                &f,
                Mark {
                    status: Status::NotChecked
                }
            )
            .unwrap(),
            Status::InconclusiveOverride
        );
        assert_eq!(
            std::fs::read_to_string(&f).unwrap(),
            format!("{own}cohort\tnot_checked\n")
        );
        std::fs::write(&f, "key\tvalue\nsample\tA\n").unwrap();
        assert!(
            mark(
                &f,
                Mark {
                    status: Status::NotChecked
                }
            )
            .is_err()
        );
        assert!(
            mark(
                &g.join("missing.identity.tsv"),
                Mark {
                    status: Status::NotChecked
                }
            )
            .is_err()
        );
        let _ = std::fs::remove_dir_all(&g);
    }

    #[test]
    fn rows_sharing_a_placeholder_are_settled_by_their_anchors() {
        let g = tmp("settle");
        row(&g, "A", "sample1", Kind::Dense);
        row(&g, "B", "sample1", Kind::Vcf);
        row(&g, "C", "KIT3", Kind::Dense);
        let roster: Vec<String> = ["A", "B", "C"].map(String::from).to_vec();
        let pairs = plan(&g, &roster, P).unwrap();
        // A:B share the label; A:C and B:C are related only to find one
        // person under two rows.
        assert_eq!(pairs.len(), 3);
        assert_eq!(
            (pairs[0].key(), pairs[0].method, pairs[0].label.as_deref()),
            ("A:B".to_owned(), Method::Plain, Some("sample1"))
        );
        assert!(pairs[1..].iter().all(|p| p.label.is_none()));
        let two = BTreeMap::from([("A:B".to_owned(), table("0.05", "6000"))]);
        assert!(
            decide(&pairs, &two, false)[0]
                .as_ref()
                .unwrap()
                .contains("the genotypes show two people")
        );
        let one = BTreeMap::from([("A:B".to_owned(), table("0.99", "6000"))]);
        let e = decide(&pairs, &one, false).remove(0).unwrap_err();
        assert!(
            e.to_string()
                .starts_with("samplesheet row 2: the file is the same person as samplesheet row 1"),
            "{e}"
        );
        // B's VCF shares too few called sites with A's anchor: kept as not
        // checked, with or without the override.
        let thin = BTreeMap::from([("A:B".to_owned(), table("0.99", "300"))]);
        for allow in [false, true] {
            let w = decide(&pairs, &thin, allow).remove(0).unwrap();
            assert_eq!(w.caveat, Some(Status::NotChecked));
            assert!(
                w.contains("they share 300 of the 1,000 a check needs"),
                "{w}"
            );
            assert!(
                w.contains("Give the gVCF, BAM or CRAM for a full check"),
                "{w}"
            );
        }
        // Two people carry no caveat.
        assert_eq!(decide(&pairs, &two, true)[0].as_ref().unwrap().caveat, None);
        let _ = std::fs::remove_dir_all(&g);
    }

    #[test]
    fn anchors_sketched_on_two_panels_cannot_be_compared() {
        let g = tmp("panels");
        row(&g, "A", "sample1", Kind::Dense);
        row(&g, "B", "sample1", Kind::Dense);
        let mut b = Binding::load(&g, "B").unwrap();
        b.inputs[0].panel = Some("another panel".into());
        b.save(&g).unwrap();
        let roster: Vec<String> = ["A", "B"].map(String::from).to_vec();
        let pairs = plan(&g, &roster, P).unwrap();
        // Nothing to relate: the shell skips method none. B, the side the
        // refusal names, holds the other panel.
        assert_eq!(pairs[0].method, Method::Cannot);
        assert!(matches!(
            decide(&pairs, NONE, false)[0],
            Err(IdentityError::Unverified {
                why: Unsure::Panel(Whose::This),
                ..
            })
        ));
        let _ = std::fs::remove_dir_all(&g);
    }

    #[test]
    fn anchors_sketched_on_another_panel_than_the_runs_are_not_related() {
        // Two rows bound in a first run on panel p; a second run gives only
        // their VCFs, already bound, on another panel (p2: a site moved).
        // Both anchors still hold sketches made on p, and relate would
        // read their counts as p2's sites: nothing to relate, cannot tell.
        let g = tmp("active");
        row(&g, "A", "sample1", Kind::Dense);
        row(&g, "B", "sample1", Kind::Dense);
        let roster: Vec<String> = ["A", "B"].map(String::from).to_vec();
        let pairs = plan(&g, &roster, Some("p2")).unwrap();
        assert_eq!(pairs[0].method, Method::Cannot);
        assert!(matches!(
            decide(&pairs, NONE, false)[0],
            Err(IdentityError::Unverified {
                why: Unsure::Panel(Whose::Both),
                ..
            })
        ));
        // The same panel: related and settled.
        let pairs = plan(&g, &roster, P).unwrap();
        assert_eq!(pairs[0].pairing, Pairing::Relate);
        let two = BTreeMap::from([("A:B".to_owned(), table("0.05", "6000"))]);
        assert!(
            decide(&pairs, &two, false)[0]
                .as_ref()
                .unwrap()
                .contains("the genotypes show two people")
        );
        let _ = std::fs::remove_dir_all(&g);
    }

    #[test]
    fn a_dense_pair_on_too_few_sites_is_inconclusive_not_thin() {
        // Two dense anchors on 300 shared sites: not a variants-only VCF,
        // so the pair is inconclusive, refused unless overridden.
        let g = tmp("dense-thin");
        row(&g, "A", "sample1", Kind::Dense);
        row(&g, "B", "sample1", Kind::Dense);
        let roster: Vec<String> = ["A", "B"].map(String::from).to_vec();
        let pairs = plan(&g, &roster, P).unwrap();
        let few = BTreeMap::from([("A:B".to_owned(), table("0.99", "300"))]);
        assert!(matches!(
            decide(&pairs, &few, false)[0],
            Err(IdentityError::Unverified {
                why: Unsure::Sites(300),
                ..
            })
        ));
        let kept = decide(&pairs, &few, true).remove(0).unwrap();
        assert!(kept.contains("identity override"), "{kept}");
        assert_eq!(kept.caveat, Some(Status::InconclusiveOverride));
        let _ = std::fs::remove_dir_all(&g);
    }

    #[test]
    fn a_table_of_other_sketches_is_refused() {
        let g = tmp("stale-table");
        row(&g, "A", "sample1", Kind::Dense);
        row(&g, "B", "sample1", Kind::Dense);
        let roster: Vec<String> = ["A", "B"].map(String::from).to_vec();
        let pairs = plan(&g, &roster, P).unwrap();
        // A table that says two people, but of A and another sample's
        // anchor: it settles nothing about B.
        let other = BTreeMap::from([(
            "A:B".to_owned(),
            table("0.05", "6000").replace(&format!("{PREFIX}b"), &format!("{PREFIX}c")),
        )]);
        let e = decide(&pairs, &other, false).remove(0).unwrap_err();
        assert!(e.to_string().contains("names other sketches"), "{e}");
        // The pair's own table, in either order, is read.
        let own = BTreeMap::from([(
            "A:B".to_owned(),
            table("0.05", "6000").replace(
                &format!("{PREFIX}a\t{PREFIX}b\t"),
                &format!("{PREFIX}b\t{PREFIX}a\t"),
            ),
        )]);
        assert!(decide(&pairs, &own, false)[0].is_ok());
        // Even a table naming the actual stored sketches cannot legitimize
        // a token-only anchor left by an earlier run.
        std::fs::write(record::dir(&g, "B").join("s.somalier"), b"\x02\x06og-p-b").unwrap();
        let old = BTreeMap::from([(
            "A:B".to_owned(),
            table("0.05", "6000").replace(&format!("{PREFIX}b"), "og-p-b"),
        )]);
        let err = decide(&pairs, &old, true).remove(0).unwrap_err();
        assert!(err.to_string().contains("lacks extraction evidence"));
        let _ = std::fs::remove_dir_all(&g);
    }

    #[test]
    fn rows_pair_on_current_labels_only() {
        let g = tmp("current");
        row(&g, "A", "sample1", Kind::Dense);
        row(&g, "B", "sample1", Kind::Dense);
        let roster: Vec<String> = ["A", "B"].map(String::from).to_vec();
        // The unchanged retry is paired again.
        assert_eq!(plan(&g, &roster, P).unwrap().len(), 1);
        // Each row's file reheadered and bound again: the old alias stays
        // in each record's history, but no current input carries it.
        for s in ["A", "B"] {
            let mut b = Binding::load(&g, s).unwrap();
            b.inputs[0].label = Some(s.into());
            b.save(&g).unwrap();
            assert!(b.aliases.iter().any(|a| a.label == "sample1"));
        }
        let pairs = plan(&g, &roster, P).unwrap();
        assert!(pairs.iter().all(|p| p.label.is_none()), "{pairs:?}");
        // Without a sites file nothing can be related: no pair at all.
        assert!(plan(&g, &roster, None).unwrap().is_empty());
        let _ = std::fs::remove_dir_all(&g);
    }

    /// Binds a second input, labelled `label`, to `sample` in attempt `a1`.
    fn second(g: &Path, sample: &str, label: &str) {
        let mut b = Binding::load(g, sample).unwrap();
        b.begin(Some("a1"));
        let mut i = b.inputs[0].clone();
        i.role = "vcf2".into();
        i.content_sha256 = format!("{sample}-2");
        i.label = Some(label.into());
        i.verdict = "known-alias".into();
        b.in_attempt(&b.inputs[0].content_sha256.clone());
        b.in_attempt(&i.content_sha256.clone());
        b.inputs.push(i);
        b.save(g).unwrap();
    }

    #[test]
    fn a_row_carrying_another_rows_declared_name_is_paired() {
        // rvg76 E4b: B's file is labelled A, A's declared name, while A's
        // own file carries a vendor kit name. The rows share A's name.
        let g = tmp("declared");
        row(&g, "A", "KIT_A", Kind::Dense);
        row(&g, "B", "A", Kind::Dense);
        let roster: Vec<String> = ["A", "B"].map(String::from).to_vec();
        let pairs = plan(&g, &roster, None).unwrap();
        assert_eq!(pairs.len(), 1, "{pairs:?}");
        assert_eq!(pairs[0].label.as_deref(), Some("A"));
        let _ = std::fs::remove_dir_all(&g);
    }

    #[test]
    fn a_retry_that_omits_a_role_pairs_on_the_inputs_it_staged() {
        // rv41: both rows once bound a VCF labelled OLDKIT beside their own
        // BAM; the retry stages only the BAMs. The rows share nothing now.
        let g = tmp("omitted");
        row(&g, "A", "KA", Kind::Dense);
        row(&g, "B", "KB", Kind::Dense);
        second(&g, "A", "OLDKIT");
        second(&g, "B", "OLDKIT");
        let roster: Vec<String> = ["A", "B"].map(String::from).to_vec();
        assert_eq!(
            plan(&g, &roster, None).unwrap()[0].label.as_deref(),
            Some("OLDKIT")
        );
        for s in ["A", "B"] {
            let mut b = Binding::load(&g, s).unwrap();
            b.begin(Some("a2"));
            b.in_attempt(&b.inputs[0].content_sha256.clone());
            b.save(&g).unwrap();
        }
        assert!(plan(&g, &roster, None).unwrap().is_empty());
        let _ = std::fs::remove_dir_all(&g);
    }

    #[test]
    fn one_genome_under_two_rows_with_no_shared_label_is_refused() {
        // Two rows, two labels, one person's genotypes: the duplicate the
        // label rule cannot see. relate already compares every pair.
        let g = tmp("duplicate");
        row(&g, "A", "KA", Kind::Dense);
        row(&g, "B", "KB", Kind::Dense);
        let roster: Vec<String> = ["A", "B"].map(String::from).to_vec();
        let pairs = plan(&g, &roster, P).unwrap();
        assert_eq!((pairs.len(), pairs[0].label.clone()), (1, None));
        let one = BTreeMap::from([("A:B".to_owned(), table("0.99", "6000"))]);
        let e = decide(&pairs, &one, false).remove(0).unwrap_err();
        assert!(matches!(e, IdentityError::OneGenomeTwoRows { .. }), "{e}");
        // Identical twins: kept under the override, with a WARNING.
        let w = decide(&pairs, &one, true).remove(0).unwrap();
        assert!(
            w.starts_with("WARNING:") && w.contains("identity override"),
            "{w}"
        );
        assert_eq!(w.caveat, Some(Status::InconclusiveOverride));
        // Two people: nothing to say.
        let two = BTreeMap::from([("A:B".to_owned(), table("0.05", "6000"))]);
        let nothing = Kept {
            notice: String::new(),
            caveat: None,
        };
        assert_eq!(decide(&pairs, &two, false)[0], Ok(nothing.clone()));
        // Two dense anchors on too few sites to tell: nothing to say; no
        // label is shared.
        let few = BTreeMap::from([("A:B".to_owned(), table("0.99", "300"))]);
        assert_eq!(decide(&pairs, &few, false)[0], Ok(nothing));
        let _ = std::fs::remove_dir_all(&g);
    }

    #[test]
    fn a_thin_pair_is_not_checked_with_or_without_a_shared_label() {
        // rv54: two rows with a variants-only VCF, whether or not they
        // share a label, at 999 called sites both called and at 1,000. The
        // thin rule comes first on every path: at 999 the pair is kept as
        // not checked, both rows show it, with or without the override; at
        // 1,000 the genotypes decide. One VCF beside a gVCF (dense) is the
        // same pair.
        let nothing = Kept {
            notice: String::new(),
            caveat: None,
        };
        for (b_label, b_kind) in [
            ("KB", Kind::Vcf),
            ("KA", Kind::Vcf),
            ("KB", Kind::Dense),
            ("KA", Kind::Dense),
        ] {
            let g = tmp("thin-pairs");
            row(&g, "A", "KA", Kind::Vcf);
            row(&g, "B", b_label, b_kind);
            let roster: Vec<String> = ["A", "B"].map(String::from).to_vec();
            let pairs = plan(&g, &roster, P).unwrap();
            assert_eq!(pairs.len(), 1);
            let shared = pairs[0].label.is_some();
            assert_eq!(shared, b_label == "KA");
            for allow in [false, true] {
                // One person's genotypes at 999 sites: not checked.
                let thin = BTreeMap::from([("A:B".to_owned(), table("0.99", "999"))]);
                let w = decide(&pairs, &thin, allow).remove(0).unwrap();
                assert_eq!(w.caveat, Some(Status::NotChecked), "{w}");
                assert!(w.starts_with("WARNING: samplesheet rows 1 and 2"), "{w}");
                assert!(
                    w.contains("they share 999 of the 1,000 a check needs")
                        && w.contains("Give the gVCF, BAM or CRAM for a full check")
                        && (w.contains("both show the status not_checked")
                            || w.contains("Both show the status not_checked")),
                    "{w}"
                );
                // At 1,000 the genotypes decide: one person under a shared
                // label is refused; under two rows with none, refused unless
                // overridden (identical twins).
                let one = BTreeMap::from([("A:B".to_owned(), table("0.99", "1000"))]);
                match decide(&pairs, &one, allow).remove(0) {
                    Err(e) => assert!(shared || !allow, "{e}"),
                    Ok(k) => {
                        assert!(!shared && allow, "{k}");
                        assert_eq!(k.caveat, Some(Status::InconclusiveOverride));
                    }
                }
                // Two people at 1,000: no caveat.
                let two = BTreeMap::from([("A:B".to_owned(), table("0.05", "1000"))]);
                let k = decide(&pairs, &two, allow).remove(0).unwrap();
                assert_eq!(k.caveat, None, "{k}");
                if !shared {
                    assert_eq!(k, nothing);
                }
            }
            let _ = std::fs::remove_dir_all(&g);
        }
    }

    #[test]
    fn the_token_changes_with_an_anchor_its_sketch_or_the_panel() {
        let g = tmp("token");
        row(&g, "A", "sample1", Kind::Dense);
        row(&g, "B", "sample1", Kind::Dense);
        let roster: Vec<String> = ["A", "B"].map(String::from).to_vec();
        let t = token(&plan(&g, &roster, P).unwrap(), P);
        assert_eq!(token(&plan(&g, &roster, P).unwrap(), P), t);
        assert_ne!(
            token(&plan(&g, &roster, Some("p2")).unwrap(), Some("p2")),
            t
        );
        // B's anchor sketched again between plan and decide.
        std::fs::write(record::dir(&g, "B").join("s.somalier"), "other").unwrap();
        assert_ne!(token(&plan(&g, &roster, P).unwrap(), P), t);
        // B's anchor replaced by another file with the same sketch bytes.
        std::fs::write(record::dir(&g, "B").join("s.somalier"), "s").unwrap();
        let mut b = Binding::load(&g, "B").unwrap();
        b.inputs[0].content_sha256 = "1".repeat(64);
        b.save(&g).unwrap();
        assert_ne!(token(&plan(&g, &roster, P).unwrap(), P), t);
        let _ = std::fs::remove_dir_all(&g);
    }

    #[test]
    fn two_chips_share_a_placeholder_and_a_chip_with_a_genome_cannot_be_settled() {
        let g = tmp("chips");
        row(&g, "A", "sample1", Kind::Chip);
        row(&g, "B", "sample1", Kind::Chip);
        row(&g, "C", "sample1", Kind::Dense);
        let roster: Vec<String> = ["A", "B", "C"].map(String::from).to_vec();
        let pairs = plan(&g, &roster, P).unwrap();
        let v = decide(&pairs, NONE, false);
        assert_eq!(pairs.len(), 3);
        assert!(v[0].as_ref().unwrap().contains("both are chips"));
        assert!(matches!(
            v[1],
            Err(IdentityError::Unverified {
                why: Unsure::Sparse,
                ..
            })
        ));
        let _ = std::fs::remove_dir_all(&g);
    }

    #[test]
    fn a_row_named_twice_is_one_sample_never_paired_with_itself() {
        let g = tmp("twice");
        row(&g, "A", "kit", Kind::Vcf);
        row(&g, "B", "kit", Kind::Vcf);
        let roster: Vec<String> = ["A", "B", "A"].map(String::from).to_vec();
        let pairs: Vec<(String, String)> = plan(&g, &roster, P)
            .unwrap()
            .into_iter()
            .map(|p| (p.a, p.b))
            .collect();
        assert_eq!(pairs, [("A".to_string(), "B".to_string())]);
        let _ = std::fs::remove_dir_all(&g);
    }

    #[test]
    fn without_a_sites_file_a_shared_placeholder_is_kept_as_not_checked() {
        let g = tmp("nosites");
        row(&g, "A", "sample1", Kind::Dense);
        row(&g, "B", "sample1", Kind::Vcf);
        let roster: Vec<String> = ["A", "B"].map(String::from).to_vec();
        let pairs = plan(&g, &roster, None).unwrap();
        // No sites file: nothing was related, and nothing is refused.
        let v = decide(&pairs, NONE, false);
        let w = v[0].as_ref().unwrap();
        assert!(
            w.starts_with("WARNING: samplesheet rows 1 and 2 share a label, and were not checked"),
            "{w}"
        );
        assert_eq!(w.caveat, Some(Status::NotChecked));
        assert!(w.contains("the run has no somalier sites file"), "{w}");
        assert!(
            w.contains("setup.sh --sample-qc-data") && w.contains("--somalier_sites"),
            "{w}"
        );
        // An anchor bound without the sites file has no sketch. When this
        // run has the file, the pairing is never let through unchecked:
        // refused, or kept under the override as inconclusive.
        let mut b = Binding::load(&g, "B").unwrap();
        b.inputs[0].sketch = None;
        b.save(&g).unwrap();
        let pairs = plan(&g, &roster, P).unwrap();
        let e = decide(&pairs, NONE, false).remove(0).unwrap_err();
        assert!(
            matches!(
                e,
                IdentityError::Unverified {
                    why: Unsure::Unsketched(Whose::This),
                    ..
                }
            ),
            "{e}"
        );
        let w = decide(&pairs, NONE, true).remove(0).unwrap();
        assert!(
            w.starts_with(
                "WARNING: samplesheet rows 1 and 2 share a label and were kept under the identity override"
            ),
            "{w}"
        );
        assert_eq!(w.caveat, Some(Status::InconclusiveOverride));
        // With the sites file and both sketches, a missing table is the
        // caller's error, never a silent pass.
        row(&g, "B", "sample1", Kind::Vcf);
        let pairs = plan(&g, &roster, P).unwrap();
        let e = decide(&pairs, NONE, false).remove(0).unwrap_err();
        assert!(e.to_string().contains("no somalier comparison"), "{e}");
        let _ = std::fs::remove_dir_all(&g);
    }

    #[test]
    fn a_refusal_names_the_row_whose_first_input_to_give_again() {
        let g = tmp("restage");
        let roster: Vec<String> = ["A", "B"].map(String::from).to_vec();
        let unsketch = |s: &str| {
            let mut b = Binding::load(&g, s).unwrap();
            b.inputs[0].sketch = None;
            b.save(&g).unwrap();
        };
        let refusal = || {
            let pairs = plan(&g, &roster, P).unwrap();
            decide(&pairs, NONE, false)
                .remove(0)
                .unwrap_err()
                .to_string()
        };
        for (missing, give) in [
            (
                vec!["A"],
                "Give the first input of samplesheet row 1 again on its row",
            ),
            (
                vec!["B"],
                "Give the first input of samplesheet row 2 again on its row",
            ),
            (
                vec!["A", "B"],
                "Give the first inputs of samplesheet row 2 and samplesheet row 1 again on their rows",
            ),
        ] {
            row(&g, "A", "sample1", Kind::Dense);
            row(&g, "B", "sample1", Kind::Dense);
            for s in &missing {
                unsketch(s);
            }
            let e = refusal();
            assert!(e.contains(give), "{missing:?}: {e}");
            // The row with its sketch is never the one named.
            for (s, r) in [("A", 1), ("B", 2)] {
                if !missing.contains(&s) {
                    assert!(!e.contains(&format!("input of samplesheet row {r}")), "{e}");
                }
            }
        }
        let _ = std::fs::remove_dir_all(&g);
    }
}
