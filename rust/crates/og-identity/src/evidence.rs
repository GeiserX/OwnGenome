//! The inputs every identity decision rests on. Each is computed here and
//! nowhere else, so no two paths can disagree on it:
//!
//! - [`labels`]: the labels a sample holds, in every form a tool writes
//!   them ([`Form`]). Plan, bind, a retry, the cohort and the output check
//!   all read a sample's labels through it.
//! - [`fingerprint`]: every file `somalier extract` opens for an input: the
//!   input, each index htslib can find beside it, the reference with its
//!   `.fai` and `.gzi`, and the sites file extraction reads.
//! - [`key`]: what a saved verdict or settlement was decided on. A saved
//!   decision is reused only while its key is the current one
//!   ([`still_holds`]).
//! - [`roster`]: the run's declared samples, read from the roster file.

use std::collections::BTreeSet;
use std::fs;
use std::path::{Path, PathBuf};

use crate::IdentityError;
use crate::bind::Policy;
use crate::genotype::{Kind, Method};
use crate::record::{self, Binding, Input};

/// A tool that rewrites the sample's label in its own output.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Form {
    /// The label as it is: an input's header, or an output that copies it.
    Plain,
    /// CPSR's `--sample_id`: 3 to 40 characters; a shorter id gets `_cpsr`
    /// added, a longer one is cut to 40 (`bin/cpsr_sample_id`). A file in
    /// this form may also carry the label as it is.
    Cpsr,
}

/// CPSR's id for `label`, as `bin/cpsr_sample_id` prints it.
pub fn cpsr_id(label: &str) -> String {
    let n = label.chars().count();
    if n < 3 {
        format!("{label}_cpsr")
    } else if n > 40 {
        label.chars().take(40).collect()
    } else {
        label.to_owned()
    }
}

/// Every form a file of `form` may name `label` in.
pub fn forms(label: &str, form: Form) -> BTreeSet<String> {
    match form {
        Form::Plain => BTreeSet::from([label.to_owned()]),
        Form::Cpsr => BTreeSet::from([cpsr_id(label), label.to_owned()]),
    }
}

/// The labels a sample holds: its declared name and the labels its current
/// inputs carry ([`current`]).
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Labels {
    pub declared: String,
    /// The labels its current inputs carry, the declared name among them
    /// when an input carries it.
    pub observed: BTreeSet<String>,
}

impl Labels {
    /// A sample known only by its name: a sample folder or a roster row.
    pub fn declared_only(name: &str) -> Labels {
        Labels {
            declared: name.to_owned(),
            observed: BTreeSet::new(),
        }
    }

    /// These labels and `label`, which an input about to be bound carries.
    pub fn with(mut self, label: Option<&str>) -> Labels {
        self.observed.extend(label.map(str::to_owned));
        self
    }

    /// Every label, the declared name included.
    pub fn all(&self) -> BTreeSet<String> {
        let mut out = self.observed.clone();
        out.insert(self.declared.clone());
        out
    }

    /// Every form of every label a file of `form` may carry.
    pub fn in_form(&self, form: Form) -> BTreeSet<String> {
        self.all().iter().flat_map(|l| forms(l, form)).collect()
    }

    /// A file of `form` that names `observed` may be this sample's.
    pub fn names(&self, observed: &str, form: Form) -> bool {
        self.in_form(form).contains(observed)
    }

    /// The first label, in `form`, that both hold, if any.
    pub fn shared_with(&self, other: &Labels, form: Form) -> Option<String> {
        self.in_form(form)
            .intersection(&other.in_form(form))
            .next()
            .cloned()
    }
}

/// The inputs a sample holds now: the inputs its latest attempt staged and
/// bound. A record with no attempt (the step scripts bind one input at a
/// time) holds every input. An input an attempt left out stays in the
/// record, so it is reused when it comes back, but its label pairs the
/// sample with no one. The anchor is still the sample's genotypes for every
/// comparison ([`Binding::anchor_input`]), whether or not it is current.
pub fn current(b: &Binding) -> Vec<&Input> {
    b.inputs
        .iter()
        .filter(|input| {
            b.attempt
                .as_ref()
                .is_none_or(|a| a.inputs.contains(&input.content_sha256))
        })
        .collect()
}

/// The labels `b` holds now.
pub fn labels(b: &Binding) -> Labels {
    Labels {
        declared: b.declared.clone(),
        observed: current(b)
            .into_iter()
            .filter_map(|i| i.label.clone())
            .collect(),
    }
}

/// The sha256 of a file's bytes, or `-` when it cannot be read.
pub fn file_digest(p: &Path) -> String {
    fs::read(p).map_or_else(|_| "-".to_owned(), |b| record::sha256_hex(&b))
}

/// Every name htslib's index lookup tries for `input` (`hts_idx_getfn` in
/// hts.c): for each index type, `INPUT.EXT`, then the input's name with its
/// last extension replaced by `.EXT` (`s.bam` -> `s.bai`, `s.vcf.gz` ->
/// `s.vcf.csi`).
fn index_candidates(input: &Path) -> Vec<(String, PathBuf)> {
    let mut out = Vec::new();
    for ext in ["csi", "bai", "tbi", "crai"] {
        let mut beside = input.as_os_str().to_owned();
        beside.push(format!(".{ext}"));
        out.push((format!("+.{ext}"), PathBuf::from(beside)));
        if input.extension().is_some() {
            out.push((format!("~.{ext}"), input.with_extension(ext)));
        }
    }
    out
}

/// A sha256 over every file `somalier extract` opens for `input`, whose
/// content sha256 is `content`: each index htslib can find beside it, the
/// reference with its `.fai` and `.gzi`, and `panel`, the digest of the
/// sites file extraction reads (`bind::plan` checks that file against the
/// run's panel). `panel` `None`: no extraction runs (the run has no sites
/// file), so only the content counts.
pub fn fingerprint(
    input: &Path,
    content: &str,
    reference: Option<&Path>,
    panel: Option<&str>,
) -> Result<String, IdentityError> {
    let mut t = format!("og-identity-evidence-v1\ncontent\t{content}\n");
    if let Some(panel) = panel {
        for (k, p) in index_candidates(input) {
            if p.is_file() {
                t.push_str(&format!("index\t{k}\t{}\n", file_digest(&p)));
            }
        }
        match reference {
            Some(r) => {
                t.push_str(&format!("reference\t{}\n", record::file_sha256(r)?));
                for ext in ["fai", "gzi"] {
                    let mut side = r.as_os_str().to_owned();
                    side.push(format!(".{ext}"));
                    let side = PathBuf::from(side);
                    if side.is_file() {
                        t.push_str(&format!("reference.{ext}\t{}\n", file_digest(&side)));
                    }
                }
            }
            None => t.push_str("reference\t-\n"),
        }
        t.push_str(&format!("sites\t{panel}\n"));
    }
    Ok(record::sha256_hex(t.as_bytes()))
}

/// What a decision about an input was made on: the input's [`fingerprint`]
/// and kind, the fingerprint of the anchor it was compared with (`None`
/// for the sample's own anchor itself), the run's sites panel and the
/// method. A saved verdict or settlement is reused only while this key is
/// the current one.
pub fn key(
    input: &str,
    kind: Kind,
    anchor: Option<&str>,
    panel: Option<&str>,
    method: &str,
) -> String {
    record::sha256_hex(
        format!(
            "og-identity-key-v1\ninput\t{input}\nkind\t{}\nanchor\t{}\npanel\t{}\nmethod\t{method}\n",
            kind.as_str(),
            anchor.unwrap_or("-"),
            panel.unwrap_or("-"),
        )
        .as_bytes(),
    )
}

/// The key of a sample's anchor itself.
pub fn anchor_key(input: &str, kind: Kind, policy: &Policy) -> String {
    key(input, kind, None, policy.panel.as_deref(), "anchor")
}

/// The key of an input of kind `kind` compared with an anchor of kind
/// `anchor_kind` whose fingerprint is `anchor`. Two chips share a label
/// with no comparison, so their key leaves out the panel.
pub fn compare_key(
    input: &str,
    kind: Kind,
    anchor: &str,
    anchor_kind: Kind,
    policy: &Policy,
) -> String {
    if kind == Kind::Chip && anchor_kind == Kind::Chip {
        key(input, kind, Some(anchor), None, "chips")
    } else {
        key(
            input,
            kind,
            Some(anchor),
            policy.panel.as_deref(),
            Method::of(kind, anchor_kind).as_str(),
        )
    }
}

/// Why the verdict kept for `i` does not stand now, if so: its key is not
/// `current` (its file, an index, the reference, the sites panel, its
/// anchor or the method changed), or it was accepted under the override
/// and this run has none.
pub fn still_holds(i: &Input, current: &str, kind: Kind, policy: &Policy) -> Option<&'static str> {
    if i.kind != kind.as_str() {
        return Some(
            "the run gives it as another kind of input (its assay or header changed), so the comparison made for the old kind does not hold",
        );
    }
    if i.key.as_deref() != Some(current) {
        return Some(
            "it was decided on another file, index, reference, sites panel or anchor than this run's",
        );
    }
    if i.verdict == "unverified-override" && !policy.allow_unverified {
        return Some("it was accepted under the identity override, and this run has none");
    }
    None
}

/// The run's declared samples, from the roster file: one per line, the
/// first column. `#` lines and empty lines are skipped. A header row
/// `sample<TAB>...` is skipped only as the first line of a file with
/// columns: in a file of one column, as `IDENTITY_ROSTER` writes it,
/// `sample` is a sample's name.
pub fn roster(text: &str) -> Vec<String> {
    let mut out = Vec::new();
    let mut first = true;
    for line in text.lines() {
        let line = line.trim_end_matches('\r');
        let name = line.split('\t').next().unwrap_or("").trim();
        if name.is_empty() || name.starts_with('#') {
            continue;
        }
        let header = first && name == "sample" && line.contains('\t');
        first = false;
        if !header {
            out.push(name.to_owned());
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_one_column_roster_keeps_a_sample_named_sample() {
        assert_eq!(roster("A\nsample\n"), ["A", "sample"]);
        assert_eq!(roster("sample\nA\n"), ["sample", "A"]);
        // A samplesheet-like header row is skipped, as the first line only.
        assert_eq!(roster("sample\tvcf\nA\t/x\nsample\t/y\n"), ["A", "sample"]);
        assert_eq!(roster("# rows\n\nB\r\n"), ["B"]);
    }

    #[test]
    fn htslib_finds_an_index_under_each_of_its_names() {
        let names: Vec<String> = index_candidates(Path::new("/d/s.vcf.gz"))
            .into_iter()
            .map(|(_, p)| p.display().to_string())
            .collect();
        for want in [
            "/d/s.vcf.gz.csi",
            "/d/s.vcf.csi",
            "/d/s.vcf.gz.tbi",
            "/d/s.vcf.tbi",
            "/d/s.vcf.gz.bai",
        ] {
            assert!(names.iter().any(|n| n == want), "{want}: {names:?}");
        }
        let bam: Vec<String> = index_candidates(Path::new("/d/s.bam"))
            .into_iter()
            .map(|(_, p)| p.display().to_string())
            .collect();
        assert!(bam.iter().any(|n| n == "/d/s.bai") && bam.iter().any(|n| n == "/d/s.csi"));
    }

    #[test]
    fn two_long_names_share_one_cpsr_form() {
        let one = Labels::declared_only(&format!("{}one", "x".repeat(40)));
        let two = Labels::declared_only(&format!("{}two", "x".repeat(40)));
        assert_eq!(one.shared_with(&two, Form::Plain), None);
        assert_eq!(one.shared_with(&two, Form::Cpsr), Some("x".repeat(40)));
        let s1 = Labels::declared_only("S1");
        assert!(s1.names("S1_cpsr", Form::Cpsr) && !s1.names("S1_cpsr", Form::Plain));
        assert!(Labels::declared_only("S1_cpsr").names("S1_cpsr", Form::Cpsr));
    }
}
