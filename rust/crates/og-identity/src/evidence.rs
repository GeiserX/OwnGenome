//! The inputs every identity decision rests on. Each is computed here and
//! nowhere else, so no two paths can disagree on it:
//!
//! - [`labels`]: the labels a sample holds, in every form a tool writes
//!   them ([`Form`]). Plan, bind, a retry, the cohort and the output check
//!   all read a sample's labels through it.
//! - [`fingerprint`]: every file `somalier extract` opens for an input: the
//!   input, the index htslib opens for it ([`index_of`]), the reference with
//!   its `.fai` and `.gzi`, and the sites file extraction reads.
//! - [`key`]: what a saved verdict or settlement was decided on. A saved
//!   decision is reused only while its key is the current one
//!   ([`still_holds`]).
//! - [`roster`]: the run's declared samples, read from the roster file.

use std::collections::BTreeSet;
use std::ffi::OsString;
use std::fs;
use std::io::Read;
use std::os::unix::ffi::{OsStrExt, OsStringExt};
use std::path::{Path, PathBuf};

use crate::IdentityError;
use crate::bind::Policy;
use crate::genotype::{Kind, Method};
use crate::label::Role;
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

/// htslib's marker for an index named inside a file name
/// (`FILE##idx##INDEX`, `HTS_IDX_DELIM` in hts.h).
const IDX_DELIM: &[u8] = b"##idx##";

/// The type of index htslib loads for `input` after a CSI: `.crai` for a
/// file that starts with CRAM's magic (htslib picks it by the file's
/// format, not its name), `.bai` for another alignment, `.tbi` for a VCF or
/// gVCF.
fn index_type(input: &Path, role: Role) -> &'static str {
    let mut magic = [0u8; 4];
    let cram = fs::File::open(input)
        .and_then(|mut f| f.read_exact(&mut magic))
        .is_ok()
        && &magic == b"CRAM";
    if cram {
        "crai"
    } else if role.is_alignment() {
        "bai"
    } else {
        "tbi"
    }
}

/// The index htslib opens for `input`, an input of `role`, and the form of
/// its name: htslib 1.19.1's `hts_idx_check_local` (hts.c), which
/// `sam_index_load` and `tbx_index_load` call. It is the first of these
/// that exists: `INPUT.csi` (`+.csi`); the input's name with its last
/// `.` suffix replaced by `.csi` (`~.csi`, the bare stem: `s.vcf.gz` ->
/// `s.vcf.csi`); then the same two for the input's own type
/// ([`index_type`]). htslib looks for the last `.` over the whole path, so
/// an input with no extension in a folder with one (`d.v2/s`) has the
/// bare stem `d.csi`. `None`: htslib finds no index.
/// `tests/htslib_index.rs` checks this against htslib itself on every form.
pub fn index_of(input: &Path, role: Role) -> Option<(String, PathBuf)> {
    let name = input.as_os_str().as_bytes();
    // htslib's loop stops before the first byte: a leading `.` is no suffix.
    let stem = name
        .iter()
        .enumerate()
        .skip(1)
        .rev()
        .find(|(_, c)| **c == b'.')
        .map(|(i, _)| &name[..i]);
    for ext in ["csi", index_type(input, role)] {
        let suffix = format!(".{ext}");
        let mut forms = vec![(format!("+.{ext}"), [name, suffix.as_bytes()].concat())];
        if let Some(stem) = stem {
            forms.push((format!("~.{ext}"), [stem, suffix.as_bytes()].concat()));
        }
        for (form, bytes) in forms {
            let path = PathBuf::from(OsString::from_vec(bytes));
            // htslib's test is stat(2): a folder or a link to a file counts.
            if fs::metadata(&path).is_ok() {
                return Some((form, path));
            }
        }
    }
    None
}

/// A sha256 over every file `somalier extract` opens for `input`, an input
/// of `role` whose content sha256 is `content`: the index htslib opens for
/// it ([`index_of`]), the reference with the `.fai` and `.gzi` htslib reads
/// beside it (`fai_load`), and `panel`, the digest of the sites file
/// extraction reads (`bind::plan` checks that file against the run's
/// panel). `panel` `None`: no extraction runs (the run has no sites file),
/// so only the content counts. An input whose name holds `##idx##` is
/// refused: htslib would read the name as a file and its index, so the
/// file it opens is not the one this digest reads.
pub fn fingerprint(
    input: &Path,
    role: Role,
    content: &str,
    reference: Option<&Path>,
    panel: Option<&str>,
) -> Result<String, IdentityError> {
    if input
        .as_os_str()
        .as_bytes()
        .windows(IDX_DELIM.len())
        .any(|w| w == IDX_DELIM)
    {
        return Err(IdentityError::Io(format!(
            "{}: htslib reads a file name with ##idx## as a file and its index; rename the file",
            input.display()
        )));
    }
    let mut t = format!("og-identity-evidence-v2\ncontent\t{content}\n");
    if let Some(panel) = panel {
        match index_of(input, role) {
            Some((form, p)) => t.push_str(&format!("index\t{form}\t{}\n", file_digest(&p))),
            None => t.push_str("index\t-\n"),
        }
        match reference {
            Some(r) => {
                t.push_str(&format!("reference\t{}\n", record::file_sha256(r)?));
                for ext in ["fai", "gzi"] {
                    let mut side = r.as_os_str().to_owned();
                    side.push(format!(".{ext}"));
                    let side = PathBuf::from(side);
                    if fs::metadata(&side).is_ok() {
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
    fn htslib_opens_one_index_csi_first_then_the_inputs_own_type() {
        let d = std::env::temp_dir().join(format!("og-identity-index-{}", std::process::id()));
        let _ = fs::remove_dir_all(&d);
        fs::create_dir_all(d.join("d.v2")).unwrap();
        let vcf = d.join("s.vcf.gz");
        fs::write(&vcf, "vcf").unwrap();
        let at = |input: &Path, role| index_of(input, role).map(|(f, _)| f);
        assert_eq!(at(&vcf, Role::Vcf), None);
        for (name, form) in [
            ("s.vcf.tbi", "~.tbi"),
            ("s.vcf.gz.tbi", "+.tbi"),
            ("s.vcf.csi", "~.csi"),
            ("s.vcf.gz.csi", "+.csi"),
        ] {
            fs::write(d.join(name), "i").unwrap();
            assert_eq!(at(&vcf, Role::Vcf).as_deref(), Some(form), "{name}");
        }
        // A BAM's own type is .bai, a CRAM's .crai, whatever its role says.
        let bam = d.join("s.bam");
        fs::write(&bam, "BAM").unwrap();
        fs::write(d.join("s.bai"), "i").unwrap();
        fs::write(d.join("s.bam.tbi"), "i").unwrap();
        assert_eq!(at(&bam, Role::Bam).as_deref(), Some("~.bai"));
        fs::write(&bam, "CRAM").unwrap();
        assert_eq!(at(&bam, Role::Bam), None);
        // No extension, in a folder with one: the bare stem is the folder's.
        let bare = d.join("d.v2/s");
        fs::write(&bare, "vcf").unwrap();
        fs::write(d.join("d.csi"), "i").unwrap();
        assert_eq!(
            index_of(&bare, Role::Vcf).map(|(_, p)| p),
            Some(d.join("d.csi"))
        );
        assert!(fingerprint(&d.join("s.vcf.gz##idx##x.tbi"), Role::Vcf, "c", None, None).is_err());
        let _ = fs::remove_dir_all(&d);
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
