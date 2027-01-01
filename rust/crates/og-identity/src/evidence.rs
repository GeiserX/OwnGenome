//! The inputs every identity decision rests on. Each is computed here and
//! nowhere else, so no two paths can disagree on it:
//!
//! - [`labels`]: the labels a sample holds, in every form a tool writes
//!   them ([`Form`]). Plan, bind, a retry, the cohort and the output check
//!   all read a sample's labels through it.
//! - [`fingerprint`]: every file `somalier extract` opens for an input
//!   ([`reads`], each an [`Opened`]): the input, the index htslib opens for it ([`index_of`]),
//!   the reference with its `.fai` and `.gzi`, and the exact query the
//!   sites file extraction reads makes ([`record::query_digest`]).
//!
//! Each takes its facts from the files' bytes, never from what the caller
//! declared: the format comes from the bytes ([`crate::header::detect`]),
//! and a role, a name or a sidecar header is a claim checked against them.
//! - [`key`]: what a saved verdict or settlement was decided on. A saved
//!   decision is reused only while its key is the current one
//!   ([`still_holds`]).
//! - [`roster`]: the run's declared samples, read from the roster file.

use std::collections::BTreeSet;
use std::ffi::OsString;
use std::fs;
use std::os::unix::ffi::{OsStrExt, OsStringExt};
use std::path::{Path, PathBuf};

use crate::bind::Policy;
use crate::genotype::{self, Kind, Method};
use crate::header::{self, Magic};
use crate::record::{self, Binding, Input};
use crate::{IdentityError, Refusal};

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
    /// The labels it held once and holds no more: an alias no current input
    /// carries. They pair the sample with no one. Only the output check
    /// reads them ([`Labels::ever_names`]), as a file written while the
    /// label was held still names it.
    pub retired: BTreeSet<String>,
}

impl Labels {
    /// A sample known only by its name: a sample folder or a roster row.
    pub fn declared_only(name: &str) -> Labels {
        Labels {
            declared: name.to_owned(),
            observed: BTreeSet::new(),
            retired: BTreeSet::new(),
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

    /// A file of `form` that names `observed` may be this sample's, or may
    /// have been written while it held a label it has since retired.
    pub fn ever_names(&self, observed: &str, form: Form) -> bool {
        self.names(observed, form)
            || self
                .retired
                .iter()
                .any(|l| forms(l, form).contains(observed))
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

/// The labels `b` holds now, and those it has retired: every alias it was
/// given, and the label of every input, that no current input carries.
pub fn labels(b: &Binding) -> Labels {
    let observed: BTreeSet<String> = current(b)
        .into_iter()
        .filter_map(|i| i.label.clone())
        .collect();
    let retired = b
        .aliases
        .iter()
        .map(|a| &a.label)
        .chain(b.inputs.iter().filter_map(|i| i.label.as_ref()))
        .filter(|l| !observed.contains(*l))
        .cloned()
        .collect();
    Labels {
        declared: b.declared.clone(),
        observed,
        retired,
    }
}

/// The sha256 of a file's bytes, or `-` when it cannot be read.
pub fn file_digest(p: &Path) -> String {
    fs::read(p).map_or_else(|_| "-".to_owned(), |b| record::sha256_hex(&b))
}

/// htslib's marker for an index named inside a file name
/// (`FILE##idx##INDEX`, `HTS_IDX_DELIM` in hts.h).
const IDX_DELIM: &[u8] = b"##idx##";

/// The type of index htslib loads for `input` after a CSI, by the file's
/// bytes as htslib picks it ([`header::magic`]): `.crai` for a CRAM, `.bai`
/// for a BAM, `.tbi` for anything else (a VCF). The role the input was
/// given as plays no part.
fn index_type(input: &Path) -> &'static str {
    match header::magic(input) {
        Ok(Magic::Cram) => "crai",
        Ok(Magic::Bam) => "bai",
        _ => "tbi",
    }
}

/// The index htslib opens for `input`, and the form of its name: htslib's
/// `hts_idx_check_local` (hts.c), which `sam_index_load` and
/// `tbx_index_load` call. It is the first of these that exists:
/// `INPUT.csi` (`+.csi`); the input's name with its last `.` suffix
/// replaced by `.csi` (`~.csi`, the bare stem: `s.vcf.gz` -> `s.vcf.csi`);
/// then the same two for the input's own type (`index_type`). htslib
/// looks for the last `.` over the whole path, so an input with no
/// extension in a folder with one (`d.v2/s`) has the bare stem `d.csi`.
/// `None`: htslib finds no index. `tests/test_identity_somalier_index.sh`
/// checks it against the pinned somalier build itself, on every form;
/// `tests/htslib_index.rs` against og's own htslib.
pub fn index_of(input: &Path) -> Option<(String, PathBuf)> {
    let name = input.as_os_str().as_bytes();
    // htslib's loop stops before the first byte: a leading `.` is no suffix.
    let stem = name
        .iter()
        .enumerate()
        .skip(1)
        .rev()
        .find(|(_, c)| **c == b'.')
        .map(|(i, _)| &name[..i]);
    for ext in ["csi", index_type(input)] {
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

/// One thing `somalier extract` reads for an input, as its fingerprint
/// holds it: `what` (`content`, `index`, `reference`, `reference.fai`,
/// `reference.gzi`, `sites`), the form of its name (an index's, else `-`),
/// the file (`None` for the query, or an index that is missing) and its
/// digest (`-` when nothing is there).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Opened {
    pub what: &'static str,
    pub form: String,
    pub path: Option<PathBuf>,
    pub digest: String,
}

/// Every file `somalier extract` opens for `input`, whose content sha256 is
/// `content`: the index htslib opens for it ([`index_of`]), the reference
/// with the `.fai` and `.gzi` htslib reads beside it (`fai_load`), and
/// `query`, the digest of the exact query its sites file makes
/// ([`record::query_digest`]). `query` `None`: no extraction runs (the run
/// has no sites file), so only the content counts. An input whose name
/// holds `##idx##` is refused: htslib would read the name as a file and its
/// index, so the file it opens is not the one read here.
pub fn reads(
    input: &Path,
    content: &str,
    reference: Option<&Path>,
    query: Option<&str>,
) -> Result<Vec<Opened>, IdentityError> {
    if input
        .as_os_str()
        .as_bytes()
        .windows(IDX_DELIM.len())
        .any(|w| w == IDX_DELIM)
    {
        return Err(IdentityError::Failed(Refusal::new(
            "htslib reads a file name with ##idx## as a file and its index; rename the file",
        )));
    }
    let read = |what, form: &str, path: Option<PathBuf>, digest: String| Opened {
        what,
        form: form.to_owned(),
        path,
        digest,
    };
    let mut out = vec![read(
        "content",
        "-",
        Some(input.to_owned()),
        content.to_owned(),
    )];
    let Some(query) = query else {
        return Ok(out);
    };
    out.push(match index_of(input) {
        Some((form, p)) => {
            let d = file_digest(&p);
            read("index", &form, Some(p), d)
        }
        None => read("index", "-", None, "-".to_owned()),
    });
    match reference {
        Some(r) => {
            out.push(read(
                "reference",
                "-",
                Some(r.to_owned()),
                record::file_sha256(r)?,
            ));
            for (what, ext) in [("reference.fai", "fai"), ("reference.gzi", "gzi")] {
                let mut side = r.as_os_str().to_owned();
                side.push(format!(".{ext}"));
                let side = PathBuf::from(side);
                if fs::metadata(&side).is_ok() {
                    let d = file_digest(&side);
                    out.push(read(what, "-", Some(side), d));
                }
            }
        }
        None => out.push(read("reference", "-", None, "-".to_owned())),
    }
    out.push(read("sites", "-", None, query.to_owned()));
    Ok(out)
}

/// A sha256 over everything `somalier extract` reads for `input`
/// ([`reads`]): the forms and digests, never the paths, so the same files
/// under another folder give the same fingerprint.
pub fn fingerprint(
    input: &Path,
    content: &str,
    reference: Option<&Path>,
    query: Option<&str>,
) -> Result<String, IdentityError> {
    let mut t = "og-identity-evidence-v3\n".to_owned();
    for r in reads(input, content, reference, query)? {
        t.push_str(&format!("{}\t{}\t{}\n", r.what, r.form, r.digest));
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
            "og-identity-key-v2\ninput\t{input}\nkind\t{}\nanchor\t{}\npanel\t{}\nmethod\t{method}\n",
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
/// `anchor_kind` whose fingerprint is `anchor`; `own`: the sample's own
/// anchor. Two samples' chips share a label with no comparison
/// ([`genotype::chips_share`]), so their key leaves out the panel.
pub fn compare_key(
    input: &str,
    kind: Kind,
    anchor: &str,
    anchor_kind: Kind,
    own: bool,
    policy: &Policy,
) -> String {
    if genotype::chips_share(own, kind, anchor_kind) {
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
            "its bytes now read as another kind of input, so the comparison made for the old kind does not hold",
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
        let at = |input: &Path| index_of(input).map(|(f, _)| f);
        assert_eq!(at(&vcf), None);
        for (name, form) in [
            ("s.vcf.tbi", "~.tbi"),
            ("s.vcf.gz.tbi", "+.tbi"),
            ("s.vcf.csi", "~.csi"),
            ("s.vcf.gz.csi", "+.csi"),
        ] {
            fs::write(d.join(name), "i").unwrap();
            assert_eq!(at(&vcf).as_deref(), Some(form), "{name}");
        }
        // The type comes from the bytes, never the name or a role: a BAM's
        // own type is .bai, a CRAM's .crai, and a VCF named .bam has .tbi.
        let bam = d.join("s.bam");
        let mut gz = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
        std::io::Write::write_all(&mut gz, b"BAM\x01\0\0\0\0").unwrap();
        fs::write(&bam, gz.finish().unwrap()).unwrap();
        fs::write(d.join("s.bai"), "i").unwrap();
        fs::write(d.join("s.bam.tbi"), "i").unwrap();
        assert_eq!(at(&bam).as_deref(), Some("~.bai"));
        fs::write(&bam, "CRAM").unwrap();
        assert_eq!(at(&bam), None);
        fs::write(&bam, "##fileformat=VCFv4.2\n").unwrap();
        assert_eq!(at(&bam).as_deref(), Some("+.tbi"));
        // No extension, in a folder with one: the bare stem is the folder's.
        let bare = d.join("d.v2/s");
        fs::write(&bare, "vcf").unwrap();
        fs::write(d.join("d.csi"), "i").unwrap();
        assert_eq!(index_of(&bare).map(|(_, p)| p), Some(d.join("d.csi")));
        assert!(fingerprint(&d.join("s.vcf.gz##idx##x.tbi"), "c", None, None).is_err());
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
