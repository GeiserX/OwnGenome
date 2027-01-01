//! The output rule's label check: a file the pipeline wrote into a
//! sample's folder may name only one of that sample's labels
//! ([`evidence::labels`]): the declared name, the labels its current inputs
//! carry (a vendor name passes through tools, docs/nextflow.md "Before you
//! share outputs"), and the forms a tool makes of them, such as CPSR's id
//! (`bin/cpsr_sample_id`).
//!
//! A label alone never settles whose a file is. When another sample also
//! holds the label in the file's form, or held it once (the label moved from
//! one sample to the other, and the first one's old output still names it;
//! CPSR cuts two long names to one id,
//! and `S1`'s id is the name `S1_cpsr`), two people's outputs read alike:
//! B's file copied to A's exact path passes both the path and the label. Such a file is accepted only with producer
//! provenance: the step that wrote it records, in the sample's private
//! folder (`produced.tsv`), the output's path and sha256 and the content
//! sha256 of the bound input it read ([`produced`]). The file must match
//! that row, and the row's input must be one of the sample's current
//! inputs. An old output with no row is refused, never adopted.

use std::collections::BTreeSet;
use std::fs;
use std::path::Path;

use crate::evidence;
pub use crate::evidence::{Form, cpsr_id};
use crate::record::{self, Binding};
use crate::{At, IdentityError, Refusal};

/// The provenance file in a sample's private folder.
const PRODUCED: &str = "produced.tsv";

/// Every label a file of this sample may name, in `form`.
pub fn allowed(binding: &Binding, form: Form) -> BTreeSet<String> {
    evidence::labels(binding).in_form(form)
}

/// Records that a step of `sample` wrote `output` from the bound input whose
/// content sha256 is `input_content`, in place of an earlier row for that
/// path.
pub fn produced(
    genome_dir: &Path,
    sample: &str,
    output: &Path,
    input_content: &str,
) -> Result<(), IdentityError> {
    let path = output.display().to_string();
    if path.contains(['\t', '\n']) {
        return Err(IdentityError::Failed(Refusal::new(
            "an output path with a tab or a line break cannot be recorded",
        )));
    }
    let binding = Binding::load(genome_dir, sample)?;
    let sha = record::file_sha256(output)?;
    let file = record::dir(genome_dir, sample).join(PRODUCED);
    let mut body: String = rows(&file)?
        .into_iter()
        .filter(|(p, _, _)| *p != path)
        .map(|(p, s, i)| format!("{p}\t{s}\t{i}\n"))
        .collect();
    body.push_str(&format!("{path}\t{sha}\t{input_content}\n"));
    binding.save(genome_dir)?;
    og_io::write_atomic(&file, body.as_bytes()).map_err(|e| {
        IdentityError::Failed(Refusal::new("cannot write the provenance record").cause(&e))
    })
}

/// The rows of a provenance file: path, output sha256, input content sha256.
fn rows(file: &Path) -> Result<Vec<(String, String, String)>, IdentityError> {
    let text = match fs::read_to_string(file) {
        Ok(t) => t,
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => return Ok(Vec::new()),
        Err(e) => {
            return Err(IdentityError::Failed(
                Refusal::new("cannot read the provenance record").cause(&e),
            ));
        }
    };
    Ok(text
        .lines()
        .filter_map(|l| {
            let mut f = l.split('\t');
            Some((
                f.next()?.to_owned(),
                f.next()?.to_owned(),
                f.next()?.to_owned(),
            ))
        })
        .collect())
}

/// Refuses `observed`, the label `file` names (the refusal names `at`,
/// never the file or the label), unless it is one of this
/// sample's labels in `form` and, when another sample holds it in that form
/// too or has retired it ([`evidence::Labels::ever_names`]), a provenance row ties the file to one of this sample's current
/// inputs.
pub fn check_label(
    genome_dir: &Path,
    at: &At,
    binding: &Binding,
    file: &Path,
    observed: &str,
    form: Form,
) -> Result<(), IdentityError> {
    if !evidence::labels(binding).names(observed, form) {
        return Err(IdentityError::ForeignOutput { at: at.clone() });
    }
    let others = record::others(genome_dir, &binding.declared, None)?;
    let shared = others
        .samples
        .values()
        .any(|labels| labels.ever_names(observed, form));
    if !shared {
        return Ok(());
    }
    let path = file.display().to_string();
    let sha = record::file_sha256(file)?;
    let current: BTreeSet<&str> = evidence::current(binding)
        .into_iter()
        .map(|i| i.content_sha256.as_str())
        .collect();
    let file_rows = rows(&record::dir(genome_dir, &binding.declared).join(PRODUCED))?;
    if file_rows
        .iter()
        .any(|(p, s, i)| *p == path && *s == sha && current.contains(i.as_str()))
    {
        Ok(())
    } else {
        Err(IdentityError::Unprovenanced { at: at.clone() })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::record::Input;
    use std::path::PathBuf;

    fn tmp(tag: &str) -> PathBuf {
        let d =
            std::env::temp_dir().join(format!("og-identity-output-{tag}-{}", std::process::id()));
        let _ = fs::remove_dir_all(&d);
        fs::create_dir_all(&d).unwrap();
        d
    }

    /// A sample whose one current input, of content `content`, carries
    /// `label`.
    fn sample(g: &Path, name: &str, label: &str, content: &str) -> Binding {
        let mut b = Binding::new(name);
        b.add_alias(label, "vcf", "r1");
        b.inputs.push(Input {
            role: "vcf".into(),
            kind: "wgs-vcf".into(),
            path: format!("{name}.vcf"),
            size: 1,
            header_sha256: "0".repeat(64),
            content_sha256: content.repeat(64),
            label: Some(label.into()),
            verdict: "anchor".into(),
            sketch: None,
            panel: None,
            evidence: None,
            key: None,
            unchecked: Vec::new(),
            run: "r1".into(),
        });
        b.anchor = Some(0);
        b.save(g).unwrap();
        b
    }

    #[test]
    fn cpsr_ids_match_the_shell_rule() {
        assert_eq!(cpsr_id("S1"), "S1_cpsr");
        assert_eq!(cpsr_id("HG002"), "HG002");
        assert_eq!(cpsr_id(&"x".repeat(45)), "x".repeat(40));
    }

    #[test]
    fn a_file_may_name_the_sample_or_its_current_labels_only() {
        let g = tmp("labels");
        let mut b = sample(&g, "S1", "KIT1", "a");
        let f = g.join("out.vcf");
        fs::write(&f, "x").unwrap();
        assert!(check_label(&g, &At::default(), &b, &f, "S1", Form::Plain).is_ok());
        assert!(check_label(&g, &At::default(), &b, &f, "KIT1", Form::Plain).is_ok());
        assert!(check_label(&g, &At::default(), &b, &f, "S1_cpsr", Form::Cpsr).is_ok());
        let t = g.join("cpsr/T.cpsr.tsv.gz");
        let e = check_label(&g, &At::default(), &b, &t, "T", Form::Cpsr).unwrap_err();
        assert_eq!(
            e.to_string(),
            "a samplesheet row: a file a step wrote names a sample that is not one of the row's labels. The file is not used."
        );
        assert!(check_label(&g, &At::default(), &b, &f, "S1_cpsr", Form::Plain).is_err());
        // An alias whose file was replaced is no longer the sample's.
        b.add_alias("OLD", "vcf", "r0");
        assert!(check_label(&g, &At::default(), &b, &f, "OLD", Form::Plain).is_err());
        let _ = fs::remove_dir_all(&g);
    }

    #[test]
    fn a_label_two_people_hold_needs_the_producers_record() {
        // Two people's kits came as sample1. B's ClinVar VCF copied to A's
        // exact path names sample1, one of A's labels.
        let g = tmp("shared");
        let a = sample(&g, "A", "sample1", "a");
        sample(&g, "B", "sample1", "b");
        let a_path = g.join("A/clinvar/A.clinvar.vcf");
        fs::create_dir_all(a_path.parent().unwrap()).unwrap();
        fs::write(&a_path, "B's calls").unwrap();
        let e = check_label(&g, &At::default(), &a, &a_path, "sample1", Form::Plain).unwrap_err();
        assert!(matches!(e, IdentityError::Unprovenanced { .. }), "{e}");
        assert!(
            e.to_string()
                .contains("a label another sample's files also carry"),
            "{e}"
        );
        // A's own output, recorded by the step that wrote it from A's input.
        fs::write(&a_path, "A's calls").unwrap();
        produced(&g, "A", &a_path, &"a".repeat(64)).unwrap();
        assert!(check_label(&g, &At::default(), &a, &a_path, "sample1", Form::Plain).is_ok());
        // B's file put in its place afterwards: the row names other bytes.
        fs::write(&a_path, "B's calls").unwrap();
        assert!(check_label(&g, &At::default(), &a, &a_path, "sample1", Form::Plain).is_err());
        // A row made from an input the sample no longer has settles nothing.
        fs::write(&a_path, "A's calls").unwrap();
        produced(&g, "A", &a_path, &"c".repeat(64)).unwrap();
        assert!(check_label(&g, &At::default(), &a, &a_path, "sample1", Form::Plain).is_err());
        // A label only A holds needs no row: an output from an old folder,
        // which adoption gives none, passes on it.
        let b2 = sample(&g, "A", "KITA", "a");
        let old = g.join("A/old.vcf");
        fs::write(&old, "old").unwrap();
        assert!(check_label(&g, &At::default(), &b2, &old, "KITA", Form::Plain).is_ok());
        // An old output under the shared label, with no row, is refused.
        let a3 = sample(&g, "A", "sample1", "a");
        assert!(check_label(&g, &At::default(), &a3, &old, "sample1", Form::Plain).is_err());
        let _ = fs::remove_dir_all(&g);
    }

    #[test]
    fn a_cpsr_id_another_sample_holds_needs_the_producers_record() {
        // S1's CPSR id is S1_cpsr, which is another sample's name: S1_cpsr's
        // output copied to S1's path names a label of both.
        let g = tmp("cpsr-short");
        let s1 = sample(&g, "S1", "KIT_S1", "a");
        sample(&g, "S1_cpsr", "KIT_X", "b");
        let path = g.join("S1/cpsr/S1.cpsr.tsv.gz");
        fs::create_dir_all(path.parent().unwrap()).unwrap();
        fs::write(&path, "S1_cpsr's findings").unwrap();
        let e = check_label(&g, &At::default(), &s1, &path, "S1_cpsr", Form::Cpsr).unwrap_err();
        assert!(matches!(e, IdentityError::Unprovenanced { .. }), "{e}");
        produced(&g, "S1", &path, &"a".repeat(64)).unwrap();
        assert!(check_label(&g, &At::default(), &s1, &path, "S1_cpsr", Form::Cpsr).is_ok());
        let _ = fs::remove_dir_all(&g);
    }

    #[test]
    fn two_long_names_with_one_cpsr_id_need_the_producers_record() {
        // CPSR cuts both names to their 40 shared characters.
        let g = tmp("cpsr-long");
        let (one, two) = (
            format!("{}one", "x".repeat(40)),
            format!("{}two", "x".repeat(40)),
        );
        let a = sample(&g, &one, "KIT_A", "a");
        sample(&g, &two, "KIT_B", "b");
        let path = g.join("A/cpsr/A.cpsr.tsv.gz");
        fs::create_dir_all(path.parent().unwrap()).unwrap();
        fs::write(&path, "the other's findings").unwrap();
        let id = cpsr_id(&one);
        assert_eq!(id, cpsr_id(&two));
        let e = check_label(&g, &At::default(), &a, &path, &id, Form::Cpsr).unwrap_err();
        assert!(matches!(e, IdentityError::Unprovenanced { .. }), "{e}");
        // Each name as it is still tells them apart.
        assert!(check_label(&g, &At::default(), &a, &path, &one, Form::Plain).is_ok());
        let _ = fs::remove_dir_all(&g);
    }
}
