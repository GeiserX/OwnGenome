//! The output rule's label check: a file the pipeline wrote into a
//! sample's folder may name only one of that sample's labels. Those are the
//! declared name, the aliases its inputs used (a vendor name passes through
//! tools, docs/nextflow.md "Before you share outputs"), and the forms a
//! tool makes of them, such as CPSR's id (`bin/cpsr_sample_id`).

use std::collections::BTreeSet;

use crate::IdentityError;
use crate::record::Binding;

/// A tool that rewrites the sample's label in its own output.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Form {
    /// The label as it is.
    Plain,
    /// CPSR's `--sample_id`: 3 to 40 characters; a shorter id gets `_cpsr`
    /// added, a longer one is cut to 40 (`bin/cpsr_sample_id`).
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

/// Every label a file of this sample may name, in `form`.
pub fn allowed(binding: &Binding, form: Form) -> BTreeSet<String> {
    std::iter::once(binding.declared.clone())
        .chain(binding.aliases.iter().map(|a| a.label.clone()))
        .flat_map(|l| match form {
            Form::Plain => vec![l],
            Form::Cpsr => vec![cpsr_id(&l), l],
        })
        .collect()
}

/// Refuses `observed` unless it is one of this sample's labels in `form`.
pub fn check_label(
    binding: &Binding,
    file: &str,
    observed: &str,
    form: Form,
) -> Result<(), IdentityError> {
    if allowed(binding, form).contains(observed) {
        Ok(())
    } else {
        Err(IdentityError::ForeignOutput {
            sample: binding.declared.clone(),
            file: file.to_owned(),
            label: observed.to_owned(),
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cpsr_ids_match_the_shell_rule() {
        assert_eq!(cpsr_id("S1"), "S1_cpsr");
        assert_eq!(cpsr_id("HG002"), "HG002");
        assert_eq!(cpsr_id(&"x".repeat(45)), "x".repeat(40));
    }

    #[test]
    fn a_file_may_name_the_sample_or_its_aliases_only() {
        let mut b = Binding::new("S1");
        b.add_alias("KIT1", "vcf", false, "r1");
        assert!(check_label(&b, "f", "S1", Form::Plain).is_ok());
        assert!(check_label(&b, "f", "KIT1", Form::Plain).is_ok());
        assert!(check_label(&b, "f", "S1_cpsr", Form::Cpsr).is_ok());
        let e = check_label(&b, "cpsr/T.cpsr.tsv.gz", "T", Form::Cpsr).unwrap_err();
        assert_eq!(
            e.to_string(),
            "sample 'S1': cpsr/T.cpsr.tsv.gz names sample 'T', which is not one of this sample's labels. The file is not used."
        );
        assert!(check_label(&b, "f", "S1_cpsr", Form::Plain).is_err());
    }
}
