//! The label rules: which sample an input names, and what that name means
//! for the sample a step works for.
//!
//! - BAM or CRAM: the distinct non-empty `SM` values of the `@RG` lines.
//!   Two or more is refused, and so are read groups that mix a named and
//!   an unnamed `SM`. No `SM` at all leaves the input unlabelled.
//! - Single-sample VCF or gVCF: exactly one sample column, with a name.
//! - Joint VCF: each roster member exactly once.
//!
//! A label alone never settles identity. One equal to another sample's
//! declared name in this run's roster is a transposition and is refused.
//! Otherwise one holders rule applies to every label the sample holds once
//! the input is bound ([`crate::evidence::labels`]), the declared name
//! included: each other sample that holds one of them is a holder, and a
//! label with holders proves nothing (vendors reuse placeholders such as
//! `sample1`), so the genotype rule settles the pairing against each.

use std::collections::{BTreeMap, BTreeSet};

use crate::evidence::{Form, Labels};
use crate::{At, IdentityError, Other};

/// What kind of input a header comes from.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Role {
    Bam,
    Cram,
    Vcf,
    Gvcf,
}

impl Role {
    pub fn parse(s: &str) -> Option<Role> {
        match s {
            "bam" => Some(Role::Bam),
            "cram" => Some(Role::Cram),
            "vcf" => Some(Role::Vcf),
            "gvcf" => Some(Role::Gvcf),
            _ => None,
        }
    }

    pub fn as_str(self) -> &'static str {
        match self {
            Role::Bam => "bam",
            Role::Cram => "cram",
            Role::Vcf => "vcf",
            Role::Gvcf => "gvcf",
        }
    }

    pub fn is_alignment(self) -> bool {
        matches!(self, Role::Bam | Role::Cram)
    }

    /// The role a file of `format` is given as.
    pub fn of_format(format: crate::header::Format) -> Role {
        use crate::header::Format;
        match format {
            Format::Bam => Role::Bam,
            Format::Cram => Role::Cram,
            Format::Vcf => Role::Vcf,
            Format::Gvcf => Role::Gvcf,
        }
    }
}

/// The sample each `@RG` line of `header` names (`None`: no `SM`, or an
/// empty one), in header order: the one reading of read groups, for the
/// label rules here and the CRAM sidecar check ([`crate::header::of`]).
pub fn read_group_samples(header: &str) -> impl Iterator<Item = Option<&str>> {
    header
        .lines()
        .filter_map(|l| l.strip_prefix("@RG\t"))
        .map(|rest| {
            rest.split('\t')
                .find_map(|f| f.strip_prefix("SM:"))
                .filter(|sm| !sm.is_empty())
        })
}

/// The sample an alignment header names: `None` when no read group names
/// one. `header` is `samtools view -H` text.
pub fn alignment_label(at: &At, header: &str) -> Result<Option<String>, IdentityError> {
    let mut named = BTreeSet::new();
    let mut unnamed = 0usize;
    for sm in read_group_samples(header) {
        match sm {
            Some(sm) => {
                named.insert(sm.to_owned());
            }
            None => unnamed += 1,
        }
    }
    if named.len() > 1 {
        return Err(IdentityError::TwoSamples {
            at: at.clone(),
            count: named.len(),
        });
    }
    if !named.is_empty() && unnamed > 0 {
        return Err(IdentityError::MixedReadGroups { at: at.clone() });
    }
    Ok(named.into_iter().next())
}

/// The sample columns of a VCF header (the `#CHROM` line, or the whole
/// header: only its `#CHROM` line is read).
pub fn vcf_samples(header: &str) -> Vec<String> {
    header
        .lines()
        .find(|l| l.starts_with("#CHROM"))
        .map(|l| l.split('\t').skip(9).map(str::to_owned).collect())
        .unwrap_or_default()
}

/// The one sample a single-sample VCF names. A column with no name, or
/// only blanks, names no one and is refused: it would pass as a label.
pub fn vcf_label(at: &At, header: &str) -> Result<String, IdentityError> {
    let mut names = vcf_samples(header);
    if names.len() != 1 {
        return Err(IdentityError::Columns {
            at: at.clone(),
            count: names.len(),
        });
    }
    if names[0].trim().is_empty() {
        return Err(IdentityError::EmptyLabel { at: at.clone() });
    }
    Ok(names.remove(0))
}

/// The column (0-based, after FORMAT) of each roster member in a joint VCF.
/// Every member must be there exactly once; other columns are allowed.
pub fn member_columns(
    at: &At,
    roster: Option<&str>,
    header: &str,
    members: &[String],
) -> Result<Vec<(String, usize)>, IdentityError> {
    let names = vcf_samples(header);
    let mut out = Vec::with_capacity(members.len());
    for m in members {
        let cols: Vec<usize> = names
            .iter()
            .enumerate()
            .filter(|(_, n)| *n == m)
            .map(|(i, _)| i)
            .collect();
        if cols.len() != 1 {
            return Err(IdentityError::Members {
                at: at.clone(),
                member: Other::of(roster, m),
                count: cols.len(),
            });
        }
        out.push((m.clone(), cols[0]));
    }
    Ok(out)
}

/// The other samples a label can collide with, by declared name, with the
/// labels each holds ([`crate::evidence::labels`]; only its name for a
/// sample known by a folder or a roster row), and which of them are rows of
/// this run.
#[derive(Debug, Clone, Default)]
pub struct Others {
    pub samples: BTreeMap<String, Labels>,
    /// The declared names of this run's roster.
    pub roster: std::collections::BTreeSet<String>,
}

impl Others {
    /// A sample known from an earlier run: its record's labels, or a sample
    /// folder's name. A record's labels win over a folder's name.
    pub fn add(&mut self, labels: Labels) {
        let e = self
            .samples
            .entry(labels.declared.clone())
            .or_insert_with(|| Labels::declared_only(&labels.declared));
        e.observed.extend(labels.observed);
        e.retired.extend(labels.retired);
    }

    /// A row of this run.
    pub fn add_roster(&mut self, name: &str) {
        self.add(Labels::declared_only(name));
        self.roster.insert(name.to_owned());
    }

    /// Every other sample that holds a label of `mine`, as an input's label
    /// is read ([`Form::Plain`]).
    pub fn holders(&self, mine: &Labels) -> Vec<String> {
        self.samples
            .iter()
            .filter(|(o, l)| **o != mine.declared && mine.shared_with(l, Form::Plain).is_some())
            .map(|(o, _)| o.clone())
            .collect()
    }
}

/// What a label means for this sample.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Verdict {
    /// The input names no sample.
    Unlabelled,
    /// The declared name itself, and no other sample holds a label of this
    /// sample (or each that does was settled: `bind::plan` decides that).
    Declared,
    /// A label this sample already holds, and no other sample holds a label
    /// of this sample (or each that does was settled).
    KnownAlias,
    /// A label no sample uses yet: it becomes an alias, logged.
    NewAlias,
    /// Other samples hold a label this sample holds once the input is
    /// bound (this input's, an alias, or the declared name): the genotype
    /// rule decides, against each of their anchors.
    Shared(Vec<String>),
}

/// What `label` means for `sample`, which holds `held` now, before any
/// holder is considered; and each other sample that holds a label the
/// sample holds once this input is bound (`held` and `label`, the declared
/// name included). A label equal to another row's declared name in this run
/// is refused, even when an earlier run kept it as this sample's alias.
pub fn decide(
    sample: &str,
    at: &At,
    roster: Option<&str>,
    label: Option<&str>,
    held: &Labels,
    others: &Others,
) -> Result<(Verdict, Vec<String>), IdentityError> {
    // The roster first: a label an earlier run kept as this sample's alias
    // is another row's name in this run, so the files may be swapped.
    if let Some(l) = label
        && l != sample
        && others.roster.contains(l)
    {
        return Err(IdentityError::Transposed {
            at: at.clone(),
            other: Other::of(roster, l),
        });
    }
    let base = match label {
        None => Verdict::Unlabelled,
        Some(l) if l == sample => Verdict::Declared,
        Some(l) if held.observed.contains(l) => Verdict::KnownAlias,
        Some(_) => Verdict::NewAlias,
    };
    Ok((base, others.holders(&held.clone().with(label))))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn one_sm_over_two_read_groups_is_one_label() {
        let h = "@HD\tVN:1.6\n@RG\tID:a\tSM:KIT1\n@RG\tID:b\tSM:KIT1\tLB:x\n";
        assert_eq!(
            alignment_label(&At::default(), h).unwrap().as_deref(),
            Some("KIT1")
        );
    }

    #[test]
    fn two_sm_are_refused() {
        let h = "@RG\tID:a\tSM:A\n@RG\tID:b\tSM:B\n";
        let e = alignment_label(&At::default(), h).unwrap_err();
        assert!(matches!(e, IdentityError::TwoSamples { count: 2, .. }));
        // Counts only: a label is often a sample's name.
        let m = e.to_string();
        assert!(m.contains("read groups for 2 samples."), "{m}");
        assert!(
            !m.contains("SM:") && !m.contains(" A,") && !m.contains("(A"),
            "{m}"
        );
    }

    #[test]
    fn mixed_sm_is_refused_and_no_sm_is_unlabelled() {
        let mixed = "@RG\tID:a\tSM:A\n@RG\tID:b\tPL:ILLUMINA\n";
        assert!(matches!(
            alignment_label(&At::default(), mixed),
            Err(IdentityError::MixedReadGroups { .. })
        ));
        assert_eq!(
            alignment_label(&At::default(), "@HD\tVN:1.6\n").unwrap(),
            None
        );
        assert_eq!(
            alignment_label(&At::default(), "@RG\tID:a\tSM:\n").unwrap(),
            None
        );
    }

    #[test]
    fn a_single_sample_vcf_needs_exactly_one_column() {
        let one =
            "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tKIT1\n";
        assert_eq!(vcf_label(&At::default(), one).unwrap(), "KIT1");
        let none = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
        assert!(matches!(
            vcf_label(&At::default(), none),
            Err(IdentityError::Columns { count: 0, .. })
        ));
        let two = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\n";
        let at = At {
            row: Some(2),
            column: Some(Role::Vcf),
        };
        let e = vcf_label(&at, two).unwrap_err();
        assert!(matches!(e, IdentityError::Columns { count: 2, .. }));
        // The row, the column, the count and the commands that keep one, as
        // VCF_PRECHECK words them: no column's name, which is often a
        // sample's.
        assert_eq!(
            e.to_string(),
            "samplesheet row 2, column vcf: the file holds 2 samples; a single-sample input needs exactly 1, or the steps would mix people. List them with 'bcftools query -l FILE', then keep one with: bcftools view -s NAME -a -c 1 -Oz -o NAME.vcf.gz FILE"
        );
    }

    #[test]
    fn a_joint_vcf_maps_each_member_once() {
        let h = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tkid\tmum\tdad\n";
        let m = vec!["dad".to_string(), "kid".to_string()];
        assert_eq!(
            member_columns(&At::default(), None, h, &m).unwrap(),
            vec![("dad".to_string(), 2), ("kid".to_string(), 0)]
        );
        let dup = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tkid\tkid\n";
        assert!(matches!(
            member_columns(&At::default(), None, dup, &m[1..]),
            Err(IdentityError::Members { count: 2, .. })
        ));
    }

    #[test]
    fn an_empty_vcf_sample_column_is_refused() {
        // A trailing tab after FORMAT: one column, with no name.
        for col in ["", "  "] {
            let h = format!("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{col}\n");
            let e = vcf_label(&At::default(), &h).unwrap_err();
            assert!(matches!(e, IdentityError::EmptyLabel { .. }), "{e}");
            assert!(
                e.to_string().contains("a sample column with no name"),
                "{e}"
            );
        }
    }

    #[test]
    fn labels_are_declared_alias_new_shared_or_transposed() {
        let mut others = Others::default();
        others.add_roster("A");
        others.add(Labels::declared_only("A").with(Some("sample1")));
        others.add(Labels::declared_only("OLD").with(Some("KIT7")));
        let mine = Labels::declared_only("B").with(Some("KIT9"));
        let roster = Some("A\nB\n");
        let at = At::new(roster, "B", Some(Role::Vcf));
        let d = |l: Option<&str>| decide("B", &at, roster, l, &mine, &others).unwrap();
        let none: Vec<String> = Vec::new();
        assert_eq!(d(None), (Verdict::Unlabelled, none.clone()));
        assert_eq!(d(Some("B")), (Verdict::Declared, none.clone()));
        assert_eq!(d(Some("KIT9")), (Verdict::KnownAlias, none.clone()));
        assert_eq!(d(Some("KIT123")), (Verdict::NewAlias, none.clone()));
        // A vendor placeholder another sample also carries: genotypes decide.
        assert_eq!(d(Some("sample1")).1, ["A"]);
        // A declared name from an earlier run: genotypes decide too.
        assert_eq!(d(Some("OLD")).1, ["OLD"]);
        // A label this sample holds already that another sample holds too:
        // that sample is a holder of every input bound after.
        let both = Labels::declared_only("B").with(Some("sample1"));
        assert_eq!(
            decide("B", &at, roster, None, &both, &others).unwrap().1,
            ["A"]
        );
        // The declared name another sample holds as an alias: that sample
        // is a holder of every input of this sample, labelled or not.
        let kit7 = Labels::declared_only("KIT7");
        assert_eq!(
            decide("KIT7", &at, roster, None, &kit7, &others).unwrap().1,
            ["OLD"]
        );
        // Another row's declared name in this run: the two files are swapped.
        let e = decide("B", &at, roster, Some("A"), &mine, &others).unwrap_err();
        assert!(matches!(
            e,
            IdentityError::Transposed {
                other: Other::Row(1),
                ..
            }
        ));
        assert_eq!(
            e.to_string(),
            "samplesheet row 2, column vcf: the file names the sample of samplesheet row 1, another row here. Check that the two rows' files are not swapped."
        );
    }
}
