//! The label rules: which sample an input names, and what that name means
//! for the sample a step works for.
//!
//! - BAM or CRAM: the distinct non-empty `SM` values of the `@RG` lines.
//!   Two or more is refused, and so are read groups that mix a named and
//!   an unnamed `SM`. No `SM` at all leaves the input unlabelled.
//! - Single-sample VCF or gVCF: exactly one sample column.
//! - Joint VCF: each roster member exactly once.
//!
//! A label alone never settles identity. One equal to another sample's
//! declared name in this run's roster is a transposition and is refused.
//! Otherwise the one holders rule applies to every label, the declared name
//! included: each other sample whose name it is, or whose current inputs
//! carry it, is a holder, and a label with holders proves nothing (vendors
//! reuse placeholders such as `sample1`), so the genotype rule settles it
//! against each. A label no other sample holds is the declared name, an
//! alias this sample's current inputs carry, or a new alias.

use std::collections::{BTreeMap, BTreeSet};

use crate::IdentityError;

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
}

/// The sample an alignment header names: `None` when no read group names
/// one. `header` is `samtools view -H` text.
pub fn alignment_label(
    sample: &str,
    input: &str,
    header: &str,
) -> Result<Option<String>, IdentityError> {
    let mut named = BTreeSet::new();
    let mut unnamed = 0usize;
    for line in header.lines() {
        let Some(rest) = line.strip_prefix("@RG\t") else {
            continue;
        };
        match rest
            .split('\t')
            .find_map(|f| f.strip_prefix("SM:"))
            .filter(|sm| !sm.is_empty())
        {
            Some(sm) => {
                named.insert(sm.to_owned());
            }
            None => unnamed += 1,
        }
    }
    if named.len() > 1 {
        return Err(IdentityError::TwoSamples {
            sample: sample.to_owned(),
            input: input.to_owned(),
            labels: named.into_iter().collect(),
        });
    }
    if !named.is_empty() && unnamed > 0 {
        return Err(IdentityError::MixedReadGroups {
            sample: sample.to_owned(),
            input: input.to_owned(),
        });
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

/// The one sample a single-sample VCF names.
pub fn vcf_label(sample: &str, input: &str, header: &str) -> Result<String, IdentityError> {
    let mut names = vcf_samples(header);
    if names.len() != 1 {
        return Err(IdentityError::Columns {
            sample: sample.to_owned(),
            input: input.to_owned(),
            count: names.len(),
            names: names.into_iter().take(3).collect(),
        });
    }
    Ok(names.remove(0))
}

/// The column (0-based, after FORMAT) of each roster member in a joint VCF.
/// Every member must be there exactly once; other columns are allowed.
pub fn member_columns(
    sample: &str,
    input: &str,
    header: &str,
    members: &[String],
) -> Result<Vec<(String, usize)>, IdentityError> {
    let names = vcf_samples(header);
    let mut out = Vec::with_capacity(members.len());
    for m in members {
        let at: Vec<usize> = names
            .iter()
            .enumerate()
            .filter(|(_, n)| *n == m)
            .map(|(i, _)| i)
            .collect();
        if at.len() != 1 {
            return Err(IdentityError::Members {
                sample: sample.to_owned(),
                input: input.to_owned(),
                member: m.clone(),
                count: at.len(),
            });
        }
        out.push((m.clone(), at[0]));
    }
    Ok(out)
}

/// The other samples a label can collide with: each declared name, with
/// the aliases its record holds (empty for a sample known only by name),
/// and which of them are rows of this run.
#[derive(Debug, Clone, Default)]
pub struct Others {
    pub samples: BTreeMap<String, BTreeSet<String>>,
    /// The declared names of this run's roster.
    pub roster: BTreeSet<String>,
}

impl Others {
    /// A sample known from an earlier run: a record or a sample folder.
    pub fn add_declared(&mut self, name: &str) {
        self.samples.entry(name.to_owned()).or_default();
    }

    /// A row of this run.
    pub fn add_roster(&mut self, name: &str) {
        self.add_declared(name);
        self.roster.insert(name.to_owned());
    }

    pub fn add_alias(&mut self, name: &str, alias: &str) {
        self.samples
            .entry(name.to_owned())
            .or_default()
            .insert(alias.to_owned());
    }
}

/// What a label means for this sample.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Verdict {
    /// The input names no sample.
    Unlabelled,
    /// The declared name itself, and no other sample holds it (or each
    /// that does was settled: `bind::plan` decides that).
    Declared,
    /// An alias this sample's record already holds, and no other sample
    /// holds it (or each that does was settled on the files both still
    /// hold: `bind::plan` decides that).
    KnownAlias,
    /// A label no sample uses yet: it becomes an alias, logged.
    NewAlias,
    /// A label other samples hold as an alias, or as a declared name from
    /// an earlier run, whether or not this sample holds it too: the genotype
    /// rule decides, against each of their anchors.
    Shared(Vec<String>),
}

/// Decides what `label` means for `sample`, whose current inputs carry
/// `aliases`. A label equal to another row's declared name in this run is
/// refused, even when an earlier run kept it as this sample's alias. A
/// label other samples hold is [`Verdict::Shared`] even when it is this
/// sample's alias or its declared name: a pairing an earlier run kept
/// without a comparison must be compared once the run can.
pub fn decide(
    sample: &str,
    input: &str,
    label: Option<&str>,
    aliases: &BTreeSet<String>,
    others: &Others,
) -> Result<Verdict, IdentityError> {
    let Some(label) = label else {
        return Ok(Verdict::Unlabelled);
    };
    // The roster first: a label an earlier run kept as this sample's alias
    // is another row's name in this run, so the files may be swapped.
    if label != sample && others.roster.contains(label) {
        return Err(IdentityError::Transposed {
            sample: sample.to_owned(),
            input: input.to_owned(),
            other: label.to_owned(),
        });
    }
    let holders: Vec<String> = others
        .samples
        .iter()
        .filter(|(o, a)| o.as_str() != sample && (o.as_str() == label || a.contains(label)))
        .map(|(o, _)| o.clone())
        .collect();
    // Holders first, for the declared name too: another sample that holds
    // it as an alias is compared like any holder, so a file one sample
    // bound under this name cannot pass as this sample's by its label.
    if !holders.is_empty() {
        Ok(Verdict::Shared(holders))
    } else if label == sample {
        Ok(Verdict::Declared)
    } else if aliases.contains(label) {
        Ok(Verdict::KnownAlias)
    } else {
        Ok(Verdict::NewAlias)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn set(v: &[&str]) -> BTreeSet<String> {
        v.iter().map(|s| s.to_string()).collect()
    }

    #[test]
    fn one_sm_over_two_read_groups_is_one_label() {
        let h = "@HD\tVN:1.6\n@RG\tID:a\tSM:KIT1\n@RG\tID:b\tSM:KIT1\tLB:x\n";
        assert_eq!(
            alignment_label("S", "s.bam", h).unwrap().as_deref(),
            Some("KIT1")
        );
    }

    #[test]
    fn two_sm_are_refused() {
        let h = "@RG\tID:a\tSM:A\n@RG\tID:b\tSM:B\n";
        let e = alignment_label("S", "s.bam", h).unwrap_err();
        assert!(matches!(e, IdentityError::TwoSamples { ref labels, .. } if labels == &["A", "B"]));
        assert!(
            e.to_string().contains("read groups for 2 samples (A, B)"),
            "{e}"
        );
    }

    #[test]
    fn mixed_sm_is_refused_and_no_sm_is_unlabelled() {
        let mixed = "@RG\tID:a\tSM:A\n@RG\tID:b\tPL:ILLUMINA\n";
        assert!(matches!(
            alignment_label("S", "s.bam", mixed),
            Err(IdentityError::MixedReadGroups { .. })
        ));
        assert_eq!(
            alignment_label("S", "s.bam", "@HD\tVN:1.6\n").unwrap(),
            None
        );
        assert_eq!(
            alignment_label("S", "s.bam", "@RG\tID:a\tSM:\n").unwrap(),
            None
        );
    }

    #[test]
    fn a_single_sample_vcf_needs_exactly_one_column() {
        let one =
            "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tKIT1\n";
        assert_eq!(vcf_label("S", "s.vcf.gz", one).unwrap(), "KIT1");
        let none = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
        assert!(matches!(
            vcf_label("S", "s.vcf.gz", none),
            Err(IdentityError::Columns { count: 0, .. })
        ));
        let two = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\n";
        let e = vcf_label("S", "in1/s.vcf.gz", two).unwrap_err();
        assert!(matches!(e, IdentityError::Columns { count: 2, .. }));
        // The names and the command that keeps one, as VCF_PRECHECK words it.
        assert_eq!(
            e.to_string(),
            "sample 'S': in1/s.vcf.gz holds 2 samples (A, B); a single-sample input needs exactly 1, or the steps would mix people. Keep one with: bcftools view -s A -a -c 1 -Oz -o A.vcf.gz s.vcf.gz"
        );
        let five = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\tD\tE\n";
        assert!(
            vcf_label("S", "s.vcf.gz", five)
                .unwrap_err()
                .to_string()
                .contains("holds 5 samples (A, B, C, ...)")
        );
    }

    #[test]
    fn a_joint_vcf_maps_each_member_once() {
        let h = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tkid\tmum\tdad\n";
        let m = vec!["dad".to_string(), "kid".to_string()];
        assert_eq!(
            member_columns("kid", "f.vcf.gz", h, &m).unwrap(),
            vec![("dad".to_string(), 2), ("kid".to_string(), 0)]
        );
        let dup = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tkid\tkid\n";
        assert!(matches!(
            member_columns("kid", "f.vcf.gz", dup, &m[1..]),
            Err(IdentityError::Members { count: 2, .. })
        ));
    }

    #[test]
    fn labels_are_declared_alias_new_shared_or_transposed() {
        let mut others = Others::default();
        others.add_roster("A");
        others.add_alias("A", "sample1");
        others.add_declared("OLD");
        others.add_alias("OLD", "KIT7");
        let mine = set(&["KIT9"]);
        let d = |l: Option<&str>| decide("B", "b.vcf.gz", l, &mine, &others);
        assert_eq!(d(None).unwrap(), Verdict::Unlabelled);
        assert_eq!(d(Some("B")).unwrap(), Verdict::Declared);
        assert_eq!(d(Some("KIT9")).unwrap(), Verdict::KnownAlias);
        assert_eq!(d(Some("KIT123")).unwrap(), Verdict::NewAlias);
        // A vendor placeholder another sample also carries: genotypes decide.
        assert_eq!(
            d(Some("sample1")).unwrap(),
            Verdict::Shared(vec!["A".into()])
        );
        // A declared name from an earlier run: genotypes decide too.
        assert_eq!(d(Some("OLD")).unwrap(), Verdict::Shared(vec!["OLD".into()]));
        // This sample's own alias that another sample holds too: still
        // shared, so its holder is checked (bind::plan skips a holder only
        // while a settlement stands).
        let both = set(&["KIT9", "sample1"]);
        assert_eq!(
            decide("B", "b.vcf.gz", Some("sample1"), &both, &others).unwrap(),
            Verdict::Shared(vec!["A".into()])
        );
        // The declared name another sample holds as an alias: that sample
        // is a holder, so the label alone settles nothing.
        assert_eq!(
            decide("KIT7", "k.vcf.gz", Some("KIT7"), &mine, &others).unwrap(),
            Verdict::Shared(vec!["OLD".into()])
        );
        // Another row's declared name in this run: the two files are swapped.
        let e = d(Some("A")).unwrap_err();
        assert!(matches!(e, IdentityError::Transposed { ref other, .. } if other == "A"));
        assert!(
            e.to_string()
                .contains("names sample 'A', which is another sample here"),
            "{e}"
        );
    }
}
