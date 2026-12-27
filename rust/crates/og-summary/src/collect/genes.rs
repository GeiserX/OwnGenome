//! Gene symbols as the assets spell them, and the genes in which one changed
//! copy can matter for the person who has it. Every reader that could call a
//! heterozygous finding "carrier" asks here, so they all give one answer.

use std::collections::HashMap;
use std::sync::LazyLock;

const CARRIER_LIST: &str = include_str!("../../../../../assets/carrier_genes.tsv");
const ACMG_LIST: &str = include_str!("../../../../../assets/acmg_sf.tsv");

/// The genes with a dominant condition that the carrier list does not hold,
/// because they have no recessive one, and whose span overlaps, or comes
/// within 2 kb of, a gene the list gives a recessive condition only (GENCODE
/// 50 spans, Orphadata of 2026-12-14). ClinVar gives a variant in the overlap
/// to both genes, by NCBI's spans, which can be longer: ASCL1 lies inside PAH,
/// and TSC2 reaches into NTHL1.
const DOMINANT_OFF_LIST: [&str; 51] = [
    "ADNP", "AKT3", "ALG5", "ASCL1", "ATN1", "ATXN2", "CARD14", "CDC42BPB", "CDK13", "CFB",
    "CLCN6", "COL8A2", "CTNNA1", "DDB1", "DNM1L", "DNMT1", "EGLN1", "EMILIN1", "IMPDH2", "ITSN1",
    "KCTD17", "MICAL1", "MVD", "MYO1C", "NBEA", "NFE2L2", "OVOL2", "PLIN1", "PRKAR1A", "QRICH1",
    "RPL9", "RPS15A", "RPS28", "SCN11A", "SEC61B", "SH2B1", "SHOC2", "SLC44A4", "SOCS1", "SON",
    "STAG1", "STX1B", "TAX1BP3", "TMEM43", "TRAF6", "TSC2", "TTBK2", "TUBB1", "VPS4A", "WNK4",
    "ZNF750",
];

/// Genes no list marks dominant in which one changed copy still has a
/// reported risk of its own, so it is left for review:
/// - CASQ2 for catecholaminergic polymorphic ventricular tachycardia, some
///   relatives with one copy have it (doi:10.1161/CIRCULATIONAHA.120.045723);
/// - MBD4 for uveal melanoma (doi:10.1093/jnci/djaa047);
/// - MC1R for melanoma (doi:10.1002/ijc.23396);
/// - NBN for aggressive prostate cancer, from its Slavic founder allele
///   (doi:10.1038/bjc.2012.486).
const ONE_COPY_RISK: [&str; 4] = ["CASQ2", "MBD4", "MC1R", "NBN"];

/// Why one changed copy of a gene can matter for the person who has it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum OneCopy {
    /// The gene has an autosomal dominant or semidominant condition.
    Dominant,
    /// The gene has an X-linked dominant condition.
    XDominant,
    /// One changed copy has been linked to a health risk of its own
    /// (`ONE_COPY_RISK`): for review only.
    Risk,
}

/// Single-source carrier eligibility classification shared across summary
/// collection, text/HTML rendering, the live site, genome facts, and the
/// couple carrier screen.
///
/// Every surface deciding whether a heterozygous variant may be framed as an
/// unaffected autosomal-recessive carrier ("carrier, not affected") asks here
/// so autosomal-dominant, semidominant, X-linked dominant, and one-copy-risk
/// genes can never leak into unaffected-carrier status.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CarrierEligibility {
    /// Autosomal recessive only: eligible for unaffected carrier framing when
    /// no allele-level condition or overlapping dominant gene overrides it.
    AutosomalRecessiveCarrier,
    /// X-linked recessive: female carrier framing with X-linked caveats, never
    /// plain autosomal "not affected".
    XLinkedRecessiveCarrier,
    /// X-linked dominant (`inheritance == XLD` or `dominant == XLD`): one
    /// changed copy can cause the condition, never an unaffected carrier.
    XLinkedDominant,
    /// Autosomal dominant or semidominant: one changed copy can cause disease,
    /// never an unaffected carrier.
    DominantNotCarrier,
    /// Known one-copy health risk (`ONE_COPY_RISK`): held for clinical review,
    /// never an unaffected carrier.
    OneCopyRiskReview,
    /// Not listed as a carrier gene (or ambiguous multi-gene field): ineligible
    /// for unaffected carrier framing.
    Ineligible,
}

impl CarrierEligibility {
    /// True only when one changed copy has an unambiguous autosomal-recessive
    /// carrier reading with no dominant, X-linked, or one-copy risk override.
    pub fn is_unaffected_ar_carrier(self) -> bool {
        matches!(self, Self::AutosomalRecessiveCarrier)
    }

    /// True when the gene has an X-linked dominant classification.
    pub fn is_x_dominant(self) -> bool {
        matches!(self, Self::XLinkedDominant)
    }

    /// The one-copy reason preventing plain unaffected-carrier framing, if any.
    pub fn one_copy(self) -> Option<OneCopy> {
        match self {
            Self::DominantNotCarrier => Some(OneCopy::Dominant),
            Self::XLinkedDominant => Some(OneCopy::XDominant),
            Self::OneCopyRiskReview => Some(OneCopy::Risk),
            Self::AutosomalRecessiveCarrier | Self::XLinkedRecessiveCarrier | Self::Ineligible => {
                None
            }
        }
    }

    /// Classify one gene from an explicit carrier-table row (`inheritance`,
    /// `dominant`) and an optional ClinVar condition string.
    pub fn of_row(
        gene: &str,
        inheritance: &str,
        dominant: Option<&str>,
        clinvar_condition: Option<&str>,
    ) -> Self {
        let sym = symbol(gene);
        match (inheritance, dominant) {
            ("XLD", _) | (_, Some("XLD")) => Self::XLinkedDominant,
            (_, Some("AD" | "SD")) => Self::DominantNotCarrier,
            ("AR", _)
                if clinvar_condition.is_some_and(super::clinvar::names_dominant_condition) =>
            {
                Self::DominantNotCarrier
            }
            ("XL" | "XLR", _)
                if clinvar_condition.is_some_and(super::clinvar::names_dominant_condition) =>
            {
                Self::XLinkedDominant
            }
            _ if ONE_COPY_RISK.contains(&sym) => Self::OneCopyRiskReview,
            ("AR", _) => Self::AutosomalRecessiveCarrier,
            ("XL" | "XLR", _) => Self::XLinkedRecessiveCarrier,
            ("AD" | "SD", _) => Self::DominantNotCarrier,
            _ => Self::Ineligible,
        }
    }

    /// Classify a single gene against the bundled carrier, ACMG SF, off-list
    /// dominant, and one-copy-risk tables plus an optional ClinVar condition.
    pub fn of_gene(gene: &str, clinvar_condition: Option<&str>) -> Self {
        let Some(known) = known(gene) else {
            return if clinvar_condition.is_some_and(super::clinvar::names_dominant_condition) {
                Self::DominantNotCarrier
            } else {
                Self::Ineligible
            };
        };
        match known.listed {
            Some((inheritance, dominant)) => {
                Self::of_row(known.symbol, inheritance, Some(dominant), clinvar_condition)
            }
            None if ONE_COPY_RISK.contains(&known.symbol) => Self::OneCopyRiskReview,
            None => Self::DominantNotCarrier,
        }
    }

    /// Classify a saved summary row against its recorded columns and the
    /// bundled gene tables, preferring the stricter blocking class
    /// (`XLinkedDominant` > `DominantNotCarrier` > `OneCopyRiskReview`) so a
    /// summary written before the `dominant` column cannot leak a dominant or
    /// one-copy-risk gene as an unaffected carrier.
    pub fn of_saved_row(
        gene: &str,
        inheritance: &str,
        dominant: Option<&str>,
        clinvar_condition: Option<&str>,
    ) -> Self {
        let row = Self::of_row(gene, inheritance, dominant, clinvar_condition);
        let bundled = Self::of_gene(gene, clinvar_condition);
        match (row, bundled) {
            (Self::XLinkedDominant, _) | (_, Self::XLinkedDominant) => Self::XLinkedDominant,
            (Self::DominantNotCarrier, _) | (_, Self::DominantNotCarrier) => {
                Self::DominantNotCarrier
            }
            (Self::OneCopyRiskReview, _) | (_, Self::OneCopyRiskReview) => Self::OneCopyRiskReview,
            _ => row,
        }
    }

    /// Classify a possibly multi-gene field (`"PAH&ASCL1"`, `"BRCA1,NBR2"`).
    ///
    /// If any named gene has a dominant, X-linked dominant, or one-copy risk
    /// classification, that blocking status wins. Only a single unambiguous
    /// AR-only gene returns [`Self::AutosomalRecessiveCarrier`].
    pub fn of_gene_field(field: &str, clinvar_condition: Option<&str>) -> Self {
        let mut syms = symbols(field);
        let Some(first) = syms.next() else {
            return Self::Ineligible;
        };
        let first_elig = Self::of_gene(first, clinvar_condition);
        let mut multi = false;
        let mut blocker = first_elig.one_copy().map(|_| first_elig);
        for other in syms {
            multi = true;
            let elig = Self::of_gene(other, clinvar_condition);
            if blocker.is_none() && elig.one_copy().is_some() {
                blocker = Some(elig);
            }
        }
        if let Some(b) = blocker {
            b
        } else if multi {
            Self::Ineligible
        } else {
            first_elig
        }
    }
}

impl OneCopy {
    /// The reason for a gene with this row of the carrier list, or `None`
    /// when the list and `ONE_COPY_RISK` give none.
    pub fn of_row(gene: &str, inheritance: &str, dominant: Option<&str>) -> Option<OneCopy> {
        CarrierEligibility::of_row(gene, inheritance, dominant, None).one_copy()
    }

    /// What follows "One changed copy of GENE".
    pub fn effect(self) -> &'static str {
        match self {
            OneCopy::Dominant | OneCopy::XDominant => "can cause a dominant condition",
            OneCopy::Risk => "has been linked to a health risk of its own",
        }
    }
}

struct Known {
    symbol: &'static str,
    /// Its inheritance and dominant columns, when the carrier list has it.
    listed: Option<(&'static str, &'static str)>,
    /// The condition the carrier list gives it.
    condition: Option<&'static str>,
    /// The alleles the list sets aside, as its severity column writes them.
    severity: &'static str,
}

/// The genes the assets name, by symbol in capitals.
static KNOWN: LazyLock<HashMap<String, Known>> = LazyLock::new(|| {
    let rows = |text: &'static str| {
        text.lines()
            .filter(|line| !line.starts_with('#'))
            .skip(1)
            .map(|line| line.split('\t').collect::<Vec<_>>())
    };
    let bare = |symbol| Known {
        symbol,
        listed: None,
        condition: None,
        severity: ".",
    };
    rows(ACMG_LIST)
        .map(|row| bare(row[0]))
        .chain(DOMINANT_OFF_LIST.into_iter().chain(ONE_COPY_RISK).map(bare))
        .chain(rows(CARRIER_LIST).map(|row| Known {
            symbol: row[0],
            listed: Some((row[4], row.get(8).copied().unwrap_or("."))),
            condition: Some(row[6]),
            severity: row[7],
        }))
        .map(|known| (known.symbol.to_ascii_uppercase(), known))
        .collect()
});

fn known(raw: &str) -> Option<&'static Known> {
    KNOWN.get(&raw.trim().to_ascii_uppercase())
}

/// A gene symbol without the spaces around it, spelled as the assets spell it
/// when they name the gene in any case.
pub fn symbol(raw: &str) -> &str {
    known(raw).map_or(raw.trim(), |gene| gene.symbol)
}

/// The symbols of a field that can name several genes.
pub fn symbols(field: &str) -> impl Iterator<Item = &str> {
    field
        .split(|c: char| matches!(c, '|' | ',' | ';' | '&' | '/') || c.is_whitespace())
        .map(symbol)
        .filter(|gene| !matches!(*gene, "" | "."))
}

/// Why one changed copy of `gene` can matter for the person who has it, as
/// the assets and the lists here say. A gene of the ACMG list that the
/// carrier list does not hold has a dominant condition only.
pub fn one_copy(gene: &str) -> Option<OneCopy> {
    CarrierEligibility::of_gene(gene, None).one_copy()
}

/// The condition the carrier list gives `gene`, when it has the gene.
pub fn condition(gene: &str) -> Option<&'static str> {
    known(gene)?.condition
}

/// The inheritance the carrier list gives `gene`, when it has the gene.
pub fn inheritance(gene: &str) -> Option<&'static str> {
    known(gene)?.listed.map(|(inheritance, _)| inheritance)
}

/// Whether the carrier list sets the allele `chrom:pos:ref:alt` of `gene`
/// aside (a hypomorph or a pseudodeficiency allele).
pub fn sets_aside(gene: &str, allele: &str) -> bool {
    known(gene).is_some_and(|gene| {
        gene.severity
            .split(';')
            .any(|entry| entry.split_whitespace().nth(1) == Some(allele))
    })
}

/// Off-list autosomal-dominant genes whose genomic spans overlap or lie near
/// recessive carrier genes.
pub fn dominant_off_list_genes() -> &'static [&'static str] {
    &DOMINANT_OFF_LIST
}

/// Genes with a known one-copy risk held for clinical review.
pub fn one_copy_risk_genes() -> &'static [&'static str] {
    &ONE_COPY_RISK
}

/// Whether `field` names one gene, that gene is on the carrier list, and the
/// list and `ONE_COPY_RISK` know only an autosomal recessive condition of
/// it. A field that names several genes, or none the list has, does not say
/// in which gene the one changed copy is.
pub fn recessive_only(field: &str) -> bool {
    CarrierEligibility::of_gene_field(field, None).is_unaffected_ar_carrier()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_symbol_is_the_lists_whatever_its_case_and_the_spaces_around_it() {
        for (raw, gene) in [
            ("mutyh", "MUTYH"),
            ("MUTYH ", "MUTYH"),
            (" Prkar1a\t", "PRKAR1A"),
            ("C9ORF72", "C9orf72"),
            ("ret", "RET"),
            (" Unknown1 ", "Unknown1"),
            ("", ""),
        ] {
            assert_eq!(symbol(raw), gene, "{raw:?}");
        }
        assert_eq!(
            symbols("mutyh&TOE1, |. ;trex1").collect::<Vec<_>>(),
            ["MUTYH", "TOE1", "TREX1"]
        );
        // Two genes that differ in case only would lose one here.
        let listed = CARRIER_LIST
            .lines()
            .filter(|line| !line.starts_with('#'))
            .skip(1);
        let listed: Vec<_> = listed.map(|l| l.split('\t').next().unwrap()).collect();
        assert!(listed.len() > 3_000);
        assert!(listed.iter().all(|gene| symbol(gene) == *gene));
    }

    #[test]
    fn why_one_copy_matters() {
        for (gene, why) in [
            ("TREX1", Some(OneCopy::Dominant)),
            ("trex1", Some(OneCopy::Dominant)),
            ("BRIP1", Some(OneCopy::Dominant)),
            ("PROS1", Some(OneCopy::Dominant)),
            ("PRKAR1A", Some(OneCopy::Dominant)),
            ("TP53", Some(OneCopy::Dominant)),
            ("IKBKG", Some(OneCopy::XDominant)),
            ("GLA", Some(OneCopy::XDominant)),
            ("CASQ2", Some(OneCopy::Risk)),
            ("MBD4", Some(OneCopy::Risk)),
            ("nbn ", Some(OneCopy::Risk)),
            ("MC1R", Some(OneCopy::Risk)),
            ("CFTR", None),
            ("G6PD", None),
            ("NOTAGENE", None),
        ] {
            assert_eq!(one_copy(gene), why, "{gene}");
        }
    }

    /// The shared classification gives every gene the answer that the rules
    /// before it gave: the list's columns, then the one-copy risks.
    #[test]
    fn the_classification_agrees_with_the_rules_before_it_for_every_gene() {
        let columns = |inheritance: &str, dominant: &str, gene: &str| match (inheritance, dominant)
        {
            ("XLD", _) | (_, "XLD") => Some(OneCopy::XDominant),
            (_, "AD" | "SD") => Some(OneCopy::Dominant),
            _ => ONE_COPY_RISK.contains(&gene).then_some(OneCopy::Risk),
        };
        let conditions = [
            "",
            "not provided",
            "Demo syndrome, autosomal dominant 2",
            "Hypophosphatasia, Semidominant",
            "Demo syndrome, autosomal recessive",
        ];
        let mut seen = [0; 4];
        for gene in KNOWN.values() {
            let name = gene.symbol;
            let before = match gene.listed {
                Some((inheritance, dominant)) => columns(inheritance, dominant, name),
                None if ONE_COPY_RISK.contains(&name) => Some(OneCopy::Risk),
                None => Some(OneCopy::Dominant),
            };
            assert_eq!(one_copy(name), before, "{name}");
            seen[before.map_or(0, |why| 1 + why as usize)] += 1;
            assert_eq!(
                recessive_only(name),
                before.is_none() && gene.listed.is_some_and(|(mode, _)| mode == "AR"),
                "{name}"
            );
            // Whether two hits in the gene are read as a pair.
            for condition in conditions {
                assert_eq!(
                    CarrierEligibility::of_gene(name, Some(condition))
                        .one_copy()
                        .is_none(),
                    before.is_none() && !super::super::clinvar::names_dominant_condition(condition),
                    "{name}: {condition}"
                );
            }
        }
        // Each answer is there, so no arm of the comparison is empty.
        assert!(seen.iter().sum::<usize>() > 3_000, "{seen:?}");
        assert!(seen.iter().all(|n| *n > 0), "{seen:?}");
    }

    #[test]
    fn only_one_listed_gene_with_no_other_reading_is_recessive_only() {
        for gene in ["CFTR", " cftr", "PAH", "CFTR|"] {
            assert!(recessive_only(gene), "{gene}");
        }
        for gene in [
            "MUTYH",
            "mutyh",
            "MUTYH ",
            "NBN",
            "CASQ2",
            "BRIP1",
            "G6PD",
            "PHEX",
            "CFTR,PAH",
            "PAH&ASCL1",
            "NOTAGENE",
            ".",
            "",
        ] {
            assert!(!recessive_only(gene), "{gene}");
        }
    }

    #[test]
    fn an_acmg_gene_off_the_carrier_list_has_a_dominant_condition_only() {
        let rows = ACMG_LIST.lines().filter(|line| !line.starts_with('#'));
        let off: Vec<_> = rows
            .skip(1)
            .map(|line| line.split('\t').collect::<Vec<_>>())
            .filter(|row| known(row[0]).unwrap().listed.is_none())
            .collect();
        assert!(off.len() > 20, "{}", off.len());
        assert!(off.iter().all(|row| row[2] == "AD"), "{off:?}");
    }

    /// A gene that joins the carrier list takes its mark from there.
    #[test]
    fn no_gene_named_as_off_the_list_is_on_it() {
        let listed: Vec<_> = DOMINANT_OFF_LIST
            .iter()
            .filter(|gene| known(gene).is_some_and(|known| known.listed.is_some()))
            .collect();
        assert!(listed.is_empty(), "{listed:?}");
    }
}
