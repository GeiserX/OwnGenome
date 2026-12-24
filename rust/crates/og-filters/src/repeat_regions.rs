//! The repeat regions of STRchive's ExpansionHunter export that are wrong,
//! and what they are corrected to.
//!
//! ExpansionHunter counts a repeat as whole units between the two ends of
//! its region. STRchive v2.28.0 (and still v2.31.0) gives some loci a region
//! that is a base or more too long, that starts inside a unit, or that takes
//! in DNA beside the repeat. The count is then too high, or the longer of
//! two alleles is missed. `og str catalog` writes the corrected region, and
//! og-summary tells by the region of a record which one was counted
//! (docs/09-str-expansions.md).

/// The regions of a locus and the structure that names their units.
type Tracts = (&'static [&'static str], &'static str);

/// One locus and its correction.
#[derive(Debug)]
pub struct Fix {
    /// STRchive's id.
    pub id: &'static str,
    /// The name of the graded repeat in the catalog.
    pub locus: &'static str,
    /// Which of the regions is the graded one.
    pub graded: usize,
    pub from: Tracts,
    pub to: Tracts,
    /// Where the corrected region is published.
    pub source: &'static str,
}

const EXPANSION_HUNTER: &str = "ExpansionHunter v5.0.0, variant_catalog/grch38";
const GNOMAD: &str =
    "Broad Institute str-analysis f00a0aa4, variant_catalog_without_offtargets.GRCh38";
// The published sizes of these two count alanines, so the region is the
// whole run of alanine codons in GRCh38.
const PABPN1: &str = "GRCh38, the 10 alanine codons that GeneReviews NBK1126 counts as (GCN)10";
const PRDM12: &str = "GRCh38, the 12 alanine codons that PMID 26005867 counts";

const fn fix(
    id: &'static str,
    locus: &'static str,
    graded: usize,
    from: Tracts,
    to: Tracts,
    source: &'static str,
) -> Fix {
    Fix {
        id,
        locus,
        graded,
        from,
        to,
        source,
    }
}

#[rustfmt::skip]
pub const FIXES: [Fix; 39] = [
    fix("OPDM5_ABCD3", "ABCD3", 0, (&["chr1:94418421-94418444"], "(CCG)*"), (&["chr1:94418421-94418442"], "(GCC)*"), GNOMAD),
    fix("NIID_NOTCH2NLC", "NOTCH2NLC", 0, (&["chr1:149390802-149390842"], "(CGG)*"), (&["chr1:149390802-149390841"], "(GGC)*"), GNOMAD),
    fix("NME_NAXE", "NAXE", 0, (&["chr1:156591765-156591783"], "(CCGGG)*"), (&["chr1:156591765-156591780"], "(GGGCC)*"), GNOMAD),
    fix("FRA2A_AFF3", "AFF3", 0, (&["chr2:100104798-100104824"], "(CCG)*"), (&["chr2:100104798-100104822"], "(GCC)*"), GNOMAD),
    fix("GDPAG_GLS", "GLS", 0, (&["chr2:190880872-190880920"], "(CAG)*"), (&["chr2:190880872-190880920"], "(GCA)*"), EXPANSION_HUNTER),
    fix("SCA7_ATXN7", "ATXN7", 0, (&["chr3:63912684-63912715", "chr3:63912715-63912727"], "(CAG)*(CCG)*"), (&["chr3:63912684-63912714", "chr3:63912714-63912726"], "(GCA)*(GCC)+"), EXPANSION_HUNTER),
    fix("BPES_FOXL2", "FOXL2", 0, (&["chr3:138946019-138946062"], "(NGC)*"), (&["chr3:138946020-138946062"], "(NGC)*"), GNOMAD),
    fix("CCHS_PHOX2B", "PHOX2B", 0, (&["chr4:41745972-41746032"], "(NGC)*"), (&["chr4:41745972-41746032"], "(GCN)*"), EXPANSION_HUNTER),
    fix("SCA12_PPP2R2B", "PPP2R2B", 0, (&["chr5:146878727-146878759"], "(CTG)*"), (&["chr5:146878727-146878757"], "(GCT)*"), EXPANSION_HUNTER),
    fix("OPDM_FAM193B", "FAM193B", 0, (&["chr5:177554489-177554531"], "(CCG)*"), (&["chr5:177554489-177554531"], "(CGC)*"), GNOMAD),
    fix("SCA1_ATXN1", "ATXN1", 0, (&["chr6:16327633-16327724"], "(CTG)*"), (&["chr6:16327633-16327723"], "(TGC)*"), EXPANSION_HUNTER),
    fix("SCA17_TBP", "TBP", 0, (&["chr6:170561906-170562017"], "(CAG)*"), (&["chr6:170561906-170562017"], "(GCA)*"), EXPANSION_HUNTER),
    fix("FRA7A_ZNF713", "ZNF713", 0, (&["chr7:55887600-55887639"], "(CGG)*"), (&["chr7:55887600-55887639"], "(GCG)*"), GNOMAD),
    fix("OPDM1_LRP12", "LRP12", 0, (&["chr8:104588970-104588999"], "(CCG)*"), (&["chr8:104588970-104588997"], "(CGC)*"), GNOMAD),
    fix("FTDALS1_C9orf72", "C9ORF72", 0, (&["chr9:27573484-27573546"], "(CCCCGG)*"), (&["chr9:27573528-27573546"], "(GGCCCC)*"), EXPANSION_HUNTER),
    fix("HSAN-VIII_PRDM12", "PRDM12", 0, (&["chr9:130681605-130681641"], "(CCG)*"), (&["chr9:130681605-130681641"], "(CGC)*"), PRDM12),
    fix("OPML1_NUTM2B-AS1", "NUTM2B-AS1", 0, (&["chr10:79826383-79826404"], "(CGG)*"), (&["chr10:79826383-79826404"], "(GGC)*"), GNOMAD),
    fix("JBS_CBL", "CBL", 0, (&["chr11:119206289-119206323"], "(CGG)*"), (&["chr11:119206289-119206322"], "(CGG)*"), EXPANSION_HUNTER),
    fix("DRPLA_ATN1", "ATN1", 0, (&["chr12:6936716-6936775"], "(CAG)*"), (&["chr12:6936716-6936773"], "(CAG)*"), EXPANSION_HUNTER),
    fix("SCA2_ATXN2", "ATXN2", 0, (&["chr12:111598949-111599019"], "(CTG)*"), (&["chr12:111598949-111599018"], "(GCT)*"), EXPANSION_HUNTER),
    fix("OPDM4_RILPL1", "RILPL1", 0, (&["chr12:123533720-123533750"], "(CGG)*"), (&["chr12:123533720-123533750"], "(GGC)*"), GNOMAD),
    fix("SCA8_ATXN8OS", "ATXN8OS", 1, (&["chr13:70139353-70139383", "chr13:70139383-70139429"], "(CTA)*(CTG)*"), (&["chr13:70139353-70139383", "chr13:70139383-70139428"], "(CTA)*(CTG)*"), EXPANSION_HUNTER),
    fix("HPE5_ZIC2", "ZIC2", 0, (&["chr13:99985448-99985494"], "(GCN)*"), (&["chr13:99985448-99985493"], "(GCN)*"), GNOMAD),
    fix("SCA27B_FGF14", "FGF14", 0, (&["chr13:102161574-102161726"], "(AAG)*"), (&["chr13:102161574-102161724"], "(AAG)*"), GNOMAD),
    fix("OPMD_PABPN1", "PABPN1", 0, (&["chr14:23321472-23321503"], "(GCN)*"), (&["chr14:23321472-23321502"], "(GCN)*"), PABPN1),
    fix("SCA51_THAP11", "THAP11", 0, (&["chr16:67842862-67842950"], "(CAG)*"), (&["chr16:67842863-67842950"], "(CAG)*"), GNOMAD),
    fix("SCA4_ZFHX3", "ZFHX3", 0, (&["chr16:72787694-72787758"], "(CCG)*"), (&["chr16:72787694-72787757"], "(GCC)*"), GNOMAD),
    fix("HDL2_JPH3", "JPH3", 0, (&["chr16:87604282-87604329"], "(CTG)*"), (&["chr16:87604287-87604329"], "(CTG)*"), EXPANSION_HUNTER),
    fix("FECD3_TCF4", "TCF4", 0, (&["chr18:55586153-55586229"], "(CAG)*"), (&["chr18:55586155-55586227"], "(CAG)*"), EXPANSION_HUNTER),
    fix("SCA6_CACNA1A", "CACNA1A", 0, (&["chr19:13207858-13207898"], "(CTG)*"), (&["chr19:13207858-13207897"], "(CTG)*"), EXPANSION_HUNTER),
    fix("OPDM2_GIPC1", "GIPC1", 0, (&["chr19:14496041-14496075"], "(CCG)*"), (&["chr19:14496041-14496074"], "(CCG)*"), EXPANSION_HUNTER),
    fix("EDM1-PSACH_COMP", "COMP", 0, (&["chr19:18786034-18786050"], "(CGT)*"), (&["chr19:18786034-18786049"], "(GTC)*"), GNOMAD),
    fix("DM1_DMPK", "DMPK", 0, (&["chr19:45770204-45770266"], "(CAG)*"), (&["chr19:45770204-45770264"], "(CAG)*"), EXPANSION_HUNTER),
    fix("SCA36_NOP56", "NOP56", 0, (&["chr20:2652732-2652757", "chr20:2652757-2652775"], "(GGCCTG)*(CGCCTG)*"), (&["chr20:2652733-2652757", "chr20:2652757-2652775"], "(GGCCTG)*(CGCCTG)*"), EXPANSION_HUNTER),
    fix("EPM1_CSTB", "CSTB", 0, (&["chr21:43776442-43776479"], "(CGCGGGGCGGGG)*"), (&["chr21:43776443-43776479"], "(CGCGGGGCGGGG)*"), EXPANSION_HUNTER),
    fix("EPM_CSNK1E", "CSNK1E", 0, (&["chr22:38317282-38317375"], "(CCG)*"), (&["chr22:38317282-38317306"], "(GCC)*"), GNOMAD),
    fix("SBMA_AR", "AR", 0, (&["chrX:67545316-67545419"], "(CAG)*"), (&["chrX:67545316-67545385"], "(GCA)*"), EXPANSION_HUNTER),
    fix("FXS_FMR1", "FMR1", 0, (&["chrX:147912049-147912111"], "(CGG)*"), (&["chrX:147912050-147912110"], "(CGG)*"), EXPANSION_HUNTER),
    fix("FRAXE_AFF2", "AFF2", 0, (&["chrX:148500604-148500753"], "(CCG)*"), (&["chrX:148500631-148500691"], "(GCC)*"), EXPANSION_HUNTER),
];

/// Which region a record was counted on.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Counted {
    /// STRchive's wrong one.
    Wrong,
    /// The corrected one.
    Corrected,
    /// Neither: another catalog, or a release that nobody has checked.
    Other,
}

/// The unit of the `n`th repeat of a structure like `(CTA)*(CTG)*`.
fn unit(structure: &str, n: usize) -> &str {
    structure
        .split('(')
        .nth(n + 1)
        .and_then(|s| s.split(')').next())
        .unwrap_or("")
}

impl Fix {
    /// Whether these are the wrong regions, so that a release which
    /// corrects them itself is left alone.
    #[must_use]
    pub fn applies(&self, regions: &[&str], structure: &str) -> bool {
        (regions, structure) == self.from
    }

    /// Whether these are the corrected regions already.
    #[must_use]
    pub fn done(&self, regions: &[&str], structure: &str) -> bool {
        (regions, structure) == self.to
    }

    fn is(&self, tracts: Tracts, region: &str, ru: &str) -> bool {
        tracts.0[self.graded] == region && unit(tracts.1, self.graded) == ru
    }
}

/// The correction of the graded repeat `locus`.
#[must_use]
pub fn of_locus(locus: &str) -> Option<&'static Fix> {
    FIXES.iter().find(|f| f.locus == locus)
}

/// The correction of STRchive's locus `id`.
#[must_use]
pub fn of_id(id: &str) -> Option<&'static Fix> {
    FIXES.iter().find(|f| f.id == id)
}

/// Which region the VCF record of the graded repeat `locus` was counted on.
/// ExpansionHunter writes the region as POS and END and the unit as RU.
/// None for a locus without a correction.
#[must_use]
pub fn counted(locus: &str, chrom: &str, pos: &str, end: &str, ru: &str) -> Option<Counted> {
    let f = of_locus(locus)?;
    let chrom = chrom.strip_prefix("chr").unwrap_or(chrom);
    let region = format!("chr{chrom}:{pos}-{end}");
    Some(if f.is(f.to, &region, ru) {
        Counted::Corrected
    } else if f.is(f.from, &region, ru) {
        Counted::Wrong
    } else {
        Counted::Other
    })
}
