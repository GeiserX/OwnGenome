//! The report's caveats and the state notes of a section.
//!
//! A caveat (`*_NOTE`) states the limit of the method behind a number. Each
//! card declares the caveats it shows, and the HTML writer prints them under
//! the card's title. The text report prints them in the card's lines. The
//! registry also supplies the same caveats to charts and the live site.

use crate::model::{Malformed, Section, State, py};

pub use og_caveat::{CLINVAR_FREQ_NOTE, CLINVAR_SCOPE_NOTE, CPSR_NOTE};
pub const CALLABILITY_NOTE: &str = "A gene listed as not read could not be read reliably: too few of its reads were placed \
    on it with confidence, so a 'no finding' in it says nothing. A gene with a caller of \
    its own is left to that caller's section. Read means read depth and mapping quality \
    only: base quality is not checked here, so a gene that was read is not proof that every \
    genotype in it was called.";
pub const HLA_NOTE: &str = "HLA typing from short-read WGS is approximate. If either HLA-A or HLA-B allele has a \
    T1K quality of 0 or less, that gene is not passed to PharmCAT (step 36). Before \
    starting a drug linked to an HLA allele, confirm the allele, present or absent, with a \
    clinical HLA test. Transplant matching needs clinical HLA typing.";
pub const EH_NOTE: &str = "Repeat-expansion calls from short reads can be wrong at some loci, and a long expansion \
    cannot be sized. Disease thresholds: docs/results/structural-and-repeats.md.";
pub const TELOMERE_NOTE: &str = "Relative telomere content (intratelomeric reads per million reads with 48-52% GC), not \
    a telomere length: compare it only with samples of a similar age from the same specimen type \
    (saliva and blood differ), the same library preparation and the same sequencing batch; \
    a shared platform alone is not enough (docs/10-telomere-analysis.md).";
pub const ANCESTRY_FINE_NOTE: &str = "Each name is a group of reference populations we put together and named, not a \
    nationality. Continental groups are well apart except West Eurasia and Central and South \
    Asia, which lie on a cline: a split between them, or a painted segment of one in the \
    other, is weak evidence (in a 50/50 benchmark mix of the two, the painter gave 72% of bases \
    the right pair of groups, in either order). \
    Neighbouring regions are not well apart either: splits within Iberia are weak for every \
    method, and Greek and Southern Italian ancestry overlap. Read a regional fraction with its bootstrap range. See \
    docs/26b-ancestry-fine.md.";
pub const TRAITS_NOTE: &str = "Each reading is what the cited studies found on average in the people they studied, not \
    a diagnosis. A row marked ancestry reads differently in other populations; its note \
    says how.";
pub const EXOMISER_NOTE: &str = "A ranking to bring to a clinical geneticist, not a diagnosis: a high score means the \
    gene ranks high on these symptoms together with its variants' scores, not that its \
    variant is damaging or causes them. Neither its scores nor its class decides that: a \
    clinical geneticist or laboratory classifies the variant (the \
    variant_score column is the gene's EXOMISER_GENE_VARIANT_SCORE, repeated on each of its \
    variants), and an empty or low list does not rule a genetic cause out. Coding and splice variants only: \
    deep-intronic splice changes are removed before scoring, unless Exomiser's ClinVar data lists them as \
    pathogenic or likely pathogenic with 1 star or more (docs/48-exomiser.md). A recessive rank on two \
    heterozygous variants does not show that they are on different copies of the gene. The ACMG-style class \
    beside each variant is Exomiser's automatic one, not an independent classification of the variant: it adds \
    PP4 at Moderate strength when the gene matches the symptom terms given, and PP5 (up to \
    Strong) from ClinVar, so the class changes with the terms. The criteria it applied are \
    in brackets.";
pub const ANCIENT_NOTE: &str = "Closeness on this PCA is genetic similarity, not descent: a genome near an ancient \
    group resembles it on these axes, which neither shows nor rules out that you descend from \
    those people, and two very different histories can land on the same spot. The axes \
    describe variation within West Eurasia: a genome with most of its ancestry from elsewhere \
    falls at the edge, and its nearest groups say little. qpAdm models are not part of step \
    44; docs/44-ancient.md says how to read the plot.";
pub const COUPLE_NOTE: &str = "A screen, not a diagnosis: the couple report (couple_<a>_<b>.md in the family folder) \
    lists the genes, variant types and repeats it does not see. These counts are of its \
    gene table: a carrier deletion allele from read depth (step 35), and a possible shared \
    risk it adds, is in that report only. Partners who are related can share a variant from a \
    common ancestor that is rare, private to the family or of uncertain significance, which \
    this screen of listed genes does not count: for partners who are second cousins or \
    closer, ACMG suggests broader carrier testing (its tier 4). See a genetic counsellor \
    before acting on a result, or on its absence (docs/39-couple.md).";
pub const PRS_ANCESTRY_NOTE: &str = "Most PRS scores were developed in European-ancestry populations and predict less well \
    for other ancestries, even with an ancestry-adjusted percentile.";
pub const PHARMCAT_NOTE: &str = "PharmCAT calls star alleles and phenotypes from the positions the VCF of this genome \
    holds, in the genes it covers. It reads single-base changes and short insertions or \
    deletions there, but sees no whole-gene deletion, duplication or hybrid gene, and an \
    allele defined at a position the VCF does not hold is missing evidence, not absent. It \
    does not call CYP2D6, HLA-A or HLA-B from the VCF: step 36 passes them on as outside \
    calls when it can, CYP2D6 only when pypgx and Cyrius agree. Its drug guidance is for a \
    prescriber to read with you: never change a medicine on this report alone.";
pub const CPIC_NOTE: &str = "CPIC recommendations follow the phenotype PharmCAT called. They are guidance for \
    prescribers, not a prescription. A gene that was not called has no recommendation here, \
    and that is not the same as a typical response.";
pub const PGX_CALLERS_NOTE: &str = "CYP2D6 sits beside its look-alike CYP2D7, and short reads often cannot tell them apart, \
    so pypgx, Cyrius and step 36 can disagree or give no call. A disagreement or a missing \
    call means the gene was not read reliably here. A clinical CYP2D6 test is the next step: \
    ask whether it detects the *5 deletion, duplications (and which allele is duplicated) and \
    CYP2D6-CYP2D7 hybrids, because a panel test reports an allele it does not test \
    as another one, often *1 or *2.";
pub const VNTYPER_NOTE: &str = "The MUC1 repeat is long and GC-rich, and short reads cover it unevenly. VNtyper looks \
    only for known frameshifts in it: a negative result lowers the chance of those and does \
    not rule out ADTKD-MUC1, and a positive one needs a clinical test (SNaPshot for dupC) \
    to confirm it.";
pub const SV_CALLERS_NOTE: &str = "Short reads find large deletions and duplications better than insertions and \
    inversions, and the callers disagree on many events. The totals count every call, most \
    of them common in the population; only the AnnotSV class 4 and 5 rows are graded for \
    disease. AnnotSV grades only copy-number losses and gains (deletions and duplications): \
    insertions, inversions and breakends it does not read as a loss or gain, such as a \
    balanced translocation, get no class and never reach that table.";
pub const COVERAGE_NOTE: &str = "Mean depth is an average over the genome: some genes get far fewer reads. The gene \
    callability card checks only a catalog of hard-to-read genes (assets/callability_genes.tsv); \
    other genes are not checked one by one, so a gene missing from the card was not \
    necessarily read well. The sex, identity and contamination checks flag a sex \
    mismatch, contamination, and a duplicate or unexpected match within the run. They \
    cannot confirm the sample is the named person: a swap with someone of the same sex \
    passes them. That needs an independent sample from the same person, or an expected \
    relationship checked in the family step.";
/// COVERAGE_NOTE for an exome: its mean is over the capture targets only.
pub const COVERAGE_ON_TARGET_NOTE: &str = "Mean on-target depth is an average over the exome capture \
    targets, a small part of the genome: outside them the genome was barely read and is not \
    assessed. Some genes get far fewer reads. The gene callability card checks only a \
    catalog of hard-to-read genes (assets/callability_genes.tsv); other genes are not checked \
    one by one, so a gene missing from the card was not necessarily read well. The \
    sex, identity and contamination checks flag a sex mismatch, contamination, and a \
    duplicate or unexpected match within the run. They cannot confirm the sample is the \
    named person: a swap with someone of the same sex passes them. That needs an independent \
    sample from the same person, or an expected relationship checked in the family step.";
/// COVERAGE_NOTE for a run whose step 16b measured the ACMG SF and CPIC genes
/// too.
pub const COVERAGE_PANEL_NOTE: &str = "Mean depth is an average over the genome: some genes get far fewer reads. The \
    gene callability card checks only the hard-to-read, ACMG SF and CPIC genes of \
    assets/callability_genes.tsv; other genes are not checked one by one, so a gene missing \
    from the card was not necessarily read well. The sex, identity and contamination checks \
    flag a sex mismatch, contamination, and a duplicate or unexpected match within the run. \
    They cannot confirm the sample is the named person: a swap with someone of the same sex \
    passes them. That needs an independent sample from the same person, or an expected \
    relationship checked in the family step.";
/// COVERAGE_ON_TARGET_NOTE for such a run.
pub const COVERAGE_ON_TARGET_PANEL_NOTE: &str = "Mean on-target depth is an average over the exome capture \
    targets, a small part of the genome: outside them the genome was barely read and is not \
    assessed. Some genes get far fewer reads. The gene callability card checks only the \
    hard-to-read, ACMG SF and CPIC genes of assets/callability_genes.tsv; other genes are not \
    checked one by one, so a gene missing from the card was not necessarily read well. The \
    sex, identity and contamination checks flag a sex mismatch, contamination, and a \
    duplicate or unexpected match within the run. They cannot confirm the sample is the \
    named person: a swap with someone of the same sex passes them. That needs an independent \
    sample from the same person, or an expected relationship checked in the family step.";
pub const VARIANTS_NOTE: &str = "The record counts hold every record of the caller's VCF, also RefCall records (a site \
    that looks like the reference, 0/0) and other filtered ones, and SNP and indel records \
    are counted by shape. The variants the sample has are the PASS records whose genotype \
    carries an ALT allele: a whole genome usually holds 4 to 5 million, most of them common. \
    A count says nothing about health on its own.";
pub const ARRAY_VARIANTS_NOTE: &str = "Counts of the genotypes in the input file, not calls this pipeline made from \
    reads. A genotyping chip reads only its probe sites, and most of them match the reference; a \
    vendor VCF holds the calls of the vendor's own pipeline. A count says nothing about health on its own.";
pub const LPA_NOTE: &str = "The KIV-2 repeat count from read depth is a research estimate, not an Lp(a) level: the \
    level is a blood test, and the count explains only part of the difference between \
    people. The count is the total over both chromosomes: a typical or high total can \
    still hold one small apo(a) isoform, which goes with a higher Lp(a) level.";
pub const CDNA_SCAN_NOTE: &str = "A locus with reads that jump from one exon to the next suggests spliced DNA: cDNA or \
    plasmid contamination, or a processed copy of the gene the person carries. The scan does \
    not tie the junctions to one transcript, so a deletion or an alignment artifact can look \
    the same. Check the reads before trusting a variant call there.";
pub const DEEP_INTRONIC_NOTE: &str = "Known pathogenic deep intronic sites, reported on every run: they lie far from any \
    exon, so most filters miss them. Each row is one listed position: 'ref' with a GQ is a \
    reference call at that position only, not a result for the gene; 'ref (low confidence)' \
    is one below the call floor, and 'ref (shallow)' one below the depth floor or at a \
    depth that is not known; 'no call' says nothing either way.";
pub const HLA_DERIVED_NOTE: &str = "Information about alleles, not a diagnosis: each line is an association reported in the \
    cited study. Carrying an allele does not mean the condition or reaction will happen, \
    and not carrying it does not rule it out. The genotypes are unphased.";
pub const MT_HAPLOGROUP_NOTE: &str = "The mitochondrial haplogroup follows one line only, the direct maternal line (your \
    mother, her mother and so on back): one line among the many ancestors you descend from. \
    It does not give your ethnicity or your overall ancestry.";
/// The Y haplogroup note: `og y tree-place` prints it under a placement, so
/// its text lives in og-reports.
pub use og_reports::ytree::Y_HAPLOGROUP_NOTE;
pub const KIR_NOTE: &str = "KIR genotypes as T1K typed them. No step interprets them: they matter for transplant \
    matching and some immune conditions, not for drug guidance.";
pub const MOSAIC_NOTE: &str = "Loss of chrY in a share of the blood cells of men, and of one chrX in women, becomes \
    more common with age. Population studies link loss of Y with smoking and with higher \
    rates of heart disease and some cancers; loss of X is less studied. That is a \
    population-level association, not a diagnosis for one person. This depth estimate \
    cannot tell a loss in fewer than about 10% of the cells from depth noise between \
    libraries; phased allele-balance methods (MoChA over PAR1 or chrX), which this pipeline \
    does not run on the sex chromosomes, can see smaller losses (docs/33-sample-qc.md). This reads the DNA as blood \
    DNA: saliva or cheek-swab DNA holds fewer blood cells, so a loss shows in a smaller \
    share and is missed more often.";
pub const COMPHET_NOTE: &str = "A pair can hit both copies of the gene only in trans. cis: one copy carries both \
    variants. unknown: fewer than 2 reads or read pairs cover both positions, the reads \
    disagree, or there is no BAM; the pairs table gives the reason. A parent's genome or \
    long reads can phase it. Every pair: slivar/<sample>_compound_het_pairs.tsv";
pub const SAME_CODON_NOTE: &str = "VEP reads each variant alone. Two single-base changes in one codon on the same copy \
    of a gene make one new codon, which can be another amino acid, a stop neither gives \
    alone, or no stop where one alone gives one. Every other list of this report still shows \
    each change alone, so read this one beside them. A row whose phase is unknown holds only \
    if the changes share a copy. Small insertions and deletions are not read \
    together, so two that restore the reading frame still show as two frameshifts. Every \
    codon: slivar/<sample>_same_codon.tsv (docs/31-slivar.md)";
pub const ANNOTSV_NOTE: &str = "A deletion on the exon edges of a transcript (the reads of a processed transcript or \
    cDNA aligned across an intron) or one at 1% or more in AnnotSV's benign set is unlikely \
    to be a rare pathogenic SV: check the reads before acting on it (docs/05-annotsv.md). A \
    call two callers made is better corroborated than one a single caller made, but large \
    deletions and duplications between segmental duplications (the recurrent genomic \
    disorders) are often seen by the depth caller alone, so a single-caller class 4 or 5 \
    call still needs a clinical test. Step 05's rules (assets/sv_rule_regions.tsv and the \
    read-depth check) set aside a class 4 or 5 call, its class unchanged, when it lies in a \
    coding tandem repeat, an immunoglobulin or T-cell receptor locus or the MHC, names a \
    pseudogene by a disease gene's alias, or its read depth does not show the change; those \
    calls are listed apart with the reason and are not counted here.";
pub const RFC1_NOTE: &str = "RFC1: Stranger's catalog sizes the degenerate AARRG unit and flags a low count, so the \
    motif decides. The motif count reads the reads at the locus; it cannot size a long \
    expansion.";
pub const NOT_GRADED_NOTE: &str = "Not graded: the repeat catalog gives these loci no thresholds (for MUC1, CEL, TYMS and \
    PLIN4 the reference repeat is longer than 300 bases, so no short read spans it), so \
    Stranger gives them no status. Not graded is not normal (docs/09-str-expansions.md).";
pub const PARALOG_NOTE: &str = "Paraphase reads PacBio HiFi reads only. A 'no call' means it could not resolve the \
    copy number; for SMN1 and SMN2 it saw one haplotype and the depth did not settle one \
    copy or two. A research estimate, not a diagnostic test: \
    confirm a result (for example an HBA deletion or one SMN1 copy) with a clinical \
    laboratory.";
pub const PARASCOPY_NOTE: &str = "Parascopy reads short reads at SMN1 and SMN2 and at the other loci of its catalog. A \
    quality under 20 or a filter other than PASS leaves a copy unresolved. HBA1 and HBA2, \
    CYP21A2 and the gene-dosage loci have no Parascopy model: step 35 counts them from read \
    depth against flanking sequence (CYP21A2 also from six sites where it differs from its \
    pseudogene CYP21A1P), which cannot say which chromosome lost or gained a copy. The \
    copy-number intervals (ClinGen's recurrent CNV regions, carrier deletion alleles, the \
    AZF regions) are read from depth too. A research estimate, not a diagnostic test: \
    confirm a result with a clinical laboratory (MLPA or qPCR; gap-PCR for \
    alpha-thalassaemia).";
pub const PARASCOPY_LOCI_NOTE: &str = "The other loci of step 35's catalog (assets/paralog_loci.tsv): agCN is the copies of \
    the gene and its paralogs together, read only with filter PASS and quality 20 or more; \
    which copy gained or lost one is not said. Not assessed names the reason (most often: \
    no read over the locus).";
pub const ACMG_NOTE: &str = "A list to review with a clinician, not a diagnosis. Each gene's ACMG SF v3.3 reporting \
    rule (assets/acmg_sf.tsv) is applied: one variant in a dominant gene; two in a \
    recessive gene such as MUTYH, BTD or ATP7B, even when their phase is unknown; HFE only \
    as homozygous p.C282Y. A variant the rule does not report is listed apart with the \
    reason. A rare HIGH-impact record is not a ClinVar classification, and it is not \
    checked against ClinVar's other classes: the ClinVar screen reads only records with a \
    pathogenic or likely pathogenic class, so an uncertain or benign class for the same \
    allele, an expert panel's among them, is not shown. Look the allele up in ClinVar \
    before acting on it. A reported finding raises the chance of the disease; many people \
    with one never develop it, and how often they do depends on the gene, the variant and \
    sometimes sex. Structural variants are screened here only in BRCA1, BRCA2, MLH1, \
    MSH2 (with a deletion of the 3' end of EPCAM) and LDLR; for the other genes, read the \
    AnnotSV structural-variant section. No finding here does not rule out a disease-causing \
    variant in these genes: a variant not yet classified in ClinVar, a copy-number change \
    outside the structural-variant screen, a repeat expansion or a change in a region short \
    reads map poorly can be missed.";
/// The genes whose AnnotSV class 4 or 5 structural variants the ACMG SF card
/// screens (`sv_cn yes` in assets/acmg_sf.tsv).
pub const ACMG_SV_GENES: &str = "BRCA1, BRCA2, MLH1, MSH2 (with EPCAM's 3' end) and LDLR";
pub const CARRIER_NOTE: &str = "Carrier list: the ClinVar P/LP hits of this sample in the genes of \
    assets/carrier_genes.tsv (autosomal recessive and X-linked conditions), one person, no \
    partner needed. In an autosomal recessive gene, a carrier of one change is usually \
    healthy; a child is at risk when both partners carry a disease-causing change for the \
    same condition (step 39). In an X-linked gene, a woman with one changed copy passes it \
    to each child with a 1 in 2 chance: a son who inherits it can be affected whatever her \
    partner carries, and the risk for a daughter also depends on the X she gets from her \
    father. Some women with one changed copy have signs themselves, so a clinician should \
    review it. A hypomorph or pseudodeficiency allele is set aside. No finding does not rule \
    out being a carrier: a variant not classified P/LP in ClinVar is not listed, and \
    copy-number or repeat changes (such as one SMN1 copy, an alpha-globin deletion or an \
    FMR1 expansion) need their own sections or a clinical test.";
pub const Y_TREE_NOTE: &str = "A second placement, on a public tree release newer than the one Yleaf carries, walked \
    from the reads by og y tree-place. The two can differ in depth and in name: branches \
    get renamed and split between releases, and the position tables differ. They should \
    not differ in lineage: when Yleaf's branch is neither above nor below this one, the \
    report says so, and at least one of the two placements is wrong. A branch is \
    taken when it has more derived than ancestral SNPs, and an ancestral call above it \
    blocks the branches below unless the SNPs below outvote that one site. Every level is \
    in y_haplogroup/<sample>_y_tree_path.tsv; docs/37-y-haplogroup.md says how the walk \
    works.";
pub const YSTR_NOTE: &str = "Repeat counts read from the genome with HipSTR, in FamilyTreeDNA's Y-111 order. A count \
    can differ from FamilyTreeDNA's by a fixed number of repeats at some markers, as labs \
    count some repeat blocks differently. It can also differ for one man's allele only: a \
    lab sizes the whole amplified fragment, so an insertion or deletion beside the repeat \
    changes the lab's value but not this count (a published DYS533 allele of 11 repeats \
    with such an insertion reads 14.1 in a lab). Compare with a known result before \
    trusting a difference. Multi-copy markers, repeats longer than the reads and markers with no region in HipSTR's marker set are not called. Every \
    marker, with its reads and notes, is in y_str/<sample>_y_str.tsv; \
    y_str/<sample>_y_str.csv is the same list for a spreadsheet.";
/// Holds `og_bloodtype::LAB_TYPE_CAVEAT` word for word, on one line (this
/// crate does not depend on og-bloodtype; og-live's tests tie the two).
pub const BLOODTYPE_NOTE: &str = "Predicted from the DNA at the variants that define each antigen, not typed from blood, \
    and not for transfusion, transplant or pregnancy (anti-D) decisions, which need a lab blood type. \
    RhD comes from the read depth over RHD; weak and partial D are not assessed. Genes that \
    turn down antigens from elsewhere in the genome are not read, such as KLF1 (the In(Lu) \
    type, which weakens Lutheran) and GATA1, and neither are null alleles outside the table, \
    such as BCAM null alleles behind Lu(a-b-): blood typing can find an antigen weak or \
    absent that is read here as present. The \
    evidence for each site is in bloodtype/<sample>_bloodtype_evidence.tsv.";
pub const ARCHAIC_NOTE: &str = "An estimate from IBDmix against the Altai and Vindija Neanderthals and the Altai \
    Denisovan: the share is of the analysed span, and a segment counts when either copy \
    carries it. A match is not always DNA from them: part of what any person gets is \
    sequence the archaic genomes share with modern humans for other reasons, including gene \
    flow from early modern humans into Neanderthals, and IBDmix cannot tell the direction \
    (Africans get some too). It joins the Altai and Vindija segments and skips the call-set \
    filters and CpG mask of Chen et al. 2020, so it is larger than the published per-person \
    totals by design (2.1 times their median for the benchmark genome HG002): compare it only \
    with other runs of this step, not with the usual figure of about 2%. Every segment: \
    archaic/<sample>_archaic_segments.tsv; \
    docs/43-archaic.md says where the numbers end. A gene listed beside a segment overlaps it; \
    this says nothing about whether you carry an archaic change in that gene or about any \
    health effect.";
pub const CHIP_NOTE: &str = "Clonal haematopoiesis is common with age and most people with it never get a blood \
    cancer: a call here is not a diagnosis. A call is a change in a narrow set of the best-known \
    classes in 13 CHIP genes (for example DNMT3A missense only at R882, and no TET2 missense), \
    found by Mutect2 without a matched normal; many changes the large CHIP studies count are \
    left out. Changes at 35% VAF or more stay outside the CHIP count. Supported hotspots are \
    listed separately for review because their origin is unresolved. This reads the DNA as blood DNA: saliva or cheek-swab DNA \
    holds fewer blood cells, so a clone shows at a lower VAF and is missed more often. \
    In population studies CHIP also went with a higher risk of coronary heart disease \
    (Jaiswal et al. 2017); a clinician can review the usual heart risk factors. This screen does \
    not measure that risk. docs/49-chip.md says how to read it.";
pub const LOCITYPER_NOTE: &str = "A second opinion beside the primary caller, never the call itself. Locityper (Prodanov \
    et al. 2025, Nat Genet, PMID 41107551) picks the two haplotypes of the HPRC pangenome \
    panel that best explain the reads at each locus; it names haplotypes of panel people \
    (<sample>.1 or .2), not alleles, so the two callers are shown side by side and not \
    compared. Filter: the authors' HLA and KIR benchmark filter (no warning, weighted \
    distance of 30 or less, fewer than 1000 or 20% unexplained reads). Every column: \
    locityper/<sample>_locityper.tsv.";
pub const VIRAL_NOTE: &str = "From the reads that do not map to the human genome, realigned to a fixed set of human \
    viral genomes. Not a test for an infection: most adults carry herpesviruses that stay \
    in their cells, and reagents carry viral DNA too. HHV-6 integration follows Liu et al. \
    2020 (depth over the viral genome at 0.30 of the human depth or more). The read \
    thresholds count single reads, so both reads of one DNA fragment can count: 10 counted \
    reads can be 5 fragments. Every genome: viral/<sample>_viral.tsv. From saliva or a cheek \
    swab, herpesvirus DNA can come from virus shed in the mouth, common in healthy adults; \
    figures from blood studies do not apply to such a sample.";
pub const MEI_NOTE: &str = "Alu, L1 and SVA copies the genome carries and the reference does not, found and \
    genotyped by MEGAnE (Kojima et al. 2023) from short read pairs. The catalog names known \
    disease alleles. A nearby call records an insertion in that window. Identifying the catalog \
    allele requires matching the breakpoint and inserted sequence. Not callable: too few \
    reads in that window to tell. Not seen is not proof of absence: short reads find an \
    SVA's edges, not its body. Call filtered out: MEGAnE called an insertion there but \
    flagged it (LC is low confidence), so it is not a finding, and not proof of absence \
    either. Every call: mei/<sample>_mei.tsv.";
pub const MCA_NOTE: &str = "Large gains, losses and copy-neutral losses of heterozygosity (CN-LOH) carried by a \
    share of the blood cells, from MoChA on the phased heterozygous sites of chr1 to chr22. \
    In a UK Biobank study they became more common with age and went with a higher risk of a \
    later blood cancer (Loh et al. 2018). That is a population-level association, not a \
    diagnosis; an event is confirmed on a new blood sample. A mosaic event can also be \
    constitutional, present since early development (a mosaic uniparental disomy or a mosaic \
    trisomy, for example): MoChA's filter removes only part of these, and one blood sample \
    cannot tell when an event arose or which tissues carry it. Below the floor nothing is \
    reported, and an event above it can still be missed, notably a CN-LOH carried by \
    nearly all of the cells, whose heterozygous sites then look homozygous (the phased-share \
    check counts only the sites still called heterozygous). This reads the DNA as blood DNA: \
    saliva or cheek-swab DNA holds fewer blood cells, so an event shows in a smaller share \
    and is missed more often. Every MoChA call, with the reason it was or was not \
    reported: mosaic/<sample>_mocha.tsv.";
macro_rules! roh_note {
    (group $group:literal) => {
        roh_note!(concat!(
            "Allele frequencies came from the panel's ",
            $group,
            " group."
        ))
    };
    ($af:expr) => {
        concat!(
            "Autosomes only: chrX and chrY are left out, and so is the part of a segment in a \
            centromere or heterochromatin band (GRCh38 cytoband acen, gvar, stalk), where few \
            markers map. ",
            $af
        )
    };
}

pub const ROH_NOTE: &str = roh_note!(
    "No population allele frequencies were used (bcftools roh --AF-dflt 0.4): \
    read the total and the short segments as rough; the long segments are the signal."
);
const ROH_GLOBAL_NOTE: &str = roh_note!("Allele frequencies came from the global panel.");
const ROH_GLOBAL_NO_TABLE_NOTE: &str = roh_note!(
    "Allele frequencies came from the global panel: there was no step 26 ancestry table \
    (no ancestry was run, or PRS failed)."
);
const ROH_GLOBAL_NO_GROUP_NOTE: &str = roh_note!(
    "Allele frequencies came from the global panel: no step 26 ancestry group reached 0.8."
);
const ROH_AFR_NOTE: &str = roh_note!(group "afr");
const ROH_AMR_NOTE: &str = roh_note!(group "amr");
const ROH_EAS_NOTE: &str = roh_note!(group "eas");
const ROH_NFE_NOTE: &str = roh_note!(group "nfe");
const ROH_SAS_NOTE: &str = roh_note!(group "sas");
const ROH_UNKNOWN_AF_NOTE: &str =
    roh_note!("The ROH file names an unrecognized allele-frequency mode.");

/// The ROH caveat identified by the first word of the step's AF header.
/// The flat-AF run has no header, as in summaries from before the panel.
/// A global header says why the global frequencies were used at its end
/// (scripts/11-roh-analysis.sh, modules/local/roh); one without a reason,
/// from an older run, gets the plain global note.
/// The caveat of the mean depth: `on_target` is the coverage section's flag,
/// true for an exome, whose mean is over the capture targets. `panel` is
/// whether the callability section holds the ACMG SF and CPIC genes; a
/// summary from before step 16b measured them does not.
pub fn coverage_note_key(on_target: Option<&pycompat::json::Value>, panel: bool) -> &'static str {
    match (on_target, panel) {
        (Some(pycompat::json::Value::Bool(true)), false) => "COVERAGE_ON_TARGET_NOTE",
        (Some(pycompat::json::Value::Bool(true)), true) => "COVERAGE_ON_TARGET_PANEL_NOTE",
        (_, false) => "COVERAGE_NOTE",
        (_, true) => "COVERAGE_PANEL_NOTE",
    }
}

pub fn roh_note_key(af_used: Option<&pycompat::json::Value>) -> &'static str {
    use pycompat::json::Value;
    let Some(Value::Str(af)) = af_used else {
        return "ROH_NOTE";
    };
    match af.split_whitespace().next() {
        Some("global") if af.ends_with("; no step 26 ancestry table") => "ROH_GLOBAL_NO_TABLE_NOTE",
        Some("global") if af.ends_with("; no step 26 group at 0.8 or more") => {
            "ROH_GLOBAL_NO_GROUP_NOTE"
        }
        Some("global") => "ROH_GLOBAL_NOTE",
        Some("afr") => "ROH_AFR_NOTE",
        Some("amr") => "ROH_AMR_NOTE",
        Some("eas") => "ROH_EAS_NOTE",
        Some("nfe") => "ROH_NFE_NOTE",
        Some("sas") => "ROH_SAS_NOTE",
        Some("0.4") => "ROH_NOTE",
        _ => "ROH_UNKNOWN_AF_NOTE",
    }
}
pub const CNVPYTOR_NOTE: &str = "Filtered: e-value below 0.01, under half of the reads with mapping quality 0 (q0) and \
    under half N bases (pN), no overlap with a centromere or heterochromatin band, and no \
    chrY call when the declared sex is female.";
pub const MITO_POLYC_NOTE: &str = "Length heteroplasmy in the D-loop length-variable tracts (the C runs at m.303-315, \
    m.568-573 and m.16184-16193, and the AC repeat at m.514-524) is common and usually \
    technical; it is listed here and not counted as heteroplasmy.";
pub const MITO_NOTE: &str = "ClinVar and gnomAD v3.1 (chrM sites) annotate the calls in step 20. MITOMAP \
    (mitomap.org) has the curated disease status of mtDNA variants; it is a manual lookup, \
    as it refuses scripted requests. Heteroplasmy levels are those of the sampled tissue and \
    can be much higher in others. The level of m.3243A>G in blood falls with age and can drop \
    below detection, so a low level or no call in blood or saliva does not rule out a \
    mitochondrial disease; urine or muscle can be the sample to test.";
pub const HAPLOCHECK_NOTE: &str = "haplocheck looks for a second mtDNA haplogroup in the reads. Another person of the \
    same maternal lineage, or a mixture below its detection limit, can go undetected, so a \
    no here does not rule out contamination; step 33 (VerifyBamID2 FREEMIX) checks nuclear \
    DNA for it.";
pub const ROH_UPD_NOTE: &str = "Long runs concentrated on one chromosome, with few elsewhere, are the sign of \
    isodisomy: both copies of that chromosome from one parent. They can also be chance in a \
    child of related parents. Which parent gave both copies cannot be told without the \
    parents' samples. A heterodisomy (two different copies from one parent) can leave no \
    runs, and a UPD that mixes both kinds may leave runs only over its isodisomic parts, so \
    no runs does not rule out a UPD. The parents' genotypes confirm a UPD. Where an imprinted region is listed, \
    a methylation test of that region tests for its imprinting disorder; on its own it does \
    not prove a UPD (docs/11-roh-analysis.md).";
pub const ROH_UPD_SCOPE_NOTE: &str = "The UPD check flags a chromosome whose runs of 5 Mb or more add up to at \
    least 20 Mb and to over half the length of all such runs: a pattern to investigate, not a \
    diagnosis of whole-chromosome isodisomy. A run at the end of a chromosome counts like any \
    other. Shorter runs do not count, so no flag does not rule out a segmental UPD, for example \
    a short terminal run on a chromosome with an imprinted region (docs/11-roh-analysis.md).";
pub const ROH_F_NOTE: &str =
    "F_ROH is the share of the autosomes (outside the bands) in runs of 5 Mb or more.";
pub const ROH_BAND_NOTE: &str = "The band is the row of docs/11-roh-analysis.md's table it is nearest to: an average, \
    and neighbouring rows overlap, so it is consistent with that relationship, not a proof \
    of it. In an endogamous or founder population, distant shared ancestry also adds long \
    runs, so F_ROH can be raised without closely related parents: the band compares F_ROH \
    with a pedigree average and is not a statement about the parents.";
pub const KARYOTYPE_NOTE: &str = "Named from the copy number of chrX and chrY in the reads. A mixed sample or a sample \
    swap can give the same numbers. A mosaic in about 30 to 70% of the cells gives numbers \
    between whole ones and no name; one in more of the cells can round to a whole number \
    and be named (a Y lost in 75% of the cells reads 45,X). Confirm with a karyotype or a \
    chromosomal microarray (docs/33-sample-qc.md).";
pub const MITO_DELETION_NOTE: &str = "A single large mtDNA deletion is often found in muscle and not in blood (except in \
    Pearson syndrome), so a blood sample with none does not rule one out \
    (docs/20-mtoolbox.md).";
pub const MITO_COPIES_NOTE: &str = "mtDNA copies per cell: twice the chrM depth over the autosomal depth, from the read \
    counts of the BAM index, for a whole-genome BAM. Step 20 run as an exome (MODEL_TYPE=WES) \
    gives none; an exome run without it can pass the read floor and still get a number, which \
    means nothing for an exome. Reads per base are a read-count proxy for depth: they hold only \
    when the chrM and autosomal reads have about the same aligned length, as in a short-read \
    library, and the number is not valid for a long-read BAM. It depends on the tissue and the \
    library, so it compares samples of one kind only. In blood it also depends on the mix of \
    cells: platelets carry mtDNA but no nucleus, so a sample with more platelets reads higher.";
pub const VIEWER_NOTE: &str = "    <p class=\"viewer\">The Viewer column opens the reads at each row in the genome \
    viewer on this computer (start it first: scripts/owngenome-view.sh &lt;sample&gt;, \
    docs/viewer.md).</p>";
pub const EXPLORE_NOTE: &str = "Nothing is uploaded by this pipeline. The docs link lists the files each service reads, \
    which steps 12 and 37 write when they run, and what an upload shares.";
pub const CONSUMER_NOTE: &str = "These files stay on this machine. Uploading one to a service shares your genotypes with \
    it, and with the relatives it matches you to: docs/40-export-consumer.md says what to \
    weigh first.";

/// Report caveats by name, including the ROH allele-frequency modes.
pub const NOTES: [(&str, &str); 75] = [
    ("CLINVAR_FREQ_NOTE", CLINVAR_FREQ_NOTE),
    ("CLINVAR_SCOPE_NOTE", CLINVAR_SCOPE_NOTE),
    ("CALLABILITY_NOTE", CALLABILITY_NOTE),
    ("HLA_NOTE", HLA_NOTE),
    ("EH_NOTE", EH_NOTE),
    ("TELOMERE_NOTE", TELOMERE_NOTE),
    ("ANCESTRY_FINE_NOTE", ANCESTRY_FINE_NOTE),
    ("TRAITS_NOTE", TRAITS_NOTE),
    ("EXOMISER_NOTE", EXOMISER_NOTE),
    ("ANCIENT_NOTE", ANCIENT_NOTE),
    ("COUPLE_NOTE", COUPLE_NOTE),
    ("PRS_ANCESTRY_NOTE", PRS_ANCESTRY_NOTE),
    ("PHARMCAT_NOTE", PHARMCAT_NOTE),
    ("CPIC_NOTE", CPIC_NOTE),
    ("PGX_CALLERS_NOTE", PGX_CALLERS_NOTE),
    ("CPSR_NOTE", CPSR_NOTE),
    ("VNTYPER_NOTE", VNTYPER_NOTE),
    ("SV_CALLERS_NOTE", SV_CALLERS_NOTE),
    ("COVERAGE_NOTE", COVERAGE_NOTE),
    ("COVERAGE_ON_TARGET_NOTE", COVERAGE_ON_TARGET_NOTE),
    ("COVERAGE_PANEL_NOTE", COVERAGE_PANEL_NOTE),
    (
        "COVERAGE_ON_TARGET_PANEL_NOTE",
        COVERAGE_ON_TARGET_PANEL_NOTE,
    ),
    ("VARIANTS_NOTE", VARIANTS_NOTE),
    ("ARRAY_VARIANTS_NOTE", ARRAY_VARIANTS_NOTE),
    ("LPA_NOTE", LPA_NOTE),
    ("CDNA_SCAN_NOTE", CDNA_SCAN_NOTE),
    ("DEEP_INTRONIC_NOTE", DEEP_INTRONIC_NOTE),
    ("HLA_DERIVED_NOTE", HLA_DERIVED_NOTE),
    ("KIR_NOTE", KIR_NOTE),
    ("MT_HAPLOGROUP_NOTE", MT_HAPLOGROUP_NOTE),
    ("Y_HAPLOGROUP_NOTE", Y_HAPLOGROUP_NOTE),
    ("MOSAIC_NOTE", MOSAIC_NOTE),
    ("COMPHET_NOTE", COMPHET_NOTE),
    ("SAME_CODON_NOTE", SAME_CODON_NOTE),
    ("ANNOTSV_NOTE", ANNOTSV_NOTE),
    ("RFC1_NOTE", RFC1_NOTE),
    ("NOT_GRADED_NOTE", NOT_GRADED_NOTE),
    ("PARALOG_NOTE", PARALOG_NOTE),
    ("PARASCOPY_NOTE", PARASCOPY_NOTE),
    ("PARASCOPY_LOCI_NOTE", PARASCOPY_LOCI_NOTE),
    ("ACMG_NOTE", ACMG_NOTE),
    ("CARRIER_NOTE", CARRIER_NOTE),
    ("Y_TREE_NOTE", Y_TREE_NOTE),
    ("YSTR_NOTE", YSTR_NOTE),
    ("BLOODTYPE_NOTE", BLOODTYPE_NOTE),
    ("ARCHAIC_NOTE", ARCHAIC_NOTE),
    ("CHIP_NOTE", CHIP_NOTE),
    ("LOCITYPER_NOTE", LOCITYPER_NOTE),
    ("VIRAL_NOTE", VIRAL_NOTE),
    ("MEI_NOTE", MEI_NOTE),
    ("MCA_NOTE", MCA_NOTE),
    ("ROH_NOTE", ROH_NOTE),
    ("ROH_GLOBAL_NOTE", ROH_GLOBAL_NOTE),
    ("ROH_GLOBAL_NO_TABLE_NOTE", ROH_GLOBAL_NO_TABLE_NOTE),
    ("ROH_GLOBAL_NO_GROUP_NOTE", ROH_GLOBAL_NO_GROUP_NOTE),
    ("ROH_AFR_NOTE", ROH_AFR_NOTE),
    ("ROH_AMR_NOTE", ROH_AMR_NOTE),
    ("ROH_EAS_NOTE", ROH_EAS_NOTE),
    ("ROH_NFE_NOTE", ROH_NFE_NOTE),
    ("ROH_SAS_NOTE", ROH_SAS_NOTE),
    ("ROH_UNKNOWN_AF_NOTE", ROH_UNKNOWN_AF_NOTE),
    ("CNVPYTOR_NOTE", CNVPYTOR_NOTE),
    ("MITO_POLYC_NOTE", MITO_POLYC_NOTE),
    ("MITO_NOTE", MITO_NOTE),
    ("HAPLOCHECK_NOTE", HAPLOCHECK_NOTE),
    ("ROH_UPD_NOTE", ROH_UPD_NOTE),
    ("ROH_F_NOTE", ROH_F_NOTE),
    ("ROH_UPD_SCOPE_NOTE", ROH_UPD_SCOPE_NOTE),
    ("ROH_BAND_NOTE", ROH_BAND_NOTE),
    ("KARYOTYPE_NOTE", KARYOTYPE_NOTE),
    ("MITO_DELETION_NOTE", MITO_DELETION_NOTE),
    ("MITO_COPIES_NOTE", MITO_COPIES_NOTE),
    ("VIEWER_NOTE", VIEWER_NOTE),
    ("EXPLORE_NOTE", EXPLORE_NOTE),
    ("CONSUMER_NOTE", CONSUMER_NOTE),
];

/// The text of the caveat called `name`, or `None` when there is none.
pub fn text(name: &str) -> Option<&'static str> {
    NOTES.iter().find(|(n, _)| *n == name).map(|(_, t)| *t)
}

/// The caveats of each section, by name, in the order the card shows them:
/// the first is the one the live site shows under a card's title.
pub const SECTION_NOTES: [(&str, &[&str]); 37] = [
    ("qc", &["COVERAGE_NOTE", "KARYOTYPE_NOTE"]),
    ("callability", &["CALLABILITY_NOTE"]),
    ("variants", &["VARIANTS_NOTE"]),
    (
        "clinvar",
        &[
            "CLINVAR_FREQ_NOTE",
            "CLINVAR_SCOPE_NOTE",
            "CDNA_SCAN_NOTE",
            "DEEP_INTRONIC_NOTE",
        ],
    ),
    ("clinical-filter", &["ACMG_NOTE"]),
    ("cpsr", &["CPSR_NOTE"]),
    ("slivar", &["COMPHET_NOTE", "SAME_CODON_NOTE"]),
    ("exomiser", &["EXOMISER_NOTE"]),
    (
        "structural-variants",
        &["SV_CALLERS_NOTE", "ANNOTSV_NOTE", "CNVPYTOR_NOTE"],
    ),
    ("mei", &["MEI_NOTE"]),
    ("expansions", &["EH_NOTE", "NOT_GRADED_NOTE", "RFC1_NOTE"]),
    ("vntyper", &["VNTYPER_NOTE"]),
    (
        "mito",
        &[
            "MITO_NOTE",
            "MITO_POLYC_NOTE",
            "MITO_DELETION_NOTE",
            "MITO_COPIES_NOTE",
        ],
    ),
    ("lpa", &["LPA_NOTE"]),
    ("chip", &["CHIP_NOTE"]),
    ("mosaic", &["MOSAIC_NOTE"]),
    ("mosaic-mca", &["MCA_NOTE"]),
    ("carrier-list", &["CARRIER_NOTE"]),
    ("couple", &["COUPLE_NOTE"]),
    (
        "paralogs",
        &["PARASCOPY_NOTE", "PARALOG_NOTE", "PARASCOPY_LOCI_NOTE"],
    ),
    ("pharmcat", &["PHARMCAT_NOTE"]),
    ("cpic", &["CPIC_NOTE"]),
    ("cyp2d6", &["PGX_CALLERS_NOTE"]),
    ("hla", &["HLA_NOTE", "HLA_DERIVED_NOTE", "KIR_NOTE"]),
    ("locityper", &["LOCITYPER_NOTE"]),
    ("ancestry-fine", &["ANCESTRY_FINE_NOTE"]),
    (
        "mt-haplogroup",
        &["MT_HAPLOGROUP_NOTE", "HAPLOCHECK_NOTE", "EXPLORE_NOTE"],
    ),
    (
        "y-chromosome",
        &[
            "Y_HAPLOGROUP_NOTE",
            "Y_TREE_NOTE",
            "YSTR_NOTE",
            "EXPLORE_NOTE",
        ],
    ),
    ("archaic", &["ARCHAIC_NOTE"]),
    ("ancient", &["ANCIENT_NOTE"]),
    (
        "roh",
        &[
            "ROH_NOTE",
            "ROH_UPD_NOTE",
            "ROH_F_NOTE",
            "ROH_UPD_SCOPE_NOTE",
            "ROH_BAND_NOTE",
        ],
    ),
    ("traits-panel", &["TRAITS_NOTE"]),
    ("prs", &["PRS_ANCESTRY_NOTE"]),
    ("bloodtype", &["BLOODTYPE_NOTE"]),
    ("telomere", &["TELOMERE_NOTE"]),
    ("viral", &["VIRAL_NOTE"]),
    ("consumer-export", &["CONSUMER_NOTE"]),
];

/// The caveat names of section `sid`, empty for an unknown one.
pub fn section_notes(sid: &str) -> &'static [&'static str] {
    SECTION_NOTES
        .iter()
        .find(|(s, _)| *s == sid)
        .map_or(&[], |(_, n)| n)
}

/// The note of a section whose result is not this run's own: from an
/// earlier run, in whole or in part, unreadable or failed; `""` for the others. A note that says
/// itself why the result is not shown (a refused family) gets no lead.
pub fn stale_note(sec: &Section<'_>) -> Result<String, Malformed> {
    use og_summary::collect::family_hold::is_note as is_family_note;
    let lead = match sec.state {
        State::Stale => "STALE: ",
        State::Unreadable if matches!(sec.note, pycompat::json::Value::Str(n) if n.starts_with("not shown: ") || is_family_note(n)) => {
            ""
        }
        State::Unreadable => "could not be read: ",
        State::Failed => "FAILED: ",
        State::Ok | State::Missing | State::Other if sec.older => "",
        State::Ok | State::Missing | State::Other => return Ok(String::new()),
    };
    Ok(format!("{lead}{}", py(sec.note)?))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::chapters::CHAPTERS;

    #[test]
    fn every_section_has_its_caveats_and_every_name_has_a_text() {
        let sids: Vec<&str> = CHAPTERS
            .iter()
            .flat_map(|c| c.sections.iter().map(|s| s.id))
            .collect();
        let listed: Vec<&str> = SECTION_NOTES.iter().map(|(s, _)| *s).collect();
        assert_eq!(sids, listed);
        for (sid, names) in SECTION_NOTES {
            for n in names {
                assert!(text(n).is_some(), "{sid}: no caveat {n}");
            }
        }
    }

    /// A clinical CYP2D6 test is an allele panel: it can miss the *5
    /// deletion, duplications and hybrids (Pratt et al. 2021,
    /// doi:10.1016/j.jmoldx.2021.05.013). An allele it does not test comes out
    /// as a default one, *1 or *2 (Gaedigk et al. 2018,
    /// doi:10.3390/jpm8020015).
    #[test]
    fn the_cyp2d6_note_names_what_a_clinical_test_must_detect() {
        assert!(!PGX_CALLERS_NOTE.contains("settles"), "{PGX_CALLERS_NOTE}");
        for needed in [
            "*5 deletion",
            "which allele is duplicated",
            "hybrids",
            "*1 or *2",
        ] {
            assert!(
                PGX_CALLERS_NOTE.contains(needed),
                "{needed}: {PGX_CALLERS_NOTE}"
            );
        }
    }

    #[test]
    fn the_telomere_note_asks_for_the_same_specimen_library_and_batch() {
        for want in [
            "similar age",
            "same specimen type",
            "same library preparation",
            "same sequencing batch;",
            "a shared platform alone is not enough",
        ] {
            assert!(TELOMERE_NOTE.contains(want), "{want}: {TELOMERE_NOTE}");
        }
        // The same lab is not an alternative to the same batch.
        assert!(!TELOMERE_NOTE.contains("or lab"), "{TELOMERE_NOTE}");
    }

    #[test]
    fn a_global_roh_note_says_why_the_global_frequencies_were_used() {
        use pycompat::json::Value;
        let key = |s: &str| roh_note_key(Some(&Value::Str(s.into())));
        let p = "global (panel roh_af_gnomad_v4.1.tsv.gz)";
        assert_eq!(
            key(&format!("{p}; no step 26 ancestry table")),
            "ROH_GLOBAL_NO_TABLE_NOTE"
        );
        assert_eq!(
            key(&format!("{p}; no step 26 group at 0.8 or more")),
            "ROH_GLOBAL_NO_GROUP_NOTE"
        );
        assert_eq!(key(p), "ROH_GLOBAL_NOTE");
        assert_eq!(
            key("nfe (panel roh_af_gnomad_v4.1.tsv.gz); step 26 gives EUR 0.93"),
            "ROH_NFE_NOTE"
        );
        assert_eq!(roh_note_key(None), "ROH_NOTE");
        for k in ["ROH_GLOBAL_NO_TABLE_NOTE", "ROH_GLOBAL_NO_GROUP_NOTE"] {
            let t = text(k).unwrap();
            assert!(
                t.starts_with(&ROH_GLOBAL_NOTE[..ROH_GLOBAL_NOTE.len() - 1]),
                "{k}: {t}"
            );
        }
    }

    /// mosdepth counts reads by mapping quality and cannot filter bases by
    /// base quality, so the callability caveat says what "read" leaves out.
    #[test]
    fn the_callability_caveat_says_read_is_depth_and_mapping_quality_only() {
        let names = SECTION_NOTES
            .iter()
            .find(|(s, _)| *s == "callability")
            .map(|(_, n)| *n)
            .unwrap();
        let t: Vec<&str> = names.iter().filter_map(|n| text(n)).collect();
        assert!(
            t.iter()
                .any(|t| t.contains("read depth and mapping quality only")
                    && t.contains("base quality is not checked")
                    && t.contains("not proof that every genotype in it was called")),
            "{t:?}"
        );
    }

    /// The ClinVar card says that a variant once reported as pathogenic can be
    /// benign and common in a group that had been studied less, and that the
    /// frequency to check is the one of the matching population, not only the
    /// global one.
    #[test]
    fn the_clinvar_note_warns_about_reports_from_less_studied_groups() {
        let t = text("CLINVAR_FREQ_NOTE").unwrap();
        assert!(
            t.starts_with("Check every P/LP hit's population frequency."),
            "{t}"
        );
        assert!(
            t.contains("benign and common in groups that had been studied less"),
            "{t}"
        );
        assert!(t.contains("frequency in the matching population"), "{t}");
    }
}
