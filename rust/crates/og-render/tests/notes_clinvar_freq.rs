//! A ClinVar P/LP allele above 1% in gnomAD is not a sign of low penetrance
//! for a recessive or founder condition: CFTR p.Phe508del and HFE
//! p.Cys282Tyr are both above 1% and both pathogenic. Before the fix the
//! shared caveat said any hit above 1% is unlikely to be a high-penetrance
//! finding, a homozygous one too.

use og_render::notes::CLINVAR_FREQ_NOTE;

#[test]
fn red_first_the_frequency_caveat_keeps_the_recessive_exception() {
    assert!(
        !CLINVAR_FREQ_NOTE.contains("unlikely to be a high-penetrance"),
        "{CLINVAR_FREQ_NOTE}"
    );
    assert!(
        CLINVAR_FREQ_NOTE.contains("argues against a high-penetrance dominant condition"),
        "{CLINVAR_FREQ_NOTE}"
    );
    assert!(
        CLINVAR_FREQ_NOTE.contains("some recessive and founder alleles are that common"),
        "{CLINVAR_FREQ_NOTE}"
    );
    assert!(
        CLINVAR_FREQ_NOTE.contains("read the condition's inheritance and the ClinVar review"),
        "{CLINVAR_FREQ_NOTE}"
    );
    assert!(CLINVAR_FREQ_NOTE.contains("frequency is unknown has not been checked"));
}
