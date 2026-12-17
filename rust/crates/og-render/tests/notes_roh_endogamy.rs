//! The F_ROH band ("nearest: first cousins") had only the caveat that
//! neighbouring rows overlap. In an endogamous or founder population,
//! distant shared ancestry also adds long runs, so the band is a comparison
//! with a pedigree average, not a statement about the parents.

use og_render::notes::ROH_BAND_NOTE;

#[test]
fn red_first_the_band_caveat_names_population_history() {
    assert!(
        ROH_BAND_NOTE.contains("In an endogamous or founder population, distant shared ancestry also adds long runs, so F_ROH can be raised without closely related parents"),
        "{ROH_BAND_NOTE}"
    );
    assert!(
        ROH_BAND_NOTE.contains("is not a statement about the parents"),
        "{ROH_BAND_NOTE}"
    );
}
