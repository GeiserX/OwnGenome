//! The SV caveat said only the AnnotSV class 4 and 5 rows are graded for
//! disease, without saying that AnnotSV grades copy-number losses and gains
//! only. Insertions, inversions and balanced translocations get no class,
//! so an empty class 4 and 5 table says nothing about them.

use og_render::notes::SV_CALLERS_NOTE;

#[test]
fn red_first_the_sv_caveat_says_which_types_annotsv_grades() {
    assert!(
        SV_CALLERS_NOTE.contains(
            "AnnotSV grades only copy-number losses and gains (deletions and duplications)"
        ),
        "{SV_CALLERS_NOTE}"
    );
    assert!(
        SV_CALLERS_NOTE.contains("insertions, inversions and breakends it does not read as a loss or gain, such as a balanced translocation, get no class and never reach that table"),
        "{SV_CALLERS_NOTE}"
    );
}
