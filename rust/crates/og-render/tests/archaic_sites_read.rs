//! Both reports said "Analysed: 79.80 Mb of the autosomes", the span from
//! the first to the last site read, which reads the same for a dense and a
//! sparse scan. The line now calls it a span and gives the sites read.

use og_render::sections::archaic::lines;
use pycompat::json::Value;

fn data(sites: &str) -> Value {
    let extra = if sites.is_empty() {
        String::new()
    } else {
        format!(r#", "analysed_sites": {sites}"#)
    };
    pycompat::json::loads(&format!(
        r#"{{"population": "ALL", "longest": [], "neanderthal_segments": 0, "neanderthal_bp": 0,
            "denisovan_segments": 0, "denisovan_bp": 0, "analysed_bp": 79800002,
            "neanderthal_percent": "0.00", "denisovan_percent": "0.00"{extra}}}"#
    ))
    .unwrap()
}

#[test]
fn red_first_the_analysed_line_gives_the_span_and_the_sites_read() {
    let l = lines(&data("5500")).unwrap();
    let a = l.iter().find(|x| x.starts_with("Analysed: ")).unwrap();
    assert!(
        a.contains(" span of the autosomes, 5500 sites read;"),
        "{a}"
    );
    let l = lines(&data("")).unwrap();
    let a = l.iter().find(|x| x.starts_with("Analysed: ")).unwrap();
    assert!(
        a.contains(" span of the autosomes, sites read not recorded;"),
        "{a}"
    );
}
