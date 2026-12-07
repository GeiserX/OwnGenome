//! assets/live, its plugins included, holds no outside URL, inline script,
//! on* attribute or eval. The one outside URL let through is the colophon's
//! link to the project's support page (`SUPPORT_PAGE`), exactly as written. Moved here from tests/test_owngenome_live.py
//! (check 7), with its two planted mistakes, which the scan must catch.

use og_browser::{SUPPORT_PAGE, asset_problems, read_assets, repo_root};

#[test]
fn live_assets_load_nothing_from_outside() {
    let texts = read_assets(&repo_root().join("assets/live")).unwrap();
    for f in ["index.html", "live.js", "plugins/charts.js"] {
        assert!(
            texts.contains_key(f),
            "{f} was not read: {:?}",
            texts.keys()
        );
    }
    assert_eq!(asset_problems(&texts), Vec::<(String, String)>::new());

    let mut planted = texts.clone();
    let page = planted.get_mut("index.html").unwrap();
    assert!(page.contains("</body>"));
    *page = page.replace("</body>", "<script>alert(1)</script></body>");
    assert_eq!(
        asset_problems(&planted),
        [("index.html".to_string(), "<script>".to_string())],
        "control: an inline script in index.html"
    );

    let mut planted = texts.clone();
    planted
        .get_mut("live.js")
        .unwrap()
        .push_str("\nfetch('https://cdn.example.com/x.js');\n");
    assert_eq!(
        asset_problems(&planted),
        [(
            "live.js".to_string(),
            "https://cdn.example.com/x.js".to_string()
        )],
        "control: an outside URL in live.js"
    );

    // Every page's colophon links the support page, and only that URL passes.
    for f in ["index.html", "home.html", "finding.html", "family.html"] {
        assert!(
            texts[f].contains(&format!("href=\"{SUPPORT_PAGE}\"")),
            "{f} has no colophon link to {SUPPORT_PAGE}"
        );
    }
    let mut planted = texts.clone();
    let page = planted.get_mut("home.html").unwrap();
    *page = page.replace(
        SUPPORT_PAGE,
        "https://geiserx.github.io/OwnGenome/support/x.js",
    );
    assert_eq!(
        asset_problems(&planted),
        [(
            "home.html".to_string(),
            "https://geiserx.github.io/OwnGenome/support/x.js".to_string()
        )],
        "control: another URL under the support page's address"
    );
}
