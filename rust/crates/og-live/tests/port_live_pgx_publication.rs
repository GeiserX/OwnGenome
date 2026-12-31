//! PGx undocumented-variation publication, disk fallback, search-index, and
//! attachment TOCTOU gating on the live server.

mod util;

use og_summary::pgx_holds::{PGX_REPORT_MARKER, PGX_REPORT_PENDING};
use og_summary::publication;
use og_summary::secondary_findings::{ANNOTSV_SPANS_MARKER, REPORT_MARKER};
use pycompat::json::Value;
use sha2::{Digest, Sha256};
use std::fs;
use std::path::Path;
use util::{RUN, Work, config, get, make_root, start, write};

fn sha256(bytes: &[u8]) -> String {
    Sha256::digest(bytes)
        .iter()
        .map(|b| format!("{b:02x}"))
        .collect()
}

fn pgx_links_html(extra_meta: &str, body: &str) -> String {
    format!(
        "{extra_meta}\
         <p>{body}</p>\
         <a href=\"{RUN}_report.html\">Self</a>\
         <a href=\"cpic/{RUN}_cpic_recommendations.txt\">CPIC</a>\
         <a href=\"pharmcat/{RUN}.report.html\">PharmCAT</a>"
    )
}

#[test]
fn standalone_old_html_with_ugt1a1_output_is_blocked_in_both_secondary_modes() {
    let w = Work::new("pgx-standalone-old-html");
    let root = make_root(&w);
    let sample = root.join(RUN);
    // No summary.json, no pharmcat/ or cpic/ dirs — ONLY an unmarked report HTML
    // mentioning a legacy UGT1A1 PharmCAT comparison string and self-link.
    let old_html = format!(
        "<p>UGT1A1 TA6/TA7. PharmCAT (step 7) called *1/*28.</p><a href=\"{RUN}_report.html\">Self</a>"
    );
    write(&sample.join(format!("{RUN}_report.html")), &old_html);

    let mut cfg = config(&w);
    cfg.results = Some(og_live::results::FNS);
    let srv = start(cfg);
    let fetch = |part: &str| get(srv.port(), &format!("/runs/{RUN}/{part}"));

    for opted_in in [true, false] {
        fs::write(
            sample.join(".owngenome-secondary-findings"),
            if opted_in { "true\n" } else { "false\n" },
        )
        .unwrap();
        let report = fetch("report.html");
        let alias = fetch(&format!("{RUN}_report.html"));
        let state = fetch("state.json");
        let snap = fetch("snapshot.json");
        let landing = fetch("");
        assert_eq!(report.status, 409, "opted_in={opted_in}");
        assert_eq!(alias.status, 409, "opted_in={opted_in}");
        if opted_in {
            assert!(
                report.text().contains(PGX_REPORT_PENDING),
                "{}",
                report.text()
            );
            assert!(
                state.text().contains(PGX_REPORT_PENDING),
                "{}",
                state.text()
            );
            assert!(snap.text().contains(PGX_REPORT_PENDING), "{}", snap.text());
            assert!(
                landing.text().contains(PGX_REPORT_PENDING),
                "{}",
                landing.text()
            );
        }
    }
}

#[test]
fn publication_and_disk_gate_mixed_sanitized_clean_search_and_toctou() {
    let w = Work::new("pgx-pub-matrix");
    let root = make_root(&w);
    let sample = root.join(RUN);
    let cpic_txt = "Synthetic CPIC recommendations.\n";
    let pc_html = "<html><p>PharmCAT clean HTML</p></html>";
    let cpic_sha = sha256(cpic_txt.as_bytes());
    let pc_sha = sha256(pc_html.as_bytes());
    write(
        &sample.join(format!("cpic/{RUN}_cpic_recommendations.txt")),
        cpic_txt,
    );
    write(&sample.join(format!("pharmcat/{RUN}.report.html")), pc_html);
    // Noncanonical legacy search index carrying PGx terms (reached via RUN_GLOBS).
    write(
        &sample.join("old_search_index.json"),
        r#"{"terms":{"TPMT":[{"section":"cpic","title":"CPIC Drug Recommendations"}]}}"#,
    );

    let mut cfg = config(&w);
    cfg.results = Some(og_live::results::FNS);
    let srv = start(cfg);
    let fetch = |part: &str| get(srv.port(), &format!("/runs/{RUN}/{part}"));

    let stage_pub = |id: &str, summary: &str, html: &str, search: &str| {
        let stage = w.dir.join(format!("stage-{id}"));
        let _ = fs::remove_dir_all(&stage);
        write(&stage.join("summary.json"), summary);
        write(&stage.join(format!("{RUN}_report.html")), html);
        write(&stage.join(format!("{RUN}_search_index.json")), search);
        publication::start(&sample, id).unwrap();
        assert!(publication::report(&sample, id, &stage).unwrap());
    };

    // 1. Pre-upgrade legacy snapshot (unheld PGx in raw snapshot, unmarked HTML, unguarded search).
    //    Write run_snapshot.json directly to simulate a pre-upgrade snapshot on disk.
    let pre_upgrade_snap = format!(
        r#"{{
          "run_id": "pre-upgrade",
          "summary": {{
            "run_id": "pre-upgrade",
            "secondary_findings": true,
            "sections": {{
              "pharmcat": {{"state":"ok","data":{{"version":"3.4.0","html_report":true}}}},
              "cpic": {{"state":"ok","data":{{"non_normal":1,"ambiguous":0,"not_called":0,"warnings":[],"genes":[
                {{"gene":"TPMT","diplotype":"*1/*3A","phenotype":"Intermediate Metabolizer","status":"non-normal"}}
              ]}}}}
            }}
          }},
          "html": "{}",
          "search": {{"terms":{{"TPMT":[{{"section":"cpic"}}]}}}}
        }}"#,
        pgx_links_html("", "Old PGx report").replace('"', "\\\"")
    );
    write(&sample.join("logs/run_snapshot.json"), &pre_upgrade_snap);
    assert_eq!(fetch("report.html").status, 409);
    assert_eq!(fetch(&format!("{RUN}_report.html")).status, 409);
    assert_eq!(
        fetch(&format!("cpic/{RUN}_cpic_recommendations.txt")).status,
        404
    );
    assert_eq!(fetch(&format!("pharmcat/{RUN}.report.html")).status, 404);
    assert_eq!(fetch(&format!("{RUN}_search_index.json")).status, 404);
    assert_eq!(fetch("old_search_index.json").status, 404);
    let res = fetch("results.json").text();
    assert!(
        !res.contains("Intermediate Metabolizer"),
        "pre-upgrade results leaked: {res}"
    );
    let snap = fetch("snapshot.json").text();
    assert!(
        !snap.contains("Intermediate Metabolizer"),
        "pre-upgrade snapshot leaked: {snap}"
    );
    assert!(snap.contains(PGX_REPORT_PENDING), "{snap}");

    // 2. Mixed-generation snapshot: marked HTML, BUT raw snapshot summary still has unheld PGx.
    let escaped_marker = PGX_REPORT_MARKER.replace('"', "\\\"");
    let mixed_snap = pre_upgrade_snap.replace(
        "<p>Old PGx report</p>",
        &format!("{escaped_marker}\\n<p>Mixed PGx report</p>"),
    );
    write(&sample.join("logs/run_snapshot.json"), &mixed_snap);
    assert_eq!(fetch("report.html").status, 409);
    assert_eq!(fetch(&format!("{RUN}_report.html")).status, 409);
    assert_eq!(
        fetch(&format!("cpic/{RUN}_cpic_recommendations.txt")).status,
        404
    );
    assert_eq!(fetch(&format!("pharmcat/{RUN}.report.html")).status, 404);

    // 3. Freshly sanitized publication (hold_saved ran via publication::report, marked HTML with
    //    no PGx attachment links, guarded search index) -> 200 HTML & search, 404 attachments.
    let legacy_summary = r#"{
      "run_id": "sanitized",
      "secondary_findings": true,
      "sections": {
        "pharmcat": {"state":"ok","data":{"version":"3.4.0","html_report":true}},
        "cpic": {"state":"ok","data":{"non_normal":1,"ambiguous":0,"not_called":0,"warnings":[],"genes":[
          {"gene":"TPMT","diplotype":"*1/*3A","phenotype":"Intermediate Metabolizer","status":"non-normal"}
        ]}}
      }
    }"#;
    let sanitized_html = format!(
        "{PGX_REPORT_MARKER}\n<p>Sanitized report</p><a href=\"{RUN}_report.html\">Self</a>"
    );
    let guarded_search = r#"{"pgx_undocumented_guarded":true,"terms":{}}"#;
    stage_pub("sanitized", legacy_summary, &sanitized_html, guarded_search);
    assert_eq!(fetch("report.html").status, 200);
    assert_eq!(fetch(&format!("{RUN}_report.html")).status, 200);
    assert_eq!(fetch(&format!("{RUN}_search_index.json")).status, 200);
    assert_eq!(fetch("old_search_index.json").status, 404);
    assert_eq!(
        fetch(&format!("cpic/{RUN}_cpic_recommendations.txt")).status,
        404
    );
    assert_eq!(fetch(&format!("pharmcat/{RUN}.report.html")).status, 404);

    // 4. Clean verified publication (both secondary_findings modes): HTML, alias, CPIC, PharmCAT,
    //    and guarded search all return 200!
    let clean_summary = format!(
        r#"{{
          "run_id": "clean",
          "secondary_findings": false,
          "sections": {{
            "pharmcat": {{"state":"ok","data":{{"undocumented_checked":true,"undocumented_held":false,"version":"3.4.0","html_report":true,"html_report_sha256":"{pc_sha}"}}}},
            "cpic": {{"state":"ok","data":{{"undocumented_checked":true,"undocumented_held":false,"recommendations_sha256":"{cpic_sha}","non_normal":1,"ambiguous":0,"not_called":0,"warnings":[],"genes":[
              {{"gene":"TPMT","diplotype":"*1/*3A","phenotype":"Intermediate Metabolizer","status":"non-normal"}}
            ]}}}}
          }}
        }}"#
    );
    let clean_meta = format!("{REPORT_MARKER}\n{ANNOTSV_SPANS_MARKER}\n{PGX_REPORT_MARKER}\n");
    let clean_html = pgx_links_html(&clean_meta, "Clean verified report");
    let clean_search = r#"{"secondary_findings":false,"annotsv_spans_filtered":true,"pgx_undocumented_guarded":true,"terms":{}}"#;
    stage_pub("clean", &clean_summary, &clean_html, clean_search);

    for opted_in in [true, false] {
        fs::write(
            sample.join(".owngenome-secondary-findings"),
            if opted_in { "true\n" } else { "false\n" },
        )
        .unwrap();
        assert_eq!(fetch("report.html").status, 200, "opted_in={opted_in}");
        assert_eq!(
            fetch(&format!("{RUN}_report.html")).status,
            200,
            "opted_in={opted_in}"
        );
        assert_eq!(
            fetch(&format!("cpic/{RUN}_cpic_recommendations.txt")).status,
            200,
            "opted_in={opted_in}"
        );
        assert_eq!(
            fetch(&format!("pharmcat/{RUN}.report.html")).status,
            200,
            "opted_in={opted_in}"
        );
        assert_eq!(
            fetch(&format!("{RUN}_search_index.json")).status,
            200,
            "opted_in={opted_in}"
        );
        let state_v = fetch("state.json").json();
        if let Value::Object(m) = &state_v {
            assert!(
                m.get("report_pending").is_none(),
                "opted_in={opted_in}: {state_v:?}"
            );
        }
    }

    // 5. Unchanged-run_id TOCTOU replacement on disk -> attachments immediately fail closed with 404!
    write(
        &sample.join(format!("cpic/{RUN}_cpic_recommendations.txt")),
        "TAMPERED CPIC\n",
    );
    write(
        &sample.join(format!("pharmcat/{RUN}.report.html")),
        "<html>TAMPERED</html>",
    );
    assert_eq!(
        fetch(&format!("cpic/{RUN}_cpic_recommendations.txt")).status,
        404
    );
    assert_eq!(fetch(&format!("pharmcat/{RUN}.report.html")).status, 404);

    // 6. Symlink alias to tampered CPIC recommendations also fails closed with 404.
    let alias_path = sample.join("alias.txt");
    let _ = fs::remove_file(&alias_path);
    std::os::unix::fs::symlink(format!("cpic/{RUN}_cpic_recommendations.txt"), &alias_path)
        .unwrap();
    let alias_html = format!("{clean_meta}<p>Clean with alias</p><a href=\"alias.txt\">Alias</a>");
    stage_pub(
        "clean-alias",
        &clean_summary.replace("\"clean\"", "\"clean-alias\""),
        &alias_html,
        clean_search,
    );
    assert_eq!(fetch("alias.txt").status, 404);

    // A link to a search index or a charts file under another name meets the
    // checks of the file it leads to. Both secondary-findings modes hide the
    // unguarded index; the opted-out run also hides the unfiltered charts and
    // the raw result files.
    let link = |target: &str, name: &str| {
        let path = sample.join(name);
        let _ = fs::remove_file(&path);
        std::os::unix::fs::symlink(target, &path).unwrap();
    };
    write(&sample.join("guarded_search_index.json"), clean_search);
    write(
        &sample.join("old_charts.json"),
        r#"{"secondary_findings":true,"charts":[]}"#,
    );
    write(&sample.join("filtered_charts.json"), clean_search);
    link("old_search_index.json", "index-old.json");
    link("old_search_index.json", "index_charts.json");
    link("guarded_search_index.json", "index-guarded.json");
    link("old_charts.json", "charts-old.json");
    link("filtered_charts.json", "charts-filtered.json");
    // Raw result files, and a folder of them, under other names.
    write(&sample.join("clinvar/hits.tsv"), "gene\nMYH7\n");
    write(&sample.join("history/one.html"), "<p>MYH7</p>");
    link("clinvar/hits.tsv", "hits.tsv");
    link("clinvar", "raw");
    link("history", "page");
    let linked = [
        "clinvar/hits.tsv",
        "hits.tsv",
        "raw/hits.tsv",
        "page",
        "page/one.html",
        "index-old.json",
        "index-guarded.json",
        "charts-old.json",
        "charts-filtered.json",
    ]
    .map(|name| format!("<a href=\"{name}\">x</a>"))
    .concat();
    stage_pub(
        "clean-links",
        &clean_summary.replace("\"clean\"", "\"clean-links\""),
        &format!("{clean_meta}<p>Clean with links</p>{linked}"),
        clean_search,
    );
    let mut wrong = Vec::new();
    for opted_in in [true, false] {
        fs::write(
            sample.join(".owngenome-secondary-findings"),
            if opted_in { "true\n" } else { "false\n" },
        )
        .unwrap();
        for (name, want) in [
            ("index-old.json", 404),
            ("index_charts.json", 404),
            ("index-guarded.json", 200),
            ("charts-old.json", if opted_in { 200 } else { 404 }),
            ("charts-filtered.json", 200),
            ("clinvar/hits.tsv", if opted_in { 200 } else { 404 }),
            ("hits.tsv", if opted_in { 200 } else { 404 }),
            ("raw/hits.tsv", if opted_in { 200 } else { 404 }),
            ("page", if opted_in { 302 } else { 404 }),
            ("page/one.html", if opted_in { 200 } else { 404 }),
        ] {
            let got = fetch(name).status;
            if got != want {
                wrong.push(format!("{name}, opted_in={opted_in}: {got}, not {want}"));
            }
        }
    }
    // Beside a report from before the check, no search index is served, also
    // not a guarded one under a charts name.
    write(&sample.join("logs/run_snapshot.json"), &pre_upgrade_snap);
    link("guarded_search_index.json", "guarded_charts.json");
    fs::write(sample.join(".owngenome-secondary-findings"), "true\n").unwrap();
    for name in ["guarded_search_index.json", "guarded_charts.json"] {
        let got = fetch(name).status;
        if got != 404 {
            wrong.push(format!("{name} beside an old report: {got}, not 404"));
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");

    // 7. Non-PGx run stays completely unaffected without PGX_REPORT_MARKER.
    let non_pgx = w.root().join("NONPGX");
    fs::create_dir_all(non_pgx.join("logs")).unwrap();
    write(&non_pgx.join("logs/run_status.tsv"), "step\t06\tok\n");
    write(&non_pgx.join("NONPGX_report.html"), "<p>ClinVar only</p>");
    write(
        &non_pgx.join("NONPGX_search_index.json"),
        r#"{"terms":{"CFTR":[]}}"#,
    );
    assert_eq!(get(srv.port(), "/runs/NONPGX/report.html").status, 200);
    assert_eq!(
        get(srv.port(), "/runs/NONPGX/NONPGX_search_index.json").status,
        200
    );
    let _ = Path::new("");
}
