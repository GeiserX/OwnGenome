use super::*;
use og_mcp::config::{Kind, Settings, Share};
use og_mcp::server::Server;
use std::collections::{BTreeMap, BTreeSet};

pub struct Answers {
    pub report: Value,
    pub assessment: Value,
    pub cftr: Value,
    pub screen_status: Value,
}

pub fn read(d: &Dir, summary: &Value) -> Answers {
    d.put("genomes/S/summary.json", &summary.to_string());
    d.put(
        "genomes/S/logs/run_status.tsv",
        "meta\tstarted_utc\t2020-01-01 00:00 UTC\n\
         meta\tcpsr_secondary_findings\ttrue\n\
         meta\tfinished_utc\t2020-01-02 00:00 UTC\nstep\t06\tok\n",
    );
    fs::create_dir(d.path("state")).unwrap();
    let settings = Settings {
        genome_dir: fs::canonicalize(d.path("genomes")).unwrap(),
        state_dir: fs::canonicalize(d.path("state")).unwrap(),
        assets: Some(repo("assets").into()),
        share: Share::Findings,
        samples: BTreeMap::from([("me".into(), "S".into())]),
        open: BTreeMap::from([("me".into(), BTreeSet::from([Kind::Act, Kind::Sensitive]))]),
    };
    let server = Server::new(
        og_mcp::env(settings, "0123456789abcdef0123456789abcdef01234567")
            .map_err(|e| e.0)
            .unwrap(),
    );
    let call = |name, args: Value| {
        let (result, _, _) = server
            .call(name, Some(args.as_object().unwrap().clone()))
            .unwrap();
        assert_ne!(result.is_error, Some(true), "{result:?}");
        result.structured_content.unwrap()
    };
    let report = call("og_status", json!({}))["samples"][0]["report"].take();
    let assessment = call("og_findings", json!({"gene":"BRCA1"}))["assessment"].take();
    let cftr = call("og_findings", json!({"gene":"CFTR"}))["items"].take();

    // Unrelated optional steps in the full run always leave gaps. Also
    // query a summary of just the measured screens, keeping their real
    // states and scope. MCP must notice unreadable sections even when
    // the saved summary predates the collector's gap list.
    let mut screen = summary.clone();
    screen["sections"]
        .as_object_mut()
        .unwrap()
        .retain(|key, _| matches!(key.as_str(), "clinvar" | "coverage" | "callability" | "roh"));
    screen["not_run"] = json!([]);
    screen["not_assessed"] = json!(og_facts::build::NOT_ASSESSED);
    d.put("genomes/S/summary.json", &screen.to_string());
    let screen_status = call("og_findings", json!({"gene":"BRCA1"}))["assessment"]["status"].take();
    Answers {
        report,
        assessment,
        cftr,
        screen_status,
    }
}
