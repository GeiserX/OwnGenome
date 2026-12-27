use super::*;
use og_mcp::config::{Kind, Settings, Share};
use og_mcp::server::Server;
use std::collections::{BTreeMap, BTreeSet};

pub fn read(d: &Dir, summary: &Value) -> (Value, Value) {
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
    (
        call("og_status", json!({}))["samples"][0]["report"].take(),
        call("og_findings", json!({"gene":"BRCA1"}))["assessment"].take(),
    )
}
