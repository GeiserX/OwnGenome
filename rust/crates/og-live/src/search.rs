//! The live page's search box.
//!
//! Step 24 writes `<run>_search_index.json` beside the report: every gene
//! symbol and rsID the results mention, with the sections that name them.
//! The browser may fetch that file (`/runs/<run>/<run>_search_index.json`,
//! [`crate::plugins::RUN_GLOBS`]), and `state.json` says under
//! `plugins.search` whether it is there and when it was written.
//! `assets/live/plugins/search.js` filters it in the browser, so a query is
//! in no request and no log.
//!
//! `plugins.charts` comes from the same [`file_state`] logic for step 24's
//! `<run>_charts.json` (`/runs/<run>/<run>_charts.json`), which
//! `assets/live/plugins/charts.js` draws.

use pycompat::json::Value;
use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::sync::Mutex;

type Stamp = (i128, u64);

#[derive(Default)]
pub(crate) struct Sidecars(Mutex<HashMap<(PathBuf, bool), (Stamp, bool)>>);

impl Sidecars {
    fn allows(
        &self,
        path: &Path,
        show_secondary: bool,
        stamp: Stamp,
        read: impl FnOnce() -> Option<bool>,
    ) -> bool {
        let mut cache = crate::state::lock(&self.0);
        let key = (path.to_owned(), show_secondary);
        if let Some(&(cached_stamp, allowed)) = cache.get(&key)
            && cached_stamp == stamp
        {
            return allowed;
        }
        let Some(allowed) = read() else {
            return false;
        };
        cache.insert(key, (stamp, allowed));
        allowed
    }
}

/// `{file, mtime}` (mtime in ns) of the file `<folder name><suffix>` in
/// `run_dir`, or `{}` while there is none.
pub fn file_state(run_dir: &Path, suffix: &str) -> Value {
    cached_file_state(
        run_dir,
        suffix,
        &Sidecars::default(),
        crate::state::secondary_findings_enabled(run_dir),
    )
}

pub(crate) fn cached_file_state(
    run_dir: &Path,
    suffix: &str,
    cache: &Sidecars,
    show_secondary: bool,
) -> Value {
    let base = crate::plugins::folder_name(run_dir);
    let name = format!("{base}{suffix}");
    let p = run_dir.join(&name);
    let mut o = indexmap::IndexMap::new();
    let is_search = suffix == "_search_index.json";
    if p.is_file()
        && let Some(stamp) = crate::state::file_stamp(&p)
        && ((show_secondary && !is_search)
            || cache.allows(&p, show_secondary, stamp, || {
                std::fs::read(&p).ok().map(|body| {
                    pycompat::json::loads(&String::from_utf8_lossy(&body))
                        .as_ref()
                        .is_ok_and(|data| {
                            (show_secondary
                                || og_summary::secondary_findings::annotsv_spans_filtered(data))
                                && (!is_search || og_summary::pgx_holds::search_index_allowed(data))
                        })
                })
            }))
    {
        o.insert("file".to_owned(), Value::Str(name));
        o.insert("mtime".to_owned(), Value::Int(stamp.0));
    }
    Value::Object(o)
}

/// Check the markers on the exact legacy sidecar bytes being considered.
pub(crate) fn filtered_json(body: &[u8]) -> bool {
    pycompat::json::loads(&String::from_utf8_lossy(body))
        .as_ref()
        .is_ok_and(og_summary::secondary_findings::annotsv_spans_filtered)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sidecar_marker_is_read_once_per_file_version() {
        let cache = Sidecars::default();
        let path = Path::new("S/S_search_index.json");
        assert!(!cache.allows(path, false, (1, 10), || None));
        assert!(!cache.allows(path, false, (1, 10), || Some(false)));
        assert!(!cache.allows(path, false, (1, 10), || panic!("unchanged file was read")));
        assert!(cache.allows(path, false, (2, 10), || Some(true)));
        assert!(cache.allows(path, false, (2, 10), || panic!(
            "unchanged replacement was read"
        )));
    }

    #[test]
    fn the_index_file_or_nothing() {
        let d = og_io::scratch::new_dir("og-live-search");
        let run = d.join("S1");
        std::fs::create_dir_all(&run).unwrap();
        assert_eq!(
            file_state(&run, "_search_index.json"),
            Value::Object(indexmap::IndexMap::new())
        );
        std::fs::write(run.join("S1_search_index.json"), "{}").unwrap();
        let v = file_state(&run, "_search_index.json");
        let Value::Object(o) = &v else { panic!() };
        assert_eq!(o["file"], Value::Str("S1_search_index.json".into()));
        assert!(matches!(o["mtime"], Value::Int(n) if n > 0));
        std::fs::remove_dir_all(&d).unwrap();
    }
}
