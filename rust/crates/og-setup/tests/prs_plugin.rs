//! og setup check reports the nf-schema plugin pgsc_calc needs. With the
//! pgsc_calc copy setup.sh makes, the PRS task runs pgsc_calc offline, so a
//! missing plugin stops step 25 ("Plugin with id nf-schema not found").

use og_setup::check::{Check, Colors, Report};
use og_setup::install::Vars;
use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../..")
        .canonicalize()
        .unwrap()
}

/// A versions.env value of this checkout.
fn version(name: &str) -> String {
    let text = std::fs::read_to_string(root().join("versions.env")).unwrap();
    let prefix = format!("{name}=\"");
    text.lines()
        .find_map(|l| l.strip_prefix(&prefix)?.strip_suffix('"'))
        .unwrap_or_else(|| panic!("{name} not in versions.env"))
        .to_owned()
}

/// The check's output over GENOME, with Nextflow's home HOME_ENV
/// (NXF_HOME when Some, else HOME/.nextflow).
fn check(
    genome: &Path,
    home: &Path,
    nxf_home: Option<&Path>,
    nxf_plugins_dir: Option<&Path>,
) -> String {
    let mut env = BTreeMap::new();
    if let Ok(v) = std::env::var("PATH") {
        env.insert("PATH".to_owned(), v);
    }
    env.insert("HOME".into(), home.to_string_lossy().into_owned());
    if let Some(n) = nxf_home {
        env.insert("NXF_HOME".into(), n.to_string_lossy().into_owned());
    }
    if let Some(p) = nxf_plugins_dir {
        env.insert("NXF_PLUGINS_DIR".into(), p.to_string_lossy().into_owned());
    }
    env.insert("GENOME_DIR".into(), genome.to_string_lossy().into_owned());
    env.insert("CONTAINER_ENGINE".into(), "og-check-test-no-engine".into());
    let c = Check::new(&root(), Vars::from_map(env), "").unwrap();
    let mut out = Vec::new();
    let mut r = Report::new(&mut out, Colors::default());
    c.run(&mut r, &mut Vec::new());
    drop(r);
    String::from_utf8(out).unwrap()
}

#[test]
fn a_missing_nf_schema_plugin_is_reported() {
    let d = std::env::temp_dir().join(format!("og-setup-prs-plugin-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    let (g, home, nxf) = (d.join("genome"), d.join("home"), d.join("nxf"));
    let pc = g.join(format!("tools/pgsc_calc-{}", version("PGSC_CALC_VERSION")));
    std::fs::create_dir_all(&pc).unwrap();
    std::fs::create_dir_all(&home).unwrap();
    std::fs::write(pc.join("main.nf"), "").unwrap();
    let schema = version("PGSC_CALC_NF_SCHEMA");
    let missing =
        format!("[WARN]  Nextflow plugin nf-schema {schema} (pgsc_calc, step 25) is not in");
    let present =
        format!("[OK]    Nextflow plugin nf-schema {schema} (pgsc_calc, step 25): present");

    // pgsc_calc is there, its plugin is not: the check says so, with the
    // folder it looked in and the command that installs it.
    let o = check(&g, &home, None, None);
    let line = o
        .lines()
        .find(|l| l.contains(&missing))
        .unwrap_or_else(|| panic!("no warning for the missing plugin:\n{o}"));
    assert!(
        line.contains(&format!("{}/.nextflow/plugins", home.display())),
        "{line}"
    );
    assert!(
        line.contains(&format!("nextflow plugin install nf-schema@{schema}")),
        "{line}"
    );

    // Installed in HOME/.nextflow: present.
    std::fs::create_dir_all(home.join(format!(".nextflow/plugins/nf-schema-{schema}"))).unwrap();
    let o = check(&g, &home, None, None);
    assert!(o.contains(&present), "{o}");

    // NXF_HOME wins over HOME: the plugin of HOME/.nextflow does not count.
    let o = check(&g, &home, Some(&nxf), None);
    assert!(
        o.contains(&missing) && o.contains(&format!("{}/plugins", nxf.display())),
        "{o}"
    );
    std::fs::create_dir_all(nxf.join(format!("plugins/nf-schema-{schema}"))).unwrap();
    assert!(check(&g, &home, Some(&nxf), None).contains(&present));

    // NXF_PLUGINS_DIR is the effective root used by run-all.sh. A plugin
    // there counts even when NXF_HOME has no copy.
    let override_dir = d.join("override-plugins");
    std::fs::remove_dir_all(home.join(".nextflow")).unwrap();
    std::fs::remove_dir_all(&nxf).unwrap();
    std::fs::create_dir_all(override_dir.join(format!("nf-schema-{schema}"))).unwrap();
    assert!(check(&g, &home, None, Some(&override_dir)).contains(&present));

    // A copy under the default root does not count when the override is set.
    std::fs::remove_dir_all(override_dir.join(format!("nf-schema-{schema}"))).unwrap();
    std::fs::create_dir_all(home.join(format!(".nextflow/plugins/nf-schema-{schema}"))).unwrap();
    let o = check(&g, &home, None, Some(&override_dir));
    assert!(
        o.contains(&missing) && o.contains(&override_dir.display().to_string()),
        "{o}"
    );

    // Without the pgsc_calc copy the PRS task fetches both: no plugin line.
    std::fs::remove_dir_all(&pc).unwrap();
    let o = check(&g, &home, None, None);
    assert!(!o.contains("Nextflow plugin nf-schema"), "{o}");
    let _ = std::fs::remove_dir_all(&d);
}
