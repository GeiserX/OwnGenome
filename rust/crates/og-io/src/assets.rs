//! The `assets/` folder of the checkout the running `og` sits in.
//! `bin/.og/og-linux-*` and `rust/target/*/og` both sit inside a checkout,
//! so the folders above the binary lead to it. Each caller names the file
//! that marks the folder it wants, and keeps its own fallback.

use std::path::{Path, PathBuf};

/// The `assets` folder of the first folder above the running binary that
/// holds `assets/<marker>` as a file. `None` when the binary's path is
/// unknown or no folder above it holds one.
pub fn beside_exe(marker: &str) -> Option<PathBuf> {
    above(&std::env::current_exe().ok()?, marker)
}

/// [`beside_exe`] for the binary at `exe`: the folders above it, nearest
/// first. `exe` itself is not one of them.
pub fn above(exe: &Path, marker: &str) -> Option<PathBuf> {
    exe.ancestors()
        .skip(1)
        .map(|d| d.join("assets"))
        .find(|a| a.join(marker).is_file())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_nearest_assets_folder_holding_the_marker() {
        let root = std::env::temp_dir().join(format!("og-io-assets-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&root);
        let exe = root.join("repo/bin/.og/og-linux-x86_64");
        std::fs::create_dir_all(exe.parent().unwrap()).unwrap();
        std::fs::create_dir_all(root.join("repo/assets/ownhealth")).unwrap();
        std::fs::write(root.join("repo/assets/steps.tsv"), "").unwrap();
        std::fs::write(root.join("repo/assets/ownhealth/facts.json"), "").unwrap();
        // Nearer, but without the marker: passed over.
        std::fs::create_dir_all(root.join("repo/bin/assets")).unwrap();
        std::fs::write(root.join("repo/bin/assets/other.tsv"), "").unwrap();
        // Farther, with the marker too: the nearer one wins.
        std::fs::create_dir_all(root.join("assets")).unwrap();
        std::fs::write(root.join("assets/steps.tsv"), "").unwrap();
        let want = root.join("repo/assets");
        assert_eq!(above(&exe, "steps.tsv"), Some(want.clone()));
        assert_eq!(above(&exe, "ownhealth/facts.json"), Some(want));
        assert_eq!(above(&exe, "other.tsv"), Some(root.join("repo/bin/assets")));
        // A folder of that name is not a file; a marker found nowhere is none.
        assert_eq!(above(&exe, "ownhealth"), None);
        assert_eq!(above(&exe, "missing.tsv"), None);
        // The path itself is not searched: a binary named `assets`'s own
        // folder is where the walk starts.
        assert_eq!(
            above(&root.join("repo"), "steps.tsv"),
            Some(root.join("assets"))
        );
        // No path, no folder (og-facts reads an unknown binary path as "").
        assert_eq!(above(Path::new(""), "steps.tsv"), None);
        let _ = std::fs::remove_dir_all(&root);
    }
}
