//! The one `git ls-files` lister of the checks that read the whole tree
//! (`og dev licences check` and the interpreter gate): the files git tracks,
//! and the untracked ones `.gitignore` does not exclude, so a file not yet
//! added is checked too.

use std::collections::BTreeSet;
use std::path::Path;
use std::process::Command;

/// A path as git lists it, or an error naming it: a path that is not UTF-8
/// cannot be matched against the rules of a check, so it is refused rather
/// than read under another name.
pub(crate) fn git_path(p: &[u8]) -> Result<String, String> {
    String::from_utf8(p.to_vec()).map_err(|_| {
        format!(
            "git lists a path that is not UTF-8 ({}): rename it",
            String::from_utf8_lossy(p)
        )
    })
}

/// The files of the tree at `root`, relative to it, sorted and each once:
/// tracked ones and untracked ones that are not ignored.
pub(crate) fn listed(root: &Path) -> Result<Vec<String>, String> {
    let out = Command::new("git")
        .arg("-C")
        .arg(root)
        .args([
            "ls-files",
            "-z",
            "--cached",
            "--others",
            "--exclude-standard",
        ])
        .output()
        .map_err(|e| format!("cannot run git ls-files in {}: {e}", root.display()))?;
    if !out.status.success() {
        return Err(format!(
            "git ls-files failed in {}: {}",
            root.display(),
            String::from_utf8_lossy(&out.stderr).trim()
        ));
    }
    let mut files: BTreeSet<String> = BTreeSet::new();
    for p in out.stdout.split(|&c| c == 0) {
        if p.is_empty() {
            continue;
        }
        files.insert(git_path(p)?);
    }
    Ok(files.into_iter().collect())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_non_utf8_name_cannot_be_silently_ignored() {
        assert!(matches!(git_path(b"bin/x\xff.sh"), Err(err) if err.contains("not UTF-8")));
    }
}
