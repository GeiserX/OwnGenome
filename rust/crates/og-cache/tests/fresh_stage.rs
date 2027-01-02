//! Exercise the public Rust API without the CLI's argument checks.
use og_cache::{Action, Hit, Refused, Sealed, receipt_path};
use std::fs;
use std::path::PathBuf;

/// A test's own folder, removed when the test ends.
struct Dir(PathBuf);

impl Drop for Dir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn fixture(name: &str) -> (Dir, PathBuf, Action) {
    let root = std::env::temp_dir().join(format!("fresh-{}-{name}", std::process::id()));
    let _ = fs::remove_dir_all(&root);
    fs::create_dir(&root).unwrap();
    let out = root.join("SENTINEL");
    fs::write(&out, b"published").unwrap();
    let a = Action::new("01", "1").output("result", &out);
    (Dir(root), out, a)
}

fn untouched(out: &std::path::Path) {
    assert_eq!(fs::read(out).unwrap(), b"published");
    assert!(!receipt_path(out).exists());
}

#[test]
fn in_place_publication_cannot_be_sealed_as_fresh() {
    let (_dir, out, a) = fixture("in-place");
    let t = a.token().unwrap();
    assert_eq!(
        a.seal(&t, false),
        Err(Refused(
            "ERROR: a fresh seal needs staging prepared by the token. Run the step again.".into()
        ))
    );
    untouched(&out);
}

#[test]
fn an_existing_directory_is_neither_published_nor_removed() {
    let (_dir, out, a) = fixture("existing");
    let from = Action::staged(&out, "existing");
    fs::create_dir(from.parent().unwrap()).unwrap();
    fs::write(&from, b"earlier run").unwrap();
    let t = a.token().unwrap();
    let staged = a.stage(Some("existing"));
    assert!(staged.seal(&t, false).is_err());
    let error = fs::create_dir(from.parent().unwrap()).unwrap_err();
    let Refused(message) = staged.token().unwrap_err();
    assert!(message.contains(&error.to_string()), "{message}");
    assert!(!message.contains(out.parent().unwrap().to_str().unwrap()));
    untouched(&out);
    assert_eq!(fs::read(from).unwrap(), b"earlier run");
}

#[test]
fn a_second_token_cannot_reuse_a_crashed_runs_staging() {
    let (_dir, out, a) = fixture("interrupted");
    let staged = a.stage(Some("work"));
    let _lost = staged.token().unwrap();
    let from = Action::staged(&out, "work");
    fs::create_dir_all(from.parent().unwrap()).unwrap();
    fs::write(&from, b"interrupted").unwrap();
    assert!(staged.token().is_err());
    untouched(&out);
    assert_eq!(fs::read(from).unwrap(), b"interrupted");
}

#[test]
fn a_fresh_stage_can_publish_and_hit() {
    let (_dir, out, a) = fixture("valid");
    let staged = a.stage(Some("work"));
    let t = staged.token().unwrap();
    let from = Action::staged(&out, "work");
    fs::create_dir_all(from.parent().unwrap()).unwrap();
    fs::write(&from, b"new").unwrap();
    assert_eq!(staged.seal(&t, false), Ok(Sealed::Sealed));
    assert_eq!(fs::read(&out).unwrap(), b"new");
    assert_eq!(
        staged.hit_detail(),
        Ok((Hit::Hit, t.split('.').next().unwrap().into(), false))
    );
    assert!(!from.parent().unwrap().exists());
}

#[test]
fn adoption_stays_in_place_and_legacy() {
    let (_dir, out, a) = fixture("legacy");
    assert_eq!(a.seal(&a.token().unwrap(), true), Ok(Sealed::Sealed));
    assert_eq!(fs::read(out).unwrap(), b"published");
    assert!(a.hit_detail().unwrap().2);
}

#[test]
fn substituted_staging_and_aliases_leave_published_files_alone() {
    let (_dir, out, a) = fixture("substitution");
    let root = out.parent().unwrap();
    for name in ["", ".", "..", "./work", "/work", "SENTINEL"] {
        assert!(a.clone().stage(Some(name)).token().is_err());
    }
    let run = a.stage(Some("work"));
    let token = run.token().unwrap();
    fs::rename(root.join("work"), root.join("saved")).unwrap();
    std::os::unix::fs::symlink(root, root.join("work")).unwrap();
    assert!(run.seal(&token, false).is_err());
    assert!(root.join("work").is_symlink());
    fs::remove_file(root.join("work")).unwrap();
    fs::create_dir(root.join("work")).unwrap();
    fs::write(root.join("work/SENTINEL"), b"other run").unwrap();
    assert!(run.seal(&token, false).is_err());
    untouched(&out);
    assert_eq!(fs::read(root.join("work/SENTINEL")).unwrap(), b"other run");
}

#[test]
fn a_stage_cannot_link_back_to_the_published_output() {
    let (_dir, out, a) = fixture("linked-output");
    let run = a.stage(Some("work"));
    let token = run.token().unwrap();
    std::os::unix::fs::symlink(&out, Action::staged(&out, "work")).unwrap();
    assert!(run.seal(&token, false).is_err());
    untouched(&out);
}

#[test]
fn a_partial_stage_failure_rolls_back_only_new_directories() {
    let (_dir, out, a) = fixture("rollback");
    let root = out.parent().unwrap();
    let other = root.join("z/out");
    let existing = Action::staged(&other, "work");
    fs::create_dir_all(existing.parent().unwrap()).unwrap();
    fs::write(&existing, b"other run").unwrap();
    let run = a.output("other", &other).stage(Some("work"));
    assert!(run.token().is_err());
    assert!(!root.join("work").exists());
    assert_eq!(fs::read(existing).unwrap(), b"other run");
    untouched(&out);
}

#[test]
fn a_hit_token_on_a_miss_prepares_staging_for_the_tool() {
    let (_dir, out, a) = fixture("hit-token");
    let run = a.stage(Some("work"));
    let (hit, token) = run.hit_token().unwrap();
    assert!(matches!(hit, Hit::Miss(_)));
    fs::write(Action::staged(&out, "work"), b"fresh").unwrap();
    assert_eq!(run.seal(&token, false), Ok(Sealed::Sealed));
    assert_eq!(run.hit_token().unwrap().0, Hit::Hit);
    assert!(!out.parent().unwrap().join("work").exists());
}

#[test]
fn a_copied_marker_cannot_authorize_a_recreated_directory() {
    let (_dir, out, a) = fixture("copied-marker");
    let root = out.parent().unwrap();
    let run = a.stage(Some("work"));
    let token = run.token().unwrap();
    // Keep the old directory alive so the replacement must have a new inode.
    fs::rename(root.join("work"), root.join("saved")).unwrap();
    fs::create_dir(root.join("work")).unwrap();
    fs::copy(
        root.join("saved/.owngenome-stage-id"),
        root.join("work/.owngenome-stage-id"),
    )
    .unwrap();
    let from = Action::staged(&out, "work");
    fs::write(&from, b"replacement").unwrap();
    assert!(run.seal(&token, false).is_err());
    untouched(&out);
    assert_eq!(fs::read(from).unwrap(), b"replacement");
}

#[test]
fn a_valid_stage_from_another_run_cannot_replace_the_original() {
    let (_dir, out, a) = fixture("other-stage");
    let root = out.parent().unwrap();
    let first = a.clone().stage(Some("first"));
    let token = first.token().unwrap();
    let second = a.stage(Some("second"));
    let second_token = second.token().unwrap();
    fs::write(Action::staged(&out, "second"), b"other run").unwrap();
    fs::rename(root.join("first"), root.join("saved")).unwrap();
    fs::rename(root.join("second"), root.join("first")).unwrap();
    assert!(first.seal(&token, false).is_err());
    untouched(&out);
    // Refusal must leave the second run's proof and data intact.
    fs::rename(root.join("first"), root.join("second")).unwrap();
    assert_eq!(second.seal(&second_token, false), Ok(Sealed::Sealed));
    assert_eq!(fs::read(out).unwrap(), b"other run");
}

#[test]
fn a_publication_cannot_be_inside_another_outputs_stage() {
    let (_dir, out, a) = fixture("nested-publication");
    let nested = out.parent().unwrap().join("work/other");
    let run = a.output("other", &nested).stage(Some("work"));
    assert!(run.token().is_err());
    assert!(!nested.exists());
    untouched(&out);
}
