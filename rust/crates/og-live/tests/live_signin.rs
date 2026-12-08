//! Signing in to `og live serve`, as a person meets it:
//!
//! 1. a new hash written to `--password-file` while the site runs works at
//!    the next request: the new password logs in, the old one is refused,
//!    the open logins end, and the login page says why. A hash written in
//!    place works too; a file that breaks keeps the last good password.
//!    On main the new password was refused until a restart;
//! 2. the third and fourth wrong passwords warn that a block is near, the
//!    fifth says the address is now blocked, and the block says that a
//!    proxy or tunnel shares it. On main each said only "Wrong password.";
//! 3. `/favicon.ico` gets an empty answer and no access-log row, never a
//!    401 per visit to the login page;
//! 4. the access log has a `server-start` row and a `server-stop` row.
//!
//! The file needs nothing of the other tests' helpers, so it keeps working
//! however they move. Hashes use 1000 rounds so a debug build checks them
//! fast.

use og_live::auth::{self, BLOCKED, ENDED};
use og_live::server::{self, Server};
use std::fs;
use std::io::{Read, Write};
use std::net::TcpStream;
use std::path::{Path, PathBuf};
use std::time::Duration;

const OLD: &str = "synthetic old password 1";
const NEW: &str = "synthetic new password 2";
const THIRD: &str = "synthetic third password 3";

fn repo() -> PathBuf {
    Path::new(concat!(env!("CARGO_MANIFEST_DIR"), "/../../.."))
        .canonicalize()
        .unwrap()
}

/// A fresh folder for one case, removed when it ends.
struct Work(PathBuf);

impl Work {
    fn new(name: &str) -> Work {
        let d = std::env::temp_dir().join(format!("og-live-signin-{}-{name}", std::process::id()));
        let _ = fs::remove_dir_all(&d);
        fs::create_dir_all(d.join("genome")).unwrap();
        Work(d)
    }
}

impl Drop for Work {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn hash(password: &str) -> String {
    auth::hash_password(password, 1000).unwrap()
}

/// Writes `text` the way `owngenome-live.sh hash-password` does: a new
/// file moved over the old one.
fn replace(file: &Path, text: &str) {
    let tmp = file.with_extension("tmp");
    fs::write(&tmp, text).unwrap();
    fs::rename(&tmp, file).unwrap();
}

/// The site of `w`, configured from the command line with `--password-file`.
fn site(w: &Work, password_file: &Path) -> Server {
    let r = repo();
    let args: Vec<String> = [
        "--root",
        &w.0.join("genome").display().to_string(),
        "--state-dir",
        &w.0.join("state").display().to_string(),
        "--password-file",
        &password_file.display().to_string(),
        "--port",
        "0",
        "--ingest-port",
        "0",
        "--assets",
        &r.join("assets/live").display().to_string(),
        "--steps",
        &r.join("assets/steps.tsv").display().to_string(),
        "--quiet",
    ]
    .iter()
    .map(|s| (*s).to_owned())
    .collect();
    let cfg = server::configure_with(&args, None).expect("the site's flags");
    Server::start(cfg).expect("the site starts")
}

struct Resp {
    status: u16,
    head: String,
    body: String,
}

impl Resp {
    fn header(&self, name: &str) -> Option<&str> {
        self.head.split("\r\n").skip(1).find_map(|l| {
            let (k, v) = l.split_once(':')?;
            k.trim().eq_ignore_ascii_case(name).then(|| v.trim())
        })
    }
}

fn send(port: u16, method: &str, path: &str, cookie: Option<&str>, body: &str) -> Resp {
    let mut s = TcpStream::connect(("127.0.0.1", port)).unwrap();
    s.set_read_timeout(Some(Duration::from_secs(30))).unwrap();
    let mut head = format!("{method} {path} HTTP/1.1\r\nHost: 127.0.0.1:{port}\r\n");
    if let Some(c) = cookie {
        head.push_str(&format!("Cookie: owngenome_live={c}\r\n"));
    }
    if method == "POST" {
        head.push_str(&format!(
            "Content-Type: application/x-www-form-urlencoded\r\nContent-Length: {}\r\n",
            body.len()
        ));
    }
    head.push_str("Connection: close\r\n\r\n");
    s.write_all(head.as_bytes()).unwrap();
    s.write_all(body.as_bytes()).unwrap();
    let mut all = Vec::new();
    let _ = s.read_to_end(&mut all);
    let text = String::from_utf8_lossy(&all).into_owned();
    let (head, body) = text.split_once("\r\n\r\n").unwrap_or((&text, ""));
    Resp {
        status: head
            .split(' ')
            .nth(1)
            .and_then(|c| c.parse().ok())
            .unwrap_or(0),
        head: head.to_owned(),
        body: body.to_owned(),
    }
}

/// `POST /login`: the answer and the cookie it set.
fn login(port: u16, password: &str) -> (Resp, Option<String>) {
    let body = format!("password={}&next=/", password.replace(' ', "+"));
    let r = send(port, "POST", "/login", None, &body);
    let cookie = r
        .header("set-cookie")
        .and_then(|c| c.strip_prefix("owngenome_live="))
        .map(|c| c.split(';').next().unwrap_or("").to_owned())
        .filter(|c| !c.is_empty());
    (r, cookie)
}

/// The access log's actions (its fourth column).
fn actions(w: &Work) -> Vec<String> {
    fs::read_to_string(w.0.join("state/access.log"))
        .unwrap_or_default()
        .lines()
        .skip(1)
        .filter_map(|l| l.split('\t').nth(3).map(str::to_owned))
        .collect()
}

#[test]
fn a_new_password_works_at_once_and_ends_the_old_logins() {
    let w = Work::new("change");
    let file = w.0.join("password");
    replace(&file, &format!("{}\n", hash(OLD)));
    let srv = site(&w, &file);
    let p = srv.port();
    let (r, old_cookie) = login(p, OLD);
    assert_eq!(r.status, 303, "{}", r.body);
    let old_cookie = old_cookie.expect("a session cookie");
    assert_eq!(
        send(p, "GET", "/runs.json", Some(&old_cookie), "").status,
        200
    );
    // Control: a login page with no cookie, or a live one, says nothing of
    // a login that ended.
    assert!(!send(p, "GET", "/login", None, "").body.contains(ENDED));
    assert!(
        !send(p, "GET", "/login", Some(&old_cookie), "")
            .body
            .contains(ENDED)
    );

    replace(&file, &format!("{}\n", hash(NEW)));
    let (r, new_cookie) = login(p, NEW);
    assert_eq!(
        r.status, 303,
        "the new password, with no restart: {}",
        r.body
    );
    assert!(new_cookie.is_some());
    assert_eq!(login(p, OLD).0.status, 401, "the old password still works");
    assert_eq!(
        send(p, "GET", "/runs.json", Some(&old_cookie), "").status,
        401,
        "a login made with the old password goes on"
    );
    let page = send(p, "GET", "/login", Some(&old_cookie), "");
    assert!(page.body.contains(ENDED), "{}", page.body);
    assert!(actions(&w).iter().any(|a| a == "password-changed"));

    // A hash written in place, over the same file, works too. More rounds
    // make the line longer, so the change shows even where two writes
    // share one file-time tick.
    fs::write(
        &file,
        format!("{}\n", auth::hash_password(THIRD, 10_000).unwrap()),
    )
    .unwrap();
    assert_eq!(login(p, THIRD).0.status, 303, "a hash written in place");
    assert_eq!(login(p, NEW).0.status, 401);

    // A file that breaks keeps the last good password: never an open site.
    replace(&file, "\n");
    assert_eq!(login(p, THIRD).0.status, 303, "the last good password");
    assert!(actions(&w).iter().any(|a| a == "password-file-unusable"));
    fs::remove_file(&file).unwrap();
    assert_eq!(login(p, THIRD).0.status, 303, "a removed file");
    assert_eq!(send(p, "GET", "/runs.json", None, "").status, 401);
}

#[test]
fn the_last_wrong_passwords_warn_before_the_block() {
    let w = Work::new("warn");
    let file = w.0.join("password");
    replace(&file, &format!("{}\n", hash(OLD)));
    let srv = site(&w, &file);
    let p = srv.port();
    let answers: Vec<Resp> = (0..6).map(|i| login(p, &format!("wrong {i}")).0).collect();
    let codes: Vec<u16> = answers.iter().map(|r| r.status).collect();
    assert_eq!(
        codes,
        [401, 401, 401, 401, 401, 429],
        "the limit is unchanged"
    );
    for r in &answers[..2] {
        assert!(r.body.contains("Wrong password.") && !r.body.contains("more wrong"));
    }
    assert!(
        answers[2].body.contains("Two more wrong passwords block"),
        "{}",
        answers[2].body
    );
    assert!(
        answers[3].body.contains("One more wrong password blocks"),
        "{}",
        answers[3].body
    );
    assert!(answers[4].body.contains(BLOCKED), "{}", answers[4].body);
    assert!(answers[5].body.contains("same proxy or tunnel"));
    // The right password is still refused while the address is blocked.
    assert_eq!(login(p, OLD).0.status, 429);
    // A new password ends the block: it is how a forgotten one is reset.
    replace(&file, &format!("{}\n", hash(NEW)));
    assert_eq!(login(p, NEW).0.status, 303);
}

#[test]
fn the_icon_is_empty_and_the_log_has_start_and_stop_rows() {
    let w = Work::new("icon");
    let file = w.0.join("password");
    replace(&file, &format!("{}\n", hash(OLD)));
    let srv = site(&w, &file);
    let p = srv.port();
    assert!(send(p, "GET", "/login", None, "").status == 200);
    let icon = send(p, "GET", "/favicon.ico", None, "");
    assert_eq!(icon.status, 204, "{}", icon.head);
    // Control: another path without a login is still refused.
    assert_eq!(send(p, "GET", "/runs.json", None, "").status, 401);
    assert_eq!(
        actions(&w).first().map(String::as_str),
        Some("server-start")
    );
    drop(srv);
    let all = actions(&w);
    assert_eq!(
        all.last().map(String::as_str),
        Some("server-stop"),
        "{all:?}"
    );
    let log = fs::read_to_string(w.0.join("state/access.log")).unwrap();
    assert!(!log.contains("favicon"), "{log}");
    assert_eq!(
        log.lines().filter(|l| l.ends_with("\t401")).count(),
        1,
        "only runs.json is a 401: {log}"
    );
}
