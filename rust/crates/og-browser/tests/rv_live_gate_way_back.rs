//! The closed page of a child's report on the live demo, and the links
//! around it, in a headless Chrome, on the demo `og live demo` builds with
//! the og of this test run.
//!
//! 1. The closed page keeps a masthead with a way back to the people's page
//!    and the demo's note, on a wide screen and on a phone, and still shows
//!    no search and no report link.
//! 2. An opened result's record comes before the controls still closed, and
//!    takes the focus.
//! 3. Opening the last closed result shows its record, still closed, with
//!    the control that opens the report; that control opens it.
//! 4. From the open report, "The full evidence and what to do" opens the
//!    finding's page open, and its "Back to the report" opens the report
//!    again. A reload still finds the page closed.
//! 5. The home page's line for the child's closed results says how many
//!    there are, as the headline counts them.
//! 6. Every page has an icon the site serves, so no browser asks for
//!    /favicon.ico; every page template links it.
//! 7. No "Open in the report" link of an adult's page points at a card the
//!    report leaves out (a couple screen with no partner).
//! 8. An evidence link whose navigation is stopped leaves no opening behind:
//!    a later visit to its page in the same tab finds the page closed, and so
//!    does a reload of a finding page stopped before its script ran, or a
//!    visit to its address typed again. A stopped reload of the open report
//!    leaves no opening for the reader's own reload either.
//!
//! Each check runs again with the fix taken out of the demo's copy of the
//! asset and must fail ("[RED]"). Without Chrome or a built og the test
//! says SKIP, and fails in CI.

use og_browser::{Browser, Scratch, StaticServer, Value, chrome_or_skip, js_str, repo_root};
use pycompat::json::loads;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::time::Duration;

const CHILD: &str = "/runs/DEMO-003/";
const ADULT: &str = "/runs/DEMO-002/";
const FAMILY: &str = "/runs/DEMO-FAMILY/";
const CLOSED: &str = "[data-opening^=closed]";
const GATED: &str = "document.documentElement.dataset.pgpGated === 'true'";
const OPEN: &str = "!document.documentElement.dataset.pgpGated && !!document.documentElement.dataset.pgpResults && !!document.querySelector('#results .finding')";
const WAIT: Duration = Duration::from_secs(20);

/// The og to build the demo with: OG when set and not empty, else the og
/// beside this test's own folder.
fn find_og() -> Option<PathBuf> {
    let og = std::env::var_os("OG")
        .filter(|o| !o.is_empty())
        .map(PathBuf::from)
        .or_else(|| {
            let me = std::env::current_exe().ok()?;
            Some(me.parent()?.parent()?.join("og"))
        })?;
    if og.is_file() {
        return Some(og);
    }
    assert_ne!(std::env::var("CI").as_deref(), Ok("true"), "build og in CI");
    println!("[SKIP] no og to build the live demo");
    None
}

fn eval(b: &mut Browser, js: &str) -> Value {
    b.eval(js).unwrap_or_else(|e| panic!("{js}: {e}"))
}

fn wait(b: &mut Browser, js: &str) -> Value {
    b.wait(js, WAIT).unwrap_or_else(|| {
        let page = b.eval("[location.href, document.body.innerText.slice(0, 300)]");
        panic!("{js} did not settle: {page:?}; {:?}", b.page_errors())
    })
}

fn go(b: &mut Browser, srv: &StaticServer, route: &str) {
    b.go("about:blank").unwrap();
    wait(b, "location.href === 'about:blank'");
    b.go(&srv.url(route)).unwrap();
    wait(b, "document.readyState === 'complete'");
}

fn viewport(b: &mut Browser, width: u32) {
    let p = loads(&format!(
        r#"{{"width": {width}, "height": 900, "deviceScaleFactor": 1, "mobile": false}}"#
    ))
    .unwrap();
    b.call("Emulation.setDeviceMetricsOverride", p).unwrap();
}

fn click(b: &mut Browser, selector: &str) {
    eval(
        b,
        &format!("document.querySelector({}).click(); true", js_str(selector)),
    );
}

/// The site's copy of an asset with `from` replaced once by `to`.
fn plant(path: &Path, source: &str, from: &str, to: &str) {
    assert_eq!(source.matches(from).count(), 1, "anchor moved: {from}");
    fs::write(path, source.replacen(from, to, 1)).unwrap();
}

/// Open the closed results one by one up to the last; the page stays on the
/// closed records.
fn open_all(b: &mut Browser) {
    let closed = format!("document.querySelectorAll({}).length", js_str(CLOSED));
    for _ in 0..10 {
        let Value::Int(n) = eval(b, &closed) else {
            panic!("no count of closed controls")
        };
        if n == 0 {
            return;
        }
        click(b, CLOSED);
        if b.wait(&format!("{closed} < {n}"), Duration::from_secs(5))
            .is_none()
        {
            return;
        }
    }
}

/// 1: the closed page's masthead: (holds, what was seen).
fn masthead(b: &mut Browser, srv: &StaticServer, route: &str) -> (bool, Value) {
    go(b, srv, route);
    wait(b, GATED);
    let seen = eval(
        b,
        "JSON.stringify([Array.from(document.querySelectorAll('header.mast a')).map(function (a) { return a.textContent + ' ' + new URL(a.href).pathname; }), \
         (document.querySelector('.demo-band') || {}).textContent || '', \
         !!document.querySelector('input[type=search], .search-results, #report-link, #report-btn, #live-badge')])",
    );
    let Value::Str(text) = &seen else {
        return (false, seen);
    };
    let ok = text.contains("OwnGenome /")
        && text.contains("All runs /")
        && text.contains("invented")
        && text.ends_with("false]");
    (ok, seen)
}

/// 2: an opened record comes before the closed controls and has the focus.
fn in_place(b: &mut Browser, srv: &StaticServer) -> (bool, Value) {
    go(b, srv, CHILD);
    wait(b, GATED);
    eval(
        b,
        &format!(
            "var c = document.querySelectorAll({}); c[c.length - 1].click(); true",
            js_str(CLOSED)
        ),
    );
    wait(b, "!!document.querySelector('[data-finding=opened-1]')");
    let seen = eval(
        b,
        "var kids = Array.from(document.querySelector('.report-gate').children); \
         [kids.indexOf(document.querySelector('[data-finding=opened-1]')), kids.indexOf(document.querySelector('.closed-acts')), \
          document.activeElement && document.activeElement.id]",
    );
    let ok = matches!(&seen, Value::Array(v) if matches!((&v[0], &v[1]), (Value::Int(a), Value::Int(c)) if a < c)
        && v[2] == Value::Str("f-opened-1".into()));
    (ok, seen)
}

/// 3: the last opening shows its record with the report's control.
fn last_shows_record(b: &mut Browser, srv: &StaticServer) -> (bool, Value) {
    go(b, srv, CHILD);
    wait(b, GATED);
    let acts = eval(
        b,
        &format!("document.querySelectorAll({}).length", js_str(CLOSED)),
    );
    open_all(b);
    std::thread::sleep(Duration::from_millis(1500));
    let Value::Int(n) = acts else {
        panic!("no count of closed controls: {acts:?}")
    };
    let seen = eval(
        b,
        "[location.pathname, document.documentElement.dataset.pgpGated || '', document.querySelectorAll('.opened-act').length, \
         !!document.querySelector('[data-release]'), document.activeElement && document.activeElement.id]",
    );
    let ok = n > 1
        && matches!(&seen, Value::Array(v) if v[1] == Value::Str("true".into()) && v[2] == Value::Int(n)
            && v[3] == Value::Bool(true) && v[4] == Value::Str(format!("f-opened-{n}")));
    (ok, seen)
}

/// 4: the open report's links into the run keep it open; a reload closes it.
fn links_keep_open(b: &mut Browser, srv: &StaticServer) -> (bool, Value) {
    go(b, srv, CHILD);
    wait(b, GATED);
    open_all(b);
    wait(b, "!!document.querySelector('[data-release]')");
    click(b, "[data-release]");
    wait(b, OPEN);
    let href = eval(
        b,
        "document.querySelector('#results a.readmore').getAttribute('href')",
    );
    click(b, "#results a.readmore");
    wait(
        b,
        // A closed finding page shows the run's address, so a closed answer counts wherever it lands.
        "document.readyState === 'complete' && (document.documentElement.dataset.pgpGated === 'true' || (/\\/finding\\//.test(location.pathname) && document.documentElement.dataset.pgpStatus === 'ready'))",
    );
    let finding = eval(
        b,
        "[location.pathname, document.documentElement.dataset.pgpGated || 'open']",
    );
    let finding_open = matches!(&finding, Value::Array(v) if v[1] == Value::Str("open".into()));
    if !finding_open {
        return (false, Value::Array(vec![href, finding]));
    }
    click(b, "#back-link");
    wait(
        b,
        &format!(
            "!/\\/finding\\//.test(location.pathname) && document.readyState === 'complete' && (({GATED}) || ({OPEN}))"
        ),
    );
    let back = eval(
        b,
        "[location.pathname, document.documentElement.dataset.pgpGated || 'open']",
    );
    b.call("Page.reload", loads("{}").unwrap()).unwrap();
    std::thread::sleep(Duration::from_millis(300));
    let reloaded = b.wait(GATED, WAIT).is_some();
    let ok = matches!(&back, Value::Array(v) if v[0] == Value::Str(CHILD.into()) && v[1] == Value::Str("open".into()))
        && reloaded;
    (
        ok,
        Value::Array(vec![href, finding, back, Value::Bool(reloaded)]),
    )
}

/// Pause every request for `url` before it is sent (None lets requests
/// through again). A paused request waits until the page stops loading.
fn hold(b: &mut Browser, url: Option<&str>) {
    match url {
        Some(u) => {
            let p = loads(&format!(
                r#"{{"patterns":[{{"urlPattern":{},"requestStage":"Request"}}]}}"#,
                js_str(u)
            ))
            .unwrap();
            b.call("Fetch.enable", p).unwrap();
        }
        None => {
            b.call("Fetch.disable", loads("{}").unwrap()).unwrap();
        }
    }
}

/// The child's report opened, and the absolute address of its first
/// evidence link.
fn opened_report(b: &mut Browser, srv: &StaticServer) -> String {
    go(b, srv, CHILD);
    wait(b, GATED);
    open_all(b);
    wait(b, "!!document.querySelector('[data-release]')");
    click(b, "[data-release]");
    wait(b, OPEN);
    match eval(b, "document.querySelector('#results a.readmore').href") {
        Value::Str(href) => href,
        v => panic!("no evidence link: {v:?}"),
    }
}

/// Whether a page that has settled is closed, and what it shows.
fn settled(b: &mut Browser) -> (bool, Value) {
    wait(
        b,
        "document.readyState === 'complete' && (document.documentElement.dataset.pgpGated === 'true' || document.documentElement.dataset.pgpStatus === 'ready')",
    );
    let seen = eval(
        b,
        "[location.pathname, document.documentElement.dataset.pgpGated || 'open']",
    );
    let closed = matches!(&seen, Value::Array(v) if v[1] == Value::Str("true".into()));
    (closed, seen)
}

/// 8a: an evidence link stopped before its page answered, then the same
/// page visited from the address bar.
fn stopped_link(b: &mut Browser, srv: &StaticServer) -> (bool, Value) {
    let target = opened_report(b, srv);
    // The link opens its address with the opening's nonce in the query.
    hold(b, Some(&format!("{target}*")));
    click(b, "#results a.readmore");
    // The page answers no evaluation while its navigation is paused: wait,
    // then stop it.
    std::thread::sleep(Duration::from_millis(1500));
    b.call("Page.stopLoading", loads("{}").unwrap()).unwrap();
    hold(b, None);
    std::thread::sleep(Duration::from_millis(300));
    // The link handed out its ticket and the page stayed: the stop held.
    let stopped = eval(
        b,
        "[location.pathname, !!sessionStorage.getItem('og-report-opening'), window.name.indexOf('og-report-opening:') === 0]",
    );
    b.go(&target).unwrap();
    let (closed, later) = settled(b);
    let held = matches!(&stopped, Value::Array(v) if v[0] == Value::Str(CHILD.into())
        && v[1] == Value::Bool(true) && v[2] == Value::Bool(true));
    (held && closed, Value::Array(vec![stopped, later]))
}

/// 8b, 8c: an evidence link whose page arrived but was stopped before its
/// script ran, then that page reloaded (8b) or its address typed again (8c).
fn stopped_page(b: &mut Browser, srv: &StaticServer, typed: bool) -> (bool, Value) {
    let target = opened_report(b, srv);
    let path = new_path(&target);
    hold(b, Some(&srv.url("/assets/core.js")));
    click(b, "#results a.readmore");
    let arrived = b
        .wait(&format!("location.pathname === {}", js_str(&path)), WAIT)
        .is_some();
    std::thread::sleep(Duration::from_millis(500));
    b.call("Page.stopLoading", loads("{}").unwrap()).unwrap();
    hold(b, None);
    std::thread::sleep(Duration::from_millis(300));
    // The page arrived without its gate: the ticket is still unread, and the
    // link's nonce is still in the address.
    let stopped = eval(
        b,
        "[location.pathname, !!sessionStorage.getItem('og-report-opening'), !!(window.PGPUI && window.PGPUI.gateOwnsPage), location.search.indexOf('og-opening=') >= 0]",
    );
    if typed {
        b.go(&target).unwrap();
    } else {
        b.call("Page.reload", loads("{}").unwrap()).unwrap();
    }
    std::thread::sleep(Duration::from_millis(300));
    let (closed, later) = settled(b);
    let held = arrived
        && matches!(&stopped, Value::Array(v) if v[1] == Value::Bool(true) && v[2] == Value::Bool(false)
            && v[3] == Value::Bool(true));
    (held && closed, Value::Array(vec![stopped, later]))
}

/// 8d: the open report's own reload (a changed snapshot) stopped before the
/// page answered, then the reader's reload.
fn stopped_reload(b: &mut Browser, srv: &StaticServer) -> (bool, Value) {
    opened_report(b, srv);
    hold(b, Some(&srv.url(CHILD)));
    eval(b, "PGPUI.reloadSnapshot(); true");
    std::thread::sleep(Duration::from_millis(1500));
    b.call("Page.stopLoading", loads("{}").unwrap()).unwrap();
    hold(b, None);
    std::thread::sleep(Duration::from_millis(300));
    let stopped = eval(
        b,
        "[location.pathname, !!sessionStorage.getItem('og-report-opening'), !!document.querySelector('#results .finding')]",
    );
    b.call("Page.reload", loads("{}").unwrap()).unwrap();
    std::thread::sleep(Duration::from_millis(300));
    let (closed, later) = settled(b);
    let held = matches!(&stopped, Value::Array(v) if v[0] == Value::Str(CHILD.into())
        && v[1] == Value::Bool(true) && v[2] == Value::Bool(true));
    (held && closed, Value::Array(vec![stopped, later]))
}

fn new_path(url: &str) -> String {
    let rest = url.split_once("://").map_or(url, |(_, r)| r);
    rest.find('/').map_or("/".into(), |i| rest[i..].to_owned())
}

/// 5: the home page's line for the child's closed results, and the headline.
fn home_count(b: &mut Browser, srv: &StaticServer) -> (bool, Value) {
    go(b, srv, "/");
    wait(b, "!!document.querySelector('#attention li .what')");
    let seen = eval(
        b,
        "[document.querySelector('h1').textContent, Array.from(document.querySelectorAll('#attention li')).filter(function (li) { \
           return li.querySelector('.pc').textContent === 'DEMO-003' && !!li.querySelector('[data-level=act]'); }).map(function (li) { return li.querySelector('.what').textContent; })]",
    );
    let ok = matches!(&seen, Value::Array(v)
        if matches!(&v[0], Value::Str(h) if h.contains("two findings should go to a doctor"))
        && v[1] == Value::Array(vec![Value::Str("Two results to act on, closed until opened on the report".into())]));
    (ok, seen)
}

/// 6: each page's icon, and whether the site serves it. Asked with an
/// XMLHttpRequest: a closed page's gate answers no fetch.
fn icons(b: &mut Browser, srv: &StaticServer, routes: &[String]) -> (bool, Value) {
    let mut seen = Vec::new();
    for route in routes {
        go(b, srv, route);
        eval(
            b,
            "window.iconSeen = null; var l = document.querySelector('link[rel~=icon]'); \
             if (!l) { window.iconSeen = 'none'; } else { var x = new XMLHttpRequest(); x.onloadend = function () { window.iconSeen = x.status + ' ' + new URL(l.href).pathname; }; x.open('GET', l.href); x.send(); } true",
        );
        seen.push(Value::Str(format!(
            "{route} {}",
            match wait(b, "window.iconSeen") {
                Value::Str(s) => s,
                v => format!("{v:?}"),
            }
        )));
    }
    let ok = seen.iter().all(
        |s| matches!(s, Value::Str(s) if s.contains(" 200 ") && s.ends_with("/assets/favicon.svg")),
    );
    (ok, Value::Array(seen))
}

/// 7: the "Open in the report" links of an adult's page whose anchor the
/// report does not have.
fn report_links(b: &mut Browser, srv: &StaticServer, site: &Path) -> (bool, Value) {
    let html = fs::read_to_string(site.join("runs/DEMO-002/report.html")).unwrap();
    let ids: std::collections::BTreeSet<String> = regex::Regex::new(r#"\bid="([^"]+)""#)
        .unwrap()
        .captures_iter(&html)
        .map(|c| c[1].to_owned())
        .collect();
    go(b, srv, ADULT);
    wait(b, OPEN);
    wait(
        b,
        "document.querySelectorAll('#results a.report').length > 10",
    );
    let Value::Array(links) = eval(
        b,
        "Array.from(document.querySelectorAll('a[href^=\"report.html#\"]')).map(function (a) { return decodeURIComponent(a.getAttribute('href').slice(12)); })",
    ) else {
        panic!("no links")
    };
    let missing: Vec<Value> = links
        .into_iter()
        .filter(|l| !matches!(l, Value::Str(id) if ids.contains(id)))
        .collect();
    (missing.is_empty(), Value::Array(missing))
}

fn check(name: &str, (ok, seen): (bool, Value)) {
    assert!(ok, "{name}: {seen:?}");
    println!("[PASS] {name}");
}

fn red(name: &str, (ok, seen): (bool, Value)) {
    assert!(!ok, "the red control went unnoticed: {name}: {seen:?}");
    println!("[RED] control: {name}: {seen:?}");
}

#[test]
fn every_page_template_links_the_site_icon() {
    let assets = repo_root().join("assets/live");
    assert!(assets.join("favicon.svg").is_file());
    for page in ["home", "index", "finding", "family", "login"] {
        let html = fs::read_to_string(assets.join(format!("{page}.html"))).unwrap();
        assert!(
            html.contains("<link rel=\"icon\" href=\"{{assets}}/favicon.svg\"")
                || html.contains("<link rel=\"icon\" href=\"/assets/favicon.svg\""),
            "{page}.html links no icon"
        );
    }
}

#[test]
fn a_closed_child_page_keeps_a_way_back_and_opens_in_place() {
    let Some(chrome) = chrome_or_skip("check the closed page of a child's report") else {
        return;
    };
    let Some(og) = find_og() else {
        return;
    };
    let scratch = Scratch::new(Path::new(env!("CARGO_TARGET_TMPDIR")), "gate-way-back");
    let site = scratch.path().join("site");
    let work = scratch.path().join("work");
    let built = Command::new(&og)
        .current_dir(repo_root())
        .args(["live", "demo", "--records", "2000", "--out"])
        .arg(&site)
        .arg("--work")
        .arg(&work)
        .output()
        .unwrap();
    assert!(
        built.status.success(),
        "og live demo: {}",
        String::from_utf8_lossy(&built.stderr)
    );
    let results = fs::read_to_string(site.join("runs/DEMO-002/results.json")).unwrap();
    assert!(
        results.contains(r#""id": "couple""#) || results.contains(r#""id":"couple""#),
        "DEMO-002 has no couple card to check"
    );
    let srv = StaticServer::start(&site, &[]).unwrap();
    let mut b = Browser::launch(&chrome, &scratch.path().join("chrome")).unwrap();
    b.call("Network.enable", loads("{}").unwrap()).unwrap();
    b.call(
        "Network.setCacheDisabled",
        loads(r#"{"cacheDisabled":true}"#).unwrap(),
    )
    .unwrap();
    let core = site.join("assets/core.js");
    let core_js = fs::read_to_string(&core).unwrap();
    let finding = {
        let dir = site.join("runs/DEMO-003/finding");
        let first = fs::read_dir(&dir)
            .unwrap()
            .filter_map(|e| e.ok()?.file_name().into_string().ok())
            .min()
            .unwrap();
        format!("{CHILD}finding/{first}/")
    };

    // 1. The masthead of a closed page, on a phone and a wide screen.
    for width in [390, 1440] {
        viewport(&mut b, width);
        for route in [CHILD, finding.as_str()] {
            check(
                &format!(
                    "the closed page {route} at {width} px keeps a way back and the demo's note"
                ),
                masthead(&mut b, &srv, route),
            );
        }
    }
    plant(&core, &core_js, "    masthead();\n", "");
    red(
        "a closed page without its masthead",
        masthead(&mut b, &srv, CHILD),
    );
    fs::write(&core, &core_js).unwrap();

    // 2. An opened record in place.
    check(
        "an opened result comes before the closed controls and takes the focus",
        in_place(&mut b, &srv),
    );
    let opened = "    p.opened.forEach(function (a) { add(box, row(a, true)); });\n";
    let block = "    if (p.closed.length) { add(box, add.apply(null, [el('div', { 'class': 'closed-acts' })].concat(p.closed.map(function (a) { return row(a, false); })))); }\n";
    plant(
        &core,
        &core_js,
        &format!("{opened}{block}"),
        &format!("{block}{opened}"),
    );
    red(
        "opened records drawn below the closed controls",
        in_place(&mut b, &srv),
    );
    fs::write(&core, &core_js).unwrap();

    // 3. The last opening shows its record before the report.
    viewport(&mut b, 1440);
    check(
        "opening the last result shows its record with the control that opens the report",
        last_shows_record(&mut b, &srv),
    );
    plant(
        &core,
        &core_js,
        "controls(current, renderGate, '',",
        "controls(current, function () { if (shut(current)) { renderGate(); } else { transfer(); } }, '',",
    );
    red(
        "the last opening that replaces the page with the report",
        last_shows_record(&mut b, &srv),
    );
    fs::write(&core, &core_js).unwrap();

    // 4. Links into the run keep the report open; a reload closes it.
    check(
        "the evidence link and the way back keep the opened report open, and a reload closes it",
        links_keep_open(&mut b, &srv),
    );
    plant(
        &core,
        &core_js,
        "document.addEventListener('click', function (e) {",
        "document.addEventListener('planted-no-click', function (e) {",
    );
    red(
        "an evidence link that loses the opening",
        links_keep_open(&mut b, &srv),
    );
    fs::write(&core, &core_js).unwrap();

    // 5. The home page's line for the closed results.
    let home = site.join("assets/home.js");
    let home_js = fs::read_to_string(&home).unwrap();
    check(
        "the home page's line for a child's closed results says how many there are",
        home_count(&mut b, &srv),
    );
    plant(
        &home,
        &home_js,
        "el('span', { 'class': 'what' }, attentionLine(x)),",
        "el('span', { 'class': 'what' }, closedTitle(x.r, x.f) + (x.more ? ' and ' + x.more + ' more' : '')),",
    );
    red(
        "a closed line that counts one and more",
        home_count(&mut b, &srv),
    );
    fs::write(&home, &home_js).unwrap();

    // 6. Every page has the site's icon.
    let routes: Vec<String> = vec![
        "/".into(),
        CHILD.into(),
        ADULT.into(),
        finding.clone(),
        FAMILY.into(),
        format!("{ADULT}viewer/"),
    ];
    check(
        "every page links the site's icon",
        icons(&mut b, &srv, &routes),
    );
    let page = site.join("runs/DEMO-002/index.html");
    let html = fs::read_to_string(&page).unwrap();
    let link = "<link rel=\"icon\" href=\"../../assets/favicon.svg\" type=\"image/svg+xml\">\n";
    plant(&page, &html, link, "");
    red(
        "a page without the icon",
        icons(&mut b, &srv, &[ADULT.into()]),
    );
    fs::write(&page, &html).unwrap();

    // 7. No report link to a card the report leaves out.
    check(
        "an adult's page has no report link to a card the report leaves out",
        report_links(&mut b, &srv, &site),
    );
    let person = site.join("assets/person.js");
    let person_js = fs::read_to_string(&person).unwrap();
    plant(
        &person,
        &person_js,
        "    if (c.anchor) {\n",
        "    if (true) {\n",
    );
    red(
        "a report link for every card",
        report_links(&mut b, &srv, &site),
    );
    fs::write(&person, &person_js).unwrap();

    // 8. A stopped evidence link leaves no opening for a later visit.
    check(
        "a stopped evidence link leaves its page closed on a later visit",
        stopped_link(&mut b, &srv),
    );
    let guard = "      if (!handed) { window.addEventListener('beforeunload', takeBack); }\n";
    let carried = "(t.kind === 'reload' || carried === t.nonce) && ";
    assert_eq!(core_js.matches(guard).count(), 1, "anchor moved: {guard}");
    assert_eq!(
        core_js.matches(carried).count(),
        1,
        "anchor moved: {carried}"
    );
    fs::write(
        &core,
        core_js.replacen(guard, "", 1).replacen(carried, "", 1),
    )
    .unwrap();
    red(
        "a stopped link's ticket that stays for a later visit",
        stopped_link(&mut b, &srv),
    );
    fs::write(&core, &core_js).unwrap();
    check(
        "a reload of a finding page stopped before its script ran finds it closed",
        stopped_page(&mut b, &srv, false),
    );
    plant(&core, &core_js, "t.kind === arrived && ", "");
    red(
        "a link's ticket that a reload takes",
        stopped_page(&mut b, &srv, false),
    );
    fs::write(&core, &core_js).unwrap();
    check(
        "the typed address of a finding page stopped before its script ran finds it closed",
        stopped_page(&mut b, &srv, true),
    );
    plant(
        &core,
        &core_js,
        "(t.kind === 'reload' || carried === t.nonce) && ",
        "",
    );
    red(
        "a link's ticket that a typed address takes",
        stopped_page(&mut b, &srv, true),
    );
    fs::write(&core, &core_js).unwrap();
    check(
        "a stopped reload of the open report leaves the reader's reload closed",
        stopped_reload(&mut b, &srv),
    );
    plant(&core, &core_js, guard, "");
    red(
        "a stopped reload's ticket that the reader's reload takes",
        stopped_reload(&mut b, &srv),
    );
    fs::write(&core, &core_js).unwrap();
    assert!(
        b.page_errors().is_empty(),
        "page errors: {:?}",
        b.page_errors()
    );
}
