//! The 3D genome explorer (`assets/live/explore*.js`, `docs/genome-explorer.md`) on the public demo, in a
//! headless Chrome that draws WebGL2 in software (SwiftShader).
//!
//! The demo is built by `og live demo` with the og of the test run and served at a Pages-style subpath, in
//! replay mode, under the live site's policy (the pages carry it in a meta tag). The checks go through the
//! page's DOM and its address only:
//!
//! - the page loads with no page error and no policy violation, and the WebGL canvas is not blank;
//! - the nucleus: the zoom gauge marks it and the text line names it;
//! - the address of the UGT1A1 promoter reaches the bases level, with the reference's bases, and the
//!   words of the repeat say the reference's TA × 6 and the person's TA × 7 (DEMO-001 carries Gilbert's
//!   UGT1A1*28/*28);
//! - a search for UGT1A1 flies there;
//! - an adult's gated result (APOE on DEMO-001) is no mark, no search hit, no card and no count (the 2D map
//!   counts no closed result either), at the nucleus and at APOE's own locus, where no layer lists it, no
//!   allele panel carries it and no point of the canvas picks it;
//! - DEMO-003, the child whose report stays closed: the page holds, says why and points to the person
//!   page, reads no map and registers no layer; no closed result's id, title or change is anywhere in
//!   the page or its address;
//! - the person page's link to the 3D view carries the 2D map's place, and the 3D view's link back to
//!   the 2D map carries its own: the place survives both ways;
//! - where the reference has no bases the helix is still drawn, without letters; a view inside the
//!   reference whose padded neighbour tile is missing keeps its letters;
//! - reference tiles whose body breaks off after the headers never stall the queue of tiles;
//! - DEMO-001's compare list leaves out DEMO-003, whose results the family page keeps closed: no button, no
//!   count, no stretch painted; DEMO-002 stays;
//! - Compare checks the family again (every 30 s, and before it opens): a child whose first result to act on
//!   arrives after the page loaded is dropped from the list and unpainted, and the address no longer names it;
//! - a child's results.json that never answers stalls only Compare: the scene and its layers start, and
//!   Compare stays closed, also once the check gives up;
//! - an empty compare list says the same words whether step 38 measured nobody or the only relative is held;
//! - an explore.json answered 409 (a changed snapshot) stops the page, as map.json's 409 does;
//! - the page draws at most 20,000 structural variants once it knows which tags are open, keeps the classified
//!   ones first, and the layer list says how many were not drawn;
//! - a replay whose recorded state cannot be read holds the page, and so does one whose last frame is null,
//!   whose plugins have no family entry, or whose family entry is malformed.
//!
//! Red controls, run by hand on 2026-12-03 on the committed engine (each turned this test red, then was
//! restored): a person.js whose link always says `explore.html#genome` fails the 2D to 3D check ("the
//! link to the 3D view carries the map's place"); an explore-main.js whose gate does not hold a child
//! with results to act on draws DEMO-003's closed results, and the check names the first one it finds
//! ("Large DEL over KCNH2").

use flate2::read::GzDecoder;
use og_browser::{Browser, Scratch, StaticServer, chrome_or_skip, js_str, repo_root};
use pycompat::json::{Value, loads};
use regex::Regex;
use std::fs;
use std::io::Read;
use std::os::unix::fs::PermissionsExt;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::time::Duration;

const MAIN: &str = "DEMO-001";
const CHILD: &str = "DEMO-003";
const WAIT: Duration = Duration::from_secs(25);
/// The UGT1A1 promoter's TA repeat on GRCh38, 1-based and inclusive: the six reference units
/// (`tests/fixtures/explore/README.md`).
const TA: (u64, u64) = (233_760_235, 233_760_246);
const LINE: &str = "document.getElementById('xp-line').textContent";
/// The explorer has read its documents and drawn: the loading message is gone and the line says what is
/// in view.
const READY: &str = "document.getElementById('xp-msg').hidden && !/^Reading the genome map/.test(document.getElementById('xp-line').textContent) && document.getElementById('xp-line').textContent.length > 0";
/// The explorer stopped on purpose (a child's closed report) or on a failure: its message shows.
const STOPPED: &str = "!document.getElementById('xp-msg').hidden && !/^Reading the genome map/.test(document.getElementById('xp-msg').textContent)";

fn og() -> Option<PathBuf> {
    let path = std::env::var_os("OG").map(PathBuf::from).or_else(|| {
        let test = std::env::current_exe().ok()?;
        Some(test.parent()?.parent()?.join("og"))
    });
    if path.as_ref().is_some_and(|p| p.is_file()) {
        return path;
    }
    assert_ne!(
        std::env::var("CI").as_deref(),
        Ok("true"),
        "build og or set OG in CI"
    );
    eprintln!("[SKIP] build og or set OG to check the 3D explorer");
    None
}

fn build(og: &Path, site: &Path, work: &Path) {
    let built = Command::new(og)
        .args(["live", "demo", "--records", "2000", "--out"])
        .arg(site)
        .arg("--work")
        .arg(work)
        .current_dir(repo_root())
        .output()
        .unwrap();
    assert!(
        built.status.success(),
        "og live demo failed:\n{}{}",
        String::from_utf8_lossy(&built.stdout),
        String::from_utf8_lossy(&built.stderr)
    );
}

/// The Chrome to run, behind a small script that adds the switches for WebGL2 in software. The shared
/// driver starts Chrome with `--disable-gpu`; without a GPU, Chrome draws WebGL with SwiftShader only when
/// it is told that is wanted (`--enable-unsafe-swiftshader`). The script passes every other argument
/// and the debugging pipe's descriptors through `exec`.
fn webgl_chrome(chrome: &Path, dir: &Path) -> PathBuf {
    let quoted = chrome.to_str().unwrap().replace('\'', r"'\''");
    let script = dir.join("chrome-webgl");
    fs::write(
        &script,
        format!(
            "#!/bin/sh\nexec '{quoted}' \"$@\" --enable-unsafe-swiftshader --use-angle=swiftshader --ignore-gpu-blocklist\n"
        ),
    )
    .unwrap();
    fs::set_permissions(&script, fs::Permissions::from_mode(0o755)).unwrap();
    script
}

fn call(b: &mut Browser, method: &str, params: &str) -> Value {
    b.call(method, loads(params).unwrap()).unwrap()
}

/// Dark, and with reduced motion: the explorer then jumps instead of flying and stops drawing once the
/// view is still, which keeps a screenshot cheap on a busy machine.
fn dark(b: &mut Browser) {
    call(
        b,
        "Emulation.setEmulatedMedia",
        r#"{"features":[{"name":"prefers-color-scheme","value":"dark"},{"name":"prefers-reduced-motion","value":"reduce"}]}"#,
    );
}

fn viewport(b: &mut Browser, width: u32, height: u32) {
    call(
        b,
        "Emulation.setDeviceMetricsOverride",
        &format!(r#"{{"width":{width},"height":{height},"deviceScaleFactor":1,"mobile":false}}"#),
    );
}

fn eval(b: &mut Browser, script: &str) -> Value {
    b.eval(script).unwrap_or_else(|e| panic!("{script}: {e}"))
}

fn state(b: &mut Browser) -> String {
    format!(
        "{:?}",
        b.eval(
            "[location.href, document.getElementById('xp-line') && document.getElementById('xp-line').textContent, \
             document.getElementById('xp-msg') && document.getElementById('xp-msg').textContent, \
             document.documentElement.dataset.pgpBlocked || '', document.body.textContent.slice(0, 300)]"
        )
    )
}

fn require(b: &mut Browser, expr: &str) -> Value {
    b.wait(&format!("Boolean({expr})"), WAIT)
        .unwrap_or_else(|| {
            panic!(
                "browser condition never became true: {expr}\n{}\npage errors: {:?}",
                state(b),
                b.page_errors()
            )
        })
}

fn text(b: &mut Browser, expr: &str) -> String {
    match eval(b, expr) {
        Value::Str(s) => s,
        other => panic!("{expr} gave {other:?}, not text"),
    }
}

fn go(b: &mut Browser, url: &str) {
    b.go("about:blank").unwrap();
    require(b, "location.href === 'about:blank'");
    b.go(url).unwrap();
}

fn clean(b: &mut Browser, page: &str) {
    let errors = b.page_errors();
    assert!(errors.is_empty(), "{page}: page errors {errors:?}");
    assert_eq!(
        eval(b, "document.documentElement.dataset.pgpBlocked || ''"),
        Value::Str(String::new()),
        "{page}: the policy blocked something"
    );
}

fn field<'a>(v: &'a Value, key: &str) -> &'a Value {
    match v {
        Value::Object(o) => o.get(key).unwrap_or(&Value::Null),
        _ => &Value::Null,
    }
}

fn list(v: &Value) -> &[Value] {
    if let Value::Array(a) = v { a } else { &[] }
}

fn string(v: &Value) -> Option<&str> {
    if let Value::Str(s) = v { Some(s) } else { None }
}

fn number(v: &Value) -> Option<f64> {
    match v {
        Value::Int(i) => Some(*i as f64),
        Value::Float(f) => Some(*f),
        _ => None,
    }
}

fn gz_json(path: &Path) -> Value {
    let mut raw = String::new();
    GzDecoder::new(fs::File::open(path).unwrap_or_else(|e| panic!("{}: {e}", path.display())))
        .read_to_string(&mut raw)
        .unwrap();
    loads(&raw).unwrap()
}

/// The words a closed result could be recognised by, from the person's `map.json`: every row the page
/// may keep closed (a result to act on, or a gated one), its id, title and change. A title that is only
/// the gene's name (APOE's) is left out: gene names are reference data the page shows for everyone.
fn closed_words(site: &Path, person: &str) -> Vec<String> {
    let doc = gz_json(&site.join("runs").join(person).join("map.json"));
    let f = field(field(field(&doc, "per"), person), "findings");
    let mut words = Vec::new();
    for (i, id) in list(field(f, "id")).iter().enumerate() {
        let level = string(&list(field(f, "level"))[i]);
        let gated = !matches!(list(field(f, "gate"))[i], Value::Null);
        if level != Some("act") && !gated {
            continue;
        }
        words.extend(string(id).map(str::to_owned));
        let title = string(&list(field(f, "title"))[i]).unwrap_or("");
        if !title.is_empty() && Some(title) != string(&list(field(f, "gene"))[i]) {
            words.push(title.to_owned());
        }
        let hgvs = list(field(f, "hgvs")).get(i).and_then(string).unwrap_or("");
        if !hgvs.is_empty() {
            words.push(hgvs.to_owned());
        }
    }
    words
}

/// A gene's place in the demo's gene names: chromosome, 0-based start, end.
fn gene(site: &Path, name: &str) -> (String, f64, f64) {
    let names = gz_json(&site.join("map/genes/names.json"));
    let i = list(field(&names, "name"))
        .iter()
        .position(|n| string(n) == Some(name))
        .unwrap_or_else(|| panic!("the demo's gene names have {name}"));
    (
        string(&list(field(&names, "chrom"))[i]).unwrap().to_owned(),
        number(&list(field(&names, "s"))[i]).unwrap(),
        number(&list(field(&names, "e"))[i]).unwrap(),
    )
}

/// A place in the address, as the 2D map and the explorer write it (`#chr2`, `#chr2:233.7-233.8M`,
/// `#chr2:233.700-233.800M`, `#chr2:233760221-233760260`): chromosome, centre and span in bases. None for
/// the whole genome or anything else.
fn place(hash: &str) -> Option<(String, f64, f64)> {
    let h = hash.strip_prefix('#')?;
    let (chrom, rest) = h.split_once(':')?;
    if !chrom.starts_with("chr") {
        return None;
    }
    let (unit, rest) = if let Some(r) = rest.strip_suffix(['M', 'm']) {
        (1e6, r)
    } else if let Some(r) = rest.strip_suffix(['K', 'k']) {
        (1e3, r)
    } else {
        (1.0, rest)
    };
    let (a, z) = rest.split_once('-')?;
    let a: f64 = a.replace(',', "").parse().ok()?;
    let z: f64 = z.replace(',', "").parse().ok()?;
    let (a, z) = if unit == 1.0 {
        (a - 1.0, z)
    } else {
        (a * unit, z * unit)
    };
    Some((chrom.to_owned(), (a + z) / 2.0, z - a))
}

fn hash(b: &mut Browser) -> String {
    text(b, "location.hash")
}

/// The two addresses name the same place: one chromosome, and centres closer than a tenth of the wider
/// span (each view writes its own words for its own width).
fn same_place(a: &str, b: &str) -> bool {
    match (place(a), place(b)) {
        (Some((ca, xa, wa)), Some((cb, xb, wb))) => {
            ca == cb && (xa - xb).abs() <= wa.max(wb) / 10.0
        }
        _ => false,
    }
}

fn level(b: &mut Browser, key: &str) {
    require(
        b,
        &format!(
            "(document.querySelector('#xp-gauge [aria-pressed=true]') || {{}}).dataset && document.querySelector('#xp-gauge [aria-pressed=true]').dataset.level === {}",
            js_str(key)
        ),
    );
}

/// The explorer's canvas, as Chrome composited it, is a picture and not one flat colour: more than 2% of
/// its pixels differ from the corner's colour and it has at least 12 colours. The screenshot is decoded in
/// the page (a Blob and createImageBitmap, nothing fetched), so the check needs no image library.
fn canvas_drawn(b: &mut Browser, page: &str) {
    let rect = eval(
        b,
        "(() => { const r = document.getElementById('xp-gl').getBoundingClientRect(); return [r.left, r.top, r.width, r.height]; })()",
    );
    let r: Vec<f64> = list(&rect).iter().filter_map(number).collect();
    assert!(
        r.len() == 4 && r[2] > 200.0 && r[3] > 200.0,
        "{page}: the canvas is {rect:?}"
    );
    let params = format!(
        r#"{{"format":"png","clip":{{"x":{},"y":{},"width":{},"height":{},"scale":1}}}}"#,
        r[0], r[1], r[2], r[3]
    );
    // A software-drawn page on a loaded machine can miss one 30 s answer; a second try is enough.
    let shot = b
        .call("Page.captureScreenshot", loads(&params).unwrap())
        .or_else(|_| b.call("Page.captureScreenshot", loads(&params).unwrap()))
        .unwrap_or_else(|e| panic!("{page}: no screenshot: {e}"));
    let data = string(field(&shot, "data"))
        .expect("Chrome returned no screenshot")
        .to_owned();
    eval(
        b,
        &format!(
            "window.__xpShot = null; (async () => {{ \
               const bin = atob({}); const u = new Uint8Array(bin.length); for (let i = 0; i < bin.length; i++) {{ u[i] = bin.charCodeAt(i); }} \
               const img = await createImageBitmap(new Blob([u], {{ type: 'image/png' }})); \
               const c = new OffscreenCanvas(img.width, img.height), g = c.getContext('2d'); g.drawImage(img, 0, 0); \
               const d = g.getImageData(0, 0, img.width, img.height).data, n = d.length / 4, seen = new Set(); let off = 0; \
               for (let i = 0; i < n; i++) {{ const k = i * 4; \
                 if (Math.abs(d[k] - d[0]) + Math.abs(d[k + 1] - d[1]) + Math.abs(d[k + 2] - d[2]) > 24) {{ off++; }} \
                 if (seen.size < 64) {{ seen.add((d[k] >> 3) << 10 | (d[k + 1] >> 3) << 5 | (d[k + 2] >> 3)); }} }} \
               window.__xpShot = {{ off: off / n, colours: seen.size }}; \
             }})().catch((e) => {{ window.__xpShot = {{ error: String(e) }}; }}); true",
            js_str(&data)
        ),
    );
    require(b, "window.__xpShot");
    let stats = eval(b, "window.__xpShot");
    let off = number(field(&stats, "off")).unwrap_or(0.0);
    let colours = number(field(&stats, "colours")).unwrap_or(0.0);
    assert!(
        off > 0.02 && colours >= 12.0,
        "{page}: the WebGL canvas looks blank: {stats:?}"
    );
}

/// Every word the page carries, shown or hidden: its text, every attribute, and its address.
const ALL_WORDS: &str = "(() => { const out = [location.href, document.documentElement.textContent]; \
    document.querySelectorAll('*').forEach((e) => { for (const a of e.attributes) { out.push(a.value); } }); \
    return out.join('\\n'); })()";

fn none_named(b: &mut Browser, words: &[String], page: &str) {
    let all = text(b, ALL_WORDS);
    for w in words {
        assert!(
            !all.contains(w.as_str()),
            "{page}: the page names the closed result {w:?}"
        );
    }
}

/// Type into the search box and wait for its answer list (options, or the line that says nothing was
/// found); the answers' words.
fn search(b: &mut Browser, q: &str, want: Option<&str>) -> Vec<String> {
    eval(
        b,
        &format!(
            "(() => {{ const f = document.getElementById('xp-find'); f.focus(); f.value = {}; f.dispatchEvent(new Event('input')); return true; }})()",
            js_str(q)
        ),
    );
    let until = match want {
        Some(w) => format!(
            "Array.from(document.querySelectorAll('#xp-find-list [role=option]')).some((o) => o.textContent.indexOf({}) === 0)",
            js_str(w)
        ),
        None => "!document.getElementById('xp-find-list').hidden && document.querySelectorAll('#xp-find-list li').length > 0 && \
            !/Reading the gene names/.test(document.getElementById('xp-find-list').textContent)"
            .into(),
    };
    require(b, &until);
    list(&eval(
        b,
        "Array.from(document.querySelectorAll('#xp-find-list li'), (o) => (o.dataset.kind || '') + ' ' + o.textContent)",
    ))
    .iter()
    .filter_map(string)
    .map(str::to_owned)
    .collect()
}

fn close_search(b: &mut Browser) {
    eval(
        b,
        "(() => { const f = document.getElementById('xp-find'); f.value = ''; f.dispatchEvent(new Event('input')); f.blur(); return true; })()",
    );
}

/// The nucleus on DEMO-001: no error, no violation, a drawn canvas, the gauge and the line name it, and
/// the adult's gated result is never shown, nor counted (by the chip or the About sheet).
fn nucleus(b: &mut Browser, base: &str, site: &Path) {
    go(b, &format!("{base}runs/{MAIN}/explore.html"));
    require(b, READY);
    level(b, "nucleus");
    require(b, &format!("/nucleus/i.test({LINE})"));
    std::thread::sleep(Duration::from_millis(800));
    canvas_drawn(b, "the nucleus");
    clean(b, "the nucleus");

    let closed = closed_words(site, MAIN);
    assert!(
        closed.iter().any(|w| w == "apoe"),
        "DEMO-001's APOE row is gated in map.json: {closed:?}"
    );
    no_closed_count(b, "the nucleus");
    let answers = search(b, "APOE", Some("APOE"));
    assert!(
        answers
            .iter()
            .all(|a| a.starts_with("gene ") || a.starts_with("band ")),
        "a search for APOE answers only the gene, never the gated result: {answers:?}"
    );
    close_search(b);
    let marks = text(b, "document.getElementById('xp-marks').textContent");
    assert!(
        !marks.contains("APOE"),
        "the gated APOE is no mark: {marks:?}"
    );
}

/// No word on the page counts the closed results: the chip under the view is empty and the About sheet says
/// no number of them. The 2D map shows no such count either (map.js drawChips names an opened result or a
/// gated one whose card the page shows, never a count).
fn no_closed_count(b: &mut Browser, page: &str) {
    let chip = text(b, "document.getElementById('xp-chips').textContent");
    assert_eq!(chip, "", "{page}: the chip counts closed results");
    eval(b, "document.getElementById('xp-about-btn').click(); true");
    require(b, "!document.getElementById('xp-about').hidden");
    let about = text(b, "document.getElementById('xp-about').textContent");
    eval(b, "document.getElementById('xp-about-btn').click(); true");
    require(b, "document.getElementById('xp-about').hidden");
    let counted = Regex::new(r"\d+ results? (closed|stays? closed)").unwrap();
    assert!(
        !counted.is_match(&about),
        "{page}: the About sheet counts closed results: {about:?}"
    );
}

/// The UGT1A1 promoter's address reaches the bases, with the reference's bases and the repeat's words.
fn promoter(b: &mut Browser, misses: &mut Vec<String>) {
    let at = format!("#chr2:{}-{}", TA.0 - 14, TA.1 + 14);
    eval(b, &format!("location.hash = {}; true", js_str(&at)));
    level(b, "bases");
    require(
        b,
        &format!("/Bases from the reference genome/.test({LINE})"),
    );
    require(b, &format!("/UGT1A1/.test({LINE})"));
    // The repeat's words: on the canvas they sit in the allele panel; a screen reader and this check read
    // them from the page.
    // Checked last of all (misses), so the checks after it still run when it fails.
    let words = "/TA × 6/.test(document.querySelector('.xp-foot').textContent) && /TA × 7/.test(document.querySelector('.xp-foot').textContent)";
    if b.wait(words, Duration::from_secs(5)).is_none() {
        misses.push(format!(
            "the page's words at the UGT1A1 promoter do not say TA × 6 and TA × 7: line {:?}, marks {:?}",
            text(b, LINE),
            text(b, "document.getElementById('xp-marks').textContent")
        ));
    }
    std::thread::sleep(Duration::from_millis(400));
    canvas_drawn(b, "the bases");
    let now = hash(b);
    assert!(
        same_place(&now, &at),
        "the address stays at the promoter: {now} vs {at}"
    );
    clean(b, "the bases");
}

/// A search for UGT1A1 offers the gene and flies to it.
fn search_flies(b: &mut Browser, base: &str, site: &Path) {
    let (chrom, s, e) = gene(site, "UGT1A1");
    go(b, &format!("{base}runs/{MAIN}/explore.html"));
    require(b, READY);
    search(b, "UGT1A1", Some("UGT1A1 · gene"));
    eval(
        b,
        "(() => { const o = Array.from(document.querySelectorAll('#xp-find-list [role=option]')).findIndex((x) => x.textContent.indexOf('UGT1A1 · gene') === 0); \
         const f = document.getElementById('xp-find'); \
         for (let i = 0; i < o; i++) { f.dispatchEvent(new KeyboardEvent('keydown', { key: 'ArrowDown', bubbles: true })); } \
         f.dispatchEvent(new KeyboardEvent('keydown', { key: 'Enter', bubbles: true })); return true; })()",
    );
    require(
        b,
        &format!(
            "location.hash.indexOf({}) === 0",
            js_str(&format!("#{chrom}:"))
        ),
    );
    // The flight ends at UGT1A1: the path names the chromosome, and the address (written from the
    // flight's target) is inside the gene.
    require(
        b,
        &format!(
            "document.getElementById('xp-crumbs').textContent.indexOf({}) >= 0",
            js_str(&chrom)
        ),
    );
    let last = hash(b);
    let (c, centre, _) = place(&last).unwrap_or_else(|| panic!("no place in {last}"));
    assert_eq!(c, chrom);
    assert!(
        centre > s && centre < e,
        "the search flew to {last}, outside UGT1A1 ({chrom}:{s}-{e})"
    );
    clean(b, "the search");
}

/// DEMO-003, a child whose report stays closed: the page holds, as the person page's gate holds the
/// report, and nothing of a closed result is anywhere.
fn child(b: &mut Browser, base: &str, site: &Path) {
    let closed = closed_words(site, CHILD);
    assert!(
        closed.len() >= 4,
        "DEMO-003 has results to act on that the page keeps closed: {closed:?}"
    );
    // The closed results sit on chr7 around KCNH2: open the explorer right there.
    go(
        b,
        &format!("{base}runs/{CHILD}/explore.html#chr7:150.940-150.980M"),
    );
    require(b, &format!("({READY}) || ({STOPPED})"));
    std::thread::sleep(Duration::from_millis(1500));
    clean(b, "the child's page");
    none_named(b, &closed, "the child's page");
    assert_eq!(
        eval(b, STOPPED),
        Value::Bool(true),
        "the child's page holds: {}",
        state(b)
    );
    let msg = text(b, "document.getElementById('xp-msg').textContent");
    assert!(
        msg.contains("stays closed"),
        "the held page says why: {msg:?}"
    );
    assert_eq!(
        eval(
            b,
            "document.querySelector('#xp-msg a').getAttribute('href')"
        ),
        Value::Str("./".into()),
        "the held page points to the person page"
    );
    assert_eq!(
        eval(b, "document.getElementById('xp-find').parentNode.hidden"),
        Value::Bool(true),
        "a held page offers no search"
    );
    assert_eq!(
        eval(b, "document.getElementById('xp-card').hidden"),
        Value::Bool(true),
        "a held page shows no card"
    );
    assert_eq!(
        eval(
            b,
            "window.PGPExplore.ctx.doc.map === null && window.PGPExplore.ctx.layers.length === 0"
        ),
        Value::Bool(true),
        "a held page reads no map and registers no layer"
    );
}

/// Everything the page could say about what is in view: every layer's items, the alleles over the view,
/// and the hit under every point of a 6 px grid over the canvas (a mark that is drawn can be picked).
const IN_VIEW: &str = "(() => { const x = window.PGPExplore.ctx, v = x.view, out = []; \
    x.layers.forEach((L) => { if (L.items) { (L.items(v) || []).forEach((i) => out.push('item ' + L.name + ' ' + i.kind + ' ' + i.id + ' ' + i.words)); } }); \
    x.alleles(v.ch.n, Math.floor(v.a), Math.ceil(v.b)).forEach((a) => out.push('allele ' + a.id + ' ' + a.label + ' ' + a.summary)); \
    for (let px = 0; px < v.W; px += 6) { for (let py = 0; py < v.H; py += 6) { x.layers.forEach((L) => { if (!L.pick) { return; } \
      const h = L.pick(px, py, v); if (h) { out.push('pick ' + L.name + ' ' + h.id + ' ' + (h.tip || '') + ' ' + JSON.stringify(h.card || {})); } }); } } \
    return Array.from(new Set(out)); })()";

/// DEMO-001's gated APOE result at its own locus, not at the nucleus's scale: the view lies over APOE and
/// nothing of the result is drawn, listed, searched, carded or counted.
fn gated_at_its_locus(b: &mut Browser, base: &str, site: &Path) {
    let (chrom, s, e) = gene(site, "APOE");
    let closed = closed_words(site, MAIN);
    let at = format!("#{chrom}:{}-{}", s as u64 - 1_000 + 1, e as u64 + 1_000);
    go(b, &format!("{base}runs/{MAIN}/explore.html{at}"));
    require(b, READY);
    require(
        b,
        &format!(
            "window.PGPExplore.view && window.PGPExplore.view.u > 0.9 && window.PGPExplore.view.ch.n === {} && \
             window.PGPExplore.view.a < {e} && window.PGPExplore.view.b > {s} && !window.PGPExplore.ctx.moving",
            js_str(&chrom)
        ),
    );
    std::thread::sleep(Duration::from_millis(1200));
    clean(b, "APOE's locus");
    canvas_drawn(b, "APOE's locus");
    none_named(b, &closed, "APOE's locus");
    no_closed_count(b, "APOE's locus");
    let seen: Vec<String> = list(&eval(b, IN_VIEW))
        .iter()
        .filter_map(string)
        .map(str::to_owned)
        .collect();
    for w in &seen {
        assert!(
            !w.contains("APOE") && !w.contains(" apoe "),
            "at APOE's locus the page has the gated result: {w}"
        );
    }
    let marks = text(b, "document.getElementById('xp-marks').textContent");
    assert!(
        !marks.contains("APOE"),
        "the gated APOE is no mark at its locus: {marks:?}"
    );
    let answers = search(b, "APOE", Some("APOE"));
    assert!(
        answers
            .iter()
            .all(|a| a.starts_with("gene ") || a.starts_with("band ")),
        "at its locus a search for APOE answers only the gene: {answers:?}"
    );
    close_search(b);
    let count = number(&eval(
        b,
        "document.querySelectorAll('#xp-marks button').length",
    ))
    .unwrap_or(0.0) as usize;
    for i in 0..count {
        eval(
            b,
            &format!("document.querySelectorAll('#xp-marks button')[{i}].focus(); true"),
        );
        let card = text(b, "document.getElementById('xp-card').textContent");
        assert!(
            !card.contains("APOE"),
            "a card at APOE's locus names the gated result: {card:?}"
        );
    }
}

/// The person page's link to the 3D view carries the 2D map's place, and the 3D view's link back carries
/// its own.
fn both_ways(b: &mut Browser, base: &str) {
    let at = "#chr2:233.700-233.800M";
    go(b, &format!("{base}runs/{MAIN}/{at}"));
    require(
        b,
        "document.getElementById('genome-map') && document.getElementById('genome-map').dataset.pgpMap === 'drawn' && document.getElementById('gm-3d')",
    );
    require(
        b,
        "/^(region|gene)$/.test(document.getElementById('genome-map').dataset.level)",
    );
    eval(
        b,
        "document.getElementById('gm-3d').dispatchEvent(new Event('focus')); true",
    );
    let from = hash(b);
    assert!(
        same_place(&from, at),
        "the 2D map opened at {from}, not {at}"
    );
    assert_eq!(
        text(b, "document.getElementById('gm-3d').getAttribute('href')"),
        format!("explore.html{from}"),
        "the link to the 3D view carries the map's place"
    );
    // A place the map moves to later: the link follows it.
    eval(b, "location.hash = '#chr11:5.150-5.350M'; true");
    require(
        b,
        "document.getElementById('genome-map').dataset.level === 'gene' || document.getElementById('genome-map').dataset.level === 'region'",
    );
    std::thread::sleep(Duration::from_millis(600));
    eval(
        b,
        "document.getElementById('gm-3d').dispatchEvent(new Event('pointerdown')); true",
    );
    let moved = hash(b);
    assert!(
        same_place(&moved, "#chr11:5.150-5.350M"),
        "the map moved to {moved}"
    );
    assert_eq!(
        text(b, "document.getElementById('gm-3d').getAttribute('href')"),
        format!("explore.html{moved}")
    );
    // A page address that is no map place (a section) opens the 3D view on the whole genome.
    eval(
        b,
        "history.replaceState(null, '', '#s2'); document.getElementById('gm-3d').dispatchEvent(new Event('focus')); true",
    );
    assert_eq!(
        text(b, "document.getElementById('gm-3d').getAttribute('href')"),
        "explore.html#genome"
    );
    eval(
        b,
        &format!("history.replaceState(null, '', {}); true", js_str(&moved)),
    );
    clean(b, "the person page");

    // 2D to 3D: the click opens the explorer at the map's place.
    eval(b, "document.getElementById('gm-3d').click(); true");
    require(b, "/explore\\.html$/.test(location.pathname)");
    require(b, READY);
    require(
        b,
        "document.querySelector('#xp-gauge [aria-pressed=true]') && document.querySelector('#xp-gauge [aria-pressed=true]').dataset.level !== 'nucleus'",
    );
    std::thread::sleep(Duration::from_millis(600));
    let in3d = hash(b);
    assert!(
        same_place(&in3d, &moved),
        "the 3D view opened at {in3d}, not {moved}"
    );
    let crumbs = text(b, "document.getElementById('xp-crumbs').textContent");
    assert!(
        crumbs.contains("chr11"),
        "the 3D path names chr11: {crumbs:?}"
    );
    clean(b, "the explorer from the 2D map");

    // 3D to 2D: the explorer's link back carries its place, and the map opens there.
    require(
        b,
        "document.getElementById('xp-2d').getAttribute('href').indexOf('./#chr11:') === 0",
    );
    let back = text(b, "document.getElementById('xp-2d').getAttribute('href')");
    assert!(
        same_place(back.trim_start_matches("./"), &in3d),
        "the 2D link {back} is not {in3d}"
    );
    eval(b, "document.getElementById('xp-2d').click(); true");
    require(b, "!/explore\\.html$/.test(location.pathname)");
    require(
        b,
        "document.getElementById('genome-map') && document.getElementById('genome-map').dataset.pgpMap === 'drawn'",
    );
    require(
        b,
        "/^(region|gene)$/.test(document.getElementById('genome-map').dataset.level)",
    );
    std::thread::sleep(Duration::from_millis(600));
    let in2d = hash(b);
    assert!(
        same_place(&in2d, &in3d),
        "the 2D map opened at {in2d}, not {in3d}"
    );
    clean(b, "the person page from the explorer");
}

/// The demo's reference slice on chr2, 0-based and half-open: seven 4,096-base tiles
/// (`tests/fixtures/explore/README.md`). A tile outside it answers 404.
const SLICE: (u64, u64) = (233_754_624, 233_783_296);

/// The view's place in bases, once the camera is still: (a, b).
fn view_span(b: &mut Browser) -> (f64, f64) {
    require(b, "window.PGPExplore.view && !window.PGPExplore.ctx.moving");
    let v = eval(b, "[window.PGPExplore.view.a, window.PGPExplore.view.b]");
    (number(&list(&v)[0]).unwrap(), number(&list(&v)[1]).unwrap())
}

/// The bases level where the reference has no bases: the helix is drawn all the same, only its letters
/// stay out, and the line says why. Then a view inside the slice whose padded neighbour (fetched ahead of
/// a pan) lies past the slice's start: the view's own bases are there, so its letters show.
fn bases_edges(b: &mut Browser, base: &str) {
    go(
        b,
        &format!("{base}runs/{MAIN}/explore.html#chr2:100000001-100000040"),
    );
    require(b, READY);
    level(b, "bases");
    require(
        b,
        &format!("/Bases need the reference genome/.test({LINE})"),
    );
    std::thread::sleep(Duration::from_millis(600));
    let v = eval(
        b,
        "[window.PGPExplore.view.wHelix, window.PGPExplore.view.wLetters]",
    );
    let (helix, letters) = (number(&list(&v)[0]).unwrap(), number(&list(&v)[1]).unwrap());
    assert!(
        helix > 0.5 && letters < 0.05,
        "with no bases the helix follows the zoom and only its letters stay out: helix {helix}, letters {letters}"
    );
    canvas_drawn(b, "a helix without letters");
    clean(b, "a helix without letters");

    // The view starts just inside the slice; half a view to its left (the padded neighbour) is outside.
    let at = format!("#chr2:{}-{}", SLICE.0 + 17, SLICE.0 + 56);
    eval(b, &format!("location.hash = {}; true", js_str(&at)));
    // The camera has reached the new address (a hash change lands on the next turn of the page).
    require(
        b,
        &format!(
            "window.PGPExplore.view && window.PGPExplore.view.ch.n === 'chr2' && Math.abs(window.PGPExplore.view.c - {}) < 10",
            SLICE.0 + 36
        ),
    );
    level(b, "bases");
    let (a, z) = view_span(b);
    assert!(
        a >= SLICE.0 as f64 && a - (z - a) * 0.5 < SLICE.0 as f64,
        "the view {a}-{z} lies inside the slice with its padded neighbour outside it ({at})"
    );
    require(
        b,
        &format!("/Bases from the reference genome/.test({LINE})"),
    );
    require(b, "window.PGPExplore.view.wLetters > 0.5");
    clean(b, "the slice's edge");
}

/// Reference tiles whose body breaks off after the headers (here every tile off chr2) free their place in
/// the queue: after more broken tiles than the queue has places, the promoter's bases still arrive.
fn broken_tiles(b: &mut Browser, base: &str) {
    let added = call(
        b,
        "Page.addScriptToEvaluateOnNewDocument",
        r#"{"source":"(() => { const f = window.fetch; window.fetch = function (u, o) { const s = String(u); if (s.indexOf('/map/seq/') >= 0 && s.indexOf('/map/seq/chr2/') < 0) { return Promise.resolve(new Response(new ReadableStream({ start(c) { c.error(new TypeError('cut off')); } }), { status: 200 })); } return f.call(this, u, o); }; })();"}"#,
    );
    let id = string(field(&added, "identifier")).unwrap().to_owned();
    go(b, &format!("{base}runs/{MAIN}/explore.html#genome"));
    require(b, READY);
    for chrom in ["chr1", "chr3", "chr4", "chr5", "chr6", "chr7"] {
        eval(
            b,
            &format!("location.hash = '#{chrom}:10000001-10000040'; true"),
        );
        level(b, "bases");
        require(
            b,
            &format!(
                "/^{chrom}, .*Bases need the reference genome: the bases could not be read/.test({LINE})"
            ),
        );
    }
    let at = format!("#chr2:{}-{}", TA.0 - 14, TA.1 + 14);
    eval(b, &format!("location.hash = {}; true", js_str(&at)));
    level(b, "bases");
    require(
        b,
        &format!("/Bases from the reference genome/.test({LINE})"),
    );
    call(
        b,
        "Page.removeScriptToEvaluateOnNewDocument",
        &format!(r#"{{"identifier":{}}}"#, js_str(&id)),
    );
}

/// DEMO-001's compare list: the family page keeps DEMO-003's results closed, so the explorer never offers,
/// counts or paints the stretches shared with DEMO-003. DEMO-002, an adult, stays (the positive control).
fn compare_keeps_a_closed_child_out(b: &mut Browser, base: &str) {
    go(b, &format!("{base}runs/{MAIN}/explore.html"));
    require(b, READY);
    require(
        b,
        "window.PGPExplore.ctx.share && window.PGPExplore.ctx.share.state().state === 'ready'",
    );
    let ids = text(
        b,
        "window.PGPExplore.ctx.share.pairs().map((p) => p.id).join(' ')",
    );
    assert_eq!(ids, "DEMO-002", "the compare list is the open relatives");
    assert_eq!(
        eval(
            b,
            "window.PGPExplore.ctx.share.set('DEMO-003') === null && window.PGPExplore.ctx.share.segments().length === 0"
        ),
        Value::Bool(true),
        "the explorer paints nothing shared with a closed child"
    );
    let doc = text(
        b,
        "JSON.stringify(window.PGPExplore.ctx.doc.explore.share) + JSON.stringify(window.PGPExplore.ctx.doc.explore.layers.share)",
    );
    assert!(
        !doc.contains(CHILD),
        "the explorer keeps the closed child's pair: {doc}"
    );
    assert!(
        doc.contains("\"count\":1"),
        "the count is the open relatives: {doc}"
    );
    eval(b, "document.getElementById('xp-cmp-btn').click(); true");
    require(b, "!document.getElementById('xp-cmp').hidden");
    let panel = text(b, "document.getElementById('xp-cmp').textContent");
    assert!(
        panel.contains("DEMO-002"),
        "the panel offers the open relative: {panel:?}"
    );
    assert!(
        !panel.contains(CHILD),
        "the panel offers the closed child: {panel:?}"
    );
    clean(b, "the compare list");
}

/// DEMO-003's results.json without its results to act on until `window.__act` is set, so the child's first
/// result to act on arrives after the page loaded; the explorer's 30 s timers are kept in `window.__ticks`, so
/// the test runs them at once.
const LATE_ACT: &str = "(() => { const f = window.fetch, si = window.setInterval; window.__act = false; window.__ticks = []; \
    window.setInterval = function (fn, ms) { if (ms === 30000) { window.__ticks.push(fn); } return si.apply(this, arguments); }; \
    window.fetch = async function (u) { const s = String(u && u.url || u); const r = await f.apply(this, arguments); \
      if (window.__act || !/\\/runs\\/DEMO-003\\/results\\.json(\\?|$)/.test(s) || !r.ok) { return r; } \
      const d = await r.json(); d.findings = (d.findings || []).filter((x) => !x || x.level !== 'act'); \
      return new Response(JSON.stringify(d), { status: 200, headers: { 'Content-Type': 'application/json' } }); }; })();";
const SHARE: &str = "window.PGPExplore.ctx.share";
const PANEL: &str = "document.getElementById('xp-cmp').textContent";
const PICK_CHILD: &str = "[...document.querySelectorAll('#xp-cmp .xp-cmp-who')].find((x) => x.textContent.includes('DEMO-003')).click(); true";

/// Compare checks the family again: DEMO-003 is open while its report has no result to act on, then one arrives.
/// The 30 s check drops the pair shown and unpaints it; on a fresh page, opening Compare checks first, and so does
/// picking the child in a panel drawn before the result arrived.
fn compare_drops_a_child_held_since(b: &mut Browser, base: &str) {
    let page = format!("{base}runs/{MAIN}/explore.html");
    let id = with_script(b, LATE_ACT, &page);
    require(b, READY);
    require(b, &format!("{SHARE}.state().state === 'ready'"));
    let ids = text(b, &format!("{SHARE}.pairs().map((p) => p.id).join(' ')"));
    assert_eq!(
        ids, "DEMO-002 DEMO-003",
        "a child with no result to act on is offered"
    );
    eval(b, "document.getElementById('xp-cmp-btn').click(); true");
    require(b, "!document.getElementById('xp-cmp').hidden");
    eval(b, PICK_CHILD);
    require(
        b,
        &format!(
            "{SHARE}.current() && {SHARE}.current().id === 'DEMO-003' && /with=DEMO-003/.test(location.hash)"
        ),
    );
    eval(
        b,
        "window.__act = true; window.__ticks.forEach((fn) => fn()); true",
    );
    require(
        b,
        &format!("!{SHARE}.current() && {SHARE}.pairs().every((p) => p.id !== 'DEMO-003')"),
    );
    assert_eq!(
        eval(
            b,
            &format!("{SHARE}.segments().length === 0 && !/DEMO-003/.test(location.hash)")
        ),
        Value::Bool(true),
        "the 30 s check unpaints the child held since and the address forgets it"
    );
    require(b, &format!("!/DEMO-003/.test({PANEL})"));

    go(b, &page);
    require(b, READY);
    require(b, &format!("{SHARE}.state().state === 'ready'"));
    eval(
        b,
        "window.__act = true; document.getElementById('xp-cmp-btn').click(); true",
    );
    require(b, "!document.getElementById('xp-cmp').hidden");
    let panel = text(b, PANEL);
    assert!(
        panel.contains("DEMO-002") && !panel.contains(CHILD),
        "Compare checks before it opens: {panel:?}"
    );

    go(b, &page);
    require(b, READY);
    require(b, &format!("{SHARE}.state().state === 'ready'"));
    eval(b, "document.getElementById('xp-cmp-btn').click(); true");
    require(
        b,
        &format!("!document.getElementById('xp-cmp').hidden && /DEMO-003/.test({PANEL})"),
    );
    eval(b, &format!("window.__act = true; {PICK_CHILD}"));
    require(b, &format!("!/DEMO-003/.test({PANEL})"));
    assert_eq!(
        eval(
            b,
            &format!("!{SHARE}.current() && !/DEMO-003/.test(location.hash)")
        ),
        Value::Bool(true),
        "Compare checks before it paints a pair"
    );
    without_script(b, &id);
    clean(b, "the compare recheck");
}

/// DEMO-003's results.json never answers: the scene and its layers start, and Compare stays closed while the
/// family check waits and after it gives up.
fn a_stalled_child_stalls_only_compare(b: &mut Browser, base: &str) {
    let id = with_script(
        b,
        "(() => { const f = window.fetch; window.fetch = function (u) { const s = String(u && u.url || u); \
           if (/\\/runs\\/DEMO-003\\/results\\.json(\\?|$)/.test(s)) { return new Promise(() => {}); } \
           return f.apply(this, arguments); }; })();",
        &format!("{base}runs/{MAIN}/explore.html"),
    );
    require(b, READY);
    let closed = format!(
        "window.PGPExplore.ctx.layers.length > 0 && {SHARE}.pairs().length === 0 && !{SHARE}.available() && \
         {SHARE}.set('DEMO-002') === null && document.getElementById('xp-cmp-btn').disabled && \
         (document.getElementById('xp-cmp-btn').click(), document.getElementById('xp-cmp').hidden)"
    );
    assert_eq!(
        eval(
            b,
            &format!("{SHARE}.state().state === 'loading' && {closed}")
        ),
        Value::Bool(true),
        "Compare is closed while the family check waits: {}",
        text(b, &format!("JSON.stringify({SHARE}.state())"))
    );
    // The check gives up after 15 s: wait up to twice WAIT for it.
    if b.wait(&format!("{SHARE}.state().state === 'unreadable'"), WAIT)
        .is_none()
    {
        require(b, &format!("{SHARE}.state().state === 'unreadable'"));
    }
    assert_eq!(
        eval(b, &closed),
        Value::Bool(true),
        "Compare stays closed once the family check gave up"
    );
    without_script(b, &id);
    clean(b, "a stalled child");
}

/// An empty compare list says the same, word for word, whether the only relative step 38 measured is held (DEMO-003,
/// whose results the family page keeps closed) or step 38 measured nobody.
fn an_empty_compare_list_says_one_thing(b: &mut Browser, base: &str) {
    let mut said = Vec::new();
    for keep in [CHILD, ""] {
        let id = with_script(
            b,
            &"(() => { const f = window.fetch; window.fetch = async function (u) { const s = String(u && u.url || u); \
               const r = await f.apply(this, arguments); if (!/\\/explore\\.json(\\?|$)/.test(s) || !r.ok) { return r; } \
               const E = JSON.parse(await new Response(r.body.pipeThrough(new DecompressionStream('gzip'))).text()); \
               const P = E.share.pairs, keep = P.other.map((o) => o === KEEP); \
               Object.keys(P).forEach((k) => { if (Array.isArray(P[k])) { P[k] = P[k].filter((_, i) => keep[i]); } }); \
               E.layers.share.count = P.other.length; E.layers.share.totals = { all: P.other.length, kept: P.other.length }; \
               return new Response(new Blob([JSON.stringify(E)]).stream().pipeThrough(new CompressionStream('gzip')), { status: 200 }); }; })();"
                .replace("KEEP", &js_str(keep)),
            &format!("{base}runs/{MAIN}/explore.html"),
        );
        require(b, READY);
        require(b, &format!("{SHARE}.state().state === 'ready'"));
        eval(b, "document.getElementById('xp-cmp-btn').click(); true");
        require(b, "!document.getElementById('xp-cmp').hidden");
        said.push((
            text(b, "document.querySelector('#xp-cmp .xp-note').textContent"),
            text(b, &format!("{SHARE}.state().note")),
            text(b, &format!("String({SHARE}.state().count)")),
        ));
        without_script(b, &id);
    }
    assert_eq!(said[0], said[1], "a held relative is told apart from none");
    clean(b, "an empty compare list");
}

/// The page with a script that runs before the page's own, then without it.
fn with_script(b: &mut Browser, script: &str, page: &str) -> String {
    let added = call(
        b,
        "Page.addScriptToEvaluateOnNewDocument",
        &format!("{{\"source\":{}}}", js_str(script)),
    );
    let id = string(field(&added, "identifier")).unwrap().to_owned();
    go(b, page);
    id
}

fn without_script(b: &mut Browser, id: &str) {
    call(
        b,
        "Page.removeScriptToEvaluateOnNewDocument",
        &format!("{{\"identifier\":{}}}", js_str(id)),
    );
}

/// explore.json answered 409 (the snapshot changed after map.json): the page stops as it does for map.json, and
/// registers no layer over the map it has.
fn a_changed_snapshot_stops_the_page(b: &mut Browser, base: &str) {
    let id = with_script(
        b,
        "(() => { const f = window.fetch; window.fetch = function (u) { const s = String(u && u.url || u); \
           if (/\\/explore\\.json(\\?|$)/.test(s)) { return Promise.resolve(new Response('The report changed. Reload it for the new explorer.\\n', { status: 409 })); } \
           return f.apply(this, arguments); }; })();",
        &format!("{base}runs/{MAIN}/explore.html"),
    );
    require(b, &format!("({READY}) || ({STOPPED})"));
    std::thread::sleep(Duration::from_millis(800));
    without_script(b, &id);
    assert_eq!(
        eval(b, STOPPED),
        Value::Bool(true),
        "a 409 stops the page: {}",
        state(b)
    );
    let msg = text(b, "document.getElementById('xp-msg').textContent");
    assert!(
        msg.contains("report changed"),
        "the stopped page says why: {msg:?}"
    );
    assert_eq!(
        eval(b, "window.PGPExplore.ctx.layers.length === 0"),
        Value::Bool(true),
        "no layer registers over a stale map"
    );
}

/// The page draws at most 20,000 structural variants once it knows which are open: explore.json with more than
/// that (here 20,000 unclassified calls tagged with a synthetic result open on this adult's page, and five classified
/// untagged ones in gene ZZCAP) is cut back to the cap, the classified calls are kept, and the layer list says
/// how many calls were not drawn, never which kind.
fn the_sv_cap_holds_after_the_veil(b: &mut Browser, base: &str) {
    let id = with_script(
        b,
        "(() => { const f = window.fetch; window.fetch = async function (u) { const s = String(u && u.url || u); \
           const r = await f.apply(this, arguments); if (!/\\/explore\\.json(\\?|$)/.test(s) || !r.ok) { return r; } \
           const E = JSON.parse(await new Response(r.body.pipeThrough(new DecompressionStream('gzip'))).text()); \
           E.dict.veil = E.dict.veil || []; E.dict.gate = E.dict.gate || []; E.dict.veil.push('zz-open-tag'); E.dict.gate.push(false); \
           const open = E.dict.veil.length - 1; \
           const c = { chrom: [], s: [], e: [], type: [], len: [], chrom2: [], pos2: [], gene: [], n_genes: [], class: [], zyg: [], step: [], veil: [] }; \
           for (let i = 0; i < 20005; i++) { c.chrom.push('chr1'); c.s.push(1000000 + i * 100); c.e.push(1000050 + i * 100); c.type.push('DEL'); \
             c.len.push(50); c.chrom2.push(null); c.pos2.push(null); c.gene.push(null); c.n_genes.push(0); c.class.push(null); c.zyg.push('het'); \
             const cls = i >= 20000; c.gene[i] = cls ? 'ZZCAP' : null; c.class[i] = cls ? '5' : null; \
             c.step.push('22'); c.veil.push(!cls && open >= 0 ? open : -1); } \
           E.sv = c; window.__svOpen = open; \
           return new Response(new Blob([JSON.stringify(E)]).stream().pipeThrough(new CompressionStream('gzip')), { status: 200 }); }; })();",
        &format!("{base}runs/{MAIN}/explore.html"),
    );
    require(b, READY);
    without_script(b, &id);
    assert_eq!(
        eval(b, "window.__svOpen >= 0"),
        Value::Bool(true),
        "an open tag, so the tagged calls outnumber the cap"
    );
    let st = eval(
        b,
        "(() => { const L = window.PGPExplore.ctx.layers.find((l) => l.name === 'sv'); return L.state(); })()",
    );
    assert_eq!(number(field(&st, "count")), Some(20_000.0), "{st:?}");
    let note = string(field(&st, "note")).unwrap_or("");
    assert!(
        note.contains("5 calls not drawn")
            && note.contains("at most 20,000")
            && !note.contains("unclassified"),
        "the layer says how many were cut, and only that: {note:?}"
    );
    let kept = number(&eval(
        b,
        "window.PGPExplore.ctx.layers.find((l) => l.name === 'sv').search('ZZCAP').length",
    ));
    assert_eq!(
        kept,
        Some(2.0),
        "the classified calls are kept over unclassified ones"
    );
    eval(b, "window.PGPExplore.ctx.flyTo({ chrom: 'chr2' }); true");
    require(
        b,
        "/5 calls not drawn/.test(document.getElementById('xp-layer-list').textContent)",
    );
    clean(b, "the capped calls");
}

/// A replay state that does not say whether the person is a child holds the page: a last frame that is null,
/// one whose plugins have no family entry, and family entries of the wrong shape (the families not a list, a
/// family without its address, child not a boolean), each of which an adult's page would read as an adult's.
/// DEMO-002 is an adult; its frames are put back after.
fn a_state_without_its_family_holds(b: &mut Browser, base: &str, site: &Path) {
    let path = site.join("runs/DEMO-002/frames.json");
    let saved = fs::read_to_string(&path).unwrap();
    let page = format!("{base}runs/DEMO-002/explore.html");
    let with_plugins = |plugins: &str| -> String {
        let mut v = loads(&saved).unwrap();
        let Value::Object(top) = &mut v else {
            panic!("frames.json is not an object")
        };
        let Some(Value::Array(frames)) = top.get_mut("frames") else {
            panic!("no frames")
        };
        let Some(Value::Object(last)) = frames.last_mut() else {
            panic!("no frame")
        };
        let Some(Value::Object(st)) = last.get_mut("state") else {
            panic!("no state")
        };
        st.insert("plugins".into(), loads(plugins).unwrap());
        pycompat::json::dumps(&v, &pycompat::json::Dump::default()).unwrap()
    };
    for (what, body) in [
        ("a null frame", r#"{"frames": [null]}"#.to_owned()),
        ("plugins with no family", with_plugins("{}")),
        (
            "families that are not a list",
            with_plugins(r#"{"family": {"kind": "member", "child": false, "families": "bad"}}"#),
        ),
        (
            "a family without its address",
            with_plugins(
                r#"{"family": {"kind": "member", "child": false, "families": [{"name": "DEMO-FAMILY"}]}}"#,
            ),
        ),
        (
            "child that is not a boolean",
            with_plugins(
                r#"{"family": {"kind": "member", "child": "false", "families": [{"name": "DEMO-FAMILY", "url": "../../runs/DEMO-FAMILY/"}]}}"#,
            ),
        ),
    ] {
        fs::write(&path, body).unwrap();
        go(b, &page);
        require(b, &format!("({READY}) || ({STOPPED})"));
        std::thread::sleep(Duration::from_millis(800));
        assert_eq!(
            eval(b, STOPPED),
            Value::Bool(true),
            "{what} holds the page: {}",
            state(b)
        );
        let msg = text(b, "document.getElementById('xp-msg').textContent");
        assert!(
            msg.contains("could not read this run's state"),
            "{what}: {msg:?}"
        );
        assert_eq!(
            eval(
                b,
                "window.PGPExplore.ctx.doc.map === null && window.PGPExplore.ctx.layers.length === 0"
            ),
            Value::Bool(true),
            "{what}: a held page reads no map"
        );
    }
    fs::write(&path, saved).unwrap();
    go(b, &page);
    require(b, READY);
}

/// A replay whose recorded state cannot be read holds the page at once, as the person page does with a
/// snapshot it cannot read: nothing is read or drawn. DEMO-002 is an adult with no result to act on, so
/// only the unreadable state can hold it. Run last: it breaks the demo's DEMO-002.
fn unreadable_state(b: &mut Browser, base: &str, site: &Path) {
    let page = format!("{base}runs/DEMO-002/explore.html");
    go(b, &page);
    require(b, READY);
    fs::write(site.join("runs/DEMO-002/frames.json"), "{ not json").unwrap();
    go(b, &page);
    require(b, STOPPED);
    let msg = text(b, "document.getElementById('xp-msg').textContent");
    assert!(
        msg.contains("could not read this run's state"),
        "the held page says why: {msg:?}"
    );
    assert_eq!(
        eval(
            b,
            "window.PGPExplore.ctx.doc.map === null && window.PGPExplore.ctx.layers.length === 0"
        ),
        Value::Bool(true),
        "a page held for its state reads no map and registers no layer"
    );
}

#[test]
fn the_explorer_draws_the_demo_and_keeps_its_veil() {
    let Some(chrome) = chrome_or_skip("open the 3D explorer") else {
        return;
    };
    let Some(og) = og() else { return };
    let scratch = Scratch::new(Path::new(env!("CARGO_TARGET_TMPDIR")), "explore-demo");
    let demo = scratch.path().join("demo");
    let work = scratch.path().join("run");
    build(&og, &demo, &work);
    for person in ["DEMO-001", "DEMO-002", "DEMO-003"] {
        for file in ["explore.html", "explore.json"] {
            assert!(
                demo.join("runs").join(person).join(file).is_file(),
                "{person} has no {file}"
            );
        }
    }
    let server = StaticServer::start(scratch.path(), &[("Cache-Control", "no-store")]).unwrap();
    let base = server.url("demo/");
    let chrome = webgl_chrome(&chrome, scratch.path());
    let mut b = Browser::launch(&chrome, &scratch.path().join("chrome")).unwrap();
    dark(&mut b);
    viewport(&mut b, 1280, 800);
    call(&mut b, "Page.enable", "{}");
    let mut misses = Vec::new();
    nucleus(&mut b, &base, &demo);
    promoter(&mut b, &mut misses);
    search_flies(&mut b, &base, &demo);
    gated_at_its_locus(&mut b, &base, &demo);
    child(&mut b, &base, &demo);
    both_ways(&mut b, &base);
    bases_edges(&mut b, &base);
    broken_tiles(&mut b, &base);
    compare_keeps_a_closed_child_out(&mut b, &base);
    compare_drops_a_child_held_since(&mut b, &base);
    a_stalled_child_stalls_only_compare(&mut b, &base);
    an_empty_compare_list_says_one_thing(&mut b, &base);
    a_changed_snapshot_stops_the_page(&mut b, &base);
    the_sv_cap_holds_after_the_veil(&mut b, &base);
    a_state_without_its_family_holds(&mut b, &base, &demo);
    unreadable_state(&mut b, &base, &demo);
    assert!(misses.is_empty(), "{misses:#?}");
}

/// The explorer's picture for `docs/genome-explorer.md`: the UGT1A1 promoter at the bases level on
/// DEMO-001, dark, 1280 x 800, written to `OG_EXPLORE_SHOT` from a demo built here.
#[test]
#[ignore = "takes the docs picture of the 3D explorer"]
fn capture_the_explorer_picture() {
    let Some(chrome) = chrome_or_skip("take the explorer picture") else {
        return;
    };
    let Some(og) = og() else { return };
    let dest = PathBuf::from(std::env::var_os("OG_EXPLORE_SHOT").expect("set OG_EXPLORE_SHOT"));
    let scratch = Scratch::new(Path::new(env!("CARGO_TARGET_TMPDIR")), "explore-shot");
    let demo = scratch.path().join("demo");
    build(&og, &demo, &scratch.path().join("run"));
    let server = StaticServer::start(&demo, &[]).unwrap();
    let chrome = webgl_chrome(&chrome, scratch.path());
    let mut b = Browser::launch(&chrome, &scratch.path().join("chrome")).unwrap();
    dark(&mut b);
    viewport(&mut b, 1280, 800);
    call(&mut b, "Page.enable", "{}");
    let at = std::env::var("OG_EXPLORE_AT")
        .unwrap_or_else(|_| format!("#chr2:{}-{}", TA.0 - 14, TA.1 + 14));
    go(
        &mut b,
        &server.url(&format!("runs/{MAIN}/explore.html{at}")),
    );
    require(&mut b, READY);
    std::thread::sleep(Duration::from_secs(3));
    let shot = call(&mut b, "Page.captureScreenshot", r#"{"format":"png"}"#);
    let data = string(field(&shot, "data")).expect("Chrome returned no screenshot");
    let mut decoder = Command::new("base64")
        .arg("--decode")
        .stdin(std::process::Stdio::piped())
        .stdout(fs::File::create(&dest).unwrap())
        .spawn()
        .unwrap();
    std::io::Write::write_all(&mut decoder.stdin.take().unwrap(), data.as_bytes()).unwrap();
    assert!(decoder.wait().unwrap().success());
    assert!(fs::read(&dest).unwrap().starts_with(b"\x89PNG\r\n\x1a\n"));
}
