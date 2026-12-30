// The family page's relationship chapter shows two measurements of each pair: somalier's relationship check
// (relationships.tsv, which gives the verdict and the ⚑) and the degree the shared IBD stretches point to
// (ibd_pairs.tsv, never compared with the declared relation). The lead and the legend must say that ⚑ and
// "match" come from somalier's check alone, and the IBD degree must read as an estimate to compare with the
// declared relation. Node only: core.js and family-page.js run in a vm context with a small DOM, on an invented
// family (DEMO-FAMILY names, no real data).
//
// The family: DEMO-001 and DEMO-002 and their two children DEMO-003 and DEMO-004, declared full siblings.
// Somalier's check bins their relatedness (about 0.5) as first degree and says ok; the IBD estimate, which
// splits the first degree by the stretches shared on both copies, says parent and child. The page must not tell
// the reader that every measurement matches the tree.
//
// Run: node tests/live/family_ibd_flag.js [DIR], DIR holding assets/live (default: this repo).
'use strict';
const fs = require('fs');
const path = require('path');
const vm = require('vm');

const REPO = path.resolve(process.argv[2] || path.join(__dirname, '..', '..'));
const CORE = fs.readFileSync(path.join(REPO, 'assets/live/core.js'), 'utf8');
const PAGE = fs.readFileSync(path.join(REPO, 'assets/live/family-page.js'), 'utf8');
let fails = 0;
function check(desc, ok, detail) {
  console.log((ok ? 'PASS ' : 'FAIL ') + desc + (ok || !detail ? '' : ' -- ' + String(detail).slice(0, 600)));
  if (!ok) { fails++; }
}

// --- a small DOM: enough for el/add/svg, textContent, attributes, details and buttons ------------------------
class Node {
  constructor(tag) {
    this.tag = tag; this.attrs = {}; this.kids = []; this.text = ''; this.listeners = {}; this.parent = null;
    this.style = { setProperty() {} };
    this.classList = { add: (c) => { this.attrs.class = ((this.attrs.class || '') + ' ' + c).trim(); }, contains: () => false };
  }
  setAttribute(k, v) { this.attrs[k] = String(v); }
  getAttribute(k) { return k in this.attrs ? this.attrs[k] : null; }
  removeAttribute(k) { delete this.attrs[k]; }
  get attributes() { return Object.keys(this.attrs).map((name) => ({ name, value: this.attrs[name] })); }
  appendChild(c) { if (c.parent) { c.remove(); } c.parent = this; this.kids.push(c); return c; }
  remove() { if (this.parent) { this.parent.kids = this.parent.kids.filter((k) => k !== this); this.parent = null; } }
  replaceWith(o) { const p = this.parent, i = p.kids.indexOf(this); o.parent = p; p.kids[i] = o; this.parent = null; }
  addEventListener(k, f) { (this.listeners[k] = this.listeners[k] || []).push(f); }
  click() { (this.listeners.click || []).forEach((f) => f({ preventDefault() {} })); }
  get textContent() { return this.tag === '#text' ? this.text : this.kids.map((k) => k.textContent).join(''); }
  set textContent(t) { this.kids = []; if (this.tag === '#text') { this.text = String(t); } else if (t !== '') { const n = new Node('#text'); n.text = String(t); this.appendChild(n); } }
  all() { return [this].concat(...this.kids.map((k) => k.all())); }
  // tag[attr] or [attr] or [attr=value]: what the views ask for.
  querySelectorAll(sel) {
    const m = /^([a-z0-9]*)(?:\[([a-z-]+)(?:=([^\]]+))?\])?$/.exec(sel);
    if (!m) { return []; }
    return this.all().slice(1).filter((n) => (!m[1] || n.tag === m[1]) && (!m[2] || (m[2] in n.attrs && (m[3] === undefined || n.attrs[m[2]] === m[3]))));
  }
  querySelector(sel) { return this.querySelectorAll(sel)[0] || null; }
}

// --- one page load: the window, the server's answers, core.js then family-page.js --------------------------
function load(core, files) {
  const html = new Node('html'), body = new Node('body'), main = new Node('main');
  main.attrs.id = 'family';
  body.classList = { contains: (c) => c === 'page-family', add() {} };
  body.appendChild(main); html.appendChild(body);
  const location = { href: 'http://demo.invalid/runs/DEMO-FAMILY/', pathname: '/runs/DEMO-FAMILY/', hash: '', search: '', replace() {} };
  const store = {};
  const win = {
    document: { documentElement: html, body, readyState: 'complete', hidden: false, title: '', addEventListener() {},
      querySelector: () => null, // core.js reads the masthead and the demo band; this page has neither
      createElement: (t) => new Node(t), createElementNS: (ns, t) => new Node(t),
      createTextNode: (t) => { const n = new Node('#text'); n.text = String(t); return n; },
      getElementById: (id) => html.all().filter((n) => n.attrs.id === id)[0] || null },
    location, name: '', scrollY: 0, scrollTo() {}, setInterval() { return 0; }, addEventListener() {},
    history: { replaceState() {} },
    sessionStorage: { getItem: (k) => store[k] || null, setItem: (k, v) => { store[k] = String(v); }, removeItem: (k) => { delete store[k]; } },
    EventSource: function () {}, URL, Response, TextEncoder, crypto: globalThis.crypto, setTimeout, clearTimeout, console,
    fetch: (u) => {
      const p = new URL(typeof u === 'string' ? u : u.url, location.href).pathname;
      const body = files[p];
      return Promise.resolve(body === undefined ? new Response('not found', { status: 404 }) : new Response(JSON.stringify(body), { status: 200 }));
    }
  };
  win.window = win; win.self = win;
  vm.createContext(win);
  vm.runInContext(core, win, { filename: 'core.js' });
  vm.runInContext(PAGE, win, { filename: 'family-page.js' });
  return win;
}
function tick() { return new Promise((r) => setTimeout(r, 5)); }
async function settle(win, want) {
  for (let i = 0; i < 400; i++) {
    if (win.document.documentElement.attrs['data-pgp-status'] === 'ready' && (!want || want())) { return true; }
    await tick();
  }
  return false;
}
function pageOf(win) {
  const main = win.document.getElementById('family');
  return { text: main.textContent, headings: main.querySelectorAll('h3').map((h) => h.textContent), main };
}
// What the family view itself receives (core.js projects family.json for every reader of it).

// --- the invented family ---------------------------------------------------------------------------------
function family() {
  const members = [
    { sample: 'DEMO-001', sex: 'male', father: '', mother: '', partner: 'DEMO-002', sequenced: true },
    { sample: 'DEMO-002', sex: 'female', father: '', mother: '', partner: 'DEMO-001', sequenced: true },
    { sample: 'DEMO-003', sex: 'male', father: 'DEMO-001', mother: 'DEMO-002', partner: '', sequenced: true },
    { sample: 'DEMO-004', sex: 'female', father: 'DEMO-001', mother: 'DEMO-002', partner: '', sequenced: true }];
  const run = (s) => ({ url: '/runs/' + s + '/', state: 'finished', planned: 10, done: 10, attention: null, results: true, child: false });
  return {
    state: { kind: 'family', name: 'DEMO-FAMILY', pedigree: null, members, children: [], couples: [], plan: [], reports: [] },
    layout: null, couples: {}, segments: {}, de_novo: [], compound_het: [], trio_files: {}, trio_file_state: {}, trio_status: {},
    side_by_side: null,
    relationships: [{ sample_a: 'DEMO-003', sample_b: 'DEMO-004', declared: 'full siblings', expected_relatedness: '0.5',
      relatedness: '0.49', ibs0: '4', ibs0_rate: '0.0008', ibs2: '2500', sites: '5000', verdict: 'ok', reason: 'same degree as declared' }],
    ibd_pairs: [{ sample_a: 'DEMO-003', sample_b: 'DEMO-004', declared: 'full siblings', expected_relatedness: '0.5', segments: '23',
      shared_cm: '3400.0', ibd2_cm: '0.0', longest_cm: '280.0', analysed_cm: '3500.0', shared_fraction: '0.97', relatedness: '0.49',
      degree: 'first (parent-child)' }],
    runs: { 'DEMO-001': run('DEMO-001'), 'DEMO-002': run('DEMO-002'), 'DEMO-003': run('DEMO-003'), 'DEMO-004': run('DEMO-004') } };
}
function files() {
  const out = { '/runs/DEMO-FAMILY/family.json': family() };
  ['DEMO-001', 'DEMO-002', 'DEMO-003', 'DEMO-004'].forEach((s) => { out['/runs/' + s + '/results.json'] = { findings: [] }; });
  return out;
}

(async () => {
  const win = load(CORE, files());
  check('the page is drawn', await settle(win));
  const p = pageOf(win);
  const lead = p.main.querySelectorAll('p').map((n) => n.textContent).filter((t) => /family tree/.test(t))[0] || '';
  const legend = p.main.querySelectorAll('p').filter((n) => /legend-line/.test(n.attrs.class || '')).map((n) => n.textContent)[0] || '';
  // The grid's two cells of the pair (one above the diagonal, one below).
  const cells = p.main.querySelectorAll('td').filter((n) => /parent-child/.test(n.textContent) && /declared/.test(n.textContent)).map((n) => n.textContent);
  check('the IBD degree that contradicts the declared relation is on the page', cells.length === 2, cells);
  check('the lead does not say every measured relationship matches the tree',
    !/The measured relationships match the family tree/.test(p.text), lead);
  check('the lead names somalier as the check that matches the tree', /somalier/i.test(lead), lead);
  check('the lead says the IBD degree is not part of that match', /IBD/.test(lead) && /estimate/.test(lead), lead);
  check('the legend says ⚑ comes from somalier\'s check', /⚑ marks a pair somalier/i.test(legend), legend);
  check('the legend says the IBD degree is not compared with the declared relation', /not compared/.test(legend), legend);
  check('the cell presents the IBD degree as an estimate', cells.length === 2 && cells.every((c) => /IBD estimate/.test(c)), cells);
  check('the cell carries no ⚑ (somalier said ok)', cells.length === 2 && cells.every((c) => c.indexOf('⚑') < 0), cells);

  // Step 38's own outcome (state.check). After a refusal, or with a check of another run, the server sends no family
  // result: the page must not call the family checked, and says why nothing is there.
  async function withCheck(chk, gated, change) {
    const out = files(), f = out['/runs/DEMO-FAMILY/family.json'];
    f.state.children = [{ child: 'DEMO-003', father: 'DEMO-001', mother: 'DEMO-002', segments: null }];
    if (chk) { f.state.check = chk; }
    if (change) { change(f); }
    if (gated) {
      f.runs['DEMO-003'].child = true;
      out['/runs/DEMO-003/results.json'] = { findings: [{ id: 'x', key: 'x', level: 'act', title: 'KCNH2' }] };
    }
    const w = load(CORE, out);
    check('the page with ' + JSON.stringify(chk) + ' is drawn', await settle(w));
    const m = w.document.getElementById('family');
    return { text: m.textContent, notes: m.querySelectorAll('[data-unchecked]').map((n) => n.textContent) };
  }
  // The family card of a page with live.js (plugins/family.js), on the same state.
  function card(state, refused) {
    const box = new Node('div');
    let plugin = null;
    const ctx = { document: { createElement: (t) => new Node(t) }, PGP: { register(p) { plugin = p; } } };
    ctx.window = ctx;
    vm.runInContext(fs.readFileSync(path.join(REPO, 'assets/live/plugins/family.js'), 'utf8'), vm.createContext(ctx));
    Object.defineProperty(box, 'firstChild', { get() { return this.kids[0] || null; } });
    box.removeChild = (k) => k.remove();
    plugin.panel(box);
    plugin.onState({ plugins: { family: { kind: 'family', name: 'F', pedigree: '/p.svg', children: [], relationships: [], ibd_pairs: [], couples: [], plan: [], reports: [],
      check: { state, refused, sex: [], unreadable: 'ibd_report.md' } } } });
    return box.textContent;
  }
  const MATCH = /relationship check matches the family tree/;
  const swapped = { sample: 'DEMO-001', verdict: 'mismatch', reason: 'declared male, but the reads look female' };
  const kid = { sample: 'DEMO-003', verdict: 'mismatch', reason: 'declared male, but the reads look female' };
  const good = await withCheck({ refused: false, sex: [] });
  check('a checked family matches, with no note', MATCH.test(good.text) && !good.notes.length && !/sex/.test(good.text), good.text);
  const bad = await withCheck({ refused: true, sex: [swapped] });
  check('a refused family is never called matching', !MATCH.test(bad.text), bad.text);
  check('it names the member and the reason', /DEMO-001: declared male, but the reads look female/.test(bad.text), bad.text);
  // Each paragraph's own words: the lead repeats the warning, so the page's text alone would not show a broken one.
  check('the relationship chapter and the children say why no result is shown',
    bad.notes.length === 2 && bad.notes.every((t) => /^⚑ No inherited stretches, .* are shown: the check refused this family\.$/.test(t)), bad.notes);
  // The closed child is in both pairs, so no pair is left: the open parent's result still has to show.
  const shut = await withCheck({ refused: true, sex: [swapped, kid] }, true);
  check('an open member’s sex result shows when no pair is left',
    /DEMO-001: declared male, but the reads look female/.test(shut.text) && !/Not run yet \(step 38\)/.test(shut.text), shut.text);
  check('a child whose report is closed is not named by the check', !/DEMO-003: declared/.test(shut.text) && !MATCH.test(shut.text), shut.text);
  // A check of an earlier run, or of a version that does not say which run: neither a match nor a mismatch.
  const none = (f) => { f.relationships = []; f.ibd_pairs = []; };
  const again = await withCheck({ state: 'again', refused: false, sex: null }, false, none);
  check('a check of another run is asked for again', /must be run again \(step 38\)/.test(again.text), again.text);
  check('it is neither a match nor a refusal nor "not run"', !MATCH.test(again.text) && !/refused|disagree|Not run yet/.test(again.text), again.text);
  check('it says so in the relationship chapter and at the children', again.notes.length === 2, again.notes);
  // After a refusal the couple screen is not shown: the samples may be swapped. The server says why.
  const held = await withCheck({ state: 'refused', refused: true, sex: [swapped] }, false, (f) => {
    none(f); f.state.couples = [{ a: 'DEMO-001', b: 'DEMO-002', report: null, table: null, screened: false, held: true, shared: 0, x_linked: 0,
      held_text: 'DEMO-001 and DEMO-002: the carrier screen is not shown, because the relationship check refused this family (step 38).' }];
  });
  check('a refused family says why its couple screen is not shown', /the carrier screen is not shown, because the relationship check refused/.test(held.text)
    && !/not screened/.test(held.text), held.text);
  const other = await withCheck({ state: 'passed', refused: false, sex: [] }, false, (f) => {
    f.state.couples = [{ a: 'DEMO-001', b: 'DEMO-002', report: null, table: null, screened: false, held: true, shared: 0, x_linked: 0,
      held_text: 'DEMO-001 and DEMO-002: the carrier screen is not shown, because of the relationship check of another family folder (step 38).' }];
  });
  check('a family that passed says when another folder holds its couple screen', /because of the relationship check of another family folder/.test(other.text)
    && !/refused this family|not screened/.test(other.text), other.text);
  // A file of the check that cannot be read is named; the rest of the page stays.
  const lost = await withCheck({ state: 'unreadable', refused: false, sex: null, unreadable: 'sex_check.tsv' }, false, (f) => { f.ibd_pairs = []; });
  check('an unreadable sex check is no match and no refusal, and the file is named',
    !MATCH.test(lost.text) && !/refused|disagree|Not run yet/.test(lost.text) && lost.notes.length === 2
      && lost.notes.every((t) => /^⚑ The relationship check is not complete: sex_check\.tsv of step 38 is missing or cannot be read, .*run step 38 again\.$/.test(t)), lost.notes.concat(lost.text));
  check('the pairs that were read are still there', /parent-child|full siblings/.test(lost.text), lost.text);
  const half = await withCheck({ state: 'passed', refused: false, sex: [], unreadable: 'ibd_report.md' }, false, (f) => { f.ibd_pairs = []; });
  check('an unreadable report leaves the match, and is named', MATCH.test(half.text) && half.notes.length === 2
    && half.notes.every((t) => /ibd_report\.md/.test(t)), half.notes.concat(half.text));
  // The file is named beside a refusal and beside a check that must be run again, in the lead and in both notes.
  for (const chk of [{ state: 'refused', refused: true, sex: [swapped] }, { state: 'again', refused: false, sex: null }]) {
    const both = await withCheck(Object.assign({ unreadable: 'ibd_report.md' }, chk), false, none);
    check('an unreadable file is named beside "' + chk.state + '"', both.notes.length === 2 && both.notes.every((t) =>
      (chk.refused ? /the check refused this family/ : /must be run again/).test(t) && /The file ibd_report\.md of step 38 cannot be read/.test(t))
      && (both.text.match(/The file ibd_report\.md/g) || []).length === 3, both.notes.concat(both.text));
    const said = card(chk.state, chk.refused);
    check('the family card names it too beside "' + chk.state + '"', /ibd_report\.md of step 38 cannot be read/.test(said), said);
  }
  // A later run can stop before the check, so the refusal is of the last run that reached it.
  check('a refusal is not said to be of the latest try', /stopped the last family run that reached it/.test(bad.text), bad.text);
  console.log(fails ? fails + ' check(s) failed' : 'All checks passed.');
  process.exit(fails ? 1 : 0);
})().catch((e) => { console.log('FAIL ' + (e && e.stack || e)); process.exit(1); });
