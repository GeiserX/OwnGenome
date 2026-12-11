// The family page draws a compound-het pair whose origin no parent call gives as step 38 wrote it
// (assets/live/family-page.js, each child's "Compound-het pairs"). Node only: core.js and family-page.js run in a
// vm context that stands in for the browser window, with a small DOM. The rows are tests/live/compound_het_no_parent_call.tsv,
// which rust/crates/og-steps/tests/rv_family_trio_calls.rs checks is what step 38 writes for an invented child `kid`
// with a 1/2 call and no call in either parent: the two ALTs sit on different copies (in trans), and no parent is known
// to have passed either on. og-live passes the table to family.json (rust/crates/og-live/tests/family_page.rs). Checks:
//   1. The pair shows in trans with From unknown for both variants, never "." and never a parent.
//   2. The page defines in trans by the copies, not as one variant from each parent.
//   3. Control: a family-page.js with the old wording and the raw origin fails checks 1 and 2.
//
// Run: node tests/live/family_comphet_origin.js [DIR], DIR holding assets/live and tests/live (default: this repo).
'use strict';
const fs = require('fs');
const path = require('path');
const vm = require('vm');

const REPO = path.resolve(process.argv[2] || path.join(__dirname, '..', '..'));
const CORE = fs.readFileSync(path.join(REPO, 'assets/live/core.js'), 'utf8');
const PAGE = fs.readFileSync(path.join(REPO, 'assets/live/family-page.js'), 'utf8');
const TSV = fs.readFileSync(path.join(REPO, 'tests/live/compound_het_no_parent_call.tsv'), 'utf8');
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
function load(core, page, files) {
  const html = new Node('html'), body = new Node('body'), main = new Node('main');
  main.attrs.id = 'family';
  body.classList = { contains: (c) => c === 'page-family', add() {} };
  body.appendChild(main); html.appendChild(body);
  const location = { href: 'http://demo.invalid/runs/DEMO-FAMILY/', pathname: '/runs/DEMO-FAMILY/', hash: '', search: '', replace() {} };
  const store = {};
  const win = {
    document: { documentElement: html, body, readyState: 'complete', hidden: false, title: '', addEventListener() {},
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
  vm.runInContext(page, win, { filename: 'family-page.js' });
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

// --- step 38's table as family.json carries it -------------------------------------------------------------
function rowsOf(tsv) {
  const lines = tsv.split('\n').filter((l) => l !== '');
  const head = lines[0].split('\t');
  return lines.slice(1).map((l) => {
    const v = l.split('\t'), r = {};
    head.forEach((k, i) => { r[k] = v[i]; });
    return r;
  });
}
function family(comp) {
  const members = [
    { sample: 'dad', sex: 'male', father: '', mother: '', partner: 'mum', sequenced: true },
    { sample: 'mum', sex: 'female', father: '', mother: '', partner: 'dad', sequenced: true },
    { sample: 'kid', sex: 'male', father: 'dad', mother: 'mum', partner: '', sequenced: true }];
  const assessed = { de_novo: { assessed: true, why: 'both parents are sequenced' }, compound_het: { assessed: true, why: 'a parent is sequenced' } };
  const run = (s, child) => ({ url: '/runs/' + s + '/', state: 'finished', planned: 10, done: 10, attention: 0, results: true, child });
  return {
    state: { kind: 'family', name: 'DEMO-FAMILY', pedigree: null, members, children: [{ child: 'kid', father: 'dad', mother: 'mum' }],
      couples: [], plan: [], reports: [] },
    layout: null, relationships: [], ibd_pairs: [], couples: {}, segments: {}, de_novo: [], compound_het: comp,
    trio_files: { 'de_novo.tsv': true, 'compound_het.tsv': true }, trio_file_state: { 'de_novo.tsv': 'here', 'compound_het.tsv': 'here' },
    trio_status: { kid: assessed }, side_by_side: null,
    runs: { dad: run('dad', false), mum: run('mum', false), kid: run('kid', true) } };
}
function files(comp) {
  return { '/runs/DEMO-FAMILY/family.json': family(comp), '/runs/kid/results.json': { findings: [] } };
}
// The page text and the cells of the compound-het row of gene G1.
async function drawn(page, comp) {
  const win = load(CORE, page, files(comp));
  if (!(await settle(win, () => /Compound-het pairs/.test(pageOf(win).text)))) { return null; }
  const p = pageOf(win);
  const row = p.main.querySelectorAll('tr').filter((r) => r.kids.length && r.kids[0].textContent === 'G1')[0];
  return { text: p.text, cells: row ? row.kids.map((k) => k.textContent) : null };
}
function originOk(d) {
  return !!d && !!d.cells && d.cells[1] === 'in trans' && d.cells[3] === 'unknown' && d.cells[5] === 'unknown';
}
function wordingOk(d) {
  return !!d && d.text.indexOf('in trans, the two sit on different copies of the gene') >= 0 && d.text.indexOf('in trans first: one from each parent') < 0;
}

(async () => {
  const comp = rowsOf(TSV);
  check('step 38 wrote one in-trans pair for kid with no origin', comp.length === 1 && comp[0].a_from === '.' && comp[0].b_from === '.' &&
    comp[0].phase === 'in trans', JSON.stringify(comp));
  const d = await drawn(PAGE, comp);
  check('the pair shows in trans with From unknown for both variants', originOk(d), d && JSON.stringify(d.cells));
  check('the page defines in trans by the copies, not one from each parent', wordingOk(d), d && d.text.slice(-600));
  // Control: the old wording and the raw origin.
  const NEW = PAGE.indexOf("var origin = function (v) { return !v || v === '.' ? 'unknown' : v; };");
  check('control: family-page.js holds the origin helper the control replaces', NEW >= 0);
  if (NEW >= 0) {
    const old = PAGE.replace("var origin = function (v) { return !v || v === '.' ? 'unknown' : v; };", 'var origin = function (v) { return v; };')
      .replace(/'Two candidate variants in one gene, in trans first: in trans, the two sit on different ' \+\n[^\n]*\n[^\n]*/,
        "'Two candidate variants in one gene, in trans first: one from each parent.'));");
    const o = await drawn(old, comp);
    check('control: the raw origin fails the origin check', !originOk(o), o && JSON.stringify(o.cells));
    check('control: the old wording fails the wording check', !wordingOk(o), o && o.text.slice(-300));
  }
  console.log(fails ? fails + ' check(s) failed' : 'All checks passed.');
  process.exit(fails ? 1 : 0);
})().catch((e) => { console.log('FAIL ' + (e && e.stack || e)); process.exit(1); });
