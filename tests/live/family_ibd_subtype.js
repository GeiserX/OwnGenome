// The family page draws step 38's first-degree subtype as step 38 wrote it (assets/live/family-page.js, "Who is
// related how"). Node only: core.js and family-page.js run in a vm context that stands in for the browser window,
// with a small DOM. The rows are step 38's shared-segment table for the related-parent case, the family-ibd parity
// case `one` (tests/parity/golden/family-ibd/one/out/ibd_pairs.tsv, invented samples A to D): A and C share one copy
// everywhere and both copies over a quarter of the map, which a parent and child whose parents are related can
// show, so the subtype is open. og-live passes the table to family.json under the same keys
// (rust/crates/og-live/tests/family_page.rs). Checks:
//   1. The A and C cell says the subtype is not resolved, and never full siblings or parent-child as a degree.
//   2. Control: the same row with the degree step 38 wrote before ("first degree (full siblings)") reads full
//      siblings, so the check can tell the two apart.
//   3. Control: a family-page.js that drops the degree from the cell fails check 1.
//
// Run: node tests/live/family_ibd_subtype.js [DIR], DIR holding assets/live and tests/parity (default: this repo).
'use strict';
const fs = require('fs');
const path = require('path');
const vm = require('vm');

const REPO = path.resolve(process.argv[2] || path.join(__dirname, '..', '..'));
const CORE = fs.readFileSync(path.join(REPO, 'assets/live/core.js'), 'utf8');
const PAGE = fs.readFileSync(path.join(REPO, 'assets/live/family-page.js'), 'utf8');
const TSV = fs.readFileSync(path.join(REPO, 'tests/parity/golden/family-ibd/one/out/ibd_pairs.tsv'), 'utf8');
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
const OPEN = 'first degree (subtype not resolved: near-complete sharing with both copies shared)';
function family(ibd) {
  const members = ['A', 'B', 'C', 'D'].map((s) => ({ sample: s, sex: 'female', father: '', mother: '', partner: '', sequenced: true }));
  return {
    state: { kind: 'family', name: 'DEMO-FAMILY', pedigree: null, members, children: [], couples: [], plan: [], reports: [] },
    layout: null, relationships: [], ibd_pairs: ibd, couples: {}, segments: {}, de_novo: [], compound_het: [],
    trio_files: {}, trio_file_state: {}, trio_status: {}, side_by_side: null, runs: {} };
}
// The text of the grid cell of A and C, the row A's cell under column C.
async function cell(page, ibd) {
  const win = load(CORE, page, { '/runs/DEMO-FAMILY/family.json': family(ibd) });
  if (!(await settle(win))) { return null; }
  const grid = win.document.getElementById('family').querySelectorAll('table').filter((t) => (t.attrs.class || '').indexOf('rel-grid') >= 0)[0];
  if (!grid) { return null; }
  const rows = grid.querySelectorAll('tr');
  const head = rows[0].kids.map((k) => k.textContent);
  const a = rows.filter((r) => r.kids[0] && r.kids[0].tag === 'th' && r.kids[0].textContent === 'A')[0];
  return a ? a.kids[head.indexOf('C')].textContent : null;
}
function degreeOk(text) {
  return text !== null && text.indexOf(OPEN) >= 0 && !/first degree \((full siblings|parent-child)\)/.test(text);
}

(async () => {
  const ibd = rowsOf(TSV);
  const ac = ibd.filter((r) => r.sample_a === 'A' && r.sample_b === 'C');
  check('step 38 wrote the A and C row with the open subtype', ac.length === 1 && ac[0].degree === OPEN, JSON.stringify(ac));
  const text = await cell(PAGE, ibd);
  check('the A and C cell says the subtype is not resolved, not full siblings', degreeOk(text), text);
  check('the cell keeps the declared relation beside it', text !== null && text.indexOf('declared full siblings') >= 0, text);
  // Control 2: the degree step 38 wrote before this change reads full siblings on the same page.
  const before = ibd.map((r) => (r === ac[0] ? Object.assign({}, r, { degree: 'first degree (full siblings)' }) : r));
  const old = await cell(PAGE, before);
  check('control: the old degree reads full siblings and fails the check', old !== null && old.indexOf('first degree (full siblings)') >= 0 && !degreeOk(old), old);
  // Control 3: a cell that leaves the degree out fails.
  const DEGREE = "lines.push(i.degree || (r.relatedness ? 'relatedness ' + r.relatedness : 'not measured'));";
  const held = PAGE.split(DEGREE).length === 2;
  check('control: family-page.js holds the degree line the control cuts out, once', held);
  if (held) {
    const cut = await cell(PAGE.replace(DEGREE, "lines.push('not measured');"), ibd);
    check('control: a cell without the degree fails the check', !degreeOk(cut), cut);
  }
  console.log(fails ? fails + ' check(s) failed' : 'All checks passed.');
  process.exit(fails ? 1 : 0);
})().catch((e) => { console.log('FAIL ' + (e && e.stack || e)); process.exit(1); });
