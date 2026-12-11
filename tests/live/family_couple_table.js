// A couple report kept without its gene table (step 39) reads the same on both family displays: the family page
// (assets/live/family-page.js, after core.js) and the family card of a person's page (assets/live/plugins/family.js).
// Each says the gene table is missing, so the findings are not counted, and links the couple report; neither says
// "not screened yet" or shows a count. Node only, on an invented couple (DEMO names, no real data), with a small DOM.
//
// Checks, on each display:
//   1. A report without its table: the missing-table notice and a link to the report; no "not screened".
//   2. No report and no table: "not screened yet (step 39)" and no link.
//   3. A table that could not be read (counts null): "could not be read", never a count.
// Controls: each display with its missing-table branch cut out must fail check 1.
//
// Run: node tests/live/family_couple_table.js [DIR], DIR holding assets/live (default: this repo).
'use strict';
const fs = require('fs');
const path = require('path');
const vm = require('vm');

const REPO = path.resolve(process.argv[2] || path.join(__dirname, '..', '..'));
const CORE = fs.readFileSync(path.join(REPO, 'assets/live/core.js'), 'utf8');
const PAGE = fs.readFileSync(path.join(REPO, 'assets/live/family-page.js'), 'utf8');
const PLUGIN = fs.readFileSync(path.join(REPO, 'assets/live/plugins/family.js'), 'utf8');
let fails = 0;
function check(desc, ok, detail) {
  console.log((ok ? 'PASS ' : 'FAIL ') + desc + (ok || !detail ? '' : ' -- ' + String(detail).slice(0, 600)));
  if (!ok) { fails++; }
}

// --- a small DOM: enough for el/add, textContent, attributes and links ----------------------------------------
class Node {
  constructor(tag) {
    this.tag = tag; this.attrs = {}; this.kids = []; this.text = ''; this.parent = null; this.hidden = false;
    this.style = { setProperty() {} };
    this.classList = { add: (c) => { this.attrs.class = ((this.attrs.class || '') + ' ' + c).trim(); }, contains: () => false };
  }
  setAttribute(k, v) { this.attrs[k] = String(v); }
  getAttribute(k) { return k in this.attrs ? this.attrs[k] : null; }
  removeAttribute(k) { delete this.attrs[k]; }
  appendChild(c) { if (c.parent) { c.remove(); } c.parent = this; this.kids.push(c); return c; }
  removeChild(c) { c.remove(); return c; }
  get firstChild() { return this.kids[0] || null; }
  remove() { if (this.parent) { this.parent.kids = this.parent.kids.filter((k) => k !== this); this.parent = null; } }
  replaceWith(o) { const p = this.parent, i = p.kids.indexOf(this); o.parent = p; p.kids[i] = o; this.parent = null; }
  addEventListener() {}
  get textContent() { return this.tag === '#text' ? this.text : this.kids.map((k) => k.textContent).join(''); }
  set textContent(t) { this.kids = []; if (this.tag === '#text') { this.text = String(t); } else if (t !== '') { const n = new Node('#text'); n.text = String(t); this.appendChild(n); } }
  all() { return [this].concat(...this.kids.map((k) => k.all())); }
  querySelectorAll(sel) {
    const m = /^([a-z0-9]*)(?:\[([a-z-]+)(?:=([^\]]+))?\])?$/.exec(sel);
    if (!m) { return []; }
    return this.all().slice(1).filter((n) => (!m[1] || n.tag === m[1]) && (!m[2] || (m[2] in n.attrs && (m[3] === undefined || n.attrs[m[2]] === m[3]))));
  }
  querySelector(sel) { return this.querySelectorAll(sel)[0] || null; }
}
function windowWith(html, extra) {
  const win = Object.assign({
    document: { documentElement: html, body: html.kids[0], readyState: 'complete', hidden: false, title: '', addEventListener() {},
      createElement: (t) => new Node(t), createElementNS: (ns, t) => new Node(t),
      createTextNode: (t) => { const n = new Node('#text'); n.text = String(t); return n; },
      getElementById: (id) => html.all().filter((n) => n.attrs.id === id)[0] || null },
    name: '', scrollY: 0, scrollTo() {}, setInterval() { return 0; }, addEventListener() {}, history: { replaceState() {} },
    EventSource: function () {}, URL, Response, TextEncoder, crypto: globalThis.crypto, setTimeout, clearTimeout, console
  }, extra);
  win.window = win; win.self = win;
  vm.createContext(win);
  return win;
}

// --- the invented couple ---------------------------------------------------------------------------------------
const REPORT = '/family/DEMO-FAMILY/couple_DEMO-001_DEMO-002.md';
const CASES = {
  missing: { report: REPORT, table: null, screened: false, shared: 0, x_linked: 0 },
  none: { report: null, table: null, screened: false, shared: 0, x_linked: 0 },
  unreadable: { report: REPORT, table: '/family/DEMO-FAMILY/couple_DEMO-001_DEMO-002.tsv', screened: true, shared: null, x_linked: null }
};
const MEMBERS = [
  { sample: 'DEMO-001', sex: 'male', father: '', mother: '', partner: 'DEMO-002', sequenced: true },
  { sample: 'DEMO-002', sex: 'female', father: '', mother: '', partner: 'DEMO-001', sequenced: true }];
function couple(c) { return Object.assign({ a: 'DEMO-001', b: 'DEMO-002' }, c); }

// The family page: family.json through core.js, drawn by family-page.js.
async function familyPage(c, page) {
  const html = new Node('html'), body = new Node('body'), main = new Node('main');
  main.attrs.id = 'family';
  body.classList = { contains: (k) => k === 'page-family', add() {} };
  body.appendChild(main); html.appendChild(body);
  const location = { href: 'http://demo.invalid/runs/DEMO-FAMILY/', pathname: '/runs/DEMO-FAMILY/', hash: '', search: '', replace() {} };
  const store = {};
  const run = (s) => ({ url: '/runs/' + s + '/', state: 'finished', planned: 10, done: 10, attention: null, results: true, child: false });
  const files = {
    '/runs/DEMO-FAMILY/family.json': {
      state: { kind: 'family', name: 'DEMO-FAMILY', pedigree: null, members: MEMBERS, children: [], couples: [couple(c)], plan: [], reports: [] },
      layout: null, relationships: [], ibd_pairs: [], couples: {}, segments: {}, de_novo: [], compound_het: [],
      trio_files: {}, trio_file_state: {}, trio_status: {}, side_by_side: null,
      runs: { 'DEMO-001': run('DEMO-001'), 'DEMO-002': run('DEMO-002') } },
    '/runs/DEMO-001/results.json': { findings: [] },
    '/runs/DEMO-002/results.json': { findings: [] }
  };
  const win = windowWith(html, {
    location,
    sessionStorage: { getItem: (k) => store[k] || null, setItem: (k, v) => { store[k] = String(v); }, removeItem: (k) => { delete store[k]; } },
    fetch: (u) => {
      const p = new URL(typeof u === 'string' ? u : u.url, location.href).pathname;
      return Promise.resolve(files[p] === undefined ? new Response('not found', { status: 404 }) : new Response(JSON.stringify(files[p]), { status: 200 }));
    }
  });
  vm.runInContext(CORE, win, { filename: 'core.js' });
  vm.runInContext(page, win, { filename: 'family-page.js' });
  for (let i = 0; i < 400 && html.attrs['data-pgp-status'] !== 'ready'; i++) { await new Promise((r) => setTimeout(r, 5)); }
  return main.querySelector('p[data-couple=DEMO-001 DEMO-002]');
}

// The family card of a person's page: plugins.family of state.json, drawn by plugins/family.js.
function familyCard(c, plugin) {
  const html = new Node('html'), body = new Node('body');
  html.appendChild(body);
  let registered = null;
  const win = windowWith(html, { PGP: { register: (p) => { registered = p; } } });
  vm.runInContext(plugin, win, { filename: 'plugins/family.js' });
  const box = new Node('section');
  registered.panel(box);
  registered.onState({ plugins: { family: { kind: 'family', name: 'DEMO-FAMILY', pedigree: '/family/DEMO-FAMILY/pedigree.svg',
    children: [], relationships: [], ibd_pairs: [], couples: [couple(c)], plan: [], reports: [] } } });
  return box.querySelector('p[data-couple=DEMO-001 DEMO-002]');
}

const MISSING = /the gene table is missing, so the findings are not counted/;
function linksTo(p, url) { return p.querySelectorAll('a').some((a) => a.attrs.href === url); }
async function checks(label, draw) {
  const ok = [];
  let p = await draw(CASES.missing);
  ok.push([label + ': a report without its table says the gene table is missing and links the report',
    !!p && MISSING.test(p.textContent) && linksTo(p, REPORT) && !/not screened/.test(p.textContent), p && p.textContent]);
  p = await draw(CASES.none);
  ok.push([label + ': no report and no table: not screened yet, no link',
    !!p && /not screened yet \(step 39\)/.test(p.textContent) && !p.querySelectorAll('a').length && !MISSING.test(p.textContent), p && p.textContent]);
  p = await draw(CASES.unreadable);
  ok.push([label + ': a table that could not be read gives no count',
    !!p && /the gene table could not be read, so the findings are not counted/.test(p.textContent) && !/\d/.test(p.textContent.replace(/DEMO-00\d/g, '')),
    p && p.textContent]);
  return ok;
}

(async () => {
  for (const c of await checks('family page', (c) => familyPage(c, PAGE))) { check(c[0], c[1], c[2]); }
  for (const c of await checks('family card', (c) => familyCard(c, PLUGIN))) { check(c[0], c[1], c[2]); }
  // Controls: each display with its missing-table branch cut out must fail check 1.
  // The couple line's branch (family-page.js also has one in its lead line, which says nothing on this line).
  const BRANCH = 'if (!c.screened && c.report) {\n        p.textContent';
  const CUT = [
    ['family page', PAGE, BRANCH, (c, cut) => familyPage(c, cut)],
    ['family card', PLUGIN, BRANCH, (c, cut) => familyCard(c, cut)]];
  for (const [label, src, branch, draw] of CUT) {
    const held = src.split(branch).length === 2;
    check('control: ' + label + ' holds the missing-table branch once', held);
    if (!held) { continue; }
    const cut = src.replace(branch, 'if (false) {\n        p.textContent');
    const res = await checks(label + ' (control)', (c) => draw(c, cut));
    check('control: ' + label + ' without the branch fails the missing-table check', !res[0][1]);
  }
  console.log(fails ? fails + ' check(s) failed' : 'All checks passed.');
  process.exit(fails ? 1 : 0);
})().catch((e) => { console.log('FAIL ' + (e && e.stack || e)); process.exit(1); });
