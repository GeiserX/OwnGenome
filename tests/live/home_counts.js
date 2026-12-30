// The home page's person tiles count a data-quality finding (assets/live/home.js countsRow). Node only:
// core.js and home.js run in a vm context that stands in for the browser window, with a small DOM, on
// invented runs (DEMO names, no real data).
//
// Checks:
//   1. A finished run whose only finding is a data-quality one (a sample swap, contamination) shows
//      "1 quality" on its tile and never "No finding in what was assessed".
//   2. A run with a data-quality and a doctor finding shows both counts, the quality one first.
//   3. The quality count carries the red problem mark (live.css .lv.trust.problem), not the green
//      check a passing quality section gets; the doctor count carries no problem mark.
//   4. A result to act on is not named when runs.json says that the run is a child's, also when it lists
//      no family of the child, and when it does not say. An adult's is named.
// Controls: the same checks on a home.js with the quality count cut out, and on one that draws the
// counts with U.level (no problem mark), must fail.
//
// Run: node tests/live/home_counts.js [DIR], DIR holding assets/live (default: this repo).
'use strict';
const fs = require('fs');
const path = require('path');
const vm = require('vm');

const REPO = path.resolve(process.argv[2] || path.join(__dirname, '..', '..'));
const CORE = fs.readFileSync(path.join(REPO, 'assets/live/core.js'), 'utf8');
const HOME = fs.readFileSync(path.join(REPO, 'assets/live/home.js'), 'utf8');
const QUALITY = "['trust', 'quality'], ";
let fails = 0;
function check(desc, ok, detail) {
  console.log((ok ? 'PASS ' : 'FAIL ') + desc + (ok || !detail ? '' : ' -- ' + String(detail).slice(0, 600)));
  if (!ok) { fails++; }
}

// --- a small DOM: enough for el/add, textContent and attributes ---------------------------------------------
class Node {
  constructor(tag) {
    this.tag = tag; this.attrs = {}; this.kids = []; this.text = ''; this.parent = null;
    this.style = { setProperty() {} };
    this.classList = { add: (c) => { this.attrs.class = ((this.attrs.class || '') + ' ' + c).trim(); }, contains: () => false };
  }
  setAttribute(k, v) { this.attrs[k] = String(v); }
  getAttribute(k) { return k in this.attrs ? this.attrs[k] : null; }
  removeAttribute(k) { delete this.attrs[k]; }
  get attributes() { return Object.keys(this.attrs).map((name) => ({ name, value: this.attrs[name] })); }
  get childNodes() { return this.kids; }
  get firstChild() { return this.kids[0] || null; }
  appendChild(c) { if (c.parent) { c.remove(); } c.parent = this; this.kids.push(c); return c; }
  insertBefore(c) { return this.appendChild(c); }
  remove() { if (this.parent) { this.parent.kids = this.parent.kids.filter((k) => k !== this); this.parent = null; } }
  addEventListener() {}
  get textContent() { return this.tag === '#text' ? this.text : this.kids.map((k) => k.textContent).join(''); }
  set textContent(t) { this.kids = []; if (this.tag === '#text') { this.text = String(t); } else if (t !== '') { const n = new Node('#text'); n.text = String(t); this.appendChild(n); } }
  all() { return [this].concat(...this.kids.map((k) => k.all())); }
  querySelectorAll() { return []; }
  querySelector() { return null; }
}

function load(home, runs) {
  const html = new Node('html'), body = new Node('body'), main = new Node('main');
  main.attrs.id = 'home';
  body.appendChild(main); html.appendChild(body);
  const location = { href: 'http://demo.invalid/', pathname: '/', hash: '', search: '', replace() {} };
  const win = {
    document: { documentElement: html, body, readyState: 'complete', hidden: false, title: '', addEventListener() {},
      querySelector: () => null, // core.js reads the masthead and the demo band; this page has neither
      createElement: (t) => new Node(t), createElementNS: (ns, t) => new Node(t),
      createTextNode: (t) => { const n = new Node('#text'); n.text = String(t); return n; },
      getElementById: (id) => html.all().filter((n) => n.attrs.id === id)[0] || null },
    location, name: '', scrollY: 0, scrollTo() {}, setInterval() { return 0; }, addEventListener() {},
    history: { replaceState() {} },
    sessionStorage: { getItem: () => null, setItem() {}, removeItem() {} },
    EventSource: function () {}, URL, Response, TextEncoder, crypto: globalThis.crypto, setTimeout() { return 0; }, clearTimeout() {}, console,
    fetch: (u) => {
      const p = new URL(typeof u === 'string' ? u : u.url, location.href).pathname;
      return Promise.resolve(p === '/runs.json' ? new Response(JSON.stringify({ runs, families: [] }), { status: 200 }) : new Response('not found', { status: 404 }));
    }
  };
  win.window = win; win.self = win;
  vm.createContext(win);
  vm.runInContext(CORE, win, { filename: 'core.js' });
  vm.runInContext(home, win, { filename: 'home.js' });
  return win;
}
function tick() { return new Promise((r) => setImmediate(r)); }
async function tileNode(home, runs, name) {
  const win = load(home, runs);
  for (let i = 0; i < 400 && win.document.documentElement.attrs['data-pgp-status'] !== 'ready'; i++) { await tick(); }
  return win.document.documentElement.all().filter((n) => n.attrs['data-sample'] === name)[0] || null;
}
async function tileText(home, runs, name) {
  const tile = await tileNode(home, runs, name);
  return tile ? tile.textContent : null;
}
// The class of the tile's count mark for level lv, or null.
function markClass(tile, lv) {
  const m = tile && tile.all().filter((n) => n.attrs['data-level'] === lv)[0];
  return m ? m.attrs.class : null;
}

const run = (name, levels) => ({ name, url: '/runs/' + name + '/', state: 'finished', planned: 10, done: 10, failed: 0, running: 0,
  child: false, levels, screened: true, lead: 'Invented lead.', top: [] });
const ONLY = [run('DEMO-001', { act: 0, medicine: 0, review: 0, carrier: 0, trust: 1, info: 0 })];
const BOTH = [run('DEMO-002', { act: 1, medicine: 0, review: 0, carrier: 0, trust: 2, info: 3 })];

// The page's text for one run with a result to act on, and `child` as runs.json gives it.
async function actText(child) {
  const r = Object.assign(run('DEMO-003', { act: 1 }), { child, lead: 'GENEX in the lead.', lead_closed: '',
    top: [{ id: 'x-1', level: 'act', title: 'GENEX in the title' }] });
  const win = load(HOME, [r]);
  for (let i = 0; i < 400 && win.document.documentElement.attrs['data-pgp-status'] !== 'ready'; i++) { await tick(); }
  return win.document.documentElement.textContent;
}

async function checks(home, label) {
  const before = fails;
  const only = await tileText(home, ONLY, 'DEMO-001');
  check(label + ': a quality-only tile shows its count', only !== null && only.includes('1 quality'), only);
  check(label + ': a quality-only tile does not say no finding', only !== null && !only.includes('No finding in what was assessed'), only);
  const both = await tileText(home, BOTH, 'DEMO-002');
  check(label + ': a tile shows the quality count before the doctor count',
    both !== null && both.includes('2 quality') && both.indexOf('2 quality') < both.indexOf('1 doctor'), both);
  const tile = await tileNode(home, BOTH, 'DEMO-002');
  const trust = markClass(tile, 'trust'), act = markClass(tile, 'act');
  check(label + ': the quality count carries the problem mark', trust !== null && /\bproblem\b/.test(trust), trust);
  check(label + ': the doctor count carries no problem mark', act !== null && !/\bproblem\b/.test(act), act);
  return fails - before;
}

(async () => {
  if (!HOME.includes(QUALITY)) { check('home.js counts the quality level', false, 'countsRow has no ' + QUALITY); }
  await checks(HOME, 'home.js');
  const adult = await actText(false);
  check("an adult's result to act on is named", adult.includes('GENEX in the title') && adult.includes('GENEX in the lead'), adult);
  for (const child of [true, undefined]) {
    const text = await actText(child);
    check('child ' + child + ': the result to act on is not named', text.includes('DEMO-003') && !text.includes('GENEX'), text);
  }
  const failsBefore = fails;
  const cut = await checks(HOME.replace(QUALITY, ''), 'control, quality cut out, must fail');
  fails = failsBefore;
  check('control: the checks fail on a home.js without the quality count', cut > 0, cut + ' failed');
  const plain = HOME.replace('add(row, U.findingLevel(x[0], ', 'add(row, U.level(x[0], ');
  check('control: home.js draws the counts with U.findingLevel', plain !== HOME, 'no U.findingLevel count call');
  const before2 = fails;
  const noMark = await checks(plain, 'control, counts drawn with U.level, must fail');
  fails = before2;
  check('control: the checks fail on a home.js that draws the counts with U.level', noMark > 0, noMark + ' failed');
  console.log(fails ? fails + ' failed' : 'all passed');
  process.exit(fails ? 1 : 0);
})();
