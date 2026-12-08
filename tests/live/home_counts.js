// The home page's person tiles count a data-quality finding (assets/live/home.js countsRow). Node only:
// core.js and home.js run in a vm context that stands in for the browser window, with a small DOM, on
// invented runs (DEMO names, no real data).
//
// Checks:
//   1. A finished run whose only finding is a data-quality one (a sample swap, contamination) shows
//      "1 quality" on its tile and never "No finding in what was assessed".
//   2. A run with a data-quality and a doctor finding shows both counts, the quality one first.
// Control: the same checks on a home.js with the quality count cut out must fail.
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
async function tileText(home, runs, name) {
  const win = load(home, runs);
  for (let i = 0; i < 400 && win.document.documentElement.attrs['data-pgp-status'] !== 'ready'; i++) { await tick(); }
  const tile = win.document.documentElement.all().filter((n) => n.attrs['data-sample'] === name)[0];
  return tile ? tile.textContent : null;
}

const run = (name, levels) => ({ name, url: '/runs/' + name + '/', state: 'finished', planned: 10, done: 10, failed: 0, running: 0,
  levels, screened: true, lead: 'Invented lead.', top: [] });
const ONLY = [run('DEMO-001', { act: 0, medicine: 0, review: 0, carrier: 0, trust: 1, info: 0 })];
const BOTH = [run('DEMO-002', { act: 1, medicine: 0, review: 0, carrier: 0, trust: 2, info: 3 })];

async function checks(home, label) {
  const before = fails;
  const only = await tileText(home, ONLY, 'DEMO-001');
  check(label + ': a quality-only tile shows its count', only !== null && only.includes('1 quality'), only);
  check(label + ': a quality-only tile does not say no finding', only !== null && !only.includes('No finding in what was assessed'), only);
  const both = await tileText(home, BOTH, 'DEMO-002');
  check(label + ': a tile shows the quality count before the doctor count',
    both !== null && both.includes('2 quality') && both.indexOf('2 quality') < both.indexOf('1 doctor'), both);
  return fails - before;
}

(async () => {
  if (!HOME.includes(QUALITY)) { check('home.js counts the quality level', false, 'countsRow has no ' + QUALITY); }
  await checks(HOME, 'home.js');
  const failsBefore = fails;
  const cut = await checks(HOME.replace(QUALITY, ''), 'control, quality cut out, must fail');
  fails = failsBefore;
  check('control: the checks fail on a home.js without the quality count', cut > 0, cut + ' failed');
  console.log(fails ? fails + ' failed' : 'all passed');
  process.exit(fails ? 1 : 0);
})();
