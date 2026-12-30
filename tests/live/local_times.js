// The live pages show every time in the reader's own zone and name that zone (assets/live/core.js, home.js).
// Node only: both files run in a vm context with a small DOM, on an invented run (a DEMO name, no real data),
// once per zone, at a fixed moment.
//
// Checks, in Los Angeles, Madrid, Tehran and UTC:
//   1. hm, dm and day give the reader's hour and day, also over midnight and at a half-hour offset.
//   2. A value that is a day already ("2026-01-02") stays that day.
//   3. The home page's date is the reader's today, the page names the zone, and the run table shows the
//      reader's time.
// Control: the same checks on a core.js that reads the UTC clock must fail.
//
// Run: node tests/live/local_times.js [DIR], DIR holding assets/live (default: this repo).
'use strict';
const fs = require('fs');
const path = require('path');
const vm = require('vm');

const REPO = path.resolve(process.argv[2] || path.join(__dirname, '..', '..'));
const CORE = fs.readFileSync(path.join(REPO, 'assets/live/core.js'), 'utf8');
const HOME = fs.readFileSync(path.join(REPO, 'assets/live/home.js'), 'utf8');
let fails = 0;
function check(desc, got, want) {
  const ok = got === want;
  console.log((ok ? 'PASS ' : 'FAIL ') + desc + (ok ? '' : ' -- got ' + got + ', want ' + want));
  if (!ok) { fails++; }
}

// --- a small DOM: enough for el/add, textContent and attributes ---
class Node {
  constructor(tag) {
    this.tag = tag; this.attrs = {}; this.kids = []; this.text = ''; this.parent = null;
    this.style = { setProperty() {} };
    this.classList = { add() {}, contains: () => false };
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

const LATE = '2026-01-02T23:30:00Z';
const RUNS = [{ name: 'DEMO-001', url: '/runs/DEMO-001/', child: false, state: 'finished', planned: 10, done: 10, failed: 0, running: 0,
  started_utc: '2026-01-02T03:30:00Z', finished_utc: LATE,
  levels: { act: 0, medicine: 0, review: 0, carrier: 0, trust: 0, info: 1 }, screened: true, lead: 'Invented lead.', top: [] }];

async function load(core) {
  const html = new Node('html'), body = new Node('body'), main = new Node('main');
  main.attrs.id = 'home';
  body.appendChild(main); html.appendChild(body);
  const location = { href: 'http://demo.invalid/', pathname: '/', hash: '', search: '', replace() {} };
  const win = {
    document: { documentElement: html, body, readyState: 'complete', hidden: false, title: '', addEventListener() {},
      querySelector: () => null,
      createElement: (t) => new Node(t), createElementNS: (ns, t) => new Node(t),
      createTextNode: (t) => { const n = new Node('#text'); n.text = String(t); return n; },
      getElementById: (id) => html.all().filter((n) => n.attrs.id === id)[0] || null },
    location, name: '', scrollY: 0, scrollTo() {}, setInterval() { return 0; }, addEventListener() {},
    history: { replaceState() {} },
    sessionStorage: { getItem: () => null, setItem() {}, removeItem() {} },
    EventSource: function () {}, URL, Response, TextEncoder, crypto: globalThis.crypto, setTimeout() { return 0; }, clearTimeout() {}, console,
    fetch: (u) => Promise.resolve(new URL(typeof u === 'string' ? u : u.url, location.href).pathname === '/runs.json'
      ? new Response(JSON.stringify({ runs: RUNS, families: [] }), { status: 200 }) : new Response('not found', { status: 404 }))
  };
  win.window = win; win.self = win;
  vm.createContext(win);
  // The page opens at LATE.
  vm.runInContext('Date = class extends Date { constructor() { if (arguments.length) { super(...arguments); } else { super("' + LATE + '"); } } };', win);
  vm.runInContext(core, win, { filename: 'core.js' });
  vm.runInContext(HOME, win, { filename: 'home.js' });
  for (let i = 0; i < 400 && html.attrs['data-pgp-status'] !== 'ready'; i++) { await new Promise((r) => setImmediate(r)); }
  return win;
}

// zone, then what LATE is there: the hour, the short day, the day, the date of the home page.
const ZONES = [
  ['America/Los_Angeles', '15:30', '2 Jan', '2026-01-02', 'Fri, 2 Jan 2026'],
  ['Europe/Madrid', '00:30', '3 Jan', '2026-01-03', 'Sat, 3 Jan 2026'],
  ['Asia/Tehran', '03:00', '3 Jan', '2026-01-03', 'Sat, 3 Jan 2026'],
  ['UTC', '23:30', '2 Jan', '2026-01-02', 'Fri, 2 Jan 2026']
];
async function checks(core, label) {
  const before = fails;
  for (const [zone, hm, dm, day, today] of ZONES) {
    process.env.TZ = zone;
    const win = await load(core), U = win.PGPUI, all = win.document.documentElement.all();
    const at = label + ', ' + zone + ': ';
    check(at + 'the hour', U.hm(LATE), hm);
    check(at + 'the short day', U.dm(LATE), dm);
    check(at + 'the day', U.day(LATE), day);
    check(at + 'a plain day stays that day', U.day('2026-01-02') + ' ' + U.dm('2026-01-02'), '2026-01-02 2 Jan');
    check(at + 'no time gives no text', U.day(null) + U.day(''), '');
    const line = all.filter((n) => n.attrs.class === 'dateline')[0];
    check(at + 'the home page shows the reader\'s today', line && line.kids[0].textContent, today);
    check(at + 'the home page names the zone', !!line && line.textContent.includes('Times in ' + zone), true);
    const cells = all.filter((n) => n.tag === 'td').map((n) => n.textContent);
    check(at + 'the run table shows the reader\'s time', cells.includes(dm + ', ' + hm), true);
  }
  return fails - before;
}

(async () => {
  await checks(CORE, 'pages');
  const utc = CORE.replace(/\.get(Hours|Minutes|Date|Month|FullYear)\(/g, '.getUTC$1(');
  check('control: core.js reads the local clock', utc !== CORE, true);
  const before = fails;
  const red = await checks(utc, 'control on the UTC clock, must fail');
  fails = before;
  check('control: the checks fail on a core.js that reads the UTC clock', red > 0, true);
  console.log(fails ? fails + ' failed' : 'all passed');
  process.exit(fails ? 1 : 0);
})();
