// The ledger tiles of a person's page name each gene once, with a count (assets/live/core.js findingNames,
// used by assets/live/person.js). Node only: core.js runs in a vm context that stands in for the browser
// window, on invented findings (no real data).
//
// Checks:
//   1. Two findings in one gene (a small variant and a deletion) read "GENE (2)", never "GENE, GENE".
//   2. Names keep their first order and the limit counts names, not findings.
//   3. Findings with neither gene nor title give no name, so the tile falls back to its own words.
//   4. person.js builds the ledger tile words with findingNames.
//
// Run: node tests/live/finding_names.js [DIR], DIR holding assets/live (default: this repo).
'use strict';
const fs = require('fs');
const path = require('path');
const vm = require('vm');

const REPO = path.resolve(process.argv[2] || path.join(__dirname, '..', '..'));
const CORE = fs.readFileSync(path.join(REPO, 'assets/live/core.js'), 'utf8');
const PERSON = fs.readFileSync(path.join(REPO, 'assets/live/person.js'), 'utf8');
let fails = 0;
function check(desc, ok, detail) {
  console.log((ok ? 'PASS ' : 'FAIL ') + desc + (ok || detail === undefined ? '' : ' -- ' + String(detail).slice(0, 400)));
  if (!ok) { fails++; }
}

class Node {
  constructor(tag) { this.tag = tag; this.attrs = {}; this.kids = []; this.style = { setProperty() {} }; this.classList = { add() {}, remove() {}, contains: () => false }; }
  setAttribute(k, v) { this.attrs[k] = String(v); }
  getAttribute(k) { return k in this.attrs ? this.attrs[k] : null; }
  appendChild(c) { this.kids.push(c); return c; }
  addEventListener() {}
  querySelectorAll() { return []; }
  querySelector() { return null; }
}
const html = new Node('html'), body = new Node('body');
html.appendChild(body);
const win = {
  document: { documentElement: html, body, readyState: 'complete', hidden: false, title: '', addEventListener() {},
      querySelector: () => null, // core.js reads the masthead and the demo band; this page has neither
    createElement: (t) => new Node(t), createElementNS: (ns, t) => new Node(t), createTextNode: () => new Node('#text'),
    getElementById: () => null },
  location: { href: 'http://demo.invalid/', pathname: '/', hash: '', search: '', replace() {} },
  name: '', scrollY: 0, scrollTo() {}, setInterval() { return 0; }, addEventListener() {}, history: { replaceState() {} },
  sessionStorage: { getItem: () => null, setItem() {}, removeItem() {} },
  EventSource: function () {}, URL, Response, TextEncoder, crypto: globalThis.crypto, setTimeout() { return 0; }, clearTimeout() {}, console,
  fetch: () => Promise.resolve(new Response('not found', { status: 404 }))
};
win.window = win; win.self = win;
vm.createContext(win);
vm.runInContext(CORE, win, { filename: 'core.js' });
const names = win.PGPUI && win.PGPUI.findingNames;

check('core.js gives findingNames', typeof names === 'function');
if (typeof names === 'function') {
  const two = names([{ gene: 'DEMO1', title: 'A small variant' }, { gene: 'DEMO1', title: 'A deletion' }], 2);
  check('two findings in one gene read once, with their count', two === 'DEMO1 (2)', two);
  const three = names([{ gene: 'DEMO1' }, { gene: 'DEMO2' }, { gene: 'DEMO1' }, { gene: 'DEMO3' }], 2);
  check('names keep their order and the limit counts names', three === 'DEMO1 (2), DEMO2', three);
  const titled = names([{ title: 'Invented finding' }], 2);
  check('a finding with no gene is named by its title', titled === 'Invented finding', titled);
  const none = names([{}, { gene: '' }], 2);
  check('findings with neither gene nor title give no name', none === '', JSON.stringify(none));
}
check('person.js builds the ledger words with findingNames', /U\.findingNames\(fs\.filter\(/.test(PERSON));
console.log(fails ? fails + ' failed' : 'all passed');
process.exit(fails ? 1 : 0);
