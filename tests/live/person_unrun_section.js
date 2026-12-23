// An empty section 1 to 4 of the person page says "No finding in what these steps assessed" only when a card
// that can add a finding there ran (assets/live/person.js sectionBody). With no such card it says the section
// was not assessed in this run, and names a step that failed. Node only: core.js and person.js run in a vm
// context that stands in for the browser window, with a small DOM, on an invented finished run (DEMO-001, no
// real data).
//
// Checks, on section 2 (Medicines) and section 1 (To act on):
//   1. A ClinVar-only run (the medicine card was never made): section 2 is not assessed, section 1 is clear.
//   2. The medicine step failed: section 2 is not assessed and names the failed card.
//   3. The medicine step ran and found nothing: section 2 says no finding, and names the card.
//   4. Every clinical step failed: section 1 is not assessed and names the failed card.
//   5. The ClinVar screen ran and its card moved to section 4 with a review finding: an empty section 1
//      still says no finding and names the screen.
//   6. Its card moved to section 1 with a finding to act on: an empty section 4 says the same.
//   7. A step ended but its result cannot be read (card state failed): its card is not named as assessed, alone
//      or beside cards that were read, and does not say "No P/LP match" beside its read error.
//   8. Structural variants were called (step 04) but AnnotSV (step 05) failed or was skipped: the card is not
//      named as assessed. With AnnotSV read it is, and its class 4 row shows as a finding.
//
// Run: node tests/live/person_unrun_section.js [DIR], DIR holding assets/live (default: this repo).
'use strict';
const fs = require('fs');
const path = require('path');
const vm = require('vm');

const REPO = path.resolve(process.argv[2] || path.join(__dirname, '..', '..'));
const CORE = fs.readFileSync(path.join(REPO, 'assets/live/core.js'), 'utf8');
const PERSON = fs.readFileSync(path.join(REPO, 'assets/live/person.js'), 'utf8');
const CLEAR = 'No finding in what these steps assessed.';
let fails = 0;
function check(desc, ok, detail) {
  console.log((ok ? 'PASS ' : 'FAIL ') + desc + (ok || !detail ? '' : ' -- ' + String(detail).slice(0, 600)));
  if (!ok) { fails++; }
}

// --- a small DOM: enough for el/add/svg, textContent, attributes and folds --------------------------------
class Node {
  constructor(tag) {
    this.tag = tag; this.attrs = {}; this.kids = []; this.text = ''; this.listeners = {}; this.parent = null; this.open = false;
    this.style = { setProperty() {} };
    this.classList = { add: (c) => { this.attrs.class = ((this.attrs.class || '') + ' ' + c).trim(); }, remove() {}, toggle() {}, contains: () => false };
  }
  setAttribute(k, v) { this.attrs[k] = String(v); }
  getAttribute(k) { return k in this.attrs ? this.attrs[k] : null; }
  hasAttribute(k) { return k in this.attrs; }
  removeAttribute(k) { delete this.attrs[k]; }
  get id() { return this.attrs.id || ''; }
  set id(v) { this.attrs.id = String(v); }
  get className() { return this.attrs.class || ''; }
  set className(c) { this.attrs.class = c; }
  get parentElement() { return this.parent; }
  get firstChild() { return this.kids[0] || null; }
  get children() { return this.kids.filter((k) => k.tag !== '#text'); }
  get childNodes() { return this.kids; }
  get attributes() { return Object.keys(this.attrs).map((name) => ({ name, value: this.attrs[name] })); }
  appendChild(c) { if (c.parent) { c.remove(); } c.parent = this; this.kids.push(c); return c; }
  insertBefore(c, ref) { if (!ref) { return this.appendChild(c); } if (c.parent) { c.remove(); } c.parent = this; this.kids.splice(this.kids.indexOf(ref), 0, c); return c; }
  removeChild(c) { c.remove(); return c; }
  remove() { if (this.parent) { this.parent.kids = this.parent.kids.filter((k) => k !== this); this.parent = null; } }
  replaceWith(o) { const p = this.parent, i = p.kids.indexOf(this); o.parent = p; p.kids[i] = o; this.parent = null; }
  replaceChildren(...cs) { this.kids = []; cs.forEach((c) => this.appendChild(c)); }
  addEventListener(k, f) { (this.listeners[k] = this.listeners[k] || []).push(f); }
  removeEventListener() {}
  closest() { return null; }
  scrollIntoView() {}
  focus() {}
  getBoundingClientRect() { return { top: 0, left: 0, width: 0, height: 0 }; }
  get textContent() { return this.tag === '#text' ? this.text : this.kids.map((k) => k.textContent).join(''); }
  set textContent(t) { this.kids = []; if (this.tag === '#text') { this.text = String(t); } else if (t !== '') { const n = new Node('#text'); n.text = String(t); this.appendChild(n); } }
  all() { return [this].concat(...this.kids.map((k) => k.all())); }
  // tag, [attr], [attr=value] or #id: what the page asks for.
  querySelectorAll(sel) {
    const id = /^#([a-z0-9-]+)$/i.exec(sel);
    if (id) { return this.all().slice(1).filter((n) => n.attrs.id === id[1]); }
    const m = /^([a-z0-9]*)(?:\[([a-z-]+)(?:=["']?([^\]"']+)["']?)?\])?$/.exec(sel);
    if (!m) { return []; }
    return this.all().slice(1).filter((n) => (!m[1] || n.tag === m[1]) && (!m[2] || (m[2] in n.attrs && (m[3] === undefined || n.attrs[m[2]] === m[3]))));
  }
  querySelector(sel) { return this.querySelectorAll(sel)[0] || null; }
}

const IDS = ['avatar-slot', 'bignum', 'crumbs', 'home-crumb', 'kicker', 'lead-slot', 'live-badge', 'person-line', 'progress-fold',
  'progress-q', 'rail', 'results', 'run-lede', 'run-name', 'runhero', 'running-list', 'running-now', 'stepbar', 'stepkey', 'strip',
  'strip-text', 'tabbar', 'timing'];

// --- one page load: the window, core.js, then person.js with the run's state and results -------------------
async function load(results, steps) {
  const html = new Node('html'), body = new Node('body');
  html.appendChild(body);
  IDS.forEach((id) => { const n = new Node('div'); n.attrs.id = id; body.appendChild(n); });
  const location = { href: 'http://demo.invalid/runs/DEMO-001/', pathname: '/runs/DEMO-001/', hash: '', search: '', replace() {}, reload() {} };
  const store = {};
  let plugin = null;
  const win = {
    document: { documentElement: html, body, readyState: 'complete', hidden: false, title: '', addEventListener() {}, dispatchEvent() {},
      createElement: (t) => new Node(t), createElementNS: (ns, t) => new Node(t), createDocumentFragment: () => new Node('#fragment'),
      createTextNode: (t) => { const n = new Node('#text'); n.text = String(t); return n; },
      getElementById: (id) => html.all().filter((n) => n.attrs.id === id)[0] || null,
      querySelector: (s) => html.querySelector(s), querySelectorAll: (s) => html.querySelectorAll(s) },
    location, name: '', scrollY: 0, scrollTo() {}, setInterval() { return 0; }, clearInterval() {}, addEventListener() {},
    requestAnimationFrame: (f) => setTimeout(f, 0), getComputedStyle: () => ({ getPropertyValue: () => '' }),
    history: { replaceState() {} },
    sessionStorage: { getItem: (k) => store[k] || null, setItem: (k, v) => { store[k] = String(v); }, removeItem: (k) => { delete store[k]; } },
    localStorage: { getItem: () => null, setItem() {}, removeItem() {} },
    EventSource: function () {}, CustomEvent: function (type) { this.type = type; }, URL, Response, TextEncoder, crypto: globalThis.crypto, setTimeout, clearTimeout, console,
    fetch: () => Promise.resolve(new Response('not found', { status: 404 }))
  };
  win.window = win; win.self = win;
  vm.createContext(win);
  vm.runInContext(CORE, win, { filename: 'core.js' });
  win.PGP = { register: (p) => { plugin = p; } };
  vm.runInContext(PERSON, win, { filename: 'person.js' });
  const state = { run: { state: 'finished' }, steps: steps.map((s) => ({ step: s[0], state: s[1], label: 'step ' + s[0] })) };
  await plugin.onState(state, Promise.resolve(results));
  return win;
}
function section(win, n) {
  const sec = win.document.getElementById('results').all().filter((x) => x.attrs.id === 's' + n)[0];
  return sec ? sec.textContent : '';
}

// --- the invented run --------------------------------------------------------------------------------------
const CLINVAR = { id: 'clinvar', chapter: 'clinical', title: 'ClinVar screen', steps: [23], state: 'ok', headline: 'Invented.' };
const PGX = (state) => ({ id: 'pgx', chapter: 'medicines', title: 'Medicine genes', steps: [30], state, headline: 'Invented.' });
function results(pgxState, clinvarSection) {
  const journal = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10].map((n) => ({ n, title: 'Section ' + n, cards: [], findings: [] }));
  journal[1].cards = ['pgx'];
  journal[(clinvarSection || 8) - 1].cards = ['clinvar'];
  return { chapters: [{ id: 'clinical', title: 'Clinical', sections: [CLINVAR] }, { id: 'medicines', title: 'Medicines', sections: [PGX(pgxState)] }],
    journal, findings: [], levels: {}, lead: [] };
}

// A run whose clinical cards are the given ones, all in section 8, with the findings given in section 4.
function clinical(cards, findings) {
  const doc = results('missing');
  doc.chapters[0].sections = cards;
  doc.journal[7].cards = cards.map((c) => c.id);
  doc.findings = findings || [];
  doc.journal[3].findings = doc.findings.map((f) => f.id);
  return doc;
}
const NOTE = 'ClinVar screen: could not be read: invented reason';
const UNREAD = { id: 'clinvar', chapter: 'clinical', title: 'ClinVar screen and hits', steps: ['06'], state: 'failed', level: 'review',
  attention: true, notes: [NOTE], empty_text: 'No P/LP match in this ClinVar file at the call floor.' };
const CPSR = { id: 'cpsr', chapter: 'clinical', title: 'CPSR', steps: ['17'], state: 'ran', headline: 'Invented.' };
const SV = (extra) => Object.assign({ id: 'structural-variants', chapter: 'clinical', title: 'Structural variants', steps: ['04', '05'],
  state: 'ran', headline: 'Invented.' }, extra);
const UNREAD_TEXT = 'Not assessed in this run: ClinVar screen and hits could not be read.';
const SV_TEXT = 'Structural variants: called, not classified (AnnotSV has no result).';
const assessed = (text) => (/Assessed: ([^.]*)\./.exec(text) || ['', ''])[1];

(async () => {
  // 1. ClinVar-only: the medicine card was never made (no step 30 in the run).
  let win = await load(results('missing'), [[23, 'done']]);
  let s2 = section(win, 2), s1 = section(win, 1);
  check('ClinVar-only run: section 2 does not say no finding', s2 && s2.indexOf(CLEAR) < 0, s2);
  check('ClinVar-only run: section 2 says it was not assessed', /Not assessed in this run/.test(s2), s2);
  check('ClinVar-only run: section 1 says no finding and names the ClinVar screen', s1.indexOf(CLEAR) >= 0 && /Assessed: ClinVar screen/.test(s1), s1);
  // 2. The medicine step failed.
  win = await load(results('ok'), [[23, 'done'], [30, 'failed']]);
  s2 = section(win, 2);
  check('failed medicine step: section 2 does not say no finding', s2.indexOf(CLEAR) < 0 && /Not assessed in this run/.test(s2), s2);
  check('failed medicine step: section 2 names the failed card', /Medicine genes failed/.test(s2), s2);
  // 3. The medicine step ran and found nothing.
  win = await load(results('ok'), [[23, 'done'], [30, 'done']]);
  s2 = section(win, 2);
  check('completed medicine step: section 2 says no finding and names the card', s2.indexOf(CLEAR) >= 0 && /Assessed: Medicine genes/.test(s2), s2);
  // 4. Every clinical step failed.
  win = await load(results('ok'), [[23, 'failed'], [30, 'done']]);
  s1 = section(win, 1);
  check('failed clinical step: section 1 does not say no finding', s1 && s1.indexOf(CLEAR) < 0 && /Not assessed in this run/.test(s1), s1);
  check('failed clinical step: section 1 names the failed card', /ClinVar screen failed/.test(s1), s1);
  // 5. The screen ran; its card sits in section 4, where a review finding moved it.
  win = await load(results('ok', 4), [[23, 'done'], [30, 'done']]);
  s1 = section(win, 1);
  check('ClinVar card moved to section 4: section 1 says no finding and names the screen',
    s1.indexOf(CLEAR) >= 0 && /Assessed: ClinVar screen/.test(s1) && !/Not assessed/.test(s1), s1);
  // 6. Its card sits in section 1, where a finding to act on moved it.
  win = await load(results('ok', 1), [[23, 'done'], [30, 'done']]);
  const s4 = section(win, 4);
  check('ClinVar card moved to section 1: section 4 says no finding and names the screen',
    s4.indexOf(CLEAR) >= 0 && /Assessed: ClinVar screen/.test(s4) && !/Not assessed/.test(s4), s4);
  // 7. The step ended, its result cannot be read.
  win = await load(clinical([UNREAD]), [['06', 'done']]);
  s1 = section(win, 1);
  check('unread ClinVar screen alone: section 1 does not say no finding', s1.indexOf(CLEAR) < 0 && !assessed(s1), s1);
  check('unread ClinVar screen alone: section 1 says it could not be read', s1.indexOf(UNREAD_TEXT) >= 0, s1);
  let s8 = section(win, 8);
  check('unread ClinVar screen: its card keeps the reason', s8.indexOf(NOTE) >= 0, s8);
  check('unread ClinVar screen: its card does not say no P/LP match, nor its line no finding',
    s8.indexOf('No P/LP match') < 0 && s8.indexOf(CLEAR) < 0, s8);
  win = await load(clinical([UNREAD, CPSR]), [['06', 'done'], ['17', 'done']]);
  for (const n of [1, 4]) {
    const t = section(win, n);
    check('unread ClinVar screen beside CPSR: section ' + n + ' names CPSR alone as assessed',
      t.indexOf(CLEAR) >= 0 && assessed(t) === 'CPSR', t);
    check('unread ClinVar screen beside CPSR: section ' + n + ' says it could not be read', t.indexOf(UNREAD_TEXT) >= 0, t);
  }
  win = await load(clinical([Object.assign({}, UNREAD, { state: 'ran', notes: [], attention: false }), CPSR]), [['06', 'done'], ['17', 'done']]);
  check('control, ClinVar screen read: its card says no P/LP match', section(win, 8).indexOf('No P/LP match') >= 0, section(win, 8));
  check('control, ClinVar screen read: section 1 names both', assessed(section(win, 1)) === 'ClinVar screen and hits, CPSR', section(win, 1));
  // 8. Structural variants without and with an AnnotSV result.
  const noClass = 'called, not classified (AnnotSV has no result)';
  for (const [how, state] of [['failed', 'part'], ['skipped', 'incomplete']]) {
    win = await load(clinical([SV({ state, unassessed: noClass })]), [['04', 'done'], ['05', how]]);
    for (const n of [1, 4]) {
      const t = section(win, n);
      check('AnnotSV ' + how + ': section ' + n + ' does not name structural variants as assessed',
        t.indexOf(CLEAR) < 0 && !assessed(t) && t.indexOf(SV_TEXT) >= 0, t);
    }
    win = await load(clinical([SV({ state, unassessed: noClass }), CPSR]), [['04', 'done'], ['05', how], ['17', 'done']]);
    s1 = section(win, 1);
    check('AnnotSV ' + how + ' beside CPSR: section 1 names CPSR alone as assessed', assessed(s1) === 'CPSR' && s1.indexOf(SV_TEXT) >= 0, s1);
  }
  win = await load(clinical([SV({ state: 'incomplete' })]), [['04', 'done'], ['05', 'done']]);
  s1 = section(win, 1);
  check('control, AnnotSV read with no row and one caller missing: structural variants are assessed',
    s1.indexOf(CLEAR) >= 0 && assessed(s1) === 'Structural variants', s1);
  win = await load(clinical([SV({})], [{ id: 'f1', card: 'structural-variants', level: 'review', title: 'Invented class 4 deletion', evidence: [] }]),
    [['04', 'done'], ['05', 'done']]);
  check('control, AnnotSV with one class 4 row: section 4 shows it', section(win, 4).indexOf('Invented class 4 deletion') >= 0, section(win, 4));
  console.log(fails ? fails + ' check(s) failed' : 'All checks passed.');
  process.exit(fails ? 1 : 0);
})().catch((e) => { console.log('FAIL ' + (e && e.stack || e)); process.exit(1); });
