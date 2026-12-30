// The family page keeps a child's closed de novo and compound-het rows off the page (assets/live/core.js
// projectFamily, assets/live/family-page.js). Node only: core.js and family-page.js run in a vm context that
// stands in for the browser window, with a small DOM, on an invented family (DEMO-FAMILY names, no real data).
//
// The family: DEMO-001 and DEMO-002, their son DEMO-003 (one result to act on, in KCNH2), his partner DEMO-004
// and their daughter DEMO-005 (no result to act on). Checks:
//   1. While DEMO-003's result is closed, neither his trio rows nor DEMO-005's (read against his genome) reach
//      the family view or the page, and the page is the same with or without those rows: no count, no heading.
//   2. Opened on the page with its button, both children's rows show.
//   3. With no result to act on, every row shows, and the couple's line names the partners' measured relatedness
//      (third degree here) and the broader (tier 4) carrier testing ACMG suggests for related partners.
//   4. The gate's text never says the closed results are to act on in adult life.
//   5. Step 38's warning for DEMO-003 and his sister DEMO-006, declared full siblings with a parent and child's
//      opposite homozygotes, shows with its reason (the 1% cut is not validated for siblings) in the grid cell,
//      the list of pairs and the table, and the summary sends the reader to chapter II.
//   6. The side-by-side table's blood group caveat (family.json side_by_side.caveat) shows under a table with a
//      blood group row, and not when the only blood group value is the closed child's.
//   7. The side-by-side table prints the note its haplogroup rows carry (a haplogroup follows one line of
//      ancestry only), and not the note of a row only the closed DEMO-003 has a value in. With nobody closed, a
//      row of no-calls prints none either, and one called member brings the note once.
//   8. An error answer to the page's refresh takes the family off the page, and the same family is drawn again after it.
// Controls: the same checks on a core.js with the trio rule cut out must fail, and the sibling checks on a
// family-page.js that drops the reason from the list of pairs must fail.
//
// Run: node tests/live/family_hide_closed.js [DIR], DIR holding assets/live (default: this repo).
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
function load(core, files, page) {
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
    location, name: '', scrollY: 0, scrollTo() {}, setInterval(f) { win.refresh = f; return 0; }, addEventListener() {},
    history: { replaceState() {} },
    sessionStorage: { getItem: (k) => store[k] || null, setItem: (k, v) => { store[k] = String(v); }, removeItem: (k) => { delete store[k]; } },
    EventSource: function () {}, URL, Response, TextEncoder, crypto: globalThis.crypto, setTimeout, clearTimeout, console,
    fetch: (u) => {
      const p = new URL(typeof u === 'string' ? u : u.url, location.href).pathname;
      const body = files[p];
      if (body === 'no answer') { return Promise.reject(new TypeError('Failed to fetch')); }
      if (body === 500) { return Promise.resolve(new Response('family not readable\n', { status: 500 })); }
      return Promise.resolve(body === undefined ? new Response('not found', { status: 404 }) : new Response(JSON.stringify(body), { status: 200 }));
    }
  };
  win.window = win; win.self = win;
  vm.createContext(win);
  vm.runInContext(core, win, { filename: 'core.js' });
  vm.runInContext(page || PAGE, win, { filename: 'family-page.js' });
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
async function viewData(win) {
  const r = await win.fetch('/runs/DEMO-FAMILY/family.json');
  return r.json();
}

// --- the invented family ---------------------------------------------------------------------------------
const DN = (child, pos) => ({ child, chrom: 'chr3', pos: String(pos), ref: 'C', alt: 'T', child_gt: '0/1', father_gt: '0/0', mother_gt: '0/0',
  child_dp: '34', child_gq: '52', child_ab: '0.47', quality: 'high' });
const CH = (child, gene, a, b) => ({ child, gene, variant_a: a, variant_b: b, a_from: 'father', b_from: 'mother', phase: 'in trans' });
function family(rows) {
  const members = [
    { sample: 'DEMO-001', sex: 'male', father: '', mother: '', partner: 'DEMO-002', sequenced: true },
    { sample: 'DEMO-002', sex: 'female', father: '', mother: '', partner: 'DEMO-001', sequenced: true },
    { sample: 'DEMO-003', sex: 'male', father: 'DEMO-001', mother: 'DEMO-002', partner: 'DEMO-004', sequenced: true },
    { sample: 'DEMO-004', sex: 'female', father: '', mother: '', partner: 'DEMO-003', sequenced: true },
    { sample: 'DEMO-005', sex: 'female', father: 'DEMO-003', mother: 'DEMO-004', partner: '', sequenced: true }];
  const assessed = { de_novo: { assessed: true, why: 'both parents are sequenced' }, compound_het: { assessed: true, why: 'a parent is sequenced' } };
  const run = (s, child) => ({ url: '/runs/' + s + '/', state: 'finished', planned: 10, done: 10, attention: child ? null : 1, results: true, child });
  return {
    state: { kind: 'family', name: 'DEMO-FAMILY', pedigree: null, members,
      children: [{ child: 'DEMO-003', father: 'DEMO-001', mother: 'DEMO-002' }, { child: 'DEMO-005', father: 'DEMO-003', mother: 'DEMO-004' }],
      couples: [{ a: 'DEMO-003', b: 'DEMO-004', relatedness: '0.13', related_degree: 'third degree', report: null, table: null,
        screened: true, held: false, shared: 0, x_linked: 0 }], plan: [], reports: [] },
    layout: null, relationships: [], ibd_pairs: [], couples: {}, segments: {},
    de_novo: rows.de_novo, compound_het: rows.compound_het,
    trio_files: { 'de_novo.tsv': true, 'compound_het.tsv': true }, trio_file_state: { 'de_novo.tsv': 'here', 'compound_het.tsv': 'here' },
    trio_status: { 'DEMO-003': assessed, 'DEMO-005': assessed }, side_by_side: null,
    runs: { 'DEMO-001': run('DEMO-001', false), 'DEMO-002': run('DEMO-002', false), 'DEMO-003': run('DEMO-003', true),
      'DEMO-004': run('DEMO-004', false), 'DEMO-005': run('DEMO-005', true) } };
}
const ROWS = {
  de_novo: [DN('DEMO-003', 48211904), DN('DEMO-005', 51122233)],
  compound_het: [CH('DEMO-003', 'KCNH2', 'chr7:150960000:C>T', 'chr7:150962400:G>A'), CH('DEMO-005', 'G0187', 'chr7:94371020:G>A', 'chr7:94398114:T>C')]
};
// The values a row of each child would put on the page.
const SEEN = { 'DEMO-003': ['48211904', 'KCNH2', '150960000'], 'DEMO-005': ['51122233', 'G0187', '94371020'] };
const ACT = { id: 'act-kcnh2', level: 'act', gene: 'KCNH2', title: 'A change in KCNH2', detail: 'chr7:150960000 C>T', text: 'Invented.', plan: ['Invented.'] };
function files(rows, act, side) {
  const out = { '/runs/DEMO-FAMILY/family.json': family(rows) };
  if (side) { out['/runs/DEMO-FAMILY/family.json'].side_by_side = side; }
  out['/runs/DEMO-003/results.json'] = { findings: (act ? [ACT] : []).concat([{ id: 'look-1', level: 'review', gene: 'G0001', title: 'Invented' }]) };
  out['/runs/DEMO-005/results.json'] = { findings: [{ id: 'look-2', level: 'review', gene: 'G0002', title: 'Invented' }] };
  return out;
}
const NONE = { de_novo: [], compound_het: [] };
function rowsOf(d, child) { return (d.de_novo || []).concat(d.compound_het || []).filter((r) => r.child === child).length; }
function shows(text, child) { return SEEN[child].filter((v) => text.indexOf(v) >= 0); }

// --- the checks, on one core.js ------------------------------------------------------------------------------
async function closedChecks(core, label) {
  const ok = [];
  const win = load(core, files(ROWS, true));
  if (!(await settle(win))) { return [false]; }
  const p = pageOf(win), d = await viewData(win);
  ok.push(['closed: no row of DEMO-003 or DEMO-005 reaches the family view (' + label + ')',
    rowsOf(d, 'DEMO-003') === 0 && rowsOf(d, 'DEMO-005') === 0, JSON.stringify([d.de_novo, d.compound_het])]);
  ok.push(['closed: no value of their rows is on the page (' + label + ')',
    !shows(p.text, 'DEMO-003').length && !shows(p.text, 'DEMO-005').length, shows(p.text, 'DEMO-003').concat(shows(p.text, 'DEMO-005'))]);
  ok.push(['closed: no trio heading, count or row button (' + label + ')',
    !p.headings.some((h) => /De novo|Compound-het/.test(h)) && !/Show all|more rows/.test(p.text), p.headings]);
  // The couple with DEMO-003 keeps its names only: not the relatedness, which is measured from his sample.
  ok.push(['closed: the couple\'s line and the family view give no relatedness (' + label + ')',
    p.main.querySelectorAll('[data-couple]').length === 1 && !/relatedness 0\.13|third degree/i.test(p.text) &&
    d.state.couples.length === 1 && d.state.couples[0].relatedness === undefined, JSON.stringify(d.state && d.state.couples)]);
  // The page with the rows and the page without any row are the same: nothing on it says a row is there.
  const empty = load(core, files(NONE, true));
  await settle(empty);
  ok.push(['closed: the page is the same with or without their rows (' + label + ')', pageOf(empty).text === p.text,
    pageOf(empty).text.length + ' vs ' + p.text.length]);
  // The gate's own text never ties the closed results to adult life: a result to act on (KCNH2 here) can matter
  // in childhood.
  ok.push(['closed: the gate text does not say adult life (' + label + ')',
    !/adult life/.test(String(win.PGPUI.closedText)) && !/adult life/.test(p.text), win.PGPUI.closedText]);
  ok.push(['closed: DEMO-005 keeps her entry and one fixed closed line (' + label + ')',
    p.main.querySelectorAll('[data-trio=closed]').length === 1 && /DEMO-003’s report is closed/.test(p.text), p.text.slice(-400)]);
  return ok;
}
// The server gives no family while it cannot read the folder of one of its members (og-live's plugins.rs).
async function waitChecks(core) {
  const all = files(ROWS, true), url = '/runs/DEMO-FAMILY/family.json', fam = all[url];
  delete all[url];
  const win = load(core, all);
  const again = () => pageOf(win).main.querySelectorAll('button').filter((b) => b.textContent === 'Try again')[0];
  for (let i = 0; i < 400 && !again(); i++) { await tick(); }
  const none = (t) => !shows(t, 'DEMO-003').length && !shows(t, 'DEMO-005').length;
  const ok = [['no family: the page says so and has no row', !!again() && none(pageOf(win).text), pageOf(win).text]];
  if (!again()) { return ok; }
  all[url] = fam;
  again().click();
  const back = await settle(win, () => pageOf(win).main.querySelectorAll('[data-opening]').length === 1);
  ok.push(['the family is back: its closed rows stay closed until they are opened', back && none(pageOf(win).text), pageOf(win).text]);
  return ok;
}
// The same on the page's own refresh: the family that was drawn goes, and comes back with the same answer.
async function refreshChecks(core, page) {
  const all = files(ROWS, true), url = '/runs/DEMO-FAMILY/family.json', fam = all[url];
  const win = load(core, all, page);
  if (!(await settle(win))) { return [['refresh: the page loads', false]]; }
  const first = pageOf(win).text;
  const after = async (answer, until) => {
    all[url] = answer;
    win.refresh();
    for (let i = 0; i < 40 && !until(); i++) { await tick(); }
    return pageOf(win).text;
  };
  const ok = [['refresh: the family is on the page first', /DEMO-003/.test(first), first]];
  const gone = await after(500, () => /could not be loaded/.test(pageOf(win).text));
  ok.push(['refresh: an error answer takes the family off the page', /could not be loaded/.test(gone) && !/DEMO-00/.test(gone), gone]);
  const back = await after(fam, () => pageOf(win).text === first);
  ok.push(['refresh: the same family is drawn again', !/could not be loaded/.test(back) && back === first &&
    win.document.documentElement.attrs['data-pgp-status'] === 'ready', back]);
  const kept = await after('no answer', () => false);
  ok.push(['refresh: a request without an answer keeps what is shown', kept === first, kept]);
  return ok;
}
async function openedChecks(core) {
  const ok = [];
  const win = load(core, files(ROWS, true));
  await settle(win);
  const buttons = pageOf(win).main.querySelectorAll('[data-opening]');
  ok.push(['opened: DEMO-003 has one button', buttons.length === 1, buttons.length]);
  buttons.forEach((b) => b.click());
  const done = await settle(win, () => shows(pageOf(win).text, 'DEMO-003').length === 3);
  const p = pageOf(win);
  ok.push(['opened: both children\'s rows show once his result is opened', done && shows(p.text, 'DEMO-005').length === 3,
    shows(p.text, 'DEMO-003').concat(shows(p.text, 'DEMO-005'))]);
  ok.push(['opened: the closed line is gone', !p.main.querySelectorAll('[data-trio=closed]').length]);
  return ok;
}
async function noActChecks(core) {
  const win = load(core, files(ROWS, false));
  await settle(win);
  const p = pageOf(win);
  const line = (p.main.querySelectorAll('[data-couple]')[0] || { textContent: '' }).textContent;
  return [['no result to act on: every row shows', shows(p.text, 'DEMO-003').length === 3 && shows(p.text, 'DEMO-005').length === 3 &&
    p.headings.filter((h) => /De novo|Compound-het/.test(h)).length === 4, p.headings],
  // Related partners: the couple's line names the measured relatedness and the broader (tier 4) testing.
  ['open couple: its line names the measured relatedness, the degree and tier 4 testing',
    /Measured relatedness 0\.13 \(third degree\): related partners/.test(line) && /tier 4/.test(line), line]];
}
// The side-by-side table: each haplogroup row carries its note (og-live's family.rs); invented notes here.
const NOTE_MT = 'Invented mitochondrial note: one line only.', NOTE_Y = 'Invented Y note: one line only.';
const SIDE = { members: ['DEMO-001', 'DEMO-003'], rows: [
  { group: 'Haplogroups', label: 'Mitochondrial', values: ['H1', 'U5'], stale: [false, false], note: NOTE_MT, called: [true, true] },
  { group: 'Haplogroups', label: 'Y chromosome', values: ['.', 'I-M253'], stale: [false, false], note: NOTE_Y, called: [false, true] }] };
const SIDE_NO_CALL = { members: SIDE.members, rows: [Object.assign({}, SIDE.rows[1], { values: ['insufficient markers', 'I-M253'] })] };
// Two adults, so nothing is closed: no member is called, then one is. The first keeps its notes on purpose, as the
// page must not rely on the server to leave them out.
function openSide(called) {
  return { members: ['DEMO-001', 'DEMO-002'], rows: [
    { group: 'Haplogroups', label: 'Mitochondrial', values: [called ? 'H1' : '.', 'NA'], stale: [false, false], note: NOTE_MT, called: [called, false] },
    { group: 'Haplogroups', label: 'Y chromosome', values: [called ? 'I-M253' : 'insufficient markers', '.'], stale: [false, false], note: NOTE_Y, called: [called, false] }] };
}
async function openNoteChecks(core, page) {
  const out = [];
  for (const called of [false, true]) {
    const win = load(core, files(NONE, false, openSide(called)), page);
    await settle(win);
    const text = pageOf(win).text, want = called ? 1 : 0;
    out.push(['side by side, nobody closed: ' + (called ? 'one called member brings each note once' : 'no-calls alone bring no note'),
      text.indexOf(called ? 'I-M253' : 'insufficient markers') >= 0 && [NOTE_MT, NOTE_Y].every((n) => text.split(n).length - 1 === want), text.slice(-400)]);
  }
  return out;
}
async function sideChecks(core) {
  const shut = load(core, files(NONE, true, SIDE));
  await settle(shut);
  const closed = pageOf(shut).text;
  const open = load(core, files(NONE, false, SIDE));
  await settle(open);
  const all = pageOf(open).text;
  const part = load(core, files(NONE, true, SIDE_NO_CALL));
  await settle(part);
  const noCall = pageOf(part).text;
  return [['side by side: no note when the only open value is a no-call', noCall.indexOf('insufficient markers') >= 0 && noCall.indexOf(NOTE_Y) < 0, noCall.slice(-400)],
    ['side by side: the mitochondrial row\'s note shows under the table', closed.indexOf(NOTE_MT) >= 0 && all.indexOf(NOTE_MT) >= 0],
    ['side by side: the Y row\'s note shows when its row does', all.indexOf(NOTE_Y) >= 0],
    ['side by side: no note of a row only the closed DEMO-003 has', closed.indexOf(NOTE_Y) < 0 && closed.indexOf('I-M253') < 0]];
}

// Step 38's reason for declared full siblings at 0 of 12,000 opposite homozygotes (og family check).
const SIB_REASON = 'first degree, but opposite homozygotes at only 0.0% of sites, the pattern of a parent and child, who ' +
  'share an allele at every site (full siblings usually do not). The 1% cut is not validated for siblings across ' +
  'ancestry, marker coverage and related parents: check this pedigree line';
async function siblingChecks(core, page) {
  const fam = family(NONE);
  fam.state.members.push({ sample: 'DEMO-006', sex: 'female', father: 'DEMO-001', mother: 'DEMO-002', partner: '', sequenced: true });
  fam.relationships = [{ sample_a: 'DEMO-003', sample_b: 'DEMO-006', declared: 'full siblings', expected_relatedness: '0.5',
    relatedness: '0.50', ibs0: '0', ibs2: '6000', sites: '12000', verdict: 'warn', reason: SIB_REASON }];
  const all = files(NONE, false);
  all['/runs/DEMO-FAMILY/family.json'] = fam;
  const win = load(core, all, page);
  if (!(await settle(win))) { return [['siblings: the page loads', false]]; }
  const p = pageOf(win);
  const cells = p.main.querySelectorAll('td').filter((t) => /\bflag\b/.test(t.attrs.class || ''));
  const items = p.main.querySelectorAll('li').filter((l) => /\bflag\b/.test(l.attrs.class || ''));
  return [
    ['siblings: the summary sends the reader to chapter II', /Somalier’s relationship check finds a pair that differs from the family tree/.test(p.text), p.text.slice(0, 400)],
    // The grid has the pair twice, one cell each way.
    ['siblings: both grid cells of the pair are flagged warn with the reason as their title',
      cells.length === 2 && cells.every((c) => /⚑ warn/.test(c.textContent) && c.attrs.title === SIB_REASON), cells.map((c) => c.attrs.title)],
    ['siblings: the list of pairs gives the warning and its reason together',
      items.length === 1 && items[0].textContent.indexOf('⚑ warn: ' + SIB_REASON) >= 0, items.map((l) => l.textContent)],
    ['siblings: the table row keeps the verdict and the reason',
      p.main.querySelectorAll('tr').some((r) => { const t = r.kids.map((c) => c.textContent); return t.indexOf('warn') >= 0 && t.indexOf(SIB_REASON) >= 0; }), '']
  ];
}
// The side-by-side table: an invented caveat stands in for the one the server sends with the blood groups.
const BLOOD_CAVEAT = 'Invented blood group caveat: not for any decision.';
function side(abo) {
  return { members: ['DEMO-001', 'DEMO-003'], caveat: BLOOD_CAVEAT,
    rows: [{ group: 'Medicines', label: 'CYP2D6', values: ['*1/*1', '*1/*4'], stale: [false, false] },
      { group: 'Blood groups', label: 'ABO', values: abo, stale: [false, false] }] };
}
async function bloodChecks(core) {
  const ok = [];
  const shown = load(core, files(NONE, true, side(['O', 'A'])));
  await settle(shown);
  const p = pageOf(shown);
  ok.push(['side by side: the blood group caveat shows under a table with blood groups',
    p.text.indexOf(BLOOD_CAVEAT) >= 0 && p.main.querySelectorAll('[data-caveat=bloodtype]').length === 1, p.text.slice(-600)]);
  const hidden = load(core, files(NONE, true, side(['.', 'A'])));
  await settle(hidden);
  const q = pageOf(hidden);
  ok.push(['side by side: no blood group caveat when the only blood group value is the closed child\'s',
    q.text.indexOf(BLOOD_CAVEAT) < 0 && q.text.indexOf('CYP2D6') >= 0, q.text.slice(-600)]);
  return ok;
}

(async () => {
  for (const c of await siblingChecks(CORE, PAGE)) { check(c[0], c[1], c[2]); }
  const CHIP = "(c.reason ? ': ' + c.reason : '')";
  check('control: family-page.js holds the reason the sibling control cuts out, once', PAGE.split(CHIP).length === 2);
  if (PAGE.split(CHIP).length === 2) {
    const res = await siblingChecks(CORE, PAGE.replace(CHIP, "''"));
    check('control: a list of pairs without the reason fails the sibling checks', res.some((c) => !c[1]));
  }
  for (const c of await closedChecks(CORE, 'core.js')) { check(c[0], c[1], c[2]); }
  for (const c of await bloodChecks(CORE)) { check(c[0], c[1], c[2]); }
  for (const c of await waitChecks(CORE)) { check(c[0], c[1], c[2]); }
  for (const c of await refreshChecks(CORE)) { check(c[0], c[1], c[2]); }
  const TAKEN = 'function failed() {\n    drawnKey = null;';
  check('control: family-page.js holds the line the refresh control cuts out, once', PAGE.split(TAKEN).length === 2);
  check('control: a page that keeps a drawn family fails the refresh checks',
    (await refreshChecks(CORE, PAGE.replace(TAKEN, 'function failed() {\n    if (drawnKey !== null) { return; }'))).some((c) => !c[1]));
  for (const c of await openedChecks(CORE)) { check(c[0], c[1], c[2]); }
  for (const c of await noActChecks(CORE)) { check(c[0], c[1], c[2]); }
  for (const c of await sideChecks(CORE)) { check(c[0], c[1], c[2]); }
  for (const c of await openNoteChecks(CORE)) { check(c[0], c[1], c[2]); }
  const CALLED = ' && (r.called || []).some(Boolean)';
  check('control: family-page.js holds the called rule the control cuts out, once', PAGE.split(CALLED).length === 2);
  check('control: a page that prints a note without a called member fails the open checks',
    (await openNoteChecks(CORE, PAGE.replace(CALLED, ''))).some((c) => !c[1]));
  // Controls: the trio rule cut out of core.js (rows kept whoever is gated) must fail the closed checks.
  const PARENT = 'function parentGated(s) { return parentsOf(s).some(function (p) { return p && gated(p); }); }';
  const CHILD = 'copy((raw[key] || []).filter(function (r) { return !gated(r.child); }))';
  const held = CORE.split(PARENT).length === 2 && CORE.split(CHILD).length === 2;
  check('control: core.js holds the trio rule the controls cut out, once each', held);
  if (held) {
    const noParent = CORE.replace(PARENT, 'function parentGated(s) { return false; }');
    for (const [name, cut] of [['rows of a gated parent kept', noParent], ['rows of any child kept', noParent.replace(CHILD, 'copy(raw[key] || [])')]]) {
      const res = await closedChecks(cut, 'control');
      check('control: ' + name + ' fails the closed checks', res.some((c) => !c[1]));
    }
  }
  console.log(fails ? fails + ' check(s) failed' : 'All checks passed.');
  process.exit(fails ? 1 : 0);
})().catch((e) => { console.log('FAIL ' + (e && e.stack || e)); process.exit(1); });
