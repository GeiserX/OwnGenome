// Run the live refresh, results load and notice/card rendering in one open page.
'use strict';
const assert = require('node:assert/strict');
const fs = require('node:fs');
const path = require('node:path');
const vm = require('node:vm');

const root = path.resolve(process.argv[2] || path.join(__dirname, '../..'));
function source(name, start, end) {
  const text = fs.readFileSync(path.join(root, 'assets/live', name), 'utf8');
  const a = text.indexOf(start);
  const b = text.indexOf(end, a + start.length);
  assert(a >= 0 && b > a, 'production functions are present');
  return text.slice(a, b);
}
const fetchAndDraw = source('person.js', '  function load() {', '  // Every fold')
  + source('person.js', '  function drawSections() {', '  // --- the lead');
const refresh = source('live.js', '  var timer = null;', '  // --- replay');
const notice = 'The saved summary could not be read.';
const panel = { textContent: '', querySelectorAll: () => [] };
const run = { state: 'running' };
const steps = [{ step: '06', state: 'done' }];
let revision = 1;
let stateFetches = 0;
let resultFetches = 0;
const intervals = [];
const context = {
  panel, replay: false, results: null, state: null, fetchedFor: null,
  resultsKey: null, unloaded: false, last: null,
  doneSet: () => '06', route() {},
  redraw() { context.drawSections(); },
  el(tag, attrs, text) { return { tag, textContent: text || '', querySelectorAll: () => [] }; },
  add(parent, ...nodes) { parent.textContent += nodes.map((n) => n.textContent || '').join(''); return parent; },
  sectionsList: () => [{ n: 1, key: 'quality', question: '' }],
  sectionHead: () => ({ querySelector: () => ({}) }),
  sectionFolds: () => false,
  sectionBody: () => ({ textContent: context.results.chapters[0].sections[0].title }),
  root: { setAttribute() {} }, document: { dispatchEvent() {} }, CustomEvent: function () {},
  setInterval(fn) { intervals.push(fn); }, setTimeout() {}, clearTimeout() {},
  EventSource: function () {},
  show(state) { context.state = state; context.last = state; context.load(); },
  fetch() {
    stateFetches++;
    return Promise.resolve({ ok: true, json: () => Promise.resolve({ run, steps, results_stamp: 'unchanged', results_revision: revision }) });
  },
  U: { getJSON(url) {
    assert.equal(url, 'results.json');
    resultFetches++;
    return Promise.resolve(revision === 1
      ? { chapters: [], note: notice }
      : { chapters: [{ sections: [{ title: 'Gene callability' }] }] });
  } }
};
vm.createContext(context);
vm.runInContext(fetchAndDraw + refresh, context);
const settle = () => new Promise((resolve) => setImmediate(resolve));
(async () => {
  context.live();
  await settle();
  assert.equal(panel.textContent, notice);
  assert.equal(resultFetches, 1);
  revision++;
  // A trace arrives without a weblog message. Exercise the live state refresh
  // trigger and then the results fetch independently in the same page context.
  for (const refresh of intervals) { refresh(); }
  await settle();
  const polled = stateFetches > 1;
  if (!polled) { context.refresh(); await settle(); }
  assert.equal(panel.textContent, 'Gene callability', 'revision must replace the notice with cards');
  assert.equal(resultFetches, 2);
  assert(polled, 'a silent trace update must be seen without a weblog message');
  context.refresh();
  await settle();
  assert.equal(resultFetches, 2, 'an unchanged revision reuses the rendered results');
})().catch((error) => { console.error(error); process.exitCode = 1; });
