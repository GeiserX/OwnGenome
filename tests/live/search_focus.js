// Run with node tests/live/search_focus.js. The dropdown in live.css needs
// :focus-within, so replacing a focused suggestion must keep focus in the search.
'use strict';
const assert = require('assert/strict');
const fs = require('fs');
const path = require('path');
const vm = require('vm');

class Element {
  constructor(tag) {
    this.tag = tag;
    this.children = [];
    this.events = {};
    this.value = '';
  }
  setAttribute(name, value) { this[name] = value; }
  removeAttribute(name) { delete this[name]; }
  addEventListener(name, fn) { this.events[name] = fn; }
  appendChild(child) { this.children.push(child); return child; }
  focus() { document.activeElement = this; }
  contains(node) { return this === node || this.children.some(child => child.contains(node)); }
  set textContent(text) {
    // Removing a focused descendant drops focus from the search slot.
    if (this.children.some(child => child.contains(document.activeElement))) { document.activeElement = null; }
    this.children = [];
    this.text = text;
  }
  find(tag) {
    if (this.tag === tag) { return this; }
    for (const child of this.children) {
      const found = child.find(tag);
      if (found) { return found; }
    }
  }
}

const document = {
  events: {},
  addEventListener(name, fn) { this.events[name] = fn; },
  documentElement: new Element('html'),
  createElement: tag => new Element(tag),
  createTextNode: () => new Element('#text'),
  getElementById: id => id === 'results' ? new Element('section') : null,
};
let plugin;
const window = {
  PGP: { register(p) { plugin = p; } },
  PGPUI: { filteredResults: () => false, reportLink: attrs => Object.assign(new Element('a'), attrs) },
};
const file = path.resolve(__dirname, '../../assets/live/plugins/search.js');
vm.runInNewContext(fs.readFileSync(file, 'utf8'), { window, document }, { filename: file });

const box = new Element('section');
plugin.panel(box);
const hit = { section: 'demo', title: 'Demo section', step: 1, count: 1, mentions: [{ text: 'DEMO' }] };
plugin.onState({ plugins: { search: { data: { terms: { DEMO: [hit] } } } } });
const input = box.find('input');
input.focus();
input.value = 'de';
input.events.input();
const suggestion = box.find('button');
assert.equal(suggestion.text, 'DEMO');
suggestion.focus();
suggestion.events.click();
assert.equal(input.value, 'DEMO');
assert.equal(box.find('a').href, '#s/demo');
assert.ok(!box.contains(suggestion), 'the selected suggestion was replaced');
assert.ok(document.activeElement === input, 'the new results must stay open with focus on the search field');

// On a page that keeps results closed the status counts only the terms it
// shows, so a closed result changes no word on it.
const other = Object.assign({}, hit, { section: 'other', veil: 'closed-1' });
const status = () => box.children.find(child => child['class'] === 'muted search-status').text;
const load = terms => plugin.onState({ plugins: { search: { data: { terms } } } });
const count = n => `${n} genes and rsIDs in these results. Typing searches them here, in this browser.`;
const without = { DEMO: [hit] };
const withClosed = { DEMO: [hit, other], CLOSEDGENE: [other], rs1: [other] };
load(withClosed);
assert.equal(status(), count(3));
// Before the results answer, every hit is closed.
window.PGP.searchHidden = () => true;
for (const terms of [without, withClosed]) {
  load(terms);
  assert.equal(status(), count(0));
}
// Then only the tagged ones are.
window.PGP.searchHidden = (section, anchor, tag) => section === null || !!tag;
for (const terms of [without, withClosed]) {
  load(terms);
  assert.equal(status(), count(1));
}
// The index can arrive first: the page counts again when it has drawn the
// results, and still leaves the closed terms out.
window.PGP.searchHidden = () => true;
load(withClosed);
assert.equal(status(), count(0));
window.PGP.searchHidden = (section, anchor, tag) => section === null || !!tag;
document.events['pgp:cards']?.();
assert.equal(status(), count(1), 'the results drawn after the index are counted');
// The count follows the page when the reader opens them.
window.PGP.searchHidden = () => false;
plugin.onState({ plugins: { search: { data: { terms: withClosed } } } });
assert.equal(status(), count(3));

// A closed term takes no place among the 20 suggestions: the list is the
// same with and without it.
const letters = Array.from({ length: 20 }, (_, i) => `A${String(i + 1).padStart(2, '0')}`);
const shown = Object.fromEntries(letters.map(term => [term, [hit]]));
const buttons = node => [].concat(node.tag === 'button' ? [node.text] : [], ...node.children.map(buttons));
const suggested = (terms, hidden) => {
  window.PGP.searchHidden = hidden;
  load(terms);
  input.value = 'a';
  input.events.input();
  return buttons(box);
};
const veiled = (section, anchor, tag) => section === null || !!tag;
assert.deepEqual(suggested(shown, veiled), letters);
assert.deepEqual(suggested({ A00: [other], ...shown }, veiled), letters);
assert.deepEqual(suggested({ A00: [other], ...shown }, () => false), ['A00', ...letters.slice(0, 19)]);
