// Run with node tests/live/search_focus.js. The dropdown in live.css needs
// :focus-within, so replacing a focused suggestion must keep focus in the search.
'use strict';
const assert = require('node:assert/strict');
const fs = require('node:fs');
const path = require('node:path');
const vm = require('node:vm');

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
