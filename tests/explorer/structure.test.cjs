'use strict';
const test = require('node:test');
const assert = require('node:assert/strict');
const fs = require('node:fs');
const path = require('node:path');
const vm = require('node:vm');
const P = require('../../assets/live/explorer-protein.js');

const structureSrc = fs.readFileSync(
  path.join(__dirname, '../../assets/live/explorer-structure.js'),
  'utf8'
);

function createDom(mode = 'live') {
  const doc = {
    documentElement: { dataset: { mode } },
    activeElement: null,
    createTextNode(text) {
      return { nodeType: 3, textContent: String(text), parentNode: null };
    },
    createElement(tag) {
      const attrs = new Map();
      const listeners = new Map();
      const node = {
        nodeType: 1,
        tagName: tag.toUpperCase(),
        children: [],
        parentNode: null,
        hidden: false,
        value: '',
        _text: '',
        get isConnected() {
          let cur = this;
          while (cur) {
            if (cur === doc.body) return true;
            cur = cur.parentNode;
          }
          return false;
        },
        get textContent() {
          return this.children.length
            ? this.children.map(c => c.textContent).join('')
            : this._text;
        },
        set textContent(v) {
          this.children.forEach(c => { c.parentNode = null; });
          this.children = [];
          this._text = String(v);
        },
        setAttribute(k, v) {
          if (k === 'hidden') this.hidden = true;
          attrs.set(k, String(v));
        },
        getAttribute(k) { return attrs.has(k) ? attrs.get(k) : null; },
        removeAttribute(k) {
          if (k === 'hidden') this.hidden = false;
          attrs.delete(k);
        },
        appendChild(child) {
          child.parentNode = this;
          this.children.push(child);
          return child;
        },
        replaceChildren(...nodes) {
          this.children.forEach(c => { c.parentNode = null; });
          this.children = [];
          for (const n of nodes) this.appendChild(n);
        },
        contains(target) {
          if (target === this) return true;
          return this.children.some(c => c.nodeType === 1 && c.contains(target));
        },
        focus() { doc.activeElement = this; },
        addEventListener(type, fn) {
          if (!listeners.has(type)) listeners.set(type, []);
          listeners.get(type).push(fn);
        },
        dispatchEvent(event) {
          event.target = this;
          event.defaultPrevented = false;
          event.preventDefault = () => { event.defaultPrevented = true; };
          for (const fn of listeners.get(event.type) || []) fn(event);
          return !event.defaultPrevented;
        },
        click() { this.dispatchEvent({ type: 'click' }); },
        findAll(pred, out = []) {
          if (pred(this)) out.push(this);
          for (const c of this.children) if (c.nodeType === 1) c.findAll(pred, out);
          return out;
        }
      };
      return node;
    }
  };
  doc.body = doc.createElement('body');
  const el = (tag, attrs, text) => {
    const e = doc.createElement(tag);
    for (const [k, v] of Object.entries(attrs || {})) {
      if (v !== null && v !== undefined && v !== false) e.setAttribute(k, v);
    }
    if (text !== undefined && text !== null) e.textContent = String(text);
    return e;
  };
  const add = (parent, ...children) => {
    for (const c of children) {
      if (c === null || c === undefined || c === false) continue;
      parent.appendChild(typeof c === 'string' ? doc.createTextNode(c) : c);
    }
    return parent;
  };
  return { doc, PGPUI: { el, add } };
}

function loadStructure({ mode = 'live', build = 'GRCh38', fetchImpl = async () => ({ ok: false }) } = {}) {
  const { doc, PGPUI } = createDom(mode);
  const window = { PGPUI, PGPProtein: P, PGPOrbit: () => null };
  const context = vm.createContext({
    window,
    document: doc,
    fetch: fetchImpl,
    AbortController,
    console
  });
  vm.runInContext(structureSrc, context, { filename: 'explorer-structure.js' });
  const dialog = doc.createElement('dialog');
  const layout = doc.createElement('div');
  const host = doc.createElement('section');
  PGPUI.add(doc.body, PGPUI.add(dialog, PGPUI.add(layout, host)));
  const structure = window.PGPStructure(dialog, layout, build);
  return { doc, dialog, layout, host, structure };
}

test('structure offer deduplicates parenthesized and padded HGVSp candidates by canonical change', () => {
  const { host, structure } = loadStructure();
  const id = 'variant-2-123-g-a';
  const record = {
    row: { id, chrom: 'chr2', s: 122, e: 123, pos: 123, hgvs: ' ENSP00000000001.4:p.(Cys2Tyr) ' },
    finding: { id, gene: 'TEST', viewer: 'chr2:123', detail: 'ENSP00000000001.4:p.Cys2Tyr', evidence: [] }
  };
  structure.offer(record, host);
  const buttons = host.findAll(n => n.tagName === 'BUTTON' && n.textContent === 'Inspect reference protein');
  assert.equal(buttons.length, 1);

  const conflictHost = loadStructure().host;
  const conflict = {
    row: { ...record.row, hgvs: 'ENSP00000000001.4:p.(Cys2Ser)' },
    finding: record.finding
  };
  structure.offer(conflict, conflictHost);
  assert.equal(conflictHost.findAll(n => n.tagName === 'BUTTON').length, 0);
});
