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

async function flush() {
  for (let i = 0; i < 6; i++) await new Promise(r => setImmediate(r));
}

test('structure offer uses MANE Select substitution, enforces transcript, and clears transcript on manual edit', async () => {
  const id = 'variant-2-123-g-a';
  const mane = {
    hgvs: 'ENSP00000000001.4:p.Cys2Tyr',
    transcript: 'ENST00000000001.3',
    coding: 'ENST00000000001.3:c.5G>A',
    codons: 'TGT/TAT'
  };
  const record = {
    row: { id, chrom: 'chr2', s: 122, e: 123, pos: 123 },
    finding: { id, gene: 'TEST', viewer: 'chr2:123', evidence: [] },
    mane
  };
  let refTranscript = 'ENST00000000001.2';
  const fetchImpl = async () => ({
    ok: true,
    json: async () => ({
      v: 1, release: 6, source: 'AlphaFold DB', license: 'CC BY 4.0',
      accession: 'Q00001', protein: 'ENSP00000000001.4',
      transcript: refTranscript,
      sequence: 'AC', points: [[0, 0, 0, 96], [0, 2, 0, 80]]
    })
  });
  const { dialog, host, structure } = loadStructure({ build: 'GRCh38', fetchImpl });
  structure.offer(record, host);
  const buttons = host.findAll(n => n.tagName === 'BUTTON' && n.textContent === 'Inspect reference protein');
  assert.equal(buttons.length, 1);

  // Mismatched transcript on the fetched reference must be rejected.
  buttons[0].click();
  await flush();
  const status = dialog.findAll(n => n.tagName === 'P' && n.getAttribute('role') === 'status')[0];
  assert.match(status.textContent, /No verified mapping/);

  // Matching transcript succeeds as a selected finding.
  refTranscript = mane.transcript;
  const runBtn = dialog.findAll(n => n.tagName === 'BUTTON' && n.textContent === 'Show structure')[0];
  runBtn.click();
  await flush();
  assert.match(status.textContent, /^Selected finding · ENSP00000000001\.4 · Q00001/);

  // A manual edit in the Protein 3D input clears the transcript constraint.
  refTranscript = 'ENST00000000001.2';
  const input = dialog.findAll(n => n.tagName === 'INPUT')[0];
  input.dispatchEvent({ type: 'input' });
  input.value = mane.hgvs;
  runBtn.click();
  await flush();
  assert.match(status.textContent, /^Manual reference lookup · ENSP00000000001\.4 · Q00001/);

  // Non-GRCh38 build must not offer MANE Select.
  const hg19 = loadStructure({ build: 'GRCh37', fetchImpl });
  hg19.structure.offer(record, hg19.host);
  assert.equal(hg19.host.findAll(n => n.tagName === 'BUTTON').length, 0);
});

test('structure offer recognizes the live GRCh38 HFE teaching allele rule', () => {
  const example = P.teachingCase();
  const live = { row: { ...example.row }, finding: { ...example.finding, evidence: [] } };
  const { dialog, host, structure } = loadStructure({ build: 'GRCh38' });
  structure.offer(live, host);
  const buttons = host.findAll(n => n.tagName === 'BUTTON' && n.textContent === 'Inspect reference protein');
  assert.equal(buttons.length, 1);
  buttons[0].click();
  const input = dialog.findAll(n => n.tagName === 'INPUT')[0];
  assert.equal(input.value, 'ENSP00000417404.1:p.Cys282Tyr');
});
