'use strict';
const test = require('node:test');
const assert = require('node:assert/strict');
const fs = require('node:fs');
const path = require('node:path');
const vm = require('node:vm');

const liveDir = path.join(__dirname, '../../assets/live');
const explorerData = require(path.join(liveDir, 'explorer-data.js'));
const explorerProtein = require(path.join(liveDir, 'explorer-protein.js'));
const explorerScales = require(path.join(liveDir, 'explorer-scales.js'));
const structureSrc = fs.readFileSync(path.join(liveDir, 'explorer-structure.js'), 'utf8');
const flightSrc = fs.readFileSync(path.join(liveDir, 'explorer-flight.js'), 'utf8');
const explorerSrc = fs.readFileSync(path.join(liveDir, 'explorer.js'), 'utf8');

async function flush() {
  for (let i = 0; i < 8; i++) await new Promise(r => setImmediate(r));
}

function createHarness({ fetchImpl, snapshot = 'a'.repeat(64), reducedMotion = true }) {
  const listenersByNode = new WeakMap();
  const docListeners = new Map();
  const doc = {
    hidden: false,
    documentElement: { dataset: { mode: 'live', pgpSnapshot: snapshot } },
    activeElement: null,
    addEventListener(type, fn) {
      if (!docListeners.has(type)) docListeners.set(type, []);
      docListeners.get(type).push(fn);
    },
    removeEventListener(type, fn) {
      const list = docListeners.get(type);
      if (!list) return;
      const idx = list.indexOf(fn);
      if (idx >= 0) list.splice(idx, 1);
    },
    createTextNode(text) {
      return { nodeType: 3, textContent: String(text), parentNode: null };
    },
    createElementNS(_ns, tag) { return doc.createElement(tag); },
    createElement(tag) {
      const attrs = new Map();
      const listeners = new Map();
      const classes = new Set();
      const node = {
        nodeType: 1,
        tagName: tag.toUpperCase(),
        children: [],
        parentNode: null,
        hidden: false,
        disabled: false,
        value: '',
        scrollTop: 0,
        dataset: {},
        clientWidth: 800,
        clientHeight: 600,
        width: 800,
        height: 600,
        _text: '',
        classList: {
          toggle(name, force) {
            const addIt = force === undefined ? !classes.has(name) : !!force;
            if (addIt) classes.add(name);
            else classes.delete(name);
            attrs.set('class', [...classes].join(' '));
            return addIt;
          },
          contains(name) { return classes.has(name); }
        },
        get className() { return attrs.get('class') || ''; },
        set className(v) {
          classes.clear();
          String(v).split(/\s+/).filter(Boolean).forEach(c => classes.add(c));
          attrs.set('class', String(v));
        },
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
          if (k === 'class') this.className = v;
          else attrs.set(k, String(v));
        },
        getAttribute(k) { return attrs.has(k) ? attrs.get(k) : null; },
        removeAttribute(k) {
          if (k === 'hidden') this.hidden = false;
          attrs.delete(k);
        },
        appendChild(child) {
          if (child.parentNode) child.remove();
          child.parentNode = this;
          this.children.push(child);
          return child;
        },
        prepend(child) {
          if (child.parentNode) child.remove();
          child.parentNode = this;
          this.children.unshift(child);
          return child;
        },
        insertBefore(child, ref) {
          if (child.parentNode) child.remove();
          child.parentNode = this;
          const i = this.children.indexOf(ref);
          if (i < 0) this.children.push(child);
          else this.children.splice(i, 0, child);
          return child;
        },
        remove() {
          if (!this.parentNode) return;
          const i = this.parentNode.children.indexOf(this);
          if (i >= 0) this.parentNode.children.splice(i, 1);
          this.parentNode = null;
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
        scrollIntoView() {},
        showModal() {},
        close() { this.dispatchEvent({ type: 'close' }); },
        setPointerCapture() {},
        addEventListener(type, fn) {
          if (!listeners.has(type)) listeners.set(type, []);
          listeners.get(type).push(fn);
        },
        dispatchEvent(event) {
          const ev = {
            defaultPrevented: false,
            preventDefault() { this.defaultPrevented = true; },
            stopPropagation() {},
            target: this,
            ...event
          };
          for (const fn of (listeners.get(ev.type) || []).slice()) fn(ev);
          return ev;
        },
        click() { return this.dispatchEvent({ type: 'click' }); },
        querySelector(sel) {
          const cls = sel.startsWith('.') ? sel.slice(1) : null;
          const found = this.findAll(n => cls ? n.classList.contains(cls) : n.tagName === sel.toUpperCase());
          return found[0] || null;
        },
        findAll(pred, out = []) {
          if (pred(this)) out.push(this);
          for (const c of this.children) if (c.nodeType === 1) c.findAll(pred, out);
          return out;
        }
      };
      listenersByNode.set(node, listeners);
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
  const disk = { free_bytes: 500 * 2 ** 30 };
  const PGPUI = {
    snapshot: () => ({ projection_hash: 'b'.repeat(64), state: { plugins: { ops: { disk: [disk] } } } }),
    el,
    add,
    LEVEL_WORDS: { act: 'Actionable' },
    findingLevel: (_l, w) => el('span', { class: 'level' }, w || 'Actionable'),
    facts: pairs => {
      const dl = el('dl', {});
      for (const [k, v] of pairs || []) {
        add(dl, el('dt', {}, k), el('dd', {}, v));
      }
      return dl;
    }
  };
  const matchMedia = () => ({ matches: reducedMotion });
  const window = {
    PGPUI,
    PGPExplorerData: explorerData,
    PGPProtein: explorerProtein,
    PGPScales: explorerScales,
    PGPExplorerPlot: () => ({ update() {}, highlight() {}, hit() { return null; }, dispose() {} }),
    PGPExplorerTours: {
      guide: () => ({ lesson: el('div', {}), update() {} }),
      evidence() {}
    },
    PGPSpace: () => ({ set() {}, frame() { return false; }, probe() {}, dispose() {} }),
    PGPOrbit: () => null,
    matchMedia,
    devicePixelRatio: 1
  };
  let nextTimerId = 1;
  const timers = new Map();
  const context = vm.createContext({
    window,
    document: doc,
    fetch: fetchImpl,
    AbortController,
    ResizeObserver: class { observe() {} disconnect() {} },
    matchMedia,
    requestAnimationFrame: () => 1,
    cancelAnimationFrame() {},
    performance: { now: () => 0 },
    setTimeout(fn, ms) {
      const id = nextTimerId++;
      timers.set(id, { fn, ms });
      return id;
    },
    clearTimeout(id) { timers.delete(id); },
    console
  });
  vm.runInContext(structureSrc, context, { filename: 'explorer-structure.js' });
  vm.runInContext(flightSrc, context, { filename: 'explorer-flight.js' });
  vm.runInContext(explorerSrc, context, { filename: 'explorer.js' });

  const id = 'variant-2-123-g-a';
  const model = { doc: { build: 'GRCh38' }, chroms: [{ n: 'chr2', len: 100000 }], bands: {} };
  const visible = [{ id, chrom: 'chr2', s: 122, e: 123, pos: 123 }];
  const report = {
    findings: [{
      id, gene: 'EXAMPLE', viewer: 'chr2:123', level: 'act', level_words: 'Actionable',
      title: 'Example missense', text: 'Description', evidence: [], caveat: []
    }]
  };
  const close = window.PGPExplorer(
    model, visible, report, () => {}, () => {},
    async () => ({ state: 'ready', g: { n: 0, s: [], e: [], o: { name: [] } }, x: { n: 0, s: [], e: [] } })
  );
  const dialog = doc.body.children[0];
  return { doc, dialog, timers, close, id, disk };
}

test('background VEP scan finishing while in Explore 3D or Protein 3D refreshes detail pane on return', async () => {
  const mane = {
    hgvs: 'ENSP00000000001.4:p.Cys2Tyr',
    transcript: 'ENST00000000001.3',
    coding: 'ENST00000000001.3:c.5G>A',
    codons: 'TGT/TAT'
  };
  for (const mode of ['flight', 'structure']) {
    let resolveScan;
    const fetchImpl = url => {
      if (url === 'map-missense') {
        return new Promise(r => { resolveScan = r; });
      }
      return Promise.resolve({ ok: false });
    };
    const { dialog, close, id } = createHarness({ fetchImpl });
    const checkBtn = dialog.findAll(n => n.tagName === 'BUTTON' && n.textContent === 'Check protein changes')[0];
    assert.ok(checkBtn);
    checkBtn.click();

    if (mode === 'flight') {
      dialog.querySelector('.gx-flight').click();
      await flush();
    } else {
      dialog.querySelector('.gx-protein').click();
      await flush();
    }
    const layout = dialog.querySelector('.gx-layout');
    assert.equal(layout.hidden, true);

    // Finish the VEP scan while layout is hidden.
    resolveScan({ ok: true, status: 200, json: async () => ({ state: 'ready', changes: { [id]: mane } }) });
    await flush();

    // Return to Findings.
    const backBtn = mode === 'flight'
      ? dialog.querySelector('.gx-space').findAll(n => n.tagName === 'BUTTON' && n.textContent === 'Findings')[0]
      : dialog.querySelector('.gx-structure').querySelector('.gx-back');
    backBtn.click();
    await flush();

    assert.equal(layout.hidden, false);
    const detailText = dialog.querySelector('.gx-detail').textContent;
    assert.match(detailText, /VEP · MANE Select/, `${mode}: missing MANE Select block after returning to Findings`);
    assert.match(detailText, /TGT\/TAT/, `${mode}: missing codons after returning to Findings`);
    assert.match(detailText, /Inspect reference protein/, `${mode}: missing protein button after returning to Findings`);
    close();
  }
});

test('flight canvas keydown ignores shortcuts when Ctrl, Alt, or Meta is held', async () => {
  const { dialog, close } = createHarness({ fetchImpl: async () => ({ ok: false }) });
  dialog.querySelector('.gx-flight').click();
  await flush();
  const canvas = dialog.querySelector('.gx-space').querySelector('canvas');
  assert.ok(canvas);

  for (const mod of ['ctrlKey', 'altKey', 'metaKey']) {
    for (const key of ['+', '=', '-', 'ArrowLeft', 'ArrowRight', 'ArrowUp', 'ArrowDown', 'Home']) {
      const ev = canvas.dispatchEvent({ type: 'keydown', key, [mod]: true });
      assert.equal(ev.defaultPrevented, false, `${mod}+${key} should not call preventDefault`);
    }
  }
  for (const key of ['+', '=', '-', 'ArrowLeft', 'Home']) {
    const ev = canvas.dispatchEvent({ type: 'keydown', key });
    assert.equal(ev.defaultPrevented, true, `unmodified ${key} should call preventDefault`);
  }
  const shiftPlus = canvas.dispatchEvent({ type: 'keydown', key: '+', shiftKey: true });
  assert.equal(shiftPlus.defaultPrevented, true, 'Shift++ should still zoom');
  close();
});

test('closing Explore 3D during a flight clears the busy state', async () => {
  const { dialog, close } = createHarness({ fetchImpl: async () => ({ ok: false }), reducedMotion: false });
  dialog.querySelector('.gx-flight').click();
  await flush();
  const space = dialog.querySelector('.gx-space');
  const busy = () => space.findAll(n => n.getAttribute?.('aria-busy') === 'true').length;
  const stop = space.findAll(n => n.tagName === 'BUTTON' && !n.disabled && n.getAttribute('aria-pressed') === 'false')[0];
  assert.ok(stop);
  stop.click();
  assert.equal(busy(), 1, 'the flight should mark its status busy');
  space.findAll(n => n.tagName === 'BUTTON' && n.textContent === 'Findings')[0].click();
  assert.equal(busy(), 0, 'closing should clear the busy state');
  close();
});

test('protein polls keep the report key when the displayed free space changes', async () => {
  const calls = [];
  const fetchImpl = async (url, { body }) => {
    calls.push([url, body]);
    const data = calls.length === 1 ? { state: 'preparing' } : { state: 'ready', changes: {} };
    return { ok: true, status: 200, json: async () => data };
  };
  const { dialog, timers, close, id, disk } = createHarness({ fetchImpl });
  dialog.querySelector('.gx-mane').click();
  await flush();
  assert.equal(timers.size, 1);
  disk.free_bytes -= 2 ** 30;
  timers.values().next().value.fn();
  await flush();
  const poll = ['map-missense', 'b'.repeat(64) + '\n' + id];
  assert.deepEqual(calls, [poll, poll]);
  assert.match(dialog.querySelector('.gx-mane-tools').textContent, /No matching MANE/);
  close();
});

test('retrying VEP check replaces stale error text while polling preserves the polling message', async () => {
  let attempt = 0;
  let resolveSecond;
  let resolvePoll;
  const fetchImpl = url => {
    if (url !== 'map-missense') return Promise.resolve({ ok: false });
    attempt++;
    if (attempt === 1) return Promise.resolve({ ok: false, status: 500 });
    if (attempt === 2) return new Promise(r => { resolveSecond = r; });
    return new Promise(r => { resolvePoll = r; });
  };
  const { dialog, timers, close } = createHarness({ fetchImpl });
  const tools = dialog.querySelector('.gx-mane-tools');
  const checkBtn = tools.findAll(n => n.tagName === 'BUTTON')[0];
  const status = tools.findAll(n => n.tagName === 'SPAN' && n.getAttribute('role') === 'status')[0];

  // First attempt fails.
  checkBtn.click();
  await flush();
  assert.equal(status.textContent, 'Local VEP annotations unavailable.');

  // Retry while request is still in flight must clear the error and show the checking text.
  checkBtn.click();
  assert.equal(status.textContent, 'Checking visible substitutions against local VEP and MANE Select…');

  // Server replies preparing -> polling message shown and timer queued.
  resolveSecond({ ok: true, status: 200, json: async () => ({ state: 'preparing' }) });
  await flush();
  assert.equal(status.textContent, 'Reading local VEP annotations. You can continue exploring.');
  assert.equal(timers.size, 1);

  // Trigger the background poll -> polling message stays visible while in flight.
  const [{ fn }] = [...timers.values()];
  timers.clear();
  fn();
  assert.equal(status.textContent, 'Reading local VEP annotations. You can continue exploring.');
  resolvePoll({ ok: true, status: 200, json: async () => ({ state: 'ready', changes: {} }) });
  await flush();
  close();
});
