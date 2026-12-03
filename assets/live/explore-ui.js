// explore-ui.js: the words and controls around the 3D explorer's canvas: the path of where the view is, the
// search box that flies to a gene, a band, a finding or a typed place, the finding card, the zoom gauge, the
// scale bar, the tooltip, the line that says what is in view (read out to a screen reader once the view
// settles), the keyboard, the closed-results chip and the layer list. It talks to the engine only through
// ctx (explore-main.js documents it). Text only through textContent: no innerHTML, no style attribute.
//
// First version (lane E). The guided tour, the screenshot and the compare panel come in a later lane.
'use strict';

function el(tag, attrs, text) {
  const e = document.createElement(tag);
  Object.keys(attrs || {}).forEach((k) => { if (attrs[k] !== null && attrs[k] !== undefined && attrs[k] !== false) { e.setAttribute(k, attrs[k]); } });
  if (text !== undefined && text !== null) { e.textContent = String(text); }
  return e;
}
function comma(n) { return String(Math.round(n)).replace(/\B(?=(\d{3})+(?!\d))/g, ','); }
function niceScale(bpPerPx) {
  const want = bpPerPx * 120, p = Math.pow(10, Math.floor(Math.log10(want)));
  const v = [1, 2, 5, 10].map((k) => k * p).filter((x) => x <= want).pop() || p;
  const words = v >= 1e6 ? (v / 1e6) + ' Mb' : v >= 1e3 ? (v / 1e3) + ' kb' : v + (v === 1 ? ' base' : ' bases');
  return { px: v / bpPerPx, words };
}

export function createUI(ctx, doc) {
  const $ = (id) => doc.getElementById(id);
  const canvas = $('xp-gl'), crumbs = $('xp-crumbs'), line = $('xp-line'), tip = $('xp-tip'), toast = $('xp-toast'), msg = $('xp-msg');
  const card = $('xp-card'), findBox = $('xp-find'), findList = $('xp-find-list'), gauge = $('xp-gauge'), scale = $('xp-scale');
  const to2d = $('xp-2d'), chips = $('xp-chips'), layerList = $('xp-layer-list'), marks = $('xp-marks'), back = $('xp-back');
  const zin = $('xp-zin'), zout = $('xp-zout'), hint = $('xp-hint');
  let ready = false;

  // --- messages: loading, held (a child's closed report), failure ---
  function message(words, link) {
    msg.textContent = '';
    msg.append(el('p', {}, words));
    if (link) { msg.append(el('a', { 'class': 'btn', href: link.href }, link.text)); }
    msg.hidden = false;
  }
  ctx.on('boot', () => { message('Reading the genome map…'); });
  // Held or failed: nothing to steer, so the controls go and only the words and the way out stay.
  function stopped(words) {
    line.textContent = words;
    [gauge, zin.parentNode, scale, hint, $('xp-find').parentNode, layerList.parentNode].forEach((n) => { if (n) { n.hidden = true; } });
  }
  ctx.on('held', (words) => { message(words, { href: './', text: 'Open it on the person page' }); stopped(words); });
  ctx.on('fail', (words) => { message(words, { href: './' + (window.location.hash || ''), text: 'The 2D map' }); stopped(words); });
  function say(words) {
    toast.textContent = words;
    toast.hidden = false;
    window.clearTimeout(say.t);
    say.t = window.setTimeout(() => { toast.hidden = true; }, 3800);
  }
  ctx.on('say', say);

  // --- the zoom gauge: one stop per level, the current one marked ---
  const stops = {};
  ctx.levels.forEach((lv) => {
    const b = el('button', { type: 'button', 'data-level': lv.key, 'aria-pressed': 'false' }, lv.label);
    b.addEventListener('click', () => {
      if (lv.key === 'nucleus') { ctx.home(); return; }
      const v = ctx.view;
      if (!v) { return; }
      ctx.flyTo({ chrom: v.ch.n, c: v.c, z: ctx.levelZ(lv.key) });
    });
    stops[lv.key] = b;
    gauge.append(b);
  });
  ctx.on('level', (lv) => {
    Object.keys(stops).forEach((k) => stops[k].setAttribute('aria-pressed', k === lv ? 'true' : 'false'));
  });
  zin.addEventListener('click', () => ctx.zoomBy(0.4));
  zout.addEventListener('click', () => ctx.zoomBy(2.5));

  // --- each frame: the scale bar ---
  let scaleKey = '';
  ctx.on('frame', (v) => {
    const show = v.u > 0.6;
    const s = show ? niceScale(v.bppS) : null, key = s ? s.words + Math.round(s.px) : '';
    if (key === scaleKey) { return; }
    scaleKey = key;
    scale.hidden = !show;
    if (s) {
      scale.textContent = '';
      const bar = el('span', { 'class': 'xp-scale-bar', 'aria-hidden': 'true' });
      bar.style.width = Math.round(s.px) + 'px';
      scale.append(bar, el('span', {}, s.words));
    }
  });

  // --- once the view settles: the path, the line, the 2D link, the keyboard list ---
  let crumbKey = '';
  function drawCrumbs(d) {
    const key = d.crumbs.map((c) => c.label).join('/');
    if (key === crumbKey) { return; }
    crumbKey = key;
    crumbs.textContent = '';
    d.crumbs.forEach((c, i) => {
      if (i) { crumbs.append(el('span', { 'class': 'sep', 'aria-hidden': 'true' }, ' › ')); }
      const lastOne = i === d.crumbs.length - 1;
      if (lastOne || !c.place) { crumbs.append(el('span', { 'aria-current': lastOne ? 'location' : null }, c.label)); return; }
      const b = el('button', { type: 'button' }, c.label);
      b.addEventListener('click', () => ctx.flyTo(c.place));
      crumbs.append(b);
    });
  }
  let marksKey = '';
  function drawMarks(v) {
    const items = [];
    ctx.layers.forEach((L) => { if (L.items) { (L.items(v) || []).forEach((it) => items.push(it)); } });
    const key = items.map((i) => i.id).join('|');
    if (key === marksKey) { return; }
    marksKey = key;
    marks.textContent = '';
    items.slice(0, 60).forEach((it) => {
      const b = el('button', { type: 'button', 'class': 'xp-mark' }, it.words);
      b.addEventListener('focus', () => { if (it.hit && it.hit.card) { ctx.select(it.hit); } });
      b.addEventListener('click', () => { if (it.hit && it.hit.card) { ctx.select(it.hit); } ctx.flyTo(it.place); });
      const li = el('li', {});
      li.append(b);
      marks.append(li);
    });
  }
  function drawChips() {
    chips.textContent = '';
    const n = ctx.veil ? ctx.veil.closedCount() : 0;
    if (n) {
      chips.append(el('span', { 'class': 'xp-chip' }, n + (n === 1 ? ' result closed' : ' results closed') + ' · not drawn until opened on purpose on the person page'));
    }
  }
  // A layer landed unless it says it is missing, unreadable or still loading (map.js's rule).
  function landed(s) { return !!s && s.state !== 'missing' && s.state !== 'unreadable' && s.state !== 'loading'; }
  function drawLayers() {
    layerList.textContent = '';
    ctx.layers.forEach((L) => {
      const s = L.state ? L.state() : { state: 'ready' };
      const words = landed(s) ? (s.count === undefined ? 'on' : s.count + ' here') : s.state === 'loading' ? 'loading' : 'not on the map' + (s.note ? ': ' + s.note : '');
      layerList.append(el('dt', {}, L.label || L.name), el('dd', { 'data-state': s.state }, words));
    });
    const e = ctx.doc.exploreState;
    if (e && !landed(e)) {
      layerList.append(el('dt', {}, 'More layers'), el('dd', { 'data-state': e.state }, 'explore.json is not built for this run yet' + (e.note ? ' (' + e.note + ')' : '')));
    }
  }
  // While the view moves, the path keeps up every half second; the spoken line waits for the view to settle.
  let crumbT = 0;
  ctx.on('frame', (v) => {
    const now = performance.now();
    if (now - crumbT < 450) { return; }
    crumbT = now;
    drawCrumbs(ctx.describe(v));
  });
  ctx.on('settle', (v) => {
    const d = ctx.describe(v);
    drawCrumbs(d);
    if (line.textContent !== d.words) { line.textContent = d.words; }
    drawMarks(v);
    drawLayers();
  });
  ctx.on('place', (h) => {
    to2d.href = './' + h;
    to2d.setAttribute('aria-label', 'This place on the 2D map');
  });
  ctx.on('ready', () => {
    ready = true;
    msg.hidden = true;
    drawChips();
    drawLayers();
    if (hint) { hint.hidden = false; window.setTimeout(() => { hint.hidden = true; }, 9000); }
    to2d.href = './' + (window.location.hash || '#genome');
  });

  // --- the tooltip ---
  ctx.on('hover', (e) => {
    if (!e.hit || !e.hit.tip) { tip.hidden = true; return; }
    tip.textContent = e.hit.tip;
    tip.hidden = false;
    const r = tip.getBoundingClientRect(), W = canvas.clientWidth;
    tip.style.transform = 'translate(' + Math.round(Math.min(e.x + 14, W - r.width - 8)) + 'px,' + Math.round(Math.max(8, e.y - r.height - 10)) + 'px)';
  });

  // --- the finding card ---
  function level(lv) {
    if (window.PGPUI && window.PGPUI.level) { return window.PGPUI.level(lv); }
    return el('span', { 'class': 'lv ' + lv }, ctx.LEVEL_WORDS[lv] || lv);
  }
  ctx.on('select', (h) => {
    card.textContent = '';
    if (!h || !h.card) { card.hidden = true; return; }
    const c = h.card;
    card.append(level(c.level));
    card.append(el('h2', {}, c.title));
    const facts = el('dl', {});
    if (c.gene) { facts.append(el('dt', {}, 'Gene'), el('dd', {}, c.gene)); }
    if (c.where) { facts.append(el('dt', {}, 'Where'), el('dd', { 'class': 'mono' }, c.where)); }
    if (c.change) { facts.append(el('dt', {}, 'Change'), el('dd', { 'class': 'mono' }, c.change)); }
    card.append(facts);
    if (c.phrase) { card.append(el('p', {}, c.phrase)); }
    const foot = el('div', { 'class': 'xp-card-foot' });
    if (c.href) { foot.append(el('a', { href: c.href }, 'The finding’s page ›')); }
    const go = el('button', { type: 'button' }, 'Go there');
    go.addEventListener('click', () => ctx.flyTo(h.place));
    const close = el('button', { type: 'button' }, 'Close');
    close.addEventListener('click', () => { ctx.select(null); canvas.focus({ preventScroll: true }); });
    foot.append(go, close);
    card.append(foot);
    card.hidden = false;
  });

  // --- search ---
  let found = [], active = -1, bandsIndex = null;
  function bandHits(q) {
    const M = ctx.doc.map;
    if (!bandsIndex) {
      bandsIndex = [];
      M.chroms.forEach((ch) => {
        const B = M.bands[ch.n];
        for (let i = 0; B && i < B.n; i++) { bandsIndex.push({ name: ch.n.replace(/^chr/, '') + B.o.name[i], chrom: ch.n, s: B.s[i], e: B.e[i] }); }
      });
    }
    const Q = q.toUpperCase().replace(/^CHR/, '');
    if (Q.length < 2) { return []; }
    return bandsIndex.filter((b) => b.name.toUpperCase().indexOf(Q) === 0).slice(0, 2)
      .map((b) => ({ kind: 'band', words: b.name + ' · band', place: { chrom: b.chrom, s: b.s, e: b.e, pad: 1.1 } }));
  }
  let names = null;
  function geneHits(q) {
    if (!names) {
      names = { state: 'loading' };
      ctx.names().then((d) => { names = { state: 'ready', d, up: (d.name || []).map((x) => String(x).toUpperCase()) }; if (doc.activeElement === findBox) { runFind(); } },
        (err) => { names = { state: 'failed', note: String((err && err.message) || err) }; });
      return [];
    }
    if (names.state !== 'ready') { return []; }
    const Q = q.toUpperCase(), exact = [], pre = [], M = ctx.doc.map;
    for (let i = 0; i < names.up.length && pre.length < 5; i++) {
      const u = names.up[i];
      if (u.indexOf(Q) !== 0 || !(names.d.chrom[i] in M.by)) { continue; }
      (u === Q ? exact : pre).push(i);
    }
    return exact.concat(pre).slice(0, 5).map((j) => ({ kind: 'gene', words: names.d.name[j] + ' · gene · ' + names.d.chrom[j],
      place: { chrom: names.d.chrom[j], s: names.d.s[j], e: names.d.e[j] } }));
  }
  function runFind() {
    const q = findBox.value.trim();
    found = [];
    if (q && ready) {
      const pq = q.replace(/\s+/g, '').replace(/^#/, '');
      const p = /^(genome|chr[0-9XYMT]+(:.*)?)$/i.test(pq) ? ctx.parsePlace(pq) : null;
      if (p) { found.push({ kind: 'place', words: 'Go to ' + pq, place: p }); }
      ctx.layers.forEach((L) => { if (L.search) { (L.search(q) || []).forEach((x) => found.push(x)); } });
      geneHits(q).forEach((x) => found.push(x));
      bandHits(q).forEach((x) => found.push(x));
      found = found.slice(0, 8);
    }
    active = found.length ? 0 : -1;
    findList.textContent = '';
    found.forEach((x, i) => {
      const li = el('li', { role: 'option', id: 'xp-opt-' + i, 'aria-selected': i === active ? 'true' : 'false', 'data-kind': x.kind }, x.words);
      li.addEventListener('mousedown', (e) => { e.preventDefault(); choose(i); });
      findList.append(li);
    });
    if (q && !found.length) { findList.append(el('li', { 'class': 'xp-none' }, names && names.state === 'loading' ? 'Reading the gene names…' : 'Nothing on the map by that name')); }
    findList.hidden = !q;
    findBox.setAttribute('aria-expanded', q ? 'true' : 'false');
    if (active >= 0) { findBox.setAttribute('aria-activedescendant', 'xp-opt-' + active); } else { findBox.removeAttribute('aria-activedescendant'); }
  }
  function closeFind() { found = []; active = -1; findList.textContent = ''; findList.hidden = true; findBox.setAttribute('aria-expanded', 'false'); }
  function choose(i) {
    const x = found[i];
    if (!x) { return; }
    closeFind();
    findBox.value = '';
    findBox.blur();
    if (x.hit && x.hit.card) { ctx.select(x.hit); }
    ctx.flyTo(x.place);
    canvas.focus({ preventScroll: true });
  }
  findBox.addEventListener('input', runFind);
  findBox.addEventListener('focus', () => { if (findBox.value.trim()) { runFind(); } });
  findBox.addEventListener('blur', () => window.setTimeout(closeFind, 150));
  findBox.addEventListener('keydown', (e) => {
    if (e.key === 'ArrowDown' || e.key === 'ArrowUp') {
      e.preventDefault();
      if (!found.length) { return; }
      active = (active + (e.key === 'ArrowDown' ? 1 : found.length - 1)) % found.length;
      Array.prototype.forEach.call(findList.children, (li, i) => li.setAttribute('aria-selected', i === active ? 'true' : 'false'));
      findBox.setAttribute('aria-activedescendant', 'xp-opt-' + active);
    } else if (e.key === 'Enter') { e.preventDefault(); choose(Math.max(0, active)); }
    else if (e.key === 'Escape') { e.preventDefault(); closeFind(); findBox.blur(); canvas.focus({ preventScroll: true }); }
  });

  // --- keys: with the canvas focused, or anywhere for / ---
  doc.addEventListener('keydown', (e) => {
    if (e.metaKey || e.ctrlKey || e.altKey) { return; }
    const t = e.target, typing = t && (t.tagName === 'INPUT' || t.tagName === 'TEXTAREA' || t.isContentEditable);
    if (typing) { return; }
    if (e.key === '/') { e.preventDefault(); findBox.focus(); return; }
    if (t !== canvas && t !== doc.body) { return; }
    const map = {
      ArrowLeft: () => ctx.pan(e.shiftKey ? -1 : -0.1), ArrowRight: () => ctx.pan(e.shiftKey ? 1 : 0.1),
      ArrowUp: () => ctx.zoomBy(0.5), ArrowDown: () => ctx.zoomBy(2),
      '+': () => ctx.zoomBy(0.5), '=': () => ctx.zoomBy(0.5), '-': () => ctx.zoomBy(2), _: () => ctx.zoomBy(2),
      '[': () => ctx.chromStep(-1), ']': () => ctx.chromStep(1), 0: () => ctx.home(),
      Escape: () => { if (ctx.selected) { ctx.select(null); } else { ctx.stepOut(); } },
      Enter: () => { if (ctx.selected && ctx.selected.place) { ctx.flyTo(ctx.selected.place); } },
    };
    const fn = map[e.key];
    if (fn) { e.preventDefault(); fn(); }
  });
  back.addEventListener('click', (e) => {
    // Back to the person page at this place: the 2D map reads the same address.
    e.preventDefault();
    window.location.href = './' + (window.location.hash || '');
  });
  return { say };
}
