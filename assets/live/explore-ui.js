// explore-ui.js: the words and controls around the 3D explorer's canvas: the path of where the view is, the
// search box that flies to a gene, a band, a finding or a typed place, the finding card, the zoom gauge, the
// scale bar, the tooltip, the line that says what is in view (read out to a screen reader once the view
// settles), the keyboard and the layer list. No word anywhere counts the results the page keeps closed: the 2D map
// (map.js drawChips) shows no such count either. It talks to the engine only through
// ctx (explore-main.js documents it). Text only through textContent: no innerHTML, no style attribute.
//
// Around them: the tools bar (the guided tour, the compare panel, the saved image, the sheet about the view).
// Each reads only what the page's veil shows: a closed result is never a tour stop, a search hit or a panel row.
'use strict';
import { BASE_COLOUR } from './explore-fibre.js';
import { NO_PAIR } from './explore-share.js';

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
  const to2d = $('xp-2d'), layerList = $('xp-layer-list'), marks = $('xp-marks'), back = $('xp-back');
  const zin = $('xp-zin'), zout = $('xp-zout'), hint = $('xp-hint');
  const tools = $('xp-tools'), cmpBox = $('xp-cmp'), tourBox = $('xp-tour'), about = $('xp-about'), aboutBack = $('xp-about-back');
  const tourBtn = $('xp-tour-btn'), cmpBtn = $('xp-cmp-btn'), shotBtn = $('xp-shot-btn'), aboutBtn = $('xp-about-btn');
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
    [gauge, zin.parentNode, scale, hint, $('xp-find').parentNode, layerList.parentNode, tools, cmpBox, tourBox].forEach((n) => { if (n) { n.hidden = true; } });
  }
  ctx.on('held', (words) => { message(words, { href: './', text: 'Open it on the person page' }); stopped(words); });
  ctx.on('fail', (words) => { message(words, { href: './' + (window.location.hash || ''), text: 'The 2D map' }); stopped(words); });
  // A short message; with an action, a button beside it (and it stays a little longer).
  function say(words, action) {
    toast.textContent = '';
    toast.append(el('span', {}, words));
    if (action) {
      const b = el('button', { type: 'button', 'class': 'xp-toast-act' }, action.label);
      b.addEventListener('click', () => { action.fn(); });
      toast.append(b);
    }
    toast.classList.toggle('xp-toast-live', !!action);
    toast.hidden = false;
    window.clearTimeout(say.t);
    say.t = window.setTimeout(() => { toast.hidden = true; }, action ? 7000 : 3800);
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
  // A layer landed unless it says it is missing, unreadable or still loading (map.js's rule).
  function landed(s) { return !!s && s.state !== 'missing' && s.state !== 'unreadable' && s.state !== 'loading'; }
  function drawLayers() {
    layerList.textContent = '';
    ctx.layers.forEach((L) => {
      const s = L.state ? L.state() : { state: 'ready' };
      const words = landed(s) ? (s.count === undefined ? 'on' : s.count + ' here') + (s.cut ? ' · ' + s.cut : '') : s.state === 'loading' ? 'loading' : 'not on the map' + (s.note ? ': ' + s.note : '');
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
    tools.hidden = false;
    drawLayers();
    if (hint) { hint.hidden = false; window.setTimeout(() => { hint.hidden = true; }, 9000); }
    to2d.href = './' + ((window.location.hash || '').replace(/&with=[^&]*/g, '') || '#genome');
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
      rowHits(q).forEach((x) => found.push(x));
      geneHits(q).forEach((x) => found.push(x));
      bandHits(q).forEach((x) => found.push(x));
      // One hit per place: a finding, a repeat locus and a pharmacogene row that land on the same stretch are one
      // answer. A finding wins (it opens its card), else the first (the layers' own); genes, bands and typed
      // places keep their own line.
      const seen = {}, kept = [];
      found.forEach((x) => {
        const p = x.place || {}, own = x.kind === 'gene' || x.kind === 'band' || x.kind === 'place';
        const k = (own ? x.kind + '|' + x.words + '|' : '') + (p.chrom || '') + ':' + (p.s !== undefined ? p.s + '-' + p.e : p.c);
        if (seen[k] === undefined) { seen[k] = kept.length; kept.push(x); }
        else if (x.kind === 'finding' && kept[seen[k]].kind !== 'finding') { kept[seen[k]] = x; }
      });
      found = kept.slice(0, 8);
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

  // --- the person's own rows: findings (map.json) and explore.json's repeat loci and pharmacogenes -----------
  // Each passes the veil before it is a search hit, a tour stop or a word anywhere.
  function shownFindings() {
    const M = ctx.doc.map;
    return M && ctx.veil ? M.findings.filter((r) => ctx.veil.shows(r)) : [];
  }
  function findingHit(r) {
    const where = r.chrom + ':' + comma(r.pos || r.s + 1) + (r.pos ? '' : '-' + comma(r.e));
    return { layer: 'findings', kind: 'finding', id: r.id, tip: (r.gene ? r.gene + ' · ' : '') + r.title, row: r,
      card: { level: r.level, title: r.title, gene: r.gene, where, change: r.hgvs || '', phrase: r.phrase, href: r.href },
      place: { chrom: r.chrom, s: r.s, e: Math.max(r.e, r.s + 1), pad: r.e - r.s < 4000 ? 4000 / Math.max(1, r.e - r.s) : 1.6 } };
  }
  function exploreRows(key) {
    const E = ctx.doc.explore, T = E && E[key], M = ctx.doc.map;
    if (!T || !ctx.veil || !M) { return []; }
    const veilIds = (E.dict && E.dict.veil) || [];
    const cols = Object.keys(T), n = (T[cols[0]] || []).length, out = [];
    for (let i = 0; i < n; i++) {
      const r = {};
      cols.forEach((c) => { r[c] = Array.isArray(T[c]) ? T[c][i] : undefined; });
      const k = r.veil;
      r.veilId = k !== null && k !== undefined && k >= 0 ? veilIds[k] : null;
      if (!ctx.veil.tagOpen(r.veilId)) { continue; }
      r.placed = r.chrom in M.by && r.s !== null && r.s !== undefined;
      out.push(r);
    }
    return out;
  }
  function pgxOf(gene) {
    const G = String(gene || '').toUpperCase();
    return G ? exploreRows('pgx').find((p) => String(p.gene).toUpperCase() === G) || null : null;
  }
  function rowHits(q) {
    const Q = q.trim().toUpperCase().replace(/\s+/g, ''), out = [];
    if (Q.length < 2) { return out; }
    const level = (r) => ctx.LEVEL_WORDS[r.level] || r.level;
    // rsIDs and HGVS in a finding's words: rs429358, c.-41_-40dupTA, chr7:150960000 C>T.
    const flat = (t) => String(t || '').toUpperCase().replace(/\s+/g, '');
    if (/^RS\d+$/.test(Q) || /[>:_]|^[CGPMN]\.|DEL|DUP|INS/.test(Q)) {
      shownFindings().forEach((r) => {
        const hay = [r.hgvs, r.id, r.title, r.phrase].map(flat).join(' ');
        if (hay.indexOf(Q) >= 0) {
          out.push({ kind: 'finding', words: (r.hgvs ? r.hgvs + ' · ' : '') + (r.gene ? r.gene + ' · ' : '') + level(r) + ': ' + r.title, place: findingHit(r).place, hit: findingHit(r) });
        }
      });
    }
    // Pharmacogenes: by gene or by a star allele of the call (*28).
    exploreRows('pgx').forEach((p) => {
      if (!p.placed) { return; }
      const G = String(p.gene).toUpperCase(), D = flat(p.diplotype);
      if (G.indexOf(Q) === 0 || (Q[0] === '*' && D.indexOf(Q) >= 0)) {
        out.push({ kind: 'pgx', words: p.gene + ' · pharmacogene · ' + (p.diplotype || 'not called') + (p.phenotype ? ', ' + String(p.phenotype).toLowerCase() : ''),
          place: { chrom: p.chrom, s: p.s, e: p.e, pad: 1.3 } });
      }
    });
    // Repeat loci: by locus, or by the repeated unit (CAG, (CAG)n).
    const unit = Q.replace(/^\(/, '').replace(/\)N?$/, '');
    exploreRows('str').forEach((r) => {
      if (!r.placed) { return; }
      const L = String(r.locus).toUpperCase(), U = String(r.unit || '').toUpperCase();
      if (L.indexOf(Q) === 0 || (unit.length >= 2 && /^[ACGT]+$/.test(unit) && U === unit)) {
        out.push({ kind: 'repeat', words: r.locus + ' · ' + U + ' repeat locus · reference ' + r.ref + ' units',
          place: { chrom: r.chrom, s: r.s, e: r.e, pad: (r.e - r.s) > 0 ? 60 / (r.e - r.s) : 3 } });
      }
    });
    return out.slice(0, 5);
  }

  // --- the tools bar ----------------------------------------------------------------------------------------
  // Small line icons, drawn as SVG (no icon font, nothing fetched).
  const ICONS = {
    'xp-tour-btn': [['path', { d: 'M5 3.5v9l7.5-4.5z', fill: 'currentColor' }]],
    'xp-cmp-btn': [['circle', { cx: 6, cy: 8, r: 4.2 }], ['circle', { cx: 10, cy: 8, r: 4.2 }]],
    'xp-shot-btn': [['path', { d: 'M8 2.5v7M5 6.8 8 9.8l3-3M3 11.5v1.5h10v-1.5' }]],
    'xp-about-btn': [['circle', { cx: 8, cy: 8, r: 5.8 }], ['path', { d: 'M8 7.2v4' }], ['circle', { cx: 8, cy: 5, r: 0.6, fill: 'currentColor' }]],
  };
  Object.keys(ICONS).forEach((id) => {
    const slot = $(id) && $(id).querySelector('.xp-ico');
    if (!slot) { return; }
    const svg = doc.createElementNS('http://www.w3.org/2000/svg', 'svg');
    svg.setAttribute('viewBox', '0 0 16 16'); svg.setAttribute('width', '15'); svg.setAttribute('height', '15');
    svg.setAttribute('fill', 'none'); svg.setAttribute('stroke', 'currentColor'); svg.setAttribute('stroke-width', '1.4');
    svg.setAttribute('stroke-linecap', 'round'); svg.setAttribute('stroke-linejoin', 'round');
    ICONS[id].forEach(([tag, attrs]) => {
      const n = doc.createElementNS('http://www.w3.org/2000/svg', tag);
      Object.keys(attrs).forEach((k) => n.setAttribute(k, attrs[k]));
      if (attrs.fill === 'currentColor') { n.setAttribute('stroke', 'none'); }
      svg.append(n);
    });
    slot.textContent = '';
    slot.append(svg);
  });
  function closeOthers(keep) {
    if (keep !== 'tour' && touring()) { endTour(true); }
    if (keep !== 'cmp' && !cmpBox.hidden) { showCompare(false); }
    if (keep !== 'about' && !about.hidden) { showAbout(false); }
  }

  // --- compare two genomes (step 38's shared stretches, through ctx.share from the layers) ------------------
  const num = (x) => (x === null || x === undefined || x === '' || Number.isNaN(Number(x)) ? null : Number(x));
  function rowsOf(c) {
    if (!c) { return []; }
    if (Array.isArray(c)) { return c; }
    if (Array.isArray(c.chrom)) { return c.chrom.map((ch, i) => { const r = {}; Object.keys(c).forEach((k) => { r[k] = Array.isArray(c[k]) ? c[k][i] : c[k]; }); return r; }); }
    return Object.keys(c).map((k) => Object.assign({ chrom: k }, typeof c[k] === 'object' ? c[k] : { bp: c[k] }));
  }
  // One relative, whatever the exact field names of the layer's pairs() are: the explore.json columns
  // (shared_fraction, ibd2_cm...) or camelCase. IBD2 in bases, when only cM is given, is bp × ibd2_cm / cm.
  function normPair(p) {
    const id = p.id || p.other || p.with || p.run || '';
    const chroms = rowsOf(p.chroms || p.perChrom || p.per_chrom || p.chromosomes).map((c) => {
      const bp = num(c.bp !== undefined ? c.bp : c.shared_bp !== undefined ? c.shared_bp : c.bases);
      const i1 = num(c.ibd1 !== undefined ? c.ibd1 : c.ibd1_bp !== undefined ? c.ibd1_bp : c.ibd1Bp);
      let i2 = num(c.ibd2 !== undefined ? c.ibd2 : c.ibd2_bp !== undefined ? c.ibd2_bp : c.ibd2Bp);
      const cm = num(c.cm), cm2 = num(c.ibd2_cm !== undefined ? c.ibd2_cm : c.ibd2Cm);
      const total = bp !== null ? bp : (i1 || 0) + (i2 || 0);
      if (i2 === null) { i2 = cm && cm2 ? total * cm2 / cm : 0; }
      const segs = c.segments;
      return { chrom: c.chrom, bp: total, ibd1: i1 !== null ? i1 : Math.max(0, total - i2), ibd2: i2,
        segs: Array.isArray(segs) ? segs.length : num(segs) };
    });
    const segs = p.segments;
    return { id: String(id), declared: p.declared || p.relationship || '', degree: p.degree || '', family: p.family || '',
      rel: num(p.relatedness), frac: num(p.sharedFraction !== undefined ? p.sharedFraction : p.shared_fraction !== undefined ? p.shared_fraction : p.fraction),
      cm: num(p.shared_cm !== undefined ? p.shared_cm : p.sharedCm), cm2: num(p.ibd2_cm !== undefined ? p.ibd2_cm : p.ibd2Cm),
      longest: num(p.longest_cm !== undefined ? p.longest_cm : p.longestCm), segs: Array.isArray(segs) ? segs.length : num(segs), chroms };
  }
  function shareApi() { return ctx.share && typeof ctx.share.pairs === 'function' ? ctx.share : null; }
  function pairs() {
    const api = shareApi();
    if (!api) { return null; }
    let raw = [];
    try { raw = api.pairs() || []; } catch (e) { console.error(e); raw = []; }
    return raw.map(normPair).filter((p) => p.id);
  }
  function current() {
    const api = shareApi();
    if (!api || typeof api.current !== 'function') { return ctx.param('with'); }
    const c = api.current();
    return c ? String(typeof c === 'object' ? c.id || c.other || '' : c) : null;
  }
  // A pair is painted only after the family check answered again: a relative held since is never painted.
  function setWith(id) {
    const api = shareApi();
    if (id && api && typeof api.check === 'function') { api.check().then(() => setWithNow(id)); return; }
    setWithNow(id);
  }
  function setWithNow(id) {
    const api = shareApi();
    let ok = id || null;
    if (api && typeof api.set === 'function') {
      // The layer refuses a relative it has no stretches for (it says why); the address then names nobody.
      try { const r = api.set(id || null); if (id && r === null) { ok = null; } } catch (e) { console.error(e); ok = null; }
    }
    ctx.param('with', ok);
    ctx.redraw();
    drawCompare();
  }
  function pct(x, d) {
    if (x === null) { return '–'; }
    const v = x * 100;
    return (v > 0 && v < 0.1 ? '<0.1' : v.toFixed(d === undefined ? (v < 10 ? 1 : v > 99.5 && v < 100 ? 1 : 0) : d)) + '%';
  }
  function shareLayer() { const E = ctx.doc.explore; return (E && E.layers && E.layers.share) || null; }
  function drawCompare() {
    if (cmpBox.hidden) { return; }
    cmpBox.textContent = '';
    const head = el('div', { 'class': 'xp-panel-head' });
    head.append(el('h2', { id: 'xp-cmp-h' }, 'Compare two genomes'));
    const x = el('button', { type: 'button', 'class': 'xp-x', 'aria-label': 'Close the compare panel' }, '×');
    x.addEventListener('click', () => { showCompare(false); cmpBtn.focus(); });
    head.append(x);
    cmpBox.append(head);
    const list = pairs(), lay = shareLayer(), es = ctx.doc.exploreState || {};
    const api = shareApi(), col = (api && api.colours) || null;
    if (!list) {
      cmpBox.append(el('p', { 'class': 'xp-note' }, es.state && es.state !== 'ready'
        ? 'Comparing needs this run’s explore.json, which is not built yet' + (es.note ? ' (' + es.note + ')' : '') + '.'
        : 'The layer of shared stretches did not load on this page, so there is nothing to compare yet.'));
      return;
    }
    if (!list.length) {
      // One text whether step 38 measured nobody or every relative it measured is held (explore-share.js NO_PAIR).
      const bad = lay && (lay.state === 'missing' || lay.state === 'unreadable');
      cmpBox.append(el('p', { 'class': 'xp-note' }, bad ? 'No family to compare with. ' + (lay.note || 'step 38 has not run for this person') : NO_PAIR));
      return;
    }
    const cur = current(), chosen = list.find((p) => p.id === cur) || null;
    const pick = el('div', { 'class': 'xp-cmp-pick', role: 'radiogroup', 'aria-label': 'Compare with' });
    list.forEach((p) => {
      const on = chosen && chosen.id === p.id;
      const b = el('button', { type: 'button', role: 'radio', 'aria-checked': on ? 'true' : 'false', 'class': 'xp-cmp-who' });
      b.append(el('span', { 'class': 'mono xp-cmp-id' }, p.id), el('span', { 'class': 'xp-cmp-rel' }, p.declared || p.degree || 'relative'),
        el('span', { 'class': 'xp-cmp-pct' }, pct(p.rel !== null ? p.rel : p.frac)));
      b.addEventListener('click', () => setWith(on ? null : p.id));
      pick.append(b);
    });
    cmpBox.append(pick);
    if (!chosen) {
      cmpBox.append(el('p', { 'class': 'xp-note' }, 'Pick a relative to see the stretches of DNA you share, chromosome by chromosome.'));
    } else {
      const big = el('div', { 'class': 'xp-cmp-big' });
      big.append(el('span', { 'class': 'xp-cmp-num' }, pct(chosen.rel !== null ? chosen.rel : chosen.frac)),
        el('span', { 'class': 'xp-cmp-cap' }, chosen.rel !== null ? 'of the DNA shared with ' + chosen.id : 'of the genome in stretches shared with ' + chosen.id));
      cmpBox.append(big);
      const facts = [];
      if (chosen.rel !== null && chosen.frac !== null) { facts.push(pct(chosen.frac) + ' of the genome lies in a shared stretch'); }
      if (chosen.segs !== null) { facts.push(chosen.segs + (chosen.segs === 1 ? ' stretch' : ' stretches') + (chosen.longest !== null ? ', the longest ' + Math.round(chosen.longest) + ' cM' : '')); }
      if (chosen.degree) { facts.push(chosen.degree.charAt(0).toUpperCase() + chosen.degree.slice(1)); }
      cmpBox.append(el('p', { 'class': 'xp-cmp-facts' }, facts.join(' · ')));
      drawBars(chosen, col);
    }
    const ibd = el('details', { 'class': 'xp-cmp-ibd' });
    ibd.append(el('summary', {}, 'What “shared” means'));
    ibd.append(el('p', {}, 'Identical by descent (IBD): a stretch of DNA you both inherited from a common ancestor. Each chromosome comes in two copies. IBD1: one of the two copies is shared there. IBD2: both are (brothers and sisters share some of these).'));
    ibd.append(el('p', {}, 'A parent and child share one copy everywhere, so every bar is full and they share about 50% of their DNA. Partners usually share close to 0%: only a few short stretches, from ancestors far back.'));
    cmpBox.append(ibd);
    const step = (lay && lay.step) || '38', name = (lay && lay.step_name) || 'Shared with relatives';
    cmpBox.append(el('p', { 'class': 'xp-cmp-src' }, 'From step ' + step + ' (' + name + ').' + (lay && lay.caveat ? ' ' + lay.caveat : ' Short stretches can be shared by chance with anyone from the same population.')));
  }
  function drawBars(p, col) {
    const M = ctx.doc.map, by = {};
    p.chroms.forEach((c) => { by[c.chrom] = c; });
    const row = el('div', { 'class': 'xp-bars', role: 'group', 'aria-label': 'Shared, chromosome by chromosome' });
    M.chroms.filter((ch) => ch.n !== 'chrM').forEach((ch) => {
      const c = by[ch.n] || { bp: 0, ibd1: 0, ibd2: 0 };
      const f1 = Math.min(1, c.ibd1 / ch.len), f2 = Math.min(1 - f1, c.ibd2 / ch.len), name = ch.n.replace(/^chr/, '');
      const words = ch.n + ': ' + (c.bp ? pct(c.bp / ch.len) + ' in shared stretches' + (c.ibd2 ? ', ' + pct(c.ibd2 / ch.len) + ' on both copies' : '') : 'nothing shared');
      const b = el('button', { type: 'button', 'class': 'xp-bar', 'aria-label': words + '. Fly there.', title: words });
      const well = el('span', { 'class': 'xp-bar-well', 'aria-hidden': 'true' });
      const one = el('span', { 'class': 'xp-bar-1' }), two = el('span', { 'class': 'xp-bar-2' });
      one.style.height = (f1 * 100).toFixed(1) + '%';
      if (c.ibd1 > 0) { one.classList.add('xp-some'); }
      if (col && col.ibd1) { one.style.background = col.ibd1; }
      if (col && col.ibd2) { two.style.background = col.ibd2; }
      two.style.height = (f2 * 100).toFixed(1) + '%';
      two.style.bottom = (f1 * 100).toFixed(1) + '%';
      well.append(one, two);
      b.append(well, el('span', { 'class': 'xp-bar-n', 'aria-hidden': 'true' }, name));
      if (ctx.view && ctx.view.ch && ctx.view.ch.n === ch.n && ctx.view.u > 0.5) { b.classList.add('xp-bar-here'); }
      b.addEventListener('click', () => ctx.flyTo({ chrom: ch.n }));
      row.append(b);
    });
    cmpBox.append(row);
    const key = el('p', { 'class': 'xp-bars-key' });
    const s1 = el('span', { 'class': 'xp-sw xp-sw-1', 'aria-hidden': 'true' }), s2 = el('span', { 'class': 'xp-sw xp-sw-2', 'aria-hidden': 'true' });
    if (col && col.ibd1) { s1.style.background = col.ibd1; }
    if (col && col.ibd2) { s2.style.background = col.ibd2; }
    key.append(s1, el('span', {}, 'IBD1 · one copy shared'), s2, el('span', {}, 'IBD2 · both copies'));
    cmpBox.append(key);
  }
  function showCompare(on) {
    cmpBox.hidden = !on;
    doc.body.classList.toggle('xp-side', on);
    cmpBtn.setAttribute('aria-expanded', on ? 'true' : 'false');
    cmpBtn.classList.toggle('xp-on', on);
    if (on) { closeOthers('cmp'); drawCompare(); }
  }
  // Compare opens only once the family check answered again, and stays closed while it has not answered or failed.
  function openCompare() {
    const api = shareApi();
    if (!api || typeof api.check !== 'function') { showCompare(true); return; }
    api.check().then((good) => { if (good) { showCompare(true); } });
  }
  function canCompare() { const api = shareApi(); return !api || typeof api.available !== 'function' || api.available(); }
  cmpBtn.addEventListener('click', () => { if (cmpBox.hidden) { openCompare(); } else { showCompare(false); } });
  // An address with &with=DEMO-002 opens the comparison it names (when that relative is in step 38's list), once
  // the family check answered.
  function applyWith(w) {
    const api = shareApi();
    if (w && api && typeof api.check === 'function') { api.check().then(() => applyWithNow(w)); return; }
    applyWithNow(w);
  }
  function applyWithNow(w) {
    const list = pairs();
    if (!w) { if (current()) { const api = shareApi(); if (api && api.set) { api.set(null); } } drawCompare(); return; }
    if (!list) { showCompare(true); return; }
    if (canCompare() && list.some((p) => p.id === w)) { const api = shareApi(); if (api && api.set) { api.set(w); } showCompare(true); ctx.redraw(); }
    else { ctx.param('with', null); say('No shared stretches with ' + w + ' on this page'); }
  }
  ctx.on('params', (ps) => { if (ready) { applyWith(ps.with || null); } else { applyWith.pending = ps.with || null; } });
  ctx.on('ready', () => { if (applyWith.pending) { applyWith(applyWith.pending); applyWith.pending = null; } });
  ctx.on('settle', () => { if (!cmpBox.hidden) { drawCompare(); } });
  // A check that held a relative or failed: the address no longer names one that is gone, Compare closes while
  // the check is not answered, and the panel shows what is left.
  function compareGate() {
    const w = ctx.param('with'), list = pairs(), can = canCompare();
    if (can && w && list && !list.some((p) => p.id === w)) { ctx.param('with', null); }
    cmpBtn.disabled = !can;
    if (!can && !cmpBox.hidden) { showCompare(false); }
  }
  ctx.on('ready', compareGate);
  ctx.on('share', () => { compareGate(); if (!cmpBox.hidden) { drawCompare(); } });

  // --- the guided tour --------------------------------------------------------------------------------------
  const tour = { stops: [], i: -1, playing: false, timer: 0, poll: 0, building: false };
  function touring() { return tour.i >= 0; }
  function bandWords(name) {
    const m = /^([0-9XY]+)([pq])(.*)$/.exec(name);
    return m ? 'chromosome ' + m[1] + ', ' + (m[2] === 'p' ? 'short' : 'long') + ' arm (' + m[2] + '), band ' + m[3] : name;
  }
  function bandOf(chrom, bp) {
    const B = ctx.doc.map.bands[chrom];
    if (!B) { return null; }
    for (let i = 0; i < B.n; i++) { if (B.s[i] <= bp && bp < B.e[i]) { return { name: chrom.replace(/^chr/, '') + B.o.name[i], s: B.s[i], e: B.e[i] }; } }
    return null;
  }
  // A repeat locus with a pharmacogene call (UGT1A1's TA repeat is *28) or a status off normal: a tour stop.
  function repeatStops() {
    return exploreRows('str').filter((r) => r.placed).map((r) => {
      const call = pgxOf(r.locus) || pgxOf(r.gene);
      const units = [r.a1, r.a2].filter((u) => u !== null && u !== undefined);
      const off = r.status && !/^normal$/i.test(r.status);
      if (!units.length || (!off && !(call && call.status === 'non-normal'))) { return null; }
      return { r, call, units };
    }).filter(Boolean);
  }
  function repeatCaption(x) {
    const r = x.r, U = String(r.unit).toUpperCase(), call = x.call, units = x.units;
    const same = units.length === 2 && units[0] === units[1];
    const mine = units.length === 1 ? '(' + U + ')' + units[0] + ' on its one copy' : same ? '(' + U + ')' + units[0] + ' on both copies'
      : '(' + U + ')' + units[0] + ' and (' + U + ')' + units[1];
    let text = 'The ' + (String(r.locus).toUpperCase() === 'UGT1A1' ? 'promoter of UGT1A1' : r.locus + ' locus') + ' holds a run of ' + U + ' repeats. The reference has (' + U + ')' + r.ref + '; this person has ' + mine + '.';
    if (call) { text += ' Step 27 reads it as ' + call.diplotype + ': ' + String(call.phenotype || call.status).toLowerCase() + '.'; }
    let title = r.locus + ' · ' + U + ' repeat';
    if (String(r.locus).toUpperCase() === 'UGT1A1' && U === 'TA' && units.length === 2 && units.every((u) => u >= 7)) {
      title = 'UGT1A1 · Gilbert syndrome';
      text += ' Two long copies are the usual cause of Gilbert syndrome: the liver clears bilirubin more slowly, which is harmless but can tint the eyes yellow on a fasting day. It also slows the clearing of some medicines, such as irinotecan, which is why it is one for your prescriber.';
    }
    return { title, text };
  }
  async function buildStops() {
    const M = ctx.doc.map, stops = [];
    const PRI = ctx.PRI, level = (r) => ctx.LEVEL_WORDS[r.level] || r.level;
    const finds = shownFindings().slice().sort((a, b) => (PRI[a.level] - PRI[b.level]) || (M.by[a.chrom] - M.by[b.chrom]) || a.s - b.s);
    const reps = repeatStops();
    const pg = exploreRows('pgx').filter((p) => p.placed);
    // The thread the levels follow: the finale's repeat, else the first finding, else a pharmacogene, else chr1.
    let t = null;
    if (reps.length) { const r = reps[0].r; t = { chrom: r.chrom, c: (r.s + r.e) / 2, gene: r.locus }; }
    else if (finds.length) { const r = finds[0]; t = { chrom: r.chrom, c: (r.s + r.e) / 2, gene: r.gene }; }
    else if (pg.length) { t = { chrom: pg[0].chrom, c: (pg[0].s + pg[0].e) / 2, gene: pg[0].gene }; }
    else { const ch = M.chroms[M.by.chr1 !== undefined ? M.by.chr1 : 0]; t = { chrom: ch.n, c: ch.len / 2, gene: null }; }
    const ch = M.chroms[M.by[t.chrom]], short = ch.n.replace(/^chr/, '');
    // The gene's own span, from names.json (the gene file of the chromosome would do as well).
    let gene = null;
    if (t.gene) {
      try {
        const d = await ctx.names(), G = String(t.gene).toUpperCase();
        for (let i = 0; i < (d.name || []).length; i++) { if (String(d.name[i]).toUpperCase() === G && d.chrom[i] === t.chrom) { gene = { name: d.name[i], s: d.s[i], e: d.e[i] }; break; } }
      } catch (e) { gene = null; }
    }
    const nLevels = 7;
    const lv = (k, n) => 'Level ' + n + ' of ' + nLevels + ' · ' + k;
    stops.push({ kicker: lv('Nucleus', 1), title: 'The nucleus', place: { nucleus: true },
      text: 'Every cell keeps its genome in a nucleus about a hundredth of a millimetre across. Each chromosome folds into a territory of its own, the gene-rich ones near the centre. The shapes are drawn in kind, not measured from this person.' });
    stops.push({ kicker: lv('Chromosome', 2), title: 'Chromosome ' + short, place: { chrom: ch.n },
      text: 'One territory unfolds into its chromosome: ' + (ch.len / 1e6).toFixed(0) + ' million bases, drawn end to end. The part you look at straightens first.' });
    const band = bandOf(ch.n, t.c);
    if (band) {
      stops.push({ kicker: lv('Bands', 3), title: 'Band ' + band.name, place: { chrom: ch.n, s: band.s, e: band.e, pad: 2.2 },
        text: 'Stained under a microscope, a chromosome shows light and dark bands, and each band is an address: ' + bandWords(band.name) + '.' });
    }
    if (gene) {
      // The gene with its neighbours, at the scale where the gene rows stand (above chromatin).
      const len = Math.max(1, gene.e - gene.s), W = (ctx.view && ctx.view.W) || 1200;
      const z = Math.min(3.9, Math.max(Math.log10(len * 1.5 / W), 2.15));
      stops.push({ kicker: lv('Genes', 4), title: 'The gene ' + gene.name, place: { chrom: ch.n, c: (gene.s + gene.e) / 2, z },
        text: 'Genes rise above the fibre as sleeves. The bright blocks are exons, the parts read into protein; the thin line between them is intron. The chevrons show the strand it is read along.' });
    } else {
      stops.push({ kicker: lv('Genes', 4), title: 'Genes', place: { chrom: ch.n, c: t.c, z: Math.min(3.1, ctx.levelZ('genes')) },
        text: 'Genes rise above the fibre as sleeves. The bright blocks are exons, the parts read into protein; the thin line between them is intron.' });
    }
    stops.push({ kicker: lv('Chromatin', 5), title: 'Chromatin', place: { chrom: ch.n, c: t.c, z: 1.25 },
      text: 'Closer in, DNA wraps around spools of protein, the nucleosomes, about one every 200 bases. That is the textbook spacing, drawn in kind: not where this person’s sit.' });
    stops.push({ kicker: lv('Helix', 6), title: 'The double helix', place: { chrom: ch.n, c: t.c, z: 0.05 },
      text: 'The two strands of DNA twist around each other once every 10.5 bases. Each rung is a pair of bases.' });
    stops.push({ kicker: lv('Bases', 7), title: 'Bases', place: { chrom: ch.n, c: t.c, z: -1.3 },
      text: 'A pairs with T and C with G. The letters are the reference genome, GRCh38. Where this person differs, a panel above shows their own copies.' });
    // The person's open findings, then the repeat stops (the finale).
    const repGenes = {};
    reps.forEach((x) => { repGenes[String(x.r.locus).toUpperCase()] = 1; });
    const fs = finds.filter((r) => !(r.gene && repGenes[String(r.gene).toUpperCase()]));
    fs.slice(0, 8).forEach((r, i) => {
      stops.push({ kicker: 'Your findings · ' + (i + 1) + ' of ' + Math.min(8, fs.length), title: (r.gene ? r.gene + ' · ' : '') + level(r), place: findingHit(r).place, hit: findingHit(r),
        text: (r.phrase || r.title + '.') + ' The card has the details and a link to the finding’s own page.' });
    });
    reps.forEach((x) => {
      const cap = repeatCaption(x);
      const f = finds.find((r) => r.gene && String(r.gene).toUpperCase() === String(x.r.locus).toUpperCase());
      stops.push({ kicker: 'Your findings · a repeat', title: cap.title, text: cap.text, hit: f ? findingHit(f) : null,
        place: { chrom: x.r.chrom, c: (x.r.s + x.r.e) / 2, z: -1.3 } });
    });
    return stops;
  }
  function tourStop(i) {
    if (i < 0 || i >= tour.stops.length) { return; }
    tour.i = i;
    window.clearTimeout(tour.timer); window.clearInterval(tour.poll);
    const st = tour.stops[i];
    ctx.select(null);
    ctx.flyTo(st.place);
    drawTour();
    // Once the camera arrives: the card of a finding stop, then (playing) a pause to read, then the next stop.
    tour.poll = window.setInterval(() => {
      if (ctx.moving) { return; }
      window.clearInterval(tour.poll);
      if (st.hit && tour.i === i) { ctx.select(st.hit); }
      if (tour.playing) {
        const dwell = Math.min(11000, Math.max(5200, 2400 + st.text.length * 32));
        tour.timer = window.setTimeout(() => {
          if (!tour.playing || tour.i !== i) { return; }
          if (i + 1 < tour.stops.length) { tourStop(i + 1); } else { tour.playing = false; drawTour(); }
        }, dwell);
      }
    }, 150);
  }
  function drawTour() {
    tourBox.textContent = '';
    const st = tour.stops[tour.i];
    if (!st) { return; }
    tourBox.append(el('p', { 'class': 'xp-tour-k' }, 'Guided tour · ' + (tour.i + 1) + ' of ' + tour.stops.length + ' · ' + st.kicker));
    tourBox.append(el('h2', { id: 'xp-tour-h' }, st.title));
    tourBox.append(el('p', { 'class': 'xp-tour-t' }, st.text));
    const prog = el('div', { 'class': 'xp-tour-prog', 'aria-hidden': 'true' });
    tour.stops.forEach((x, j) => prog.append(el('span', { 'class': j < tour.i ? 'done' : j === tour.i ? 'now' : '' })));
    tourBox.append(prog);
    const ctl = el('div', { 'class': 'xp-tour-ctl' });
    const back = el('button', { type: 'button', 'aria-label': 'Previous stop' }, '‹ Back');
    back.disabled = tour.i === 0;
    back.addEventListener('click', () => { tour.playing = false; tourStop(tour.i - 1); });
    const play = el('button', { type: 'button', 'class': 'xp-tour-play' }, tour.playing ? 'Pause' : 'Play');
    play.addEventListener('click', () => { tour.playing = !tour.playing; if (tour.playing && tour.i === tour.stops.length - 1) { tourStop(0); } else { tourStop(tour.i); } });
    const next = el('button', { type: 'button', 'class': 'xp-tour-next' }, tour.i === tour.stops.length - 1 ? 'Finish' : 'Next ›');
    next.addEventListener('click', () => { if (tour.i === tour.stops.length - 1) { endTour(); } else { tourStop(tour.i + 1); } });
    const end = el('button', { type: 'button', 'class': 'xp-tour-end', 'aria-label': 'End the tour (Esc)' }, 'End');
    end.append(el('span', { 'class': 'xp-esc', 'aria-hidden': 'true' }, ' · Esc'));
    end.addEventListener('click', () => endTour());
    ctl.append(back, play, next, end);
    tourBox.append(ctl);
  }
  async function startTour() {
    if (!ready || tour.building) { return; }
    closeOthers('tour');
    tour.building = true;
    tour.stops = await buildStops();
    tour.building = false;
    tour.playing = true;
    tourBox.hidden = false;
    doc.body.classList.add('xp-touring', 'xp-side');
    tourStop(0);
    const firstBtn = tourBox.querySelector('.xp-tour-play');
    if (firstBtn) { firstBtn.focus({ preventScroll: true }); }
  }
  function endTour(quiet) {
    tour.playing = false; tour.i = -1;
    window.clearTimeout(tour.timer); window.clearInterval(tour.poll);
    tourBox.hidden = true;
    tourBox.textContent = '';
    doc.body.classList.remove('xp-touring', 'xp-side');
    if (quiet !== true) { tourBtn.focus({ preventScroll: true }); }
  }
  tourBtn.addEventListener('click', () => { if (tour.i >= 0) { endTour(); } else { startTour(); } });
  // A hand on the view pauses the tour; the caption stays, so Next or Play carries on.
  ['pointerdown', 'wheel'].forEach((ev) => canvas.addEventListener(ev, () => {
    if (tour.i >= 0 && tour.playing) { tour.playing = false; window.clearTimeout(tour.timer); drawTour(); }
  }, { passive: true }));

  // --- the saved image: the view, the words over it and a caption, as a PNG on this computer -----------------
  function day() {
    const d = new Date();
    return d.getFullYear() + '-' + String(d.getMonth() + 1).padStart(2, '0') + '-' + String(d.getDate()).padStart(2, '0');
  }
  let lastShot = null;
  async function saveImage() {
    if (!ready) { return; }
    const shot = await ctx.capture();
    const src = shot.canvas, dpr = shot.dpr, band = Math.round(42 * dpr);
    const out = doc.createElement('canvas');
    out.width = src.width; out.height = src.height + band;
    const g = out.getContext('2d');
    g.fillStyle = '#0e0f10';
    g.fillRect(0, 0, out.width, out.height);
    g.drawImage(src, 0, 0);
    g.setTransform(dpr, 0, 0, dpr, 0, src.height);
    g.fillStyle = 'rgba(255,255,255,.085)';
    g.fillRect(0, 0, shot.W, 1);
    const d = ctx.describe(shot.view), where = d.crumbs.slice(1).map((c) => c.label).join(' › ') || 'The nucleus';
    g.textBaseline = 'middle';
    g.font = '12.5px ' + ctx.fonts.mono;
    g.fillStyle = '#f0efec';
    g.textAlign = 'left';
    g.fillText(where, 18, 21);
    g.textAlign = 'right';
    g.font = '12px ' + ctx.fonts.sans;
    g.fillStyle = '#8f8d86';
    const right = day() + '  ·  ', brand = 'OwnGenome · research software';
    g.fillText(brand, shot.W - 18, 21);
    const bw = g.measureText(brand).width;
    g.fillStyle = '#8f8d86';
    g.fillText(right, shot.W - 18 - bw, 21);
    const name = 'genome-3d-' + (ctx.address() || 'genome').replace(/[^A-Za-z0-9.-]+/g, '-') + '-' + day() + '.png';
    out.toBlob((blob) => {
      if (!blob) { say('The image could not be made in this browser'); return; }
      lastShot = blob;
      const url = URL.createObjectURL(blob), a = el('a', { href: url, download: name, hidden: '' });
      doc.body.append(a);
      a.click();
      a.remove();
      window.setTimeout(() => URL.revokeObjectURL(url), 4000);
      const canCopy = !!(navigator.clipboard && window.ClipboardItem);
      say('Saved ' + name + ' on this computer. Nothing was uploaded.', canCopy ? { label: 'Copy it too', fn: copyShot } : null);
    }, 'image/png');
  }
  async function copyShot() {
    if (!lastShot) { return; }
    try { await navigator.clipboard.write([new window.ClipboardItem({ 'image/png': lastShot })]); say('Copied to the clipboard'); }
    catch (e) { say('The clipboard refused the image: ' + String((e && e.message) || e).slice(0, 80)); }
  }
  shotBtn.addEventListener('click', saveImage);

  // --- about this view ----------------------------------------------------------------------------------------
  const SVGNS = 'http://www.w3.org/2000/svg';
  function glyphSvg(lv) {
    const col = ctx.LV[lv] || ctx.LV.info, svg = doc.createElementNS(SVGNS, 'svg');
    svg.setAttribute('viewBox', '-8 -8 16 16'); svg.setAttribute('width', '16'); svg.setAttribute('height', '16'); svg.setAttribute('aria-hidden', 'true');
    const add = (tag, attrs) => { const n = doc.createElementNS(SVGNS, tag); Object.keys(attrs).forEach((k) => n.setAttribute(k, attrs[k])); svg.append(n); };
    if (lv === 'act') { add('path', { d: 'M0 -6.5 L6.5 0 L0 6.5 L-6.5 0 Z', fill: col }); }
    else if (lv === 'medicine') { add('rect', { x: -7, y: -3.5, width: 14, height: 7, rx: 3.5, fill: col }); }
    else if (lv === 'review') { add('path', { d: 'M0 -6 L6.5 5.5 L-6.5 5.5 Z', fill: col }); }
    else if (lv === 'carrier') { add('circle', { r: 5.5, fill: 'none', stroke: col, 'stroke-width': 1.6 }); add('circle', { r: 2.4, fill: 'none', stroke: col, 'stroke-width': 1.6 }); }
    else { add('circle', { r: 5, fill: 'none', stroke: col, 'stroke-width': 1.8 }); }
    return svg;
  }
  const LEVEL_TEXT = {
    nucleus: 'The whole genome as it sits in a cell: one territory per chromosome, folded. Drawn in kind.',
    chromosome: 'One chromosome unfolded into a rod, end to end, its centromere pinched.',
    bands: 'The light and dark bands a stain shows under a microscope, each with its address (2q37.1).',
    genes: 'Genes as sleeves over the fibre: exons bright, introns thin, chevrons for the strand. From GENCODE.',
    chromatin: 'DNA wound on nucleosomes, one about every 200 bases: the textbook picture, not this person’s.',
    helix: 'The double helix, 10.5 bases a turn; each rung a base pair, coloured by its bases.',
    bases: 'The letters of the reference genome, GRCh38; this person’s own copies in a panel where they differ.',
  };
  function drawAbout() {
    about.textContent = '';
    const head = el('div', { 'class': 'xp-panel-head' });
    head.append(el('h2', { id: 'xp-about-h' }, 'About this view'));
    const x = el('button', { type: 'button', 'class': 'xp-x', 'aria-label': 'Close' }, '×');
    x.addEventListener('click', () => showAbout(false));
    head.append(x);
    about.append(head);
    about.append(el('p', { 'class': 'xp-lede' }, 'One genome, zoomed without a break from the nucleus of a cell to single bases. Scroll or pinch to zoom, drag to move or turn, and click a mark for its card.'));
    about.append(el('h3', {}, 'The levels'));
    const lvl = el('dl', { 'class': 'xp-about-levels' });
    ctx.levels.forEach((l) => { lvl.append(el('dt', {}, l.label), el('dd', {}, LEVEL_TEXT[l.key] || '')); });
    about.append(lvl);
    about.append(el('h3', {}, 'Colours'));
    const bases = el('div', { 'class': 'xp-key-row' });
    [['A', 'adenine'], ['C', 'cytosine'], ['G', 'guanine'], ['T', 'thymine']].forEach(([b, w]) => {
      const chip = el('span', { 'class': 'xp-base', 'aria-hidden': 'true' }, b);
      chip.style.background = BASE_COLOUR[b];
      const it = el('span', { 'class': 'xp-key' });
      it.append(chip, el('span', {}, b + ' · ' + w));
      bases.append(it);
    });
    about.append(el('p', { 'class': 'xp-key-cap' }, 'Bases. A pairs with T, C with G.'), bases);
    const lvs = el('div', { 'class': 'xp-key-row' });
    ['act', 'medicine', 'review', 'carrier', 'info'].forEach((k) => {
      const it = el('span', { 'class': 'xp-key' });
      it.append(glyphSvg(k), el('span', {}, ctx.LEVEL_WORDS[k] || k));
      lvs.append(it);
    });
    about.append(el('p', { 'class': 'xp-key-cap' }, 'Findings, by what to do about them. Each has its own shape, never a colour alone.'), lvs);
    const bands = el('div', { 'class': 'xp-key-row' });
    const ramp = el('span', { 'class': 'xp-ramp', 'aria-hidden': 'true' });
    const it = el('span', { 'class': 'xp-key' });
    it.append(ramp, el('span', {}, 'G-bands, pale (few genes stain) to dark'));
    const brass = el('span', { 'class': 'xp-key' });
    brass.append(el('span', { 'class': 'xp-sw xp-sw-brass', 'aria-hidden': 'true' }), el('span', {}, 'Brass: where you are, what you picked, a repeat locus'));
    bands.append(it, brass);
    about.append(el('p', { 'class': 'xp-key-cap' }, 'The rest.'), bands);
    about.append(el('h3', {}, 'Layers on this page'));
    const ll = el('dl', { 'class': 'xp-about-layers' });
    ctx.layers.forEach((L) => {
      const s = L.state ? L.state() : { state: 'ready' };
      const ok = s && s.state !== 'missing' && s.state !== 'unreadable' && s.state !== 'loading';
      ll.append(el('dt', {}, L.label || L.name), el('dd', { 'data-state': s.state }, ok ? (s.count === undefined ? 'drawn' : s.count + ' drawn') + (s.cut ? ' · ' + s.cut : '') : s.state === 'loading' ? 'loading' : 'not drawn' + (s.note ? ': ' + s.note : '')));
    });
    about.append(ll);
    about.append(el('h3', {}, 'Privacy'));
    about.append(el('p', { 'class': 'xp-privacy' }, 'Everything here stays on this computer. The page draws from this site’s own files: no outside service, no fonts from the web, nothing uploaded. A saved image goes to your own downloads folder.'));
    about.append(el('p', { 'class': 'xp-note' }, 'OwnGenome is research software, not a medical device. Talk to a doctor or a genetic counsellor before acting on a result.'));
  }
  let aboutFrom = null;
  function showAbout(on) {
    about.hidden = !on; aboutBack.hidden = !on;
    aboutBtn.setAttribute('aria-expanded', on ? 'true' : 'false');
    if (on) {
      closeOthers('about');
      aboutFrom = doc.activeElement;
      drawAbout();
      about.focus({ preventScroll: true });
    } else if (aboutFrom && aboutFrom.focus) { aboutFrom.focus({ preventScroll: true }); aboutFrom = null; }
  }
  aboutBtn.addEventListener('click', () => showAbout(about.hidden));
  aboutBack.addEventListener('click', () => showAbout(false));
  // The sheet keeps the focus inside while it is open.
  about.addEventListener('keydown', (e) => {
    if (e.key !== 'Tab') { return; }
    const f = Array.prototype.filter.call(about.querySelectorAll('button, a[href], summary, [tabindex]'), (n) => !n.hidden && n.tabIndex >= 0);
    if (!f.length) { return; }
    if (e.shiftKey && (doc.activeElement === f[0] || doc.activeElement === about)) { e.preventDefault(); f[f.length - 1].focus(); }
    else if (!e.shiftKey && doc.activeElement === f[f.length - 1]) { e.preventDefault(); f[0].focus(); }
  });

  // --- keys: with the canvas focused, or anywhere for /, ? and the tour's and the sheet's own keys ---
  doc.addEventListener('keydown', (e) => {
    if (e.metaKey || e.ctrlKey || e.altKey) { return; }
    const t = e.target, typing = t && (t.tagName === 'INPUT' || t.tagName === 'TEXTAREA' || t.isContentEditable);
    if (typing) { return; }
    if (!about.hidden) { if (e.key === 'Escape') { e.preventDefault(); showAbout(false); } return; }
    if (e.key === '/') { e.preventDefault(); findBox.focus(); return; }
    if (e.key === '?' && ready) { e.preventDefault(); showAbout(true); return; }
    if (tour.i >= 0) {
      const inTour = t === canvas || t === doc.body || tourBox.contains(t);
      if (e.key === 'Escape') { e.preventDefault(); endTour(); return; }
      if (inTour && e.key === 'ArrowRight' && tour.i + 1 < tour.stops.length) { e.preventDefault(); tour.playing = false; tourStop(tour.i + 1); return; }
      if (inTour && e.key === 'ArrowLeft' && tour.i > 0) { e.preventDefault(); tour.playing = false; tourStop(tour.i - 1); return; }
    }
    if (e.key === 'Escape' && !cmpBox.hidden && cmpBox.contains(t)) { e.preventDefault(); showCompare(false); cmpBtn.focus(); return; }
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
    window.location.href = './' + (window.location.hash || '').replace(/&with=[^&]*/g, '');
  });
  return { say };
}
