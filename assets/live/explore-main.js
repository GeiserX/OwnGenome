// explore-main.js: the 3D genome explorer's boot, data, camera, address and wiring (docs/design/genome-explorer-3d.md).
//
// One state drives every visual: the camera {ci, c, z, yaw, pitch}, where ci is the chromosome in focus, c the
// base at the centre of view, z = log10(bases per CSS pixel), and yaw and pitch turn the nucleus. Above the
// chromosome's own fit (zFit, the scale at which it spans 88% of the width) z drives the dive into the nucleus
// and the unfold; below it, z is the literal scale of the rod. Each frame turns the camera into a `view`
// (makeView below) with the stage weights that cross-fade one level into the next. No mode switches.
//
// ---------------------------------------------------------------------------------------------------------
// The API for layers and UI (explore-layers.js, explore-ui.js, and later lanes)
//
//   A layer is a plain object, registered with ctx.register(layer) (createLayers() in explore-layers.js
//   returns the built-in ones; every hook is optional):
//     name                      'findings', 'roh', 'sv', ... (unique)
//     label                     words for the layer list ('Runs of homozygosity')
//     noun                      [one, many] for the text line ('finding', 'findings'); default the label
//     init(ctx)                 once, after map.json and explore.json are read; may return a Promise
//     state()                   {state: 'ready' | 'missing' | 'unreadable' | 'loading', note, count, cut?}: the layer
//                               list (cut: words it shows beside the count when the layer draws fewer than it has)
//     frame(view)               each frame, before anything draws: compute what is in view
//     draw(pass)                pass.kind 'gl': push shapes with pass.shapes (rect, seg, disc, glyph,
//                               chevron; CSS px, see explore-gl.js) over the fibre; pass.kind 'overlay':
//                               words with pass.g (a 2D canvas context, CSS px). pass.view is the view.
//     pick(x, y, view)          the mark under a CSS-px point, or null: a hit {layer, kind, id, tip, place,
//                               card?}. card: {level, title, gene, where, change, phrase, href} for the
//                               finding card; place: {chrom, s, e} to fly to.
//     items(view)               the marks in view, [{kind, id, words, place, hit}], for the text line and
//                               the keyboard list
//     search(q)                 [{kind, words, place, hit?}] for the search box (only what the veil shows)
//     alleles(chrom, a, b)      the person's alleles to draw at the base level: [{id, s, e, kind: 'snv' |
//                               'repeat', label, summary, ref?, motif?, refUnits?, copies: [{label,
//                               allele | units}]}] (explore-fibre.js drawAlleles)
//
//   ctx, handed to layers and the UI:
//     ctx.doc.map               the prepared map.json (chroms, bands, findings rows, roh, layers, text)
//     ctx.doc.explore           explore.json as read (null when missing); ctx.doc.exploreState {state, note}
//     ctx.veil.shows(row)       a findings row of map.json: drawn now? (map.js shownRow, the same rule)
//     ctx.veil.tagOpen(id)      a row of another layer carrying a veil tag (a finding id, or null)
//     ctx.view                  the last frame's view: W, H, ci, ch, c, z, bpp, bppS, a, b, x(bp), bpAt(px),
//                               u (unfold), f (dive), dim, ribbonY, ribbonR, fibreTop, fibreHalf, level, the
//                               stage weights (wGenes, wCoil, wNuc, wHelix, wLetters, wUntwist), gene, seq,
//                               laneTop (the top of the gene rows: stand marks above it), panelTop (the
//                               top of the allele panels, or null), promoter {name, d} (bases upstream)
//     ctx.place(chrom, bp)      where a base is on screen now, on the fibre or in its territory:
//                               {x, y, r, depth, alpha, w} or null
//     ctx.flyTo(place)          an eased flight; place {chrom, s, e} | {chrom} | {chrom, c, z} | {nucleus: true}
//     ctx.jumpTo(place)         the same without the flight
//     ctx.zoomBy(f), ctx.pan(fraction of the view), ctx.chromStep(+1|-1), ctx.stepOut(), ctx.home()
//     ctx.select(hit | null), ctx.selected
//     ctx.on(event, fn)         'ready' (documents read), 'frame' (view), 'settle' (view, once the camera
//                               stops), 'hover' ({hit, x, y}), 'select' (hit), 'place' (the address changed),
//                               'level' (the level in view changed)
//     ctx.genes(chrom)          the chromosome's gene file, fetched once: {state: 'none' | 'loading' |
//                               'ready' | 'failed', g, x (columns), note}
//     ctx.names()               a Promise of names.json {name, chrom, s, e}
//     ctx.seq(chrom, a, b)      the reference bases: {state: 'ready' | 'loading' | 'missing', note, at(i)}
//     ctx.alleles(chrom, a, b)  every layer's alleles there
//     ctx.fetchGz(url)          a gzip-wrapped JSON file; ctx.url(rel) resolves a path beside the page
//     ctx.describe(view)        {crumbs: [{label, place}], words}: what is in view, in words
//     ctx.levels, ctx.levelOf(view), ctx.parsePlace(text), ctx.address(): the 2D map's address words
//     ctx.say(words)            a short message (the UI shows it); ctx.redraw()
//     ctx.moving                true while the camera flies or eases; ctx.on('arrive') once a flight or jump ends
//     ctx.param(key[, value])   an extra word of the address after the place (#chr2:1-2&with=DEMO-002): read it,
//                               or set it (null removes it); ctx.on('params', {with, ...}) when the address
//                               brings new ones. The place part stays the 2D map's, so the 2D link drops them.
//     ctx.capture()             a Promise of a canvas: the next frame, the 3D and the words over it, composited
//     ctx.focusGene(view)       the gene the view is about: one a mark in view names, else the one whose body
//                               holds the centre, else the nearest in view: {name, s, e} or null
//     ctx.LV, ctx.PRI, ctx.LEVEL_WORDS, ctx.fonts, ctx.reduced
// ---------------------------------------------------------------------------------------------------------
'use strict';
import { createTargets, createShapes, createPicker, clamp, lerp, smooth } from './explore-gl.js';
import { createScene } from './explore-scene.js';
import { createFibre } from './explore-fibre.js';
import { createLayers } from './explore-layers.js';
import { createUI } from './explore-ui.js';
import { watchRelatives } from './explore-share.js';

const root = document.documentElement;
const MODE = root.getAttribute('data-mode') || 'live';
const RUN = root.getAttribute('data-run') || '';
const reduced = !!(window.matchMedia && window.matchMedia('(prefers-reduced-motion: reduce)').matches);
const LV = { act: '#d03b3b', medicine: '#ec835a', review: '#fab219', carrier: '#9085e9', trust: '#c3c2b7', info: '#c3c2b7' };
const PRI = { act: 0, medicine: 1, review: 2, carrier: 3, trust: 4, info: 5 };
const LEVEL_WORDS = (window.PGPUI && window.PGPUI.LEVEL_WORDS) ||
  { act: 'Take to a doctor', medicine: 'Tell your prescriber', review: 'Worth a look', carrier: 'For family planning', trust: 'Data quality', info: 'For information' };
const FONTS = { sans: 'system-ui, -apple-system, "Segoe UI", sans-serif', serif: 'ui-serif, "New York", "Iowan Old Style", Palatino, Georgia, serif',
  mono: 'ui-monospace, "SF Mono", Menlo, monospace' };
const CLOSED_TEXT = "This child's report stays closed until every result to act on in adult life is opened on purpose.";
const UNREAD_TEXT = "This page could not read this run's state, so it keeps its results closed.";
const Z_MIN = -1.55;          // about 35 px per base
const SEQ_TILE = 4096;

// --- the documents ---------------------------------------------------------------------------------------
// Columns as map.js reads them: starts as gaps (ds), ends as lengths (l); s, e and the running maximum of e
// rebuilt in one pass, so a view [a, b) is a binary search on the maximum.
function columns(o) {
  const n = (o.ds || []).length, s = new Float64Array(n), e = new Float64Array(n), me = new Float64Array(n);
  let at = 0, m = 0;
  for (let i = 0; i < n; i++) { at += o.ds[i]; s[i] = at; e[i] = at + o.l[i]; m = Math.max(m, e[i]); me[i] = m; }
  return { n, s, e, me, o };
}
function first(c, a) {
  let lo = 0, hi = c.n;
  while (lo < hi) { const mid = (lo + hi) >> 1; if (c.me[mid] > a) { hi = mid; } else { lo = mid + 1; } }
  return lo;
}
// The same reading of map.json as map.js prepare(): the person, the chromosomes they have, the bands, the
// findings rows with their veil tags resolved to ids, the runs of homozygosity.
function prepare(d) {
  const person = (d.people || [])[0] || {};
  const per = (d.per || {})[person.id] || {};
  const chroms = ((d.ref && d.ref.chroms) || []).filter((c) => !(c.n === 'chrY' && person.has_y === false));
  const by = {};
  chroms.forEach((c, i) => { by[c.n] = i; });
  const bands = {}, roh = {};
  chroms.forEach((c) => {
    if (d.ref.bands && d.ref.bands[c.n]) { bands[c.n] = columns(d.ref.bands[c.n]); }
    if (per.roh && per.roh[c.n]) { roh[c.n] = columns(per.roh[c.n]); }
  });
  const f = per.findings || {}, veilIds = (d.dict && d.dict.veil) || [];
  const rows = [];
  (f.id || []).forEach((fid, i) => {
    if (!(f.chrom[i] in by)) { return; }
    rows.push({ id: fid, level: f.level[i], gate: f.gate[i], chrom: f.chrom[i], pos: f.pos[i], s: f.s[i], e: f.e[i],
      gene: f.gene[i], title: f.title[i], href: f.href[i], phrase: f.phrase[i], veil: f.veil[i] >= 0 ? veilIds[f.veil[i]] : null,
      hgvs: (f.hgvs || [])[i] || '', zyg: (f.zyg || [])[i] || '' });
  });
  const gated = {};
  rows.forEach((r) => { if (r.gate) { gated[r.id] = r; } });
  const closable = veilIds.slice();
  rows.forEach((r) => { if (r.veil && r.level === 'act' && !r.gate && closable.indexOf(r.id) < 0) { closable.push(r.id); } });
  return { doc: d, id: person.id, label: person.label || person.id, person, chroms, by, bands, roh, findings: rows, gated,
    veilIds, closable, layers: d.layers || {}, text: d.text || {}, art: (d.dict && d.dict.art) || [], gencode: (d.ref && d.ref.gencode) || null };
}

function pageUrl(rel) { return new URL(rel, window.location.href).href; }
function login() { window.location.href = '/login?next=' + encodeURIComponent(window.location.pathname); }
// A JSON file, or null (a 401 goes to the login).
async function getJSON(rel) {
  try {
    const r = await fetch(pageUrl(rel), { credentials: 'same-origin', cache: 'no-store' });
    if (r.status === 401) { login(); return null; }
    return r.ok ? await r.json() : null;
  } catch (e) { return null; }
}
// A gzip-wrapped JSON file, or an error carrying the server's first line (og's reason on a 404).
async function fetchGz(url) {
  const r = await fetch(url, { credentials: 'same-origin' });
  if (r.status === 401) { login(); throw new Error('sign in first'); }
  if (!r.ok) { const t = await r.text().catch(() => ''); const e = new Error((t || '').trim().split('\n')[0] || ('the server answered ' + r.status)); e.status = r.status; throw e; }
  const text = await new Response(r.body.pipeThrough(new window.DecompressionStream('gzip'))).text();
  return JSON.parse(text);
}

// The page's gate, by the person page's rule (core.js, person.js mapVeil). One reading decides who this is and
// which results the page has, as the person page reads them: on the live site its snapshot (snapshot.json: the
// run's state and its results, one document under one ETag), whose hash then asks for map.json and explore.json
// built from those same results; in a replay, the last recorded state and results.json. A state or snapshot that
// cannot be read holds the page at once, whatever results arrive. On a child's page with a result to act on it
// holds everything, as the person page's gate does, and points to that page: this page opens nothing.
// The family part of a state, as og live writes it (plugins.family, og-live member_state): null for a person in no
// family, a member entry otherwise: {kind: 'member', families: [{name, url}], child: true | false}, or with
// unknown: true in place of child. Anything else (no plugins, no family key, a value of another shape, a field the
// family rule reads missing or of the wrong type) is undefined, and holds the page: a state that does not say
// whether this is a child is read as a possible child, never as an adult.
function familyOf(state) {
  const plugins = state && typeof state === 'object' ? state.plugins : null;
  if (!plugins || typeof plugins !== 'object' || Array.isArray(plugins) || !Object.prototype.hasOwnProperty.call(plugins, 'family')) { return undefined; }
  const fam = plugins.family;
  if (fam === null) { return null; }
  if (!fam || typeof fam !== 'object' || Array.isArray(fam) || fam.kind !== 'member') { return undefined; }
  const bool = (x) => x === undefined || typeof x === 'boolean';
  if (!bool(fam.child) || !bool(fam.unknown) || (typeof fam.child !== 'boolean' && fam.unknown !== true)) { return undefined; }
  const entry = (f) => !!f && typeof f === 'object' && !Array.isArray(f) && typeof f.name === 'string' && typeof f.url === 'string';
  return Array.isArray(fam.families) && fam.families.every(entry) ? fam : undefined;
}
function isChild(fam) { return !!(fam && (fam.unknown || fam.child !== false)); }
function decide(state, res, key) {
  const fam = familyOf(state);
  if (fam === undefined) { return { held: true, words: UNREAD_TEXT }; }
  const child = isChild(fam);
  const acts = res && Array.isArray(res.findings) ? res.findings.filter((x) => x && x.level === 'act') : null;
  if (child && (!acts || acts.length)) { return { held: true, words: CLOSED_TEXT }; }
  return { closedPage: child, results: res && Array.isArray(res.findings) ? res : null, key, families: fam ? fam.families : [] };
}
async function readGate() {
  const unread = { held: true, words: UNREAD_TEXT };
  if (MODE === 'replay') {
    const st = await getJSON('frames.json');
    // The last recorded frame, when it is one: a frame that is not an object (null too) holds the page.
    const frames = st && typeof st === 'object' && Array.isArray(st.frames) ? st.frames : [];
    const last = frames.length ? frames[frames.length - 1] : null;
    const state = last && typeof last === 'object' ? last.state : null;
    if (!state || typeof state !== 'object') { return unread; }
    return decide(state, await getJSON('results.json'), null);
  }
  try {
    const r = await fetch(pageUrl('snapshot.json'), { credentials: 'same-origin', cache: 'no-store' });
    if (r.status === 401) { login(); return unread; }
    const m = /^"([a-f0-9]{64})"$/.exec(r.headers.get('ETag') || '');
    if (!r.ok || !m) { return unread; }
    const doc = await r.json();
    if (!doc || !doc.state || !doc.state.run || !Array.isArray(doc.state.steps) || !doc.state.plugins ||
        !doc.results || !Array.isArray(doc.results.chapters)) { return unread; }
    return decide(doc.state, doc.results, m[1]);
  } catch (e) { return unread; }
}
// A document built from the page's snapshot, in live mode.
function docUrl(name, gate) { return gate.key ? name + '?snapshot=' + encodeURIComponent(gate.key) : name; }
// The veil. Every id either document tags a row with is closed unless the page's own rule says its result is open:
// a gated result (map.json's gate column, explore.json's dict.gate) is closed on every page, an adult's too; an id
// whose gate neither document states is closed; on a child's page (with no result to act on left) a result is
// open only when it is one of this page's results.
function makeVeil(M, E, gate) {
  const known = gate.results ? new Set(gate.results.findings.map((x) => x && x.id)) : null;
  const inResults = (id) => (known ? known.has(id) : false);
  const gated = {};
  M.findings.forEach((r) => { gated[r.id] = !!r.gate || !!gated[r.id]; });
  const xIds = (E && E.dict && E.dict.veil) || [], xGate = (E && E.dict && E.dict.gate) || [];
  xIds.forEach((id, k) => { gated[id] = xGate[k] !== false || !!gated[id]; });
  function state(id) {
    if (!(id in gated) || gated[id]) { return 'closed'; }
    if (!gate.closedPage) { return 'open'; }
    return inResults(id) ? 'open' : 'closed';
  }
  return {
    state,
    shows(r) {
      const own = M.closable.indexOf(r.id) < 0 || state(r.id) !== 'closed';
      // map.js shownRow: a finding of this page's results is not hidden by another result's tag.
      const tag = inResults(r.id) || !r.veil || state(r.veil) !== 'closed';
      return own && tag;
    },
    tagOpen(id) { return !id || state(id) !== 'closed'; },
  };
}

// --- the flight: van Wijk and Nuij's smooth zoom-and-pan, in (centre, span) ----------------------------
function smoothZoom(c0, w0, c1, w1) {
  const rho = 1.35, rho2 = rho * rho, rho4 = rho2 * rho2, dx = c1 - c0, d2 = dx * dx;
  if (d2 < 1e-9 * w0 * w0) {
    const S = Math.log(w1 / w0) / rho;
    return { S: Math.abs(S), at: (t) => [c0, w0 * Math.exp(rho * t * S)] };
  }
  const d1 = Math.sqrt(d2);
  const b0 = (w1 * w1 - w0 * w0 + rho4 * d2) / (2 * w0 * rho2 * d1), b1 = (w1 * w1 - w0 * w0 - rho4 * d2) / (2 * w1 * rho2 * d1);
  const r0 = Math.log(Math.sqrt(b0 * b0 + 1) - b0), r1 = Math.log(Math.sqrt(b1 * b1 + 1) - b1), S = (r1 - r0) / rho;
  return { S, at(t) {
    const s = t * S, ch = Math.cosh(r0);
    const u = w0 / (rho2 * d1) * (ch * Math.tanh(rho * s + r0) - Math.sinh(r0));
    return [c0 + u * dx, w0 * ch / Math.cosh(rho * s + r0)];
  } };
}
function easeInOut(t) { return t < 0.5 ? 4 * t * t * t : 1 - Math.pow(-2 * t + 2, 3) / 2; }
function angleTo(a, b) { let d = (b - a) % (Math.PI * 2); if (d > Math.PI) { d -= Math.PI * 2; } if (d < -Math.PI) { d += Math.PI * 2; } return a + d; }

// --- boot ------------------------------------------------------------------------------------------------
const canvas = document.getElementById('xp-gl');
const overlayCanvas = document.getElementById('xp-ov');
const g2d = overlayCanvas.getContext('2d');
const gl = canvas.getContext('webgl2', { antialias: false, alpha: false, depth: false, stencil: false, premultipliedAlpha: false, powerPreference: 'high-performance' });

const handlers = {};
function on(ev, fn) { (handlers[ev] = handlers[ev] || []).push(fn); }
function emit(ev, data) { (handlers[ev] || []).forEach((fn) => { try { fn(data); } catch (e) { console.error(e); } }); }

let M = null, E = null, exploreState = { state: 'loading' }, veil = null, gateInfo = null;
let W = 0, H = 0, DPR = 1, raf = 0, last = 0, t0 = performance.now(), view = null, grow = reduced ? 1 : 0, failure = null;
let selected = null, hover = null, hoverChrom = -1, lastLevel = '', settleT = 0, hashT = 0, idleSince = performance.now();
const cam = { ci: 0, c: 0, z: 7.5, yaw: 0.6, pitch: 0.18 }, tgt = { ci: 0, c: 0, z: 7.5, yaw: 0.6, pitch: 0.18 };
let flight = null;
const layers = [];
const params = {};
let captures = [];
const genesCache = {}, seqCache = new Map();
let namesPromise = null, seqInflight = 0;
const seqQueue = [];

let targets = null, shapes = null, scene = null, fibre = null, picker = null;
if (!gl) {
  failure = 'This browser cannot draw WebGL2, which the 3D explorer needs. The 2D map on the person page shows the same genome.';
} else {
  try {
    targets = createTargets(gl);
    shapes = createShapes(gl);
    scene = createScene(gl, shapes);
    picker = createPicker(gl);
  } catch (e) {
    failure = 'The 3D explorer could not start its drawing: ' + String(e.message || e).slice(0, 160);
  }
}

function zFit(ci) { return Math.log10(M.chroms[ci].len / (Math.max(W, 320) * 0.88)); }
function zTop() { return M ? Math.max(...M.chroms.map((c, i) => zFit(i))) + 2.25 : 7.5; }
function bppOf(z, ci) { return Math.min(Math.pow(10, z), M ? Math.pow(10, zFit(ci)) : 1e9); }
function clampC(c, ci, z) {
  const len = M.chroms[ci].len, span = bppOf(z, ci) * W;
  return span >= len ? len / 2 : clamp(c, span / 2, len - span / 2);
}
function clampTgt() {
  tgt.z = clamp(tgt.z, Z_MIN, zTop());
  tgt.pitch = clamp(tgt.pitch, -1.25, 1.25);
  tgt.c = clampC(tgt.c, tgt.ci, tgt.z);
}

const LEVELS = [
  { key: 'nucleus', label: 'Nucleus' }, { key: 'chromosome', label: 'Chromosome' }, { key: 'bands', label: 'Bands' },
  { key: 'genes', label: 'Genes' }, { key: 'chromatin', label: 'Chromatin' }, { key: 'helix', label: 'Helix' }, { key: 'bases', label: 'Bases' }];
function levelZ(key, ci) {
  const zf = zFit(ci);
  return { nucleus: zTop(), chromosome: zf, bands: Math.min(4.6, zf - 0.5), genes: Math.min(3.1, zf - 1), chromatin: 1.25, helix: 0.05, bases: -1.3 }[key];
}
function levelOf(v) {
  if (v.u < 0.5) { return 'nucleus'; }
  if (v.z >= v.zf - 0.45) { return 'chromosome'; }
  if (v.z > 4.15) { return 'bands'; }
  if (v.z > 1.9) { return 'genes'; }
  if (v.z > 0.35) { return 'chromatin'; }
  if (v.z > -0.95) { return 'helix'; }
  return 'bases';
}

// The view: everything a frame draws from, derived from the camera.
function makeView(dt, now) {
  const ci = cam.ci, ch = M.chroms[ci], zf = zFit(ci), z = cam.z;
  const bpp = Math.pow(10, z), bppS = Math.min(bpp, Math.pow(10, zf));
  const c = clampC(cam.c, ci, z);
  const v = {
    W, H, dpr: DPR, dt, t: (now - t0) / 1000, reduced, fonts: FONTS, g2d, chroms: M.chroms,
    ci, ch, c, z, zf, bpp, bppS, yaw: cam.yaw, pitch: cam.pitch, grow: easeInOut(grow),
    a: c - bppS * W / 2, b: c + bppS * W / 2,
    f: smooth(zTop() - 0.1, zf + 0.9, z),
    u: smooth(zf + 1.2, zf + 0.1, z),
    dim: smooth(zf + 1.5, zf + 0.4, z),
    hoverChrom,
    bands: M.bands[ch.n],
    ribbonY: Math.round(H * 0.6),
    ribbonR: 11 + 4 * smooth(zf, 3.0, z),
    wGenes: smooth(4.45, 4.1, z),
    wCoil: smooth(3.5, 2.9, z) * (1 - smooth(1.9, 1.45, z)),
    wNucIn: smooth(1.95, 1.5, z),
    wHelixNear: z < 0.8 ? 1 : 0,
    wHelixIn: smooth(0.55, 0.15, z),
    wLettersIn: smooth(-0.95, -1.15, z),
    wUntwist: smooth(-0.6, -1.05, z),
  };
  v.ribbonAlpha = smooth(zf + 0.28, zf + 0.04, z) * (1 - smooth(1.75, 1.3, z));
  v.beadAlpha = 1 - smooth(zf + 0.28, zf + 0.04, z);
  v.x = (bp) => W / 2 + (bp - c) / bppS;
  v.bpAt = (px) => c + (px - W / 2) * bppS;
  v.selected = selected;
  scene.camera(v);
  return v;
}

// --- data on demand: genes, names, bases -----------------------------------------------------------------
function genesUrl(name) { return pageUrl('../../map/genes/' + encodeURIComponent(name) + '.json'); }
function genes(chrom) {
  if (!M || !M.gencode) { return { state: 'none', note: 'gene names need step 08’s GENCODE file' }; }
  let gs = genesCache[chrom];
  if (gs) { return gs; }
  gs = genesCache[chrom] = { state: 'loading' };
  fetchGz(genesUrl(chrom)).then((d) => {
    gs.g = columns(d.g || {}); gs.x = columns(d.x || {}); gs.state = 'ready'; redraw();
  }, (err) => { gs.state = 'failed'; gs.note = String((err && err.message) || err).replace(/\.$/, ''); redraw(); });
  return gs;
}
function names() {
  if (!namesPromise) {
    namesPromise = M && M.gencode ? fetchGz(genesUrl('names')) : Promise.reject(new Error('gene names need step 08’s GENCODE file'));
  }
  return namesPromise;
}
// One 4,096-base tile of the reference: plain bases (a header line and white space are ignored). A 404 says
// why in its first line: no reference installed. Tiles are kept, at most 96, the oldest dropped first.
function seqTile(chrom, start) {
  const key = chrom + ':' + start;
  let t = seqCache.get(key);
  if (t) { seqCache.delete(key); seqCache.set(key, t); return t; }
  const ch = M.chroms[M.by[chrom]], end = Math.min(start + SEQ_TILE, ch.len);
  t = { state: 'queued', start, end, bases: '' };
  seqCache.set(key, t);
  seqQueue.push([chrom, t]);
  while (seqCache.size > 96) { seqCache.delete(seqCache.keys().next().value); }
  pumpSeq();
  return t;
}
function pumpSeq() {
  while (seqInflight < 4 && seqQueue.length) {
    const [chrom, t] = seqQueue.shift();
    t.state = 'loading';
    seqInflight++;
    // Every way out (a failed request, a body that breaks off after the headers, a 401) frees the slot.
    fetch(pageUrl('../../map/seq/' + encodeURIComponent(chrom) + '/' + t.start + '-' + t.end + '.txt'), { credentials: 'same-origin' })
      .then(async (r) => {
        if (r.status === 401) { t.state = 'missing'; t.note = 'sign in first'; login(); return; }
        const text = await r.text();
        if (!r.ok) { t.state = 'missing'; t.note = (text || '').trim().split('\n')[0] || ('the server answered ' + r.status); return; }
        t.bases = text.split('\n').filter((l) => l[0] !== '>').join('').replace(/\s+/g, '').toUpperCase();
        t.state = 'ready';
      })
      .catch(() => { t.state = 'missing'; t.note = 'the bases could not be read'; })
      .finally(() => { seqInflight--; pumpSeq(); redraw(); });
  }
}
function seq(chrom, a, b) {
  const tiles = [];
  for (let s = Math.floor(a / SEQ_TILE) * SEQ_TILE; s < b; s += SEQ_TILE) { tiles.push(seqTile(chrom, s)); }
  const missing = tiles.find((t) => t.state === 'missing');
  const loading = tiles.some((t) => t.state === 'loading' || t.state === 'queued');
  const state = missing ? 'missing' : loading ? 'loading' : 'ready';
  return {
    state, note: missing ? missing.note : '',
    at(i) {
      const s = Math.floor(i / SEQ_TILE) * SEQ_TILE, t = seqCache.get(chrom + ':' + s);
      return t && t.state === 'ready' ? (t.bases[i - s] || '') : '';
    },
  };
}
function alleles(chrom, a, b) {
  const out = [];
  layers.forEach((L) => { if (L.alleles) { try { out.push(...(L.alleles(chrom, a, b) || [])); } catch (e) { console.error(e); } } });
  return out;
}

// --- the place: flights, jumps, the address ---------------------------------------------------------------
function targetOf(p) {
  if (!M) { return null; }
  if (p.nucleus) { return { ci: cam.ci, c: cam.c, z: zTop() }; }
  const ci = typeof p.ci === 'number' ? p.ci : M.by[p.chrom];
  if (ci === undefined) { return null; }
  const ch = M.chroms[ci];
  if (p.z !== undefined) { return { ci, c: p.c !== undefined ? p.c : ch.len / 2, z: clamp(p.z, Z_MIN, zTop()) }; }
  if (p.s === undefined) { return { ci, c: ch.len / 2, z: zFit(ci) }; }
  const span = Math.max(p.e - p.s, 1) * (p.pad || 1.25);
  return { ci, c: (p.s + p.e) / 2, z: clamp(Math.log10(span / W), Z_MIN, zFit(ci)) };
}
function jumpTo(p) {
  const t = targetOf(p);
  if (!t) { return; }
  flight = null;
  tgt.ci = cam.ci = t.ci; tgt.c = cam.c = t.c; tgt.z = cam.z = t.z;
  if (t.z < zFit(t.ci) + 1.5) { const fc = scene.facing(t.ci); tgt.yaw = cam.yaw = fc.yaw; tgt.pitch = cam.pitch = fc.pitch; }
  clampTgt();
  cam.c = tgt.c;
  changed(true);
  arriveSoon();
}
function arriveSoon() { window.setTimeout(() => emit('arrive', view), 0); }
function flyTo(p, push = true) {
  const t = targetOf(p);
  if (!t) { return; }
  if (reduced) { jumpTo(p); return; }
  const s = { ci: cam.ci, c: clampC(cam.c, cam.ci, cam.z), z: cam.z, yaw: cam.yaw, pitch: cam.pitch };
  const fc = scene.facing(t.ci);
  const endYaw = t.z < zFit(t.ci) + 1.6 ? angleTo(s.yaw, fc.yaw) : s.yaw, endPitch = t.z < zFit(t.ci) + 1.6 ? fc.pitch : s.pitch;
  let path, dur;
  const straight = s.ci === t.ci && s.z < zFit(s.ci) + 0.05 && t.z < zFit(t.ci) + 0.05;
  if (straight) {
    const zw = smoothZoom(s.c, Math.pow(10, s.z) * W, t.c, Math.pow(10, t.z) * W);
    dur = clamp(0.45 + Math.abs(zw.S) * 0.32, 0.5, 2.6);
    path = (k) => { const [c, w] = zw.at(k); return { ci: s.ci, c, z: Math.log10(w / W), yaw: s.yaw, pitch: s.pitch }; };
  } else {
    // Out to where the territories show, across, and down: a different chromosome is reached through the nucleus.
    const peak = Math.max(s.z, t.z, Math.min(zTop() - 0.2, Math.max(zFit(s.ci), zFit(t.ci)) + 1.45));
    dur = clamp(0.9 + 0.2 * ((peak - s.z) + (peak - t.z)), 1.1, 3.4);
    path = (k) => {
      const up = k < 0.5, kk = up ? easeInOut(k * 2) : easeInOut(k * 2 - 1);
      const turn = smooth(0.2, 0.8, k);
      return { ci: up ? s.ci : t.ci, c: up ? s.c : t.c, z: up ? lerp(s.z, peak, kk) : lerp(peak, t.z, kk),
        yaw: lerp(s.yaw, endYaw, turn), pitch: lerp(s.pitch, endPitch, turn) };
    };
  }
  flight = { start: performance.now(), dur: dur * 1000, path, end: { ci: t.ci, c: t.c, z: t.z, yaw: endYaw, pitch: endPitch } };
  Object.assign(tgt, flight.end);
  clampTgt();
  changed(push);
}
function zoomBy(f, px) {
  if (!M) { return; }
  flight = null;
  const v = view;
  const z1 = clamp(tgt.z + Math.log10(f), Z_MIN, zTop());
  if (v && v.u > 0.5 && px !== undefined) {
    const bp = tgt.c + (px - W / 2) * bppOf(tgt.z, tgt.ci);
    tgt.c = bp - (px - W / 2) * bppOf(z1, tgt.ci);
  }
  tgt.z = z1;
  clampTgt();
  changed(false);
}
function pan(frac) {
  if (!M) { return; }
  flight = null;
  if (view && view.u < 0.5) { tgt.yaw += frac * 2.5; changed(false); return; }
  tgt.c = clampC(tgt.c, tgt.ci, tgt.z) + frac * bppOf(tgt.z, tgt.ci) * W;
  clampTgt();
  changed(false);
}
function chromStep(d) {
  if (!M) { return; }
  const ci = (tgt.ci + d + M.chroms.length) % M.chroms.length;
  if (view && view.u < 0.5) { tgt.ci = ci; const fc = scene.facing(ci); tgt.yaw = angleTo(cam.yaw, fc.yaw); tgt.pitch = fc.pitch; changed(true); return; }
  flyTo({ chrom: M.chroms[ci].n });
}
function stepOut() {
  if (!M || !view) { return; }
  const lv = levelOf(view), i = LEVELS.findIndex((l) => l.key === lv);
  if (i <= 0) { return; }
  const up = LEVELS[i - 1].key;
  flyTo(up === 'nucleus' ? { nucleus: true } : { chrom: M.chroms[tgt.ci].n, c: tgt.c, z: levelZ(up, tgt.ci) });
}
function home() { flyTo({ nucleus: true }); }

// The address, as the 2D map writes it: #genome, #chr7, #chr7:117.4-137.4M, #chr7:117.480-117.669M or
// #chr7:117559001-117599000 (1-based, both ends included). It names a place only, never a result.
function mb(bp, d) { return (bp / 1e6).toFixed(d === undefined ? 1 : d); }
function address() {
  if (!M) { return 'genome'; }
  const zf = zFit(tgt.ci);
  if (smooth(zf + 1.2, zf + 0.1, tgt.z) < 0.5) { return 'genome'; }
  const ch = M.chroms[tgt.ci], span = bppOf(tgt.z, tgt.ci) * W;
  if (span >= ch.len * 0.999) { return ch.n; }
  const c = clampC(tgt.c, tgt.ci, tgt.z), a = Math.max(0, c - span / 2), z = Math.min(ch.len, c + span / 2);
  if (span > 2e6) { return ch.n + ':' + mb(a) + '-' + mb(z) + 'M'; }
  if (span > 6e4) { return ch.n + ':' + mb(a, 3) + '-' + mb(z, 3) + 'M'; }
  return ch.n + ':' + Math.round(a + 1) + '-' + Math.round(z);
}
function writeHash(push) {
  if (!M) { return; }
  window.clearTimeout(hashT);
  const go = () => {
    const h = '#' + address(), full = h + paramWords();
    if (window.location.hash !== full) {
      if (push) { window.history.pushState(null, '', full); } else { window.history.replaceState(null, '', full); }
    }
    emit('place', h);
  };
  if (push) { go(); } else { hashT = window.setTimeout(go, 250); }
}
// The same places as map.js parsePlace: 'genome', 'chr7', 'chr7:117.4-117.7M', 'chr7:120k-140k',
// 'chr7:117480026-117668665', or view=genome, view=chromosome&chr=7, chr=7. null: not a place; false: unreadable.
function parsePlace(h) {
  let m;
  const kv = {};
  if (/^genome$/i.test(h)) { return { nucleus: true }; }
  if (/^(view|chr)=/.test(h)) {
    h.split('&').forEach((p) => { const x = p.split('='); kv[x[0]] = decodeURIComponent(x[1] || ''); });
    if (kv.view === 'genome') { return { nucleus: true }; }
    if (!kv.chr) { return kv.view ? false : null; }
    h = 'chr' + String(kv.chr).replace(/^chr/i, '');
  }
  if (!/^chr/i.test(h)) { return null; }
  const name = 'chr' + h.slice(3).split(':')[0].toUpperCase().replace(/^0+/, '');
  if (!(name in M.by)) { return false; }
  const rest = h.indexOf(':') > 0 ? h.slice(h.indexOf(':') + 1) : '';
  if (!rest) { return { chrom: name }; }
  if ((m = /^([0-9.]+)-([0-9.]+)([MmKk])$/.exec(rest))) {
    const u = /m/i.test(m[3]) ? 1e6 : 1e3, a = Number(m[1]) * u, z = Number(m[2]) * u;
    return z > a ? { chrom: name, s: a, e: z, pad: 1 } : false;
  }
  if ((m = /^([0-9,]+)-([0-9,]+)$/.exec(rest))) {
    const s = Number(m[1].replace(/,/g, '')) - 1, e = Number(m[2].replace(/,/g, ''));
    return e > s ? { chrom: name, s, e, pad: 1 } : false;
  }
  return false;
}
// The address's extra words after the place: '&with=DEMO-002'. Only keys this page knows are kept.
const PARAM_KEYS = ['with'];
function paramWords() {
  return PARAM_KEYS.filter((k) => params[k]).map((k) => '&' + k + '=' + encodeURIComponent(params[k])).join('');
}
function splitParams(h) {
  const got = {};
  const place = h.replace(/&([a-z]+)=([^&]*)/g, (all, k, v) => {
    if (PARAM_KEYS.indexOf(k) < 0) { return all; }
    try { got[k] = decodeURIComponent(v); } catch (e) { got[k] = v; }
    return '';
  });
  return { place, got };
}
function param(key, value) {
  if (arguments.length < 2) { return params[key] || null; }
  if (value) { params[key] = String(value); } else { delete params[key]; }
  writeHash(false);
  return params[key] || null;
}
function readHash(first) {
  if (!M) { return; }
  let h;
  try { h = (window.location.hash || '').slice(1); } catch (e) { return; }
  const sp = splitParams(h);
  const before = JSON.stringify(params);
  PARAM_KEYS.forEach((k) => { if (sp.got[k]) { params[k] = sp.got[k]; } else { delete params[k]; } });
  if (JSON.stringify(params) !== before || first) { emit('params', Object.assign({}, params)); }
  try { h = decodeURIComponent(sp.place); } catch (e) { return; }
  if (!h) { if (!first) { flyTo({ nucleus: true }, false); } return; }
  const p = parsePlace(h);
  if (p === null) { return; }
  if (p === false) { say('Could not read the place “' + h + '”'); return; }
  if (first) { jumpTo(p); if (!p.nucleus) { grow = 1; } } else { flyTo(p, false); }
  window.clearTimeout(hashT);
}

// --- words for what is in view -----------------------------------------------------------------------------
function comma(n) { return String(Math.round(n)).replace(/\B(?=(\d{3})+(?!\d))/g, ','); }
function bandAt(ch, bp) {
  const B = M.bands[ch.n];
  if (!B) { return null; }
  for (let i = first(B, bp); i < B.n && B.s[i] <= bp; i++) { if (B.e[i] > bp) { return { name: ch.n.replace(/^chr/, '') + B.o.name[i], s: B.s[i], e: B.e[i] }; } }
  return null;
}
function spanWords(a, b) {
  const n = b - a;
  if (n > 2e6) { return mb(a) + '–' + mb(b) + ' Mb'; }
  if (n > 6e4) { return mb(a, 3) + '–' + mb(b, 3) + ' Mb'; }
  return comma(a + 1) + '–' + comma(b) + ' (' + comma(n) + ' bases)';
}
// The gene the view is about, for the path: a gene a mark in view names (a finding's gene, a repeat locus's
// gene), the nearest of those to the centre, so the promoter of UGT1A1 reads UGT1A1 and not the longer UGT1A3
// whose intron holds it; else the gene whose body holds the centre (fibre's rule); else the nearest gene in view.
function geneIndex(gs) {
  if (!gs.byName) {
    gs.byName = {};
    const G = gs.g;
    for (let i = 0; i < G.n; i++) {
      const k = String(G.o.name[i]).toUpperCase(), j = gs.byName[k];
      if (j === undefined || (G.o.type[i] === 'protein_coding' && G.o.type[j] !== 'protein_coding')) { gs.byName[k] = i; }
    }
  }
  return gs.byName;
}
function namesOf(it) {
  const h = it.hit || {}, out = [it.gene, h.gene, h.card && h.card.gene, h.row && h.row.gene];
  const w = String(it.words || '').split(/[\s·:,(]+/)[0];
  if (w) { out.push(w); }
  return out.filter(Boolean);
}
function focusGene(v) {
  if (!v || !M) { return null; }
  const gs = v.genes;
  if (!gs || gs.state !== 'ready') { return v.gene || null; }
  const G = gs.g, idx = geneIndex(gs), span = v.b - v.a;
  const dist = (j) => (v.c < G.s[j] ? G.s[j] - v.c : v.c >= G.e[j] ? v.c - G.e[j] + 1 : 0);
  let best = -1, bd = Infinity;
  layers.forEach((L) => {
    if (!L.items) { return; }
    let it = [];
    try { it = L.items(v) || []; } catch (e) { it = []; }
    it.forEach((x) => namesOf(x).forEach((n) => {
      const j = idx[String(n).toUpperCase()];
      if (j === undefined) { return; }
      const d = dist(j);
      if (d <= Math.max(span / 2, 2000) && d < bd) { bd = d; best = j; }
    }));
  });
  if (best >= 0) { return { name: G.o.name[best], s: G.s[best], e: G.e[best], near: false }; }
  if (v.gene) { return v.gene; }
  {
    for (let i = first(G, v.a); i < G.n && G.s[i] < v.b; i++) {
      // A named gene before an ENSG number anywhere in view.
      const d = dist(i) + (/^ENSG\d/.test(G.o.name[i]) ? span : 0);
      if (d < bd) { bd = d; best = i; }
    }
  }
  return best >= 0 ? { name: G.o.name[best], s: G.s[best], e: G.e[best], near: dist(best) > 0 } : null;
}
function describe(v) {
  if (!M || !v) { return { crumbs: [], words: 'Reading the genome map…' }; }
  const lv = levelOf(v), crumbs = [{ label: 'Nucleus', place: { nucleus: true } }];
  const parts = [];
  if (lv === 'nucleus') {
    parts.push('The nucleus: ' + M.chroms.length + ' chromosome territories, the gene-rich ones near the centre.');
    if (hoverChrom >= 0) { parts.push('Pointing at ' + M.chroms[hoverChrom].n + '.'); }
  } else {
    const ch = v.ch, a = Math.max(0, v.a), b = Math.min(ch.len, v.b);
    crumbs.push({ label: ch.n, place: { chrom: ch.n } });
    const band = lv !== 'chromosome' ? bandAt(ch, v.c) : null;
    if (band) { crumbs.push({ label: band.name, place: { chrom: ch.n, s: band.s, e: band.e, pad: 1.1 } }); }
    const fg = ['genes', 'chromatin', 'helix', 'bases'].indexOf(lv) >= 0 ? focusGene(v) : null;
    if (fg) { crumbs.push({ label: (fg.near ? 'near ' : '') + fg.name, place: { chrom: ch.n, s: fg.s, e: fg.e } }); }
    if (lv !== 'chromosome') { crumbs.push({ label: spanWords(a, b), place: null }); }
    parts.push(ch.n + (band ? ', band ' + band.name : '') + ', ' + (lv === 'chromosome' ? 'the whole chromosome' : spanWords(a, b)) + '.');
    if (v.promoter && lv !== 'chromosome' && lv !== 'bands') {
      parts.push(comma(v.promoter.d) + ' bases upstream of ' + v.promoter.name + ', where its promoter sits' + (v.gene ? ' (inside ' + v.gene.name + ')' : '') + '.');
    } else if (v.gene && lv !== 'chromosome' && lv !== 'bands') {
      parts.push('In ' + v.gene.name + (v.inExon ? ', in an exon' : '') + '.');
    }
    if (lv === 'genes' && v.genes && v.genes.state === 'failed') { parts.push('Genes are not on the map: ' + v.genes.note + '.'); }
    if (lv === 'chromatin') {
      parts.push(v.wNuc > 0.3 ? 'Chromatin, drawn in kind: a nucleosome every 200 bases is the textbook spacing, not where this person’s sit.'
        : 'Chromatin, drawn in kind as a coil, not from this person’s data.');
    }
    const fw = fibre.describe(v);
    if (fw) { parts.push(fw); }
    // The allele panels are drawn on the canvas; say them in words too, for screen readers and the page text.
    if (lv === 'helix' || lv === 'bases') {
      alleles(ch.n, a, b).forEach((al) => { if (al.summary) { parts.push((al.label ? al.label + ': ' : '') + al.summary + '.'); } });
    }
  }
  let count = 0;
  const kinds = {};
  layers.forEach((L) => {
    if (!L.items) { return; }
    const it = L.items(v) || [];
    if (it.length) { kinds[L.name] = { n: it.length, noun: L.noun || [L.label || L.name, L.label || L.name] }; count += it.length; }
  });
  if (count) {
    parts.push('In view: ' + Object.keys(kinds).map((k) => { const o = kinds[k]; return o.n + ' ' + (o.n === 1 ? o.noun[0] : o.noun[1]); }).join(', ') + '.');
  }
  return { crumbs, words: parts.join(' '), level: lv };
}

// --- input ------------------------------------------------------------------------------------------------
const pointers = new Map();
let drag = null, pinch = null, pickT = 0, pendingPick = null;
function local(e) { const r = canvas.getBoundingClientRect(); return [e.clientX - r.left, e.clientY - r.top]; }
function hitAt(x, y) {
  if (!view) { return null; }
  for (let i = layers.length - 1; i >= 0; i--) {
    const L = layers[i];
    if (L.pick) { const h = L.pick(x, y, view); if (h) { return h; } }
  }
  return fibre.hit(view, x, y) || scene.hit(view, x, y);
}
function pickBead(x, y) {
  if (!view || !scene.nucleus || view.u > 0.95) { return null; }
  const id = picker.pick(Math.round(x * DPR), Math.round(y * DPR), () => scene.drawPick(view));
  return scene.bead(id);
}
function touch() { idleSince = performance.now(); }
canvas.addEventListener('pointerdown', (e) => {
  if (!M) { return; }
  touch();
  canvas.setPointerCapture(e.pointerId);
  const [x, y] = local(e);
  pointers.set(e.pointerId, [x, y]);
  if (pointers.size === 2) {
    const [p, q] = [...pointers.values()];
    pinch = { d: Math.max(8, Math.hypot(p[0] - q[0], p[1] - q[1])), z: tgt.z, last: [(p[0] + q[0]) / 2, (p[1] + q[1]) / 2] };
    drag = null;
  } else {
    drag = { x, y, x0: x, y0: y, moved: 0, t: performance.now() };
  }
});
canvas.addEventListener('pointermove', (e) => {
  if (!M) { return; }
  const [x, y] = local(e);
  if (pointers.has(e.pointerId)) { pointers.set(e.pointerId, [x, y]); }
  // Two fingers: the spread zooms about their midpoint and the midpoint's move pans (turns the nucleus).
  if (pinch && pointers.size === 2) {
    touch();
    const [p, q] = [...pointers.values()], d = Math.max(8, Math.hypot(p[0] - q[0], p[1] - q[1]));
    const mid = [(p[0] + q[0]) / 2, (p[1] + q[1]) / 2], dx = mid[0] - pinch.last[0], dy = mid[1] - pinch.last[1];
    pinch.last = mid;
    zoomBy(Math.pow(10, pinch.z - Math.log10(d / pinch.d) - tgt.z), mid[0]);
    if (view && view.u < 0.5) {
      tgt.yaw -= dx * 0.006; tgt.pitch = clamp(tgt.pitch + dy * 0.006, -1.25, 1.25);
      cam.yaw = tgt.yaw; cam.pitch = tgt.pitch;
    } else if (view) {
      tgt.c = clampC(tgt.c, tgt.ci, tgt.z) - dx * bppOf(tgt.z, tgt.ci);
      clampTgt();
      cam.c = tgt.c;
    }
    changed(false);
    return;
  }
  if (drag) {
    touch();
    const dx = x - drag.x, dy = y - drag.y;
    drag.moved += Math.abs(dx) + Math.abs(dy);
    drag.x = x; drag.y = y;
    flight = null;
    if (view && view.u < 0.5) {
      tgt.yaw -= dx * 0.006; tgt.pitch = clamp(tgt.pitch + dy * 0.006, -1.25, 1.25);
      cam.yaw = tgt.yaw; cam.pitch = tgt.pitch;
    } else if (view) {
      tgt.c = clampC(tgt.c, tgt.ci, tgt.z) - dx * bppOf(tgt.z, tgt.ci);
      clampTgt();
      cam.c = tgt.c;
    }
    changed(false);
    return;
  }
  // Hover: the mark under the pointer; in the nucleus, the territory (a one-pixel pick, at most every 60 ms).
  const h = hitAt(x, y);
  if ((h && h.id) !== (hover && hover.id)) { hover = h; emit('hover', { hit: h, x, y }); }
  else if (h) { emit('hover', { hit: h, x, y }); }
  pendingPick = [x, y];
  if (!pickT) {
    pickT = window.setTimeout(() => {
      pickT = 0;
      const b = pendingPick ? pickBead(pendingPick[0], pendingPick[1]) : null;
      const hc = b ? b.ci : -1;
      if (hc !== hoverChrom) { hoverChrom = hc; redraw(); settle(); }
      canvas.classList.toggle('xp-pointer', !!(hover || hc >= 0));
    }, 60);
  }
});
function endPointer(e) {
  pointers.delete(e.pointerId);
  // After two fingers, the one left does nothing until it lifts: no tap, no drag.
  if (pinch) { if (pointers.size < 2) { pinch = null; drag = null; writeHash(true); } return; }
  if (!drag) { return; }
  const d = drag;
  drag = null;
  if (d.moved > 5 || !M) { changed(true); return; }
  const [x, y] = local(e);
  const h = hitAt(x, y);
  if (h && h.card) { select(h); return; }
  if (h && h.place) { flyTo(h.place); return; }
  const b = pickBead(x, y);
  if (b && view.u < 0.5) { flyTo({ chrom: M.chroms[b.ci].n }); return; }
  if (selected) { select(null); }
}
canvas.addEventListener('pointerup', endPointer);
canvas.addEventListener('pointercancel', (e) => { pointers.delete(e.pointerId); drag = null; pinch = null; });
canvas.addEventListener('pointerleave', () => { if (hover) { hover = null; emit('hover', { hit: null }); } if (hoverChrom >= 0) { hoverChrom = -1; redraw(); } });
canvas.addEventListener('dblclick', (e) => { const [x] = local(e); zoomBy(0.35, x); });
canvas.addEventListener('wheel', (e) => {
  if (!M) { return; }
  e.preventDefault();
  touch();
  const [x, y] = local(e);
  const dy = e.deltaY * (e.deltaMode === 1 ? 16 : e.deltaMode === 2 ? 400 : 1);
  // In the nucleus, zooming in dives into the territory under the pointer, at the bead under it.
  if (dy < 0 && view && view.u < 0.3) {
    const b = pickBead(x, y);
    if (b && b.ci !== tgt.ci) {
      tgt.ci = b.ci; cam.ci = b.ci;
      const fc = scene.facing(b.ci); tgt.yaw = angleTo(cam.yaw, fc.yaw); tgt.pitch = fc.pitch;
    }
    if (b) { tgt.c = b.bp; cam.c = b.bp; }
  }
  zoomBy(Math.pow(10, clamp(dy, -240, 240) * 0.0016), x);
}, { passive: false });

// --- the loop -----------------------------------------------------------------------------------------------
function redraw() { if (!raf && !failure) { raf = window.requestAnimationFrame(tick); } }
function changed(push) { last = last || performance.now(); redraw(); writeHash(push); }
function select(h) { selected = h; emit('select', h); redraw(); }
function say(words) { emit('say', words); }
// 'settle' fires once the camera has held still for 140 ms and what the page says about the view changed. The
// nucleus's idle turn and the pulsing of an allele panel keep frames coming but do not count as moving, so the
// path and the line keep up with the view instead of waiting for the last frame.
let settledKey = '';
function settle() {
  if (settleT) { return; }
  settleT = window.setTimeout(() => {
    settleT = 0;
    if (!view || !M) { return; }
    if (moving(true)) { settle(); return; }
    const d = describe(view), key = d.words + '|' + d.crumbs.map((c) => c.label).join('/');
    if (key !== settledKey) { settledKey = key; emit('settle', view); }
  }, 140);
}
function moving(spinIsStill) {
  if (flight) { return true; }
  return Math.abs(cam.z - tgt.z) > 1e-4 || Math.abs(cam.c - tgt.c) > Math.max(0.05, bppOf(cam.z, cam.ci) * 0.05) ||
    (!spinIsStill && Math.abs(cam.yaw - tgt.yaw) > 1e-4) || Math.abs(cam.pitch - tgt.pitch) > 1e-4;
}
function advance(dt, now) {
  if (flight) {
    const k = clamp((now - flight.start) / flight.dur, 0, 1), p = flight.path(k);
    cam.ci = p.ci; cam.c = p.c; cam.z = p.z; cam.yaw = p.yaw; cam.pitch = p.pitch;
    if (k >= 1) { Object.assign(cam, flight.end); flight = null; arriveSoon(); }
    return;
  }
  // The nucleus turns slowly while nobody touches it (never with reduced motion).
  if (!reduced && view && view.f < 0.05 && now - idleSince > 2500) { tgt.yaw += dt * 0.05; }
  const k = reduced ? 1 : 1 - Math.exp(-dt * 11);
  if (cam.ci !== tgt.ci) { cam.ci = tgt.ci; }
  cam.z += (tgt.z - cam.z) * k;
  cam.c += (tgt.c - cam.c) * k;
  cam.yaw += (tgt.yaw - cam.yaw) * (reduced ? 1 : 1 - Math.exp(-dt * 6));
  cam.pitch += (tgt.pitch - cam.pitch) * (reduced ? 1 : 1 - Math.exp(-dt * 6));
}
function size() {
  // The canvas's own box: a side panel may narrow it (explore.css). The same stretch of genome stays in view.
  const r = canvas.getBoundingClientRect(), W0 = W;
  DPR = Math.min(2, window.devicePixelRatio || 1);
  W = Math.max(320, Math.round(r.width)); H = Math.max(240, Math.round(r.height));
  if (M && W0 && W0 !== W && view && view.u > 0.5) { const k = Math.log10(W0 / W); tgt.z += k; cam.z += k; }
  canvas.width = Math.round(W * DPR); canvas.height = Math.round(H * DPR);
  overlayCanvas.width = canvas.width; overlayCanvas.height = canvas.height;
  if (targets) { targets.resize(canvas.width, canvas.height); picker.resize(canvas.width, canvas.height); }
  if (M) { clampTgt(); }
  redraw();
}
function tick(now) {
  raf = 0;
  if (failure || gl.isContextLost()) { return; }
  const dt = Math.min(0.05, last ? (now - last) / 1000 : 0.016);
  last = now;
  g2d.setTransform(DPR, 0, 0, DPR, 0, 0);
  g2d.clearRect(0, 0, W, H);
  targets.begin();
  if (!M) {
    scene.drawEnvelope({ W, H });
    shapes.flush([W, H], false);
    targets.end(1);
    return;
  }
  if (grow < 1) { grow = Math.min(1, grow + dt / 1.2); }
  advance(dt, now);
  view = makeView(dt, now);
  fibre.frame(view);
  layers.forEach((L) => { if (L.frame) { try { L.frame(view); } catch (e) { console.error(e); } } });
  // The scene: beads (3D, depth-tested), the envelope, the rod with its bands, the genes and chromatin, the
  // helix (depth-tested on its own), the layers' marks, then the allele panels over all of it.
  scene.drawDust(view);
  shapes.flush([W, H], false);
  scene.drawBeads(view);
  scene.drawEnvelope(view);
  shapes.flush([W, H], false);
  scene.drawRod(view, view.wCoil);
  fibre.draw(view);
  shapes.flush([W, H], false);
  gl.depthMask(true);
  gl.clearBufferfv(gl.DEPTH, 0, [1]);
  fibre.drawDeep(view);
  shapes.flush([W, H], true);
  const pass = { kind: 'gl', shapes, view, g: g2d };
  layers.forEach((L) => { if (L.draw) { try { L.draw(pass); } catch (e) { console.error(e); } } });
  shapes.flush([W, H], false);
  fibre.drawTop(view);
  shapes.flush([W, H], false);
  targets.end(1);
  // The band names under the rod keep clear of the words of the person's own marks there (a repeat's label).
  view.keepClear = view.ribbonAlpha > 0.05 ? alleles(view.ch.n, view.a, view.b).map((al) => {
    const x = view.x((al.s + al.e) / 2);
    return [x - 78, x + 78];
  }) : [];
  scene.overlay(view, g2d);
  fibre.overlay(view, g2d);
  const opass = { kind: 'overlay', shapes, view, g: g2d };
  layers.forEach((L) => { if (L.draw) { try { L.draw(opass); } catch (e) { console.error(e); } } });
  view.level = levelOf(view);
  if (view.level !== lastLevel) { lastLevel = view.level; emit('level', view.level); }
  emit('frame', view);
  if (captures.length) {
    // Read while this frame's drawing buffer is still current (no preserveDrawingBuffer needed).
    const list = captures, out = document.createElement('canvas');
    captures = [];
    out.width = canvas.width; out.height = canvas.height;
    const o = out.getContext('2d');
    o.drawImage(canvas, 0, 0);
    o.drawImage(overlayCanvas, 0, 0);
    list.forEach((fn) => fn({ canvas: out, dpr: DPR, W, H, view }));
  }
  const pulsing = !reduced && view.wHelix > 0.02 && alleles(view.ch.n, view.a, view.b).length > 0;
  const fading = view.baseFade > 0 && view.baseFade < 1;
  if (moving() || grow < 1 || fading || pulsing || (!reduced && view.f < 0.05) || seqInflight) { redraw(); }
  if (!moving(true)) { settle(); }
}

// --- ctx: what layers and the UI get ---------------------------------------------------------------------------
const ctx = {
  version: 1, doc: { map: null, explore: null, exploreState }, LV, PRI, LEVEL_WORDS, fonts: FONTS, reduced, run: RUN, mode: MODE,
  get veil() { return veil; }, get view() { return view; }, get selected() { return selected; }, get layers() { return layers.slice(); },
  place(chrom, bp) { if (!view || !M || !(chrom in M.by)) { return null; } return scene.place(view, M.by[chrom], bp); },
  flyTo, jumpTo, zoomBy, pan, chromStep, stepOut, home, select, on, emit, genes, names, seq, alleles, fetchGz,
  url: pageUrl, describe, levels: LEVELS, levelOf, levelZ: (key) => (M ? levelZ(key, tgt.ci) : 0), parsePlace: (t) => (M ? parsePlace(t) : null),
  address, say, redraw, columns, first, param, focusGene,
  get moving() { return moving(true); },
  capture() { return new Promise((res) => { captures.push(res); redraw(); }); },
  register(layer) { layers.push(layer); redraw(); },
};

async function boot() {
  emit('boot', null);
  if (failure) { emit('fail', failure); return; }
  canvas.addEventListener('webglcontextlost', (e) => { e.preventDefault(); failure = 'The drawing was lost (the graphics card was reset). Reload the page to draw it again.'; emit('fail', failure); });
  new window.ResizeObserver(size).observe(canvas);
  size();
  if (!window.DecompressionStream) { failure = 'This browser cannot read the map files (no DecompressionStream). The 2D map on the person page has a table instead.'; emit('fail', failure); return; }
  // The gate first: nothing of the results is read for a page it holds.
  gateInfo = await readGate();
  if (gateInfo.held) { failure = gateInfo.words; emit('held', gateInfo.words); return; }
  let mapDoc;
  try { mapDoc = await fetchGz(pageUrl(docUrl('map.json', gateInfo))); } catch (e) {
    failure = 'The genome map could not be read: ' + String(e.message || e).replace(/\.$/, '') + '.';
    emit('fail', failure);
    return;
  }
  // M stays null until the scene and the fibre exist: the loop draws only the envelope until then.
  const m = prepare(mapDoc);
  ctx.doc.map = m;
  try { E = await fetchGz(pageUrl(docUrl('explore.json', gateInfo))); exploreState.state = 'ready'; } catch (e) {
    // A 409: the snapshot changed between map.json and explore.json. The map in hand is the old snapshot's, so
    // the page stops as it does when map.json answers 409, and draws nothing over a stale map.
    if (e.status === 409) {
      failure = 'The explorer could not be read: ' + String(e.message || e).replace(/\.$/, '') + '.';
      emit('fail', failure);
      return;
    }
    E = null; exploreState.state = e.status === 404 || e.status === undefined ? 'missing' : 'unreadable';
    exploreState.note = String(e.message || e).replace(/\.$/, '');
  }
  // The stretches shared with relatives stay out of the document until the family check has held the relatives
  // the family page keeps closed (explore-share.js watchRelatives, after the scene starts): no layer reads them
  // before that, and Compare stays closed until then.
  const relatives = E && E.share ? E.share : null;
  if (E) { delete E.share; }
  ctx.doc.explore = E;
  // The veil from both documents, before any layer registers: no layer ever sees a tag the page has not resolved.
  veil = makeVeil(m, E, gateInfo);
  scene.load(m, RUN || m.id);
  fibre = createFibre(ctx, shapes);
  M = m;
  const first = M.by.chr1 !== undefined ? M.by.chr1 : 0;
  cam.ci = tgt.ci = first; cam.c = tgt.c = M.chroms[first].len / 2;
  cam.z = tgt.z = zTop();
  for (const L of createLayers()) { ctx.register(L); }
  await Promise.all(layers.map((L) => (L.init ? Promise.resolve(L.init(ctx)).catch((e) => console.error(e)) : null)));
  readHash(true);
  window.addEventListener('hashchange', () => readHash(false));
  emit('ready', ctx);
  redraw();
  settle();
  watchRelatives(ctx, relatives, gateInfo, pageUrl('./'));
}

createUI(ctx, document);
boot();
// For the browser checks: the camera and the last view, read only.
window.PGPExplore = { ctx, get cam() { return Object.assign({}, cam); }, get view() { return view; } };
