// explore-fibre.js: what the chromosome rod becomes as the zoom goes on: genes and exons, the chromatin coil,
// nucleosomes (beads on a string), the double helix, and the bases with their letters.
//
// Every visual here is a function of the frame's view (explore-main.js): the scale, the place, and the stage
// weights that cross-fade one level into the next. Genes come from /map/genes/<chrom>.json the first time a
// view of the chromosome reaches the gene scale; bases from /map/seq/ tiles once the helix is near. A level
// whose data has not arrived draws as the level above it, and the words say why (bases need the reference).
//
// The chromatin coil and the nucleosomes are drawn to scale in kind, not from data: a nucleosome every 200 bp
// is the textbook spacing, not where this person's nucleosomes sit. The genes, exons and bases are real data.
'use strict';
import { rgba, mixColour, withAlpha, clamp, lerp, smooth } from './explore-gl.js';

export const BASE_COLOUR = { A: '#5fb38c', C: '#5b8fd6', G: '#e1b45c', T: '#d4685c', N: '#6f6e6a' };
const COMPLEMENT = { A: 'T', C: 'G', G: 'C', T: 'A', N: 'N' };
const INK = '#f0efec', INK2 = '#c3c2b7', INK3 = '#8f8d86', BRASS = '#c8ab78', PAGE = '#0e0f10';
const HISTONE = '#a39bb9';
const TURN = 10.5;        // bases per turn of B-DNA
const GROOVE = 2.25;      // the second strand's phase: the minor and major grooves
const NUC_BP = 200;       // one nucleosome and its linker
const PROMOTER = 1000;    // bases upstream of a gene's start counted as its promoter, for the words only
const MAX_ROWS = 8;       // gene rows above the fibre, at most

function first(c, a) {
  let lo = 0, hi = c.n;
  while (lo < hi) { const mid = (lo + hi) >> 1; if (c.me[mid] > a) { hi = mid; } else { lo = mid + 1; } }
  return lo;
}
function comma(n) { return String(Math.round(n)).replace(/\B(?=(\d{3})+(?!\d))/g, ','); }
function kb(bp) { return bp >= 1e6 ? (bp / 1e6).toFixed(2) + ' Mb' : bp >= 1e3 ? (bp / 1e3).toFixed(1) + ' kb' : Math.round(bp) + ' bp'; }

export function createFibre(ctx, shapes) {
  let baseFade = 0;
  let geneHits = [], geneLabels = [], panels = [], letters = null, ticks = null, exonTags = [], seqNote = '';

  // The gene under a place: a protein-coding gene with a name first (as map.js geneAt).
  function geneAt(gs, bp) {
    if (!gs || gs.state !== 'ready') { return -1; }
    const G = gs.g;
    let best = -1;
    const rank = (j) => (G.o.type[j] === 'protein_coding' ? 0 : 2) + (/^ENSG\d/.test(G.o.name[j]) ? 1 : 0);
    for (let i = first(G, bp); i < G.n && G.s[i] <= bp; i++) {
      if (G.e[i] <= bp) { continue; }
      if (best < 0 || rank(i) < rank(best) || (rank(i) === rank(best) && G.e[i] - G.s[i] < G.e[best] - G.s[best])) { best = i; }
    }
    return best;
  }
  function inExon(gs, bp) {
    if (!gs || gs.state !== 'ready') { return false; }
    const X = gs.x, i = first(X, bp);
    return i < X.n && X.s[i] <= bp && bp < X.e[i];
  }

  // Before anything draws: the gene in view, the place of the fibre's top edge (layers stand marks on it), and
  // whether the bases have arrived.
  function frame(view) {
    const gs = view.wGenes > 0 || view.z < 5.6 ? ctx.genes(view.ch.n) : null;
    view.genes = gs;
    const gi = gs ? geneAt(gs, view.c) : -1;
    view.gene = gi >= 0 ? { name: gs.g.o.name[gi], s: gs.g.s[gi], e: gs.g.e[gi], strand: gs.g.o.strand[gi], type: gs.g.o.type[gi] } : null;
    view.inExon = gs ? inExon(gs, view.c) : false;
    view.promoter = gs && view.z < 1.5 ? promoterAt(gs, view.c) : null;
    // The bases: asked for once the helix is near. The helix itself follows the zoom; only its letters wait for
    // the bases and fade in when the tiles of the view have arrived. The neighbours on each side are fetched
    // ahead of a pan, but they never decide anything: a neighbour past the reference's end (a 404) leaves a
    // covered view's letters in place.
    let seq = null;
    if (view.wHelixNear > 0) {
      const a = Math.max(0, Math.floor(view.a)), b = Math.min(view.ch.len, Math.ceil(view.b)), pad = (b - a) * 0.5;
      seq = ctx.seq(view.ch.n, a, Math.max(a + 1, b));
      ctx.seq(view.ch.n, Math.max(0, a - pad), Math.min(view.ch.len, b + pad));
    }
    view.seq = seq;
    const ready = !!(seq && seq.state === 'ready');
    baseFade = clamp(baseFade + (ready ? 1 : -1) * view.dt * (view.reduced ? 100 : 3.5), 0, 1);
    seqNote = seq && seq.state === 'missing' ? seq.note : '';
    view.baseFade = baseFade;
    view.wHelix = view.wHelixIn;
    view.wNuc = view.wNucIn * (1 - view.wHelix);
    view.wLetters = view.wLettersIn * baseFade;
    view.hr = clamp(2.95 / view.bpp, 13, 44);
    const nucR = clamp(0.36 * NUC_BP / view.bpp, 1.2, 24);
    view.fibreHalf = Math.max(view.ribbonR * view.ribbonAlpha, view.wNuc > 0.05 ? nucR + view.ribbonR * 0.55 * (1 - smooth(1.4, 0.9, view.z)) : 0,
      view.wHelix > 0.05 ? view.hr : 0, 6);
    view.fibreTop = view.ribbonY - view.fibreHalf;
    view.laneTop = view.fibreTop - 34 - 3 * 30;      // drawGenes moves it to the top row it used
    // The top of the allele panels, as last drawn: marks of other layers stand above it, never on a panel.
    const tops = panels.filter((p) => !p.tag).map((p) => p.y);
    view.panelTop = view.wHelix > 0.02 && tops.length ? Math.min(...tops) : null;
  }
  // A gene whose start lies just downstream of bp (within PROMOTER bases, on its own strand): bp is in its
  // promoter. {name, d} with d the distance to the start, or null.
  function promoterAt(gs, bp) {
    if (gs.state !== 'ready') { return null; }
    const G = gs.g;
    let best = null;
    for (let i = first(G, bp - PROMOTER); i < G.n && G.s[i] <= bp + PROMOTER; i++) {
      const plus = G.o.strand[i] !== '-', tss = plus ? G.s[i] : G.e[i], d = plus ? tss - bp : bp - tss;
      if (d <= 0 || d > PROMOTER) { continue; }
      const pc = G.o.type[i] === 'protein_coding';
      if (!best || (pc && !best.pc) || (pc === best.pc && d < best.d)) { best = { name: G.o.name[i], d, pc }; }
    }
    return best;
  }

  // --- the genes lane: rows above the fibre --------------------------------------------------------------
  const occ = [];
  function drawGenes(view) {
    geneHits = []; geneLabels = []; exonTags = [];
    // The rows give way to the helix: the bases and their panels own that space.
    const gs = view.genes, a = view.wGenes * (1 - view.wHelix);
    if (!gs || gs.state !== 'ready' || a <= 0.01) { return; }
    const G = gs.g, X = gs.x, W = view.W;
    const list = [];
    for (let i = first(G, view.a); i < G.n && G.s[i] < view.b; i++) { if (G.e[i] > view.a) { list.push(i); } }
    if (!list.length) { return; }
    const named = view.findingGenes || {};
    list.sort((p, q) => {
      const rp = named[G.o.name[p]] ? 0 : G.o.type[p] === 'protein_coding' ? 1 : 2, rq = named[G.o.name[q]] ? 0 : G.o.type[q] === 'protein_coding' ? 1 : 2;
      return rp - rq || G.s[p] - G.s[q];
    });
    const step = 30, y0 = view.fibreTop - 34, ROWS = clamp(Math.floor((y0 - 90) / step) + 1, 3, MAX_ROWS);
    for (let r = 0; r < 2 * MAX_ROWS; r++) { if (!occ[r] || occ[r].length !== Math.ceil(W)) { occ[r] = new Uint8Array(Math.ceil(W)); } else { occ[r].fill(0); } }
    const taken = (row, x0, x1) => { for (let x = Math.max(0, Math.floor(x0)), e = Math.min(W - 1, Math.ceil(x1)); x <= e; x++) { if (row[x]) { return true; } } return false; };
    const take = (row, x0, x1) => row.fill(1, Math.max(0, Math.floor(x0)), Math.max(0, Math.min(W, Math.ceil(x1) + 1)));
    const focus = view.gene ? view.gene.name : null;
    // Gene names never print under an allele panel (the panels are drawn in GL, the names over them).
    const underPanel = (x0, x1, y) => panels.some((p) => !p.tag && x1 > p.x && x0 < p.x + p.w && y > p.y - 8 && y < p.y + p.h + 8);
    let used = 0;
    view.g2d.font = '600 11px ' + view.fonts.sans;
    let drawn = 0;
    for (const j of list.slice(0, 900)) {
      const name = G.o.name[j];
      const xa = Math.max(-12, view.x(G.s[j])), xz = Math.min(W + 12, Math.max(view.x(G.e[j]), xa + 1.5));
      let row = -1;
      for (let k = 0; k < ROWS && row < 0; k++) { if (!taken(occ[k], xa - 2, xz + 2)) { row = k; } }
      if (row < 0) { row = ROWS - 1; } else { take(occ[row], xa - 2, xz + 2); }
      used = Math.max(used, row + 1);
      const yc = y0 - row * step;
      const hot = name === focus, bold = !!named[name];
      const col = hot ? rgba(BRASS, a) : bold ? rgba(INK, a) : G.o.type[j] === 'protein_coding' ? rgba(INK2, a * 0.92) : rgba(INK3, a * 0.85);
      shapes.seg(xa, yc, xz, yc, hot ? 2 : 1.4, col, { glow: hot ? 0.35 : 0 });
      const dir = G.o.strand[j] === '+' ? 1 : G.o.strand[j] === '-' ? -1 : 0;
      if (dir && xz - xa > 24) {
        const sx = Math.max(xa, 0), ex = Math.min(xz, W);
        for (let cx = sx + 13; cx < ex - 6; cx += 26) { shapes.chevron(cx, yc, 3.2, dir, col); }
      }
      const eh = clamp(6 + (3.6 - view.z) * 1.6, 6, 11);
      for (let x = first(X, G.s[j]); x < X.n && X.s[x] < G.e[j]; x++) {
        const ea = Math.max(X.s[x], G.s[j]), ez = Math.min(X.e[x], G.e[j]);
        if (ez <= ea || ez <= view.a || ea >= view.b) { continue; }
        const x0 = view.x(ea), x1 = view.x(ez);
        shapes.rect(x0, yc - eh / 2, Math.max(1.2, x1 - x0), eh, col, { radius: Math.min(2, eh / 3), glow: hot ? 0.22 : 0.04 });
      }
      // The name under its line, where the row's name strip is free.
      const tw = view.g2d.measureText(name).width;
      const lx = clamp((Math.max(xa, 0) + Math.min(xz, W)) / 2 - tw / 2, 4, W - tw - 4);
      if (drawn < 90 && view.wHelix < 0.5 && !taken(occ[row + MAX_ROWS], lx - 4, lx + tw + 4) && !underPanel(lx, lx + tw, yc + 12)) {
        take(occ[row + MAX_ROWS], lx - 4, lx + tw + 4);
        geneLabels.push({ t: name, x: lx, y: yc + 12, hot, bold, a });
        drawn++;
      }
      geneHits.push({ x0: xa, x1: Math.max(xz, xa + 4), y0: yc - 8, y1: yc + 18, j, gs });
    }
    view.laneTop = y0 - (Math.max(used, 1) - 1) * step - 12;
    // The gene in view as a sleeve over the fibre, with its ends dropped to it.
    if (view.gene && view.ribbonAlpha > 0.05) {
      const g = view.gene, x0 = view.x(g.s), x1 = view.x(g.e), R = view.fibreHalf;
      if (x1 - x0 > 3) {
        shapes.rect(x0, view.ribbonY - R - 5, x1 - x0, 2 * R + 10, rgba(BRASS, 0.16 * a * view.ribbonAlpha), { radius: R + 5, glow: 0.18 });
      }
    }
    // The exon blocks painted on the fibre itself.
    const ea = a * Math.max(view.ribbonAlpha, view.wNuc * 0.6);
    if (ea > 0.02) {
      const R = view.ribbonR;
      for (let x = first(X, view.a); x < X.n && X.s[x] < view.b; x++) {
        if (X.e[x] <= view.a) { continue; }
        const x0 = view.x(X.s[x]), x1 = view.x(X.e[x]);
        if (view.ribbonAlpha > 0.05) {
          shapes.rect(x0, view.ribbonY - R * 0.7, Math.max(1, x1 - x0), R * 1.4, rgba('#efe2c4', 0.3 * ea * view.ribbonAlpha), { radius: 1, glow: 0.1 });
        }
      }
    }
  }

  // --- chromatin: the coil texture on the rod, then nucleosomes --------------------------------------------
  function coil(view) {
    // Two octaves of the coil, ten times apart, cross-faded by the zoom: the texture never jumps.
    const P = 14 * view.bpp, lp = Math.log10(P), k = Math.floor(lp), p1 = Math.pow(10, k), p2 = p1 * 10;
    const ph = (p) => (((view.a / p) % 1) + 1) % 1;
    shapes.uniforms.coil = [p1 / view.bpp, ph(p1), p2 / view.bpp, ph(p2)];
    shapes.uniforms.coilMix = lp - k;
    return view.wCoil;
  }
  function drawNucleosomes(view) {
    const a = view.wNuc;
    if (a <= 0.01) { return; }
    const r = clamp(0.36 * NUC_BP / view.bpp, 1.2, 24), amp = view.ribbonR * 0.55 * (1 - smooth(1.4, 0.9, view.z));
    const k0 = Math.floor(view.a / NUC_BP) - 1, k1 = Math.ceil(view.b / NUC_BP) + 1;
    if (k1 - k0 > 4000) { return; }
    const thread = rgba('#ddd5c4', 0.85 * a), tw = clamp(r * 0.2, 0.8, 3.6);
    let px = null, py = null;
    const pts = [];
    for (let k = k0; k <= k1; k++) {
      const bp = k * NUC_BP + NUC_BP / 2, x = view.x(bp), y = view.ribbonY + Math.sin(k * 2.39996) * amp;
      if (px !== null) { shapes.seg(px, py, x, y, tw, thread); }
      px = x; py = y;
      pts.push([x, y, bp]);
    }
    const gs = view.genes;
    for (const [x, y, bp] of pts) {
      if (x < -r * 2 || x > view.W + r * 2) { continue; }
      const ex = inExon(gs, bp);
      const col = ex ? rgba('#d8bf8e', a) : rgba(HISTONE, a);
      shapes.disc(x, y, r, col, { p1: 1, glow: ex ? 0.28 : 0.05 });
      if (r > 3.5) { shapes.disc(x, y, r * 1.05, rgba('#e8e0cf', 0.75 * a), { p0: clamp(r * 0.14, 0.8, 2.6) }); }
    }
  }

  // --- the double helix and the bases ---------------------------------------------------------------------
  function drawHelix(view) {
    letters = null; ticks = null;
    const a = view.wHelix;
    if (a <= 0.01) { return; }
    // Without bases (none yet, or no reference) the rungs are neutral and carry no letters.
    const Y = view.ribbonY, hr = view.hr, k = view.wUntwist, ppb = 1 / view.bpp, seq = view.seq || { at: () => '' };
    const theta = (t) => 2 * Math.PI * ((((t / TURN) % 1) + 1) % 1);
    const yA = (t) => Y - hr * lerp(Math.sin(theta(t)), 1, k);
    const yB = (t) => Y - hr * lerp(Math.sin(theta(t) + GROOVE), -1, k);
    const zA = (t) => Math.cos(theta(t)) * (1 - k);
    const zB = (t) => Math.cos(theta(t) + GROOVE) * (1 - k);
    const back = rgba('#e6dece', a), bw = clamp(hr * 0.2, 2.2, 7);
    const shade = (c, z) => mixColour(c, [0.05, 0.05, 0.06, c[3]], 0.42 * (1 - z) / 2 * (1 - k * 0.8));
    // The two backbones, as short lit tubes; the depth test keeps the strand behind behind the rungs.
    const step = Math.max(view.bpp * 3, TURN / 28), t0 = view.a - 2, t1 = view.b + 2;
    for (const [yf, zf] of [[yA, zA], [yB, zB]]) {
      let pt = t0, py = yf(pt), pz = zf(pt);
      for (let t = t0 + step; t <= t1 + step; t += step) {
        const y = yf(t), z = zf(t), zm = (z + pz) / 2;
        shapes.seg(view.x(pt), py, view.x(t), y, bw, shade(back, zm), { p0: 1, depth: 0.5 - 0.45 * zm, glow: zm > 0.3 ? 0.12 : 0 });
        pt = t; py = y; pz = z;
      }
    }
    // The rungs: one base pair each, the forward base's colour on the forward strand's half.
    const ra = clamp((ppb - 0.6) / 1.6, 0, 1) * a;
    if (ra > 0.01) {
      const rw = clamp(ppb * 0.5, 1, 15);
      const i0 = Math.floor(view.a), i1 = Math.ceil(view.b);
      letters = [];
      for (let i = i0; i < i1; i++) {
        const t = i + 0.5, x = view.x(t), ya = yA(t), yb = yB(t), ym = (ya + yb) / 2, z = (zA(t) + zB(t)) / 2;
        const b = seq.at(i), c = COMPLEMENT[b] || 'N';
        const ca = shade(rgba(BASE_COLOUR[b] || BASE_COLOUR.N, ra), z), cb = shade(rgba(BASE_COLOUR[c], ra), z);
        const d = 0.5 - 0.45 * z + 0.004;
        shapes.seg(x, ya, x, ym, rw, ca, { p0: 1, depth: d });
        shapes.seg(x, ym, x, yb, rw, cb, { p0: 1, depth: d });
        letters.push([x, (ya + ym) / 2, b, (yb + ym) / 2, c, i]);
      }
    }
    // Every so many bases, a tick and the position under the helix.
    if (ppb >= 3) {
      const every = [10, 20, 50, 100, 200, 500].find((n) => n * ppb >= 80) || 1000;
      ticks = { every, list: [] };
      for (let p = Math.ceil(view.a / every) * every; p < view.b; p += every) {
        const x = view.x(p + 0.5);
        shapes.seg(x, Y + hr + 9, x, Y + hr + 15, 1, rgba(INK3, a * 0.8));
        ticks.list.push([x, p + 1]);
      }
    }
  }

  // --- the person's alleles at a place: reference and this person, side by side ---------------------------
  // Each overlay comes from a layer (ctx.alleles): {id, s, e, kind: 'snv' | 'repeat', label, summary,
  // ref (string, optional), motif and refUnits (a repeat), copies: [{label, allele | units}]}.
  function refString(view, s, e, fallback) {
    let out = '';
    for (let i = s; i < e; i++) { const b = view.seq ? view.seq.at(i) : ''; out += b || '·'; }
    return out.indexOf('·') < 0 ? out : (fallback || out);
  }
  function drawAlleles(view) {
    panels = [];
    const a = view.wHelix;
    if (a <= 0.02) { return; }
    const list = ctx.alleles(view.ch.n, view.a, view.b);
    if (!list.length) { return; }
    const Y = view.ribbonY, hr = view.hr, ppb = 1 / view.bpp;
    const pulse = view.reduced ? 1 : 0.82 + 0.18 * Math.sin(view.t * 2.2);
    let stackTop = Y - hr - 30;
    list.forEach((ov) => {
      const x0 = view.x(ov.s), x1 = view.x(ov.e);
      shapes.rect(x0 - 2, Y - hr - 8, Math.max(4, x1 - x0 + 4), 2 * hr + 16, rgba(BRASS, 0.16 * a * pulse), { radius: 7, glow: 0.55 * pulse });
      if (ppb < 8) {
        panels.push({ tag: true, x: (x0 + x1) / 2, y: Y - hr - 18, t: (ov.label || 'A change here') + ' · zoom in to read the bases', a });
        return;
      }
      // The rows: the reference with three bases each side, then each copy of this person's.
      const fl = 3, flankL = refString(view, ov.s - fl, ov.s, ''), flankR = refString(view, ov.e, ov.e + fl, '');
      const rows = [];
      let refCore;
      if (ov.kind === 'repeat') {
        refCore = refString(view, ov.s, ov.e, ov.motif.repeat(ov.refUnits));
        rows.push({ label: 'Reference', core: refCore, mark: [] });
        (ov.copies || []).forEach((cp) => {
          const core = ov.motif.repeat(cp.units), mark = [];
          for (let i = refCore.length; i < core.length; i++) { mark.push(i); }
          rows.push({ label: cp.label, core, mark, short: Math.max(0, refCore.length - core.length) });
        });
      } else {
        refCore = ov.ref || refString(view, ov.s, ov.e, '');
        rows.push({ label: 'Reference', core: refCore, mark: [] });
        (ov.copies || []).forEach((cp) => {
          const core = cp.allele || '', mark = [];
          for (let i = 0; i < core.length; i++) { if (core[i] !== refCore[i]) { mark.push(i); } }
          rows.push({ label: cp.label, core, mark, short: Math.max(0, refCore.length - core.length) });
        });
      }
      // The tiles shrink to fit a narrow screen (a phone), never under 8 px.
      const maxCore = rows.reduce((m, r) => Math.max(m, r.core.length + (r.short || 0)), 0);
      const labelW = view.W < 560 ? 70 : 86, padX = view.W < 560 ? 10 : 14, gap = 2;
      const fit = (view.W - 20 - labelW - padX * 2) / (fl * 2 + maxCore) - gap;
      const ts = Math.max(8, Math.min(clamp(ppb * 0.8, 13, 21), fit)), cell = ts + gap;
      const headH = 40, rowH = ts + 9;
      const w = labelW + padX * 2 + (fl * 2 + maxCore) * cell, h = headH + rows.length * rowH + 10;
      const px = clamp((x0 + x1) / 2 - w / 2, 10, view.W - w - 10), py = stackTop - h;
      stackTop = py - 14;
      shapes.rect(px - 1, py - 1, w + 2, h + 2, rgba(BRASS, 0.38 * a), { radius: 11 });
      shapes.rect(px, py, w, h, rgba('#141519', 0.95 * a), { radius: 10 });
      const cx0 = px + padX + labelW, texts = [];
      rows.forEach((r, ri) => {
        const ry = py + headH + ri * rowH;
        const seqRow = flankL + r.core + flankR;
        for (let i = 0; i < seqRow.length; i++) {
          const b = seqRow[i], inCore = i >= flankL.length && i < flankL.length + r.core.length;
          const ci = i - flankL.length, hot = inCore && r.mark.indexOf(ci) >= 0;
          const tx = cx0 + i * cell;
          if (hot) { shapes.rect(tx - 2, ry - 2, ts + 4, ts + 4, rgba(BRASS, a), { radius: 5, glow: 0.9 * pulse }); }
          shapes.rect(tx, ry, ts, ts, rgba(BASE_COLOUR[b] || BASE_COLOUR.N, (inCore ? 0.95 : 0.4) * a), { radius: 3.5 });
          texts.push([b, tx + ts / 2, ry + ts / 2 + 0.5, inCore ? 1 : 0.55]);
        }
        // A copy shorter than the reference: the missing units as empty tiles.
        for (let i = 0; i < (r.short || 0); i++) {
          const tx = cx0 + (flankL.length + r.core.length + flankR.length + i) * cell;
          shapes.rect(tx, ry, ts, ts, rgba(INK3, 0.5 * a), { radius: 3.5, p1: 1 });
        }
        texts.push(['label', r.label, px + padX, ry + ts / 2]);
      });
      // Two curves from the panel's reference tract down to the place on the helix.
      const ta = cx0 + flankL.length * cell, tb = ta + refCore.length * cell - gap;
      [[ta, x0], [tb, x1]].forEach(([from, to]) => {
        let qx = from, qy = py + h;
        for (let s = 1; s <= 14; s++) {
          const t = s / 14, mx = lerp(from, to, t * t * (3 - 2 * t)), my = lerp(py + h, Y - hr - 9, t);
          shapes.seg(qx, qy, mx, my, 1.3, rgba(BRASS, 0.6 * a));
          qx = mx; qy = my;
        }
      });
      panels.push({ x: px, y: py, w, h, ts, texts, label: ov.label, summary: ov.summary, a, padX });
    });
  }

  // At the helix scale the gene rows are gone; the word "exon" under the helix marks where exon blocks are.
  function findExons(view) {
    const gs = view.genes;
    if (view.wHelix <= 0.05 || !gs || gs.state !== 'ready') { return; }
    const X = gs.x;
    for (let x = first(X, view.a); x < X.n && X.s[x] < view.b; x++) {
      const x0 = view.x(X.s[x]), x1 = view.x(X.e[x]);
      if (X.e[x] > view.a && x1 - x0 > 30) { exonTags.push({ x0, x1 }); }
    }
  }
  function draw(view) {
    const c = coil(view);
    view.coil = c;
    drawGenes(view);
    findExons(view);
    drawNucleosomes(view);
    return c;
  }
  // The helix draws in its own flush (with the depth test); the panels over everything.
  function drawDeep(view) { drawHelix(view); }
  function drawTop(view) { drawAlleles(view); }

  function overlay(view, g) {
    // Gene names.
    g.textBaseline = 'middle';
    g.textAlign = 'left';
    geneLabels.forEach((l) => {
      g.globalAlpha = l.a;
      g.font = (l.hot || l.bold ? '600 ' : '') + '11px ' + view.fonts.sans;
      g.lineWidth = 3; g.strokeStyle = 'rgba(14,15,16,.8)';
      g.strokeText(l.t, l.x, l.y);
      g.fillStyle = l.hot ? BRASS : l.bold ? INK : INK2;
      g.fillText(l.t, l.x, l.y);
    });
    g.globalAlpha = 1;
    // "exon" over each exon span at the helix scale.
    if (exonTags.length && view.wHelix > 0.05) {
      g.font = '600 10.5px ' + view.fonts.sans;
      g.textAlign = 'center';
      g.fillStyle = BRASS;
      g.globalAlpha = view.wHelix * 0.9;
      exonTags.forEach((e) => { g.fillText('exon', clamp((Math.max(e.x0, 0) + Math.min(e.x1, view.W)) / 2, 30, view.W - 30), view.ribbonY + view.hr + 46); });
      g.globalAlpha = 1;
    }
    // Letters on the rungs.
    const la = view.wLetters;
    if (letters && la > 0.02 && 1 / view.bpp >= 9) {
      const fs = clamp(0.44 / view.bpp, 10, 17);
      g.font = '700 ' + fs.toFixed(1) + 'px ' + view.fonts.mono;
      g.textAlign = 'center';
      g.lineWidth = 3;
      g.strokeStyle = 'rgba(14,15,16,.9)';
      g.fillStyle = '#faf7f0';
      g.globalAlpha = la;
      letters.forEach(([x, y1, b, y2, c]) => {
        if (x < -20 || x > view.W + 20 || !b) { return; }
        g.strokeText(b, x, y1); g.fillText(b, x, y1);
        g.globalAlpha = la * 0.75;
        g.strokeText(c, x, y2); g.fillText(c, x, y2);
        g.globalAlpha = la;
      });
      g.globalAlpha = 1;
    }
    if (ticks && view.wHelix > 0.05) {
      g.font = '10.5px ' + view.fonts.mono;
      g.textAlign = 'center';
      g.fillStyle = INK3;
      g.globalAlpha = view.wHelix;
      ticks.list.forEach(([x, p]) => g.fillText(comma(p), x, view.ribbonY + view.hr + 27));
      g.globalAlpha = 1;
    }
    // No reference bases here: say so on the fibre itself, where the helix would be.
    if (seqNote && view.z < 0.4) {
      g.font = '12.5px ' + view.fonts.sans;
      g.textAlign = 'center';
      g.globalAlpha = smooth(0.4, 0.1, view.z);
      g.fillStyle = INK3;
      g.fillText('The bases need the reference genome, which is not installed here.', view.W / 2, view.ribbonY + 34);
      g.globalAlpha = 1;
    }
    // The allele panels' words.
    panels.forEach((p) => {
      g.globalAlpha = p.a;
      if (p.tag) {
        g.font = '600 11.5px ' + view.fonts.sans;
        g.textAlign = 'center';
        g.lineWidth = 3; g.strokeStyle = 'rgba(14,15,16,.85)';
        g.strokeText(p.t, p.x, p.y); g.fillStyle = BRASS; g.fillText(p.t, p.x, p.y);
        g.globalAlpha = 1;
        return;
      }
      g.textAlign = 'left';
      g.font = '600 12.5px ' + view.fonts.sans;
      g.fillStyle = INK;
      g.fillText(p.label || '', p.x + p.padX, p.y + 15);
      g.font = '11.5px ' + view.fonts.sans;
      g.fillStyle = INK2;
      g.fillText(p.summary || '', p.x + p.padX, p.y + 30);
      p.texts.forEach((t) => {
        if (t[0] === 'label') {
          g.textAlign = 'left'; g.font = '11px ' + view.fonts.sans; g.fillStyle = INK3; g.fillText(t[1], t[2], t[3]);
          return;
        }
        g.textAlign = 'center';
        g.font = '700 ' + (p.ts * 0.62).toFixed(1) + 'px ' + view.fonts.mono;
        g.fillStyle = PAGE;
        g.globalAlpha = p.a * t[3];
        g.fillText(t[0], t[1], t[2]);
        g.globalAlpha = p.a;
      });
      g.globalAlpha = 1;
    });
  }

  function hit(view, x, y) {
    for (let i = geneHits.length - 1; i >= 0; i--) {
      const h = geneHits[i];
      if (x >= h.x0 - 2 && x <= h.x1 + 2 && y >= h.y0 && y <= h.y1) {
        const G = h.gs.g, j = h.j, name = G.o.name[j];
        return { layer: 'genes', kind: 'gene', id: name, tip: name + ' · ' + String(G.o.type[j]).replace(/_/g, ' ') + ' · ' + (G.o.strand[j] === '-' ? '− strand' : '+ strand') + ' · ' + kb(G.e[j] - G.s[j]),
          place: { chrom: view.ch.n, s: G.s[j], e: G.e[j] } };
      }
    }
    return null;
  }

  // Words for the line that says what is in view.
  function describe(view) {
    if (view.wHelixNear <= 0) { return ''; }
    if (seqNote) { return 'Bases need the reference genome: ' + seqNote.replace(/\.$/, '') + '.'; }
    if (view.seq && view.seq.state === 'loading') { return 'Reading the bases…'; }
    if (view.wHelix > 0.5) { return 'Bases from the reference genome, GRCh38.'; }
    return '';
  }

  return { frame, draw, drawDeep, drawTop, overlay, hit, describe, geneAt };
}
