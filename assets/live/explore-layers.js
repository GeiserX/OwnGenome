// explore-layers.js: the layers of the 3D explorer that draw a person's own data over the genome: the
// findings and runs of homozygosity (map.json), and from explore.json the structural variants, the repeat
// loci, the pharmacogenes and the ancestry. The mitochondrial ring and the haplogroups are in
// explore-mito.js, the stretches shared with a relative in explore-share.js. Each layer is a plain object
// with the hooks explore-main.js documents at its top (init, state, frame, draw, pick, items, search,
// alleles).
//
// The veil: every row of explore.json that a closable finding could come from carries a tag (an index into
// dict.veil). A tagged row whose result is closed has no mark, no count, no search hit and no card
// (ctx.veil.tagOpen). Each layer says in words when its input is missing or cannot be read (state()).
//
// A card ({level, title, gene, where, change, phrase, href}) may also carry, for a UI that shows them:
// kicker (what kind of thing it is, shown instead of a level when the row is not a finding), facts
// ([[term, words]]), more (further paragraphs), drugs ([names]) and swatch (the layer's colour).
'use strict';
import { rgba, lerp, smooth, clamp, SHAPE } from './explore-gl.js';
import { createMito } from './explore-mito.js';
import { shareLayer } from './explore-share.js';

const INK = '#f0efec', INK2 = '#c3c2b7', INK3 = '#8f8d86', BRASS = '#c8ab78';
// The layers' colours, apart from the findings' levels: a structural variant by its type, a pharmacogene,
// a run of homozygosity, the two kinds of shared stretch, the ancestry groups.
export const PAL = {
  DEL: '#ff7b8a', DUP: '#5b8cff', INV: '#a6e36d', INS: '#d9a6ff', BND: '#ffe07a', SV: '#c3c2b7',
  pgx: '#7fd4ff', roh: '#efe3c4', ibd1: '#66d9c2', ibd2: '#ffd36b',
};
export const GROUP = { WEA: '#e8b27a', CSA: '#c98ae0', AFR: '#e0705c', EAS: '#6cc0e8', AMR: '#8bd17a', OCE: '#e6d36a', EUR: '#e8b27a', SAS: '#c98ae0', MID: '#d9a07a' };
const REGION_OF = { NWE: 'WEA', IBE: 'WEA', ITA: 'WEA', NEE: 'WEA', SAR: 'WEA', CAU: 'WEA', LEV: 'WEA', BDN: 'WEA', NAF: 'WEA',
  CSA: 'CSA', WAF: 'AFR', EAF: 'AFR', CAF: 'AFR', SAF: 'AFR', EAS: 'EAS', SIB: 'EAS', AMR: 'AMR', OCE: 'OCE' };
const GLYPH = { act: SHAPE.diamond, medicine: SHAPE.pill, review: SHAPE.tri, carrier: SHAPE.rings };

export function comma(n) { return String(Math.round(n)).replace(/\B(?=(\d{3})+(?!\d))/g, ','); }
function mbWords(bp) { return (bp / 1e6).toFixed(1) + ' Mb'; }
export function sizeWords(n) {
  if (n === null || n === undefined) { return ''; }
  if (n >= 1e6) { return (n / 1e6).toFixed(n >= 1e7 ? 0 : 1) + ' Mb'; }
  if (n >= 1e3) { return (n / 1e3).toFixed(n >= 1e4 ? 0 : 1) + ' kb'; }
  return comma(n) + ' bases';
}
function cap(s) { return s ? s[0].toUpperCase() + s.slice(1) : s; }
export function withA(c, a) { return [c[0], c[1], c[2], c[3] * a]; }
// Words with a dark edge, so they read over beads, bands and glow.
export function label(g, t, x, y, col, font) {
  if (font) { g.font = font; }
  g.lineWidth = 3; g.strokeStyle = 'rgba(14,15,16,.88)'; g.lineJoin = 'round';
  g.strokeText(t, x, y); g.fillStyle = col; g.fillText(t, x, y);
}
// The rows of a columnar table, as objects.
export function rowsOf(T) {
  const keys = Object.keys(T || {}), n = keys.length ? (T[keys[0]] || []).length : 0, out = [];
  for (let i = 0; i < n; i++) { const r = {}; keys.forEach((k) => { r[k] = (T[k] || [])[i]; }); out.push(r); }
  return out;
}
// A veil tag (an index into dict.veil, -1 for none) as the finding id, or null.
export function tagOf(E, k) {
  const ids = (E && E.dict && E.dict.veil) || [];
  return k !== null && k !== undefined && k >= 0 ? (ids[k] === undefined ? '#' + k : ids[k]) : null;
}
// A layer's state from explore.json's layer entry: 'ready', 'missing' or 'unreadable', with the words.
// A layer of explore.json landed unless it says missing or unreadable (map.js's NOT_ON_MAP rule).
export function landed(lay) { return !!lay && lay.state !== 'missing' && lay.state !== 'unreadable'; }

export function stateOf(ctx, key, count) {
  const E = ctx && ctx.doc.explore;
  if (!E) {
    const es = (ctx && ctx.doc.exploreState) || {};
    return { state: es.state === 'loading' ? 'loading' : es.state === 'unreadable' ? 'unreadable' : 'missing',
      note: 'explore.json ' + (es.state === 'unreadable' ? 'could not be read' : 'is not built for this run') + (es.note ? ': ' + es.note : ''), count: 0 };
  }
  const lay = (E.layers || {})[key];
  if (!lay) { return { state: 'missing', note: 'this explore.json has no ' + key + ' layer', count: 0 }; }
  const ok = landed(lay);
  return { state: ok ? 'ready' : lay.state, note: ok ? (count === 0 && lay.empty ? lay.empty : lay.note || '') : (lay.note || ''),
    count: ok ? count : 0, caveat: lay.caveat || '', step: lay.step, stepName: lay.step_name, source: lay.source };
}
// The labels the layers write under the fibre share one set of slots per frame, so two never overlap.
const slots = { view: null, boxes: [] };
export function slot(view, x0, x1, ys) {
  if (slots.view !== view) { slots.view = view; slots.boxes = []; }
  for (const y of ys) {
    if (!slots.boxes.some((b) => Math.abs(b[1] - y) < 13 && !(x1 + 6 < b[0] || x0 - 6 > b[2]))) { slots.boxes.push([x0, y, x1]); return y; }
  }
  return null;
}
// How present the straight levels are: 0 in the nucleus, 1 once the chromosome lies across the screen.
function straightness(v) { return smooth(0.55, 0.95, v.u); }
// The y of the first free line under the fibre, below the repeat diamonds.
function underY(v) { return v.ribbonY + v.fibreHalf; }

// How tall a finding's stalk stands over the fibre: short on the bare rod, above the top gene row once the gene
// rows show (view.laneTop), and short again as the helix takes their place.
function stalkOf(v) {
  const w = v.wGenes * (1 - (v.wHelix || 0)), s = lerp(56, Math.max(56, v.fibreTop - (v.laneTop || v.fibreTop) + 26), w);
  return v.panelTop !== null && v.panelTop !== undefined ? Math.max(s, v.fibreTop - v.panelTop + 30) : s;
}
// A level's glyph, as map.js draws it: act a diamond, medicine a pill, review a triangle, carrier two rings,
// anything else one ring. Never a colour alone.
function glyph(shapes, level, x, y, r, col, o) {
  const k = GLYPH[level];
  if (k !== undefined) { shapes.glyph(k, x, y, r, col, o); } else { shapes.disc(x, y, r * 0.85, col, Object.assign({ p0: 1.8 }, o)); }
}
// A soft halo: three discs, wide and faint to small and bright.
function halo(S, x, y, r, col, a, glow) {
  S.disc(x, y, r * 2.1, withA(col, 0.05 * a), { glow: 0.5 * glow });
  S.disc(x, y, r * 1.45, withA(col, 0.09 * a), { glow: 0.7 * glow });
  S.disc(x, y, r, withA(col, 0.16 * a), { glow: glow });
}

// --- findings ---------------------------------------------------------------------------------------------
function findingsLayer() {
  let ctx = null, M = null, marks = [], shown = [];
  // A small change as the reference and the person's allele, from the finding's HGVS (g.123C>T) or, failing
  // that, its id when it reads variant-<chrom>-<pos>-<ref>-<alt>.
  function alleleOf(r) {
    let m = /(\d+)([ACGT]+)>([ACGT]+)/i.exec(r.hgvs || '');
    let pos = m ? Number(m[1]) : null, ref = m ? m[2] : null, alt = m ? m[3] : null;
    if (!m && (m = /-(\d+)-([acgt]+)-([acgt]+)$/i.exec(r.id))) { pos = Number(m[1]); ref = m[2]; alt = m[3]; }
    if (!ref || !pos || (r.pos && pos !== r.pos)) { return null; }
    ref = ref.toUpperCase(); alt = alt.toUpperCase();
    const copies = r.zyg === 'hom' ? [{ label: 'Both copies', allele: alt }] : r.zyg === 'het' ? [{ label: 'Copy 1', allele: ref }, { label: 'Copy 2', allele: alt }]
      : r.zyg === 'hemi' ? [{ label: 'One copy', allele: alt }] : [{ label: 'This person', allele: alt }];
    const kind = ref.length === 1 && alt.length === 1 ? 'a single base' : alt.length < ref.length ? 'a deletion' : 'an insertion';
    return { id: r.id, s: pos - 1, e: pos - 1 + ref.length, kind: 'snv', ref, copies, label: (r.gene ? r.gene + ' · ' : '') + r.title,
      summary: 'Reference ' + ref + ' · this person ' + copies.map((c) => c.allele).join(' / ') + ' (' + kind + ')' };
  }
  function card(r) {
    return { level: r.level, title: r.title, gene: r.gene, where: r.chrom + ':' + comma(r.pos || r.s + 1) + (r.pos ? '' : '-' + comma(r.e)),
      change: r.hgvs || '', phrase: r.phrase, href: r.href };
  }
  function hitOf(r) {
    return { layer: 'findings', kind: 'finding', id: r.id, tip: (r.gene ? r.gene + ' · ' : '') + r.title, card: card(r), row: r,
      place: { chrom: r.chrom, s: r.s, e: Math.max(r.e, r.s + 1), pad: r.e - r.s < 4000 ? 4000 / Math.max(1, r.e - r.s) : 1.6 } };
  }
  return {
    name: 'findings', label: 'Findings', noun: ['finding', 'findings'],
    init(c) { ctx = c; M = c.doc.map; },
    state() {
      const lay = M && M.layers.findings;
      return lay ? { state: landed(lay) ? 'ready' : lay.state, note: lay.note || '', count: shown.length } : { state: 'missing', note: 'not in this map' };
    },
    frame(view) {
      shown = M.findings.filter((r) => ctx.veil.shows(r));
      marks = [];
      const genes = {};
      const straight = view.u >= 0.5;
      shown.forEach((r) => {
        if (r.chrom === view.ch.n && r.gene) { genes[r.gene] = 1; }
        if (straight && (r.chrom !== view.ch.n || r.e < view.a - view.bppS * 40 || r.s > view.b + view.bppS * 40)) { return; }
        const p = ctx.place(r.chrom, (r.s + r.e) / 2);
        if (!p) { return; }
        marks.push({ r, p });
      });
      view.findingGenes = genes;
    },
    draw(pass) {
      const v = pass.view, sel = ctx.selected;
      if (pass.kind === 'gl') {
        const S = pass.shapes, stalk = stalkOf(v);
        marks.forEach(({ r, p }) => {
          const col = rgba(ctx.LV[r.level] || ctx.LV.info), on = sel && sel.id === r.id;
          if (p.w < 0.5) {
            // In the nucleus: a glowing point on the territory.
            const a = p.alpha;
            S.disc(p.x, p.y, 3.2, rgba('#0e0f10', 0.7 * a));
            glyph(S, r.level, p.x, p.y, 5.5, withA(col, a), { glow: 0.9 * a });
            if (on) { S.disc(p.x, p.y, 12, rgba(BRASS, a), { p0: 1.6, glow: 0.7 }); }
            return;
          }
          const x = p.x, y0 = v.fibreTop - 3, y1 = v.fibreTop - stalk;
          const x0 = v.x(r.s), x1 = v.x(r.e);
          // The finding's span: a tint over the fibre while it is a part of the view; a thin rule under the
          // fibre once it is wider than half the view (a whole gene at the helix scale), so it never floods it.
          if (x1 - x0 > 3 && x1 - x0 < v.W * 0.5) { S.rect(x0, v.ribbonY - v.fibreHalf - 4, x1 - x0, 2 * v.fibreHalf + 8, withA(col, 0.16), { radius: 4, glow: 0.35 }); }
          else if (x1 - x0 >= v.W * 0.5) {
            const a0 = Math.max(x0, -4), a1 = Math.min(x1, v.W + 4);
            S.rect(a0, v.ribbonY + v.fibreHalf + 5, a1 - a0, 2, withA(col, 0.6), { radius: 1, glow: 0.3 });
          }
          S.seg(x, y0, x, y1 + 8, 1.4, withA(col, 0.75), { glow: 0.25 });
          S.disc(x, y0, 2.6, col, { glow: 0.6 });
          S.disc(x, y1, 11, rgba('#0e0f10', 0.85));
          glyph(S, r.level, x, y1, 7, col, { glow: on ? 1 : 0.6 });
          if (on) { S.disc(x, y1, 15, rgba(BRASS), { p0: 1.6, glow: 0.8 }); }
        });
        return;
      }
      // Words: the gene beside each mark on the rod; in the nucleus only for the picked one.
      const g = pass.g;
      g.textBaseline = 'middle';
      g.textAlign = 'left';
      const used = [];
      marks.forEach(({ r, p }) => {
        const on = sel && sel.id === r.id;
        if (p.w < 0.5 && !on) { return; }
        const y = p.w < 0.5 ? p.y : v.fibreTop - stalkOf(v);
        // Right of the mark, or left of it when the words would run past the stage's right edge: never cut off.
        const t = r.gene || r.title, lw = ctx.LEVEL_WORDS[r.level] || r.level;
        g.font = '10.5px ' + ctx.fonts.sans;
        const w2 = g.measureText(lw).width;
        g.font = '600 12px ' + ctx.fonts.sans;
        const w = Math.max(g.measureText(t).width, w2);
        const left = p.x + 16 + w > v.W - 8 && p.x - 16 - w >= 8;
        const x = left ? p.x - 16 - w : p.x + 16;
        if (used.some((u) => Math.abs(u[1] - y) < 14 && !(x + w < u[0] || x > u[2]))) { return; }
        used.push([x, y, x + w]);
        g.textAlign = left ? 'right' : 'left';
        const tx = left ? x + w : x;
        label(g, t, tx, y, on ? BRASS : INK);
        g.font = '10.5px ' + ctx.fonts.sans;
        g.fillStyle = INK3;
        g.fillText(lw, tx, y + 14);
        g.textAlign = 'left';
      });
    },
    pick(x, y, view) {
      let best = null, bd = 14;
      marks.forEach(({ r, p }) => {
        const hx = p.x, hy = p.w < 0.5 ? p.y : view.fibreTop - stalkOf(view);
        const d = Math.hypot(x - hx, y - hy);
        if (d < bd) { bd = d; best = r; }
      });
      return best ? hitOf(best) : null;
    },
    items(view) {
      return marks.filter(({ p }) => view.u < 0.5 || (p.x > -10 && p.x < view.W + 10)).map(({ r }) => ({ kind: 'finding', id: r.id,
        words: (r.gene ? r.gene + ' · ' : '') + (ctx.LEVEL_WORDS[r.level] || r.level) + ': ' + r.title, place: hitOf(r).place, hit: hitOf(r) }));
    },
    search(q) {
      const Q = q.toUpperCase();
      return shown.filter((r) => (r.gene && r.gene.toUpperCase().indexOf(Q) === 0) || r.id.toUpperCase().indexOf(Q) === 0 ||
        (Q.length >= 3 && String(r.title).toUpperCase().indexOf(Q) >= 0))
        .sort((a, b) => ctx.PRI[a.level] - ctx.PRI[b.level] || a.s - b.s).slice(0, 3)
        .map((r) => ({ kind: 'finding', words: (r.gene ? r.gene + ' · ' : '') + (ctx.LEVEL_WORDS[r.level] || r.level) + ': ' + r.title, place: hitOf(r).place, hit: hitOf(r) }));
    },
    alleles(chrom, a, b) {
      return shown.filter((r) => r.chrom === chrom && r.e > a && r.s < b).map(alleleOf).filter(Boolean);
    },
  };
}
// The shown finding a row of another layer stands for (same gene, or the same span), for its level and page.
function findingFor(ctx, pred) {
  const M = ctx.doc.map;
  return (M.findings || []).find((r) => pred(r) && ctx.veil.shows(r)) || null;
}

// --- runs of homozygosity: a glowing sheath around the fibre -----------------------------------------------
// A run of homozygosity is a stretch where both copies are alike. It wraps the fibre as a pale sheath: bright
// for a long run (5 Mb or more, step 11's rule), faint for a short one, hatched for one step 11 marks as not a
// real run (centromere, one X or Y). From the helix down, a view inside a run says so in words.
function rohLayer() {
  let ctx = null, M = null, bars = [], inside = null;
  function hitOf(b, chrom) {
    return { layer: 'roh', kind: 'roh', id: 'roh:' + chrom + ':' + b.s,
      tip: (b.long ? 'Long run' : 'Run') + ' of homozygosity · ' + mbWords(b.e - b.s) + (b.art ? ' · not a real run (' + b.art + ')' : ' · both copies alike here'),
      place: { chrom, s: b.s, e: b.e, pad: 1.1 } };
  }
  return {
    name: 'roh', label: 'Runs of homozygosity', noun: ['run of homozygosity', 'runs of homozygosity'],
    init(c) { ctx = c; M = c.doc.map; },
    state() {
      const lay = M && M.layers.roh;
      return lay ? { state: landed(lay) ? 'ready' : lay.state, note: landed(lay) && !lay.count && lay.empty ? lay.empty : lay.note || '', count: bars.length, caveat: lay.caveat || '' }
        : { state: 'missing', note: 'runs of homozygosity are not in this map' };
    },
    frame(view) {
      bars = []; inside = null;
      const r = M.roh[view.ch.n], a = straightness(view);
      if (!r || a < 0.05) { return; }
      for (let i = ctx.first(r, view.a); i < r.n && r.s[i] < view.b; i++) {
        if (r.e[i] <= view.a) { continue; }
        const b = { i, s: r.s[i], e: r.e[i], long: r.o.long[i], art: M.art[r.o.art[i]] || '', x0: view.x(r.s[i]), x1: view.x(r.e[i]) };
        bars.push(b);
        if (b.x0 < 0 && b.x1 > view.W && !b.art) { inside = b; }
      }
    },
    draw(pass) {
      const v = pass.view, a = straightness(v);
      if (!bars.length || a < 0.05) { return; }
      const R = v.fibreHalf + 6, y = v.ribbonY;
      if (pass.kind === 'gl') {
        const S = pass.shapes, col = rgba(PAL.roh);
        bars.forEach((b) => {
          const x0 = Math.max(b.x0, -40), x1 = Math.min(b.x1, v.W + 40), w = Math.max(2, x1 - x0);
          const k = b.art ? 0.35 : b.long ? 1 : 0.55;
          S.rect(x0, y - R, w, 2 * R, withA(col, 0.07 * k * a), { radius: R, glow: 0.35 * k, p1: b.art ? 0.8 : 0 });
          S.rect(x0, y - R - 0.6, w, 1.4, withA(col, 0.55 * k * a), { radius: 0.7, glow: 0.5 * k });
          S.rect(x0, y + R - 0.8, w, 1.4, withA(col, 0.55 * k * a), { radius: 0.7, glow: 0.5 * k });
          if (b.x0 > -4) { S.rect(b.x0 - 1, y - R, 2, 2 * R, withA(col, 0.5 * k * a), { radius: 1, glow: 0.4 * k }); }
          if (b.x1 < v.W + 4) { S.rect(b.x1 - 1, y - R, 2, 2 * R, withA(col, 0.5 * k * a), { radius: 1, glow: 0.4 * k }); }
        });
        return;
      }
      const g = pass.g;
      g.textAlign = 'left';
      g.textBaseline = 'middle';
      g.globalAlpha = a;
      g.font = '11px ' + ctx.fonts.sans;
      bars.forEach((b) => {
        if (b.art) { return; }
        const x0 = Math.max(b.x0, 8), x1 = Math.min(b.x1, v.W - 8);
        const t = b === inside ? 'Inside a ' + mbWords(b.e - b.s) + ' run of homozygosity: both copies alike here'
          : mbWords(b.e - b.s) + ' run of homozygosity';
        const w = g.measureText(t).width;
        if (w + 8 > x1 - x0 && b !== inside) { return; }
        const ys = slot(v, x0 + 4, x0 + 4 + w, [y - R - 10]);
        if (ys === null) { return; }
        label(g, t, x0 + 4, ys, b.long ? '#e9dfc8' : INK3);
      });
      g.globalAlpha = 1;
    },
    pick(x, y, view) {
      const R = view.fibreHalf + 6;
      if (Math.abs(Math.abs(y - view.ribbonY) - R) > 4 || straightness(view) < 0.5) { return null; }
      const b = bars.find((q) => x >= q.x0 - 2 && x <= q.x1 + 2);
      return b ? hitOf(b, view.ch.n) : null;
    },
    items(view) {
      return bars.filter((b) => b.long || view.z < 5).map((b) => { const h = hitOf(b, view.ch.n); return { kind: 'roh', id: h.id, words: 'Run of homozygosity, ' + mbWords(b.e - b.s), place: h.place }; });
    },
  };
}

// --- structural variants: arcs under the fibre ---------------------------------------------------------------
// Each call hangs under the fibre as an arc from its start to its end, deeper the longer it is (to a cap), in
// its type's colour: a deletion rose, a duplication blue, an inversion green. An insertion, or a call too small
// to span two pixels, is a tick. A breakend (a translocation, BND) is an arc between two territories in the
// nucleus and, on the chromosome, an arc out to the screen's edge towards its mate. An AnnotSV class 4 or 5
// call is drawn thicker and labelled.
const SV_NAME = { DEL: 'deletion', DUP: 'duplication', INV: 'inversion', INS: 'insertion', BND: 'breakend', CNV: 'copy-number change' };
// The copies a call is on: one copy or both only when every caller that gave a genotype agrees (step 22's
// sample columns are its callers); callers that differ say so, and none at all leaves it unknown.
const ZYG = { het: 'on one of the two copies', hom: 'on both copies', hemi: 'on the single copy' };
const ZYG_NONE = { disagree: '(the callers disagree on one copy or both)', unknown: '(the copy count was not read)' };
function zygWords(r) { return ZYG[r.zyg] || ZYG_NONE[r.zyg] || ZYG_NONE.unknown; }
// The most calls the page draws (og-explore's sv::CAP). explore.json keeps at most that many untagged calls, so a
// closed result never pushes one out; once the page knows which tags are open, the open tagged calls come on top,
// and the page cuts again to the cap: the open tagged ones first, then classified ones, then the longest.
const SV_CAP = 20000;
function svLayer() {
  let ctx = null, rows = [], by = {}, mates = {}, marks = [], nuc = [], st = null, shownN = 0, order = {}, capped = 0;
  const colour = (t) => rgba(PAL[t] || PAL.SV);
  function shows(r) { return !r.capped && ctx.veil.tagOpen(r.veil); }
  function nameOf(r) { return SV_NAME[r.type] || String(r.type || 'structural variant').toLowerCase(); }
  function titleOf(r) {
    if (r.type === 'BND') { return 'Breakend joining ' + r.chrom + ' and ' + r.chrom2; }
    return cap(nameOf(r)) + (r.len ? ' of ' + sizeWords(r.len) : '');
  }
  function card(r) {
    const f = findingFor(ctx, (q) => q.chrom === r.chrom && Math.abs(q.s - r.s) < 2 && Math.abs(q.e - r.e) < 2);
    const why = [];
    if (r.type === 'DEL') { why.push('A stretch of DNA is missing ' + (ZYG[r.zyg] || 'here ' + zygWords(r)) + '.'); }
    else if (r.type === 'DUP') { why.push('A stretch of DNA is present an extra time ' + zygWords(r) + '.'); }
    else if (r.type === 'INV') { why.push('A stretch of DNA is turned around in place ' + zygWords(r) + '. Nothing is lost or gained, but a gene cut at either end can stop working.'); }
    else if (r.type === 'INS') { why.push('Extra DNA is inserted at this point ' + zygWords(r) + '. Short reads often see that something was inserted, not its whole length.'); }
    else if (r.type === 'BND') { why.push('One end of a rearrangement that joins this place to ' + r.chrom2 + ':' + comma(r.pos2) + ': a translocation, or a large event the callers saw only by its ends.'); }
    else { why.push('A structural change of type ' + r.type + '.'); }
    why.push(r.nGenes ? 'It touches ' + (r.nGenes === 1 ? (r.gene || 'one gene') : r.nGenes + ' genes' + (r.gene ? ', ' + r.gene + ' among them' : '')) + '.'
      : r.gene ? 'It lies on ' + r.gene + '.' : 'It touches no gene of the installed GENCODE release.');
    if (r.cls === '5' || r.cls === '4') {
      why.push('AnnotSV classifies it as class ' + r.cls + ' (' + (r.cls === '5' ? 'pathogenic' : 'likely pathogenic') + ') by the ACMG rules for copy-number changes.' + (f ? ' The finding’s page says what it means.' : ''));
    } else {
      why.push('It is not classified as harmful: most people carry a few thousand structural variants, and nearly all change nothing that matters.');
    }
    const src = r.step === '05' ? 'From AnnotSV’s classification (step 05).' : 'Called by at least two callers and merged (step 22).';
    const where = r.chrom + ':' + comma(r.s + 1) + (r.e > r.s + 1 ? '–' + comma(r.e) : '');
    return { level: f ? f.level : 'info', kicker: 'Structural variant', swatch: PAL[r.type] || PAL.SV, title: titleOf(r),
      gene: r.gene ? r.gene + (r.nGenes > 1 ? ' and ' + (r.nGenes - 1) + ' more' : '') : '', where,
      change: [r.type, r.len ? sizeWords(r.len) : '', ZYG[r.zyg] ? r.zyg : r.zyg === 'disagree' ? 'callers disagree' : '', r.cls ? 'AnnotSV class ' + r.cls : ''].filter(Boolean).join(' · '),
      phrase: why.join(' ') + ' ' + src, href: f ? f.href : '',
      facts: [['Type', cap(nameOf(r))], ['Size', r.len ? sizeWords(r.len) : 'not given'], ['Copies', ZYG[r.zyg] ? cap(ZYG[r.zyg]) : r.zyg === 'disagree' ? 'The callers disagree' : 'not read'],
        ['Class', r.cls ? 'AnnotSV class ' + r.cls : 'not classified'], ['Source', 'step ' + r.step]].concat(r.type === 'BND' ? [['Mate', r.chrom2 + ':' + comma(r.pos2)]] : []) };
  }
  function hitOf(r) {
    const span = Math.max(r.e - r.s, 1);
    return { layer: 'sv', kind: 'sv', id: 'sv:' + r.i, row: r, card: card(r),
      tip: titleOf(r) + (r.gene ? ' · ' + r.gene : '') + (r.cls ? ' · class ' + r.cls : '') + (r.zyg && ZYG[r.zyg] ? ' · ' + r.zyg : ''),
      place: { chrom: r.chrom, s: r.s, e: r.s + span, pad: span < 400 ? 400 / span : 1.5 } };
  }
  // The arc's geometry for this frame: its points from start to end, cut to the screen.
  function arcOf(v, x0, x1, y0, hmax) {
    const span = Math.max(x1 - x0, 1), h = clamp(span * 0.38, 5, hmax);
    const tA = clamp((-30 - x0) / span, 0, 1), tB = clamp((v.W + 30 - x0) / span, 0, 1);
    const n = clamp(Math.ceil((tB - tA) * span / 9), 3, 64), pts = [];
    for (let k = 0; k <= n; k++) { const t = tA + (tB - tA) * k / n; pts.push([x0 + span * t, y0 + h * Math.sin(Math.PI * t)]); }
    return { pts, h };
  }
  function distTo(pts, x, y) {
    let d = 1e9;
    for (let i = 1; i < pts.length; i++) {
      const [ax, ay] = pts[i - 1], [bx, by2] = pts[i], dx = bx - ax, dy = by2 - ay, l = dx * dx + dy * dy || 1;
      const t = clamp(((x - ax) * dx + (y - ay) * dy) / l, 0, 1);
      d = Math.min(d, Math.hypot(x - ax - dx * t, y - ay - dy * t));
    }
    return d;
  }
  return {
    name: 'sv', label: 'Structural variants', noun: ['structural variant', 'structural variants'],
    init(c) {
      ctx = c;
      const E = c.doc.explore;
      (c.doc.map.chroms || []).forEach((ch, i) => { order[ch.n] = i; });
      if (!E || !E.sv) { return; }
      rows = rowsOf(E.sv).map((r, i) => ({ i, chrom: r.chrom, s: r.s, e: Math.max(r.e, r.s), type: String(r.type || '').toUpperCase(), len: r.len,
        chrom2: r.chrom2, pos2: r.pos2, gene: r.gene, nGenes: r.n_genes || 0, cls: r.class === null || r.class === undefined ? null : String(r.class),
        zyg: r.zyg, step: String(r.step || '22'), veil: tagOf(E, r.veil) }));
      const open = rows.filter(shows);
      if (open.length > SV_CAP) {
        // Classified calls first, the highest class first (5 before 4), then a tagged call, then the longest: the cap
        // never drops a classified call while it keeps an unclassified one.
        const rank = (r) => (r.cls ? (Number.isFinite(Number(r.cls)) ? Number(r.cls) : 0) + 1 : 0);
        open.sort((a, b) => rank(b) - rank(a) || (b.veil ? 1 : 0) - (a.veil ? 1 : 0) || ((b.len || b.e - b.s) - (a.len || a.e - a.s)));
        open.slice(SV_CAP).forEach((r) => { r.capped = true; });
        capped = open.length - SV_CAP;
      }
      rows.forEach((r) => {
        (by[r.chrom] = by[r.chrom] || []).push(r);
        if (r.type === 'BND' && r.chrom2 && r.pos2) { (mates[r.chrom2] = mates[r.chrom2] || []).push(r); }
      });
      // Long calls first, so a short one draws over a long one and is picked first.
      Object.keys(by).forEach((k) => by[k].sort((a, b) => (b.e - b.s) - (a.e - a.s)));
    },
    state() {
      st = stateOf(ctx, 'sv', shownN || rows.filter(shows).length);
      if (capped && st.state === 'ready') {
        st.cut = comma(capped) + (capped === 1 ? ' call' : ' calls') + ' not drawn (the page draws at most ' + comma(SV_CAP) + ')';
        st.note = (st.note ? st.note + '; ' : '') + st.cut;
      }
      return st;
    },
    frame(view) {
      marks = []; nuc = [];
      const a = straightness(view);
      if (a > 0.02) {
        const y0 = underY(view) + 26, hmax = clamp(view.H - y0 - 140, 34, 160), pad = view.bppS * 30;
        (by[view.ch.n] || []).forEach((r) => {
          if (!shows(r) || r.e < view.a - pad || r.s > view.b + pad) { return; }
          if (r.type === 'BND') {
            const x = view.x(r.s), right = (order[r.chrom2] === undefined ? 99 : order[r.chrom2]) >= (order[r.chrom] || 0);
            marks.push({ r, kind: 'edge', x, y0, pts: arcToEdge(view, x, y0, hmax, right), far: r.chrom2 + ':' + mbWords(r.pos2) });
            return;
          }
          const x0 = view.x(r.s), x1 = view.x(r.e);
          if (r.type === 'INS' || x1 - x0 < 2) { marks.push({ r, kind: 'tick', x: (x0 + x1) / 2, y0, L: clamp(3 + 2.2 * Math.log10(Math.max(r.len || 50, 50) / 50), 3, 12) }); return; }
          const g = arcOf(view, x0, x1, y0, hmax);
          marks.push({ r, kind: 'arc', x0, x1, y0, pts: g.pts, h: g.h });
        });
        (mates[view.ch.n] || []).forEach((r) => {
          const p2 = r.pos2 - 1;
          if (!shows(r) || p2 < view.a - pad || p2 > view.b + pad) { return; }
          const x = view.x(p2), right = (order[r.chrom] === undefined ? 99 : order[r.chrom]) >= (order[r.chrom2] || 0);
          marks.push({ r, kind: 'edge', x, y0, pts: arcToEdge(view, x, y0, hmax, right), far: r.chrom + ':' + mbWords(r.s + 1) });
        });
      }
      if (view.u < 0.5 && view.nucleus) {
        // Breakends between territories: an arc from one end to the other, bowed away from the centre.
        const c = centreOf(view);
        rows.forEach((r) => {
          if (r.type !== 'BND' || !r.chrom2 || !shows(r)) { return; }
          const p = ctx.place(r.chrom, r.s), q = ctx.place(r.chrom2, r.pos2 - 1);
          if (!p || !q) { return; }
          const mx = (p.x + q.x) / 2, my = (p.y + q.y) / 2, k = 0.55;
          const cx = mx + (mx - c.x) * k, cy = my + (my - c.y) * k, pts = [];
          for (let t = 0; t <= 1.0001; t += 1 / 24) { pts.push([(1 - t) * (1 - t) * p.x + 2 * t * (1 - t) * cx + t * t * q.x, (1 - t) * (1 - t) * p.y + 2 * t * (1 - t) * cy + t * t * q.y]); }
          nuc.push({ r, pts, a: Math.min(p.alpha, q.alpha) });
        });
      }
      shownN = rows.filter(shows).length;
    },
    draw(pass) {
      const v = pass.view, sel = ctx.selected, a = straightness(v);
      if (pass.kind === 'gl') {
        const S = pass.shapes;
        nuc.forEach((m) => {
          const col = colour('BND'), on = sel && sel.id === 'sv:' + m.r.i, al = (1 - v.f) * Math.max(0.35, m.a);
          for (let i = 1; i < m.pts.length; i++) { S.seg(m.pts[i - 1][0], m.pts[i - 1][1], m.pts[i][0], m.pts[i][1], on ? 3 : 1.8, withA(col, 0.85 * al), { glow: 0.8 }); }
          S.disc(m.pts[0][0], m.pts[0][1], 3.2, withA(col, al), { glow: 1 });
          S.disc(m.pts[m.pts.length - 1][0], m.pts[m.pts.length - 1][1], 3.2, withA(col, al), { glow: 1 });
        });
        if (a < 0.02) { return; }
        marks.forEach((m) => {
          const r = m.r, col = colour(r.type), on = sel && sel.id === 'sv:' + r.i, cls = !!r.cls;
          if (m.kind === 'tick') {
            S.seg(m.x, m.y0, m.x, m.y0 + m.L, cls || on ? 2.2 : 1.3, withA(col, (cls || on ? 1 : 0.6) * a), { glow: cls || on ? 0.8 : 0.15 });
            if (r.type === 'INS') { S.disc(m.x, m.y0 + m.L + 1.5, 1.6, withA(col, 0.8 * a), { glow: 0.3 }); }
            return;
          }
          // Many calls in view: the deep ones step back; a few: each one draws full.
          const crowd = marks.length > 24, big = crowd && m.kind === 'arc' && m.h >= 110, w = on ? 3 : cls ? 2.6 : big ? 1.2 : 1.8;
          const al = (on || cls ? 1 : big ? 0.5 : 0.85) * a, glow = on || cls ? 0.9 : big ? 0.15 : 0.45;
          if (m.kind === 'arc' && m.x1 - m.x0 >= 6) {
            // Its extent along the fibre: a thin band in its colour on the fibre's lower edge.
            const b0 = Math.max(m.x0, -4), b1 = Math.min(m.x1, v.W + 4);
            S.rect(b0, v.ribbonY + v.fibreHalf - 1, b1 - b0, 3, withA(col, 0.55 * al), { radius: 1.5, glow: 0.4 });
          }
          for (let i = 1; i < m.pts.length; i++) { S.seg(m.pts[i - 1][0], m.pts[i - 1][1], m.pts[i][0], m.pts[i][1], w, withA(col, al), { glow }); }
          if (m.kind === 'arc') {
            if (m.x0 > -4) { S.disc(m.x0, m.y0, 2, withA(col, al), { glow }); }
            if (m.x1 < v.W + 4) { S.disc(m.x1, m.y0, 2, withA(col, al), { glow }); }
          } else {
            S.disc(m.x, m.y0, 2.4, withA(col, al), { glow: 0.8 });
            const end = m.pts[m.pts.length - 1];
            S.glyph(SHAPE.chevron, end[0] + (end[0] > v.W / 2 ? -4 : 4), end[1], 5, withA(col, al), { p0: end[0] > v.W / 2 ? 1 : -1, glow: 0.6 });
          }
          if (on) { for (let i = 1; i < m.pts.length; i++) { S.seg(m.pts[i - 1][0], m.pts[i - 1][1], m.pts[i][0], m.pts[i][1], 7, rgba(BRASS, 0.18), { glow: 0.6 }); } }
        });
        return;
      }
      if (a < 0.05 || !marks.length) { return; }
      // Words: a classified, picked or wide call names itself at its lowest point; a breakend names its mate.
      const g = pass.g;
      g.globalAlpha = a;
      g.textBaseline = 'middle';
      g.textAlign = 'center';
      // With few arcs in view, every arc wider than 50 px names itself too; classified and widest first.
      const few = marks.filter((m) => m.kind === 'arc').length <= 12;
      const span = (m) => (m.kind === 'arc' ? Math.min(m.x1, v.W) - Math.max(m.x0, 0) : 0);
      marks.slice().sort((p, q) => ((q.r.cls ? 1 : 0) - (p.r.cls ? 1 : 0)) || span(q) - span(p)).forEach((m) => {
        const r = m.r, on = sel && sel.id === 'sv:' + r.i;
        if (m.kind === 'edge') {
          const end = m.pts[m.pts.length - 1], right = end[0] > v.W / 2, t = (right ? '' : '‹ ') + 'joined to ' + m.far + (right ? ' ›' : '');
          g.font = '600 11px ' + ctx.fonts.sans;
          const w = g.measureText(t).width, x = right ? end[0] - 14 - w / 2 : end[0] + 14 + w / 2;
          const y = slot(v, x - w / 2, x + w / 2, [end[1] - 20, end[1] + 16]);
          if (y !== null) { label(g, t, x, y, PAL.BND); }
          return;
        }
        if (m.kind !== 'arc') { return; }
        const vis0 = Math.max(m.x0, 0), vis1 = Math.min(m.x1, v.W), wide = vis1 - vis0 > (few ? 40 : 150);
        if (!(r.cls || on || wide)) { return; }
        const inside = m.x0 < 0 && m.x1 > v.W;
        const t = inside ? 'Inside a ' + sizeWords(r.len || r.e - r.s) + ' ' + nameOf(r) + (r.zyg && ZYG[r.zyg] ? ', ' + ZYG[r.zyg] : '')
          : cap(nameOf(r)) + ' · ' + sizeWords(r.len || r.e - r.s) + (r.gene ? ' · ' + r.gene : '') + (r.cls ? ' · class ' + r.cls : '');
        g.font = (r.cls || on ? '600 ' : '') + '11px ' + ctx.fonts.sans;
        const w = g.measureText(t).width, x = clamp((vis0 + vis1) / 2, 8 + w / 2, v.W - 8 - w / 2);
        const yb = m.y0 + m.h + 12, y = slot(v, x - w / 2, x + w / 2, [yb, yb + 14, yb - 16]);
        if (y !== null) { label(g, t, x, y, on ? BRASS : PAL[r.type] || INK2); }
      });
      // The key: which colour is which type, under the arcs.
      const types = {};
      marks.forEach((m) => { types[m.r.type] = 1; });
      const keys = ['DEL', 'DUP', 'INV', 'INS', 'BND'].filter((k) => types[k]);
      if (keys.length && v.z > 0.35) {
        // Clear of the hint line and the gauge in the middle of the stage: the key keeps left of where the hint
        // starts, wraps onto more lines when it must, and its last line sits well above the hint.
        const hintEl = document.getElementById('xp-hint');
        const hintHalf = hintEl && hintEl.offsetWidth ? hintEl.offsetWidth / 2 : 380;
        const room = Math.max(240, v.W / 2 - hintHalf - 40);
        g.textAlign = 'left';
        g.font = '10.5px ' + ctx.fonts.sans;
        let lines = 1;
        {
          let lx = 18 + g.measureText('Structural variants:').width + 10;
          keys.forEach((k) => { const w = 18 + g.measureText(SV_NAME[k]).width; if (lx + w > 18 + room) { lx = 18; lines++; } lx += w + 14; });
        }
        let x = 18, y = v.H - 124 - (lines - 1) * 20;
        g.fillStyle = INK3;
        g.fillText('Structural variants:', x, y);
        x += g.measureText('Structural variants:').width + 10;
        keys.forEach((k) => {
          if (x + 18 + g.measureText(SV_NAME[k]).width > 18 + room) { x = 18; y += 20; }
          g.strokeStyle = PAL[k]; g.lineWidth = 2; g.lineCap = 'round';
          g.beginPath();
          if (k === 'INS') { g.moveTo(x + 5, y - 5); g.lineTo(x + 5, y + 4); } else { g.moveTo(x, y - 4); g.quadraticCurveTo(x + 7, y + 8, x + 14, y - 4); }
          g.stroke();
          g.fillStyle = INK2;
          g.fillText(SV_NAME[k], x + 18, y);
          x += 18 + g.measureText(SV_NAME[k]).width + 14;
        });
      }
      g.globalAlpha = 1;
    },
    pick(x, y, view) {
      let best = null, bd = 6;
      if (view.u < 0.5) {
        nuc.forEach((m) => { const d = distTo(m.pts, x, y); if (d < bd) { bd = d; best = m; } });
        return best ? hitOf(best.r) : null;
      }
      if (straightness(view) < 0.5) { return null; }
      marks.forEach((m) => {
        let d;
        if (m.kind === 'tick') { d = Math.abs(x - m.x) < 4 && y > m.y0 - 3 && y < m.y0 + m.L + 4 ? Math.abs(x - m.x) : 1e9; }
        else { d = distTo(m.pts, x, y); }
        if (m.r.cls) { d -= 2; }
        if (d < bd) { bd = d; best = m; }
      });
      return best ? hitOf(best.r) : null;
    },
    items(view) {
      // The text line counts every call in view; the list names the wide and the classified ones.
      if (view.u < 0.5) { return nuc.map((m) => { const h = hitOf(m.r); return { kind: 'sv', id: h.id, words: h.tip, place: h.place, hit: h }; }); }
      const vis = marks.filter((m) => (m.kind === 'tick' ? m.x > -5 && m.x < view.W + 5 : true));
      return vis.map((m) => { const h = hitOf(m.r); return { kind: 'sv', id: h.id, words: h.tip, place: h.place, hit: h, minor: !(m.r.cls || (m.kind === 'arc' && m.x1 - m.x0 > 40)) }; });
    },
    search(q) {
      const Q = q.toUpperCase();
      if (Q.length < 2) { return []; }
      return rows.filter((r) => shows(r) && r.gene && r.gene.toUpperCase().indexOf(Q) === 0)
        .sort((a, b) => (b.cls ? 1 : 0) - (a.cls ? 1 : 0) || (b.e - b.s) - (a.e - a.s)).slice(0, 2)
        .map((r) => { const h = hitOf(r); return { kind: 'sv', words: r.gene + ' · ' + titleOf(r).toLowerCase() + (r.cls ? ' (class ' + r.cls + ')' : ''), place: h.place, hit: h }; });
    },
  };
}
// A breakend's arc from its place under the fibre out to the screen's edge, towards its mate.
function arcToEdge(v, x, y0, hmax, right) {
  const ex = right ? v.W - 10 : 10, ey = y0 + hmax * 0.55, cx = x, cy = ey, pts = [];
  for (let t = 0; t <= 1.0001; t += 1 / 20) { pts.push([(1 - t) * (1 - t) * x + 2 * t * (1 - t) * cx + t * t * ex, (1 - t) * (1 - t) * y0 + 2 * t * (1 - t) * cy + t * t * ey]); }
  return pts;
}
// The nucleus's centre and radius on screen (the envelope's), from the scene's camera on the view.
export function centreOf(v) {
  const m = v.nucleus && v.nucleus.vp;
  if (!m) { return { x: v.W / 2, y: v.H * 0.47, r: Math.min(v.W, v.H) * 0.3 }; }
  const w = m[15];
  return { x: (m[12] / w * 0.5 + 0.5) * v.W, y: (0.5 - m[13] / w * 0.5) * v.H, r: 1.02 * v.nucleus.projScale / w };
}

// --- repeat loci (explore.json `str`) ---------------------------------------------------------------------------
function repeatsLayer() {
  let ctx = null, rows = [], marks = [];
  function hitOf(r) {
    return { layer: 'repeats', kind: 'repeat', id: r.id, tip: (r.gene ? r.gene + ' · ' : '') + r.motif + ' repeat · reference ' + r.refUnits + ' units · this person ' + r.units.join(' / ') +
        (r.status ? ' · ' + r.status : ''),
      place: { chrom: r.chrom, s: r.s, e: r.e, pad: (r.e - r.s) > 0 ? 60 / (r.e - r.s) : 3 } };
  }
  function shows(r) { return ctx.veil.tagOpen(r.veil); }
  return {
    name: 'repeats', label: 'Repeat loci', noun: ['repeat locus', 'repeat loci'],
    // explore.json's `str` columns (step 09b): locus, gene, chrom, s, e (0-based, the reference's units),
    // unit, ref, a1, a2 (the person's two sizes; a2 null on a single X or Y), normal_max, path_min, status,
    // veil. A locus PharmCAT also called (UGT1A1's TA repeat is *28) carries that call in its words.
    init(c) {
      ctx = c;
      const E = c.doc.explore;
      if (!E || !E.str || !E.str.locus) { return; }
      const T = E.str, P = E.pgx || {}, pgx = {};
      (P.gene || []).forEach((g, i) => { pgx[g] = { diplotype: P.diplotype[i], phenotype: P.phenotype[i], veil: tagOf(E, (P.veil || [])[i]) }; });
      rows = T.locus.map((locus, i) => {
        const units = [T.a1[i], T.a2[i]].filter((u) => u !== null && u !== undefined);
        const call = pgx[locus];
        return { id: 'str-' + locus, locus, chrom: T.chrom[i], s: T.s[i], e: T.e[i], motif: String(T.unit[i] || '').toUpperCase(),
          refUnits: T.ref[i], units, gene: locus, status: T.status[i], normalMax: T.normal_max[i], pathMin: T.path_min[i],
          title: String(T.unit[i] || '').toUpperCase() + ' repeat' + (call && c.veil.tagOpen(call.veil) ? ' · ' + call.diplotype + ', ' + String(call.phenotype).toLowerCase() : ''),
          veil: tagOf(E, T.veil[i]) };
      }).filter((r) => r.motif && r.refUnits && r.units.length);
    },
    state() { return stateOf(ctx, 'str', rows.filter(shows).length); },
    frame(view) {
      marks = [];
      if (view.u < 0.5) { return; }
      rows.forEach((r) => {
        if (r.chrom !== view.ch.n || r.e < view.a || r.s > view.b || !shows(r)) { return; }
        marks.push({ r, x: view.x((r.s + r.e) / 2) });
      });
    },
    draw(pass) {
      const v = pass.view;
      if (!marks.length || v.wHelix > 0.6) { return; }
      const y = underY(v) + 12;
      if (pass.kind === 'gl') {
        marks.forEach(({ r, x }) => {
          const x0 = v.x(r.s), x1 = v.x(r.e);
          pass.shapes.rect(Math.min(x0, x - 1.5), v.ribbonY - v.fibreHalf - 3, Math.max(3, x1 - x0), 2 * v.fibreHalf + 6, rgba(BRASS, 0.3), { radius: 3, glow: 0.7 });
          pass.shapes.glyph(SHAPE.diamond, x, y, 4.5, rgba(BRASS), { glow: 0.8 });
        });
        return;
      }
      const g = pass.g;
      g.font = '600 11px ' + ctx.fonts.sans;
      g.textAlign = 'center';
      g.textBaseline = 'middle';
      marks.forEach(({ r, x }) => {
        const t = (r.gene ? r.gene + ' ' : '') + '(' + r.motif + ')n', w = g.measureText(t).width;
        const yy = slot(v, x - w / 2, x + w / 2, [y + 28, y + 42]);
        if (yy !== null) { label(g, t, x, yy, BRASS); }
      });
    },
    pick(x, y, view) {
      const yy = underY(view) + 12;
      const m = marks.find((q) => Math.hypot(q.x - x, yy - y) < 10);
      return m ? hitOf(m.r) : null;
    },
    items() { return marks.map(({ r }) => ({ kind: 'repeat', id: r.id, words: (r.gene ? r.gene + ' ' : '') + r.motif + ' repeat', place: hitOf(r).place, hit: hitOf(r) })); },
    search(q) {
      const Q = q.toUpperCase();
      return rows.filter((r) => shows(r) && ((r.gene && r.gene.toUpperCase().indexOf(Q) === 0) || (Q.length >= 3 && (r.title.toUpperCase().indexOf(Q) >= 0 || 'REPEAT'.indexOf(Q) === 0))))
        .slice(0, 3).map((r) => ({ kind: 'repeat', words: (r.gene ? r.gene + ' · ' : '') + (r.title || r.motif + ' repeat'), place: hitOf(r).place, hit: hitOf(r) }));
    },
    alleles(chrom, a, b) {
      return rows.filter((r) => r.chrom === chrom && r.e > a && r.s < b && shows(r)).map((r) => {
        const same = r.units.length > 1 && r.units.every((u) => u === r.units[0]);
        const copies = r.units.length === 1 ? [{ label: 'One copy', units: r.units[0] }] : same ? [{ label: 'Both copies', units: r.units[0] }]
          : r.units.map((u, i) => ({ label: 'Copy ' + (i + 1), units: u }));
        return { id: r.id, s: r.s, e: r.e, kind: 'repeat', motif: r.motif, refUnits: r.refUnits, copies,
          label: (r.gene ? r.gene + ' · ' : '') + (r.title || r.motif + ' repeat'),
          summary: 'Reference: ' + r.motif + ' × ' + r.refUnits + ' · this person: ' + (r.units.length === 1 ? r.motif + ' × ' + r.units[0] + ' on the one copy'
            : same ? r.motif + ' × ' + r.units[0] + ' on both copies' : r.units.map((u) => r.motif + ' × ' + u).join(' and ')) };
      });
    },
  };
}

// --- pharmacogenes (explore.json `pgx`, step 27) --------------------------------------------------------------
// Each placed pharmacogene glows: a beacon on its territory in the nucleus, a halo round the fibre over its span
// (and its promoter repeat, when the call is read from one) on the chromosome. A gene whose call is not the
// usual one glows brighter and pulses. The card gives the diplotype, the phenotype and the drugs CPIC has a
// recommendation for with this call, and what the gene does, in plain words.
const PGX_ROLE = {
  UGT1A1: 'makes the liver enzyme that joins bilirubin, and some drugs, to glucuronic acid so the body can clear them',
  CYP2D6: 'makes a liver enzyme that handles about a fifth of common drugs, among them codeine, tramadol, tamoxifen and many antidepressants',
  CYP2C19: 'makes a liver enzyme that activates clopidogrel and breaks down many antidepressants and the stomach-acid drugs called PPIs',
  CYP2C9: 'makes a liver enzyme that breaks down warfarin, phenytoin and many anti-inflammatory painkillers',
  CYP3A5: 'makes a liver enzyme that breaks down tacrolimus, a drug given after transplants',
  CYP3A4: 'makes the liver enzyme that handles more drugs than any other',
  CYP2B6: 'makes a liver enzyme that breaks down efavirenz and some other drugs',
  CYP4F2: 'makes an enzyme in the vitamin K cycle, so it nudges the warfarin dose',
  VKORC1: 'makes the enzyme warfarin blocks; how much of it is made sets how much warfarin is needed',
  TPMT: 'makes an enzyme that breaks down the thiopurines (azathioprine, mercaptopurine)',
  NUDT15: 'makes an enzyme that breaks down the thiopurines (azathioprine, mercaptopurine)',
  DPYD: 'makes the enzyme that breaks down fluorouracil and capecitabine, two cancer drugs',
  SLCO1B1: 'makes the carrier that takes statins into the liver',
  ABCG2: 'makes a pump that moves rosuvastatin and uric acid out of cells',
  'HLA-A': 'is an immune-system gene: some of its types raise the risk of a severe reaction to certain drugs, such as carbamazepine',
  'HLA-B': 'is an immune-system gene: some of its types raise the risk of a severe reaction to certain drugs, such as abacavir, allopurinol or carbamazepine',
  G6PD: 'makes an enzyme that protects red blood cells; low activity makes some drugs, such as rasburicase, risky',
  NAT2: 'makes an enzyme that breaks down isoniazid, hydralazine and some other drugs',
  IFNL3: 'affects how hepatitis C responds to interferon treatment',
  RYR1: 'makes a calcium channel in muscle; some changes cause malignant hyperthermia with certain anaesthetics',
  CACNA1S: 'makes a calcium channel in muscle; some changes cause malignant hyperthermia with certain anaesthetics',
  CFTR: 'is the cystic fibrosis gene; ivacaftor works only for some of its changes',
  'MT-RNR1': 'is a mitochondrial gene; some of its changes raise the risk of hearing loss from aminoglycoside antibiotics',
};
export function pgxRows(ctx) {
  const E = ctx.doc.explore;
  if (!E || !E.pgx || !E.pgx.gene) { return []; }
  return rowsOf(E.pgx).map((r) => ({ gene: r.gene, chrom: r.chrom, s: r.s, e: r.e, diplotype: r.diplotype || '', phenotype: r.phenotype || '',
    status: r.status || '', drugs: r.drugs || [], veil: tagOf(E, r.veil), placed: !!r.chrom && r.s !== null && r.s !== undefined }));
}
export function pgxCard(ctx, r) {
  const f = findingFor(ctx, (q) => q.gene === r.gene && /^pgx-/.test(q.id)) || findingFor(ctx, (q) => q.gene === r.gene);
  const E = ctx.doc.explore, str = E && E.str && E.str.locus ? rowsOf(E.str).find((q) => q.locus === r.gene && ctx.veil.tagOpen(tagOf(E, q.veil))) : null;
  const more = [], role = PGX_ROLE[r.gene];
  const odd = r.status === 'non-normal' || r.status === 'ambiguous';
  let phrase = 'Step 27 (PharmCAT, with CPIC’s tables) calls ' + r.gene + ' ' + r.diplotype + (r.phenotype ? ': ' + r.phenotype.toLowerCase() : '') + '.';
  if (role) { phrase += ' ' + r.gene + ' ' + role + '.'; }
  if (r.gene === 'UGT1A1' && str && String(str.unit).toUpperCase() === 'TA') {
    const u = [str.a1, str.a2].filter((x) => x !== null && x !== undefined);
    const same = u.length === 2 && u[0] === u[1];
    more.push('Its promoter, just before the gene, has a TA repeat. The reference has (TA)' + str.ref + '; this person has ' +
      (same ? '(TA)' + u[0] + ' on both copies' : u.map((x) => '(TA)' + x).join(' and ')) + '.' +
      (same && u[0] === 7 ? ' Seven TA units is the *28 allele, so both copies carry *28: less of the enzyme is made.' : ''));
  }
  if (r.drugs && r.drugs.length) { more.push('CPIC has a recommendation for this call for: ' + r.drugs.join(', ') + '. What it says is on the person’s page; only a prescriber acts on it.'); }
  else if (odd) { more.push('No drug has a CPIC recommendation for this exact call.'); }
  if (r.gene === 'UGT1A1' && /poor/i.test(r.phenotype)) {
    more.push('UGT1A1 also clears SN-38, the active form of irinotecan, a cancer drug. Irinotecan’s labels and other guidelines (not CPIC’s) discuss *28/*28.');
    more.push(r.diplotype.replace(/\s/g, '') === '*28/*28'
      ? '*28/*28 is the genotype most often found in Gilbert syndrome: a common, usually harmless, lifelong mild rise in bilirubin that can show as a slight yellowing of the eyes during fasting, illness or stress. The genotype alone does not mean a person has it.'
      : 'Poor UGT1A1 function is the usual cause of Gilbert syndrome: a common, usually harmless, mild rise in bilirubin. The genotype alone does not mean a person has it.');
  }
  more.push('Research software: this is what the pipeline concluded, not medical advice.');
  return { level: f ? f.level : odd ? 'medicine' : 'info', kicker: 'Pharmacogene', swatch: PAL.pgx,
    title: r.gene + ' · ' + r.diplotype, gene: r.gene,
    where: r.placed ? r.chrom + ':' + comma(r.s + 1) + '–' + comma(r.e) : 'not on the installed gene map',
    change: r.diplotype + (r.phenotype ? ' · ' + r.phenotype : ''), phrase: phrase + ' ' + more.join(' '), href: f ? f.href : '',
    more, drugs: r.drugs, facts: [['Diplotype', r.diplotype], ['Phenotype', r.phenotype || 'none given'], ['Call', r.status || 'not given'],
      ['CPIC drugs', r.drugs && r.drugs.length ? r.drugs.join(', ') : 'none for this call']].concat(str && r.gene === 'UGT1A1' ? [['Promoter repeat', 'reference (TA)' + str.ref + ' · this person ' + [str.a1, str.a2].filter((x) => x !== null && x !== undefined).map((x) => '(TA)' + x).join(' / ')]] : []) };
}
function pgxLayer() {
  let ctx = null, rows = [], marks = [], str = {};
  function shows(r) { return ctx.veil.tagOpen(r.veil); }
  function odd(r) { return r.status === 'non-normal' || r.status === 'ambiguous'; }
  function hitOf(r) {
    return { layer: 'pgx', kind: 'pgx', id: 'pgx:' + r.gene, row: r, card: pgxCard(ctx, r),
      tip: r.gene + ' · ' + r.diplotype + (r.phenotype ? ' · ' + r.phenotype : '') + (r.drugs.length ? ' · ' + r.drugs.length + ' CPIC drug' + (r.drugs.length === 1 ? '' : 's') : ''),
      place: r.placed && r.chrom !== 'chrM' ? { chrom: r.chrom, s: span(r)[0], e: span(r)[1], pad: 1.4 } : { nucleus: true } };
  }
  // The gene's span, with its promoter repeat when the call is read from one (UGT1A1's TA repeat).
  function span(r) {
    const q = str[r.gene];
    return q && q.chrom === r.chrom ? [Math.min(r.s, q.s), Math.max(r.e, q.e)] : [r.s, r.e];
  }
  return {
    name: 'pgx', label: 'Pharmacogenes', noun: ['pharmacogene', 'pharmacogenes'],
    init(c) {
      ctx = c;
      rows = pgxRows(c);
      const E = c.doc.explore;
      if (E && E.str && E.str.locus) { rowsOf(E.str).forEach((q) => { if (c.veil.tagOpen(tagOf(E, q.veil))) { str[q.locus] = q; } }); }
    },
    state() {
      const s = stateOf(ctx, 'pgx', rows.filter(shows).length);
      const off = rows.filter((r) => shows(r) && !r.placed).length;
      if (s.state === 'ready' && off) { s.note = off + (off === 1 ? ' gene has' : ' genes have') + ' no place on the installed gene map: search finds ' + (off === 1 ? 'it' : 'them') + ' by name'; }
      return s;
    },
    frame(view) {
      marks = [];
      rows.forEach((r) => {
        if (!r.placed || r.chrom === 'chrM' || !shows(r)) { return; }
        const [s, e] = span(r);
        if (view.u >= 0.5) {
          if (r.chrom !== view.ch.n || e < view.a - view.bppS * 30 || s > view.b + view.bppS * 30) { return; }
          marks.push({ r, x0: view.x(s), x1: view.x(e), straight: true });
        } else {
          const p = ctx.place(r.chrom, (s + e) / 2);
          if (p) { marks.push({ r, p }); }
        }
      });
    },
    draw(pass) {
      const v = pass.view, sel = ctx.selected, col = rgba(PAL.pgx), pulse = v.reduced ? 0.5 : 0.5 + 0.5 * Math.sin(v.t * 2.4);
      if (pass.kind === 'gl') {
        const S = pass.shapes;
        marks.forEach((m) => {
          const r = m.r, hot = odd(r), on = sel && sel.id === 'pgx:' + r.gene;
          if (!m.straight) {
            // A beacon on the territory: a bright core and a ring; the unusual calls pulse outwards.
            const a = (1 - v.f) * Math.max(0.3, m.p.alpha), x = m.p.x, y = m.p.y;
            if (hot) {
              halo(S, x, y, 9, col, a, 0.9);
              S.disc(x, y, 9 + 9 * pulse, withA(col, 0.5 * (1 - pulse) * a), { p0: 1.4, glow: 0.8 });
              S.disc(x, y, 3.4, withA(col, a), { glow: 1 });
              S.disc(x, y, 7, withA(col, 0.85 * a), { p0: 1.3, glow: 0.7 });
            } else {
              S.disc(x, y, 2.4, withA(col, 0.6 * a), { glow: 0.5 });
              S.disc(x, y, 5, withA(col, 0.35 * a), { p0: 1, glow: 0.3 });
            }
            if (on) { S.disc(x, y, 14, rgba(BRASS, a), { p0: 1.6, glow: 0.8 }); }
            return;
          }
          // On the fibre: a halo round the gene, wide or narrow; brighter for an unusual call.
          const a = straightness(v) * (hot ? 1 : 0.6), R = v.fibreHalf + 9, w = m.x1 - m.x0, xm = (m.x0 + m.x1) / 2;
          if (w < 2 * R) {
            halo(S, xm, v.ribbonY, R + 2, col, a * (hot ? 0.8 + 0.4 * pulse : 0.8), 0.9);
            S.disc(xm, v.ribbonY, R + 1, withA(col, 0.55 * a), { p0: 1.4, glow: 0.8 });
          } else {
            const x0 = Math.max(m.x0, -2 * R), x1 = Math.min(m.x1, v.W + 2 * R);
            S.rect(x0 - 4, v.ribbonY - R - 4, x1 - x0 + 8, 2 * R + 8, withA(col, 0.05 * a), { radius: R + 4, glow: 0.6 });
            S.rect(x0, v.ribbonY - R, x1 - x0, 2 * R, withA(col, 0.09 * a), { radius: R, glow: 0.8 });
            S.rect(x0, v.ribbonY - R, x1 - x0, 1.4, withA(col, 0.7 * a), { radius: 0.7, glow: 0.8 });
            S.rect(x0, v.ribbonY + R - 1.4, x1 - x0, 1.4, withA(col, 0.7 * a), { radius: 0.7, glow: 0.8 });
          }
          if (on) { S.disc(xm, v.ribbonY, R + 6, rgba(BRASS), { p0: 1.6, glow: 0.8 }); }
        });
        return;
      }
      // Words: the unusual calls name themselves; in the nucleus beside the beacon, on the fibre under it.
      const g = pass.g;
      g.textBaseline = 'middle';
      marks.forEach((m) => {
        const r = m.r, on = sel && sel.id === 'pgx:' + r.gene;
        if (!odd(r) && !on) { return; }
        const t = r.gene + ' ' + r.diplotype, sub = r.phenotype ? r.phenotype.toLowerCase() : '';
        if (!m.straight) {
          const a = (1 - smooth(0.1, 0.5, v.f)) * Math.max(0.35, m.p.alpha);
          if (a < 0.05) { return; }
          g.globalAlpha = a;
          g.textAlign = 'left';
          g.font = '600 11.5px ' + ctx.fonts.sans;
          label(g, t, m.p.x + 13, m.p.y - 5, PAL.pgx);
          g.font = '10.5px ' + ctx.fonts.sans;
          label(g, sub, m.p.x + 13, m.p.y + 9, INK2);
          g.globalAlpha = 1;
          return;
        }
        const a = straightness(v);
        if (a < 0.05 || v.wHelix > 0.6) { return; }
        g.globalAlpha = a;
        g.textAlign = 'center';
        const words = t + (sub ? ' · ' + sub : '');
        g.font = '600 11px ' + ctx.fonts.sans;
        const w = g.measureText(words).width, x = clamp((Math.max(m.x0, 0) + Math.min(m.x1, v.W)) / 2, w / 2 + 8, v.W - w / 2 - 8);
        const y0 = underY(v) + 26, y = slot(v, x - w / 2, x + w / 2, [y0 + 14, y0 + 28, y0 + 42]);
        if (y !== null) { label(g, words, x, y, PAL.pgx); }
        g.globalAlpha = 1;
      });
    },
    pick(x, y, view) {
      let best = null, bd = 12;
      marks.forEach((m) => {
        let d;
        if (m.straight) {
          const R = view.fibreHalf + 9, xm = (m.x0 + m.x1) / 2;
          d = m.x1 - m.x0 < 2 * R ? Math.abs(Math.hypot(x - xm, y - view.ribbonY) - R) : (x >= m.x0 && x <= m.x1 ? Math.abs(Math.abs(y - view.ribbonY) - R) : 1e9);
        } else { d = Math.hypot(x - m.p.x, y - m.p.y) - (odd(m.r) ? 4 : 0); }
        if (d < bd) { bd = d; best = m; }
      });
      return best ? hitOf(best.r) : null;
    },
    items(view) {
      return marks.filter((m) => !m.straight || (m.x1 > 0 && m.x0 < view.W)).map((m) => { const h = hitOf(m.r); return { kind: 'pgx', id: h.id, words: h.tip, place: h.place, hit: h }; });
    },
    search(q) {
      const Q = q.toUpperCase();
      return rows.filter((r) => shows(r) && (r.gene.toUpperCase().indexOf(Q) === 0 || (Q.length >= 4 && r.drugs.some((d) => d.toUpperCase().indexOf(Q) === 0))))
        .slice(0, 3).map((r) => { const h = hitOf(r); return { kind: 'pgx', words: r.gene + ' · ' + r.diplotype + (r.phenotype ? ', ' + r.phenotype.toLowerCase() : '') + ' (pharmacogene)', place: h.place, hit: h }; });
    },
  };
}

// --- ancestry (explore.json `ancestry` and `paint`, steps 26b and 25) -----------------------------------------
// The global shares are a legend beside the nucleus: a stacked bar of the continental groups with each one's
// share and bootstrap range, the leading regions, and step 25's placement. Where step 26b painted the genome
// (`paint`), each copy's stretches are two thin lanes over the fibre in their group's colour; without it the
// legend says the genome is not painted. Nothing is guessed or recomputed. ctx.ancestry.set(false) hides it.
function ancestryLayer() {
  let ctx = null, shares = [], regions = [], placement = null, paint = [], on = true, pst = null, ast = null, lanes = [];
  function colourOf(code) { return GROUP[code] || GROUP[REGION_OF[code]] || '#9a968c'; }
  function pct(x) { return x === null || x === undefined ? '' : (x * 100 >= 10 ? Math.round(x * 100) : (x * 100).toFixed(1)) + '%'; }
  return {
    name: 'ancestry', label: 'Ancestry', noun: ['ancestry stretch', 'ancestry stretches'],
    init(c) {
      ctx = c;
      const E = c.doc.explore;
      if (E && E.ancestry && E.ancestry.shares) {
        const all = rowsOf(E.ancestry.shares).filter((r) => typeof r.fraction === 'number');
        shares = all.filter((r) => r.level === 'continent').sort((a, b) => b.fraction - a.fraction);
        regions = all.filter((r) => r.level === 'region').sort((a, b) => b.fraction - a.fraction);
        placement = E.ancestry.placement && E.ancestry.placement.population ? E.ancestry.placement : null;
      }
      if (E && E.paint && E.paint.chrom) { paint = rowsOf(E.paint); }
      c.ancestry = { set(v) { on = !!v; c.redraw(); return on; }, on() { return on; }, shares: () => shares.slice(), regions: () => regions.slice(), placement: () => placement, painted: () => paint.length > 0 };
    },
    state() {
      ast = stateOf(ctx, 'ancestry', shares.length);
      pst = stateOf(ctx, 'paint', paint.length);
      const s = Object.assign({}, ast);
      if (s.state === 'ready') {
        s.note = (shares.length ? shares.slice(0, 2).map((r) => r.group.replace(/\s*\(.*\)/, '') + ' ' + pct(r.fraction)).join(', ') : 'no share written') +
          (pst.state === 'ready' && paint.length ? '; painted along the chromosomes' : '; not painted along the chromosomes: ' + (pst.note || 'no painting'));
        s.count = paint.length;
      }
      return s;
    },
    frame(view) {
      lanes = [];
      if (!on || !paint.length || view.u < 0.5) { return; }
      paint.forEach((r) => {
        if (r.chrom !== view.ch.n || r.e < view.a || r.s > view.b) { return; }
        lanes.push({ r, x0: view.x(r.s), x1: view.x(r.e) });
      });
    },
    draw(pass) {
      const v = pass.view;
      if (!on) { return; }
      if (pass.kind === 'gl') {
        const a = straightness(v);
        if (!lanes.length || a < 0.05) { return; }
        lanes.forEach(({ r, x0, x1 }) => {
          const y = v.ribbonY - v.fibreHalf - (Number(r.hap) === 2 ? 9 : 14);
          pass.shapes.rect(Math.max(x0, -4), y, Math.max(1, Math.min(x1, v.W + 4) - Math.max(x0, -4)), 3, withA(rgba(colourOf(r.code)), 0.85 * a), { radius: 1.5, glow: 0.3 });
        });
        return;
      }
      // The legend, beside the nucleus while there is room on its left.
      const a = 1 - smooth(0.04, 0.35, v.f);
      if (a < 0.03 || (!shares.length && !ast)) { return; }
      const c = centreOf(v), room = c.x - c.r - 24;
      if (room < 230) { return; }
      const g = pass.g, x = 28, w = Math.min(280, room - 40);
      let y = Math.max(40, c.y - c.r * 0.72);
      g.globalAlpha = a;
      g.textAlign = 'left';
      g.textBaseline = 'alphabetic';
      g.font = '600 10px ' + ctx.fonts.sans;
      g.fillStyle = BRASS;
      g.fillText('ANCESTRY', x, y);
      y += 18;
      if (!shares.length) {
        g.font = '12px ' + ctx.fonts.sans;
        g.fillStyle = INK2;
        wrap(g, 'Not available: ' + ((ast && ast.note) || 'step 26b wrote no ancestry shares for this run') + '.', x, y, w, 16);
        g.globalAlpha = 1;
        return;
      }
      // The stacked bar.
      let bx = x;
      shares.forEach((r) => {
        const bw = Math.max(0, r.fraction * w);
        g.fillStyle = colourOf(r.code);
        g.fillRect(bx, y, Math.max(bw - (bw > 2 ? 1 : 0), 0), 8);
        bx += bw;
      });
      y += 26;
      g.font = '12px ' + ctx.fonts.sans;
      shares.filter((r) => r.fraction >= 0.005).slice(0, 4).forEach((r) => {
        g.fillStyle = colourOf(r.code);
        g.fillRect(x, y - 8, 8, 8);
        g.fillStyle = INK;
        g.fillText(r.group.replace(/\s*\(.*\)/, ''), x + 14, y);
        const p = pct(r.fraction) + (typeof r.low === 'number' && typeof r.high === 'number' ? '  ' + pct(r.low) + '–' + pct(r.high) : '');
        g.textAlign = 'right';
        g.fillStyle = INK2;
        g.fillText(p, x + w, y);
        g.textAlign = 'left';
        y += 18;
      });
      if (regions.length) {
        y += 6;
        g.font = '600 10px ' + ctx.fonts.sans;
        g.fillStyle = INK3;
        g.fillText('LEADING REGIONS', x, y);
        y += 16;
        g.font = '12px ' + ctx.fonts.sans;
        regions.slice(0, 3).forEach((r) => {
          g.fillStyle = colourOf(r.code);
          g.fillRect(x, y - 8, 8, 8);
          g.fillStyle = INK2;
          g.fillText(r.group, x + 14, y);
          g.textAlign = 'right';
          g.fillText(pct(r.fraction), x + w, y);
          g.textAlign = 'left';
          y += 17;
        });
      }
      y += 8;
      g.font = '11px ' + ctx.fonts.sans;
      g.fillStyle = INK3;
      if (placement) {
        y = wrap(g, 'Placed nearest ' + placement.population + (placement.second_population ? ', then ' + placement.second_population : '') + ' on the ' + String(placement.panel || 'reference').replace(/_/g, ' ') + ' panel (step 25).', x, y, w, 15) + 4;
      }
      wrap(g, paint.length ? 'Painted along the chromosomes: zoom into one to see each copy’s stretches.'
        : 'Not painted along the chromosomes: ' + ((pst && pst.note) || 'step 26b has not painted this genome') + '.', x, y, w, 15);
      g.globalAlpha = 1;
    },
    pick(x, y, view) {
      if (!lanes.length || straightness(view) < 0.5) { return null; }
      const m = lanes.find((l) => x >= l.x0 && x <= l.x1 && Math.abs(y - (view.ribbonY - view.fibreHalf - (Number(l.r.hap) === 2 ? 7.5 : 12.5))) < 3);
      return m ? { layer: 'ancestry', kind: 'paint', id: 'paint:' + m.r.chrom + ':' + m.r.s + ':' + m.r.hap,
        tip: 'Copy ' + m.r.hap + ' · ' + m.r.code + ' · ' + sizeWords(m.r.e - m.r.s), place: { chrom: m.r.chrom, s: m.r.s, e: m.r.e, pad: 1.1 } } : null;
    },
    items() { return lanes.map((l) => ({ kind: 'paint', id: 'paint:' + l.r.chrom + ':' + l.r.s + ':' + l.r.hap, words: 'Copy ' + l.r.hap + ', ' + l.r.code + ', ' + sizeWords(l.r.e - l.r.s), place: { chrom: l.r.chrom, s: l.r.s, e: l.r.e, pad: 1.1 } })); },
  };
}
// Words wrapped to a width; returns the y under the last line.
export function wrap(g, text, x, y, w, lh) {
  const words = String(text).split(/\s+/);
  let line = '';
  words.forEach((wd) => {
    const t = line ? line + ' ' + wd : wd;
    if (g.measureText(t).width > w && line) { g.fillText(line, x, y); y += lh; line = wd; } else { line = t; }
  });
  if (line) { g.fillText(line, x, y); y += lh; }
  return y;
}

// createLayers(): the built-in layers, in drawing order (the last draws on top and is picked first). The
// shared stretches paint under everything; the mitochondrial ring's close-up covers everything.
export function createLayers() {
  const mito = createMito();
  return [shareLayer(), rohLayer(), svLayer(), repeatsLayer(), pgxLayer(), ancestryLayer(), mito.haplo, findingsLayer(), mito.ring];
}
