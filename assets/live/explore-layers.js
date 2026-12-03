// explore-layers.js: the layers of the 3D explorer that draw a person's own data over the genome: the
// findings (map.json), the runs of homozygosity (map.json) and the repeat loci (explore.json). Each layer is a
// plain object with the hooks explore-main.js documents at its top (init, state, frame, draw, pick, items,
// search, alleles). Every mark passes the page's veil first: a closed result has no mark, no search hit, no
// card and no allele panel.
//
// First version (lane E). The repeat-loci reader follows the stub explore.json the engine was built against
// (per[person].repeats: id, chrom, s, e, motif, ref_units, units [per copy], gene, title, veil): align it with
// rust/crates/og-explore/README.md once that schema lands.
'use strict';
import { rgba, lerp, SHAPE } from './explore-gl.js';

const INK = '#f0efec', INK2 = '#c3c2b7', INK3 = '#8f8d86', BRASS = '#c8ab78';
const GLYPH = { act: SHAPE.diamond, medicine: SHAPE.pill, review: SHAPE.tri, carrier: SHAPE.rings };
function comma(n) { return String(Math.round(n)).replace(/\B(?=(\d{3})+(?!\d))/g, ','); }
function mbWords(bp) { return (bp / 1e6).toFixed(1) + ' Mb'; }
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
      return lay ? { state: lay.state, note: lay.note || '', count: shown.length } : { state: 'missing', note: 'not in this map' };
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
        const t = r.gene || r.title, x = p.x + 16;
        g.font = '600 12px ' + ctx.fonts.sans;
        const w = g.measureText(t).width;
        if (used.some((u) => Math.abs(u[1] - y) < 14 && !(x + w < u[0] || x > u[2]))) { return; }
        used.push([x, y, x + w]);
        g.lineWidth = 3; g.strokeStyle = 'rgba(14,15,16,.85)';
        g.strokeText(t, x, y); g.fillStyle = on ? BRASS : INK; g.fillText(t, x, y);
        g.font = '10.5px ' + ctx.fonts.sans;
        g.fillStyle = INK3;
        g.fillText(ctx.LEVEL_WORDS[r.level] || r.level, x, y + 14);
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
function withA(c, a) { return [c[0], c[1], c[2], c[3] * a]; }

// --- runs of homozygosity: a lane under the rod ----------------------------------------------------------------
function rohLayer() {
  let ctx = null, M = null, bars = [];
  return {
    name: 'roh', label: 'Runs of homozygosity', noun: ['run of homozygosity', 'runs of homozygosity'],
    init(c) { ctx = c; M = c.doc.map; },
    state() {
      const lay = M && M.layers.roh;
      return lay ? { state: lay.state, note: lay.note || '', count: bars.length } : { state: 'missing', note: 'not in this map' };
    },
    frame(view) {
      bars = [];
      const r = M.roh[view.ch.n];
      if (!r || view.ribbonAlpha < 0.05) { return; }
      const y = view.ribbonY + view.fibreHalf + 32;
      for (let i = ctx.first(r, view.a); i < r.n && r.s[i] < view.b; i++) {
        if (r.e[i] <= view.a) { continue; }
        bars.push({ i, s: r.s[i], e: r.e[i], long: r.o.long[i], art: M.art[r.o.art[i]] || '', x0: view.x(r.s[i]), x1: view.x(r.e[i]), y });
      }
    },
    draw(pass) {
      const v = pass.view, a = v.ribbonAlpha;
      if (!bars.length || a < 0.05) { return; }
      if (pass.kind === 'gl') {
        bars.forEach((b) => {
          const x0 = Math.max(b.x0, -10), w = Math.max(1.5, Math.min(b.x1, v.W + 10) - x0);
          if (b.long) { pass.shapes.rect(x0, b.y - 3, w, 6, rgba(INK2, 0.85 * a), { radius: 3, glow: 0.12 }); }
          else if (b.art) { pass.shapes.rect(x0, b.y - 3, w, 6, rgba(INK3, 0.45 * a), { radius: 3, p1: 1 }); }
          else { pass.shapes.rect(x0, b.y - 0.75, w, 1.5, rgba(INK2, 0.38 * a)); }
        });
        return;
      }
      const g = pass.g;
      g.font = '11px ' + ctx.fonts.sans;
      g.textAlign = 'left';
      g.textBaseline = 'middle';
      g.globalAlpha = a;
      bars.forEach((b) => {
        if (!b.long) { return; }
        const x0 = Math.max(b.x0, 4), x1 = Math.min(b.x1, v.W - 4);
        let t = mbWords(b.e - b.s) + ' run of homozygosity';
        if (g.measureText(t).width + 8 > x1 - x0) { t = mbWords(b.e - b.s); }
        if (g.measureText(t).width + 8 < x1 - x0) { g.fillStyle = INK2; g.fillText(t, x0 + 4, b.y + 13); }
      });
      g.globalAlpha = 1;
    },
    pick(x, y) {
      const b = bars.find((q) => Math.abs(y - q.y) < 7 && x >= q.x0 - 2 && x <= q.x1 + 2);
      if (!b) { return null; }
      return { layer: 'roh', kind: 'roh', id: 'roh:' + b.s, tip: 'Run of homozygosity · ' + mbWords(b.e - b.s) + (b.art ? ' · not a real run (' + b.art + ')' : ''),
        place: { chrom: ctx.view.ch.n, s: b.s, e: b.e, pad: 1.1 } };
    },
    items(view) {
      return bars.filter((b) => b.long || view.z < 5).map((b) => ({ kind: 'roh', id: 'roh:' + b.s, words: 'Run of homozygosity, ' + mbWords(b.e - b.s),
        place: { chrom: view.ch.n, s: b.s, e: b.e, pad: 1.1 } }));
    },
  };
}

// --- repeat loci (explore.json) ----------------------------------------------------------------------------------
function repeatsLayer() {
  let ctx = null, rows = [], st = { state: 'missing', note: 'explore.json is not built for this run' }, marks = [];
  function hitOf(r) {
    return { layer: 'repeats', kind: 'repeat', id: r.id, tip: (r.gene ? r.gene + ' · ' : '') + r.motif + ' repeat · reference ' + r.refUnits + ' units · this person ' + r.units.join(' / ') +
        (r.status ? ' · ' + r.status : ''),
      place: { chrom: r.chrom, s: r.s, e: r.e, pad: (r.e - r.s) > 0 ? 60 / (r.e - r.s) : 3 } };
  }
  function shows(r) { return ctx.veil.tagOpen(r.veil); }
  return {
    name: 'repeats', label: 'Repeat loci', noun: ['repeat locus', 'repeat loci'],
    // explore.json's `str` columns (rust/crates/og-explore, step 09b): locus, gene, chrom, s, e (0-based, the
    // reference's units), unit, ref, a1, a2 (the person's two sizes; a2 null on a single X or Y), normal_max,
    // path_min, status, veil (an index into dict.veil, -1 for none). A locus PharmCAT also called (UGT1A1's
    // TA repeat is *28) carries that call in its words, from the `pgx` columns.
    init(c) {
      ctx = c;
      const E = c.doc.explore;
      if (!E) { st = { state: c.doc.exploreState.state, note: c.doc.exploreState.note || 'explore.json is not built for this run' }; return; }
      const lay = (E.layers || {}).str, T = E.str;
      if (!T || !T.locus) { st = lay || { state: 'missing', note: 'no repeat loci in explore.json' }; return; }
      const veilIds = (E.dict && E.dict.veil) || [];
      const tag = (k) => (k !== null && k !== undefined && k >= 0 ? veilIds[k] : null);
      const P = E.pgx || {}, pgx = {};
      (P.gene || []).forEach((g, i) => { pgx[g] = { diplotype: P.diplotype[i], phenotype: P.phenotype[i], veil: tag((P.veil || [])[i]) }; });
      rows = T.locus.map((locus, i) => {
        const units = [T.a1[i], T.a2[i]].filter((u) => u !== null && u !== undefined);
        const call = pgx[locus];
        return { id: 'str-' + locus, locus, chrom: T.chrom[i], s: T.s[i], e: T.e[i], motif: String(T.unit[i] || '').toUpperCase(),
          refUnits: T.ref[i], units, gene: locus, status: T.status[i], normalMax: T.normal_max[i], pathMin: T.path_min[i],
          title: String(T.unit[i] || '').toUpperCase() + ' repeat' + (call && (!call.veil || c.veil.tagOpen(call.veil)) ? ' · ' + call.diplotype + ', ' + String(call.phenotype).toLowerCase() : ''),
          veil: tag(T.veil[i]) };
      }).filter((r) => r.motif && r.refUnits && r.units.length);
      st = Object.assign({ state: 'ready' }, lay || {});
    },
    state() { return { state: st.state, note: st.note || '', count: rows.filter(shows).length }; },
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
      const y = v.ribbonY + v.fibreHalf + 12;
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
        const t = (r.gene ? r.gene + ' ' : '') + '(' + r.motif + ')n';
        g.lineWidth = 3; g.strokeStyle = 'rgba(14,15,16,.85)'; g.strokeText(t, x, y + 14);
        g.fillStyle = BRASS; g.fillText(t, x, y + 14);
      });
    },
    pick(x, y, view) {
      const yy = view.ribbonY + view.fibreHalf + 12;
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

// createLayers(): the built-in layers, in drawing order (the last draws on top and is picked first).
export function createLayers() {
  return [rohLayer(), repeatsLayer(), findingsLayer()];
}
