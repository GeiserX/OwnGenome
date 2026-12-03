// explore-mito.js: the mitochondrial genome and the haplogroups of the 3D explorer (explore.json `mito` and
// `haplo`, steps 20, 12 and 37).
//
// The mitochondrial DNA is a circle of 16,569 bases, not a chromosome in the nucleus, so it floats beside the
// nucleus as a ring: its genes as arcs (outer lane the + strand, inner lane the - strand), coloured by kind,
// and the person's changes as ticks outside, longer the more of the copies carry the change (heteroplasmy).
// The maternal haplogroup sits in the middle. Clicking the ring opens a close-up over the whole stage, with
// every gene named and each heteroplasmic change labelled; a click outside the ring, Esc or any zoom goes back.
// The Y haplogroup is a label on chrY's territory and on its rod.
//
// The ring is drawn on the 2D overlay, so the close-up's backdrop covers the scene and its words. Every
// change carries a veil tag: a change whose result is closed has no tick, no count, no search hit and no card.
'use strict';
import { smooth, clamp, lerp, rgba } from './explore-gl.js';
import { rowsOf, tagOf, stateOf, comma, label, wrap, centreOf, PAL, pgxRows, pgxCard } from './explore-layers.js';

const INK = '#f0efec', INK2 = '#c3c2b7', INK3 = '#8f8d86', BRASS = '#c8ab78';
const KIND = { protein: '#78c8a8', rRNA: '#b493f0', tRNA: '#e7c873', control: '#8f8d86' };
const KIND_WORDS = { protein: 'protein-coding gene', rRNA: 'ribosomal RNA gene', tRNA: 'transfer RNA gene', control: 'control region' };
const AMINO = { A: 'alanine', C: 'cysteine', D: 'aspartate', E: 'glutamate', F: 'phenylalanine', G: 'glycine', H: 'histidine', I: 'isoleucine',
  K: 'lysine', L: 'leucine', M: 'methionine', N: 'asparagine', P: 'proline', Q: 'glutamine', R: 'arginine', S: 'serine', T: 'threonine',
  V: 'valine', W: 'tryptophan', Y: 'tyrosine' };
const HOMO = '#efe3c4', HETERO = '#ff9a7a';
function ease(t) { return t < 0.5 ? 4 * t * t * t : 1 - Math.pow(-2 * t + 2, 3) / 2; }
function short(name) { return String(name).replace(/^MT-/, ''); }
function pct(af) { return af >= 0.995 ? '100%' : (af * 100 >= 10 ? Math.round(af * 100) : (af * 100).toFixed(1)) + '%'; }
// The share of copies: a number, or null where step 20 gave none (never read as every copy).
function known(r) { return typeof r.af === 'number'; }
function isHomo(r) { return known(r) && r.af >= 0.9; }
function isHetero(r) { return known(r) && r.af < 0.9; }
function share(r) { return known(r) ? pct(r.af) + ' of reads' : 'share of copies not given'; }
const UNKNOWN = '#8f8d86';

export function createMito() {
  let ctx = null, E = null, len = 16569, genes = [], vars = [], hg = null, st = null, pgx = [];
  let open = false, t = 0, lastF = 0, G = null, aNow = 0;
  function shows(r) { return ctx.veil.tagOpen(r.veil); }
  function shown() { return vars.filter(shows); }
  const ang = (pos) => -Math.PI / 2 + 2 * Math.PI * (pos / len);

  // Where the ring is this frame: beside the nucleus (outside the envelope), or centred for the close-up.
  function geom(v) {
    const c = centreOf(v);
    const R0 = clamp(Math.min((v.W - (c.x + c.r)) * 0.24, v.H * 0.11), 34, 78);
    let x0 = c.x + c.r + R0 + clamp((v.W - c.x - c.r - 2 * R0) * 0.3, 30, 120), y0 = c.y - c.r * 0.5;
    if (x0 + R0 + 70 > v.W) { x0 = v.W - R0 - 70; y0 = R0 + 60; }
    const k = ease(t), R = lerp(R0, Math.min(v.W * 0.3, v.H * 0.27), k);
    return { x: lerp(x0, v.W / 2, k), y: lerp(y0, v.H * 0.46, k), R, lw: Math.max(3, R * 0.07), k };
  }
  function ringCard() {
    const sv = shown(), het = sv.filter(isHetero).length;
    const lay = (E && E.layers && E.layers.mito) || {};
    return { level: 'info', kicker: 'Mitochondrial DNA', swatch: KIND.protein, title: 'Mitochondrial DNA' + (hg ? ' · haplogroup ' + hg : ''),
      where: 'chrM, ' + comma(len) + ' bases (the rCRS reference)',
      change: st && st.state === 'ready' ? sv.length + ' change' + (sv.length === 1 ? '' : 's') + (het ? ' · ' + het + ' on part of the copies' : '') : 'changes not read',
      phrase: 'Mitochondria carry their own small circle of DNA, passed down from the mother. It holds 37 genes: 13 for proteins of the chain that turns food into usable energy, 2 ribosomal RNAs and 22 transfer RNAs.' +
        (hg ? ' Its haplogroup, ' + hg + ', is the branch of the maternal family tree it sits on (step 12).' : ' No maternal haplogroup was placed.') +
        (st && st.state === 'ready' ? ' The ticks are the changes step 20 kept; a short tick is a change on only part of the copies.' : ' The changes are not drawn: ' + ((st && st.note) || 'step 20 has not run') + '.') +
        (lay.caveat ? ' ' + lay.caveat : ''),
      facts: [['Length', comma(len) + ' bases'], ['Haplogroup', hg || 'not placed'], ['Changes', String(sv.length)], ['Heteroplasmic', String(het)]] };
  }
  function ringHit() {
    return { layer: 'mito', kind: 'ring', id: 'mito:ring', card: ringCard(), place: { nucleus: true },
      tip: 'Mitochondrial DNA' + (hg ? ' · ' + hg : '') + ' · ' + shown().length + ' changes · click for a close-up' };
  }
  function geneHit(gn) {
    const here = shown().filter((r) => r.pos > gn.s && r.pos <= gn.e);
    const letter = gn.kind === 'tRNA' ? short(gn.name).replace(/^T/, '').replace(/\d+$/, '') : '';
    const what = gn.kind === 'protein' ? 'One of the 13 proteins the mitochondrion makes itself, all parts of the chain that turns food into usable energy.'
      : gn.kind === 'rRNA' ? 'Part of the mitochondrion’s own ribosome, which builds those 13 proteins.'
        : gn.kind === 'tRNA' ? 'A transfer RNA: it brings ' + (AMINO[letter] || 'an amino acid') + ' to the mitochondrion’s ribosome.'
          : 'The control region: it starts the copying and the reading of the circle. It holds no gene and differs often between people.';
    const p = pgx.find((r) => r.gene === gn.name);
    return { layer: 'mito', kind: 'gene', id: 'mito:g:' + gn.name + ':' + gn.s, place: { nucleus: true },
      tip: gn.name + ' · ' + KIND_WORDS[gn.kind] + ' · ' + comma(gn.e - gn.s) + ' bases' + (here.length ? ' · ' + here.length + ' change' + (here.length === 1 ? '' : 's') : ''),
      card: p ? Object.assign(pgxCard(ctx, p), { title: gn.name + ' · ' + p.diplotype }) : { level: 'info', kicker: 'Mitochondrial gene', swatch: KIND[gn.kind], title: gn.name,
        gene: gn.kind === 'control' ? '' : gn.name, where: 'chrM:' + comma(gn.s + 1) + '–' + comma(gn.e) + (gn.strand === '.' ? '' : ' · ' + gn.strand + ' strand'),
        change: here.length ? here.length + ' change' + (here.length === 1 ? '' : 's') + ': ' + here.slice(0, 4).map((r) => 'm.' + r.pos + r.ref + '>' + r.alt).join(', ') + (here.length > 4 ? '…' : '') : 'no change here',
        phrase: what, facts: [['Kind', KIND_WORDS[gn.kind]], ['Length', comma(gn.e - gn.s) + ' bases'], ['Changes', String(here.length)]] } };
  }
  function varHit(r) {
    const lay = (E && E.layers && E.layers.mito) || {}, homo = isHomo(r);
    const p = pgx.find((q) => r.gene && r.gene.split(',').indexOf(q.gene) >= 0);
    return { layer: 'mito', kind: 'mito-variant', id: 'mito:v:' + r.pos + r.alt, place: { nucleus: true },
      tip: 'm.' + r.pos + r.ref + '>' + r.alt + (r.gene ? ' · ' + r.gene : '') + ' · ' + share(r),
      card: { level: 'info', kicker: 'Mitochondrial change', swatch: !known(r) ? UNKNOWN : homo ? HOMO : HETERO, title: 'm.' + r.pos + r.ref + '>' + r.alt, gene: r.gene || '',
        where: 'chrM:' + comma(r.pos), change: r.ref + '>' + r.alt + ' · ' + share(r) + (r.dp ? ' · depth ' + comma(r.dp) : ''),
        phrase: (!known(r) ? 'Step 20 does not give the share of the copies that carry this change, so the explorer does not guess it.'
          : homo ? 'This change is on ' + (r.af >= 0.995 ? 'every' : 'nearly every') + ' copy of the mitochondrial DNA in the sample (homoplasmic). Changes like it are mostly the markers that place the maternal line on the haplogroup tree.'
          : 'This change is on about ' + pct(r.af) + ' of the copies in the sample (heteroplasmic): some of this person’s mitochondria carry it and some do not.') +
          (r.gene ? ' It lies in ' + r.gene.split(',').join(' and ') + '.' : ' It lies between genes.') +
          (p ? ' ' + p.gene + ' is a pharmacogene: step 27 calls it ' + p.diplotype + (p.phenotype ? ' (' + p.phenotype + ')' : '') + '.' : '') + (lay.caveat ? ' ' + lay.caveat : ''),
        facts: [['Change', r.ref + '>' + r.alt], ['Heteroplasmy', known(r) ? pct(r.af) + ' of reads' : 'not given'], ['Depth', r.dp ? comma(r.dp) + ' reads' : 'not given'], ['Gene', r.gene || 'none']] } };
  }
  function backHit() { return { layer: 'mito', kind: 'mito-back', id: 'mito:back', tip: 'Back to the nucleus', place: { nucleus: true } }; }
  function close() { if (open) { open = false; ctx.redraw(); } }

  const ring = {
    name: 'mito', label: 'Mitochondrial DNA', noun: ['mitochondrial genome', 'mitochondrial genomes'],
    init(c) {
      ctx = c; E = c.doc.explore;
      const M = E && E.mito;
      if (M) {
        len = M.len || 16569;
        hg = M.haplogroup || (E.haplo && E.haplo.mt && E.haplo.mt.name) || null;
        genes = M.genes && M.genes.name ? rowsOf(M.genes) : [];
        vars = M.variants && M.variants.pos ? rowsOf(M.variants).map((r) => ({ pos: r.pos, ref: r.ref, alt: r.alt, af: typeof r.af === 'number' ? r.af : null, dp: r.dp, gene: r.gene, veil: tagOf(E, r.veil) })) : [];
      }
      pgx = pgxRows(c).filter((r) => r.chrom === 'chrM' && c.veil.tagOpen(r.veil));
      c.on('select', (h) => { if (h && h.layer === 'mito' && genes.length) { if (!open) { open = true; } c.redraw(); } });
      c.on('place', () => { if (open && G && G.k > 0.6) { close(); } });
      document.addEventListener('keydown', (e) => { if (e.key === 'Escape' && open) { close(); } });
      c.mito = { open() { if (genes.length) { open = true; c.redraw(); } return open; }, close, isOpen: () => open };
    },
    state() {
      st = stateOf(ctx, 'mito', shown().length);
      if (st.state === 'ready' && hg) { st.note = 'haplogroup ' + hg + (st.note ? '; ' + st.note : ''); }
      return st;
    },
    frame(view) {
      if (!st) { this.state(); }
      // Diving into the nucleus closes the close-up; flying out to it (from a search) does not.
      if (open && view.f > lastF + 1e-4 && view.f > 0.03) { open = false; }
      lastF = view.f;
      const goal = open ? 1 : 0;
      if (t !== goal) { t = clamp(t + (open ? 1 : -1) * (view.reduced ? 1 : view.dt / 0.55), 0, 1); ctx.redraw(); }
      aNow = Math.max(ease(t), 1 - smooth(0.02, 0.3, view.f));
      G = aNow > 0.02 && genes.length ? geom(view) : null;
    },
    draw(pass) {
      if (pass.kind !== 'overlay' || !G) { return; }
      const v = pass.view, g = pass.g, k = G.k, a = aNow, sel = ctx.selected;
      const { x, y, R, lw } = G;
      g.save();
      if (k > 0.001) {
        g.globalAlpha = 1;
        g.fillStyle = 'rgba(9,10,11,' + (0.9 * k).toFixed(3) + ')';
        g.fillRect(0, 0, v.W, v.H);
      }
      g.globalAlpha = a;
      g.lineCap = 'butt';
      // The track, and a faint scale every 1,000 bases in the close-up.
      g.strokeStyle = 'rgba(239,227,196,0.10)';
      g.lineWidth = lw * 2.6;
      g.beginPath(); g.arc(x, y, R, 0, Math.PI * 2); g.stroke();
      if (k > 0.05) {
        g.globalAlpha = a * k;
        g.strokeStyle = 'rgba(195,194,183,0.35)';
        g.lineWidth = 1;
        g.font = '10px ' + ctx.fonts.mono;
        g.fillStyle = INK3;
        g.textAlign = 'center'; g.textBaseline = 'middle';
        for (let p = 0; p < len; p += 1000) {
          const an = ang(p), r0 = R - lw * 3.3, r1 = R - lw * (p % 4000 === 0 ? 4.2 : 3.8);
          g.beginPath(); g.moveTo(x + Math.cos(an) * r0, y + Math.sin(an) * r0); g.lineTo(x + Math.cos(an) * r1, y + Math.sin(an) * r1); g.stroke();
          if (p % 4000 === 0) { g.fillText(p === 0 ? '1' : comma(p), x + Math.cos(an) * (r1 - 16), y + Math.sin(an) * (r1 - 16)); }
        }
        g.globalAlpha = a;
      }
      // A pharmacogene on the circle (MT-RNR1) glows as on the chromosomes.
      pgx.forEach((p) => {
        if (p.s === null || p.s === undefined) { return; }
        g.strokeStyle = PAL.pgx;
        g.globalAlpha = a * 0.35;
        g.shadowColor = PAL.pgx; g.shadowBlur = 14;
        g.lineWidth = lw * 3.4;
        g.beginPath(); g.arc(x, y, R, ang(p.s), ang(p.e)); g.stroke();
        g.shadowBlur = 0;
      });
      g.globalAlpha = a;
      // The genes: outer lane + strand, inner lane - strand, the control region on the track itself.
      const gap = Math.min(0.006, 0.8 / R);
      genes.forEach((gn) => {
        const rr = gn.strand === '+' ? R + lw * 0.62 : gn.strand === '-' ? R - lw * 0.62 : R;
        const a0 = ang(gn.s) + gap, a1 = Math.max(ang(gn.e) - gap, a0 + 0.002);
        const on = sel && sel.id === 'mito:g:' + gn.name + ':' + gn.s;
        g.strokeStyle = on ? BRASS : KIND[gn.kind] || INK3;
        g.lineWidth = gn.kind === 'control' ? lw * 0.55 : gn.kind === 'tRNA' ? lw * 0.9 : lw;
        g.shadowColor = g.strokeStyle; g.shadowBlur = gn.kind === 'control' ? 0 : 3 + 5 * k;
        g.beginPath(); g.arc(x, y, rr, a0, a1); g.stroke();
      });
      g.shadowBlur = 0;
      // The changes: a tick outside the ring, longer the more of the copies carry it.
      const sv = st && st.state === 'ready' ? shown() : [];
      const T0 = R + lw * 1.45, TL = R * 0.17;
      g.lineCap = 'round';
      sv.forEach((r) => {
        // A change whose share is not given: a short neutral tick, no dot, never drawn as on every copy.
        const an = ang(r.pos - 0.5), homo = isHomo(r), unknown = !known(r), L = TL * (unknown ? 0.3 : 0.3 + 0.7 * clamp(r.af, 0, 1));
        const on = sel && sel.id === 'mito:v:' + r.pos + r.alt;
        g.strokeStyle = on ? BRASS : unknown ? UNKNOWN : homo ? HOMO : HETERO;
        g.globalAlpha = a * (homo || unknown ? 0.8 : 1);
        g.lineWidth = (k > 0.5 ? 1.6 : 1.1) + (on ? 1 : 0);
        g.beginPath(); g.moveTo(x + Math.cos(an) * T0, y + Math.sin(an) * T0); g.lineTo(x + Math.cos(an) * (T0 + L), y + Math.sin(an) * (T0 + L)); g.stroke();
        if (isHetero(r)) {
          g.fillStyle = HETERO; g.shadowColor = HETERO; g.shadowBlur = 8;
          g.beginPath(); g.arc(x + Math.cos(an) * (T0 + L + 2.5), y + Math.sin(an) * (T0 + L + 2.5), k > 0.5 ? 3 : 2, 0, Math.PI * 2); g.fill();
          g.shadowBlur = 0;
        }
      });
      g.globalAlpha = a;
      // The words in the middle: the haplogroup, the size, the count.
      g.textAlign = 'center'; g.textBaseline = 'middle';
      const het = sv.filter(isHetero).length;
      if (k < 0.5) {
        const kk = 1 - k * 2;
        g.globalAlpha = a * kk;
        g.font = '600 9.5px ' + ctx.fonts.sans; g.fillStyle = BRASS;
        g.fillText('MITOCHONDRIAL DNA', x, y - R - lw * 1.45 - TL - 16);
        g.font = Math.round(clamp(R * 0.3, 13, 20)) + 'px ' + ctx.fonts.serif; g.fillStyle = INK;
        g.fillText(hg || 'chrM', x, y - 4);
        g.font = '10px ' + ctx.fonts.sans; g.fillStyle = INK3;
        g.fillText(comma(len) + ' bp', x, y + Math.max(11, R * 0.2));
        g.font = '10.5px ' + ctx.fonts.sans; g.fillStyle = INK2;
        g.fillText(sv.length + ' change' + (sv.length === 1 ? '' : 's') + (het ? ' · ' + het + ' heteroplasmic' : ''), x, y + R + lw * 1.45 + TL + 16);
      }
      if (k > 0.5) {
        const kk = (k - 0.5) * 2;
        g.globalAlpha = kk;
        g.font = '600 10px ' + ctx.fonts.sans; g.fillStyle = BRASS;
        g.fillText(hg ? 'MATERNAL HAPLOGROUP' : 'MITOCHONDRIAL DNA', x, y - R * 0.22);
        g.font = Math.round(R * 0.2) + 'px ' + ctx.fonts.serif; g.fillStyle = INK;
        g.fillText(hg || 'chrM', x, y - R * 0.02);
        g.font = '12.5px ' + ctx.fonts.sans; g.fillStyle = INK2;
        g.fillText(comma(len) + ' bases · ' + (st && st.state === 'ready' ? sv.length + ' changes' + (het ? ', ' + het + ' heteroplasmic' : '') : 'changes not read'), x, y + R * 0.17);
        g.font = '11px ' + ctx.fonts.sans; g.fillStyle = INK3;
        if (st && st.state !== 'ready') { wrapC(g, (st.note || 'step 20 has not run'), x, y + R * 0.28, R * 1.2, 14); }
        else { g.fillText('passed down from the mother', x, y + R * 0.28); }
        // Every gene named round the outside, every heteroplasmic change labelled.
        g.textBaseline = 'middle';
        const used = [];
        const put = (an, rr, text, col, font) => {
          g.font = font;
          const w = g.measureText(text).width, cx = x + Math.cos(an) * rr, cy = y + Math.sin(an) * rr;
          const right = Math.cos(an) >= 0, lx = right ? cx : cx - w, box = [lx - 3, cy - 7, lx + w + 3, cy + 7];
          if (used.some((b) => !(box[2] < b[0] || box[0] > b[2] || box[3] < b[1] || box[1] > b[3]))) { return; }
          used.push(box);
          g.textAlign = right ? 'left' : 'right';
          label(g, text, cx, cy, col);
        };
        sv.filter(isHetero).forEach((r) => {
          put(ang(r.pos), T0 + TL + 16, 'm.' + r.pos + r.ref + '>' + r.alt + ' · ' + pct(r.af), HETERO, '600 11px ' + ctx.fonts.sans);
        });
        // The control region wraps the circle's start: one name, at the top.
        if (genes.some((gn) => gn.kind === 'control')) { g.textAlign = 'center'; g.font = '12px ' + ctx.fonts.sans; label(g, 'control region', x, y - T0 - TL - 14, KIND.control); used.push([x - 50, y - T0 - TL - 22, x + 50, y - T0 - TL - 6]); }
        genes.filter((gn) => gn.kind !== 'tRNA' && gn.kind !== 'control').forEach((gn) => {
          put(ang((gn.s + gn.e) / 2), T0 + TL + 34, short(gn.name), KIND[gn.kind], '600 12px ' + ctx.fonts.sans);
        });
        // Each transfer RNA's letter just inside the ring, skipped where its neighbours already crowd it.
        const inner = [];
        g.font = '600 9.5px ' + ctx.fonts.mono; g.textAlign = 'center'; g.fillStyle = KIND.tRNA;
        genes.filter((gn) => gn.kind === 'tRNA').forEach((gn) => {
          const an = ang((gn.s + gn.e) / 2), rr = R - lw * 2.2, letter = short(gn.name).replace(/^T/, '');
          const lx = x + Math.cos(an) * rr, ly = y + Math.sin(an) * rr;
          if (inner.some((q) => Math.hypot(q[0] - lx, q[1] - ly) < 13)) { return; }
          inner.push([lx, ly]);
          g.fillText(letter, lx, ly);
        });
        // The key and the way back.
        g.textAlign = 'left';
        let ky = v.H - 104;
        g.font = '11px ' + ctx.fonts.sans;
        [['protein', 'protein-coding gene'], ['rRNA', 'ribosomal RNA'], ['tRNA', 'transfer RNA (letter: its amino acid)'], ['control', 'control region']].forEach(([kd, words]) => {
          g.fillStyle = KIND[kd]; g.fillRect(24, ky - 3, 14, 5);
          g.fillStyle = INK2; g.fillText(words, 46, ky);
          ky += 17;
        });
        g.strokeStyle = HOMO; g.lineWidth = 1.6; g.beginPath(); g.moveTo(31, ky + 4); g.lineTo(31, ky - 6); g.stroke();
        g.fillStyle = INK2; g.fillText('a change on every copy', 46, ky);
        ky += 17;
        g.strokeStyle = HETERO; g.beginPath(); g.moveTo(31, ky + 4); g.lineTo(31, ky - 2); g.stroke();
        g.fillStyle = HETERO; g.beginPath(); g.arc(31, ky - 4.5, 2.5, 0, Math.PI * 2); g.fill();
        g.fillStyle = INK2; g.fillText('a change on part of the copies (heteroplasmy)', 46, ky);
        if (sv.some((r) => !known(r))) {
          ky += 17;
          g.strokeStyle = UNKNOWN; g.beginPath(); g.moveTo(31, ky + 2); g.lineTo(31, ky - 3); g.stroke();
          g.fillStyle = INK2; g.fillText('a change whose share of copies is not given', 46, ky);
        }
        g.fillStyle = INK3;
        g.fillText('Outer lane: + strand · inner lane: − strand', 24, v.H - 150);
        g.fillText('Click a gene or a change for its card · Esc or a click outside the ring goes back', 24, v.H - 133);
      }
      g.restore();
    },
    pick(x0, y0) {
      if (!G || aNow < 0.3) { return null; }
      const { x, y, R, lw, k } = G, dx = x0 - x, dy = y0 - y, d = Math.hypot(dx, dy);
      const T0 = R + lw * 1.45, TL = R * 0.17;
      if (k < 0.5) { return d < T0 + TL + 8 ? ringHit() : null; }
      let an = Math.atan2(dy, dx) + Math.PI / 2;
      an = ((an % (2 * Math.PI)) + 2 * Math.PI) % (2 * Math.PI);
      const pos = an / (2 * Math.PI) * len;
      if (d > T0 - 3 && d < T0 + TL + 10 && st && st.state === 'ready') {
        let best = null, bd = 6;
        shown().forEach((r) => {
          let da = Math.abs(ang(r.pos - 0.5) + Math.PI / 2 - an);
          da = Math.min(da, 2 * Math.PI - da);
          if (da * d < bd) { bd = da * d; best = r; }
        });
        if (best) { return varHit(best); }
      }
      if (Math.abs(d - R) < lw * 1.7) {
        const lane = d > R + lw * 0.2 ? '+' : d < R - lw * 0.2 ? '-' : '.';
        const here = genes.filter((gn) => pos >= gn.s && pos < gn.e);
        const gn = here.find((q) => q.strand === lane) || here[0];
        if (gn) { return geneHit(gn); }
      }
      if (d < R * 0.45) { return ringHit(); }
      return backHit();
    },
    items(view) {
      if (!G || view.u >= 0.5) { return []; }
      if (G.k > 0.5) { return shown().filter(isHetero).map((r) => { const h = varHit(r); return { kind: 'mito-variant', id: h.id, words: h.tip, place: h.place, hit: h }; }); }
      const h = ringHit();
      return [{ kind: 'mito', id: h.id, words: h.tip.replace(' · click for a close-up', ''), place: h.place, hit: h }];
    },
    search(q) {
      const Q = q.toUpperCase().trim();
      if (!genes.length || Q.length < 2) { return []; }
      const out = [];
      if ('MITOCHONDRIA'.indexOf(Q) === 0 || 'MITOCHONDRIAL DNA'.indexOf(Q) === 0 || Q === 'MTDNA' || Q === 'CHRM' || (hg && hg.toUpperCase().indexOf(Q) === 0) || (Q.length >= 3 && 'HAPLOGROUP'.indexOf(Q) === 0)) {
        const h = ringHit(); out.push({ kind: 'mito', words: 'Mitochondrial DNA' + (hg ? ' · maternal haplogroup ' + hg : ''), place: h.place, hit: h });
      }
      genes.filter((gn) => gn.kind !== 'control' && (gn.name.toUpperCase().indexOf(Q) === 0 || ('MT-' + Q) === gn.name.toUpperCase())).slice(0, 2)
        .forEach((gn) => { const h = geneHit(gn); out.push({ kind: 'mito-gene', words: gn.name + ' · mitochondrial ' + KIND_WORDS[gn.kind], place: h.place, hit: h }); });
      const m = /^M\.?(\d+)/.exec(Q);
      if (m && st && st.state === 'ready') {
        shown().filter((r) => String(r.pos).indexOf(m[1]) === 0).slice(0, 2).forEach((r) => { const h = varHit(r); out.push({ kind: 'mito-variant', words: h.tip, place: h.place, hit: h }); });
      }
      return out.slice(0, 3);
    },
  };

  // --- the haplogroups: the Y one on chrY (the mt one is the ring's title) -----------------------------------
  let Y = null, yMark = null, yRod = null, hst = null;
  function yHit() {
    const lay = (E && E.layers && E.layers.haplo) || {};
    return { layer: 'haplo', kind: 'haplogroup', id: 'haplo:y', place: { chrom: 'chrY' }, tip: 'Y haplogroup ' + Y.name + ' · the paternal line',
      card: { level: 'info', kicker: 'Paternal line', swatch: '#e9c88a', title: 'Y haplogroup ' + Y.name, where: 'chrY',
        change: 'step ' + (Y.step || '37'),
        phrase: 'The Y chromosome passes from father to son almost unchanged. Its haplogroup, ' + Y.name + ', is the branch of the paternal family tree it sits on (step ' + (Y.step || '37') + ').' + (lay.caveat ? ' ' + lay.caveat : ''),
        facts: [['Haplogroup', Y.name], ['Step', Y.step || '37'], ['Source', Y.source || '']] } };
  }
  const haplo = {
    name: 'haplo', label: 'Haplogroups', noun: ['haplogroup', 'haplogroups'],
    init(c) {
      ctx = ctx || c; E = c.doc.explore;
      const H = E && E.haplo;
      Y = H && H.y && H.y.name && c.doc.map.by.chrY !== undefined ? H.y : null;
    },
    state() {
      const H = E && E.haplo;
      hst = stateOf(ctx, 'haplo', (H && H.mt && H.mt.name ? 1 : 0) + (H && H.y && H.y.name ? 1 : 0));
      if (hst.state === 'ready') {
        hst.note = [H.mt && H.mt.name ? 'maternal ' + H.mt.name : 'no maternal haplogroup', H.y && H.y.name ? 'paternal ' + H.y.name : (hst.note || 'no Y haplogroup')].join(' · ');
      }
      return hst;
    },
    frame(view) {
      yMark = null; yRod = null;
      if (!Y) { return; }
      if (view.u < 0.5) {
        const p = ctx.place('chrY', ctx.doc.map.chroms[ctx.doc.map.by.chrY].len * 0.5);
        if (p) { yMark = p; }
      } else if (view.ch.n === 'chrY' && view.z > 3.5) {
        yRod = { x: clamp(view.x(0) + 4, 16, view.W - 300), y: view.fibreTop - 26 };
      }
    },
    draw(pass) {
      const v = pass.view;
      if (pass.kind === 'gl') {
        if (yMark) { const a = (1 - v.f) * Math.max(0.4, yMark.alpha); pass.shapes.disc(yMark.x, yMark.y, 4, rgba('#e9c88a', a), { p0: 1.4, glow: 0.8 }); }
        return;
      }
      const g = pass.g;
      g.textBaseline = 'middle';
      if (yMark) {
        const a = (1 - smooth(0.1, 0.5, v.f)) * Math.max(0.45, yMark.alpha);
        if (a < 0.05) { return; }
        g.globalAlpha = a;
        g.textAlign = 'left';
        g.font = '600 11px ' + ctx.fonts.sans;
        label(g, 'Y · ' + Y.name, yMark.x + 10, yMark.y - 4, '#e9c88a');
        g.font = '10px ' + ctx.fonts.sans;
        label(g, 'paternal line', yMark.x + 10, yMark.y + 9, INK3);
        g.globalAlpha = 1;
      }
      if (yRod) {
        g.globalAlpha = smooth(0.55, 0.95, v.u);
        g.textAlign = 'left';
        g.font = '600 12px ' + ctx.fonts.sans;
        label(g, 'Y haplogroup ' + Y.name, yRod.x, yRod.y, '#e9c88a');
        const w = g.measureText('Y haplogroup ' + Y.name).width;
        g.font = '11px ' + ctx.fonts.sans;
        label(g, ' · the paternal line, passed from father to son', yRod.x + w, yRod.y, INK3);
        g.globalAlpha = 1;
      }
    },
    pick(x, y) {
      if (yMark && Math.hypot(x - yMark.x, y - yMark.y) < 9) { return yHit(); }
      if (yRod && x > yRod.x - 4 && x < yRod.x + 140 && Math.abs(y - yRod.y) < 9) { return yHit(); }
      return null;
    },
    items() { return yMark || yRod ? [{ kind: 'haplogroup', id: 'haplo:y', words: 'Y haplogroup ' + Y.name, place: { chrom: 'chrY' }, hit: yHit() }] : []; },
    search(q) {
      const Q = q.toUpperCase().trim();
      if (!Y || Q.length < 2) { return []; }
      if (Y.name.toUpperCase().indexOf(Q) === 0 || (Q.length >= 3 && ('Y HAPLOGROUP'.indexOf(Q) === 0 || 'PATERNAL'.indexOf(Q) === 0))) {
        const h = yHit();
        return [{ kind: 'haplogroup', words: 'Y haplogroup ' + Y.name + ' · the paternal line', place: h.place, hit: h }];
      }
      return [];
    },
  };
  return { ring, haplo };
}
// Centred words wrapped to a width.
function wrapC(g, text, x, y, w, lh) {
  const a = g.textAlign;
  g.textAlign = 'center';
  wrap(g, text, x, y, w, lh);
  g.textAlign = a;
}
