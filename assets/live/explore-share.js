// explore-share.js: the compare mode of the 3D explorer: the stretches this person shares by descent with one
// family member (explore.json `share`, step 38).
//
// Off until the UI turns it on. The layer puts ctx.share on the ctx in its init, for the UI's compare panel:
//
//   ctx.share.state()          {state: 'ready' | 'missing' | 'unreadable', note, caveat}: the layer's words
//   ctx.share.pairs()          every relative step 38 measured with this person, in family order:
//                              [{id, family, declared, degree, relatedness, sharedFraction, sharedCm, ibd2Cm,
//                                longestCm, segments, hasSegments, words, chroms: [{chrom, len, bp, fraction,
//                                cm, ibd2Cm}]}]; chroms lists every chromosome of the map, 0 where nothing is
//                              shared. A pair without hasSegments has its totals but cannot be painted.
//   ctx.share.set(id | null)   paint the stretches shared with that relative, or stop; returns the pair now
//                              shown, or null (an id without stretches is refused). Fires ctx 'share' (the pair
//                              or null) and redraws.
//   ctx.share.current()        the pair shown, or null
//   ctx.share.colours          {ibd1, ibd2}: the two paints, for the panel's key
//   ctx.share.available()      whether the family check has answered: until it does, and after one that fails or
//                              times out, there is no pair, state() is not ready and set() paints nothing
//   ctx.share.check()          ask the family check again (the page does every 30 s, and the UI before it opens
//                              Compare or paints a pair): a Promise of available(). A relative held since is
//                              dropped, and unpainted if shown (ctx 'share' fires when that changes anything)
//
// What it paints: on the chromosome, one rail under the fibre where one copy is shared (IBD1) and a second rail
// over it where both are (IBD2): the count of rails is the count of copies, the colour says it again. Step 38
// measures IBD2 in cM per stretch, not where inside the stretch it lies, so a stretch with some IBD2 draws its
// upper rail faded by that share and the card says so. In the nucleus, the shared stretches glow along each
// territory, and a ring round each territory's number fills with the share of that chromosome. A banner names
// the relative and the totals. Shared stretches are never a finding's source and carry no veil tag.
'use strict';
import { rgba, smooth, clamp } from './explore-gl.js';
import { rowsOf, stateOf, comma, label, sizeWords, centreOf, withA, PAL } from './explore-layers.js';

const INK = '#f0efec', INK2 = '#c3c2b7', INK3 = '#8f8d86';
// The one text for a compare list with nobody in it, whether step 38 measured nobody or the family check held every
// relative it measured: a different text would tell a reader that a relative is held.
export const NO_PAIR = 'No relative to compare with on this page.';
const CHECK_EVERY_MS = 30000, CHECK_TIMEOUT_MS = 15000;

// The relatives the family page keeps closed leave explore.json's share before anything reads it: the layer, the
// compare panel and the counts. Who is closed is the family page's own rule, read by core.js (PGPUI.familyClosed:
// a child of the family whose report holds a result to act on that is not opened, or whose results cannot be read).
// A family whose family.json cannot be read, or that this person's state does not list, keeps all its relatives
// out. `gate.families` is this person's plugins.family.families ({name, url}); `base` the run's own address.
export async function holdRelatives(E, gate, base) {
  const S = E && E.share, P = S && S.pairs;
  if (!P || !Array.isArray(P.other)) { return; }
  const fams = (gate && gate.families) || [];
  const read = window.PGPUI && typeof window.PGPUI.familyClosed === 'function' ? window.PGPUI.familyClosed : null;
  const closedBy = {};
  const names = Array.from(new Set(Array.isArray(P.family) ? P.family : []));
  await Promise.all(names.map(async (name) => {
    const entry = fams.find((f) => f && f.name === name && typeof f.url === 'string');
    let closed = null;
    if (entry && read) { try { closed = await read(new URL(entry.url, base).href); } catch (e) { closed = null; } }
    closedBy[name] = Array.isArray(closed) ? closed : null;
  }));
  const keep = P.other.map((o, i) => { const c = closedBy[(P.family || [])[i]]; return !!c && c.indexOf(o) < 0; });
  const held = keep.filter((k) => !k).length;
  if (!held) { return; }
  Object.keys(P).forEach((k) => { if (Array.isArray(P[k])) { P[k] = P[k].filter((_, i) => keep[i]); } });
  const per = {};
  P.other.forEach((o) => { if (S.per && S.per[o]) { per[o] = S.per[o]; } });
  S.per = per;
  const lay = E.layers && E.layers.share, n = P.other.length;
  if (lay) {
    lay.count = n;
    if (lay.totals) { lay.totals = { all: n, kept: n }; }
    if (!n) { lay.empty = NO_PAIR; }
  }
}

// The family check, off the boot path: explore-main.js takes explore.json's `share` out of the document before any
// layer reads it and hands it here once the scene has started. It returns to the document only through holdRelatives,
// and is checked again every 30 s, as the family page rechecks its children (family-page.js), since a child's
// first result to act on can arrive after the page loaded. Until the first check answers, and whenever one fails or
// does not answer in 15 s, Compare stays closed.
export function watchRelatives(ctx, raw, gate, base) {
  if (ctx.share && typeof ctx.share.watch === 'function') { ctx.share.watch(raw, gate, base); }
}

export function createShare(ctx) {
  const E = ctx.doc.explore, M = ctx.doc.map;
  let pairs = [], cur = null, per = {}, status = 'pending', watched = null, inflight = null;
  function build() {
    pairs = []; per = {};
    const S = status === 'open' && E ? E.share : null;
    if (!S || !S.pairs) { return; }
    pairs = rowsOf(S.pairs).map((p) => {
      const P = (S.per || {})[p.other] || null, by = {};
      if (P && P.chroms) { rowsOf(P.chroms).forEach((c) => { by[c.chrom] = c; }); }
      const segs = P && P.segments ? rowsOf(P.segments).map((s) => ({ chrom: s.chrom, s: s.s, e: s.e, cm: s.cm || 0, ibd2Cm: s.ibd2_cm || 0 })) : [];
      per[p.other] = segs;
      const chroms = M.chroms.map((ch) => {
        const c = by[ch.n];
        return { chrom: ch.n, len: ch.len, bp: c ? c.bp : 0, fraction: c ? Math.min(1, c.bp / ch.len) : 0, cm: c ? c.cm : 0, ibd2Cm: c ? c.ibd2_cm : 0 };
      });
      // Each number says what it is: the stretch share is of the genome analysed (a parent and child share one
      // copy almost everywhere), the relatedness is the share of DNA in common (about 50% for them).
      const pc = (x) => Math.round(x * 1000) / 10 + '%';
      const parts = [];
      if (typeof p.shared_fraction === 'number') { parts.push('at least one copy shared along ' + pc(p.shared_fraction) + ' of the genome analysed'); }
      if (typeof p.relatedness === 'number') { parts.push('relatedness ' + pc(p.relatedness)); }
      if (typeof p.shared_cm === 'number') {
        parts.push(comma(p.shared_cm) + ' cM in ' + p.segments + ' stretch' + (p.segments === 1 ? '' : 'es') +
          (p.ibd2_cm ? ', ' + comma(p.ibd2_cm) + ' cM of it on both copies' : ''));
      }
      const words = (p.declared ? p.declared.replace(/-/g, ' and ') + ', ' : '') + (p.degree || 'degree not given') +
        (parts.length ? ': ' + parts.join(' · ') : '');
      return { id: p.other, family: p.family, declared: p.declared, degree: p.degree, relatedness: p.relatedness, sharedFraction: p.shared_fraction,
        sharedCm: p.shared_cm, ibd2Cm: p.ibd2_cm, longestCm: p.longest_cm, segments: p.segments, hasSegments: !!p.has_segments && segs.length > 0, words, chroms };
    });
  }
  const keyOf = () => status + '|' + pairs.map((p) => p.id).join(',') + '|' + (cur ? cur.id : '');
  // A check's answer: the held relatives are gone from the list, and the one shown is unpainted if it went.
  function settle(good) {
    const before = keyOf();
    status = good ? 'open' : 'failed';
    if (good && E && watched.raw) { E.share = watched.raw; }
    build();
    if (cur && !pairs.some((q) => q.id === cur.id && q.hasSegments)) { cur = null; }
    if (keyOf() !== before) { ctx.emit('share', cur); ctx.redraw(); }
    return good;
  }
  // A check asked before the page hands the relatives over (an address read at 'ready') waits for them.
  let begin = null;
  const begun = new Promise((res) => { begin = res; });
  function check() {
    if (!watched) { return begun.then(check); }
    if (!watched.raw) { return Promise.resolve(settle(true)); }
    if (inflight) { return inflight; }
    let timer = 0;
    const late = new Promise((res, rej) => { timer = window.setTimeout(() => rej(new Error('the family check did not answer')), CHECK_TIMEOUT_MS); });
    inflight = Promise.race([holdRelatives({ share: watched.raw, layers: E && E.layers }, watched.gate, watched.base), late])
      .then(() => true, () => false)
      .then((good) => { window.clearTimeout(timer); inflight = null; return settle(good); });
    return inflight;
  }
  const api = {
    colours: { ibd1: PAL.ibd1, ibd2: PAL.ibd2 },
    state() {
      if (status === 'pending') { return { state: 'loading', note: '', count: 0 }; }
      if (status === 'failed') { return { state: 'unreadable', note: 'this page could not check which relatives it may show, so Compare stays closed', count: 0 }; }
      const s = stateOf(ctx, 'share', pairs.length);
      if (s.state === 'ready') { s.note = pairs.length ? pairs.length + ' relative' + (pairs.length === 1 ? '' : 's') + ' measured' + (cur ? '; showing ' + cur.id : '; off until a relative is picked') : NO_PAIR; }
      return s;
    },
    available() { return status === 'open'; },
    check,
    watch(raw, gate, base) {
      if (watched) { return; }
      watched = { raw, gate, base };
      begin();
      check();
      if (raw) { window.setInterval(() => { if (!document.hidden) { check(); } }, CHECK_EVERY_MS); }
    },
    pairs() { return pairs.slice(); },
    current() { return cur; },
    set(id) {
      const p = id ? pairs.find((q) => q.id === id && q.hasSegments) || null : null;
      if (id && !p) { ctx.say('No shared stretches to paint with ' + id + '.'); }
      cur = p;
      ctx.emit('share', cur);
      ctx.redraw();
      return cur;
    },
    segments() { return cur ? per[cur.id] : []; },
  };
  return api;
}

export function shareLayer() {
  let ctx = null, api = null, marks = [], beads = [], rings = [], vNow = null;
  function hitOf(s) {
    const p = api.current(), ibd2 = s.ibd2Cm > 0, all2 = s.cm > 0 && s.ibd2Cm >= s.cm * 0.95;
    return { layer: 'share', kind: 'shared', id: 'share:' + s.chrom + ':' + s.s, place: { chrom: s.chrom, s: s.s, e: s.e, pad: 1.1 },
      tip: 'Shared with ' + p.id + ' · ' + sizeWords(s.e - s.s) + ' · ' + s.cm + ' cM' + (ibd2 ? ' · ' + s.ibd2Cm + ' cM on both copies' : ' · one copy'),
      card: { level: 'info', kicker: 'Shared with ' + p.id, swatch: ibd2 ? PAL.ibd2 : PAL.ibd1,
        title: (all2 ? 'Both copies' : ibd2 ? 'One copy, partly both' : 'One copy') + ' shared with ' + p.id,
        where: s.chrom + ':' + comma(s.s + 1) + '–' + comma(s.e), change: sizeWords(s.e - s.s) + ' · ' + s.cm + ' cM' + (ibd2 ? ' · IBD2 ' + s.ibd2Cm + ' cM' : ''),
        phrase: 'Along this stretch this person and ' + p.id + ' carry ' + (all2 ? 'both copies' : 'one copy') + ' inherited from the same ancestor (identical by descent, step 38).' +
          (ibd2 && !all2 ? ' ' + s.ibd2Cm + ' of its ' + s.cm + ' cM are shared on both copies; step 38 measures how much, not where inside the stretch.' : '') +
          ' ' + p.id + ' is ' + (p.declared ? 'declared as ' + p.declared.replace(/-/g, ' and ') : 'a family member') + '; ' + p.words + '.',
        facts: [['Relative', p.id], ['Length', sizeWords(s.e - s.s)], ['cM', String(s.cm)], ['Both copies', s.ibd2Cm + ' cM']] } };
  }
  return {
    name: 'share', label: 'Shared with a relative', noun: ['shared stretch', 'shared stretches'],
    init(c) { ctx = c; api = createShare(c); c.share = api; },
    state() { return api ? api.state() : { state: 'loading' }; },
    frame(view) {
      marks = []; beads = []; rings = []; vNow = view;
      const p = api && api.current();
      if (!p) { return; }
      const segs = api.segments();
      if (view.u >= 0.5) {
        segs.forEach((s) => {
          if (s.chrom !== view.ch.n || s.e < view.a || s.s > view.b) { return; }
          marks.push({ s, x0: view.x(s.s), x1: view.x(s.e) });
        });
        return;
      }
      // The nucleus: a glow every ~2 Mb along each shared stretch, nearer ones brighter; and a ring per territory.
      const M = ctx.doc.map, step = 2.2e6;
      let dmin = 1e9, dmax = -1e9;
      segs.forEach((s) => {
        for (let b = s.s + step / 2; b < s.e; b += step) {
          const q = ctx.place(s.chrom, b);
          if (!q) { continue; }
          beads.push({ q, two: s.ibd2Cm > 0 && s.ibd2Cm >= s.cm * 0.95 });
          dmin = Math.min(dmin, q.depth); dmax = Math.max(dmax, q.depth);
        }
      });
      beads.forEach((b) => { b.near = dmax > dmin ? 1 - (b.q.depth - dmin) / (dmax - dmin) : 1; });
      p.chroms.forEach((c) => {
        if (M.by[c.chrom] === undefined) { return; }
        let sx = 0, sy = 0, n = 0, al = 0;
        for (let k = 0; k < 12; k++) {
          const q = ctx.place(c.chrom, c.len * (k + 0.5) / 12);
          if (q) { sx += q.x; sy += q.y; al += q.alpha; n++; }
        }
        if (n) { rings.push({ c, x: sx / n, y: sy / n, a: al / n }); }
      });
    },
    draw(pass) {
      const v = pass.view, p = api && api.current();
      if (!p) { return; }
      if (pass.kind === 'gl') {
        const S = pass.shapes, c1 = rgba(PAL.ibd1), c2 = rgba(PAL.ibd2);
        const a = (1 - v.f) * (1 - smooth(0.3, 0.6, v.u));
        if (a > 0.02) {
          beads.forEach((b) => {
            const al = a * (0.25 + 0.75 * b.near) * Math.max(0.3, b.q.alpha);
            S.disc(b.q.x, b.q.y, 3.2 + 2 * b.near, withA(b.two ? c2 : c1, 0.55 * al), { glow: 0.9 });
          });
          rings.forEach((r) => {
            S.disc(r.x, r.y, 13, withA(rgba('#0e0f10'), 0.55 * a));
            S.disc(r.x, r.y, 13, withA(rgba('#8f8d86'), 0.35 * a), { p0: 2.2 });
          });
        }
        const s = smooth(0.55, 0.95, v.u);
        if (s < 0.02) { return; }
        const R = v.fibreHalf + 3;
        marks.forEach((m) => {
          const x0 = Math.max(m.x0, -6), x1 = Math.min(m.x1, v.W + 6), w = Math.max(1.5, x1 - x0), f2 = m.s.cm > 0 ? clamp(m.s.ibd2Cm / m.s.cm, 0, 1) : 0;
          S.rect(x0, v.ribbonY + R, w, 3.2, withA(c1, 0.95 * s), { radius: 1.6, glow: 0.8 });
          if (f2 > 0) { S.rect(x0, v.ribbonY - R - 3.2, w, 3.2, withA(c2, (0.35 + 0.65 * f2) * s), { radius: 1.6, glow: 0.8 * f2, p1: f2 < 0.95 ? 0.7 : 0 }); }
          if (m.x0 > -2) { S.rect(m.x0 - 0.8, v.ribbonY - R - 3, 1.6, 2 * R + 6, withA(c1, 0.6 * s), { glow: 0.5 }); }
          if (m.x1 < v.W + 2) { S.rect(m.x1 - 0.8, v.ribbonY - R - 3, 1.6, 2 * R + 6, withA(c1, 0.6 * s), { glow: 0.5 }); }
        });
        return;
      }
      const g = pass.g;
      // The rings' fill (the share of each chromosome) is drawn on the overlay as true arcs.
      const a = (1 - v.f) * (1 - smooth(0.3, 0.6, v.u));
      if (a > 0.02) {
        g.save();
        g.lineCap = 'round';
        rings.forEach((r) => {
          const f = r.c.fraction;
          if (f <= 0) { return; }
          g.globalAlpha = a * Math.max(0.35, r.a);
          g.strokeStyle = r.c.ibd2Cm > 0 && r.c.ibd2Cm >= r.c.cm * 0.95 ? PAL.ibd2 : PAL.ibd1;
          g.shadowColor = g.strokeStyle; g.shadowBlur = 6;
          g.lineWidth = 2.6;
          g.beginPath(); g.arc(r.x, r.y, 13, -Math.PI / 2, -Math.PI / 2 + Math.PI * 2 * Math.min(f, 0.9999)); g.stroke();
        });
        g.restore();
      }
      // The banner: who, how much, and on the chromosome in view.
      g.save();
      g.textAlign = 'left';
      g.textBaseline = 'middle';
      // Under the UI's toolbar when it shows one at the stage's top left.
      const tools = document.getElementById('xp-tools'), cv = document.getElementById('xp-ov');
      let top = 26;
      if (tools && !tools.hidden && cv) { const tb = tools.getBoundingClientRect(), cb = cv.getBoundingClientRect(); if (tb.height) { top = Math.max(top, tb.bottom - cb.top + 24); } }
      const x = 24;
      let y = top;
      g.font = '600 10px ' + ctx.fonts.sans;
      g.fillStyle = PAL.ibd1;
      g.fillText('SHARED WITH ' + p.id.toUpperCase(), x, y);
      y += 18;
      // The sentence wraps before the nucleus's envelope (or a third of a wide stage on a chromosome).
      g.font = '13px ' + ctx.fonts.sans;
      const env = centreOf(v), maxW = Math.max(240, v.u < 0.5 ? env.x - env.r - 40 - x : Math.min(560, v.W * 0.42));
      let line = '';
      (p.words.charAt(0).toUpperCase() + p.words.slice(1) + '.').split(/\s+/).forEach((wd) => {
        const t = line ? line + ' ' + wd : wd;
        if (line && g.measureText(t).width > maxW) { label(g, line, x, y, INK); y += 18; line = wd; } else { line = t; }
      });
      if (line) { label(g, line, x, y, INK); y += 18; }
      if (v.u >= 0.5) {
        const c = p.chroms.find((q) => q.chrom === v.ch.n);
        g.font = '12px ' + ctx.fonts.sans;
        label(g, c && c.bp ? v.ch.n + ': ' + comma(c.cm) + ' cM shared, ' + Math.round(c.fraction * 1000) / 10 + '% of its length' + (c.ibd2Cm ? ', ' + comma(c.ibd2Cm) + ' cM on both copies' : '')
          : v.ch.n + ': no shared stretch listed', x, y, INK2);
        y += 18;
      }
      // The key: one rail for one copy, two rails for both.
      g.font = '11px ' + ctx.fonts.sans;
      g.fillStyle = PAL.ibd1; g.fillRect(x, y - 1.5, 18, 3);
      g.fillStyle = INK2; g.fillText('one copy shared (IBD1)', x + 26, y);
      const w = g.measureText('one copy shared (IBD1)').width;
      g.fillStyle = PAL.ibd2; g.fillRect(x + 26 + w + 18, y - 4, 18, 3);
      g.fillStyle = PAL.ibd1; g.fillRect(x + 26 + w + 18, y + 1, 18, 3);
      g.fillStyle = INK2; g.fillText('both copies (IBD2)', x + 26 + w + 44, y);
      g.restore();
    },
    pick(x, y, view) {
      if (!marks.length || view.u < 0.5) { return null; }
      const R = view.fibreHalf + 3;
      if (!(Math.abs(y - (view.ribbonY + R + 1.6)) < 4 || Math.abs(y - (view.ribbonY - R - 1.6)) < 4)) { return null; }
      const m = marks.find((q) => x >= q.x0 && x <= q.x1);
      return m ? hitOf(m.s) : null;
    },
    items(view) {
      if (!api || !api.current() || view.u < 0.5) { return []; }
      return marks.map((m) => { const h = hitOf(m.s); return { kind: 'shared', id: h.id, words: h.tip, place: h.place, hit: h }; });
    },
  };
}
