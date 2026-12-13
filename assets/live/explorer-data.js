// Pure transforms shared by the explorer and its coordinate tests.
(function () {
  'use strict';

  function locus(row) {
    if (!row) return '';
    return row.chrom + ':' + (row.pos || (row.s + 1) + '-' + row.e);
  }

  function matches(record, input) {
    const q = input.trim().toLowerCase();
    if (!q) return true;
    const f = record.finding, r = record.row || {};
    const text = [f.gene, f.title, f.text, f.detail, record.mane?.hgvs, record.mane?.coding, r.hgvs, r.zyg, locus(record.row)]
      .concat((f.evidence || []).map(pair => pair.join(' '))).join(' ').toLowerCase();
    if (/^rs[0-9]+$/.test(q)) return (text.match(/\brs[0-9]+\b/g) || []).includes(q);
    return text.includes(q);
  }

  // All columns share an origin and scale, including the chromosome with no bands.
  function bands(model) {
    const max = Math.max(...model.chroms.map(c => c.len));
    const out = [];
    model.chroms.forEach((c, column) => {
      const b = model.bands[c.n];
      if (!b || !b.n) {
        out.push({ column, start: 0, end: c.len / max, stain: 'unknown' });
        return;
      }
      for (let i = 0; i < b.n; i++) {
        out.push({ column, start: b.s[i] / max, end: b.e[i] / max, stain: b.o.stain[i] });
      }
    });
    return out;
  }

  // Sorted point calls only. A span track also needs the preceding overlaps.
  function region(positions, start, end) {
    function lower(target) {
      let lo = 0, hi = positions.length;
      while (lo < hi) {
        const mid = lo + Math.floor((hi - lo) / 2);
        if (positions[mid] < target) lo = mid + 1;
        else hi = mid;
      }
      return lo;
    }
    return [lower(start), lower(end)];
  }

  const api = { locus, matches, bands, region };
  if (typeof module !== 'undefined') module.exports = api;
  else window.PGPExplorerData = api;
}());
