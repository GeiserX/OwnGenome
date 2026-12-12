// Map a simple HGVSp substitution only to the identical, versioned peptide.
// Coordinates come from the local v6 reference cache prepared by og map.
(function () {
  'use strict';
  const names = 'Ala Cys Asp Glu Phe Gly His Ile Lys Leu Met Asn Pro Gln Arg Ser Thr Val Trp Tyr'.split(' ');
  const codes = 'ACDEFGHIKLMNPQRSTVWY';
  function parse(value) {
    const hit = /^(ENSP[0-9]{11}\.[0-9]{1,5}):p\.(\(?)([A-Z][a-z]{2})([1-9][0-9]{0,3})([A-Z][a-z]{2})(\)?)$/.exec(value.trim());
    if (!hit || hit[2].length !== hit[6].length) return null;
    const from = codes[names.indexOf(hit[3])], to = codes[names.indexOf(hit[5])];
    return from && to && from !== to ? { protein: hit[1], at: Number(hit[4]) - 1, from, to } : null;
  }

  function inspect(ref, change) {
    if (!ref || ref.v !== 1 || ref.release !== 6 || ref.protein !== change.protein ||
        ref.source !== 'AlphaFold DB' || ref.license !== 'CC BY 4.0' ||
        !/^(?:[A-Z0-9]{6}|[A-Z0-9]{10})$/.test(ref.accession) ||
        typeof ref.sequence !== 'string' || !/^[ACDEFGHIKLMNPQRSTVWY]{2,2700}$/.test(ref.sequence) ||
        ref.sequence[change.at] !== change.from || !Array.isArray(ref.points) ||
        ref.points.length !== ref.sequence.length || !ref.points.every(p =>
          Array.isArray(p) && p.length === 4 && p.every(v => Number.isFinite(v) && Math.abs(v) < 10000) &&
          p[3] >= 0 && p[3] <= 100)) return null;
    const target = ref.points[change.at], neighbours = [];
    ref.points.forEach((p, at) => {
      const distance = Math.hypot(p[0]-target[0], p[1]-target[1], p[2]-target[2]);
      if (at !== change.at && distance <= 8) neighbours.push({ at, distance });
    });
    neighbours.sort((a, b) => a.distance - b.distance);
    return { neighbours, confidence: target[3] };
  }

  const sub = (a, b) => [a[0]-b[0], a[1]-b[1], a[2]-b[2]];
  const cross = (a, b) => [a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]];
  function unit(v) {
    const length = Math.hypot(...v);
    return length > 1e-6 ? v.map(x => x / length) : null;
  }
  // Tube through measured C-alpha positions. Transport the ring frame along
  // the chain. No interpolation across missing residues or chain breaks.
  function geometry(points, at) {
    const sides = 12, data = [];
    let ring, up = [0, 1, 0];
    function join(a, b) {
      for (let j = 0; j < sides; j++) {
        const k = (j+1) % sides;
        data.push(...a[j], ...a[k], ...b[j], ...a[k], ...b[k], ...b[j]);
      }
    }
    function circle(p, axis, side, r, z, value) {
      return Array.from({length:sides}, (_, i) => {
        const angle = i * 2 * Math.PI / sides;
        const n = axis.map((x,k) => Math.cos(angle)*x + Math.sin(angle)*side[k]);
        return [p[0]+n[0]*r, p[1]+n[1]*r, p[2]+n[2]*r+z, ...n, value];
      });
    }
    for (let i = 0; i < points.length; i++) {
      const p = points[i], next = points[i+1] || p, prev = points[i-1] || p;
      const tangent = unit(sub(next,prev)) || [1,0,0];
      const side = unit(cross(tangent, up)) ||
        unit(cross(tangent, Math.abs(tangent[0]) < .8 ? [1,0,0] : [0,0,1]));
      up = unit(cross(side,tangent));
      const current = circle(p,up,side,.68,0,p[3]);
      if (ring && Math.hypot(...sub(p,prev)) <= 4.5) join(ring,current);
      ring = current;
    }
    // A gold sphere centred at the reference C-alpha, not a predicted side chain.
    for (let i = 0; i <= sides; i++) {
      const lat = Math.PI * (i/sides - .5), z = Math.sin(lat), r = Math.cos(lat);
      const current = circle(points[at], [1,0,0], [0,1,0], 1.85*r, 1.85*z, -1);
      current.forEach(v => { v[3] *= r; v[4] *= r; v[5] = z; });
      if (i) join(ring,current);
      ring = current;
    }
    return new Float32Array(data);
  }

  if (typeof module !== 'undefined') {
    module.exports = { parse, inspect, geometry };
    return;
  }
  window.PGPProtein = { parse, inspect, geometry };
}());
