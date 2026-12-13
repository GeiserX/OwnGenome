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
    // Interpolate only the display curve. Distances and the marker use
    // original coordinates. Keep the longest supported mesh below 16 MiB.
    const sides = 12, steps = points.length > 1300 ? 2 : 4;
    const data = new Float32Array(((points.length - 1) * steps + sides) * sides * 6 * 7);
    let cursor = 0;
    function vertex(v) { data.set(v, cursor); cursor += 7; }
    let ring, up = [0, 1, 0];
    function join(a, b) {
      for (let j = 0; j < sides; j++) {
        const k = (j+1) % sides;
        vertex(a[j]); vertex(a[k]); vertex(b[j]);
        vertex(a[k]); vertex(b[k]); vertex(b[j]);
      }
    }
    function circle(p, axis, side, r, z, value) {
      return Array.from({length:sides}, (_, i) => {
        const angle = i * 2 * Math.PI / sides;
        const n = axis.map((x,k) => Math.cos(angle)*x + Math.sin(angle)*side[k]);
        return [p[0]+n[0]*r, p[1]+n[1]*r, p[2]+n[2]*r+z, ...n, value];
      });
    }
    function section(p, tangent) {
      const side = unit(cross(tangent, up)) ||
        unit(cross(tangent, Math.abs(tangent[0]) < .8 ? [1,0,0] : [0,0,1]));
      up = unit(cross(side,tangent));
      const current = circle(p,up,side,.68,0,p[3]);
      if (ring) join(ring,current);
      ring = current;
    }
    function linked(a,b) { return a && b && Math.hypot(...sub(a,b)) <= 4.5; }
    for (let i = 0; i < points.length; i++) {
      const a = points[i], b = points[i+1];
      const prev = linked(points[i-1],a) ? points[i-1] : a;
      if (prev === a) ring = null;
      const next = linked(a,b) ? b : a;
      section(a, unit(sub(next,prev)) || [1,0,0]);
      if (next === a) continue;
      const end = linked(b,points[i+2]) ? points[i+2] : b;
      // Cubic Hermite segment with Catmull-Rom tangents at each C-alpha.
      for (let j = 1; j < steps; j++) {
        const t = j / steps;
        const p = [], v = [];
        for (let k = 0; k < 3; k++) {
          const m = (b[k]-prev[k])*.5, n = (end[k]-a[k])*.5;
          const c = 3*(b[k]-a[k])-2*m-n, d = 2*(a[k]-b[k])+m+n;
          p.push(a[k]+t*(m+t*(c+t*d)));
          v.push(m+t*(2*c+3*t*d));
        }
        p.push(t < .5 ? a[3] : b[3]);
        section(p, unit(v) || [1,0,0]);
      }
    }
    // A gold sphere centred at the reference C-alpha, not a predicted side chain.
    for (let i = 0; i <= sides; i++) {
      const lat = Math.PI * (i/sides - .5), z = Math.sin(lat), r = Math.cos(lat);
      const current = circle(points[at], [1,0,0], [0,1,0], 1.85*r, 1.85*z, -1);
      current.forEach(v => { v[3] *= r; v[4] *= r; v[5] = z; });
      if (i) join(ring,current);
      ring = current;
    }
    return data.subarray(0,cursor);
  }

  // Alpha-helices and strands use a flattened, parallel-transported
  // ribbon. Only the display rail is smoothed. Site measurements always
  // use the original C-alpha points, including for the arrow tip.
  function ribbon(ref) {
    const {points,secondary}=ref;
    if(typeof secondary!=='string' || secondary.length!==points.length ||
        !/^[HEC]+$/.test(secondary))return [];
    const lines=[];
    const mix=(a,b,t)=>a.slice(0,3).map((v,j)=>v+(b[j]-v)*t);
    const linked=(a,b)=>a && b && Math.hypot(...sub(a,b))<=4.5;
    const knots=points.map((p,i)=>{
      if(secondary[i]!=='E' || !linked(points[i-1],p) || !linked(p,points[i+1]))return p;
      return mix(p,mix(points[i-1],points[i+1],.5),.5);
    });
    let side=[0,1,0],prev;
    for(let i=0;i<points.length-1;i++){
      if(!linked(points[i],points[i+1])){prev=null;continue;}
      const a=knots[i],b=knots[i+1];
      const left=linked(points[i-1],points[i])?knots[i-1]:a;
      const right=linked(points[i+1],points[i+2])?knots[i+2]:b;
      const t1=sub(b,left),t2=sub(right,a);
      const code=secondary[i]===secondary[i+1]?secondary[i]:'C';
      const end=code==='E' && (secondary[i+2]!=='E' || !linked(points[i+1],points[i+2]));
      // Keep the orientation stable along a pleated sheet. Fall back to
      // parallel transport at straight stretches and unconnected ends.
      if(code!=='C' && linked(points[i-1],points[i])){
        const bend=unit(sub(points[i],mix(points[i-1],points[i+1],.5)));
        if(bend){
          const sign=bend.reduce((sum,x,k)=>sum+x*side[k],0)<0?-1:1;
          side=bend.map(x=>x*sign);
        }
      }
      const steps=points.length>1000?2:4;
      for(let j=prev && !end && i && secondary[i-1]===code?1:0;j<=steps;j++){
        const t=j/steps;
        const at=a.slice(0,3).map((v,k)=>v+(b[k]-v)*t*t*(3-2*t)+
          .5*t*(1-t)*((1-t)*t1[k]-t*t2[k]));
        const axis=unit(mix(t1,t2,t))||[1,0,0];
        const normal=unit(cross(axis,side))||unit(cross(axis,Math.abs(axis[0])<.7?[1,0,0]:[0,1,0]));
        side=unit(cross(normal,axis));
        const width=code==='H'?1.25:code==='E'?(end?1.85*(1-t):1.18):.08;
        const radius=code==='C'?.4:.32;
        const ring=[];
        for(let k=-4;k<=4;k++){
          const p=at.map((v,l)=>v+side[l]*width*k/4);
          ring.push(p);
          if(prev && (k===0 || code!=='C'))lines.push([prev[k+4],p,radius,points[i][3]]);
        }
        prev=ring;
      }
    }
    return lines;
  }


  if (typeof module !== 'undefined') {
    module.exports = { parse, inspect, geometry, ribbon };
    return;
  }
  window.PGPProtein = { parse, inspect, geometry, ribbon };
}());
