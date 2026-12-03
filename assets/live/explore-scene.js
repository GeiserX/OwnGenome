// explore-scene.js: the nucleus, its chromosome territories, the unfold and the chromosome rod with its bands.
//
// The nucleus is drawn from map.json alone. Each chromosome is a fibre of beads, one bead per 100 kb, laid
// along a 3D Hilbert curve (a fractal globule: bases near each other along the chromosome stay near each other
// in space) that is rotated, rounded into a ball and placed as the chromosome's territory. Gene-rich
// chromosomes sit towards the centre and gene-poor ones towards the edge, as in real nuclei. Everything is
// seeded by the run's name, so the same person always gets the same nucleus.
//
// Each bead has two places: its folded place in the territory and its straight place on the rod across the
// screen. The vertex shader blends them by the unfold weight, which depends on the zoom and on the bead's
// distance from the centre of view: the part you look at straightens first. place() in this file does the same
// sum on the CPU, so marks put on the fibre by the layers sit exactly on it at every scale.
'use strict';
import { compile, mat4, rgba, clamp, lerp, smooth } from './explore-gl.js';

const BEAD_BP = 100000;
const BEAD_R = 0.0195;
const FOV = 34 * Math.PI / 180;
// Most gene-rich first: the order of the territories from the centre of the nucleus to its edge.
const RADIAL = ['chr19', 'chr17', 'chr22', 'chr16', 'chr1', 'chr20', 'chr15', 'chr11', 'chr12', 'chr14', 'chr3', 'chr6',
  'chr7', 'chr9', 'chr10', 'chr2', 'chr8', 'chr5', 'chr21', 'chrX', 'chr4', 'chr13', 'chr18', 'chrY'];
// The G-band stains as a lightness: pale gneg, dark gpos100. Hatched where few reads map.
export const STAIN_LUM = { gneg: 0.92, gpos25: 0.72, gpos50: 0.54, gpos75: 0.38, gpos100: 0.24, acen: 0.5, gvar: 0.3, stalk: 0.42 };
const HATCH = { gvar: 1, stalk: 0.8, acen: 0.35 };
const IVORY = [0.88, 0.84, 0.76];

// --- seeded randomness ---------------------------------------------------------------------------------
function hashString(s) {
  let h = 2166136261;
  for (let i = 0; i < s.length; i++) { h ^= s.charCodeAt(i); h = Math.imul(h, 16777619); }
  return h >>> 0;
}
function rng(seed) {
  let a = seed >>> 0;
  return function () {
    a = (a + 0x6D2B79F5) >>> 0;
    let t = a;
    t = Math.imul(t ^ (t >>> 15), t | 1);
    t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

// --- the 3D Hilbert curve (Skilling, "Programming the Hilbert curve", 2004) ------------------------------
function hilbert(index, bits) {
  const X = [0, 0, 0];
  for (let b = 0; b < bits; b++) {
    for (let i = 0; i < 3; i++) {
      X[i] |= ((index >> ((bits - 1 - b) * 3 + (2 - i))) & 1) << (bits - 1 - b);
    }
  }
  const N = 2 << (bits - 1);
  let t = X[2] >> 1;
  for (let i = 2; i > 0; i--) { X[i] ^= X[i - 1]; }
  X[0] ^= t;
  for (let Q = 2; Q !== N; Q <<= 1) {
    const P = Q - 1;
    for (let i = 2; i >= 0; i--) {
      if (X[i] & Q) { X[0] ^= P; } else { t = (X[0] ^ X[i]) & P; X[0] ^= t; X[i] ^= t; }
    }
  }
  return X;
}

function catmull(p0, p1, p2, p3, t) {
  const t2 = t * t, t3 = t2 * t;
  return 0.5 * (2 * p1 + (-p0 + p2) * t + (2 * p0 - 5 * p1 + 4 * p2 - p3) * t2 + (-p0 + 3 * p1 - 3 * p2 + p3) * t3);
}
function norm(v) { const l = Math.hypot(v[0], v[1], v[2]) || 1; return [v[0] / l, v[1] / l, v[2] / l]; }
function hsl(h, s, l) {
  const k = (n) => (n + h / 30) % 12, a = s * Math.min(l, 1 - l);
  const f = (n) => l - a * Math.max(-1, Math.min(k(n) - 3, Math.min(9 - k(n), 1)));
  return [f(0), f(8), f(4)];
}

// buildNucleus(M, seed): the territories and the bead buffer.
export function buildNucleus(M, seed) {
  const rand = rng(hashString(String(seed || 'genome')));
  const chroms = M.chroms, n = chroms.length;
  const total = chroms.reduce((a, c) => a + c.len, 0);
  const terr = chroms.map((c, i) => {
    const rank = RADIAL.indexOf(c.n) < 0 ? n - 1 : RADIAL.indexOf(c.n);
    const r = Math.cbrt((c.len / total) * 0.62);
    return { ci: i, n: c.n, r, rank, c: [0, 0, 0], target: 0 };
  });
  const ranks = terr.slice().sort((a, b) => a.rank - b.rank);
  ranks.forEach((t, k) => { t.target = (0.06 + 0.86 * k / Math.max(1, n - 1)) * (1 - t.r * 0.85); });
  // Start on a golden spiral at each territory's radius, then relax: no two overlap much, each keeps near
  // its radius, all stay inside the envelope.
  terr.forEach((t, i) => {
    const y = 1 - 2 * (i + 0.5) / n, rr = Math.sqrt(1 - y * y), th = i * 2.399963 + rand() * 0.4;
    t.c = [Math.cos(th) * rr * t.target, y * t.target, Math.sin(th) * rr * t.target];
  });
  for (let it = 0; it < 160; it++) {
    for (let i = 0; i < n; i++) {
      for (let j = i + 1; j < n; j++) {
        const a = terr[i].c, b = terr[j].c, d = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
        const l = Math.hypot(d[0], d[1], d[2]) || 1e-3, want = (terr[i].r + terr[j].r) * 0.82;
        if (l < want) {
          const push = (want - l) / l * 0.5;
          for (let k = 0; k < 3; k++) { a[k] -= d[k] * push; b[k] += d[k] * push; }
        }
      }
    }
    terr.forEach((t) => {
      const l = Math.hypot(t.c[0], t.c[1], t.c[2]) || 1e-3, k = 1 + (t.target / l - 1) * 0.06;
      t.c = t.c.map((v) => v * k);
      const lim = 0.97 - t.r * 0.7, l2 = Math.hypot(t.c[0], t.c[1], t.c[2]);
      if (l2 > lim) { t.c = t.c.map((v) => v * lim / l2); }
    });
  }
  // The beads of each territory.
  const counts = chroms.map((c) => Math.max(48, Math.round(c.len / BEAD_BP)));
  const N = counts.reduce((a, b) => a + b, 0);
  const pos = new Float32Array(N * 3), info = new Float32Array(N * 4);
  let at = 0;
  chroms.forEach((ch, ci) => {
    const t = terr[ci], cnt = counts[ci];
    // The curve order whose bead spacing comes nearest 0.8 bead radii.
    let bits = 2, best = 1e9;
    for (let b = 2; b <= 4; b++) {
      const cells = 1 << (3 * b), side = 2 * t.r * 0.95, path = (cells - 1) * side / (1 << b);
      const err = Math.abs(Math.log(path / cnt / (BEAD_R * 0.8)));
      if (err < best) { best = err; bits = b; }
    }
    const cells = 1 << (3 * bits), side = 1 << bits;
    // A random rotation (axis and angle) for this territory, then a slight stretch along the radius.
    const ax = norm([rand() - 0.5, rand() - 0.5, rand() - 0.5]), ang = rand() * Math.PI * 2;
    const cs = Math.cos(ang), sn = Math.sin(ang), ic = 1 - cs;
    const R = [cs + ax[0] * ax[0] * ic, ax[0] * ax[1] * ic - ax[2] * sn, ax[0] * ax[2] * ic + ax[1] * sn,
      ax[1] * ax[0] * ic + ax[2] * sn, cs + ax[1] * ax[1] * ic, ax[1] * ax[2] * ic - ax[0] * sn,
      ax[2] * ax[0] * ic - ax[1] * sn, ax[2] * ax[1] * ic + ax[0] * sn, cs + ax[2] * ax[2] * ic];
    const ctrl = new Float32Array(cells * 3);
    // A smooth warp per territory, so the curve's straight runs bend into a soft globule instead of a lattice.
    const ph = [rand() * 6.28, rand() * 6.28, rand() * 6.28], WARP = 0.16;
    for (let k = 0; k < cells; k++) {
      const h = hilbert(k, bits);
      let x = (h[0] + 0.5) / side * 2 - 1, y = (h[1] + 0.5) / side * 2 - 1, z = (h[2] + 0.5) / side * 2 - 1;
      const j = 0.85 / side;
      x += (rand() - 0.5) * j; y += (rand() - 0.5) * j; z += (rand() - 0.5) * j;
      // The cube rounded into a ball, so a territory is a soft globule, not a box.
      let bx = x * Math.sqrt(Math.max(0, 1 - y * y / 2 - z * z / 2 + y * y * z * z / 3));
      let by = y * Math.sqrt(Math.max(0, 1 - z * z / 2 - x * x / 2 + z * z * x * x / 3));
      let bz = z * Math.sqrt(Math.max(0, 1 - x * x / 2 - y * y / 2 + x * x * y * y / 3));
      const wx = WARP * Math.sin(2.7 * by + ph[0]), wy = WARP * Math.sin(3.1 * bz + ph[1]), wz = WARP * Math.sin(2.9 * bx + ph[2]);
      bx += wx; by += wy; bz += wz;
      const bl = Math.hypot(bx, by, bz);
      if (bl > 1) { bx /= bl; by /= bl; bz /= bl; }
      ctrl[k * 3] = (R[0] * bx + R[1] * by + R[2] * bz) * t.r;
      ctrl[k * 3 + 1] = (R[3] * bx + R[4] * by + R[5] * bz) * t.r;
      ctrl[k * 3 + 2] = (R[6] * bx + R[7] * by + R[8] * bz) * t.r;
    }
    const B = M.bands[ch.n];
    let bi = 0;
    for (let k = 0; k < cnt; k++) {
      const u = k / (cnt - 1) * (cells - 1), i1 = Math.floor(u), f = u - i1;
      const i0 = Math.max(0, i1 - 1), i2 = Math.min(cells - 1, i1 + 1), i3 = Math.min(cells - 1, i1 + 2);
      for (let d = 0; d < 3; d++) {
        pos[at * 3 + d] = t.c[d] + catmull(ctrl[i0 * 3 + d], ctrl[i1 * 3 + d], ctrl[i2 * 3 + d], ctrl[i3 * 3 + d], f);
      }
      const bp = (k + 0.5) / cnt * ch.len;
      while (B && bi < B.n - 1 && B.e[bi] <= bp) { bi++; }
      const stain = B && B.n ? B.o.stain[bi] : 'gneg';
      info[at * 4] = bp; info[at * 4 + 1] = ci; info[at * 4 + 2] = STAIN_LUM[stain] === undefined ? 0.6 : STAIN_LUM[stain]; info[at * 4 + 3] = k;
      at++;
    }
    t.start = at - cnt; t.count = cnt;
  });
  // A restrained palette: low-saturation hues around the wheel, warm-biased, one per territory.
  const pal = new Float32Array(24 * 3);
  for (let i = 0; i < 24; i++) {
    const c = hsl((i * 137.508 + 28) % 360, 0.26, 0.6);
    pal[i * 3] = c[0] * 0.92 + 0.05; pal[i * 3 + 1] = c[1] * 0.9 + 0.04; pal[i * 3 + 2] = c[2] * 0.86 + 0.03;
  }
  return { terr, pos, info, count: N, pal };
}

const BEAD_VS = `
layout(location = 0) in vec2 aQuad;
layout(location = 1) in vec3 aPos;
layout(location = 2) in vec4 aInfo;
uniform mat4 uVP;
uniform vec3 uEye;
uniform vec2 uView;
uniform float uProj, uR;
uniform float uFocus, uHover, uCentre, uBpp, uLen, uU, uRibbonY, uRibbonR, uDim, uGrow, uFogNear, uFogFar;
uniform vec3 uFocusC;
uniform vec3 uPal[24];
out vec2 vUv;
out vec3 vCol;
out float vFog;
out float vRad;
out float vDepthR;
out float vGlow;
flat out int vId;
float unfold(float bp) {
  float dn = clamp(abs(bp - uCentre) / max(uLen, 1.0), 0.0, 1.0);
  return smoothstep(dn * 0.55, dn * 0.55 + 0.45, uU);
}
void main() {
  bool focus = abs(aInfo.y - uFocus) < 0.5;
  float w = focus ? unfold(aInfo.x) : 0.0;
  vec3 pos = aPos * uGrow;
  if (!focus) { pos += normalize(pos - uFocusC + 1e-4) * uDim * 0.55; }
  vec4 clip = uVP * vec4(pos, 1.0);
  vId = gl_InstanceID;
  if (clip.w < 0.06 && w < 0.5) { gl_Position = vec4(2.0, 2.0, 2.0, 1.0); return; }
  float rF = min(uR * uProj / max(clip.w, 0.06), 90.0) * (focus ? 1.0 : 1.0 - 0.45 * uDim);
  vec2 ndcF = clip.xy / clip.w;
  vec2 ndcS = vec2((aInfo.x - uCentre) / uBpp * 2.0 / uView.x, 1.0 - uRibbonY * 2.0 / uView.y);
  vec2 ndc = mix(ndcF, ndcS, w);
  float rad = mix(rF, uRibbonR * 1.08, w);
  float z = mix(clip.z / clip.w, -0.3, w);
  gl_Position = vec4(ndc + aQuad * rad * 2.0 / uView, z, 1.0);
  vUv = aQuad;
  vRad = rad;
  vec4 c2 = uVP * vec4(pos + normalize(uEye - pos) * uR, 1.0);
  vDepthR = 0.5 * (clip.z / clip.w - c2.z / c2.w) * (1.0 - w);
  float lum = aInfo.z;
  vec3 terr = uPal[int(aInfo.y + 0.5)] * (0.5 + 0.62 * lum);
  vec3 ivory = vec3(0.88, 0.84, 0.76) * (0.22 + 0.86 * lum);
  vec3 col = focus ? mix(terr * 1.1, ivory, w) : terr;
  if (abs(aInfo.y - uHover) < 0.5) { col = col * 1.25 + 0.05; }
  vGlow = focus ? 0.12 + 0.18 * w : (abs(aInfo.y - uHover) < 0.5 ? 0.12 : 0.0);
  float fog = clamp((clip.w - uFogNear) / max(uFogFar - uFogNear, 1e-3), 0.0, 1.0);
  vFog = (focus ? fog * 0.6 : clamp(fog + uDim * 0.82, 0.0, 0.97)) * (1.0 - w);
  vCol = col;
}`;

const BEAD_FS = `
precision highp float;
in vec2 vUv;
in vec3 vCol;
in float vFog;
in float vRad;
in float vDepthR;
in float vGlow;
flat in int vId;
#ifdef PICK
out vec4 oCol;
#else
layout(location = 0) out vec4 oCol;
layout(location = 1) out vec4 oGlow;
#endif
void main() {
  float r2 = dot(vUv, vUv);
  if (r2 > 1.0) { discard; }
  vec3 n = vec3(vUv, sqrt(1.0 - r2));
  gl_FragDepth = clamp(gl_FragCoord.z - n.z * vDepthR, 0.0, 1.0);
#ifdef PICK
  int id = vId + 1;
  oCol = vec4(float(id & 255), float((id >> 8) & 255), float((id >> 16) & 255), 255.0) / 255.0;
#else
  vec3 l = normalize(vec3(-0.35, 0.7, 0.62));
  float dif = max(dot(n, l), 0.0);
  float spec = pow(max(dot(reflect(-l, n), vec3(0.0, 0.0, 1.0)), 0.0), 24.0);
  float rim = pow(1.0 - n.z, 2.5);
  vec3 col = vCol * (0.26 + 0.9 * dif) + vec3(0.9, 0.86, 0.78) * spec * 0.32 + vec3(0.55, 0.62, 0.75) * rim * 0.22;
  col = mix(col, vec3(0.045, 0.047, 0.054), vFog);
  float a = clamp((1.0 - sqrt(r2)) * vRad * 1.6, 0.0, 1.0);
  oCol = vec4(col, a);
  oGlow = vec4(col * vGlow * (1.0 - vFog), a);
#endif
}`;

export function createScene(gl, shapes) {
  const prog = compile(gl, BEAD_VS, BEAD_FS);
  const pickProg = compile(gl, BEAD_VS, BEAD_FS, '#define PICK');
  let N = null, vao = null;
  const quad = gl.createBuffer();
  gl.bindBuffer(gl.ARRAY_BUFFER, quad);
  gl.bufferData(gl.ARRAY_BUFFER, new Float32Array([-1, -1, 1, -1, -1, 1, 1, 1]), gl.STATIC_DRAW);

  function load(M, seed) {
    N = buildNucleus(M, seed);
    vao = gl.createVertexArray();
    gl.bindVertexArray(vao);
    gl.bindBuffer(gl.ARRAY_BUFFER, quad);
    gl.enableVertexAttribArray(0);
    gl.vertexAttribPointer(0, 2, gl.FLOAT, false, 0, 0);
    const pb = gl.createBuffer();
    gl.bindBuffer(gl.ARRAY_BUFFER, pb);
    gl.bufferData(gl.ARRAY_BUFFER, N.pos, gl.STATIC_DRAW);
    gl.enableVertexAttribArray(1);
    gl.vertexAttribPointer(1, 3, gl.FLOAT, false, 0, 0);
    gl.vertexAttribDivisor(1, 1);
    const ib = gl.createBuffer();
    gl.bindBuffer(gl.ARRAY_BUFFER, ib);
    gl.bufferData(gl.ARRAY_BUFFER, N.info, gl.STATIC_DRAW);
    gl.enableVertexAttribArray(2);
    gl.vertexAttribPointer(2, 4, gl.FLOAT, false, 0, 0);
    gl.vertexAttribDivisor(2, 1);
    gl.bindVertexArray(null);
    return N;
  }

  // The nucleus camera for this frame: it frames the whole nucleus at f = 0 and the focused territory at
  // f = 1, seen from outside along the line from the nucleus centre through the territory.
  function camera(view) {
    if (!N) { return; }
    const t = N.terr[view.ci], f = view.f;
    const target = [t.c[0] * f, t.c[1] * f, t.c[2] * f];
    // Standing far enough back that the whole nucleus fits the narrower side (a phone held upright).
    const fitW = Math.max(1, 0.92 * view.H / Math.max(view.W, 1));
    const dist = lerp(4.1 * fitW, 0.62 + t.r * 2.3, f);
    const cp = Math.cos(view.pitch);
    const eye = [target[0] + dist * Math.sin(view.yaw) * cp, target[1] + dist * Math.sin(view.pitch), target[2] + dist * Math.cos(view.yaw) * cp];
    const proj = mat4.perspective(FOV, view.W / view.H, 0.04, 20);
    const vp = mat4.multiply(proj, mat4.lookAt(eye, target, [0, 1, 0]));
    view.nucleus = { vp, eye, target, dist, projScale: (view.H / 2) / Math.tan(FOV / 2), focusC: t.c };
  }
  // The yaw and pitch that look at territory ci from outside.
  function facing(ci) {
    const c = N.terr[ci].c, d = norm(Math.hypot(c[0], c[1], c[2]) < 0.05 ? [0.3, 0.2, 1] : c);
    return { yaw: Math.atan2(d[0], d[2]), pitch: clamp(Math.asin(d[1]), -1.0, 1.0) };
  }

  function uniforms(p, view) {
    const nu = view.nucleus;
    gl.useProgram(p.p);
    gl.uniformMatrix4fv(p.u.uVP, false, nu.vp);
    gl.uniform3fv(p.u.uEye, nu.eye);
    gl.uniform2f(p.u.uView, view.W, view.H);
    gl.uniform1f(p.u.uProj, nu.projScale);
    gl.uniform1f(p.u.uR, BEAD_R);
    gl.uniform1f(p.u.uFocus, view.ci);
    gl.uniform1f(p.u.uHover, view.hoverChrom === undefined ? -1 : view.hoverChrom);
    gl.uniform1f(p.u.uCentre, view.c);
    gl.uniform1f(p.u.uBpp, view.bppS);
    gl.uniform1f(p.u.uLen, view.ch.len);
    gl.uniform1f(p.u.uU, view.u);
    gl.uniform1f(p.u.uRibbonY, view.ribbonY);
    gl.uniform1f(p.u.uRibbonR, view.ribbonR);
    gl.uniform1f(p.u.uDim, view.dim);
    gl.uniform1f(p.u.uGrow, view.grow);
    gl.uniform1f(p.u.uFogNear, nu.dist - 0.4);
    gl.uniform1f(p.u.uFogFar, nu.dist + 1.6);
    gl.uniform3fv(p.u.uFocusC, nu.focusC);
    if (p.u.uPal) { gl.uniform3fv(p.u.uPal, N.pal); }
  }
  // Whether the beads are worth drawing this frame (they are gone once the rod has taken over and the
  // other territories have faded).
  function beadsVisible(view) { return N && (view.beadAlpha > 0.001 || view.dim < 0.999); }

  // Dust: faint motes behind the fibre levels, in three depths. Panning moves the near ones faster than the
  // far ones, and zooming streams them out from the centre, so the flat rod reads as standing in a deep space.
  const dust = (() => {
    const r = rng(0x5eed), out = [];
    for (let i = 0; i < 170; i++) { out.push({ x: r() - 0.5, y: r() - 0.5, d: 0.25 + 0.75 * Math.pow(r(), 1.6), ph: r(), s: 0.5 + r() }); }
    return out;
  })();
  let dustShift = 0, dustC = null, dustCi = -1;
  function drawDust(view) {
    const a = view.u * (view.reduced ? 0.6 : 1);
    if (dustCi === view.ci && dustC !== null) { dustShift += (view.c - dustC) / view.bppS; }
    dustC = view.c; dustCi = view.ci;
    if (a <= 0.01) { return; }
    const W = view.W, H = view.H, span = W * 1.3;
    for (const m of dust) {
      // Zoom: each mote's distance from the centre grows by a factor of 10 per (4 / depth) zoom steps, wrapping.
      const f = (((m.ph - view.z * m.d * 0.25) % 1) + 1) % 1, scale = Math.pow(10, f) * 0.35;
      const fade = smooth(0, 0.15, f) * (1 - smooth(0.8, 1, f));
      let x = W / 2 + m.x * span * scale - dustShift * m.d * 0.35;
      x = ((x % span) + span) % span - (span - W) / 2;
      const y = H / 2 + m.y * H * 1.2 * scale;
      if (y < -10 || y > H + 10) { continue; }
      const rr = (0.6 + 1.5 * m.d) * m.s;
      shapes.disc(x, y, rr, rgba('#b9b2a2', 0.16 * a * fade * m.d), { glow: 0.25 * m.d });
    }
  }

  function drawBeads(view) {
    if (!beadsVisible(view)) { return; }
    uniforms(prog, view);
    gl.disable(gl.BLEND);
    gl.enable(gl.SAMPLE_ALPHA_TO_COVERAGE);
    gl.enable(gl.DEPTH_TEST);
    gl.depthFunc(gl.LEQUAL);
    gl.depthMask(true);
    gl.bindVertexArray(vao);
    gl.drawArraysInstanced(gl.TRIANGLE_STRIP, 0, 4, N.count);
    gl.bindVertexArray(null);
    gl.disable(gl.SAMPLE_ALPHA_TO_COVERAGE);
    gl.disable(gl.DEPTH_TEST);
    gl.enable(gl.BLEND);
    gl.blendFunc(gl.ONE, gl.ONE_MINUS_SRC_ALPHA);
  }
  function drawPick(view) {
    if (!beadsVisible(view)) { return; }
    uniforms(pickProg, view);
    gl.enable(gl.DEPTH_TEST);
    gl.depthFunc(gl.LEQUAL);
    gl.depthMask(true);
    gl.bindVertexArray(vao);
    gl.drawArraysInstanced(gl.TRIANGLE_STRIP, 0, 4, N.count);
    gl.bindVertexArray(null);
    gl.disable(gl.DEPTH_TEST);
  }
  // A bead index -> {ci, bp}.
  function bead(i) {
    if (!N || i < 0 || i >= N.count) { return null; }
    return { ci: N.info[i * 4 + 1], bp: N.info[i * 4] };
  }

  // The folded place of (ci, bp) in the world, with the others' fall-back applied.
  function folded(view, ci, bp) {
    const t = N.terr[ci], len = view.chroms[ci].len;
    const u = clamp(bp / len * t.count - 0.5, 0, t.count - 1), i = Math.floor(u), f = u - i, j = Math.min(t.count - 1, i + 1);
    const a = (t.start + i) * 3, b = (t.start + j) * 3, g = view.grow;
    let p = [lerp(N.pos[a], N.pos[b], f) * g, lerp(N.pos[a + 1], N.pos[b + 1], f) * g, lerp(N.pos[a + 2], N.pos[b + 2], f) * g];
    if (ci !== view.ci && view.dim > 0) {
      const fc = view.nucleus.focusC, d = norm([p[0] - fc[0], p[1] - fc[1], p[2] - fc[2]]);
      p = [p[0] + d[0] * view.dim * 0.55, p[1] + d[1] * view.dim * 0.55, p[2] + d[2] * view.dim * 0.55];
    }
    return p;
  }
  function project(view, p) {
    const c = mat4.apply(view.nucleus.vp, p[0], p[1], p[2]);
    if (c[3] < 0.06) { return null; }
    return { x: (c[0] / c[3] * 0.5 + 0.5) * view.W, y: (0.5 - c[1] / c[3] * 0.5) * view.H, depth: c[2] / c[3], w: c[3] };
  }
  // place(view, ci, bp): where (ci, bp) is on screen this frame: {x, y, r (the fibre's radius there),
  // depth, alpha (how present it is), w (unfold weight)}; null when behind the camera.
  function place(view, ci, bp) {
    if (!N) { return null; }
    const focus = ci === view.ci;
    let w = 0;
    if (focus) {
      const dn = clamp(Math.abs(bp - view.c) / Math.max(view.ch.len, 1), 0, 1);
      w = smooth(dn * 0.55, dn * 0.55 + 0.45, view.u);
    }
    const sx = view.W / 2 + (bp - view.c) / view.bppS, sy = view.ribbonY;
    if (w >= 1) { return { x: sx, y: sy, r: view.ribbonR, depth: -0.3, alpha: 1, w: 1 }; }
    const fp = project(view, folded(view, ci, bp));
    if (!fp) { return w > 0.5 ? { x: sx, y: sy, r: view.ribbonR, depth: -0.3, alpha: 1, w } : null; }
    const rF = Math.min(BEAD_R * view.nucleus.projScale / fp.w, 90);
    return { x: lerp(fp.x, sx, w), y: lerp(fp.y, sy, w), r: lerp(rF, view.ribbonR, w), depth: lerp(fp.depth, -0.3, w),
      alpha: focus ? 1 : 1 - view.dim * 0.92, w };
  }

  // The envelope: a translucent sphere seen by its rim, fading as the camera dives in.
  function drawEnvelope(view) {
    if (!N) {
      const r = Math.min(view.W, view.H) * 0.3;
      shapes.envelope(view.W / 2, view.H * 0.47, r, rgba('#9aa6b8', 0.9), { glow: 0.25 });
      return;
    }
    const a = 1 - smooth(0.25, 0.85, view.f);
    if (a <= 0.01) { return; }
    const c = project(view, [0, 0, 0]);
    if (!c) { return; }
    const r = 1.02 * view.nucleus.projScale / c.w;
    shapes.envelope(c.x, c.y, r, rgba('#9aa6b8', 0.85 * a), { glow: 0.3 * a });
  }

  // The chromosome rod: each band in view, lit as a cylinder, rounded at the chromosome's ends and pinched at
  // the centromere; hatched where few reads can map. coil: the chromatin texture's strength (0 above 3 kb/px).
  function drawRod(view, coil) {
    const a = view.ribbonAlpha;
    if (a <= 0.003) { return; }
    const ch = view.ch, B = view.bands, y = view.ribbonY, R = view.ribbonR;
    shapes.uniforms.rod = [view.x(0), view.x(ch.len), y, R];
    shapes.uniforms.cen = ch.cen ? [view.x(ch.cen[0]), view.x(ch.cen[1])] : [-1, -1];
    const lo = view.a - view.bppS * 4, hi = view.b + view.bppS * 4;
    // Quieter once the gene rows show: the exons painted on it carry the light then.
    const dimG = lerp(1, 0.62, view.wGenes);
    if (!B || !B.n) {
      shapes.rect(view.x(0), y - R, view.x(ch.len) - view.x(0), 2 * R, [IVORY[0] * 0.7, IVORY[1] * 0.7, IVORY[2] * 0.7, a], { p0: 3, p2: coil });
      return;
    }
    for (let i = 0; i < B.n; i++) {
      if (B.e[i] <= lo || B.s[i] >= hi) { continue; }
      const stain = B.o.stain[i], l = STAIN_LUM[stain] === undefined ? 0.6 : STAIN_LUM[stain];
      const x0 = Math.max(view.x(B.s[i]), -20), x1 = Math.min(view.x(B.e[i]), view.W + 20);
      if (x1 - x0 < 0.02) { continue; }
      const col = [IVORY[0] * (0.16 + 0.84 * l) * dimG, IVORY[1] * (0.16 + 0.84 * l) * dimG, IVORY[2] * (0.17 + 0.83 * l) * dimG, a];
      shapes.rect(x0, y - R - 1, x1 - x0, 2 * R + 2, col, { p0: 3, p1: HATCH[stain] || 0, p2: coil, glow: 0.05 });
    }
  }

  // Words on the scene, on the 2D overlay: the territories' numbers in the nucleus, the bands' names under the
  // rod, the chromosome's name at its start.
  function overlay(view, g) {
    if (!N) { return; }
    const tAlpha = 1 - smooth(0.35, 0.75, view.f);
    if (tAlpha > 0.02) {
      g.font = '600 11px ' + view.fonts.sans;
      g.textAlign = 'center';
      g.textBaseline = 'middle';
      const gr = view.grow;
      N.terr.forEach((t) => {
        const c = project(view, [t.c[0] * gr, t.c[1] * gr, t.c[2] * gr]);
        if (!c) { return; }
        const hot = t.ci === view.hoverChrom;
        const name = t.n.replace(/^chr/, '');
        g.globalAlpha = tAlpha * (hot ? 1 : 0.62);
        g.lineWidth = 3;
        g.strokeStyle = 'rgba(14,15,16,.85)';
        g.fillStyle = hot ? '#f0efec' : '#c3c2b7';
        const txt = hot ? 'Chromosome ' + name : name;
        g.strokeText(txt, c.x, c.y);
        g.fillText(txt, c.x, c.y);
      });
      g.globalAlpha = 1;
    }
    const a = view.ribbonAlpha;
    if (a < 0.05) { return; }
    const ch = view.ch, B = view.bands, y = view.ribbonY + view.ribbonR + 15;
    g.globalAlpha = a;
    g.textBaseline = 'middle';
    g.textAlign = 'center';
    g.font = '11px ' + view.fonts.sans;
    const short = ch.n.replace(/^chr/, '');
    let lastEnd = -1e9;
    for (let i = 0; B && i < B.n; i++) {
      if (B.e[i] <= view.a || B.s[i] >= view.b) { continue; }
      // The widest part of the band in view that is clear of the person's own labels (view.keepClear).
      let x0 = Math.max(view.x(B.s[i]), 0), x1 = Math.min(view.x(B.e[i]), view.W);
      let parts = [[x0, x1]];
      (view.keepClear || []).forEach(([k0, k1]) => {
        parts = parts.flatMap(([p0, p1]) => (k1 <= p0 || k0 >= p1 ? [[p0, p1]] : [[p0, k0], [k1, p1]].filter(([q0, q1]) => q1 - q0 > 0)));
      });
      if (!parts.length) { continue; }
      [x0, x1] = parts.reduce((m, q) => (q[1] - q[0] > m[1] - m[0] ? q : m));
      const w = x1 - x0;
      const full = short + B.o.name[i], tw = g.measureText(full).width;
      const txt = tw + 10 < w ? full : g.measureText(B.o.name[i]).width + 8 < w ? B.o.name[i] : '';
      if (!txt) { continue; }
      const cx = (x0 + x1) / 2, half = g.measureText(txt).width / 2;
      if (cx - half < lastEnd + 6) { continue; }
      lastEnd = cx + half;
      g.fillStyle = '#8f8d86';
      g.fillText(txt, cx, y);
    }
    // The chromosome's name before its start, while the start is in view.
    const xs = view.x(0);
    if (xs > 70) {
      g.textAlign = 'right';
      g.font = '17px ' + view.fonts.serif;
      g.fillStyle = '#f0efec';
      g.fillText(ch.n, xs - view.ribbonR - 10, view.ribbonY);
    }
    g.globalAlpha = 1;
  }

  // The band under a screen point on the rod, for the tooltip.
  function hit(view, x, y) {
    if (view.ribbonAlpha < 0.5 || Math.abs(y - view.ribbonY) > view.ribbonR + 3) { return null; }
    const bp = view.bpAt(x), B = view.bands;
    if (bp < 0 || bp > view.ch.len || !B) { return null; }
    for (let i = 0; i < B.n; i++) {
      if (B.s[i] <= bp && bp < B.e[i]) {
        return { layer: 'bands', kind: 'band', id: view.ch.n + B.o.name[i], tip: view.ch.n.replace(/^chr/, '') + B.o.name[i] + ' · ' + B.o.stain[i],
          place: { chrom: view.ch.n, s: B.s[i], e: B.e[i] } };
      }
    }
    return null;
  }

  return { load, camera, facing, drawDust, drawBeads, drawPick, drawEnvelope, drawRod, overlay, hit, place, bead,
    get nucleus() { return N; } };
}
