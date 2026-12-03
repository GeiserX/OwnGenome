// explore-gl.js: the WebGL2 helpers of the 3D genome explorer (explore.html). No library: shader compiling,
// the matrix maths the nucleus camera needs, the frame targets (a multisampled scene with two colour outputs:
// the colour and what glows), the glow (a blurred copy of what glows, added back), the shape batch every
// flat mark is drawn with, and the picking buffer.
//
// The shape batch is the one way to draw a mark on screen: a rounded rectangle, a segment, a disc or ring, a
// level glyph, a chevron. Positions are CSS pixels from the top left. Each shape is one instance of a quad;
// the fragment shader draws its signed distance with a one-pixel soft edge. A shape with `glow` writes its
// colour to the glow output too, so the composite gives it a soft halo.
'use strict';

export const SHAPE = { rect: 0, seg: 1, disc: 2, diamond: 3, tri: 4, pill: 5, chevron: 6, rings: 7, envelope: 8 };

// --- colours: '#rrggbb' -> [r, g, b, a] in 0..1, cached ----------------------------------------------------
const colourCache = new Map();
export function rgba(hex, a = 1) {
  const key = hex + a;
  let c = colourCache.get(key);
  if (!c) {
    const n = parseInt(hex.slice(1), 16);
    c = [((n >> 16) & 255) / 255, ((n >> 8) & 255) / 255, (n & 255) / 255, a];
    colourCache.set(key, c);
  }
  return c;
}
export function mixColour(a, b, t) {
  return [a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t, a[2] + (b[2] - a[2]) * t, a[3] + (b[3] - a[3]) * t];
}
export function withAlpha(c, a) { return [c[0], c[1], c[2], a]; }

// --- small maths -------------------------------------------------------------------------------------------
export function clamp(v, a, b) { return v < a ? a : v > b ? b : v; }
export function lerp(a, b, t) { return a + (b - a) * t; }
// smoothstep from e0 to e1; e0 may be above e1 (then the weight rises as v falls).
export function smooth(e0, e1, v) { const t = clamp((v - e0) / (e1 - e0), 0, 1); return t * t * (3 - 2 * t); }

export const mat4 = {
  perspective(fovy, aspect, near, far) {
    const f = 1 / Math.tan(fovy / 2), nf = 1 / (near - far), m = new Float32Array(16);
    m[0] = f / aspect; m[5] = f; m[10] = (far + near) * nf; m[11] = -1; m[14] = 2 * far * near * nf;
    return m;
  },
  lookAt(eye, at, up) {
    let zx = eye[0] - at[0], zy = eye[1] - at[1], zz = eye[2] - at[2];
    let l = Math.hypot(zx, zy, zz) || 1; zx /= l; zy /= l; zz /= l;
    let xx = up[1] * zz - up[2] * zy, xy = up[2] * zx - up[0] * zz, xz = up[0] * zy - up[1] * zx;
    l = Math.hypot(xx, xy, xz) || 1; xx /= l; xy /= l; xz /= l;
    const yx = zy * xz - zz * xy, yy = zz * xx - zx * xz, yz = zx * xy - zy * xx;
    const m = new Float32Array(16);
    m[0] = xx; m[1] = yx; m[2] = zx; m[4] = xy; m[5] = yy; m[6] = zy; m[8] = xz; m[9] = yz; m[10] = zz;
    m[12] = -(xx * eye[0] + xy * eye[1] + xz * eye[2]);
    m[13] = -(yx * eye[0] + yy * eye[1] + yz * eye[2]);
    m[14] = -(zx * eye[0] + zy * eye[1] + zz * eye[2]);
    m[15] = 1;
    return m;
  },
  multiply(a, b) {
    const m = new Float32Array(16);
    for (let c = 0; c < 4; c++) {
      for (let r = 0; r < 4; r++) {
        m[c * 4 + r] = a[r] * b[c * 4] + a[4 + r] * b[c * 4 + 1] + a[8 + r] * b[c * 4 + 2] + a[12 + r] * b[c * 4 + 3];
      }
    }
    return m;
  },
  // A point through the matrix: [clip x, y, z, w].
  apply(m, x, y, z) {
    return [m[0] * x + m[4] * y + m[8] * z + m[12], m[1] * x + m[5] * y + m[9] * z + m[13],
      m[2] * x + m[6] * y + m[10] * z + m[14], m[3] * x + m[7] * y + m[11] * z + m[15]];
  },
};

// --- shaders -----------------------------------------------------------------------------------------------
// compile(gl, vs, fs, defines): a program and its uniform locations by name. Attribute locations are fixed in
// the sources (layout(location = n)).
export function compile(gl, vs, fs, defines = '') {
  const head = '#version 300 es\n' + defines + '\n';
  function shader(type, src) {
    const s = gl.createShader(type);
    gl.shaderSource(s, head + src);
    gl.compileShader(s);
    if (!gl.getShaderParameter(s, gl.COMPILE_STATUS) && !gl.isContextLost()) {
      throw new Error('shader: ' + gl.getShaderInfoLog(s));
    }
    return s;
  }
  const p = gl.createProgram();
  gl.attachShader(p, shader(gl.VERTEX_SHADER, vs));
  gl.attachShader(p, shader(gl.FRAGMENT_SHADER, fs));
  gl.linkProgram(p);
  if (!gl.getProgramParameter(p, gl.LINK_STATUS) && !gl.isContextLost()) { throw new Error('program: ' + gl.getProgramInfoLog(p)); }
  const u = {};
  const n = gl.getProgramParameter(p, gl.ACTIVE_UNIFORMS) || 0;
  for (let i = 0; i < n; i++) {
    const info = gl.getActiveUniform(p, i);
    const name = info.name.replace(/\[0\]$/, '');
    u[name] = gl.getUniformLocation(p, info.name);
  }
  return { p, u };
}

// A full-screen triangle, drawn from gl_VertexID (no buffer).
const FULL_VS = `
out vec2 vUv;
void main() {
  vec2 p = vec2(float((gl_VertexID << 1) & 2), float(gl_VertexID & 2));
  vUv = p;
  gl_Position = vec4(p * 2.0 - 1.0, 0.0, 1.0);
}`;

const DOWN_FS = `
precision highp float;
in vec2 vUv;
uniform sampler2D uTex;
uniform vec2 uTexel;
out vec4 o;
void main() {
  vec2 d = uTexel * 0.75;
  o = 0.25 * (texture(uTex, vUv + vec2(-d.x, -d.y)) + texture(uTex, vUv + vec2(d.x, -d.y)) +
              texture(uTex, vUv + vec2(-d.x, d.y)) + texture(uTex, vUv + vec2(d.x, d.y)));
}`;

// A 9-tap Gaussian in 5 bilinear taps along uDir.
const BLUR_FS = `
precision highp float;
in vec2 vUv;
uniform sampler2D uTex;
uniform vec2 uDir;
out vec4 o;
void main() {
  vec4 c = texture(uTex, vUv) * 0.2270270270;
  c += (texture(uTex, vUv + uDir * 1.3846153846) + texture(uTex, vUv - uDir * 1.3846153846)) * 0.3162162162;
  c += (texture(uTex, vUv + uDir * 3.2307692308) + texture(uTex, vUv - uDir * 3.2307692308)) * 0.0702702703;
  o = c;
}`;

// The composite: the page behind (a dark radial wash), the scene over it, the glow added at three widths,
// a vignette and a little dither so the dark gradients do not band.
const COMPOSITE_FS = `
precision highp float;
in vec2 vUv;
uniform sampler2D uScene, uGlow, uB1, uB2;
uniform vec2 uRes;
uniform float uGlowGain;
out vec4 o;
float hash(vec2 p) { return fract(sin(dot(p, vec2(12.9898, 78.233))) * 43758.5453); }
void main() {
  vec2 q = vUv - vec2(0.5, 0.46);
  q.x *= uRes.x / uRes.y;
  float r = length(q);
  vec3 bg = mix(vec3(0.085, 0.088, 0.100), vec3(0.036, 0.038, 0.043), smoothstep(0.0, 0.95, r));
  bg += vec3(0.030, 0.024, 0.014) * exp(-r * r * 5.0);
  vec4 s = texture(uScene, vUv);
  vec3 c = bg * (1.0 - s.a) + s.rgb;
  vec3 g = texture(uGlow, vUv).rgb * 0.22 + texture(uB1, vUv).rgb * 0.85 + texture(uB2, vUv).rgb * 1.1;
  c += g * uGlowGain;
  c = c / (1.0 + max(c - 0.92, 0.0) * 0.9);
  c *= 1.0 - 0.32 * smoothstep(0.35, 1.05, r);
  c += (hash(gl_FragCoord.xy) - 0.5) / 255.0;
  o = vec4(c, 1.0);
}`;

// --- frame targets: the multisampled scene, its resolved textures, the glow chain ---------------------------
export function createTargets(gl) {
  const samples = Math.min(4, gl.getParameter(gl.MAX_SAMPLES) || 0);
  const down = compile(gl, FULL_VS, DOWN_FS);
  const blur = compile(gl, FULL_VS, BLUR_FS);
  const comp = compile(gl, FULL_VS, COMPOSITE_FS);
  const emptyVao = gl.createVertexArray();
  let W = 0, H = 0;
  let ms = null, msColour = null, msGlow = null, msDepth = null;
  const tex = {}, fbo = {}, sizes = {};

  function texture(w, h) {
    const t = gl.createTexture();
    gl.bindTexture(gl.TEXTURE_2D, t);
    gl.texImage2D(gl.TEXTURE_2D, 0, gl.RGBA8, w, h, 0, gl.RGBA, gl.UNSIGNED_BYTE, null);
    gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MIN_FILTER, gl.LINEAR);
    gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MAG_FILTER, gl.LINEAR);
    gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_WRAP_S, gl.CLAMP_TO_EDGE);
    gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_WRAP_T, gl.CLAMP_TO_EDGE);
    return t;
  }
  function target(t) {
    const f = gl.createFramebuffer();
    gl.bindFramebuffer(gl.FRAMEBUFFER, f);
    gl.framebufferTexture2D(gl.FRAMEBUFFER, gl.COLOR_ATTACHMENT0, gl.TEXTURE_2D, t, 0);
    return f;
  }
  function release() {
    [ms].forEach((f) => f && gl.deleteFramebuffer(f));
    [msColour, msGlow, msDepth].forEach((r) => r && gl.deleteRenderbuffer(r));
    Object.values(tex).forEach((t) => gl.deleteTexture(t));
    Object.values(fbo).forEach((f) => gl.deleteFramebuffer(f));
  }
  function resize(w, h) {
    if (w === W && h === H) { return; }
    release();
    W = w; H = h;
    const rb = (fmt) => {
      const r = gl.createRenderbuffer();
      gl.bindRenderbuffer(gl.RENDERBUFFER, r);
      if (samples > 1) { gl.renderbufferStorageMultisample(gl.RENDERBUFFER, samples, fmt, W, H); } else { gl.renderbufferStorage(gl.RENDERBUFFER, fmt, W, H); }
      return r;
    };
    ms = gl.createFramebuffer();
    gl.bindFramebuffer(gl.FRAMEBUFFER, ms);
    msColour = rb(gl.RGBA8); msGlow = rb(gl.RGBA8); msDepth = rb(gl.DEPTH_COMPONENT24);
    gl.framebufferRenderbuffer(gl.FRAMEBUFFER, gl.COLOR_ATTACHMENT0, gl.RENDERBUFFER, msColour);
    gl.framebufferRenderbuffer(gl.FRAMEBUFFER, gl.COLOR_ATTACHMENT1, gl.RENDERBUFFER, msGlow);
    gl.framebufferRenderbuffer(gl.FRAMEBUFFER, gl.DEPTH_ATTACHMENT, gl.RENDERBUFFER, msDepth);
    gl.drawBuffers([gl.COLOR_ATTACHMENT0, gl.COLOR_ATTACHMENT1]);
    const w2 = Math.max(1, W >> 1), h2 = Math.max(1, H >> 1), w4 = Math.max(1, W >> 2), h4 = Math.max(1, H >> 2);
    const w8 = Math.max(1, W >> 3), h8 = Math.max(1, H >> 3);
    tex.scene = texture(W, H); tex.glow = texture(W, H);
    tex.half = texture(w2, h2); tex.q = texture(w4, h4); tex.qb = texture(w4, h4); tex.e = texture(w8, h8); tex.eb = texture(w8, h8);
    Object.keys(tex).forEach((k) => { fbo[k] = target(tex[k]); });
    sizes.half = [w2, h2]; sizes.q = [w4, h4]; sizes.e = [w8, h8];
    gl.bindFramebuffer(gl.FRAMEBUFFER, null);
  }

  // Start a frame: the scene target bound, cleared.
  function begin() {
    gl.bindFramebuffer(gl.FRAMEBUFFER, ms);
    gl.viewport(0, 0, W, H);
    gl.clearBufferfv(gl.COLOR, 0, [0, 0, 0, 0]);
    gl.clearBufferfv(gl.COLOR, 1, [0, 0, 0, 0]);
    gl.depthMask(true);
    gl.clearBufferfv(gl.DEPTH, 0, [1]);
    gl.enable(gl.BLEND);
    gl.blendFunc(gl.ONE, gl.ONE_MINUS_SRC_ALPHA);
  }
  function pass(prog, src, dst, size, set) {
    gl.bindFramebuffer(gl.FRAMEBUFFER, dst);
    gl.viewport(0, 0, size[0], size[1]);
    gl.useProgram(prog.p);
    gl.activeTexture(gl.TEXTURE0);
    gl.bindTexture(gl.TEXTURE_2D, src);
    gl.uniform1i(prog.u.uTex, 0);
    set();
    gl.drawArrays(gl.TRIANGLES, 0, 3);
  }
  // End a frame: resolve, blur what glows, composite to the canvas.
  function end(glowGain) {
    gl.disable(gl.DEPTH_TEST);
    gl.disable(gl.BLEND);
    gl.bindFramebuffer(gl.READ_FRAMEBUFFER, ms);
    gl.readBuffer(gl.COLOR_ATTACHMENT0);
    gl.bindFramebuffer(gl.DRAW_FRAMEBUFFER, fbo.scene);
    gl.blitFramebuffer(0, 0, W, H, 0, 0, W, H, gl.COLOR_BUFFER_BIT, gl.NEAREST);
    gl.readBuffer(gl.COLOR_ATTACHMENT1);
    gl.bindFramebuffer(gl.DRAW_FRAMEBUFFER, fbo.glow);
    gl.blitFramebuffer(0, 0, W, H, 0, 0, W, H, gl.COLOR_BUFFER_BIT, gl.NEAREST);
    gl.bindVertexArray(emptyVao);
    pass(down, tex.glow, fbo.half, sizes.half, () => gl.uniform2f(down.u.uTexel, 1 / W, 1 / H));
    pass(down, tex.half, fbo.q, sizes.q, () => gl.uniform2f(down.u.uTexel, 1 / sizes.half[0], 1 / sizes.half[1]));
    pass(blur, tex.q, fbo.qb, sizes.q, () => gl.uniform2f(blur.u.uDir, 1 / sizes.q[0], 0));
    pass(blur, tex.qb, fbo.q, sizes.q, () => gl.uniform2f(blur.u.uDir, 0, 1 / sizes.q[1]));
    pass(down, tex.q, fbo.e, sizes.e, () => gl.uniform2f(down.u.uTexel, 1 / sizes.q[0], 1 / sizes.q[1]));
    pass(blur, tex.e, fbo.eb, sizes.e, () => gl.uniform2f(blur.u.uDir, 1 / sizes.e[0], 0));
    pass(blur, tex.eb, fbo.e, sizes.e, () => gl.uniform2f(blur.u.uDir, 0, 1 / sizes.e[1]));
    pass(blur, tex.e, fbo.eb, sizes.e, () => gl.uniform2f(blur.u.uDir, 2 / sizes.e[0], 0));
    pass(blur, tex.eb, fbo.e, sizes.e, () => gl.uniform2f(blur.u.uDir, 0, 2 / sizes.e[1]));
    gl.bindFramebuffer(gl.FRAMEBUFFER, null);
    gl.viewport(0, 0, W, H);
    gl.useProgram(comp.p);
    [tex.scene, tex.glow, tex.q, tex.e].forEach((t, i) => { gl.activeTexture(gl.TEXTURE0 + i); gl.bindTexture(gl.TEXTURE_2D, t); });
    gl.uniform1i(comp.u.uScene, 0); gl.uniform1i(comp.u.uGlow, 1); gl.uniform1i(comp.u.uB1, 2); gl.uniform1i(comp.u.uB2, 3);
    gl.uniform2f(comp.u.uRes, W, H);
    gl.uniform1f(comp.u.uGlowGain, glowGain);
    gl.drawArrays(gl.TRIANGLES, 0, 3);
    gl.bindVertexArray(null);
  }
  return { resize, begin, end, get size() { return [W, H]; } };
}

// --- the shape batch ---------------------------------------------------------------------------------------
// Per instance, 16 floats: geo (x0 y0 x1 y1), kind (r, kind, depth, glow), colour (r g b a), par (p0..p3).
//   rect      centre x0 y0, half size x1 y1, r corner radius. p0 style: 0 flat, 1 rod (lit as a cylinder
//             across its height), 2 rod with the chromatin coil (uCoil), 3 a band of the chromosome rod
//             (uRod, uCen: rounded at the chromosome's ends, pinched at the centromere, cut sharp in x so
//             neighbouring bands never show a seam). p1 hatching 0..1, p2 coil strength.
//   seg       from x0 y0 to x1 y1, r half width; p0 1 = lit as a tube.
//   disc      centre, r radius; p0 ring width (0 filled); p1 1 = lit as a sphere.
//   diamond, tri, pill, rings (two rings): the level glyphs of map.js, centre and r.
//   chevron   centre, r half height, p0 direction (+1 / -1).
//   envelope  centre, r radius: a translucent sphere seen as its rim.
// depth: -1..1, used only when a flush asks for the depth test.
const SHAPE_VS = `
layout(location = 0) in vec2 aQuad;
layout(location = 1) in vec4 aGeo;
layout(location = 2) in vec4 aKind;
layout(location = 3) in vec4 aCol;
layout(location = 4) in vec4 aPar;
uniform vec2 uView;
out vec2 vP;
flat out vec4 vGeo;
flat out vec4 vKind;
flat out vec4 vCol;
flat out vec4 vPar;
void main() {
  float kind = aKind.y, r = aKind.x;
  vec2 lo, hi;
  if (kind == 1.0) { lo = min(aGeo.xy, aGeo.zw) - r; hi = max(aGeo.xy, aGeo.zw) + r; }
  else if (kind == 0.0) { lo = aGeo.xy - aGeo.zw; hi = aGeo.xy + aGeo.zw; }
  else { float e = r * (kind == 5.0 ? 1.35 : kind == 7.0 ? 1.4 : 1.12); lo = aGeo.xy - e; hi = aGeo.xy + e; }
  lo -= 2.0; hi += 2.0;
  vec2 p = mix(lo, hi, aQuad);
  vP = p; vGeo = aGeo; vKind = aKind; vCol = aCol; vPar = aPar;
  gl_Position = vec4(p.x / uView.x * 2.0 - 1.0, 1.0 - p.y / uView.y * 2.0, aKind.z, 1.0);
}`;

const SHAPE_FS = `
precision highp float;
in vec2 vP;
flat in vec4 vGeo;
flat in vec4 vKind;
flat in vec4 vCol;
flat in vec4 vPar;
uniform vec4 uCoil;
uniform float uCoilMix;
uniform vec4 uRod;
uniform vec2 uCen;
layout(location = 0) out vec4 oCol;
layout(location = 1) out vec4 oGlow;
const vec3 L = vec3(-0.32, 0.72, 0.62);
float sdBox(vec2 p, vec2 b, float r) { vec2 q = abs(p) - b + r; return length(max(q, 0.0)) + min(max(q.x, q.y), 0.0) - r; }
float sdSeg(vec2 p, vec2 a, vec2 b) { vec2 pa = p - a, ba = b - a; float h = clamp(dot(pa, ba) / max(dot(ba, ba), 1e-6), 0.0, 1.0); return length(pa - ba * h); }
float sdTri(vec2 p, float r) {
  const float k = 1.7320508;
  p.y = -p.y + r * 0.25;
  p.x = abs(p.x) - r;
  p.y = p.y + r / k;
  if (p.x + k * p.y > 0.0) { p = vec2(p.x - k * p.y, -k * p.x - p.y) / 2.0; }
  p.x -= clamp(p.x, -2.0 * r, 0.0);
  return -length(p) * sign(p.y);
}
vec3 lit(vec3 col, vec3 n, float amb) {
  vec3 l = normalize(L);
  float dif = max(dot(n, l), 0.0);
  float spec = pow(max(dot(reflect(-l, n), vec3(0.0, 0.0, 1.0)), 0.0), 26.0);
  float rim = pow(1.0 - n.z, 3.0);
  return col * (amb + (1.0 - amb) * 1.15 * dif) + vec3(0.95, 0.9, 0.82) * spec * 0.30 + col * rim * 0.25;
}
void main() {
  float kind = vKind.y, r = vKind.x;
  vec2 c = vGeo.xy, p = vP - c;
  vec3 col = vCol.rgb;
  float d;
  float alphaMul = 1.0;
  if (kind == 0.0) {
    vec2 hb = vGeo.zw;
    if (vPar.x >= 3.0) {
      // A band of the chromosome rod: the rod's own outline, cut to this band's x range.
      float R = uRod.w, h = R;
      if (vP.x > uCen.x && vP.x < uCen.y) {
        float t = 1.0 - abs((vP.x - 0.5 * (uCen.x + uCen.y)) / max(0.5 * (uCen.y - uCen.x), 0.5));
        h = R * (1.0 - 0.55 * smoothstep(0.0, 1.0, t));
      }
      vec2 rc = vec2(0.5 * (uRod.x + uRod.y), uRod.z);
      vec2 rh = vec2(max(0.5 * (uRod.y - uRod.x), R), R);
      float dRod = sdBox(vP - rc, rh, R);
      d = max(dRod, abs(vP.y - uRod.z) - h);
      if (vP.x < c.x - hb.x || vP.x >= c.x + hb.x) { discard; }
      float ny = clamp((vP.y - uRod.z) / max(h, 1.0), -1.0, 1.0);
      if (vPar.z > 0.0) {
        float u = vP.x + (vP.y - uRod.z) * 0.85;
        float s = mix(sin((u / uCoil.x + uCoil.y) * 6.2831853), sin((u / uCoil.z + uCoil.w) * 6.2831853), uCoilMix);
        col *= 1.0 + 0.13 * s * vPar.z;
      }
      col = lit(col, vec3(0.0, -ny, sqrt(max(1.0 - ny * ny, 0.0))), 0.30);
    } else {
      d = sdBox(p, hb, min(r, min(hb.x, hb.y)));
      if (vPar.x >= 1.0) {
        float ny = clamp(p.y / max(hb.y, 1.0), -1.0, 1.0);
        vec3 base = col;
        if (vPar.x >= 2.0) {
          float u = vP.x + p.y * 0.85;
          float s = mix(sin((u / uCoil.x + uCoil.y) * 6.2831853), sin((u / uCoil.z + uCoil.w) * 6.2831853), uCoilMix);
          base *= 1.0 + 0.12 * s * vPar.z;
        }
        col = lit(base, vec3(0.0, -ny, sqrt(max(1.0 - ny * ny, 0.0))), 0.30);
      }
    }
    if (vPar.y > 0.0) {
      float hz = step(0.5, fract((vP.x - vP.y) / 7.0));
      col = mix(col, col * 0.45, hz * vPar.y);
    }
  } else if (kind == 1.0) {
    float s = sdSeg(vP, vGeo.xy, vGeo.zw);
    d = s - r;
    if (vPar.x >= 1.0) {
      float ny = clamp(s / max(r, 0.5), 0.0, 1.0);
      vec2 ab = normalize(vGeo.zw - vGeo.xy + 1e-6);
      float side = sign(dot(vec2(-ab.y, ab.x), vP - vGeo.xy));
      vec3 n = normalize(vec3(-ab.y * side * ny, ab.x * side * ny, sqrt(max(1.0 - ny * ny, 0.0))));
      n.y = -n.y;
      col = lit(col, n, 0.35);
    }
  } else if (kind == 2.0) {
    float l = length(p);
    d = vPar.x > 0.0 ? abs(l - r) - vPar.x * 0.5 : l - r;
    if (vPar.y >= 1.0) {
      vec2 q = p / max(r, 0.5);
      vec3 n = vec3(q.x, -q.y, sqrt(max(1.0 - dot(q, q), 0.0)));
      col = lit(col, n, 0.22);
    }
  } else if (kind == 3.0) {
    d = (abs(p.x) + abs(p.y) - r) * 0.7071;
  } else if (kind == 4.0) {
    d = sdTri(p, r * 0.92);
  } else if (kind == 5.0) {
    d = sdBox(p, vec2(1.3, 0.7) * r, 0.7 * r);
  } else if (kind == 6.0) {
    float dir = vPar.x;
    d = min(sdSeg(p, vec2(-0.5 * dir, -1.0) * r, vec2(0.5 * dir, 0.0) * r), sdSeg(p, vec2(0.5 * dir, 0.0) * r, vec2(-0.5 * dir, 1.0) * r)) - max(0.7, r * 0.2);
  } else if (kind == 7.0) {
    float rr = r * 0.72;
    d = min(abs(length(p - vec2(-0.56 * r, 0.0)) - rr), abs(length(p - vec2(0.56 * r, 0.0)) - rr)) - 0.85;
  } else {
    float l = length(p) / max(r, 1.0);
    d = length(p) - r;
    // A thin luminous rim with a faint falloff inside: the membrane seen edge-on, nearly clear face-on.
    alphaMul = 0.012 + 0.42 * pow(smoothstep(0.80, 1.0, l), 2.5) + 0.45 * exp(-pow((l - 0.993) * 70.0, 2.0));
  }
  float aa = max(length(fwidth(vP)) * 0.7071, 1e-3);
  float a = clamp(0.5 - d / aa, 0.0, 1.0) * vCol.a * alphaMul;
  if (a <= 0.002) { discard; }
  oCol = vec4(col * a, a);
  float g = vKind.w;
  oGlow = g > 0.0 ? vec4(col * g * a, 0.0) : vec4(0.0, 0.0, 0.0, a);
}`;

export function createShapes(gl) {
  const F = 16;
  const prog = compile(gl, SHAPE_VS, SHAPE_FS);
  let cap = 8192, data = new Float32Array(cap * F), n = 0;
  const vao = gl.createVertexArray();
  gl.bindVertexArray(vao);
  const quad = gl.createBuffer();
  gl.bindBuffer(gl.ARRAY_BUFFER, quad);
  gl.bufferData(gl.ARRAY_BUFFER, new Float32Array([0, 0, 1, 0, 0, 1, 1, 1]), gl.STATIC_DRAW);
  gl.enableVertexAttribArray(0);
  gl.vertexAttribPointer(0, 2, gl.FLOAT, false, 0, 0);
  const inst = gl.createBuffer();
  gl.bindBuffer(gl.ARRAY_BUFFER, inst);
  gl.bufferData(gl.ARRAY_BUFFER, data.byteLength, gl.DYNAMIC_DRAW);
  for (let i = 0; i < 4; i++) {
    gl.enableVertexAttribArray(1 + i);
    gl.vertexAttribPointer(1 + i, 4, gl.FLOAT, false, F * 4, i * 16);
    gl.vertexAttribDivisor(1 + i, 1);
  }
  gl.bindVertexArray(null);
  const uni = { coil: [8, 0, 80, 0], coilMix: 0, rod: [0, 0, 0, 1], cen: [-1, -1] };

  function push(x0, y0, x1, y1, r, kind, col, o) {
    if (n >= cap) {
      cap *= 2;
      const d2 = new Float32Array(cap * F);
      d2.set(data);
      data = d2;
      gl.bindBuffer(gl.ARRAY_BUFFER, inst);
      gl.bufferData(gl.ARRAY_BUFFER, data.byteLength, gl.DYNAMIC_DRAW);
    }
    const i = n * F;
    data[i] = x0; data[i + 1] = y0; data[i + 2] = x1; data[i + 3] = y1;
    data[i + 4] = r; data[i + 5] = kind; data[i + 6] = o && o.depth !== undefined ? o.depth : 0; data[i + 7] = (o && o.glow) || 0;
    data[i + 8] = col[0]; data[i + 9] = col[1]; data[i + 10] = col[2]; data[i + 11] = col[3] * (o && o.alpha !== undefined ? o.alpha : 1);
    data[i + 12] = (o && o.p0) || 0; data[i + 13] = (o && o.p1) || 0; data[i + 14] = (o && o.p2) || 0; data[i + 15] = (o && o.p3) || 0;
    n++;
  }
  const api = {
    get count() { return n; },
    uniforms: uni,
    // A rectangle by its corners (x, y, w, h), as the 2D canvas takes it.
    rect(x, y, w, h, col, o) { push(x + w / 2, y + h / 2, Math.abs(w) / 2, Math.abs(h) / 2, (o && o.radius) || 0, 0, col, o); },
    seg(x0, y0, x1, y1, width, col, o) { push(x0, y0, x1, y1, width / 2, 1, col, o); },
    disc(x, y, r, col, o) { push(x, y, 0, 0, r, 2, col, o); },
    glyph(kind, x, y, r, col, o) { push(x, y, 0, 0, r, kind, col, o); },
    chevron(x, y, r, dir, col, o) { push(x, y, 0, 0, r, 6, col, Object.assign({ p0: dir }, o)); },
    envelope(x, y, r, col, o) { push(x, y, 0, 0, r, 8, col, o); },
    // Draw what was pushed. view: [W, H] in CSS px. depth: use the depth test (and write depth).
    flush(view, depth) {
      if (!n) { return; }
      gl.useProgram(prog.p);
      gl.uniform2f(prog.u.uView, view[0], view[1]);
      gl.uniform4fv(prog.u.uCoil, uni.coil);
      gl.uniform1f(prog.u.uCoilMix, uni.coilMix);
      gl.uniform4fv(prog.u.uRod, uni.rod);
      gl.uniform2fv(prog.u.uCen, uni.cen);
      if (depth) { gl.enable(gl.DEPTH_TEST); gl.depthFunc(gl.LEQUAL); gl.depthMask(true); } else { gl.disable(gl.DEPTH_TEST); }
      gl.bindVertexArray(vao);
      gl.bindBuffer(gl.ARRAY_BUFFER, inst);
      gl.bufferSubData(gl.ARRAY_BUFFER, 0, data, 0, n * F);
      gl.drawArraysInstanced(gl.TRIANGLE_STRIP, 0, 4, n);
      gl.bindVertexArray(null);
      gl.disable(gl.DEPTH_TEST);
      n = 0;
    },
  };
  return api;
}

// --- the picking buffer --------------------------------------------------------------------------------------
// One RGBA8 target the size of the canvas with a depth buffer. pick(x, y, draw) clears it, lets draw() render
// ids (id + 1 packed in RGB, 0 is nothing) inside a one-pixel scissor, and reads that pixel back.
export function createPicker(gl) {
  let W = 0, H = 0, f = null, t = null, d = null;
  function resize(w, h) {
    if (w === W && h === H) { return; }
    W = w; H = h;
    if (f) { gl.deleteFramebuffer(f); gl.deleteTexture(t); gl.deleteRenderbuffer(d); }
    t = gl.createTexture();
    gl.bindTexture(gl.TEXTURE_2D, t);
    gl.texImage2D(gl.TEXTURE_2D, 0, gl.RGBA8, W, H, 0, gl.RGBA, gl.UNSIGNED_BYTE, null);
    gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MIN_FILTER, gl.NEAREST);
    gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MAG_FILTER, gl.NEAREST);
    d = gl.createRenderbuffer();
    gl.bindRenderbuffer(gl.RENDERBUFFER, d);
    gl.renderbufferStorage(gl.RENDERBUFFER, gl.DEPTH_COMPONENT24, W, H);
    f = gl.createFramebuffer();
    gl.bindFramebuffer(gl.FRAMEBUFFER, f);
    gl.framebufferTexture2D(gl.FRAMEBUFFER, gl.COLOR_ATTACHMENT0, gl.TEXTURE_2D, t, 0);
    gl.framebufferRenderbuffer(gl.FRAMEBUFFER, gl.DEPTH_ATTACHMENT, gl.RENDERBUFFER, d);
    gl.bindFramebuffer(gl.FRAMEBUFFER, null);
  }
  const px = new Uint8Array(4);
  function pick(x, y, draw) {
    if (!f || x < 0 || y < 0 || x >= W || y >= H) { return -1; }
    gl.bindFramebuffer(gl.FRAMEBUFFER, f);
    gl.viewport(0, 0, W, H);
    gl.enable(gl.SCISSOR_TEST);
    gl.scissor(x, H - 1 - y, 1, 1);
    gl.disable(gl.BLEND);
    gl.clearColor(0, 0, 0, 0);
    gl.clearDepth(1);
    gl.clear(gl.COLOR_BUFFER_BIT | gl.DEPTH_BUFFER_BIT);
    draw();
    gl.readPixels(x, H - 1 - y, 1, 1, gl.RGBA, gl.UNSIGNED_BYTE, px);
    gl.disable(gl.SCISSOR_TEST);
    gl.bindFramebuffer(gl.FRAMEBUFFER, null);
    return (px[0] | (px[1] << 8) | (px[2] << 16)) - 1;
  }
  return { resize, pick };
}
