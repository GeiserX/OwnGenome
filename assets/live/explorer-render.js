// One instanced draw for the ideograms and finding markers. Positions are
// relative to the longest reference chromosome, never absolute floats in bp.
(function () {
  'use strict';
  const vertex = `#version 300 es
    layout(location = 0) in vec4 band;
    layout(location = 1) in vec4 shape;
    uniform vec2 size;
    uniform float columns;
    uniform float highlight;
    out vec2 uv;
    out float endDistance;
    flat out vec4 meta;
    void main() {
      vec2 corner = vec2(gl_VertexID & 1, gl_VertexID >> 1);
      float cell = size.x / columns;
      float selected = float(band.x == highlight);
      float halfWidth = min(cell * 0.29, 13.0);
      bool mark = shape.z > 0.;
      float x = cell * (band.x + .5);
      float top = mix(band.y, band.z, corner.y) * (size.y - 24.);
      endDistance = min(top, shape.x * (size.y - 24.) - top) / halfWidth;
      top += 12.;
      uv = corner * 2. - 1.;
      if (mark) {
        x += (uv.x * shape.z);
        top += uv.y * shape.z;
      } else {
        x += uv.x * halfWidth;
      }
      meta = vec4(band.w, shape.z, selected, shape.w);
      gl_Position = vec4(2.*x/size.x-1., 1.-2.*top/size.y, 0., 1.);
    }`;
  const fragment = `#version 300 es
    precision highp float;
    in vec2 uv;
    in float endDistance;
    flat in vec4 meta;
    out vec4 colour;
    void main() {
      if (meta.y > 0.) {
        float d = length(uv);
        if (d > 1.) discard;
        vec3 gold = vec3(1.,.78,.39);
        colour = vec4(d < .54 ? gold : d < .72 ? vec3(.06,.12,.17) :
          mix(gold, vec3(.18,.23,.27), 1.-meta.w), 1.);
        return;
      }
      float radius = meta.x < 0. ? .57 + abs(uv.y)*.43 : 1.;
      float cap = max(0., 1. - endDistance);
      if (dot(vec2(uv.x, cap), vec2(uv.x, cap)) > 1.) discard;
      float x = uv.x / radius;
      if (abs(x) > 1.) discard;
      float light = sqrt(max(0., 1.-x*x));
      vec3 base = mix(vec3(.28,.49,.64),vec3(.60,.93,.93),max(0.,meta.x));
      if (meta.x < 0.) base = vec3(.55,.48,.80);
      base += vec3(.13,.16,.13)*meta.z;
      colour = vec4(base*(.55+.43*light-.14*x)+.09*pow(max(0.,1.-abs(x+.45)),5.),1.);
    }`;

  function gpu(gl) {
    const program = gl.createProgram();
    for (const [type, source] of [[gl.VERTEX_SHADER, vertex], [gl.FRAGMENT_SHADER, fragment]]) {
      const shader = gl.createShader(type);
      gl.shaderSource(shader, source);
      gl.compileShader(shader);
      gl.attachShader(program, shader);
      gl.deleteShader(shader);
    }
    gl.linkProgram(program);
    if (!gl.getProgramParameter(program, gl.LINK_STATUS)) {
      gl.deleteProgram(program);
      gl.getExtension('WEBGL_lose_context')?.loseContext();
      return null;
    }
    gl.useProgram(program);
    const buffer = gl.createBuffer();
    gl.bindBuffer(gl.ARRAY_BUFFER, buffer);
    for (let i = 0; i < 2; i++) {
      gl.enableVertexAttribArray(i);
      gl.vertexAttribPointer(i, 4, gl.FLOAT, false, 32, i * 16);
      gl.vertexAttribDivisor(i, 1);
    }
    const uniform = name => gl.getUniformLocation(program, name);
    const size = uniform('size'), columns = uniform('columns'), highlight = uniform('highlight');
    return {
      draw(w, h, count, active, data) {
        gl.viewport(0, 0, gl.drawingBufferWidth, gl.drawingBufferHeight);
        gl.clear(gl.COLOR_BUFFER_BIT);
        gl.uniform2f(size, w, h);
        gl.uniform1f(columns, count);
        gl.uniform1f(highlight, active);
        gl.bufferData(gl.ARRAY_BUFFER, data, gl.DYNAMIC_DRAW);
        gl.drawArraysInstanced(gl.TRIANGLE_STRIP, 0, 4, data.length / 8);
      },
      dispose() {
        gl.deleteBuffer(buffer);
        gl.deleteProgram(program);
      }
    };
  }

  function flat(ctx) {
    return {
      draw(w, h, count, active, data) {
        ctx.setTransform(ctx.canvas.width / w, 0, 0, ctx.canvas.height / h, 0, 0);
        ctx.clearRect(0, 0, w, h);
        for (let i = 0; i < data.length; i += 8) {
          const x = (data[i] + .5) * w / count, y = 12 + (h-24) * data[i+1], radius = data[i+6];
          if (radius) {
            ctx.beginPath();
            ctx.arc(x, y, radius - 1, 0, Math.PI * 2);
            ctx.strokeStyle = '#101c29';
            ctx.fillStyle = '#ffca68';
            ctx.fill();
            ctx.stroke();
          } else {
            const b = data[i+3], width = Math.min(26, w / count * .58) * (b < 0 ? .65 : 1);
            ctx.fillStyle = b < 0 ? '#a290ce' : b > .5 ? '#91d5dc' : '#55879c';
            ctx.fillRect(x-width/2, y, width, 12 + (h-24) * data[i+2] - y);
          }
        }
      },
      dispose() {}
    };
  }

  const shades = { gneg: .95, gpos25: .72, gpos50: .48, gpos75: .24, gpos100: 0, acen: -1 };
  window.PGPExplorerPlot = function (box, model) {
    const canvas = () => window.PGPUI.el('canvas', { 'aria-hidden': 'true' });
    let surface = canvas(), frame = 0, renderer;
    box.appendChild(surface);
    function fallback() {
      const next = canvas();
      surface.replaceWith(next);
      surface = next;
      renderer = flat(surface.getContext('2d'));
      surface.dataset.renderer = 'canvas';
    }
    const events = new AbortController();
    const gl = surface.getContext('webgl2', { depth: false, antialias: true });
    if (gl) renderer = gpu(gl);
    if (!renderer) fallback();
    else {
      surface.dataset.renderer = 'webgl2';
      surface.addEventListener('webglcontextlost', () => {
        renderer.dispose();
        fallback();
        schedule();
      }, { once: true, signal: events.signal });
    }
    const n = model.chroms.length, max = Math.max(...model.chroms.map(c => c.len));
    const base = window.PGPExplorerData.bands(model).flatMap(b =>
      [b.column, b.start, b.end, shades[b.stain] ?? .35, model.chroms[b.column].len / max, 0, 0, 0]);
    const markers = new Map();
    let data = new Float32Array(base), focus = -1, hover = -1;
    function draw() {
      frame = 0;
      const w = surface.clientWidth, h = surface.clientHeight;
      if (!w || !h) return;
      const dpr = Math.min(2, window.devicePixelRatio || 1);
      if (surface.width !== Math.round(w * dpr)) surface.width = Math.round(w * dpr);
      if (surface.height !== Math.round(h * dpr)) surface.height = Math.round(h * dpr);
      renderer.draw(w, h, n, hover < 0 ? focus : hover, data);
    }
    function schedule() {
      if (!frame) frame = requestAnimationFrame(draw);
    }
    const observer = new ResizeObserver(schedule);
    observer.observe(box);
    return {
      highlight(i) { hover = i; schedule(); },
      hit(chrom, clientY) {
        const points = markers.get(chrom);
        if (!points) return null;
        const rect = surface.getBoundingClientRect();
        const scale = max / (rect.height - 24);
        const bp = (clientY - rect.top - 12) * scale;
        const [a, b] = window.PGPExplorerData.region(points.positions, bp - 10*scale, bp + 10*scale);
        let nearest = null, distance = Infinity;
        for (let i = a; i < b; i++) {
          const delta = Math.abs(points.positions[i] - bp);
          if (delta < distance) { nearest = points.rows[i]; distance = delta; }
        }
        return nearest;
      },
      update(rows, selected) {
        markers.clear();
        const centre = row => row.pos ? row.pos - .5 : (row.s + row.e) / 2;
        for (const row of rows) {
          if (!markers.has(row.chrom)) markers.set(row.chrom, { rows: [] });
          markers.get(row.chrom).rows.push(row);
        }
        for (const points of markers.values()) {
          points.rows.sort((a, b) => centre(a) - centre(b));
          points.positions = points.rows.map(centre);
        }
        const values = base.slice();
        focus = -1;
        function mark(row, on) {
          const y = centre(row) / max;
          values.push(model.by[row.chrom], y, y, 0, 0, 0, on ? 10 : 5, on ? 1 : 0);
        }
        rows.forEach(r => { if (r !== selected) mark(r, false); });
        if (selected) {
          focus = model.by[selected.chrom];
          mark(selected, true);
        }
        data = new Float32Array(values);
        schedule();
      },
      dispose() {
        events.abort();
        observer.disconnect();
        cancelAnimationFrame(frame);
        renderer.dispose();
        if (gl && !gl.isContextLost()) gl.getExtension('WEBGL_lose_context')?.loseContext();
      }
    };
  };
}());
