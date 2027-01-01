// Orthographic, depth-tested C-alpha viewer. Rotate the reference, leaving
// the genomic variant and the evidence card fixed. No continuous animation.
(function () {
  'use strict';
  const vertex = `#version 300 es
    layout(location=0) in vec3 position;
    layout(location=1) in vec3 normal;
    layout(location=2) in float confidence;
    uniform vec3 centre;
    uniform vec3 scale;
    uniform vec2 angles;
    uniform bool cutaway;
    out vec3 n;
    out float score;
    out float depth;
    void main() {
      vec2 c=cos(angles), s=sin(angles);
      mat3 yaw=mat3(c.x,0.,-s.x, 0.,1.,0., s.x,0.,c.x);
      mat3 pitch=mat3(1.,0.,0., 0.,c.y,s.y, 0.,-s.y,c.y);
      mat3 rotation=pitch*yaw;
      n=rotation*normal;
      score=confidence;
      vec3 p=rotation*(position-centre);
      depth=p.z*scale.z;
      // Centre the marked residue and clip the foreground just in front
      // of its sphere, so an interior site cannot hide behind another fold.
      float z = cutaway ? (p.z-2.)*scale.z - 1. : depth;
      gl_Position=vec4(p.xy*scale.xy,z,1.);
    }`;
  const fragment = `#version 300 es
    precision highp float;
    in vec3 n;
    in float score;
    in float depth;
    out vec4 colour;
    void main() {
      vec3 normal=normalize(n);
      vec3 light=normalize(vec3(-.5,.7,1.));
      vec3 pigment = score < 0. ? vec3(1.,.58,.09) :
        score >= 90. ? vec3(.21,.55,.98) :
        score >= 70. ? vec3(.24,.88,.86) :
        score >= 50. ? vec3(.89,.77,.55) : vec3(.64,.54,.68);
      float spec=pow(max(0.,dot(normal,normalize(light+vec3(0.,0.,1.)))),24.);
      vec3 lit=pigment*(.39+.67*max(dot(normal,light),0.))+.28*spec;
      colour=vec4(mix(lit,vec3(.03,.07,.11),clamp(.1+depth*.47,0.,.6)),1.);
    }`;

  window.PGPOrbit = function (canvas, ref, index, unavailable, describe) {
    const gl = canvas.getContext('webgl2', { antialias: true, depth: true, alpha: false });
    if (!gl) return null;
    const program = gl.createProgram();
    for (const [type, source] of [[gl.VERTEX_SHADER, vertex],[gl.FRAGMENT_SHADER, fragment]]) {
      const shader = gl.createShader(type);
      gl.shaderSource(shader, source);
      gl.compileShader(shader);
      gl.attachShader(program, shader);
      gl.deleteShader(shader);
    }
    gl.linkProgram(program);
    function release() {
      gl.deleteProgram(program);
      if (!gl.isContextLost()) gl.getExtension('WEBGL_lose_context')?.loseContext();
    }
    if (!gl.getProgramParameter(program, gl.LINK_STATUS)) { release(); return null; }
    gl.useProgram(program);
    gl.enable(gl.DEPTH_TEST);
    gl.clearColor(.035,.075,.116,1);
    const buffer = gl.createBuffer();
    gl.bindBuffer(gl.ARRAY_BUFFER, buffer);
    const mesh = window.PGPProtein.geometry(ref.points, index);
    gl.bufferData(gl.ARRAY_BUFFER, mesh, gl.STATIC_DRAW);
    for (const [i,n] of [[0,3],[1,3],[2,1]]) {
      gl.vertexAttribPointer(i,n,gl.FLOAT,false,28,i*12);
      gl.enableVertexAttribArray(i);
    }
    const location = key => gl.getUniformLocation(program, key);
    const pivot = location('centre'), angles = location('angles'), scale = location('scale');
    const cutaway = location('cutaway');
    const target = ref.points[index].slice(0,3);
    const centre = [0,1,2].map(k => {
      const axis = ref.points.map(p => p[k]);
      return (Math.max(...axis) + Math.min(...axis)) / 2;
    });
    const radius = 2 + Math.max(...ref.points.map(p =>
      Math.hypot(p[0]-centre[0],p[1]-centre[1],p[2]-centre[2])));
    let yaw = -.4, pitch = .24, zoom = 1, focus = false, drag, frame = 0;
    // Fit the actual projection, including long, thin chains that would
    // occupy very little of a landscape viewport inside a bounding sphere.
    function fit(w,h) {
      const c = Math.cos(yaw), s = Math.sin(yaw), u = Math.cos(pitch), v = Math.sin(pitch);
      let width = 0, height = 0;
      for (const point of ref.points) {
        const x = point[0]-centre[0], y = point[1]-centre[1], z = point[2]-centre[2];
        width = Math.max(width, Math.abs(c*x+s*z));
        height = Math.max(height, Math.abs(u*y-v*(c*z-s*x)));
      }
      return Math.min(w/(width+2),h/(height+2));
    }
    function draw() {
      frame = 0;
      const dpr = Math.min(window.devicePixelRatio || 1, 2);
      const w = Math.round(canvas.clientWidth*dpr), h = Math.round(canvas.clientHeight*dpr);
      if (!w || !h) return;
      if (canvas.width !== w || canvas.height !== h) { canvas.width=w; canvas.height=h; }
      const size = .92*zoom*(focus ? Math.min(w,h)/Math.min(radius,14) : fit(w,h));
      gl.viewport(0,0,w,h);
      gl.clear(gl.COLOR_BUFFER_BIT | gl.DEPTH_BUFFER_BIT);
      gl.uniform1i(cutaway, focus ? 1 : 0);
      gl.uniform3fv(pivot,focus ? target : centre);
      gl.uniform3f(scale,size/w,size/h,-.48/radius);
      gl.uniform2f(angles,yaw,pitch);
      gl.drawArrays(gl.TRIANGLES,0,mesh.length/7);
    }
    function schedule() { if (!frame) frame = requestAnimationFrame(draw); }
    function act(action) {
      switch (action) {
        case 'left': yaw -= .22; break;
        case 'right': yaw += .22; break;
        case 'up': pitch -= .22; break;
        case 'down': pitch += .22; break;
        case 'in': zoom = Math.min(zoom*1.3,12); break;
        case 'out': zoom = Math.max(zoom/1.3,.4); break;
        case 'site': focus=true; zoom=1; break;
        case 'all': focus=false; zoom=1; yaw=-.4; pitch=.24; break;
        default: return false;
      }
      if (action === 'site' || action === 'all') describe(focus);
      schedule();
      return true;
    }
    const events = new AbortController();
    function listen(name, handler) { canvas.addEventListener(name, handler, {signal:events.signal}); }
    listen('keydown', e => {
      if (e.ctrlKey || e.altKey || e.metaKey) return;
      const key = {ArrowLeft:'left',ArrowRight:'right',ArrowUp:'up',ArrowDown:'down',
        '+':'in','=':'in','-':'out',Home:'all',End:'site'}[e.key];
      if (act(key)) e.preventDefault();
    });
    listen('pointerdown', e => {
      if (!e.isPrimary || e.button !== 0) return;
      canvas.setPointerCapture(e.pointerId);
      drag = {x:e.clientX,y:e.clientY,yaw,pitch};
    });
    listen('pointermove', e => {
      if (!drag || !canvas.hasPointerCapture(e.pointerId)) return;
      yaw = drag.yaw + (e.clientX-drag.x)*.012;
      pitch = drag.pitch + (e.clientY-drag.y)*.012;
      schedule();
    });
    listen('lostpointercapture', () => { drag = null; });
    listen('webglcontextlost', unavailable);
    const resize = new ResizeObserver(schedule);
    describe(focus);
    resize.observe(canvas);
    schedule();
    return { act, dispose() {
      events.abort();
      cancelAnimationFrame(frame);
      resize.disconnect();
      gl.deleteBuffer(buffer);
      release();
    } };
  };
}());
