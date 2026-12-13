// One instanced draw per visible scale. Each instance is a 3D capsule.
// The fragment shader reconstructs the curved surface, normal and depth.
(function () {
  'use strict';
  const S=window.PGPScales;
  const vertex=`#version 300 es
  layout(location=0) in vec3 startPoint;
  layout(location=1) in vec3 endPoint;
  layout(location=2) in float radius;
  layout(location=3) in vec3 pigment;
  uniform vec2 angle, viewport;
  uniform float zoom;
  uniform vec3 focus;
  out vec2 pixel;
  flat out vec3 a,b,ink;
  flat out float r;
  void main(){
    vec2 c=cos(angle),s=sin(angle);
    mat3 view=mat3(1.,0.,0.,0.,c.y,s.y,0.,-s.y,c.y)
             *mat3(c.x,0.,-s.x,0.,1.,0.,s.x,0.,c.x);
    a=view*(startPoint-focus)*zoom;
    b=view*(endPoint-focus)*zoom;
    r=radius*zoom;
    ink=pigment;
    vec2 corner=vec2(gl_VertexID&1,gl_VertexID>>1);
    pixel=mix(min(a.xy,b.xy)-r,max(a.xy,b.xy)+r,corner);
    gl_Position=vec4(pixel*viewport,0.,1.);
  }`;
  const fragment=`#version 300 es
  precision highp float;
  in vec2 pixel;
  flat in vec3 a,b,ink;
  flat in float r;
  uniform float opacity,cutDepth;
  out vec4 colour;
  void main(){
    vec3 d=b-a;
    float len=max(dot(d.xy,d.xy),1e-9);
    float t=dot(pixel-a.xy,d.xy)/len;
    vec2 q=pixel-a.xy-t*d.xy;
    float h=r*r-dot(q,q);
    if(h<0.)discard;
    float k=t+d.z*sqrt(h/(len*max(dot(d,d),1e-9)));
    vec3 axis=a+clamp(k,0.,1.)*d;
    q=pixel-axis.xy;
    h=r*r-dot(q,q);
    if(h<0.)discard;
    vec3 n=vec3(q,sqrt(h))/r;
    float z=axis.z+n.z*r;
    if(z>cutDepth)discard;
    gl_FragDepth=clamp(.5-z*.09,0.,1.);
    vec3 light=normalize(vec3(-.42,.74,.56));
    float diffuse=.32+.68*max(0.,dot(n,light));
    float edge=pow(1.-max(0.,n.z),2.);
    float sheen=pow(max(0.,dot(n,normalize(light+vec3(0.,0.,1.)))),24.);
    vec3 lit=ink*diffuse+vec3(.28,.49,.63)*edge+vec3(.55,.73,.78)*sheen;
    float haze=smoothstep(-1.4,.55,z);
    lit=mix(lit*.31+vec3(.012,.036,.075),lit,haze);
    colour=vec4(lit*opacity,opacity);
  }`;
  const mint=[.23,.94,.83], ice=[.31,.68,1], gold=[1,.65,.19];
  const palette=[[.22,.59,.82],[.10,.69,.63],[.52,.46,.86],[.21,.42,.76],[.38,.74,.92],[.66,.42,.81]];
  const mix=(a,b,t)=>a.map((v,i)=>v+(b[i]-v)*t);
  const origin=[0,0,0];
  function scene(cell,region,protein){
    const layers=Array.from({length:5},()=>({data:[],focus:origin}));
    function draw(i,a,b,r,c){layers[i].data.push(...a,...b,r,...c);}
    function curve(i,point,start,end,r,c,count){
      let a=point(start);
      for(let j=1;j<=count;j++){
        const b=point(start+(end-start)*j/count);
        draw(i,a,b,r,c);
        a=b;
      }
    }
    const territories=S.territories(cell,region?.chr.n);
    let bound=0;
    for(const {xyz} of cell.chains)for(let j=0;j<xyz.length;j+=3){
      bound=Math.max(bound,Math.hypot(xyz[j],xyz[j+1],xyz[j+2]));
    }
    // Both copies highlight together. The entry flight approaches their
    // shared centre and never infers the homolog that carries a finding.
    let n=0;
    layers[0].focus=[0,0,0];
    cell.chains.forEach((chain,index)=>{
      const active=territories.selected.includes(chain);
      const colour=active ? gold : palette[Math.floor(index/2)%palette.length];
      const breaks=new Set(chain.breaks);
      let last,previous;
      for(let j=0;j<chain.xyz.length;j+=3){
        if(breaks.has(j/3))last=previous=null;
        const p=chain.xyz.slice(j,j+3).map(x=>x/bound*1.01);
        if(active){n++; p.forEach((x,k)=>layers[0].focus[k]+=x);}
        // Rounded links through the local bin centres, using a quadratic
        // curve between consecutive midpoints. No genomic interpolation.
        if(last){
          const a=previous?mix(previous,last,.5):last;
          const b=j+3<chain.xyz.length && !breaks.has(1+j/3)?mix(last,p,.5):p;
          const path=t=>mix(mix(a,last,t),mix(last,b,t),t);
          curve(0,path,0,1,active?.016:.008,colour,4);
        }
        previous=last;
        last=p;
      }
    });
    if(n)layers[0].focus=layers[0].focus.map(x=>x/n);
    if(!region)return layers;
    const {chr,bands,band,anchor,span,exons,pins}=region;
    // Schematic ideogram, then a magnified coordinate ruler. Distance
    // along each x axis is linear in report bases, independent of hg19.
    function chromosome(t){
      return [(t-.5)*2.14,.16*Math.sin(5.6*t-1),.21*Math.cos(4.9*t)];
    }
    for(const b of bands.length ? bands : [{s:0,e:chr.len}]){
      const stain=b.stain||'';
      const colour=b===band ? gold : stain==='acen' ? [.73,.45,.96] :
        mix([.54,.9,1],[.09,.31,.51],(Number(stain.replace('gpos',''))||0)/100);
      const start=b.s/chr.len,end=b.e/chr.len;
      const width=stain==='acen'?.054:.099;
      curve(1,chromosome,start,end,width,colour,Math.ceil((end-start)*110));
    }
    layers[1].focus=chromosome(anchor/chr.len);
    const scope=band || {s:0,e:chr.len};
    const bp=(x,range)=>(x-range.s)/(range.e-range.s);
    function arc(t){return [(t-.5)*2.18,.13*Math.cos(5*t),.22*Math.sin(t*5)];}
    curve(2,arc,0,1,.025,mint,120);
    for(let i=0;i<=100;i++){
      const p=arc(i/100), h=i%10 ? .035 : .095;
      draw(2,p,[p[0],p[1]-h,p[2]],.005,ice);
    }
    const centre=arc(bp(anchor,scope));
    draw(2,centre,[centre[0],centre[1]+.22,centre[2]],.009,gold);
    draw(2,centre,centre,.053,gold);
    layers[2].focus=centre;
    const gene=t=>[(t-.5)*2.15,.08*Math.sin(7*t),.12*Math.cos(6*t)];
    curve(3,gene,0,1,.012,ice,120);
    for(const [s,e] of exons){
      const lo=bp(s,span),hi=bp(e,span);
      curve(3,gene,lo,hi,.053,mint,Math.ceil((hi-lo)*100));
    }
    if(region.interval){
      const lo=bp(region.interval.s,span),hi=bp(region.interval.e,span);
      const rail=t=>{const [x,y,z]=gene(t);return [x,y+.16,z];};
      curve(3,rail,lo,hi,.014,gold,Math.max(1,Math.ceil((hi-lo)*100)));
      for(const t of [lo,hi])draw(3,gene(t),rail(t),.007,gold);
    }
    for(const pin of pins){
      const p=gene(bp(pin.s,span)), head=[p[0],p[1]+.23,p[2]];
      draw(3,p,head,.007,gold);
      draw(3,head,head,.042,gold);
    }
    layers[3].focus=gene(bp(anchor,span));
    if(protein){
      const {ref,change}=protein;
      const centre=[0,1,2].map(k=>{
        const axis=ref.points.map(p=>p[k]);
        return (Math.min(...axis)+Math.max(...axis))/2;
      });
      const norm=ref.points.map(p=>centre.map((v,k)=>p[k]-v));
      const scale=1.02/Math.max(1,...norm.map(p=>Math.hypot(...p)));
      const points=norm.map(p=>p.map(x=>x*scale));
      const colours=score=>score>=90?ice:score>=70?mint:score>=50?[.91,.72,.42]:[.62,.45,.81];
      const ribbon=window.PGPProtein.ribbon(ref);
      const project=p=>p.map((x,k)=>(x-centre[k])*scale);
      for(const [a,b,radius,score] of ribbon)draw(4,project(a),project(b),radius*scale,colours(score));
      if(!ribbon.length)for(let i=0;i<points.length;i++){
        const c=colours(ref.points[i][3]);
        const p=points[i],q=points[i+1];
        if(q && Math.hypot(...p.map((x,k)=>x-q[k]))<=4.5*scale)draw(4,p,q,.74*scale,c);
      }
      const p=points[change.at];
      draw(4,p,p,2.12*scale,gold);
      layers[4].focus=p;
      layers[4].residues={points,scale,at:change.at};
      // Reserve one final instance for the movable cursor.
      draw(4,p,p,0,[1,1,1]);
    }
    return layers;
  }
  function renderer(canvas,lost){
    const gl=canvas.getContext('webgl2',{alpha:true,depth:true,antialias:true});
    if(!gl)return null;
    const program=gl.createProgram();
    function shader(type,source){
      const sh=gl.createShader(type);
      gl.shaderSource(sh,source);
      gl.compileShader(sh);
      gl.attachShader(program,sh);
      gl.deleteShader(sh);
    }
    shader(gl.VERTEX_SHADER,vertex);
    shader(gl.FRAGMENT_SHADER,fragment);
    gl.linkProgram(program);
    let layers=[],closed=false;
    const release=()=>gl.getExtension('WEBGL_lose_context')?.loseContext();
    if(!gl.getProgramParameter(program,gl.LINK_STATUS)){release();return null;}
    const loc={};
    for(const key of ['viewport','angle','focus','zoom','opacity','cutDepth'])loc[key]=gl.getUniformLocation(program,key);
    gl.useProgram(program);
    gl.enable(gl.DEPTH_TEST);
    gl.enable(gl.BLEND);
    gl.blendFunc(gl.ONE,gl.ONE_MINUS_SRC_ALPHA);
    function clear(){for(const layer of layers)gl.deleteBuffer(layer.buffer);}
    function set(cell,region,protein){
      clear();
      layers=scene(cell,region,protein).map(({focus,data,residues})=>{
        const buffer=gl.createBuffer();
        gl.bindBuffer(gl.ARRAY_BUFFER,buffer);
        gl.bufferData(gl.ARRAY_BUFFER,new Float32Array(data),gl.STATIC_DRAW);
        return {buffer,focus,count:data.length/10,residues};
      });
    }
    function probe(at,cut){
      const layer=layers[4];
      if(!layer?.residues)return;
      const {points,scale,at:site}=layer.residues;
      layer.cut=cut && points[at];
      layer.cursor=Boolean(points[at]) && at!==site;
      if(!layer.cursor)return;
      const p=points[at];
      gl.bindBuffer(gl.ARRAY_BUFFER,layer.buffer);
      gl.bufferSubData(gl.ARRAY_BUFFER,(layer.count-1)*40,new Float32Array([...p,...p,1.64*scale,.98,.97,1]));
    }
    function frame(camera,yaw,pitch,zoom){
      const w=canvas.width,h=canvas.height,unit=Math.min(w*.82,h*.88);
      gl.viewport(0,0,w,h);
      gl.clear(gl.COLOR_BUFFER_BIT|gl.DEPTH_BUFFER_BIT);
      gl.uniform2f(loc.viewport,unit/w,unit/h);
      gl.uniform2f(loc.angle,yaw,pitch);
      layers.forEach(({buffer,count,focus,cut,residues,cursor},i)=>{
        const pose=S.pose(camera,i);
        if(pose.alpha<.001 || !count)return;
        gl.clear(gl.DEPTH_BUFFER_BIT);
        gl.uniform1f(loc.opacity,pose.alpha);
        const scale=pose.scale*zoom*(cut?3:i>0 && i<4?Math.min(1.42,.89*w/h):1);
        gl.uniform1f(loc.zoom,scale);
        gl.uniform1f(loc.cutDepth,cut?2.25*residues.scale*scale:1000);
        // Approach the unsmoothed reference site as the protein resolves.
        // At rest it is the pivot, including during manual orbit and zoom.
        const approach=residues?pose.alpha:Math.max(0,Math.min(1,camera-i));
        gl.uniform3fv(loc.focus,cut||mix(origin,focus,approach));
        gl.bindBuffer(gl.ARRAY_BUFFER,buffer);
        let offset=0;
        [3,3,1,3].forEach((size,index)=>{
          gl.enableVertexAttribArray(index);
          gl.vertexAttribPointer(index,size,gl.FLOAT,false,40,offset);
          gl.vertexAttribDivisor(index,1);
          offset+=size*4;
        });
        gl.drawArraysInstanced(gl.TRIANGLE_STRIP,0,4,count-(residues && !cursor?1:0));
      });
      const protein=layers[4];
      return camera===4 && !!protein?.residues && !(protein.cut && protein.cursor);
    }
    canvas.addEventListener('webglcontextlost',()=>{if(!closed)lost();});
    return {set,frame,probe,dispose(){closed=true;clear();gl.deleteProgram(program);release();}};
  }
  window.PGPSpace=renderer;
}());
