// A single focusable viewport. Only rows from the already open report are
// selectable, including during playback. Closing releases all GPU state.
(function(){
  'use strict';
  const {el,add}=window.PGPUI;
  const S=window.PGPScales,P=window.PGPProtein;
  const names=['Nucleus','Chromosome','Band','Gene','Protein'];
  const cellWarning='A model of one cell from a different person (GM12878), not your nucleus. Territories differ from cell to cell.';
  const source='Dip-C · GM12878 cell 5 · GEO GSM3314363 · Tan et al., Science 361, 924–928 (2018), doi:10.1126/science.aat5641. '+
    'Hickit, hg19, averaged over 500 kb. GEO imposes no restrictions on reuse. Submitter rights may apply. '+
    'No personal coordinates are placed on the cell. The chromosome colours identify pairs. Gold highlights both copies of the selected chromosome.';
  const proteinCredit='AlphaFold DB v6 · Google DeepMind and EMBL-EBI · CC BY 4.0. Reference backbone. Proximity does not establish contact or a functional site.';
  const node=(tag,name,text)=>el(tag,{'class':'gx-'+name},text);
  function button(label,handler){
    const b=el('button',{type:'button'},label);
    b.addEventListener('click',handler);
    return b;
  }
  function svg(tag,attrs){
    const element=document.createElementNS('http://www.w3.org/2000/svg',tag);
    for(const [k,v] of Object.entries(attrs))element.setAttribute(k,v);
    return element;
  }
  const fmt=n=>n.toLocaleString('en-US');
  // Two synchronized one-dimensional tracks. Keep reads absent unless a
  // verified source supplies the same half-open interval in this assembly.
  function tracks(host,r,record,level){
    host.replaceChildren();
    const range=level===1 ? {s:0,e:r.chr.len} : level===2 && r.band ? r.band : r.span;
    const x=v=>Math.round(940*(v-range.s)/(range.e-range.s))+30;
    const plot=svg('svg',{viewBox:'0 0 1000 74','aria-hidden':true});
    function rect(a,b,y,h,fill){
      const start=Math.max(range.s,a),end=Math.min(range.e,b);
      if(end>start)add(plot,svg('rect',{x:x(start),y,width:Math.max(2,x(end)-x(start)),height:h,fill,rx:2}));
    }
    rect(range.s,range.e,39,3,'#6990b0');
    if(level===1){
      for(const b of r.bands)rect(b.s,b.e,29,23,b===r.band?'#ffd092':b.stain==='gneg'?'#afd7ee':'#436687');
    }else for(const [a,b] of r.exons)rect(a,b,27,26,'#6ee8d5');
    if(level!==0 && r.interval)rect(r.interval.s,r.interval.e,9,10,'#ffcb71');
    if(level!==0)for(const pin of r.pins){
      if(pin.s<range.s || pin.s>=range.e)continue;
      add(plot,svg('path',{'data-variant-pin':'',d:'M'+x(pin.s)+' 8v55',stroke:'#ffcb71','stroke-width':4}));
    }
    const ruler=add(node('div','ruler'),el('span',{},fmt(range.s+1)),el('span',{},fmt(range.e-range.s)+' bp'),el('span',{},fmt(range.e)));
    const measure=el('output',{},'Choose two positions on the ruler to measure.');
    const cursor=svg('line',{y1:4,y2:69,stroke:'#fff','stroke-width':2});
    add(plot,cursor);
    let first;
    const slider=el('input',{type:'range',min:range.s+1,max:range.e,value:Math.min(range.e,r.anchor+1),'aria-label':'Base position'});
    function read(){
      const bp=Number(slider.value);
      const point=x(bp-1);
      cursor.setAttribute('x1',point);
      cursor.setAttribute('x2',point);
      measure.textContent=r.chr.n+' · '+fmt(bp)+(first===undefined?' bp':' · '+fmt(Math.abs(bp-first))+' bp from '+fmt(first));
    }
    slider.addEventListener('input',read);
    function probe(e){
      const box=plot.getBoundingClientRect();
      const fraction=((e.clientX-box.left)*1000/box.width-30)/940;
      slider.value=range.s+1+Math.round(fraction*(range.e-range.s-1));
      read();
    }
    plot.addEventListener('pointermove',probe);
    plot.addEventListener('pointerdown',e=>{probe(e);first=Number(slider.value);read();});
    const mark=button('Mark start',()=>{first=Number(slider.value);read();});
    read();
    add(host,node('div','kicker','EXPERT · LINKED TRACKS'),node('h4','track-title',level===1?'Cytobands':'Local interval · '+(r.exons.length?'exon union':'no exon annotation')),
      plot,ruler,slider,add(node('div','ruler'),mark,measure));
    if(level!==0)add(host,node('p','read-note',record.teaching?'Gold · rs1800562. Public teaching case.':r.pins.length+' visible variant start(s) in the selected locus. Reads unavailable.'));
  }

  function residues(host,protein,records,build,select){
    const {ref,change}=protein;
    const n=ref.points.length;
    const x=i=>Math.round((i+.5)*1000/n);
    const profile=svg('svg',{viewBox:'0 0 1000 164','aria-hidden':true});
    const chart=svg('path',{fill:'#427ba4'});
    chart.setAttribute('d','M0 162 '+ref.points.map((p,i)=>'L'+x(i)+' '+Math.round(162-1.55*p[3])).join(' ')+' L1000 162Z');
    add(profile,chart,svg('line',{x1:0,x2:1000,y1:54,y2:54,stroke:'#bad4ec','stroke-width':2,'stroke-dasharray':'7 9'}));
    const bar=(at,colour)=>svg('line',{x1:x(at),x2:x(at),y1:1,y2:164,stroke:colour,'stroke-width':7});
    const cursor=bar(change.at,'#fff');
    add(profile,bar(change.at,'#ffc667'),cursor);
    const slider=el('input',{type:'range',min:1,max:n,value:change.at+1,'aria-label':'Reference residue'});
    const distance=node('span','distance');
    let cut=false,lastAt,lastCut;
    function read(){
      const at=Number(slider.value)-1;
      if(at===lastAt && cut===lastCut)return;
      lastAt=at;
      lastCut=cut;
      const result=P.measure(ref.points,change.at,at);
      cursor.setAttribute('x1',x(at));
      cursor.setAttribute('x2',x(at));
      cursor.setAttribute('visibility',at===change.at?'hidden':'visible');
      const label=ref.sequence[at]+(at+1);
      distance.textContent=(cut?'Cutaway · ':'')+label+' · pLDDT '+ref.points[at][3].toFixed(1)+
        ' · '+result.distance.toFixed(1)+' Å from '+change.from+(change.at+1)+
        (result.low?' · Low confidence at one or both sites.':'');
      slider.setAttribute('aria-valuetext',distance.textContent);
      select(at,cut);
    }
    const focus=button('Focus residue',()=>{
      cut=!cut;
      focus.textContent=cut?'Show full fold':'Focus residue';
      read();
    });
    slider.addEventListener('input',read);
    profile.addEventListener('pointermove',e=>{
      const box=profile.getBoundingClientRect();
      slider.value=1+Math.floor(n*(e.clientX-box.left)/box.width);
      read();
    });
    add(host,node('div','kicker','EXPERT · PROTEIN'),node('h4','track-title','AlphaFold pLDDT · 0 to 100'),
      profile,slider,distance,focus,node('p','read-note','C-alpha distance on the reference. Dashed line at 70. Low confidence can make distances unreliable.'));
    if(!records.length){
      add(host,node('p','read-note','This teaching case has no personal annotation tracks.'));
      read();
      return;
    }
    const sources=P.density(records,build,ref);
    const bins=Math.min(48,n);
    add(host,node('h4','track-title','Visible report sites per interval'));
    for(const [name,sites] of [['ClinVar',sources.clinvar],['gnomAD',sources.gnomad]]){
      if(!sites.length){
        add(host,node('p','read-note',name+' · no mapped evidence in this report'));
        continue;
      }
      const counts=Array(bins).fill(0);
      for(const at of sites)counts[Math.floor(at*bins/n)]++;
      const peak=Math.max(...counts);
      const plot=svg('svg',{viewBox:'0 0 1000 86','aria-hidden':true});
      counts.forEach((count,i)=>{
        const height=80*count/peak;
        if(count)add(plot,svg('rect',{x:i*1000/bins,y:80-height,width:1000/bins-1,height,fill:'#68dacc'}));
      });
      add(host,node('div','read-note',name+' · '+sites.length+' residues · peak '+peak+' per bin'),plot);
    }
    add(host,node('p','read-note','Distinct positions on this peptide in the visible findings only. These tracks do not estimate population frequency or database coverage.'));
    read();
  }


  window.PGPFlight=function(dialog,layout,model,records,loadGenes,proteinButton){
    const replay=document.documentElement.dataset.mode==='replay';
    const reduce=matchMedia('(prefers-reduced-motion: reduce)');
    const choices=records.filter(r=>r.row);
    // An explicitly labelled public case belongs only to static replay.
    // Never insert it into a person's report, counts, export or live scene.
    const exampleCase=replay && model.doc.build==='GRCh38'?P.teachingCase():null;
    if(exampleCase)choices.push(exampleCase);
    const launch=button('Explore 3D',open);
    launch.className='gx-flight';
    const space=node('section','space');
    space.hidden=true;
    space.setAttribute('aria-label','Genome in three dimensions');
    const stage=node('div','universe'),side=node('aside','narrative');
    const overlay=node('div','overlay'),levelName=node('div','level'),heading=node('h3','focus');
    const badge=node('span','demo-flag','Synthetic demo exon blocks');
    badge.hidden=true;
    const location=node('div','location'),caption=node('p','caption3');
    const missing=node('p','model-missing','Nucleus model not installed. Chromosome and gene views are available.');
    missing.hidden=true;
    const note=node('p','note3'),status=node('p','status3',cellWarning);
    status.setAttribute('role','status');
    const nav=node('nav','stops'),bar=node('div','playback');
    const stopButtons=names.map((name,i)=>button(name,()=>go(i)));
    const switcher=el('select',{'aria-label':'Mapped finding'});
    choices.forEach(({finding:f},i)=>add(switcher,el('option',{value:i},(f.gene?f.gene+' · ':'')+f.title)));
    const trackBox=node('section','tracks');
    const credits=add(node('details','credits'),el('summary',{},'Sources and model limits'),el('p',{},source),el('p',{},proteinCredit),
      el('p',{},'Reference exon blocks show the union in this interval. They can include overlapping genes and do not describe one transcript. Chromosome, band and gene shapes are schematic.'));
    const evidence=node('div','proof');
    const back=button('Findings',hide);
    const mode=button('Expert',()=>{
      expert=!expert;
      mode.textContent=expert?'Guided':'Expert';
      space.classList.toggle('gx-expert',expert);
      update();
      schedule();
    });
    const play=button('Play tour',()=>tour ? pause() : start());
    const reset=button('Reset view',()=>{pause();yaw=0;pitch=0;zoom=1;draw();});
    const zoomIn=button('+',()=>magnify(1.25)),zoomOut=button('−',()=>magnify(.8));
    zoomIn.setAttribute('aria-label','Zoom in');
    zoomOut.setAttribute('aria-label','Zoom out');
    add(bar,back,play,mode,zoomOut,zoomIn,reset);
    add(nav,...stopButtons);
    add(overlay,levelName,heading,location,badge);
    // This annotation marks the projection of the C-alpha even when a
    // nearer ribbon hides it. Only show it when the site is centred.
    const pin=node('span','site-pin'),tag=node('span','site-tag');
    pin.setAttribute('aria-hidden','true');
    pin.hidden=true;
    add(pin,tag);
    add(stage,pin,overlay,bar,nav);
    add(side,node('div','kicker','VISIBLE FINDINGS'),switcher,missing,status,trackBox,caption,note,evidence,credits);
    add(space,stage,side);
    add(dialog,space);
    let renderer,canvas,observer,opener,request,cell,region,protein,selected,active,visibility;
    let angleStart,clock,flight,frame,tour,timer,expert=false;
    let camera=0,level=0,yaw=0,pitch=0,zoom=1;
    const clamp=(x,a,b)=>Math.max(a,Math.min(b,x));
    function draw(){
      if(!renderer)return;
      const centred=renderer.frame(camera,yaw,pitch,zoom);
      if(pin.hidden===centred)pin.hidden=!centred;
    }
    function animate(now){
      frame=0;
      if(!renderer)return;
      if(flight){
        // A preference change during a flight should finish it on this frame.
        const t=reduce.matches?1:clamp((now-clock)/flight.duration,0,1);
        const s=t*t*(3-2*t);
        camera=flight.from+(flight.to-flight.from)*s;
        yaw=angleStart*(1-s)+Math.sin(s*Math.PI)*.51;
        pitch=flight.pitch*(1-s)+.19*Math.sin(Math.PI*s);
        zoom=flight.zoom*(1-s)+s;
        const nearest=Math.round(camera);
        if(nearest!==level){level=nearest;update();}
        if(t===1){
          flight=null;
          clock=now;
          status.setAttribute('aria-busy','false');
        }
      }else if(tour && !reduce.matches){
        yaw+=Math.min(50,now-clock)*.00017;
        clock=now;
      }
      draw();
      if(flight || (tour && !reduce.matches))schedule();
    }
    function schedule(){if(!frame)frame=requestAnimationFrame(animate);}
    function pause(){
      clearTimeout(timer);
      tour=null;
      flight=null;
      status.setAttribute('aria-busy','false');
      camera=level;
      play.textContent='Play tour';
      schedule();
    }
    function go(i,auto=false){
      if(!auto)pause();
      if(!renderer || stopButtons[i]?.disabled)return;
      angleStart=yaw;
      clock=performance.now();
      const duration=reduce.matches?0:Math.max(900,Math.abs(i-camera)*(auto?2700:1250));
      if(!duration){
        level=camera=i;
        yaw=pitch=0;
        zoom=1;
        update();draw();
      }else{
        status.setAttribute('aria-busy','true');
        flight={from:camera,to:i,duration,pitch,zoom};
        schedule();
      }
      return duration;
    }
    function start(){
      if(!active || !renderer)return;
      pause();
      const priority=choices.filter(x=>['act','medicine'].includes(x.finding.level));
      const queue=active.teaching?[active]:[active,...priority.filter(x=>x!==active)];
      if(exampleCase && !active.teaching)queue.push(exampleCase);
      tour=queue;
      play.textContent='Pause tour';
      clock=performance.now();
      schedule();
      const first=cell?.chains.length?0:1;
      let next=first+1;
      function advance(){
        if(tour!==queue)return;
        while(next<names.length && stopButtons[next].disabled)next++;
        if(next>=names.length){
          queue.shift();
          if(!queue.length){pause();return;}
          const ms=go(first,true);
          timer=setTimeout(async()=>{
            if(tour!==queue)return;
            await choose(queue[0]);
            if(tour!==queue)return;
            next=first+1;
            timer=setTimeout(advance,2700);
          },ms+150);
          return;
        }
        const ms=go(next++,true);
        timer=setTimeout(advance,ms+3900);
      }
      const ms=camera===first?0:go(first,true);
      timer=setTimeout(advance,ms+3600);
    }
    function magnify(factor){pause();zoom=clamp(zoom*factor,.4,5);schedule();}
    function update(){
      if(!region)return;
      const f=active.finding,r=active.row;
      const isProtein=level===4 && protein;
      const name=region.chr.n,band=region.band?.name;
      badge.hidden=!active.teaching && !(level===3 && replay && /^DEMO[ABC]$/.test(f.gene) && region.exons.length);
      badge.textContent=active.teaching?'Public teaching case · rs1800562':'Synthetic demo exon blocks';
      levelName.textContent='0'+(level+1)+'    /    '+names[level].toUpperCase();
      heading.textContent=['Chromosome territories','Chromosome '+name.replace(/^chr/,''),band?name.replace(/^chr/,'')+band:'Interval',f.gene||'Reported interval',active.teaching?'HFE · Cys282Tyr':f.gene][level];
      location.textContent=model.doc.build+'   /   '+(f.viewer?'':'Gene span · ')+window.PGPExplorerData.locus(r);
      caption.textContent=active.teaching?[
        'The HFE gene is on chromosome 6. Both copies are highlighted. The teaching allele is not assigned to either copy.',
        'The dark and light bands are landmarks. The gold band contains the HFE gene.',
        'Zoom in on the gold marker to follow a single change from G to A at base 26,092,913.',
        'The change is in exon 4 of the selected transcript. It alters the codon for amino acid 282.',
        f.text
      ][level]:f.text;
      note.textContent=f.level==='medicine'?'Keep taking medicines as prescribed. Discuss this result with your prescriber.':f.caveat?.[0]||'Confirm report findings before acting on them.';
      if(level===0)status.textContent=cellWarning+(!cell?'':cell.chains.some(c=>c.chrom===name)?' Gold highlights both copies of '+name+'.':' This model has no '+name+'.');
      if(level===1)status.textContent='Schematic chromosome · '+fmt(region.chr.len)+' bp. '+(band?'Gold marks band '+band+'.':'No band annotation.');
      if(level===2)status.textContent='Schematic interval. Gold marks the '+(f.viewer?'reported location.':'centre of the gene span. No variant position is reported.');
      if(level===3)status.textContent=(region.exons.length?(replay && /^DEMO[ABC]$/.test(f.gene)?'Synthetic demo exon blocks. ':'Exon union in this interval, across transcripts. '):'No exon annotation for this interval. ')+
        (region.pins.length?'Gold pins are visible variant starts.':'No visible variant starts to pin.')+
        (!protein?' No verified protein mapping.':'');
      if(level===3 && region.interval){
        const d=region.distance;
        const gap=d===null?'':d<1000?fmt(d)+' bp':(d/1000).toLocaleString('en-US',{maximumFractionDigits:3})+' kb';
        heading.textContent=region.locus?f.gene+' · interval':d!==null?'Interval near '+f.gene+' ('+gap+')':'Reported interval';
        const relation=region.locus?'The interval overlaps the named gene.'+(region.exons.length?' Teal marks exon blocks.':''):
          d!==null?'The reported interval and gene do not overlap. The distance counts intervening bases.':
          'No unique matching gene span was confirmed here. The report names '+(f.gene||'no gene')+'.';
        status.textContent='Gold marks the original interval of '+fmt(r.e-r.s)+' bp. '+relation+' '+status.textContent;
      }
      if(level===3 && active.teaching)status.textContent='GENCODE v50 · HFE · MANE Select ENST00000357618.10. Six exons in transcript order. Gold marks c.845G>A.';
      if(isProtein){
        const {change,ref,match}=protein;
        tag.textContent=change.from+(change.at+1);
        status.textContent=(active.teaching?'Teaching substitution on a reference model. ':'Selected substitution on a reference model. ')+
          (active.mane?'VEP · MANE Select · '+active.mane.coding+' · '+active.mane.codons+'. ':'')+
          ref.protein+' · '+change.from+(change.at+1)+(change.to||'')+' · pLDDT '+match.confidence.toFixed(1)+
          (match.confidence<70?' · Low confidence.':'')+' Gold marks the projected site unless the cutaway centres another residue. This shape does not predict the effect of a change. '+
          (ref.secondary?'Cartoon from mmCIF helices and strands. ':'C-alpha trace. ')+
          'Blue ≥90 · teal 70–89 · sand 50–69 · violet <50. '+proteinCredit;
      }
      stopButtons.forEach((b,i)=>b.setAttribute('aria-pressed',String(i===level)));
      trackBox.hidden=!expert;
      renderer?.probe(null,false);
      if(expert && isProtein){
        trackBox.replaceChildren();
        residues(trackBox,protein,active.teaching?[]:records,model.doc.build,(at,cut)=>{
          renderer?.probe(at,cut);
          schedule();
        });
      }else if(expert)tracks(trackBox,region,active,level);
      evidence.replaceChildren();
      if(expert)add(evidence,window.PGPUI.facts(f.evidence));
      for(const text of f.caveat?.slice(1)||[])add(evidence,el('p',{},text));
      if(canvas)canvas.setAttribute('aria-label',heading.textContent+'. Arrow keys rotate, plus and minus zoom, Home resets.');
      if(active.teaching){
        add(evidence,el('p',{},'Sources · GENCODE v50, GRCh38. HFE p.Cys282Tyr is listed in the local ACMG secondary findings table. This example illustrates location only.'));
        return;
      }
      add(evidence,el('a',{href:'finding/'+encodeURIComponent(f.id)+'/'},'Finding and sources ↗'));
    }
    async function lookup(record,signal){
      const change=P.substitution(record,model.doc.build);
      if(!change || (replay && !record.teaching))return null;
      const init={signal,mode:'same-origin',redirect:'error',cache:'no-store'};
      const resp=replay?await fetch('../../assets/demo-hfe.json',init):
        await fetch('/map/protein',{...init,method:'POST',body:change.protein});
      if(!resp.ok)return null;
      const ref=await resp.json(),match=P.inspect(ref,change);
      if(replay && ref.accession!=='Q30201')return null;
      return match?{change,ref,match}:null;
    }
    async function choose(record){
      request?.abort();
      const token=request=new AbortController();
      const signal=token.signal;
      active=record;
      switcher.value=String(choices.indexOf(record));
      delete space.dataset.ready;
      play.disabled=!tour;
      stopButtons.forEach(b=>b.disabled=true);
      const mapped=record.teaching?[record]:records;
      region=S.region(model,record,mapped,null);
      protein=null;
      if(cell)renderer?.set(cell,region,null);
      update();draw();
      try{
        const options={signal,mode:'same-origin',redirect:'error'};
        const [data,genes,match]=await Promise.all([
          cell||fetch('../../assets/territories.json',options).then(r=>r.ok?r.json():null).catch(()=>null),
          record.teaching?record.gene:loadGenes(region.chr).catch(()=>null),lookup(record,signal).catch(()=>null)]);
        if(signal.aborted || !renderer)return;
        cell=data?.chains?.length?data:{chains:[]};
        missing.hidden=cell.chains.length>0;
        if(!missing.hidden && level===0)level=camera=1;
        protein=match;
        region=S.region(model,record,mapped,genes?.state==='ready'?genes:null);
        renderer.set(cell,region,protein);
        stopButtons.forEach((b,i)=>b.disabled=(i===0 && !cell.chains.length)||(i===4 && !protein)||(i===2 && !region.band));
        play.disabled=false;
        space.dataset.ready='yes';
        update();draw();
      }catch{
        if(!signal.aborted)unavailable('The local reference model could not be loaded.');
      }
    }
    switcher.addEventListener('change',()=>{
      pause();
      level=camera=yaw=pitch=0;zoom=1;
      choose(choices[Number(switcher.value)]);
    });
    function unavailable(message){
      pause();
      request?.abort();
      renderer?.dispose();
      renderer=null;
      canvas?.remove();
      canvas=null;
      pin.hidden=true;
      switcher.disabled=true;
      mode.disabled=true;
      play.disabled=true;
      stopButtons.forEach(b=>b.disabled=true);
      status.textContent=message+' Use Findings for the two-dimensional map and evidence.';
      status.tabIndex=-1;
      status.focus();
    }
    function suspend(){if(document.hidden)pause();}
    for(const host of [trackBox,evidence]){
      host.addEventListener('focusin',()=>{if(tour || flight)pause();});
    }
    function open(){
      if(!choices.length || !space.hidden)return;
      visibility?.(true);
      opener=document.activeElement;
      switcher.disabled=mode.disabled=false;
      play.textContent='Play tour';
      layout.hidden=launch.hidden=proteinButton.hidden=true;
      space.hidden=false;
      document.addEventListener('visibilitychange',suspend);
      level=camera=yaw=pitch=0;zoom=1;
      const fallback=()=>unavailable('3D requires WebGL2.');
      canvas=el('canvas',{tabindex:0,role:'application'});
      stage.prepend(canvas);
      renderer=window.PGPSpace(canvas,fallback);
      if(!renderer){fallback();return;}
      observer=new ResizeObserver(()=>{
        if(!renderer)return;
        const dpr=Math.min(2,window.devicePixelRatio||1);
        canvas.width=Math.max(1,Math.round(canvas.clientWidth*dpr));
        canvas.height=Math.max(1,Math.round(canvas.clientHeight*dpr));
        draw();
      });
      observer.observe(canvas);
      let drag;
      canvas.addEventListener('pointerdown',e=>{
        pause();
        drag=[e.clientX,e.clientY,yaw,pitch];
        canvas.setPointerCapture(e.pointerId);
      });
      canvas.addEventListener('pointermove',e=>{
        if(!drag)return;
        yaw=drag[2]+(e.clientX-drag[0])*.009;
        pitch=drag[3]+(e.clientY-drag[1])*.009;
        schedule();
      });
      canvas.addEventListener('lostpointercapture',()=>{drag=null;});
      canvas.addEventListener('wheel',e=>{e.preventDefault();magnify(Math.exp(-e.deltaY*.001));},{passive:false});
      canvas.addEventListener('keydown',e=>{
        if(e.ctrlKey || e.altKey || e.metaKey)return;
        const key=e.key;
        if(!['ArrowRight','ArrowLeft','ArrowUp','ArrowDown','+','=','-','Home'].includes(key))return;
        e.preventDefault();pause();
        if(key==='Home')reset.click();
        else if(key==='+' || key==='=')magnify(1.25);
        else if(key==='-')magnify(.8);
        else {
          yaw+=(Number(key==='ArrowRight')-Number(key==='ArrowLeft'))*.15;
          pitch+=(Number(key==='ArrowUp')-Number(key==='ArrowDown'))*.15;
          schedule();
        }
      });
      canvas.focus();
      choose(selected?.row?selected:choices[0]);
    }
    function dispose(){
      document.removeEventListener('visibilitychange',suspend);
      request?.abort();
      clearTimeout(timer);
      tour=flight=null;
      status.setAttribute('aria-busy','false');
      cancelAnimationFrame(frame);
      frame=0;
      observer?.disconnect();
      renderer?.dispose();
      renderer=null;
      canvas?.remove();
      canvas=null;
      pin.hidden=true;
      delete space.dataset.ready;
      cell=null;
    }
    function hide(){
      dispose();
      status.textContent='';
      evidence.replaceChildren();
      trackBox.replaceChildren();
      space.hidden=true;
      layout.hidden=launch.hidden=proteinButton.hidden=false;
      visibility?.(false);
      (opener?.isConnected?opener:launch).focus();
    }
    launch.disabled=!choices.length;
    return {launch,open,select(r){selected=r;},dispose,onVisibility(handler){visibility=handler;}};
  };
}());
