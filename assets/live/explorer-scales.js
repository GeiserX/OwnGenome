// The cell is a chromosome-level reference only. No hg19 positions exist
// in the asset and the selector has no access to an individual's coordinates.
(function () {
  'use strict';
  function territories(cell,chrom) {
    return { chains:cell.chains, selected:cell.chains.filter(c=>c.chrom===chrom), pins:[] };
  }
  function region(model,record,records,ref) {
    const r=record?.row;
    if(!r)return null;
    const chr=model.chroms.find(c=>c.n===r.chrom);
    if(!chr)return null;
    const b=model.bands[r.chrom], bands=[];
    const anchor=r.pos ? r.pos-1 : Math.floor((r.s+r.e-1)/2);
    for(let i=0;i<(b?.n || 0);i++){
      bands.push({s:b.s[i],e:b.e[i],name:b.o.name[i],stain:b.o.stain[i]});
    }
    const band=bands.find(x=>x.s<=anchor && anchor<x.e);
    const gene=record.finding.gene;
    const hits=[],named=[];
    const interval=record.finding.viewer && !r.pos && r.e>r.s?{s:r.s,e:r.e}:null;
    if(ref && gene){
      const g=ref.g;
      for(let i=0;i<g.n;i++){
        if(g.o.name[i]!==gene)continue;
        const extent={s:g.s[i],e:g.e[i]};
        named.push(extent);
        if(g.s[i]<r.e && g.e[i]>r.s)hits.push(extent);
      }
    }
    const locus=hits.length===1 ? hits[0] : null;
    // A name in an annotation is not evidence of overlap. Count only
    // intervening bases between these half-open spans on the same chromosome.
    const distance=interval && !hits.length && named.length===1?
      Math.max(named[0].s-r.e,r.s-named[0].e):null;
    const exons=[];
    if(locus){
      // The map supplies a union across genes/transcripts on this chromosome.
      // Clip to the selected span. Never assign a particular isoform.
      const x=ref.x;
      for(let i=0;i<x.n && x.s[i]<locus.e;i++){
        const start=Math.max(x.s[i],locus.s), end=Math.min(x.e[i],locus.e);
        if(end<=start)continue;
        const last=exons.at(-1);
        if(last && last[1]>=start)last[1]=Math.max(last[1],end);
        else exons.push([start,end]);
      }
    }
    const fallback=record.finding.viewer ? {s:Math.max(0,r.s-1000),e:Math.min(chr.len,r.e+1000)} : r;
    const span=locus && interval?{s:Math.min(r.s,locus.s),e:Math.max(r.e,locus.e)}:locus || fallback;
    const pins=records.filter(v=>v.row?.chrom===chr.n && v.finding.viewer &&
      v.row.pos===v.row.s+1 && v.row.s>=span.s && v.row.s<span.e).map(v=>v.row);
    return {chr,bands,band,anchor,gene,span,locus,exons,pins,interval,distance};
  }
  function pose(camera,level) {
    const delta=Math.max(-1,Math.min(1,camera-level));
    const t=Math.abs(delta);
    return {alpha:1-t*t*(3-2*t),scale:Math.pow(4,delta)};
  }
  const api={territories,region,pose};
  if(typeof module!=='undefined')module.exports=api;
  else window.PGPScales=api;
}());
