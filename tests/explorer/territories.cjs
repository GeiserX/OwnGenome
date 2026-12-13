// Reproduce assets/territories.json from GEO GSM3314363, gm12878_05.3dg.gz.
// tar -xOzf GSM3314363_gm12878_05.tar.gz gm12878_05.3dg.gz | gzip -dc | node tests/explorer/territories.cjs
// Coordinates only. No genome positions, alleles or phasing labels survive.
'use strict';
const lines = require('node:readline').createInterface({input:process.stdin});
const chains = new Map();
lines.on('line',line=>{
  if(line.startsWith('#'))return;
  const [id,bp,x,y,z]=line.split('\t');
  if(!/^([1-9]|1[0-9]|2[0-2]|X)[ab]$/.test(id))throw Error('Unexpected chromosome');
  if(!chains.has(id))chains.set(id,new Map());
  const chain=chains.get(id), bin=Math.floor(Number(bp)/500000);
  const p=chain.get(bin)||[0,0,0,0];
  p[0]+=Number(x); p[1]+=Number(y); p[2]+=Number(z); p[3]++;
  chain.set(bin,p);
});
lines.on('close',()=>{
  const data=[];
  for(const [id,chain] of chains){
    const xyz=[],breaks=[];
    let previous;
    for(const [bin,p] of chain){
      if(previous!==undefined && bin!==previous+1)breaks.push(xyz.length/3);
      previous=bin;
      for(let k=0;k<3;k++)xyz.push(Math.round(1000*p[k]/p[3]));
    }
    data.push({chrom:'chr'+id.slice(0,-1),xyz,breaks});
  }
  console.log(JSON.stringify({accession:'GSM3314363',chains:data}));
});
