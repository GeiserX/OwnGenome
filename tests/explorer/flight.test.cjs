'use strict';
const test = require('node:test');
const assert = require('node:assert/strict');
const scene = require('../../assets/live/explorer-scales.js');
const cell = require('./synthetic-cell.cjs');
const row = {chrom:'chr1', s:110, e:111, pos:111};
const finding = {gene:'DEMO', viewer:{}, level:'act'};
const record = {row,finding};
const model = {chroms:[{n:'chr1',len:200}], bands:{chr1:{
  n:2,s:[0,100],e:[100,200],o:{name:['p','q'],stain:['gneg','gpos100']}
}}};
const ref = {g:{n:1,s:[90],e:[141],o:{name:['DEMO']}},x:{n:3,s:[80,107,141],e:[93,116,154]}};
test('the cell has two homologs per chromosome and no coordinate lookup',()=>{
  assert.equal(cell.accession,'synthetic');
  assert.equal(cell.chains.length,46);
  assert.ok(cell.chains.some(c=>c.breaks?.length));
  assert.ok(cell.chains.every(c=>c.breaks.every(j=>j>0 && j<c.xyz.length/3)));
  assert.ok(cell.chains.every(c=>c.xyz.length>30 && c.xyz.length%3===0 && c.xyz.every(Number.isInteger)));
  // A failed GRCh38 to hg19 conversion must never fall through to a point on the model.
  const unmapped = {...row, s:12345677, pos:12345678, e:12345678, hg19:null};
  assert.deepEqual(scene.territories(cell,unmapped.chrom),scene.territories(cell,row.chrom));
  assert.deepEqual(scene.territories(cell,row.chrom).pins,[]);
  assert.equal(scene.territories(cell,'chrY').selected.length,0);
  assert.equal(scene.territories(cell,row.chrom).selected.length,2);
});
test('exact band boundaries, clipped exon union and variant pins use report coordinates',()=>{
  const result=scene.region(model,record,[record],ref);
  assert.equal(result.band.name,'q');
  assert.deepEqual(result.exons,[[90,93],[107,116]]);
  assert.deepEqual(result.pins.map(p=>p.s),[110]);
  assert.equal(scene.region(model,{row:{...row,s:100,pos:101},finding},[],null).band.name,'q');
  assert.equal(scene.region(model,{row:{...row,s:99,pos:100},finding},[],null).band.name,'p');
  const span={row:{...row,s:90,e:141,pos:null},finding:{gene:'DEMO'}};
  assert.deepEqual(scene.region(model,span,[span],ref).pins,[]);
  assert.deepEqual(scene.region(model,record,[],null).exons,[]);
  assert.equal(scene.region(model,{finding},[],null),null);
});
test('projection fades each coordinate frame at the right scale',()=>{
  for (let i=0;i<=4;i++) {
    assert.equal(scene.pose(i,i).alpha,1);
    if(i)assert.equal(scene.pose(i,i-1).alpha,0);
    assert.ok(scene.pose(i+.5,i).scale>1);
    assert.ok(scene.pose(i-.5,i).scale<1);
  }
});
test('intervals stay on their reported coordinates when a named gene lies elsewhere',()=>{
  const sv={row:{chrom:'chr1',s:31,e:46,pos:null},finding};
  const result=scene.region(model,sv,[sv],ref);
  assert.deepEqual(result.interval,{s:31,e:46});
  assert.equal(result.distance,44);
  assert.equal(result.anchor,38);
  assert.equal(result.locus,null);
  assert.deepEqual(result.pins,[]);
  assert.deepEqual(result.exons,[]);
  const other={row:{...sv.row,s:160,e:170},finding};
  assert.equal(scene.region(model,other,[],ref).distance,19);
  assert.equal(scene.region(model,sv,[],{...ref,g:{...ref.g,o:{name:['OTHER']}}}).distance,null);
  const covering={row:{...sv.row,s:61,e:190},finding};
  const full=scene.region(model,covering,[],ref);
  assert.ok(full.span.s<=61 && full.span.e>=190);
  assert.deepEqual(full.interval,{s:61,e:190});
  assert.equal(full.distance,null);
});
