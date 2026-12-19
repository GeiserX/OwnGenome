'use strict';
const test = require('node:test');
const assert = require('node:assert/strict');
const { parse, inspect, geometry } = require('../../assets/live/explorer-protein.js');
const protein = 'ENSP00000000001.2';
const ref = { v: 1, release: 6, source: 'AlphaFold DB', license: 'CC BY 4.0', protein,
  accession: 'P12345', sequence: 'ACDE', points: [[0,0,0,98],[3.8,0,0,74],[7.6,0,0,66],[11.4,0,0,41]] };

test('only a versioned, unambiguous missense change can select a residue', () => {
  assert.deepEqual(parse(protein + ':p.(Ala1Thr)'), {protein, at:0, from:'A', to:'T'});
  assert.deepEqual(parse(protein + ':p.Glu4Gly'), {protein, at:3, from:'E', to:'G'});
  for (const bad of ['p.Ala0Cys', 'p.Ala1Ala', 'p.Ala1Ter', 'p.Ala1fs', 'p.Ala1GlyfsTer3',
    'p.Ala1Thr,p.Ala1Val', 'p.(Ala1Thr', 'p.Sec1Thr']) {
    assert.equal(parse(protein + ':' + bad), null, bad);
  }
  assert.equal(parse('ENSP00000000001:p.Ala1Thr'), null);
});
test('require exact protein, reference residue and finite complete coordinates', () => {
  const change = parse(protein + ':p.Ala1Thr');
  assert.equal(inspect(ref, {...change, at: 4}), null);
  assert.equal(inspect(ref, {...change, from: 'V'}), null);
  assert.equal(inspect({...ref, protein: protein+'0'}, change), null);
  assert.equal(inspect({...ref, points: ref.points.slice(1)}, change), null);
  for (const value of [NaN, Infinity, 101, -1]) {
    assert.equal(inspect({...ref, points: [[0,0,0,value], ...ref.points.slice(1)]}, change), null);
  }
  const result = inspect(ref, change);
  assert.deepEqual(result.neighbours.map(n => n.at), [1,2]);
  assert.equal(result.neighbours[1].distance, 7.6);
  assert.equal(result.confidence, 98);
});
test('the tube follows the reference coordinates and stays finite on straight traces', () => {
  const mesh = geometry(ref.points, 1);
  const perJoin = 12 * 6 * 7;
  assert.equal(mesh.length, (3 * 4 + 12) * perJoin);
  assert.ok(Math.abs(Math.hypot(...mesh.slice(0,3)) - .68) < 1e-5);
  // Each original C-alpha remains at the centre of its ring.
  const ring = mesh.slice(4 * perJoin);
  assert.ok(Math.abs(Math.hypot(ring[0]-3.8,ring[1],ring[2]) - .68) < 1e-5);
  const gap = geometry([...ref.points.slice(0,3), [30,0,0,98]], 1);
  assert.equal(gap.length, mesh.length - 4 * perJoin);
  const sphere = mesh.slice(3 * 4 * perJoin);
  assert.ok(Math.abs(Math.hypot(sphere[0]-3.8,sphere[1],sphere[2]) - 1.85) < 1e-5);
  assert.ok(mesh.every(Number.isFinite));
});
test('the cartoon uses only checked mmCIF assignments and marks gaps',()=>{
  const p=require('../../assets/live/explorer-protein.js');
  const model={...ref,secondary:'HEEC'};
  const result=p.ribbon(model);
  assert.ok(result.length>10);
  assert.ok(result.flat(2).every(Number.isFinite));
  assert.deepEqual(p.ribbon({...model,secondary:'HE'}),[]);
  assert.deepEqual(p.ribbon({...model,secondary:'HXEC'}),[]);
  assert.deepEqual(p.ribbon({...model,points:model.points.map((q,i)=>[i*20,0,0,q[3]])}),[]);
});
test('both segment budgets place a strand tip on its last assigned residue',()=>{
  const {ribbon}=require('../../assets/live/explorer-protein.js');
  for(const n of [4,1002]){
    const points=Array.from({length:n},(_,i)=>[3.8*i,0,0,95]);
    for(const start of [0,n-3]){
      const secondary='C'.repeat(start)+'EEE'+'C'.repeat(n-start-3);
      const rails=ribbon({points,secondary}).flatMap(([a,b])=>[a,b]);
      const width=i=>Math.max(...rails.filter(p=>Math.abs(p[0]-points[i][0])<.001).map(p=>Math.hypot(p[1],p[2])));
      assert.ok(width(start+1)>1.8);
      assert.ok(width(start+2)<.1);
    }
  }
});
