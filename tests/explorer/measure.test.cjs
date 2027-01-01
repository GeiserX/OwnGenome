'use strict';
const test=require('node:test'), assert=require('node:assert/strict');
const P=require('../../assets/live/explorer-protein.js');
const ref=require('../../assets/demo-hfe.json');
test('evidence tracks count only distinct reported residues for the exact peptide and source',()=>{
  const create=(id,source,hgvs='ENSP00000417404.1:p.Cys282Tyr')=>({
    row:{id,hgvs},finding:{id,card:source, evidence:source==='af'?[['gnomAD genomes AF','0.004']]:[]}
  });
  const records=[create('a','clinvar'),create('a','clinvar'),create('b','af'),create('c','other'),
    create('d','clinvar','ENSP00000417404.2:p.Cys282Tyr'),create('e','clinvar','ENSP00000417404.1:p.Ala282Tyr')];
  const density=P.density(records,'GRCh38',ref);
  assert.deepEqual(density,{clinvar:[281],gnomad:[281]});
  assert.deepEqual(P.density([create('f','carrier')],'GRCh38',ref),{clinvar:[],gnomad:[]});
});
test('distance uses unsmoothed reference positions and checks both confidence scores',()=>{
  const points=[[0,0,0,96],[0,3,4,43],[0,0,5,80]];
  assert.deepEqual(P.measure(points,0,1),{distance:5,low:true});
  assert.deepEqual(P.measure(points,1,0),{distance:5,low:true});
  assert.deepEqual(P.measure(points,2,0),{distance:5,low:false});
  assert.equal(P.measure(points,-1,0),null);
});
test('the live frequency field must explicitly name gnomAD and contain an observation',()=>{
  const row={id:'x',hgvs:'ENSP00000417404.1:p.Cys282Tyr'};
  const hits=value=>P.density([{row,finding:{id:'x',card:'clinvar',evidence:[['Frequency',value]]}}],'GRCh38',ref).gnomad;
  assert.deepEqual(hits('gnomAD AF 0.0624; common: unlikely to be a high-penetrance finding'),[281]);
  assert.deepEqual(hits('gnomAD AF 1.3e-5'),[281]);
  for(const value of ['gnomAD AF unknown','gnomAD AF 0','0.0624','unrelated 0.05','gnomAD AF 2.4'])assert.deepEqual(hits(value),[]);
});
test('a merged ClinVar finding keeps its source and explicit AF evidence',()=>{
  const row={id:'m',hgvs:'ENSP00000417404.1:p.Cys282Tyr'};
  const merged=(...evidence)=>P.density([{row,finding:{id:'m',card:'carrier',evidence}}],'GRCh38',ref);
  assert.deepEqual(merged(['ClinVar frequency','gnomAD AF 1e-4']),{clinvar:[281],gnomad:[281]});
  assert.deepEqual(merged(['ClinVar significance','Uncertain']),{clinvar:[281],gnomad:[]});
  assert.deepEqual(merged(['ClinVar condition','Other condition']),{clinvar:[],gnomad:[]});
});
