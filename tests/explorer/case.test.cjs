'use strict';
const test=require('node:test');
const assert=require('node:assert/strict');
const P=require('../../assets/live/explorer-protein.js');
const ref=require('../../assets/demo-hfe.json');
test('the public teaching case maps only the exact HFE allele and build',()=>{
  const example=P.teachingCase();
  const match=P.substitution(example,'GRCh38');
  assert.equal(match.protein,'ENSP00000417404.1');
  assert.equal(match.at,281);
  assert.equal(match.from,'C');
  assert.equal(match.to,'Y');
  assert.ok(P.inspect(ref,match));
  const live={row:{...example.row},finding:{...example.finding,evidence:[]}};
  assert.deepEqual(P.substitution(live,'GRCh38'),match);
  assert.equal(P.substitution(live,'hg19'),null);
  live.row.hgvs='ENSP00000813301.1:p.Cys282Tyr';
  assert.equal(P.substitution(live,'GRCh38')?.protein,'ENSP00000813301.1');
  delete live.row.hgvs;
  live.finding.id=live.row.id='variant-6-26092913-g-c';
  assert.equal(P.substitution(live,'GRCh38'),null);
  assert.ok(example.gene.x.s.some((s,i)=>s<=26092912 && example.gene.x.e[i]>26092912));
});

test('an explicit versioned substitution can be shown without a genomic pin',()=>{
  const record={row:{id:'span'},finding:{id:'span',gene:'TEST',evidence:[['HGVSp','ENSP00000000001.1:p.Ala2Thr']]}};
  assert.equal(P.substitution(record,'GRCh38')?.at,1);
});
