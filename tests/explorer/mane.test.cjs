'use strict';
const test=require('node:test'),assert=require('node:assert/strict');
const P=require('../../assets/live/explorer-protein.js');
const id='variant-2-123-g-a';
const record={row:{id,chrom:'chr2',s:122,e:123,pos:123},finding:{id,gene:'TEST',viewer:'chr2:123'}};
const mane={hgvs:'ENSP00000000001.4:p.Cys2Tyr',transcript:'ENST00000000001.3',coding:'ENST00000000001.3:c.5G>A',codons:'TGT/TAT'};
const ref={v:1,release:6,protein:'ENSP00000000001.4',transcript:mane.transcript,
  sequence:'AC',points:[[0,0,0,96],[0,2,0,80]],license:'CC BY 4.0',source:'AlphaFold DB',accession:'Q00001'};
test('the selected VEP residue stays bound to its transcript and peptide on lookup',()=>{
  const change=P.substitution({...record,mane},'GRCh38');
  assert.equal(change?.at,1);
  assert.equal(P.inspect(ref,change).confidence,80);
  for(const mismatch of [{transcript:null},{transcript:'ENST00000000001.2'},{protein:'ENSP00000000001.3'},{sequence:'AG'}]){
    assert.equal(P.inspect({...ref,...mismatch},change),null);
  }
});
test('the live projection rejects a different assembly, span, conflicting evidence or wrong row',()=>{
  const selected={...record,mane};
  assert.equal(P.substitution(selected,'GRCh37'),null);
  for(const patch of [{id:'other'},{s:123},{pos:124},{chrom:'chr3'},{e:125},{hgvs:'ENSP00000000001.4:p.Cys2Ser'}]){
    assert.equal(P.substitution({...selected,row:{...record.row,...patch}},'GRCh38'),null);
  }
  assert.equal(P.substitution({...selected,teaching:true},'GRCh38'),null);
});
