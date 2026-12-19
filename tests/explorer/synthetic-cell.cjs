// Input geometry for the browser harness only. No GEO data in the fixture.
'use strict';
module.exports={accession:'synthetic',chains:Array.from({length:46},(_,i)=>{
  const xyz=[];
  for(let j=0;j<20;j++){
    xyz.push(Math.round(100*Math.cos(i+j*.26)),Math.round(100*Math.sin(i+j*.26)),i*5+j);
  }
  return {chrom:'chr'+(i>=44?'X':1+Math.floor(i/2)),xyz,breaks:[8]};
})};
