'use strict';
const assert=require('node:assert/strict');
module.exports=async function checkProjection(page){
  // Reuse the public map's chromosome geometry with one synthetic live row.
  await page.keyboard.press('Escape');
  await page.locator('dialog.gx').waitFor({state:'detached'});
  const snapshot='a'.repeat(64);
  const projection='b'.repeat(64);
  const id='variant-2-123-g-a';
  const mane={hgvs:'ENSP00000000001.4:p.Cys2Tyr',transcript:'ENST00000000001.3',coding:'ENST00000000001.3:c.5G>A',codons:'TGT/TAT'};
  let requests=0;
  await page.route('**/map-missense',route=>{
    const request=route.request();
    assert.equal(request.method(),'POST');
    assert.equal(request.postData(),projection+'\n'+id);
    requests++;
    if(requests===1)return route.fulfill({status:409});
    if(requests===2)return route.fulfill({json:{state:'preparing'}});
    return route.fulfill({json:{state:'ready',changes:{[id]:mane}}});
  });
  await page.route('**/map/protein',route=>route.fulfill({json:{v:1,release:6,protein:'ENSP00000000001.4',
    transcript:mane.transcript,sequence:'AC',points:[[0,0,0,96],[0,2,0,80]],
    license:'CC BY 4.0',source:'AlphaFold DB',accession:'Q00001'}}));
  await page.evaluate(({snapshot,projection,id})=>{
    const open=window.PGPExplorer;
    window.PGPExplorer=(model,visible,report,...rest)=>{
      document.documentElement.dataset.mode='live';
      document.documentElement.dataset.pgpSnapshot=snapshot;
      window.PGPUI.snapshot=()=>({projection_hash:projection});
      const row={id,chrom:'chr2',s:122,e:123,pos:123};
      const f={...report.findings[0],id,viewer:'chr2:123',gene:'EXAMPLE',detail:'',evidence:[]};
      const event={id:'event-2-100-150-del',chrom:'chr2',s:99,e:150,pos:null};
      const outside={...f,id:event.id,viewer:'chr2:100-150',gene:'NEARBY',title:'Interval'};
      rest[2]=async()=>({state:'ready',g:{n:1,s:[2150],e:[3000],o:{name:['NEARBY']}},x:{n:0}});
      return open(model,[row,event],{...report,findings:[f,outside,{...f,id:'variant-2-124-g-a'}]},...rest);
    };
  },{snapshot,projection,id});
  await page.locator('.gx-launch').click();
  const check=page.getByRole('button',{name:'Check protein changes'});
  assert.equal(await check.count(),1);
  await check.click();
  await page.getByText(/reload the report and try again/).waitFor();
  assert.equal(await check.isEnabled(),true);
  await check.click();
  const jump=page.getByRole('button',{name:'Show matched finding'});
  await jump.waitFor();
  assert.ok(await jump.evaluate(b=>b===document.activeElement));
  await jump.click();
  assert.equal(requests,3);
  assert.match(await page.locator('.gx-detail').innerText(),/TGT\/TAT/);
  await page.locator('.gx-fly').click();
  await page.waitForSelector('.gx-space[data-ready=yes]');
  await page.getByRole('button',{name:'Protein',exact:true}).click();
  assert.equal(await page.locator('.gx-site-pin').innerText(),'C2');
  await page.locator('.gx-space select').selectOption('1');
  await page.waitForSelector('.gx-space[data-ready=yes]');
  await page.locator('.gx-space').getByRole('button',{name:'Gene',exact:true}).click();
  assert.match(await page.locator('.gx-location').innerText(),/chr2:100-150/);
  assert.match(await page.locator('.gx-focus').innerText(),/near NEARBY .*2 kb/);
  assert.match(await page.locator('.gx-status3').innerText(),/51 bp.*do not overlap.*No exon annotation.*Gold pins.*No verified protein/);
};
