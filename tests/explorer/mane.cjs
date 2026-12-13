'use strict';
const assert=require('node:assert/strict');
module.exports=async function checkProjection(page){
  // Reuse the public map's chromosome geometry with one synthetic live row.
  await page.keyboard.press('Escape');
  await page.locator('dialog.gx').waitFor({state:'detached'});
  const snapshot='a'.repeat(64);
  const id='variant-2-123-g-a';
  const mane={hgvs:'ENSP00000000001.4:p.Cys2Tyr',transcript:'ENST00000000001.3',coding:'ENST00000000001.3:c.5G>A',codons:'TGT/TAT'};
  let requests=0;
  await page.route('**/map-missense',route=>{
    const request=route.request();
    assert.equal(request.method(),'POST');
    assert.equal(request.postData(),snapshot+'\n'+id);
    requests++;
    return route.fulfill({json:{state:'ready',changes:{[id]:mane}}});
  });
  await page.route('**/map/protein',route=>route.fulfill({json:{v:1,release:6,protein:'ENSP00000000001.4',
    transcript:mane.transcript,sequence:'AC',points:[[0,0,0,96],[0,2,0,80]],
    license:'CC BY 4.0',source:'AlphaFold DB',accession:'Q00001'}}));
  await page.evaluate(({snapshot,id})=>{
    const open=window.PGPExplorer;
    window.PGPExplorer=(model,visible,report,...rest)=>{
      document.documentElement.dataset.mode='live';
      document.documentElement.dataset.pgpSnapshot=snapshot;
      const row={id,chrom:'chr2',s:122,e:123,pos:123};
      const f={...report.findings[0],id,viewer:'chr2:123',gene:'EXAMPLE',detail:'',evidence:[]};
      return open(model,[row],{...report,findings:[f,{...f,id:'variant-2-124-g-a'}]},...rest);
    };
  },{snapshot,id});
  await page.locator('.gx-launch').click();
  const check=page.getByRole('button',{name:'Check protein changes'});
  assert.equal(await check.count(),1);
  await check.click();
  const jump=page.getByRole('button',{name:'Show matched finding'});
  await jump.waitFor();
  assert.ok(await jump.evaluate(b=>b===document.activeElement));
  await jump.click();
  assert.equal(requests,1);
  assert.match(await page.locator('.gx-detail').innerText(),/TGT\/TAT/);
  await page.locator('.gx-fly').click();
  await page.waitForSelector('.gx-space[data-ready=yes]');
  await page.getByRole('button',{name:'Protein',exact:true}).click();
  assert.equal(await page.locator('.gx-site-pin').innerText(),'C2');
};
