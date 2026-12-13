'use strict';
const assert = require('node:assert/strict');
module.exports = async function flight(page,renderer) {
  const launch=page.locator('.gx-flight');
  assert.equal(await launch.count(),1);
  // Test a fresh installation first. No GEO data is part of the checkout.
  await launch.click();
  if(renderer==='webgl2'){
    await page.waitForSelector('.gx-space[data-ready="yes"]');
    const panel=page.locator('.gx-space');
    assert.equal(await panel.getByRole('button',{name:'Nucleus',exact:true}).isDisabled(),true);
    assert.match(await panel.innerText(),/not installed/);
    await panel.getByRole('button',{name:'Findings',exact:true}).click();
    await page.route('**/assets/territories.json',route=>route.fulfill({json:require('./synthetic-cell.cjs')}));
    await launch.click();
  }
  const viewer=page.locator('.gx-space');
  await viewer.waitFor();
  if(renderer==='webgl2'){
    const canvas=viewer.locator('canvas');
    await page.waitForSelector('.gx-space[data-ready="yes"]');
    assert.match(await viewer.innerText(),/different person/);
    const before=await canvas.screenshot();
    await canvas.press('ArrowLeft');
    assert.ok(!before.equals(await canvas.screenshot()));
    await viewer.getByRole('button',{name:'Expert',exact:true}).click();
    await viewer.getByRole('button',{name:'Gene',exact:true}).click();
    await viewer.locator('.gx-tracks svg').waitFor();
    assert.ok(await viewer.locator('[data-variant-pin]').count()>0);
    await viewer.getByText('Synthetic demo exon blocks',{exact:true}).waitFor();
    const measure=viewer.locator('input[type=range]');
    const ruler=viewer.locator('.gx-tracks svg');
    await ruler.hover({position:{x:40,y:8}});
    const probed=await measure.inputValue();
    await ruler.hover({position:{x:120,y:8}});
    assert.notEqual(await measure.inputValue(),probed);
    await measure.focus();
    await measure.press('ArrowRight');
    await viewer.getByRole('button',{name:'Mark start'}).click();
    await measure.press('ArrowRight');
    assert.match(await viewer.locator('output').innerText(),/1 bp from/);
    assert.match(await viewer.locator('.gx-location').innerText(),/chr/);
    await viewer.getByRole('button',{name:'Nucleus',exact:true}).click();
    assert.equal(await viewer.locator('[data-variant-pin]').count(),0);
    const choice=viewer.locator('select');
    const demo=choice.locator('option').filter({hasText:'Cys282Tyr'});
    assert.equal(await demo.count(),1);
    await choice.selectOption(await demo.getAttribute('value'));
    await page.waitForSelector('.gx-space[data-ready="yes"]');
    await viewer.getByRole('button',{name:'Protein',exact:true}).click();
    assert.match(await viewer.locator('.gx-status3').innerText(),/C282Y.*96.4/);
    assert.match(await viewer.locator('.gx-location').innerText(),/26092913/);
    assert.match(await viewer.locator('.gx-focus').innerText(),/HFE/);
    assert.match(await canvas.getAttribute('aria-label'),/HFE/);
    assert.doesNotMatch(await viewer.locator('.gx-status3').innerText(),/Unrelated/);
  }else{
    await viewer.getByText(/3D requires WebGL2/).waitFor();
    assert.equal(await viewer.locator('canvas[tabindex]').count(),0);
  }
  await viewer.getByRole('button',{name:'Findings',exact:true}).click();
  await launch.waitFor();
};
