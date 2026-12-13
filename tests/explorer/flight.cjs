'use strict';
const assert = require('node:assert/strict');
module.exports = async function flight(page,renderer) {
  const launch=page.locator('.gx-flight');
  assert.equal(await launch.count(),1);
  await launch.click();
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
    const measure=viewer.locator('input[type=range]');
    await measure.focus();
    await measure.press('ArrowRight');
    await viewer.getByRole('button',{name:'Mark start'}).click();
    await measure.press('ArrowRight');
    assert.match(await viewer.locator('output').innerText(),/1 bp from/);
    assert.match(await viewer.locator('.gx-location').innerText(),/chr/);
    await viewer.getByRole('button',{name:'Nucleus',exact:true}).click();
    assert.equal(await viewer.locator('[data-variant-pin]').count(),0);
  }else{
    await viewer.getByText(/3D requires WebGL2/).waitFor();
    assert.equal(await viewer.locator('canvas[tabindex]').count(),0);
  }
  await viewer.getByRole('button',{name:'Findings',exact:true}).click();
  await launch.waitFor();
};
