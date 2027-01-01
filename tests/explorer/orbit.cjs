// Synthetic reference deliberately unrelated to any report finding.
'use strict';
const assert = require('node:assert/strict');
module.exports = async function orbit(page, renderer) {
  const protein = 'ENSP00000000001.2';
  const points = Array.from({length:64}, (_, i) => [
    2.3 * Math.cos(i*1.74), 2.3 * Math.sin(i*1.74), 1.5*i, 86.25
  ]);
  let requests = 0;
  await page.route('https://demo.invalid/map/protein', route => {
    const r = route.request();
    assert.equal(r.method(), 'POST');
    assert.equal(r.postData(), protein);
    requests++;
    return route.fulfill({json:{v:1, source:'AlphaFold DB', release:6, license:'CC BY 4.0',
      accession:'P12345', protein, sequence:'A'.repeat(points.length), points}});
  });
  await page.locator('.gx-protein').click();
  // The public replay uses a fixed, attributed structure and never posts a query.
  await page.locator('.gx-confidence').waitFor();
  assert.match(await page.locator('.gx-structure > [role=status]').textContent(), /NUDT4B.*A0A024RBG1/);
  assert.match(await page.locator('.gx-confidence').textContent(), /77\.88/);
  assert.equal(await page.locator('.gx-structure input:visible').count(), 0);
  assert.equal(requests, 0);
  await page.locator('.gx-back').click();
  await page.locator('.gx-close').click();
  await page.locator('dialog.gx').waitFor({state:'detached'});
  // Reopen with the live inspector. The page's underlying map continues
  // to use the synthetic replay data captured on initialisation.
  await page.evaluate(() => { document.documentElement.dataset.mode = 'live'; });
  await page.locator('.gx-launch').click();
  await page.locator('.gx-protein').click();
  const input = page.locator('.gx-structure input');
  await input.fill(protein + ':p.Ala10Gly');
  await input.press('Enter');
  await page.locator('.gx-confidence').waitFor();
  assert.match(await page.locator('.gx-confidence').textContent(), /86\.25/);
  assert.equal(requests,1);
  assert.match(await page.locator('.gx-neighbours li').first().textContent(), /pLDDT 86\.25/);
  if (renderer === 'webgl2') {
    const canvas = page.locator('.gx-structure canvas');
    assert.equal(await canvas.getAttribute('role'),'application');
    assert.match(await canvas.getAttribute('aria-label'), /ENSP00000000001.*A10/);
    await canvas.focus();
    const before = await canvas.screenshot();
    await canvas.press('ArrowRight');
    const after = await canvas.screenshot();
    assert.notDeepEqual(before,after);
    await canvas.press('End');
    await page.getByText(/Cutaway/).waitFor();
    assert.notDeepEqual(after, await canvas.screenshot());
    await canvas.evaluate(c => c.getContext('webgl2').getExtension('WEBGL_lose_context').loseContext());
    await page.getByText(/3D requires WebGL2/).waitFor();
    assert.equal(await page.evaluate(()=>document.activeElement.matches('.gx-model-view p')),true);
  } else {
    assert.equal(await page.locator('.gx-structure canvas').count(),0);
    assert.ok(await page.locator('.gx-neighbours li').count());
  }
  await input.fill(protein + ':p.Cys10Gly');
  await input.press('Enter');
  await page.getByText(/No verified mapping/).waitFor();
  assert.equal(await page.locator('.gx-structure canvas').count(),0);
  await page.locator('.gx-back').click();
};
