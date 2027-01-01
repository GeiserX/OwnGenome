'use strict';
const assert = require('node:assert/strict');
module.exports = async function tours(page) {
  const guide = page.locator('.gx-guide');
  await guide.getByRole('button',{name:'Medicines'}).click();
  assert.equal(await page.locator('.gx-tools select').inputValue(),'medicine');
  assert.match(await page.locator('.gx-lesson').textContent(), /prescriber/);
  await page.locator('.gx-row').filter({has:page.locator('.gx-gene',{hasText:/^CYP2D6$/})}).click();
  assert.match(await page.locator('.gx-drugs').textContent(), /codeine/);
  assert.match(await page.locator('.gx-drugs').textContent(), /reference/i);
  await page.locator('.gx-step').last().click();
  // The next medicine finding may have a reference list of its own.
  assert.doesNotMatch(await page.locator('#gx-finding').textContent(), /CYP2D6/);
  assert.doesNotMatch(await page.locator('.gx-detail').textContent(), /codeine/);
  const levels = page.locator('.gx-tools select');
  const other = await levels.locator('option:not([value=""]):not([value="medicine"])').first().getAttribute('value');
  await levels.selectOption(other);
  assert.ok(await page.locator('#gx-finding').textContent());
  assert.equal(await page.locator('.gx-drugs').count(),0);
  await guide.getByRole('button',{name:'All findings'}).click();
  assert.equal(await page.locator('.gx-tools select').inputValue(),'');
  assert.equal(await page.locator('.gx-counter').textContent().then(v=>v.split(' ')[0]),'1');
};
