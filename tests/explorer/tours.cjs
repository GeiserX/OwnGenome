'use strict';
const assert = require('node:assert/strict');
module.exports = async function tours(page) {
  const guide = page.locator('.gx-guide');
  await guide.getByRole('button',{name:'Medicines'}).click();
  assert.equal(await page.locator('.gx-tools select').inputValue(),'medicine');
  assert.match(await page.locator('.gx-lesson').textContent(), /prescriber/);
  assert.match(await page.locator('.gx-drugs').textContent(), /codeine/);
  assert.match(await page.locator('.gx-drugs').textContent(), /reference/i);
  await page.locator('.gx-step').last().click();
  assert.equal(await page.locator('.gx-drugs').count(),0);
  await guide.getByRole('button',{name:'All findings'}).click();
  assert.equal(await page.locator('.gx-tools select').inputValue(),'');
  assert.equal(await page.locator('.gx-counter').textContent().then(v=>v.split(' ')[0]),'1');
};
