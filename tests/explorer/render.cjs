// Run against the output of og live demo. Intercept every request, including
// third-party URLs. No page or asset needs a network connection.
'use strict';
const { chromium } = require('playwright');
const assert = require('node:assert/strict');
const path = require('node:path');

async function exercise(browser, site, renderer) {
  const page = await browser.newPage({ colorScheme: 'dark', reducedMotion: 'reduce',
    viewport: { width: 1440, height: 940 }, serviceWorkers: 'block' });
  const errors = [];
  page.on('pageerror', error => errors.push(error.message));
  await page.route('**/*', async route => {
    const url = new URL(route.request().url());
    if (url.origin !== 'https://demo.invalid') {
      errors.push('external request');
      return route.abort();
    }
    const file = path.join(site, url.pathname, url.pathname.endsWith('/') ? 'index.html' : '');
    try { await route.fulfill({ path: file }); }
    catch { await route.fulfill({ status: 404, body: '' }); }
  });
  await page.addInitScript(disable => {
    Object.defineProperty(navigator, 'gpu', { value: undefined });
    const original = HTMLCanvasElement.prototype.getContext;
    HTMLCanvasElement.prototype.getContext = function (kind, ...rest) {
      return disable && kind === 'webgl2' ? null : original.call(this, kind, ...rest);
    };
  }, renderer === 'canvas');
  page.setDefaultTimeout(30000);
  await page.goto('https://demo.invalid/runs/DEMO-001/');
  await page.locator('.gx-launch').click();
  const surface = page.locator('dialog.gx canvas');
  await surface.waitFor();
  assert.equal(await surface.getAttribute('data-renderer'), renderer);
  // Read the composited plot, including actual cytobands rather than its CSS background.
  const pixels = await surface.evaluate(async canvas => {
    const ctx = document.createElement('canvas').getContext('2d');
    ctx.canvas.width = canvas.width;
    ctx.canvas.height = canvas.height;
    canvas.closest('.gx').querySelector('.gx-rows button').click();
    // Sample in the paint frame before WebGL discards the drawing buffer.
    return new Promise(resolve => requestAnimationFrame(() => {
      ctx.drawImage(canvas, 0, 0);
      const data = ctx.getImageData(0, 0, canvas.width, canvas.height).data;
      let count = 0;
      for (let i = 3; i < data.length; i += 4) if (data[i]) count++;
      resolve(count);
    }));
  });
  assert.ok(pixels > 10000, renderer + ' did not paint the chromosomes');
  await require('./flight.cjs')(page,renderer);
  await require('./orbit.cjs')(page,renderer);
  await require('./tours.cjs')(page);
  const search = page.getByRole('searchbox', { name: 'Search visible report findings' });
  await search.fill('___empty___');
  assert.equal(await page.locator('.gx-rows button').count(), 0);
  assert.equal(await page.locator('.gx-save').isDisabled(), true);
  await search.fill('');
  const secondName = await page.locator('.gx-name').nth(1).textContent();
  const total = await page.locator('.gx-row').count();
  await page.locator('.gx-step').last().click();
  assert.equal(await page.locator('.gx-detail .gx-step').last().evaluate(b =>
    b.getAttribute('aria-describedby')?.split(' ').map(id => document.getElementById(id)?.textContent).join(' ') || ''), '2 / ' + total + ' ' + secondName);
  await page.locator('.gx-tools select').selectOption('medicine');
  assert.match(await page.locator('.gx-pos').first().textContent(), /^Gene span/);
  const download = page.waitForEvent('download');
  await page.locator('.gx-save').click();
  const file = JSON.parse(await require('node:fs/promises').readFile(await (await download).path(), 'utf8'));
  assert.equal(file.findings[0].placement, 'gene span');
  assert.ok(file.findings[0].plan.length);
  assert.ok(file.findings.every(f => f.level === file.findings[0].level));
  await page.locator('.gx-rows button').first().focus();
  await page.keyboard.press('Enter');
  await page.keyboard.press('Escape');
  await page.locator('dialog.gx').waitFor({ state: 'detached' });
  await page.setViewportSize({ width: 390, height: 844 });
  await page.locator('.gx-launch').click();
  assert.ok(await page.locator('dialog.gx').evaluate(d => d.scrollWidth <= d.clientWidth));
  if(renderer==='webgl2'){
    await page.setViewportSize({ width:1440, height:940 });
    await require('./mane.cjs')(page);
  }
  assert.deepEqual(errors, []);
  await page.close();
}

(async () => {
  assert.ok(process.argv[2], 'pass the synthetic demo directory');
  const browser = await chromium.launch({ executablePath: process.env.CHROME || undefined, args: ['--enable-unsafe-swiftshader', '--use-angle=swiftshader'] });
  try {
    for (const renderer of ['webgl2', 'canvas']) await exercise(browser, path.resolve(process.argv[2]), renderer);
  } finally { await browser.close(); }
})().catch(error => { console.error(error); process.exitCode = 1; });
