// Browser checks for CI: node e2e/plate.mjs after a build, with playwright installed.
import assert from 'node:assert/strict';
import { createServer } from 'node:http';
import { readFile } from 'node:fs/promises';
import { extname } from 'node:path';
import { chromium } from 'playwright';

const root = new URL('../dist/', import.meta.url);
const types = { '.html': 'text/html', '.js': 'text/javascript', '.css': 'text/css', '.json': 'application/json', '.vipr': 'text/plain' };
const server = createServer(async (req, res) => {
  const path = new URL(req.url, 'http://x').pathname.slice(1) || 'index.html';
  try {
    const body = await readFile(new URL(path, root));
    res.writeHead(200, { 'content-type': types[extname(path)] ?? 'application/octet-stream' }).end(body);
  } catch {
    res.writeHead(404).end();
  }
});
await new Promise((r) => server.listen(0, '127.0.0.1', r));
const url = `http://127.0.0.1:${server.address().port}/`;
const browser = await chromium.launch();
try {
  for (const width of [375, 1024, 1440]) {
    const page = await browser.newPage({ viewport: { width, height: 900 } });
    const errors = [];
    page.on('pageerror', (e) => errors.push(String(e)));
    page.on('response', (r) => r.status() >= 400 && errors.push(`${r.status()} ${r.url()}`));
    await page.goto(url);
    await page.waitForFunction(() => document.querySelectorAll('#facts dd').length === 4);
    for (const method of ['simplex', 'cuts', 'branch']) {
      await page.check(`input[value=${method}]`, { force: true });
      for (let k = 0; k < 5; ++k) {
        await page.selectOption('#preset', String(k));
        await page.locator('#scrub').focus();
        await page.keyboard.press('End');
        const over = await page.evaluate(() => document.documentElement.scrollWidth - innerWidth);
        assert.ok(over <= 0, `${method} ${k}: ${over}px sideways at ${width}`);
      }
    }
    // No word is split: every word of every text node fits on one line.
    const split = await page.evaluate(() => {
      const bad = [];
      const walk = document.createTreeWalker(document.body, NodeFilter.SHOW_TEXT);
      for (let n = walk.nextNode(); n; n = walk.nextNode()) {
        if (n.parentElement.closest('script,style,svg,select')) continue;
        for (const m of n.data.matchAll(/\S+/g)) {
          const r = document.createRange();
          r.setStart(n, m.index);
          r.setEnd(n, m.index + m[0].length);
          const tops = new Set([...r.getClientRects()].map((b) => Math.round(b.top)));
          if (tops.size > 1 && /^[\p{L}\d]+$/u.test(m[0])) bad.push(m[0]);
        }
      }
      return bad;
    });
    assert.deepEqual(split, []);
    // Known optimum, then a facet moved with the keyboard changes it.
    await page.selectOption('#preset', '0');
    await page.check('input[value=cuts]', { force: true });
    await page.locator('#scrub').focus();
    await page.keyboard.press('End');
    assert.match(await page.textContent('#verdict'), /optimum 55 at/);
    await page.locator('g.handle[aria-label="Move facet 2"]').focus();
    for (let k = 0; k < 7; ++k) await page.keyboard.press('ArrowLeft');
    assert.doesNotMatch(await page.textContent('#verdict'), /optimum 55 at/);
    // The assay accepts the certificate and rejects a changed claim.
    await page.click('#check');
    await page.waitForFunction(() => document.querySelector('#finding').classList.contains('ok'), null, { timeout: 20000 });
    let rejected = 0;
    for (let k = 0; k < 6; ++k) {
      await page.click('#spoil');
      await page.click('#check');
      await page.waitForFunction(() => /ok|bad/.test(document.querySelector('#finding').className), null, { timeout: 20000 });
      rejected += await page.evaluate(() => Number(document.querySelector('#finding').classList.contains('bad')));
    }
    assert.ok(rejected >= 3, `${rejected} of 6 spoiled certificates rejected`);
    assert.deepEqual(errors, []);
    await page.close();
  }
  console.log('plate: all browser checks passed');
} finally {
  await browser.close();
  server.close();
}
