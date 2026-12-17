// Browser smoke test: run `npm run build && npm run smoke` (set CHROME to a Chrome/Chromium binary if needed).
// Loads a noisy drug-like SDF, clicks Optimize twice, and checks there are no console errors and that the
// second click changes nothing (Optimize is idempotent).
import { existsSync } from 'node:fs';
import { fileURLToPath } from 'node:url';
import { chromium } from 'playwright-core';
import { preview } from 'vite';

const chrome = process.env.CHROME || ['/usr/bin/google-chrome', '/usr/bin/chromium', '/usr/bin/chromium-browser',
  '/Applications/Google Chrome.app/Contents/MacOS/Google Chrome'].find(existsSync);
if (!chrome) throw new Error('Set CHROME to a Chrome or Chromium executable.');
const server = await preview({ preview: { port: 0, open: false } });
const url = server.resolvedUrls.local[0];
const browser = await chromium.launch({ executablePath: chrome, args: ['--no-sandbox', '--use-gl=swiftshader', '--enable-unsafe-swiftshader'] });
const failures = [];
try {
  const page = await browser.newPage();
  page.on('pageerror', error => failures.push(`page error: ${error.message}`));
  page.on('console', message => { if (message.type() === 'error') failures.push(`console: ${message.text()}`); });
  await page.goto(url);
  await page.setInputFiles('#upload-input', fileURLToPath(new URL('../fixtures/noisy-tadalafil.sdf', import.meta.url)));
  await page.waitForSelector('.group-ligand-info .pair-optimize', { timeout: 30000 });
  const exported = async () => {
    const download = page.waitForEvent('download');
    await page.click('#export-pdb');
    const path = await (await download).path();
    const { readFileSync } = await import('node:fs');
    return readFileSync(path, 'utf8').split('\n').filter(line => /^(ATOM|HETATM)/.test(line))
      .map(line => [30, 38, 46].map(start => +line.slice(start, start + 8)));
  };
  const optimize = async () => {
    const started = Date.now();
    await page.click('.group-ligand-info .pair-optimize');
    await page.waitForFunction(() => !document.querySelector('.pair-optimize.busy'), null, { timeout: 30000 });
    await page.waitForTimeout(400);
    return Date.now() - started;
  };
  const before = await exported();
  const milliseconds = await optimize();
  const first = await exported();
  await optimize();
  const second = await exported();
  const move = (a, b) => Math.max(...a.map((p, i) => Math.hypot(p[0] - b[i][0], p[1] - b[i][1], p[2] - b[i][2])));
  console.log(`first Optimize moved atoms up to ${move(before, first).toFixed(2)} Å in ${milliseconds} ms`);
  console.log(`second Optimize moved atoms up to ${move(first, second).toFixed(4)} Å`);
  if (move(before, first) < 0.1) failures.push('first Optimize changed nothing');
  if (move(first, second) > 0.01) failures.push('second Optimize is not a no-op');
} finally {
  await browser.close();
  await server.close();
}
if (failures.length) { console.error(failures.join('\n')); process.exit(1); }
console.log('browser smoke test passed');
