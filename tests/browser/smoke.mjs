// Browser smoke test: run `npm run build && npm run smoke` (set CHROME to a Chrome/Chromium binary if needed).
// 1. Loads a noisy drug-like SDF, clicks Optimize twice, and checks there are no console errors and that the
//    second click changes nothing (Optimize is idempotent).
// 2. Loads a chiral CHFClBr, selects the Br atom, drags it through the centre, and checks the stereocentre keeps
//    its handedness when the rest of the molecule relaxes around the dragged atom.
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

  // Atom selection and pinned relaxation keep a designated stereocentre.
  await page.reload();
  await page.setInputFiles('#upload-input', fileURLToPath(new URL('../fixtures/chiral-chfclbr.sdf', import.meta.url)));
  await page.waitForSelector('.group-ligand-info .pair-optimize', { timeout: 30000 });
  await page.waitForTimeout(500);
  const handedness = ([c, f, cl, br]) => {
    const [u, v, w] = [f, cl, br].map(p => [0, 1, 2].map(i => p[i] - c[i]));
    return Math.sign(u[0] * (v[1] * w[2] - v[2] * w[1]) + u[1] * (v[2] * w[0] - v[0] * w[2]) + u[2] * (v[0] * w[1] - v[1] * w[0]));
  };
  const chiralBefore = await exported();
  const canvas = { x: 370, y: 0, width: 830, height: 800 };
  // The leftmost drawn pixel belongs to an end atom; its screen position is read from a screenshot.
  const ink = await page.evaluate(async b64 => {
    const image = new Image(); image.src = 'data:image/png;base64,' + b64; await image.decode();
    const surface = document.createElement('canvas'); surface.width = image.width; surface.height = image.height;
    const context = surface.getContext('2d'); context.drawImage(image, 0, 0);
    const { data } = context.getImageData(0, 0, surface.width, surface.height);
    let left = null, minX = Infinity, maxX = -1;
    for (let y = 0; y < surface.height; y++) for (let x = 0; x < surface.width; x++) {
      const i = 4 * (y * surface.width + x);
      if (data[i] < 235 || data[i + 1] < 235 || data[i + 2] < 235) {
        if (x < minX) { minX = x; left = [x, y]; }
        maxX = Math.max(maxX, x);
      }
    }
    return { left, centerX: (minX + maxX) / 2 };
  }, (await page.screenshot({ clip: canvas })).toString('base64'));
  const px = canvas.x + ink.left[0] + 20, py = ink.left[1], cx = canvas.x + ink.centerX;
  await page.click('#box-mode');
  await page.mouse.move(px - 45, py - 45); await page.mouse.down();
  await page.mouse.move(px + 25, py + 45, { steps: 4 }); await page.mouse.up();
  await page.waitForTimeout(300);
  await page.keyboard.down('Shift');
  await page.mouse.move(px, py); await page.mouse.down();
  await page.mouse.move(cx, py, { steps: 10 }); await page.mouse.move(2 * cx - px, py, { steps: 10 });
  await page.mouse.up(); await page.keyboard.up('Shift');
  await page.waitForFunction(() => !document.querySelector('.pair-optimize.busy'));
  await page.waitForTimeout(500);
  const chiralAfter = await exported();
  const dragged = Math.hypot(...[0, 1, 2].map(i => chiralAfter[3][i] - chiralBefore[3][i]));
  console.log(`dragged atom moved ${dragged.toFixed(2)} Å; handedness ${handedness(chiralBefore)} -> ${handedness(chiralAfter)}`);
  if (dragged < 1) failures.push('dragging a selected atom moved nothing');
  if (handedness(chiralBefore) !== handedness(chiralAfter)) failures.push('stereocentre inverted after pinned relaxation');
} finally {
  await browser.close();
  await server.close();
}
if (failures.length) { console.error(failures.join('\n')); process.exit(1); }
console.log('browser smoke test passed');
