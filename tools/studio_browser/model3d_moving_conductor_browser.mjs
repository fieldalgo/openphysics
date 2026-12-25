// Real-browser checks of the 3D model's moving conductors (em.moving_conductor3d) in the workspace.
// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//
// A local check, not wired into CI: it needs Playwright with a Chromium it can launch
// (not a repository dependency). From the repository root, with a Studio server running:
//   python -m simcase.studio --no-browser --port 8765 &
//   node tools/studio_browser/model3d_moving_conductor_browser.mjs http://127.0.0.1:8765 out-dir
// Checks, at 1440 × 900 and 390 × 844, on the rotating sphere at 40 mm throughout (written as a file):
//  Open, Run, every colour quantity drawn with its unit (T, A/m², W/m³, m/s, 1), the probe, the values with each moving
//  body's Lorentz force, torque and loss and the acknowledged warning; no console error, no CSP violation, a drawn
//  canvas, no horizontal scroll at 390.
// It writes report.json and screenshots to out-dir and exits non-zero if a check fails.
import {createRequire} from 'node:module';
import {mkdir, readFile, writeFile} from 'node:fs/promises';
import {join, dirname} from 'node:path';
import {fileURLToPath} from 'node:url';

const require = createRequire(import.meta.url);
const {chromium} = require('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8765';
const out = process.argv[3] || 'model3d-moving-conductor-browser';
const ROOT = join(dirname(fileURLToPath(import.meta.url)), '..', '..');
const EXAMPLES = join(ROOT, 'examples', 'simcase');
await mkdir(out, {recursive: true});
const report = {base, checks: {}};
let failed = false;
const record = (name, ok, detail) => { report.checks[name] = {ok, ...detail}; if (!ok) failed = true; console.log(`${ok ? 'PASS' : 'FAIL'} ${name}`); };
const sessionText = doc => JSON.stringify({format: 'openphysics-studio-session', version: 2, application: 'model3d', document: doc});
const BARS = {magnetic_flux_density_magnitude: / T /, current_density_magnitude: / A\/m² /, joule_power_density: / W\/m³ /,
  speed: / m\/s /, magnetic_peclet_number: / \(dimensionless\) /};

async function open(browser, viewport) {
  const page = await browser.newPage({viewport});
  const seen = {console: [], pageErrors: []};
  page.on('console', m => { if (m.type() === 'error') seen.console.push(m.text()); });
  page.on('pageerror', e => seen.pageErrors.push(String(e)));
  await page.addInitScript(() => {
    window.__csp = []; document.addEventListener('securitypolicyviolation', e => window.__csp.push(e.violatedDirective + ' ' + e.blockedURI));
  });
  await page.goto(base + '/workspace');
  await page.waitForSelector('[data-model3d-card]');
  return {page, seen};
}
const checked = page => page.waitForFunction(() => { const box = document.getElementById('mp-messages');
  return box && !box.hidden && box.dataset.m3State === 'checked'; }, null, {timeout: 120000});
const completed = (page, n, timeout = 900000) => page.waitForFunction(n => /Run \d+ done|complete/.test(document.getElementById('mp-messages')?.textContent || '')
  && (document.getElementById('mp-messages')?.textContent || '').includes(`Run ${n}`) && document.getElementById('m3-result-canvas'), n, {timeout});
const openFile = (page, name, text) => page.setInputFiles('#session-file', {name, mimeType: 'application/json', buffer: Buffer.from(text)});
const quantities = page => page.$$eval('#m3-quantity option', o => o.map(x => x.value));
async function canvasState(page, selector) {
  return page.evaluate(sel => {
    const c = document.querySelector(sel), r = c.getBoundingClientRect(), probe = document.createElement('canvas');
    probe.width = c.width; probe.height = c.height; const g = probe.getContext('2d'); g.drawImage(c, 0, 0);
    const d = g.getImageData(0, 0, probe.width, probe.height).data; let drawn = 0;
    const [r0, g0, b0] = [d[0], d[1], d[2]];
    for (let i = 0; i < d.length; i += 4) if (Math.abs(d[i] - r0) + Math.abs(d[i + 1] - g0) + Math.abs(d[i + 2] - b0) > 24) drawn++;
    return {visible: r.width > 0 && r.height > 0 && getComputedStyle(c).display !== 'none', drawn,
      scrollWidth: document.documentElement.scrollWidth, innerWidth: window.innerWidth,
      bar: document.querySelector('.m3-colourbar:not(.m3-cut-bar)')?.getAttribute('aria-label') ?? null};
  }, selector);
}

const browser = await chromium.launch();
try {
  const shipped = JSON.parse(await readFile(join(EXAMPLES, '..', '..', 'tests', 'simcase', 'moving_sphere_40mm.json'), 'utf8'));
  for (const viewport of [{width: 1440, height: 900}, {width: 390, height: 844}]) {
    const tag = `sphere-${viewport.width}`;
    const {page, seen} = await open(browser, viewport);
    await openFile(page, 'sphere.json', sessionText(shipped)); await checked(page);
    await page.screenshot({path: join(out, `${tag}-open.png`)});
    await page.click('#m3-run');
    await completed(page, 1);
    const states = [];
    for (const q of await quantities(page)) {
      await page.selectOption('#m3-quantity', q); await page.waitForTimeout(200);
      states.push({field: q, ...(await canvasState(page, '#m3-result-canvas'))});
      await page.screenshot({path: join(out, `${tag}-${q}.png`)});
    }
    for (const [k, a] of ['x', 'y', 'z'].entries()) await page.fill(`[data-m3-probe] [name=${a}]`, ['10', '20', '5'][k]);
    await page.click('[data-m3-probe] button[type=submit]');
    await page.waitForFunction(() => (document.getElementById('m3-probe-result')?.textContent || '').length > 0, null, {timeout: 30000});
    const probe = (await page.textContent('#m3-probe-result')).trim();
    const values = await page.evaluate(() => document.body.innerText);
    const violations = await page.evaluate(() => window.__csp);
    const fields = states.map(s => s.field).join();
    const narrow = viewport.width === 390 ? states.every(s => s.scrollWidth <= s.innerWidth) : true;
    const bars = Object.entries(BARS).every(([q, re]) => states.filter(s => s.field === q).length === 1
      && states.filter(s => s.field === q).every(s => s.bar && re.test(s.bar)));
    const valuesOk = ['Moving body ball: Lorentz force', 'Moving body ball: Lorentz torque', 'Moving body ball: Loss', 'Conductor loss',
      'W-MOVING-RESOLUTION', 'acknowledged:'].every(w => values.includes(w));
    record(`S11 ${tag}`, !seen.console.length && !seen.pageErrors.length && !violations.length
      && states.length === 5 && states.every(s => s.visible && s.drawn > 0) && narrow && bars && valuesOk && probe.length > 0,
      {console: seen.console, pageErrors: seen.pageErrors, csp: violations, fields, bars: states.map(s => s.bar),
        drawn: states.map(s => s.drawn), scroll: states.map(s => [s.scrollWidth, s.innerWidth]), valuesOk, probe});
    await page.close();
  }
} finally {
  await browser.close();
  await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 1));
}
process.exit(failed ? 1 : 0);
