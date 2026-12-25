// Real-browser checks of Studio's Particles and rays page in the workspace.
// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//
// A local check, not wired into CI: it needs Playwright with a Chromium it can launch
// (not a repository dependency). From the repository root, with a Studio server running:
//   python -m simcase.studio --no-browser --port 8765 &
//   node tools/studio_browser/tracing_browser.mjs http://127.0.0.1:8765 out-dir
// Pre-registered checks (thresholds fixed before measuring):
//  T3  a particle is drawn where the camera formula, written out here, puts it: within 1 pixel. The proton of the
//      shipped example turns on a known circle, so its place is written out here as well.
//  T4  a run above the limits says "2000 of 10000 paths are drawn" and its tables count 10000.
//  T6  a refused document shows the reader's words, path and code; the warning of the settling beads is shown.
//  T7  Cancel ends a run without a result, and the next run works.
//  T8  each example is drawn within 10 s of pressing Run; the record of 400,000 points is drawn within 5 s of its
//      arrival; one move of the time slider takes at most 100 ms (median).
//      The last is not met reliably without a graphics card (76 to 108 ms in seven sessions, 2026-12-23).
//  T9  at 1440 × 900 and 390 × 844: no console error, page error or CSP violation, no horizontal overflow; opening an
//      example, running it, changing the time and turning the view with the keyboard alone.
//  T10 the page in Korean has no English sentence of its own left.
// It writes report.json and screenshots to out-dir and exits non-zero if a check fails.
import {createRequire} from 'node:module';
import {mkdir, readFile, writeFile} from 'node:fs/promises';
import {join} from 'node:path';

const require = createRequire(import.meta.url);
const {chromium} = require('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8765';
const out = process.argv[3] || 'tracing-browser';
await mkdir(out, {recursive: true});
const report = {base, checks: {}};
let failed = false;
const record = (name, ok, detail) => { report.checks[name] = {ok, ...detail}; if (!ok) failed = true; console.log(`${ok ? 'PASS' : 'FAIL'} ${name} ${JSON.stringify(detail)}`); };
const example = async name => JSON.parse(await readFile(new URL(`../../examples/simcase/tracing_${name}.json`, import.meta.url), 'utf8'));
const median = a => [...a].sort((x, y) => x - y)[Math.floor(a.length / 2)];

async function openPage(browser, viewport, lang = null) {
  const page = await browser.newPage({viewport});
  const seen = {console: [], pageErrors: []};
  page.on('console', m => { if (m.type() === 'error') seen.console.push(m.text()); });
  page.on('pageerror', e => seen.pageErrors.push(String(e)));
  page.on('dialog', d => d.accept());   // another document may take the place of one whose run is not saved
  await page.addInitScript(() => {
    performance.setResourceTimingBufferSize(5000);
    window.__csp = []; document.addEventListener('securitypolicyviolation', e => window.__csp.push(e.violatedDirective + ' ' + e.blockedURI));
    // the moment the arrival table and the drawing are on the page
    new MutationObserver(() => { if (document.querySelector('[data-trace-arrivals]')) { if (!window.__drawn) { window.__drawn = -1;
      requestAnimationFrame(() => requestAnimationFrame(() => { window.__drawn = performance.now(); })); } } else window.__drawn = 0; }).observe(document, {childList: true, subtree: true});
  });
  await page.goto(base + '/workspace' + (lang ? `?lang=${lang}` : ''));
  await page.waitForSelector('[data-template="tracing"]');
  return {page, seen};
}
async function openCard(page) {
  await page.click('[data-template="tracing"]');
  await page.waitForSelector('[data-trace-example] option[value="3"]', {state: 'attached', timeout: 30000});
}
const ready = page => page.waitForSelector('[data-trace-run]:not([disabled])', {timeout: 30000});
async function openDocument(page, doc, name = 'document.json') {
  await page.setInputFiles('[data-trace-file]', {name, mimeType: 'application/json', buffer: Buffer.from(JSON.stringify(doc))});
}
async function runExample(page, i, timeout = 120000) {
  await page.selectOption('[data-trace-example]', String(i));
  await page.waitForFunction(() => !document.querySelector('[data-trace-arrivals]')); await ready(page);
  return pressRun(page, timeout);
}
async function pressRun(page, timeout = 120000) {
  const start = await page.evaluate(() => performance.now());
  await page.click('[data-trace-run]');
  await page.waitForFunction(() => window.__drawn > 0, null, {timeout});
  return (await page.evaluate(() => window.__drawn) - start) / 1000;
}
const clean = async (page, seen) => ({console: seen.console, pageErrors: seen.pageErrors, csp: await page.evaluate(() => window.__csp),
  overflow: await page.evaluate(() => document.documentElement.scrollWidth - document.documentElement.clientWidth)});
const isClean = c => !c.console.length && !c.pageErrors.length && !c.csp.length && c.overflow <= 0;
const setTime = (page, k) => page.$eval('[data-trace-time]', (el, v) => { el.value = String(v); el.dispatchEvent(new Event('input', {bubbles: true})); }, k);

/** The centre of the marker disc of one colour in a canvas picture: the mean of the pixels whose 3 x 3 neighbours all
 *  have the colour, so that the thin line of the path does not count. In CSS pixels of the canvas. */
async function discCentre(reader, png, colour) {
  return reader.evaluate(async ([data, c]) => {
    const image = new Image(); image.src = 'data:image/png;base64,' + data; await image.decode();
    const cv = document.createElement('canvas'); cv.width = image.width; cv.height = image.height;
    const g = cv.getContext('2d'); g.drawImage(image, 0, 0); const d = g.getImageData(0, 0, cv.width, cv.height).data, w = cv.width, h = cv.height;
    const is = (x, y) => { const i = 4 * (y * w + x); return Math.abs(d[i] - c[0]) + Math.abs(d[i + 1] - c[1]) + Math.abs(d[i + 2] - c[2]) < 24; };
    let n = 0, sx = 0, sy = 0;
    for (let y = 1; y < h - 1; y++) for (let x = 1; x < w - 1; x++) {
      let all = true; for (let v = -1; v <= 1 && all; v++) for (let u = -1; u <= 1 && all; u++) all = is(x + u, y + v);
      if (all) { n++; sx += x + 0.5; sy += y + 0.5; }
    }
    return n ? {n, x: sx / n, y: sy / n} : null;
  }, [png.toString('base64'), colour]);
}

/** T3: the proton of the shipped example, at five times. */
async function places(browser, viewport) {
  const {page, seen} = await openPage(browser, viewport), reader = await browser.newPage();
  await openCard(page); await runExample(page, 1);
  await page.$eval('[data-trace-canvas]', e => e.scrollIntoView({block: 'center'}));
  // the shipped camera: seen along (1, 1, 1) with z up, 1.1 half diagonals to the nearer edge of the canvas
  const half = [20, 20, 10], R = Math.hypot(...half), q = 1.602176634e-19, mass = 1.67262192595e-27, B = 0.1, v = 1e5;
  const radius = mass * v / (q * B) * 1e3, omega = q * B / mass, worst = [];
  for (const k of [0, 5, 13, 26, 40]) {
    await setTime(page, k); await page.waitForTimeout(150);
    const canvas = await page.$('[data-trace-canvas]');
    // inside the 1 px border of the canvas
    const [w, h] = await canvas.evaluate(e => [e.clientWidth, e.clientHeight]);
    const png = await canvas.screenshot(), t = k * 0.05e-6;
    const p = [20 + radius * Math.sin(omega * t) - 20, 30 - radius * (1 - Math.cos(omega * t)) - 20, 5 - 10];
    const scale = Math.min(w, h) / 2 / (1.1 * R);
    const x = w / 2 + scale * (p[1] - p[0]) / Math.SQRT2, y = h / 2 - scale * (2 * p[2] - p[0] - p[1]) / Math.sqrt(6);
    const disc = await discCentre(reader, png, [44, 111, 156]);
    worst.push(disc ? Number(Math.hypot(disc.x - 1 - x, disc.y - 1 - y).toFixed(3)) : null);
  }
  record(`T3 ${viewport.width}x${viewport.height}`, worst.every(d => d !== null && d <= 1), {pixels: worst});
  await page.screenshot({path: join(out, `t3-${viewport.width}.png`)});
  const c = await clean(page, seen);
  record(`T9 clean after T3 ${viewport.width}`, isClean(c), c);
  await page.close(); await reader.close();
}

async function examples(browser, viewport, lang) {
  const {page, seen} = await openPage(browser, viewport, lang), seconds = [], drawn = [], names = ['electrons', 'proton', 'beads', 'rays'];
  await openCard(page);
  for (const i of [0, 1, 2, 3]) {
    seconds.push(Number((await runExample(page, i)).toFixed(2)));
    drawn.push(await page.textContent('[data-trace-drawn]'));
    for (const by of await page.$$eval('[data-trace-by] option', os => os.map(o => o.value))) await page.selectOption('[data-trace-by]', by);
    const over = await page.evaluate(() => document.documentElement.scrollWidth - document.documentElement.clientWidth);
    if (over > 0) seen.pageErrors.push(`overflow ${over} px in example ${i}`);
    if (i === 2) {
      const warnings = await page.$$eval('[data-run-warnings] li', w => w.map(x => x.textContent));
      record(`T6 warning shown ${lang} ${viewport.width}`, warnings.length === 1 && /added mass/.test(warnings[0]), {warnings});
    }
    await page.selectOption('[data-trace-by]', 'status');
    if (i === 3) {
      // a click on a ray's end reads it
      const box = await page.$eval('[data-trace-canvas]', e => { e.scrollIntoView({block: 'center'}); const r = e.getBoundingClientRect(); return {x: r.left, y: r.top, w: r.width, h: r.height}; });
      for (let dy = -0.45; dy < 0 && !/\d/.test(await page.textContent('[data-trace-pick]')); dy += 0.03) await page.mouse.click(box.x + box.w / 2, box.y + box.h * (0.5 + dy));
      const text = await page.textContent('[data-trace-pick]');
      record(`a ray is read ${lang} ${viewport.width}`, / mm/.test(text), {text});
    }
    await page.$eval('[data-trace-canvas]', e => e.scrollIntoView({block: 'center'}));
    await page.screenshot({path: join(out, `${names[i]}-${lang}-${viewport.width}.png`)});
  }
  record(`T8 examples ${lang} ${viewport.width}`, seconds.every(s => s <= 10), {seconds, drawn});
  if (lang === 'ko') {
    const text = await page.evaluate(() => [document.querySelector('[data-trace-page]').innerText, document.querySelector('#tree').innerText].join('\n'));
    const left = text.split('\n').filter(l => /[A-Za-z]{3,} [A-Za-z]{2,}/.test(l) && !/[\uac00-\ud7a3]/.test(l) && !/Electrons between|Protons turning|Glass beads|Parallel rays/.test(l));
    record(`T10 no English sentence left ${viewport.width}`, left.length === 0, {left});
  }
  const c = await clean(page, seen);
  record(`T9 clean ${lang} ${viewport.width}`, isClean(c), c);
  await page.close();
}

/** T9: from the library to a changed time with the keyboard alone. */
async function keyboard(browser) {
  const {page} = await openPage(browser, {width: 1440, height: 900});
  const tabTo = async selector => { for (let i = 0; i < 120; i++) { if (await page.evaluate(s => document.activeElement?.matches(s), selector)) return i; await page.keyboard.press('Tab'); } throw new Error(`Tab never reaches ${selector}`); };
  const detail = {};
  detail.card = await tabTo('[data-template="tracing"]'); await page.keyboard.press('Enter');
  await page.waitForSelector('[data-trace-example] option[value="3"]', {state: 'attached'}); await ready(page);
  detail.example = await tabTo('[data-trace-example]');
  await page.keyboard.press('ArrowDown'); await page.waitForTimeout(600); await ready(page);
  detail.opened = await page.textContent('#inspector h2');
  detail.focusKept = await page.evaluate(() => document.activeElement?.matches('[data-trace-example]'));
  detail.run = await tabTo('[data-trace-run]'); await page.keyboard.press('Enter');
  await page.waitForFunction(() => window.__drawn > 0, null, {timeout: 60000});
  detail.focusAfterRun = await page.evaluate(() => document.activeElement?.matches('[data-trace-run]'));
  detail.slider = await tabTo('[data-trace-time]');
  const before = await page.textContent('[data-trace-time-label]'); await page.keyboard.press('ArrowLeft');
  detail.time = [before, await page.textContent('[data-trace-time-label]')];
  detail.canvas = await tabTo('[data-trace-canvas]');
  const shot = async () => (await (await page.$('[data-trace-canvas]')).screenshot()).toString('base64');
  const a = await shot(); await page.keyboard.press('ArrowLeft'); await page.waitForTimeout(100); detail.turned = a !== await shot();
  record('T9 keyboard alone', /Protons/.test(detail.opened) && detail.focusKept && detail.focusAfterRun && detail.time[0] === '2 µs' && detail.time[1] === '1.95 µs' && detail.turned, detail);
  await page.close();
}

async function refusedAndCancelled(browser) {
  const {page, seen} = await openPage(browser, {width: 1440, height: 900});
  await openCard(page);
  const bad = await example('electron_gap'); bad.physics.beam.steps_per_interval = 0;
  await openDocument(page, bad);
  const text = await page.textContent('[data-trace-refused]', {timeout: 20000});
  record('T6 refusal', /physics\.beam\.steps_per_interval/.test(text) && /E-[A-Z-]+/.test(text) && await page.$eval('[data-trace-run]', b => b.disabled), {text});
  await openDocument(page, await example('settling_duct')); await ready(page);
  await page.click('[data-trace-run]'); await page.waitForTimeout(300);
  const start = Date.now(); await page.click('[data-trace-cancel]');
  await ready(page); const seconds = (Date.now() - start) / 1000;
  const kept = await page.$('[data-trace-arrivals]') !== null, notice = await page.evaluate(() => /Run cancelled; no result was kept/.test(document.body.innerText));
  // at once: before the server has named the run
  await page.click('[data-trace-run]'); await page.$eval('[data-trace-cancel]', b => b.click()); await ready(page);
  const early = await page.$('[data-trace-arrivals]') !== null;
  const next = await pressRun(page);
  record('T7 cancel', !kept && !early && notice && seconds <= 5 && next <= 10, {seconds, kept, early, notice, next});
  const c = await clean(page, seen); record('T9 clean after a refusal', isClean({...c, console: c.console.filter(t => !/400/.test(t))}), c);
  await page.close();
}

/** A run's end belongs to its own document, and a long run is announced, not dropped. The server's answers are played. */
async function lateAnswers(browser) {
  const {page} = await openPage(browser, {width: 1440, height: 900});
  let answer = {status: 'running'}, cancels = 0;
  await page.route('**/api/tracing/run', r => r.fulfill({json: {run: 't3d-played', status: 'running'}}));
  await page.route('**/api/tracing/runs/t3d-played', r => r.fulfill({json: answer}));
  await page.route('**/api/tracing/runs/t3d-played/cancel', r => { cancels++; return r.fulfill({json: {status: 'running'}}); });
  await openCard(page); await ready(page);
  await page.click('[data-trace-run]'); await page.waitForTimeout(600);
  await page.evaluate(() => { const now = Date.now; Date.now = () => now() + 16 * 60 * 1000; });
  await page.waitForFunction(() => /Still running after 15 minutes/.test(document.body.innerText), null, {timeout: 5000}).catch(() => {});
  const long = await page.evaluate(() => [/Still running after 15 minutes/.test(document.body.innerText), !!document.querySelector('[data-trace-cancel]')]);
  record('a long run goes on with Cancel', long[0] && long[1], {long});
  await page.selectOption('[data-trace-example]', '1'); await page.waitForTimeout(600);
  const held = await page.evaluate(() => /Wait for the run of Particles and rays to finish, or cancel it/.test(document.body.innerText));
  record('another example is held until the run is cancelled', held && cancels === 0, {held, cancels});
  await page.click('[data-trace-cancel]');
  await page.selectOption('[data-trace-example]', '1'); await page.waitForTimeout(600);
  answer = {status: 'failed', error: {detail: 'the refusal of the run before', code: 'E-DOMAIN', path: 'physics'}};
  await ready(page); await page.waitForTimeout(400);
  const after = {refused: await page.$('[data-trace-refused]') !== null, said: await page.evaluate(() => /the refusal of the run before/.test(document.body.innerText)), cancels};
  record('a refusal stays with its own document', !after.refused && !after.said && cancels === 1, after);
  await page.close();
}

/** T4 and T8: 10,000 particles at 200 times; 2,000 of them, 400,000 points, are drawn. */
async function limit(browser) {
  const {page, seen} = await openPage(browser, {width: 1440, height: 900});
  await openCard(page);
  const doc = await example('electron_gap');
  doc.physics.beam.releases.cathode.grid.counts = [100, 100]; doc.physics.beam.steps_per_interval = 20;
  doc.study.time.values = Array.from({length: 200}, (_, k) => Number((5 * k / 199).toFixed(6)));
  await openDocument(page, doc); await ready(page);
  const pressed = await pressRun(page, 300000);
  const m = await page.evaluate(() => { const r = performance.getEntriesByType('resource').filter(e => e.name.endsWith('/record')).at(-1); return {received: (window.__drawn - r.responseEnd) / 1000, bytes: r.decodedBodySize}; });
  const moves = await page.evaluate(async () => {
    const slider = document.querySelector('[data-trace-time]'), gl = document.querySelector('[data-trace-canvas]').getContext('webgl2'), out = [], pixel = new Uint8Array(4);
    for (let i = 0; i < 21; i++) {
      const start = performance.now(); slider.value = String((i * 37) % 200); slider.dispatchEvent(new Event('input', {bubbles: true}));
      gl.readPixels(0, 0, 1, 1, gl.RGBA, gl.UNSIGNED_BYTE, pixel);           // waits until the picture is drawn
      out.push(performance.now() - start); await new Promise(r => requestAnimationFrame(r));
    }
    return out;
  });
  const drawn = await page.textContent('[data-trace-drawn]');
  const counted = await page.$$eval('[data-trace-statuses] td', t => t.reduce((s, x) => s + Number(x.textContent), 0));
  await page.$eval('[data-trace-canvas]', e => e.scrollIntoView({block: 'center'})); await page.screenshot({path: join(out, 'limit.png')});
  record('T4 notice', drawn.startsWith('2000 of 10000 paths are drawn; the tables count all 10000.') && counted === 10000, {drawn, counted});
  record('T8 record of 400,000 points drawn', m.received <= 5, {...m, pressed});
  record('T8 one move of the slider', median(moves) <= 100, {median: Number(median(moves).toFixed(1)), greatest: Number(Math.max(...moves).toFixed(1))});
  const c = await clean(page, seen); record('T9 clean at the limit', isClean(c), c);
  await page.close();
}

const browser = await chromium.launch();
try {
  for (const viewport of [{width: 1440, height: 900}, {width: 390, height: 844}]) {
    await places(browser, viewport);
    await examples(browser, viewport, 'en');
    await examples(browser, viewport, 'ko');
  }
  await keyboard(browser); await refusedAndCancelled(browser); await lateAnswers(browser); await limit(browser);
} finally {
  await browser.close();
}
await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 1) + '\n');
console.log(failed ? 'FAILED' : 'all checks passed');
process.exit(failed ? 1 : 0);
