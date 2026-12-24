// Real-browser checks of Studio's 2D physics page with the semiconductor adapter, in the workspace.
// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//
// A local check, not wired into CI: it needs Playwright with a Chromium it can launch
// (not a repository dependency). From the repository root, with a Studio server running:
//   python -m simcase.studio --no-browser --port 8765 &
//   node tools/studio_browser/physics2d_semiconductor_browser.mjs http://127.0.0.1:8765 out-dir
// Pre-registered checks (2026-12-22, with amendment 1), each at 1440 × 900 and 390 × 844:
//  B7  the pn diode opened from the Problem types menu, run: a bias slider of six points at the last one; Home moves
//      it to the equilibrium and the arrows to point 1 (its words change, the map, the contact rows and the I–V
//      marker follow); n is the default field, on the log scale, the line under the map giving the floor and its
//      unit; Enter probes the view's centre, a grid node on the junction, and reads the record's own n there; the
//      I–V graph on log |I| with the reverse-bias point hollow and the shown point marked; the balance line's
//      imbalance within its bound; Save and Open keep the run and the point shown; no horizontal scroll; no console error or CSP
//      violation.
//  B8  the MOS capacitor opened from the examples, run: the oxide drawn grey on n and probed as no value; the
//      mask's line under the map; ψ has a value in the oxide; the I–V graph says every current is below its rounding
//      scale and that the gate carries 0 A/m; the body row marked under the rounding bound and its current shown as
//      "below rounding"; the doping row shows 1e17 1/cm^3 with = 1e+23 m⁻³ beside it.
//  B9  the pn diode with a sweep of 200 points set through the anode's row: Run is refused before any solve with
//      the node-step words, what to change and that the document runs in full from Python and the command line; no
//      run is kept and Run is available again.
//  B13 a late answer (S0): the MOS capacitor run, the pn diode opened before it ends; after the run's end the pn
//      diode shows no run, its tree and settings are its own, and the status line says the earlier run's result was
//      not kept.
// It writes report.json and screenshots to out-dir and exits non-zero if a check fails. B=7,8,9,13 runs a subset.
import {createRequire} from 'node:module';
import {mkdir, readFile, writeFile} from 'node:fs/promises';
import {join} from 'node:path';

const require = createRequire(import.meta.url);
const {chromium} = require('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8765';
const out = process.argv[3] || 'physics2d-semiconductor-browser';
const only = (process.env.B || '7,8,9,13').split(',');
await mkdir(out, {recursive: true});
const report = {base, checks: {}};
let failed = false;
const record = (name, ok, detail) => { report.checks[name] = {ok, ...detail}; if (!ok) failed = true; console.log(`${ok ? 'PASS' : 'FAIL'} ${name}`); };
const settle = (page, ms = 250) => page.waitForTimeout(ms);
const VIEWPORTS = [{name: '1440', viewport: {width: 1440, height: 900}}, {name: '390', viewport: {width: 390, height: 844}}];
const GREY = [0xd1, 0xd5, 0xdb];

async function openPage(browser, viewport) {
  const page = await browser.newPage({viewport, acceptDownloads: true});
  const seen = {console: [], pageErrors: [], records: []};
  page.on('console', m => { if (m.type() === 'error') seen.console.push(m.text()); });
  page.on('pageerror', e => seen.pageErrors.push(String(e)));
  page.on('response', async r => { if (/\/api\/physics2d\/runs\/[^/]+\/record$/.test(r.url())) seen.records.push(await r.json()); });
  await page.addInitScript(() => {
    window.__csp = []; document.addEventListener('securitypolicyviolation', e => window.__csp.push(e.violatedDirective + ' ' + e.blockedURI));
  });
  await page.goto(base + '/workspace');
  await page.waitForSelector('[data-template="physics2d"]');
  await page.click('[data-template="physics2d"]');
  await page.waitForSelector('[data-p2d-run]:not([disabled])', {timeout: 30000});
  await page.waitForFunction(() => [...document.querySelectorAll('[data-p2d-example] option')].some(o => /MOS capacitor/.test(o.textContent)), null, {timeout: 30000});
  return {page, seen};
}
async function openType(page, type, words) {
  await page.selectOption('[data-p2d-type]', type); await page.click('[data-p2d-type-open]');
  await page.waitForFunction(w => document.getElementById('view-detail')?.textContent.includes(w), words, {timeout: 10000});
  await settle(page, 600);
}
async function openExample(page, pattern) {
  const value = await page.$$eval('[data-p2d-example] option', (os, p) => os.find(o => new RegExp(p).test(o.textContent))?.value, pattern);
  await page.selectOption('[data-p2d-example]', value); await page.click('[data-p2d-example-open]'); await settle(page, 800);
}
const pixels = page => page.$eval('[data-p2d-canvas]', cv => { const d = cv.getContext('2d').getImageData(0, 0, cv.width, cv.height).data; let h = 0;
  for (let i = 0; i < d.length; i += 97) h = (h * 31 + d[i]) >>> 0; return h; });
async function runAndWait(page, timeout = 300000) {
  await page.click('[data-p2d-run]');
  await page.waitForFunction(() => !document.querySelector('[data-p2d-running]') && !document.querySelector('[data-p2d-run][disabled]'), null, {timeout});
  await settle(page, 600);
}
const noScroll = page => page.evaluate(() => document.scrollingElement.scrollWidth <= window.innerWidth + 1);
const f32 = b64 => { const b = Buffer.from(b64, 'base64'); return new Float32Array(b.buffer.slice(b.byteOffset, b.byteOffset + b.byteLength)); };
const f64 = b64 => { const b = Buffer.from(b64, 'base64'); return new Float64Array(b.buffer.slice(b.byteOffset, b.byteOffset + b.byteLength)); };
const six = v => String(Number(Number(v).toPrecision(6)));
const slider = async page => ({label: await page.textContent('[data-p2d-time-label]'), value: await page.$eval('[data-p2d-time]', i => i.value),
  max: await page.$eval('[data-p2d-time]', i => i.max), pixels: await pixels(page),
  rows: await page.$$eval('[data-p2d-boundaries] tbody tr', rs => rs.map(r => [...r.children].map(c => c.textContent))),
  at: await page.$eval('[data-p2d-history-at]', l => l.getAttribute('x1')).catch(() => null)});
async function focusSlider(page) { await page.focus('[data-p2d-time]'); }
/** The canvas's screen point of a world point (the page's own transform: the domain fitted with a 12 px margin). */
const screenOf = (page, world) => page.$eval('[data-p2d-canvas]', (cv, [p, d]) => {
  cv.scrollIntoView({block: 'center'});
  const r = cv.getBoundingClientRect(), dpr = devicePixelRatio || 1, W = cv.width, H = cv.height, m = 12 * dpr;
  const s = Math.min((W - 2 * m) / (d.xmax - d.xmin), (H - 2 * m) / (d.ymax - d.ymin)), c = [(d.xmin + d.xmax) / 2, (d.ymin + d.ymax) / 2];
  return {x: r.left + (W / 2 + (p[0] - c[0]) * s) / dpr, y: r.top + (H / 2 - (p[1] - c[1]) * s) / dpr};
}, world);
function domainOf(rec) { const xy = f64(rec.mesh.nodes); let d = {xmin: Infinity, xmax: -Infinity, ymin: Infinity, ymax: -Infinity};
  for (let i = 0; i < xy.length; i += 2) { d.xmin = Math.min(d.xmin, xy[i]); d.xmax = Math.max(d.xmax, xy[i]); d.ymin = Math.min(d.ymin, xy[i + 1]); d.ymax = Math.max(d.ymax, xy[i + 1]); } return d; }
async function saveAndOpen(page, name) {
  const [download] = await Promise.all([page.waitForEvent('download'), page.click('[data-p2d-save]')]);
  const file = join(out, `session-${name}.json`);
  await download.saveAs(file);
  const saved = JSON.parse(await readFile(file, 'utf8'));
  await page.setInputFiles('[data-p2d-session]', file); await settle(page, 1000);
  return {saved, reopened: await page.textContent('[data-p2d-stale]')};
}

async function b7(browser, v) {
  const {page, seen} = await openPage(browser, v.viewport);
  await openType(page, 'semiconductor.steady2d', 'Semiconductor (drift–diffusion)');
  await runAndWait(page);
  await page.waitForSelector('[data-p2d-time]');
  const rec = seen.records.at(-1);
  const d = {run: await page.textContent('[data-p2d-stale]'), field: await page.$eval('[data-p2d-field]', s => s.value), last: await slider(page),
    logNote: await page.$eval('[data-p2d-log-note]', p => p.hidden ? null : p.textContent), bar: [await page.textContent('[data-p2d-bar-min]'), await page.textContent('[data-p2d-bar-max]')]};
  await focusSlider(page); await page.keyboard.press('Home'); await settle(page, 600);
  d.home = await slider(page);
  await focusSlider(page); await page.keyboard.press('ArrowRight'); await settle(page, 600);
  d.one = await slider(page);
  // the probe at the view's centre: the domain's centre, the grid node (1 µm, 0.05 µm) on the junction
  await page.focus('[data-p2d-canvas]'); await page.keyboard.press('Enter'); await settle(page, 400);
  d.probe = await page.textContent('[data-p2d-probe]');
  const xy = f64(rec.mesh.nodes); let node = -1;
  for (let i = 0; i < xy.length / 2; i++) if (Math.abs(xy[2 * i] - 1e-6) < 1e-12 && Math.abs(xy[2 * i + 1] - 5e-8) < 1e-12) node = i;
  d.node = node; d.want = node >= 0 ? `n = ${six(f32(rec.steps.fields.electron_concentration[1])[node])} m^-3 at` : null;
  d.iv = await page.$eval('[data-p2d-iv]', s => ({negative: s.querySelector('[data-p2d-iv-point="anode:1"]')?.getAttribute('data-negative'),
    fill: s.querySelector('[data-p2d-iv-point="anode:1"]')?.getAttribute('fill'), cx: s.querySelector('[data-p2d-iv-point="anode:1"]')?.getAttribute('cx'),
    below: s.querySelector('[data-p2d-iv-point="anode:0"]')?.getAttribute('data-below'), dashed: !!s.querySelector('[data-p2d-iv-dashed]')})).catch(() => null);
  d.balance = await page.textContent('[data-p2d-balance]');
  const m = /currents balance to (\S+) A\/m; bound (\S+) A\/m/.exec(d.balance) ?? [];
  d.withinBound = Math.abs(Number(m[1])) <= Number(m[2]);
  d.noScroll = await noScroll(page);
  await page.screenshot({path: join(out, `b7-${v.name}.png`), fullPage: true});
  const s = await saveAndOpen(page, `b7-${v.name}`);
  d.reopened = s.reopened; d.savedRuns = s.saved.runs.length;
  d.afterOpen = await slider(page);
  const csp = await page.evaluate(() => window.__csp);
  const ok = d.run === 'Run 1 matches the model' && d.field === 'electron_concentration' && d.last.max === '5' && d.last.value === '5' &&
    d.last.label === 'bias point 5 of 5: anode 0.6 V, cathode 0 V' && d.home.label === 'equilibrium (every contact at 0 V)' &&
    d.one.label === 'bias point 1 of 5: anode -0.5 V, cathode 0 V' && d.home.pixels !== d.last.pixels && d.one.pixels !== d.home.pixels &&
    JSON.stringify(d.one.rows) !== JSON.stringify(d.last.rows) && d.one.at !== d.last.at && d.one.at === d.iv?.cx &&
    d.logNote === 'Log scale; values below 1 m^-3 are drawn at the floor (the probe reads the true value).' && d.bar.every(Boolean) &&
    d.node >= 0 && d.probe.startsWith(d.want) && d.iv?.negative === 'true' && d.iv?.fill === '#ffffff' && d.iv?.below === 'true' && d.iv?.dashed &&
    d.withinBound && d.noScroll && d.savedRuns === 1 && s.saved.runs[0].adapter === 'semiconductor2d' && d.reopened === 'Run 1 matches the model' &&
    d.afterOpen.label === d.one.label && d.afterOpen.pixels === d.one.pixels &&
    !seen.console.length && !seen.pageErrors.length && !csp.length;
  record(`B7 pn diode ${v.name}`, ok, {...d, console: seen.console, pageErrors: seen.pageErrors, csp});
  await page.close();
}

async function b8(browser, v) {
  const {page, seen} = await openPage(browser, v.viewport);
  await openExample(page, 'MOS capacitor');
  await page.click('[data-p2d-select="doping.background"]'); await settle(page, 400);
  const d = {doping: await page.$$eval('[data-sc-other]', xs => xs.map(x => x.textContent)),
    dopingRow: await page.textContent('[data-p2d-select="doping.background"]')};
  await runAndWait(page, 600000);
  await page.waitForSelector('[data-p2d-time]');
  const rec = seen.records.at(-1), dom = domainOf(rec);
  d.run = await page.textContent('[data-p2d-stale]');
  d.maskNote = await page.$eval('[data-p2d-mask-note]', p => p.hidden ? null : p.textContent);
  const oxide = [(dom.xmin + dom.xmax) / 2, 1.005e-6], silicon = [(dom.xmin + dom.xmax) / 2, 0.5e-6];
  const at = await screenOf(page, [oxide, dom]);
  d.grey = await page.$eval('[data-p2d-canvas]', (cv, [sx, sy]) => { const r = cv.getBoundingClientRect(), dpr = devicePixelRatio || 1;
    const px = Math.round((sx - r.left) * dpr), py = Math.round((sy - r.top) * dpr); return [...cv.getContext('2d').getImageData(px, py, 1, 1).data].slice(0, 3); }, [at.x, at.y]);
  await page.mouse.click(at.x, at.y); await settle(page, 300);
  d.probeOxide = await page.textContent('[data-p2d-probe]');
  const si = await screenOf(page, [silicon, dom]);
  await page.mouse.click(si.x, si.y); await settle(page, 300);
  d.probeSilicon = await page.textContent('[data-p2d-probe]');
  await page.selectOption('[data-p2d-field]', 'electric_potential'); await settle(page, 400);
  const at2 = await screenOf(page, [oxide, dom]);
  await page.mouse.click(at2.x, at2.y); await settle(page, 300);
  d.probePsi = await page.textContent('[data-p2d-probe]');
  d.maskPsi = await page.$eval('[data-p2d-mask-note]', p => p.hidden ? null : p.textContent);
  d.ivNone = await page.textContent('[data-p2d-iv-none]').catch(() => null);
  d.ivLegend = await page.textContent('[data-p2d-iv-legend]').catch(() => null);
  d.body = await page.$eval('[data-p2d-boundaries] tr[data-p2d-row="body"]', r => ({warned: r.getAttribute('data-p2d-row-warned'), cells: [...r.children].map(c => c.textContent)}));
  d.noScroll = await noScroll(page);
  await page.screenshot({path: join(out, `b8-${v.name}.png`), fullPage: true});
  const csp = await page.evaluate(() => window.__csp);
  const ok = d.doping.join('|') === '= 0 m⁻³|= 1e+23 m⁻³' && /Na 1e17 1\/cm\^3/.test(d.dopingRow) && d.run === 'Run 1 matches the model' &&
    d.maskNote === 'insulator: no carriers (grey)' && JSON.stringify(d.grey) === JSON.stringify(GREY) &&
    d.probeOxide.startsWith('n: no value (insulator: no carriers)') && /^n = [\d.e+]+ m\^-3 at/.test(d.probeSilicon) &&
    /^ψ = [-\d.e+]+ V at/.test(d.probePsi) && d.maskPsi === null &&
    d.ivNone === 'every current is below its rounding scale' && d.ivLegend === 'gate: 0 A/m at every point' &&
    /under the rounding bound: rounding noise, not leakage/.test(d.body.warned ?? '') && d.body.cells.some(c => /^below rounding \(scale .* A\/m\)$/.test(c)) &&
    d.noScroll && !seen.console.length && !seen.pageErrors.length && !csp.length;
  record(`B8 MOS capacitor ${v.name}`, ok, {...d, console: seen.console, pageErrors: seen.pageErrors, csp});
  await page.close();
}

async function b9(browser, v) {
  const {page, seen} = await openPage(browser, v.viewport);
  await openType(page, 'semiconductor.steady2d', 'Semiconductor (drift–diffusion)');
  await page.click('[data-p2d-select="contacts.anode"]'); await page.waitForSelector('[data-sc-contact]');
  const sweep = Array.from({length: 200}, (_, k) => Number((-0.5 + 0.01 * k).toFixed(2))).join(', ');
  await page.fill('[data-sc-contact] [name="voltage"]', sweep);
  await page.click('[data-sc-contact] button[type="submit"]'); await settle(page, 1200);
  const d = {row: await page.textContent('[data-p2d-select="contacts.anode"]'), checkLine: await page.textContent('[data-p2d-check-line]').catch(() => null)};
  const started = Date.now();
  await runAndWait(page, 60000);
  d.seconds = (Date.now() - started) / 1000;
  d.refused = await page.textContent('[data-p2d-refused]').catch(() => null);
  d.status = await page.textContent('[data-p2d-status]').catch(() => null);
  d.records = seen.records.length;
  d.runEnabled = await page.$eval('[data-p2d-run]', b => !b.disabled);
  d.label = await page.textContent('[data-p2d-stale]').catch(() => null);
  d.noScroll = await noScroll(page);
  await page.screenshot({path: join(out, `b9-${v.name}.png`), fullPage: true});
  const ok = /200 bias point/.test(await page.textContent('[data-p2d-select="type"]')) && /node-steps/.test(d.checkLine ?? '') &&
    /^the sweep takes about \d+ continuation steps on 2211 nodes \(\d+ node-steps\); Studio's 2D page solves at most 400000 \(fewer bias points, a larger bias step, or a coarser element_size\); the document still runs in full from Python and the command line$/.test(d.refused ?? '') &&
    d.records === 0 && d.label === null && d.runEnabled && d.seconds < 30 && d.noScroll && !seen.pageErrors.length;
  record(`B9 node-step refusal ${v.name}`, ok, {...d, console: seen.console, pageErrors: seen.pageErrors});
  await page.close();
}

async function b13(browser, v) {
  const {page, seen} = await openPage(browser, v.viewport);
  await openExample(page, 'MOS capacitor');
  await page.click('[data-p2d-run]');
  await page.waitForSelector('[data-p2d-running]', {timeout: 10000});
  await openType(page, 'semiconductor.steady2d', 'Semiconductor (drift–diffusion)');      // the pn diode, while the MOS runs
  const d = {opened: await page.textContent('#view-detail')};
  await page.waitForFunction(() => !document.querySelector('[data-p2d-running]'), null, {timeout: 300000});
  await settle(page, 800);
  d.status = await page.textContent('[data-p2d-status]').catch(() => null);
  d.label = await page.textContent('[data-p2d-stale]').catch(() => null);
  d.noRun = await page.$('[data-p2d-canvas]') === null;
  d.refused = await page.$('[data-p2d-refused]') !== null;
  d.detail = await page.textContent('#view-detail');
  d.records = seen.records.length;
  await page.screenshot({path: join(out, `b13-${v.name}.png`), fullPage: true});
  const ok = /Abrupt silicon pn diode/.test(d.opened) && /Abrupt silicon pn diode/.test(d.detail) &&
    d.status === 'A run of an earlier document finished; its result was not kept.' && d.label === null && d.noRun && !d.refused &&
    !seen.pageErrors.length;
  record(`B13 late answer ${v.name}`, ok, {...d, pageErrors: seen.pageErrors});
  await page.close();
}

const browser = await chromium.launch();
try {
  for (const v of VIEWPORTS) {
    if (only.includes('7')) await b7(browser, v);
    if (only.includes('8')) await b8(browser, v);
    if (only.includes('9')) await b9(browser, v);
    if (only.includes('13')) await b13(browser, v);
  }
} finally {
  await browser.close();
  await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 1));
}
console.log(failed ? 'FAILED' : 'all checks passed');
process.exit(failed ? 1 : 0);
