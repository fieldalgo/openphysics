// Real-browser checks of the 3D model's explicit dynamics (mechanics.explicit_dynamics3d) in the workspace.
// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//
// A local check, not wired into CI: it needs Playwright with a Chromium it can launch
// (not a repository dependency). From the repository root, with a Studio server running:
//   python -m simcase.studio --no-browser --port 8765 &
//   node tools/studio_browser/model3d_explicit_browser.mjs http://127.0.0.1:8765 out-dir [--bound]
// Checks, at 1440 × 900 and 390 × 844:
//  C  the shipped bar opened: Study shows that the cost comes after the mesh step; after Mesh, the cost line gives the
//     kind's element-steps; Run shows the cost in its progress line;
//  S  the run page (the shipped bar at κ = 2, which still warns under the contact step cap): the slider over every output time, the last first, its words in aria-valuetext; moving it draws
//     another instant; the deformation scale is 1 and so labelled; the energy graph, the warning W-EXPLICIT-ENERGY-
//     BALANCE with the kind's contact-step-limit sentence and the line that the warnings' absence is not accuracy;
//  K  on that run at 300 µs coloured by |v|: a section's cut is of |v| at that time, in m/s, and its CSV is the same
//     cut (its header names the output time and the field);
//  R  another model opened in that page: its run shows its own last output (not the index left by the bar);
//  P  the soft pressed block: the warning W-PENETRATION on the run page and on the contact row of the tree; the
//     values name the momentum change and, beside it, the prescribed velocity that also acts;
//  L  its colour bar for the contact force is titled so and in N, never a temperature in K;
//  X  the inverting impact: the run stops with E-SOLVE-STOPPED, nothing is kept, the banner gives the time reached
//     and the element; E  after an edit, that stop is said to be of an earlier version, not shown as current;
//  every page without a console error or a CSP violation, and with no horizontal scroll at 390.
// With --bound, at 1440 × 900 only: the bar at 6.25 mm over 0.11 ms in 151 outputs (189,883,200 element-steps under the
// engine's contact step cap, just under Studio's 2e8; the kind refuses 301 outputs there; the record at its 16 MiB cap): the run's time on this machine, the kept instants' words, and the
// median time of a slider redraw over 20 moves (registered: at most 100 ms; recorded either way).
// It writes report.json and screenshots to out-dir and exits non-zero if a check fails.
import {createRequire} from 'node:module';
import {mkdir, readFile, writeFile} from 'node:fs/promises';
import {join, dirname} from 'node:path';
import {fileURLToPath} from 'node:url';

const require = createRequire(import.meta.url);
const {chromium} = require('playwright');
const [base = 'http://127.0.0.1:8765', out = 'model3d-explicit-browser', ...flags] = process.argv.slice(2);
const ROOT = join(dirname(fileURLToPath(import.meta.url)), '..', '..');
const EXAMPLES = join(ROOT, 'examples', 'simcase');
await mkdir(out, {recursive: true});
const report = {base, checks: {}};
let failed = false;
const record = (name, ok, detail = {}) => { report.checks[name] = {ok, ...detail}; if (!ok) failed = true; console.log(`${ok ? 'PASS' : 'FAIL'} ${name}`); };
const example = async name => JSON.parse(await readFile(join(EXAMPLES, `${name}.json`), 'utf8'));
const sessionText = doc => JSON.stringify({format: 'openphysics-studio-session', version: 2, application: 'model3d', document: doc});
const RUBBER = {youngs_modulus: '1 MPa', poisson_ratio: 0.3, mass_density: '1000 kg/m^3'};
const block = (physics, times, material = RUBBER) => ({openphysics: '0.3', name: 'Block (explicit)',
  geometry: {version: 1, components: {body: {dimension: '3d', length_unit: 'mm', domain: {xmin: 0, xmax: 20, ymin: 0, ymax: 20, zmin: 0, zmax: 10},
    background: {material: null}, features: [{name: 'block', type: 'layers', z0: 0, layers: [{name: 'rubber', thickness: 10, material: 'rubber'}]}]}}},
  materials: {rubber: material}, physics: {solid: {type: 'mechanics.explicit_dynamics3d', ...physics}},
  study: {type: 'transient', time: {unit: 's', values: times}}, mesh: {element_size: '5 mm'}});
const pressed = () => block({prescribed_velocity: {z1: {z: '-0.5 m/s'}}, contact_penalty_factor: 0.05,
  contact: {floor: {boundary: 'z0', rigid_plane: {point: ['0 mm', '0 mm', '-0.001 mm'], normal: [0, 0, 1]}}}}, Array.from({length: 41}, (_, k) => k * 1e-4));
const inverting = () => block({initial_velocity: {rubber: ['-30 m/s', '0 m/s', '0 m/s']},
  contact: {wall: {boundary: 'left', rigid_plane: {point: ['-0.001 mm', '0 mm', '0 mm'], normal: [1, 0, 0]}}}},
  Array.from({length: 31}, (_, k) => k * 1e-4), {...RUBBER, poisson_ratio: 0.0});

async function open(browser, viewport) {
  const page = await browser.newPage({viewport, acceptDownloads: true});
  const seen = {console: [], pageErrors: []};
  page.on('console', m => { if (m.type() === 'error') seen.console.push(m.text()); });
  page.on('pageerror', e => seen.pageErrors.push(String(e)));
  await page.addInitScript(() => {
    delete window.showSaveFilePicker; delete Window.prototype.showSaveFilePicker;
    window.__csp = []; document.addEventListener('securitypolicyviolation', e => window.__csp.push(e.violatedDirective + ' ' + e.blockedURI));
  });
  await page.goto(base + '/workspace');
  await page.waitForSelector('[data-model3d-card]');
  return {page, seen};
}
const checked = page => page.waitForFunction(() => { const box = document.getElementById('mp-messages');
  return box && !box.hidden && box.dataset.m3State === 'checked' && document.querySelector('#m3-faces li'); }, null, {timeout: 120000});
const messages = page => page.evaluate(() => document.getElementById('mp-messages')?.textContent || '');
const completed = (page, n, timeout = 1200000) => page.waitForFunction(n => (document.getElementById('mp-messages')?.textContent || '').includes(`Run ${n} done`)
  && document.getElementById('m3-result-canvas'), n, {timeout});
const node = (page, key) => page.click(`[data-m3-node="${key}"]`);
const openFile = (page, name, text) => page.setInputFiles('#session-file', {name, mimeType: 'application/json', buffer: Buffer.from(text)});
const csp = page => page.evaluate(() => window.__csp);
const scroll = page => page.evaluate(() => ({scrollWidth: document.documentElement.scrollWidth, innerWidth: window.innerWidth}));
async function drawn(page) {
  return page.evaluate(() => {
    const c = document.getElementById('m3-result-canvas'); if (!c) return 0;
    const probe = document.createElement('canvas'); probe.width = c.width; probe.height = c.height;
    const g = probe.getContext('2d'); g.drawImage(c, 0, 0); const d = g.getImageData(0, 0, probe.width, probe.height).data;
    let n = 0; for (let i = 0; i < d.length; i += 4) if (Math.abs(d[i] - d[0]) + Math.abs(d[i + 1] - d[1]) + Math.abs(d[i + 2] - d[2]) > 24) n++;
    return n;
  });
}
const pixels = page => page.evaluate(() => { const c = document.getElementById('m3-result-canvas'); return c ? c.toDataURL() : ''; });
async function mesh(page) {
  await page.click('#m3-mesh');
  await page.waitForSelector('#m3-mesh-cancel', {timeout: 30000}).catch(() => null);
  await page.waitForSelector('#m3-mesh', {timeout: 600000});
  await checked(page);
}
async function slideTo(page, k) {
  await page.$eval('#m3-ex-slider', (el, k) => { el.value = String(k); el.dispatchEvent(new Event('change', {bubbles: true})); }, k);
  await page.waitForFunction(k => document.getElementById('m3-ex-slider')?.value === String(k), k);
  await page.waitForTimeout(100);
}
// a section through the shown run: its cut bar's words and the CSV the link gives
async function cutAt(page, axis, at) {
  await page.selectOption('#m3-section-axis', axis); await page.fill('#m3-section-at', String(at)); await page.click('#m3-section-go');
  await page.waitForSelector('#m3-cut-bar', {timeout: 60000});
  return page.evaluate(async () => {
    const spans = [...document.querySelectorAll('#m3-cut-bar span')].map(e => e.textContent), href = document.getElementById('m3-section-csv')?.getAttribute('href') || '';
    const csv = href ? await (await fetch(href)).text() : '';
    const rows = csv.split('\n').filter(l => l && !l.startsWith('#') && !l.startsWith('x_m')).map(l => Number(l.split(',')[3]));
    return {spans, href, header: csv.split('\n').filter(l => l.startsWith('#')), lo: Math.min(...rows), hi: Math.max(...rows), notice: document.getElementById('mp-messages')?.textContent || ''};
  });
}
// the page has the field in 32-bit numbers, the CSV in 64-bit ones: rounded to six digits the two can differ in the last
const sig6 = v => Number(Math.fround(Number(v)).toPrecision(6));
const clean = (tag, seen, page) => async extra => {
  const c = await csp(page), w = await scroll(page);
  record(`${tag}: no console error, no CSP violation, no horizontal scroll`, !seen.console.length && !seen.pageErrors.length && !c.length && w.scrollWidth <= w.innerWidth,
    {console: seen.console, pageErrors: seen.pageErrors, csp: c, ...w, ...extra});
};

const browser = await chromium.launch();
try {
  for (const viewport of [{width: 1440, height: 900}, {width: 390, height: 844}]) {
    const tag = `${viewport.width}`;
    // C: the cost line
    {
      // an element size no earlier page meshed, so the server keeps no mesh for it yet
      const fresh = await example('explicit_bar_impact'); fresh.mesh.element_size = viewport.width === 1440 ? '24 mm' : '23 mm';
      const first = await open(browser, viewport);
      await openFile(first.page, 'bar.json', sessionText(fresh)); await checked(first.page);
      await node(first.page, 'study');
      const before = await first.page.textContent('#m3-ex-cost-line');
      await mesh(first.page); await node(first.page, 'study');
      const after = await first.page.waitForFunction(() => { const t = document.getElementById('m3-ex-cost-line')?.textContent || ''; return /element-steps/.test(t) ? t : null; },
        null, {timeout: 300000, polling: 200}).then(h => h.jsonValue(), () => first.page.textContent('#m3-ex-cost-line'));
      await first.page.locator('#m3-ex-cost').scrollIntoViewIfNeeded();
      await first.page.screenshot({path: join(out, `cost-${tag}.png`)});
      record(`C ${tag}: the cost after the mesh step, in the kind's numbers`, /after the mesh step/.test(before) && /^[\d,]+ element-steps \([\d,]+ steps of /.test(after), {before, after});
      await clean(`C ${tag}`, first.seen, first.page)();
      await first.page.close();
      const {page, seen} = await open(browser, viewport);
      // the shipped bar without the engine's contact step cap: its energy error, 0.02 of the scale, is above the level of the
      // warning, 0.01; with the cap it is 0.0004, and 0.002 at κ = 2
      const stiff = await example('explicit_bar_impact'); stiff.physics.impact.contact_step_limit = null;
      await openFile(page, 'bar.json', sessionText(stiff)); await checked(page);
      await page.click('#m3-run');
      const line = await page.waitForFunction(() => { const t = document.getElementById('m3-run-progress')?.textContent || ''; return /element-steps/.test(t) ? t : null; },
        null, {timeout: 120000, polling: 50}).then(h => h.jsonValue(), () => null);
      record(`C ${tag}: Run shows the cost while it solves`, !!line, {line});
      await completed(page, 1);
      // S: the slider, the scale, the graphs and the warning with its sentence
      const s = await page.$eval('#m3-ex-slider', el => ({max: el.max, value: el.value, text: el.getAttribute('aria-valuetext')}));
      const label = await page.textContent('#m3-deformation'), d0 = await drawn(page), p0 = await pixels(page);
      record(`S ${tag}: the slider over the 121 outputs, the last first, worded`, s.max === '120' && s.value === '120' && s.text === 't = 600 µs (121 of 121)', s);
      record(`S ${tag}: the deformation at scale 1, so labelled`, label === 'Deformation × 1 (true scale)', {label});
      await page.screenshot({path: join(out, `slider-${tag}.png`)});
      await slideTo(page, 60);
      const s1 = await page.$eval('#m3-ex-slider', el => el.getAttribute('aria-valuetext')), p1 = await pixels(page), d1 = await drawn(page);
      record(`S ${tag}: moving the slider draws another instant`, s1 === 't = 300 µs (61 of 121)' && p1 !== p0 && d0 > 0 && d1 > 0, {s1, d0, d1});
      // K (B1): a cut at the shown time of the shown field, and its CSV the same cut
      await page.selectOption('#m3-quantity', 'velocity_magnitude'); await page.waitForTimeout(300);
      const k = await cutAt(page, 'x', 500);
      record(`K ${tag}: the cut is of |v| at the shown time, in m/s, and its CSV is the same cut`,
        k.spans[1]?.endsWith(' m/s') && k.spans[3]?.endsWith(' m/s') && /[?&]time=60(&|$)/.test(k.href) && /[?&]field=velocity_magnitude(&|$)/.test(k.href)
        && k.header.some(l => /output time: 60 of 120/.test(l)) && k.header.some(l => /field: velocity_magnitude \(m\/s\)/.test(l))
        && sig6(k.lo) === Number(k.spans[1].split(' ')[0]) && sig6(k.hi) === Number(k.spans[3]?.split(' ')[0]) && !/ K\b/.test(k.spans.join(' ')), k);
      await page.selectOption('#m3-section-axis', ''); await page.waitForTimeout(200);
      await page.selectOption('#m3-quantity', 'displacement_magnitude'); await page.waitForTimeout(300);
      const energy = await page.evaluate(() => ({graph: !!document.querySelector('#m3-ex-energy svg'), warning: document.getElementById('m3-ex-energy-warning')?.textContent ?? '',
        hint: document.getElementById('m3-ex-hint')?.textContent ?? '', absence: document.getElementById('m3-ex-absence')?.textContent ?? ''}));
      record(`S ${tag}: the energy graph, the warning with the kind's sentence, the absence line`,
        energy.graph && /W-EXPLICIT-ENERGY-BALANCE/.test(energy.warning) && /^In a contact run with this warning, lower contact_step_limit to 0\.35 or 0\.25/.test(energy.hint) && /not thereby accurate/.test(energy.absence), energy);
      await page.locator('#m3-ex-energy').scrollIntoViewIfNeeded();
      await page.screenshot({path: join(out, `energy-warning-${tag}.png`)});
      // R (B3): another model opened in this page, its run shows its own last output, not the bar's index 60
      await openFile(page, 'pressed.json', sessionText(pressed()));
      await page.waitForSelector('#leave-confirm[open]', {timeout: 15000}).then(() => page.click('#leave-go')).catch(() => {});   // the bar's run is in no file
      await checked(page);
      await page.click('#m3-run');   // its messages may still hold the bar's "Run 1 done": wait for this run's slider
      await page.waitForFunction(() => document.getElementById('m3-ex-slider')?.max === '40', null, {timeout: 600000}); await page.waitForTimeout(300);
      const r = await page.$eval('#m3-ex-slider', el => ({max: el.max, value: el.value, text: el.getAttribute('aria-valuetext')})), dr = await drawn(page);
      record(`R ${tag}: another model's run opens at its own last output`, r.max === '40' && r.value === '40' && /\(41 of 41\)$/.test(r.text || '') && !/NaN/.test(r.text || '') && dr > 0, {...r, drawn: dr});
      await clean(`C/S ${tag}`, seen, page)();
      await page.close();
    }
    // P: the penetration warning
    {
      const {page, seen} = await open(browser, viewport);
      await openFile(page, 'pressed.json', sessionText(pressed())); await checked(page);
      await page.click('#m3-run'); await completed(page, 1);
      const w = await page.evaluate(() => ({run: document.getElementById('m3-ex-penetration')?.textContent ?? '',
        row: document.querySelector('[data-m3-node="ex:contact:floor"]')?.textContent ?? ''}));
      // L (B2): the contact force's colour bar is titled and in newtons
      await page.selectOption('#m3-quantity', 'contact_force_magnitude'); await page.waitForTimeout(300);
      const bar = await page.evaluate(() => ({title: document.querySelector('.m3-colourbar:not(.m3-cut-bar) .m3-cb-title')?.textContent ?? '',
        spans: [...document.querySelectorAll('.m3-colourbar:not(.m3-cut-bar) > span')].map(e => e.textContent)}));
      record(`L ${tag}: the contact force's colour bar names it, in N`, /contact force/i.test(bar.title) && !/temperature/i.test(bar.title) && / N$/.test(bar.spans[1] || '') && !/ K\b/.test(bar.spans.join(' ')), bar);
      const values = await page.textContent('#m3-values').catch(() => '');
      record(`P ${tag}: the momentum change is named, and the prescribed velocity named beside it`,
        /Momentum change over the run \(impulse of every force\)/.test(values) && /Not the contact's impulse alone: prescribed velocities act as well\./.test(values), {values: values.slice(0, 600)});
      record(`P ${tag}: W-PENETRATION on the run page and the contact row`, /W-PENETRATION/.test(w.run) && /W-PENETRATION/.test(w.row) && !(await page.$('#m3-ex-hint')), w);
      await page.locator('#m3-ex-penetration').scrollIntoViewIfNeeded();
      await page.screenshot({path: join(out, `penetration-${tag}.png`)});
      await clean(`P ${tag}`, seen, page)();
      await page.close();
    }
    // X: a stopped run keeps nothing; its banner
    {
      const {page, seen} = await open(browser, viewport);
      await openFile(page, 'inverting.json', sessionText(inverting())); await checked(page);
      await page.click('#m3-run');
      await page.waitForFunction(() => /The run stopped/.test(document.getElementById('mp-messages')?.textContent || ''), null, {timeout: 600000});
      await node(page, 'study');
      const banner = await page.textContent('#m3-stopped').catch(() => '');
      const runs = await page.$$('[data-m3-node^="run:"]');
      record(`X ${tag}: E-SOLVE-STOPPED keeps nothing; the banner gives the time and the element`,
        /the run stopped at t = /.test(banner) && /inverted/.test(banner) && /Nothing is kept/.test(banner) && runs.length === 0, {banner, runs: runs.length});
      await page.screenshot({path: join(out, `stopped-${tag}.png`)});
      // E (B5): after an edit the stop is no longer this model's: it is said to be of an earlier version
      await page.fill('[data-m3-ex-times] input[name="steps"]', '20'); await page.click('[data-m3-ex-times] button[type="submit"]');
      await page.waitForFunction(() => /^21 output times/.test(document.getElementById('m3-ex-times')?.textContent || ''), null, {timeout: 30000});
      const after = await page.evaluate(() => ({current: !!document.getElementById('m3-stopped'), earlier: document.getElementById('m3-stopped-earlier')?.textContent ?? '',
        messages: document.getElementById('mp-messages')?.textContent ?? ''}));
      record(`E ${tag}: after an edit the stop is said to be of an earlier version, not shown as current`,
        !after.current && /^An earlier version of this model stopped; the model has been edited since: .*the run stopped at t = /.test(after.earlier)
        && !/The run stopped: /.test(after.messages) && (!/inverted/.test(after.messages) || /An earlier version of this model stopped/.test(after.messages)), after);
      await clean(`X ${tag}`, seen, page)({messages: (await messages(page)).slice(0, 300)});
      await page.close();
    }
  }
  if (flags.includes('--bound')) {
    const {page, seen} = await open(browser, {width: 1440, height: 900});
    const doc = await example('explicit_bar_impact');
    doc.mesh.element_size = '6.25 mm';
    doc.study.time = {unit: 'ms', values: Array.from({length: 151}, (_, k) => Number((k * 0.11 / 150).toPrecision(12)))};
    await openFile(page, 'bound.json', sessionText(doc)); await checked(page);
    const t0 = Date.now();
    await page.click('#m3-run');
    const line = await page.waitForFunction(() => { const t = document.getElementById('m3-run-progress')?.textContent || ''; return /element-steps/.test(t) ? t : null; },
      null, {timeout: 600000, polling: 200}).then(h => h.jsonValue(), () => null);
    await completed(page, 1, 3600000);
    const wall = (Date.now() - t0) / 1000;
    const kept = await page.textContent('#m3-ex-kept'), max = Number(await page.$eval('#m3-ex-slider', el => el.max));
    const times = [];
    for (let j = 0; j < 20; j++) {
      const k = Math.round((j % 2 ? 0.1 : 0.9) * max * (1 - j / 40));
      const ms = await page.$eval('#m3-ex-slider', (el, k) => new Promise(done => {
        const start = performance.now(); el.value = String(k); el.dispatchEvent(new Event('change', {bubbles: true}));
        requestAnimationFrame(() => requestAnimationFrame(() => done(performance.now() - start)));
      }), k);
      times.push(ms);
    }
    const sorted = [...times].sort((a, b) => a - b), median = (sorted[9] + sorted[10]) / 2;
    report.bound = {line, wall_s: wall, kept, redraw_ms: times, median_ms: median};
    record('A1: the slider redraw median at the 16 MiB cap is at most 100 ms (registered)', median <= 100, {median_ms: median, kept});
    await page.screenshot({path: join(out, 'bound-1440.png')});
    await clean('bound', seen, page)();
    await page.close();
  }
} finally {
  await browser.close();
  await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 1));
}
process.exit(failed ? 1 : 0);
