// Real-browser checks of Structure and Natural frequencies on hexahedra in the workspace's 3D model.
// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//
// A local check, not wired into CI: it needs Playwright with a Chromium it can launch
// (not a repository dependency). From the repository root, with a Studio server running:
//   python -m simcase.studio --no-browser --port 8765 &
//   node tools/studio_browser/model3d_hexahedra_browser.mjs http://127.0.0.1:8765 out-dir
// Registered check S11 (fixed before the implementation): choose the elements, mesh, run, colour, cut and probe, for both kinds
// at 1440 x 900 and 390 x 844: no console error, no CSP violation, the canvas drawn, no "tetrahedra" left on the page; and
// (S9) hexahedra and back leaves the project's document as it was; (S10) a saved project opens with the same values; (S8) a
// shape that the grid cannot follow says why and offers no run. It writes report.json and screenshots to out-dir and exits
// non-zero if a check fails.
import {createRequire} from 'node:module';
import {mkdir, readFile, writeFile} from 'node:fs/promises';
import {join} from 'node:path';

const require = createRequire(import.meta.url);
const {chromium} = require('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8765';
const out = process.argv[3] || 'model3d-hexahedra-browser';
await mkdir(out, {recursive: true});
const report = {base, checks: {}};
let failed = false;
const record = (name, ok, detail) => { report.checks[name] = {ok, ...detail}; if (!ok) failed = true; console.log(`${ok ? 'PASS' : 'FAIL'} ${name}${ok ? '' : ' ' + JSON.stringify(detail).slice(0, 900)}`); };

/** The plate 20 x 10 x 0.5 mm clamped on one side, as a saved project's document. */
const plate = kind => ({openphysics: '0.3', name: 'Clamped plate', geometry: {version: 1, components: {c: {dimension: '3d', length_unit: 'mm',
  domain: {xmin: 0, xmax: 20, ymin: 0, ymax: 10, zmin: 0, zmax: 0.5}, background: {material: null},
  features: [{name: 'plate', type: 'box', xmin: 0, xmax: 20, ymin: 0, ymax: 10, zmin: 0, zmax: 0.5, material: 'steel'}]}}},
  materials: {steel: {youngs_modulus: '200 GPa', poisson_ratio: 0.3, ...(kind === 'mechanics.modes3d' ? {mass_density: '7850 kg/m^3'} : {})}},
  physics: {solid: {type: kind, supports: {x0: 'fixed'}, ...(kind === 'mechanics.modes3d' ? {mode_count: 3} : {traction: {x1: ['0 Pa', '0 Pa', '-0.1 MPa']}})}},
  mesh: {element_size: '1 mm'}});
const round = {name: 'pin', type: 'cylinder', cx: 10, cy: 5, r: 1, zmin: 0, zmax: 0.5, material: 'steel'};

const checked = page => page.waitForFunction(() => { const box = document.getElementById('mp-messages');
  return box && !box.hidden && box.dataset.m3State === 'checked' && document.querySelector('#m3-faces li'); }, null, {timeout: 60000});
const node = (page, key) => page.click(`[data-m3-node="${key}"]`);
const text = page => page.evaluate(() => document.querySelector('main')?.innerText ?? document.body.innerText);
async function save(page) {
  const done = page.waitForEvent('download', {timeout: 30000});
  await page.click('#file-menu-button'); await page.click('#menu-save');
  // the first save asks for a name, a later one whether to download the same name again
  const asked = await page.waitForSelector('dialog[open]', {timeout: 3000}).catch(() => null);
  if (asked) await asked.evaluate(d => (d.querySelector('#save-name-download') || [...d.querySelectorAll('button')].find(b => b.textContent.trim() === 'Download again')).click());
  return JSON.parse(await readFile(await (await done).path(), 'utf8'));
}
const openFile = (page, value) => page.setInputFiles('#session-file', {name: 'project.json', mimeType: 'application/json', buffer: Buffer.from(JSON.stringify(value))});
const session = project => project.models.find(m => m.kind === 'model3d').session;
/** A document as a 3D model session of its own (a project's entries carry check values; a session does not). */
const alone = (project, document) => ({format: session(project).format, version: 2, application: 'model3d', document, runs: []});
const drawn = page => page.evaluate(() => {
  const c = document.getElementById('m3-result-canvas'), p = document.createElement('canvas'); p.width = c.width; p.height = c.height;
  const g = p.getContext('2d'); g.drawImage(c, 0, 0); const d = g.getImageData(0, 0, p.width, p.height).data; let n = 0;
  for (let i = 0; i < d.length; i += 4) if (Math.abs(d[i] - d[0]) + Math.abs(d[i + 1] - d[1]) + Math.abs(d[i + 2] - d[2]) > 24) n++;
  return n / (d.length / 4); });

const browser = await chromium.launch();
try {
  for (const [width, height] of [[1440, 900], [390, 844]]) for (const kind of ['mechanics.elasticity3d', 'mechanics.modes3d']) {
    const modes = kind === 'mechanics.modes3d', name = `${modes ? 'modes' : 'structure'}-${width}`;
    const page = await browser.newPage({viewport: {width, height}, acceptDownloads: true, deviceScaleFactor: width < 500 ? 2 : 1}), seen = [];
    page.on('console', m => { if (m.type() === 'error') seen.push(m.text()); });
    page.on('pageerror', e => seen.push(String(e)));
    await page.addInitScript(() => { delete window.showSaveFilePicker; delete Window.prototype.showSaveFilePicker;
      window.__csp = []; document.addEventListener('securitypolicyviolation', e => window.__csp.push(e.violatedDirective + ' ' + e.blockedURI)); });
    await page.goto(base + '/workspace'); await page.waitForSelector('[data-model3d-card]');
    await page.click('[data-model3d-card="layer-stack-3d"]'); await checked(page);
    const project = await save(page);
    await openFile(page, alone(project, plate(kind))); await page.waitForFunction(() => /Clamped plate/.test(document.body.textContent) || document.querySelector('[data-m3-node="mesh"]'), null, {timeout: 30000});
    await checked(page);
    const before = JSON.stringify(session(await save(page)).document);
    // S9
    await node(page, 'mesh'); await page.selectOption('#m3-elements', 'hexahedron:2'); await checked(page);
    await page.selectOption('#m3-elements', 'tetrahedron'); await checked(page);
    const back = JSON.stringify(session(await save(page)).document);
    record(`S9 ${name}`, back === before && JSON.parse(before).mesh.element_type === undefined, {before, back});
    // S11
    await page.selectOption('#m3-elements', 'hexahedron:2'); await checked(page);
    const estimate = await page.textContent('#m3-estimate');
    await page.screenshot({path: join(out, `${name}-mesh.png`)});
    await page.click('#m3-run');
    await page.waitForFunction(() => /Run 1 done/.test(document.getElementById('mp-messages')?.textContent || '') && document.getElementById('m3-result-canvas'), null, {timeout: 120000});
    await node(page, 'run:1');
    if (!modes) await page.selectOption('#m3-quantity', 'von_mises_stress');
    await page.waitForTimeout(500);
    const page1 = await text(page), share = await drawn(page);
    await page.screenshot({path: join(out, `${name}-run.png`)});
    for (const [axis, v] of [['x', '10'], ['y', '5'], ['z', '0.5']]) await page.fill(`[data-m3-probe] [name=${axis}]`, v);
    await page.click('[data-m3-probe] button[type=submit]');
    await page.waitForFunction(() => / at \(/.test(document.getElementById('m3-probe-result')?.textContent || ''), null, {timeout: 20000});
    const probe = await page.textContent('#m3-probe-result');
    const answered = page.waitForResponse(x => /\/runs\/[^/]+\/cut$/.test(x.url()), {timeout: 20000});
    await page.selectOption('#m3-section-axis', 'y'); await page.fill('#m3-section-at', '5'); await page.click('#m3-section-go');
    const reply = await answered, cut = await reply.json();
    await page.waitForTimeout(400);
    const cutDrawn = await drawn(page); await page.screenshot({path: join(out, `${name}-cut.png`)});
    await page.click('#m3-mesh');
    await page.waitForFunction(() => document.querySelector('[data-m3-pane="mesh"]') && !document.querySelector('[data-m3-pane="mesh"]').disabled, null, {timeout: 30000});
    await page.click('[data-m3-pane="mesh"]'); await node(page, 'mesh'); await page.waitForTimeout(500);
    const meshPage = await page.evaluate(() => document.querySelector('.m3-mesh-stats')?.innerText ?? '');
    await page.screenshot({path: join(out, `${name}-meshview.png`)});
    const csp = await page.evaluate(() => window.__csp);
    const saved = session(await save(page));
    record(`S11 ${name}`, !seen.length && !csp.length && share > 0.02 && /200 hexahedra of 27 nodes/.test(estimate) && !/tetrahedra/i.test(page1) && /hexahedra of 27 nodes/.test(page1)
        && reply.ok() && cut.location === (modes ? 'points' : 'triangle_corners') && cut.counts.triangles > 0 && cutDrawn > 0.005
        && /Hexahedra\s+200/.test(meshPage) && !/tetrahedra/i.test(meshPage),
      {seen, csp, share, estimate, probe, left: page1.match(/.{0,80}tetrahedra.{0,80}/i)?.[0] ?? null, cut: {ok: reply.ok(), location: cut.location, counts: cut.counts, cutDrawn}, meshPage});
    // S12, S13: the registered numbers on the screen's own record
    const values = saved.runs[0].values;
    if (modes) record(`S12 ${name}`, Math.abs(values.frequencies[0].frequency.value / 1045.2 - 1) < 0.005, {f: values.frequencies[0]});
    else record(`S12 ${name}`, Math.abs(values.maximum_displacement.value / 61.5e-6 - 1) < 0.01, {u: values.maximum_displacement});
    // S10
    const project2 = await save(page); await openFile(page, project2); await checked(page);
    record(`S10 ${name}`, JSON.stringify(session(await save(page)).runs[0].values) === JSON.stringify(values), {});
    // S8
    const shaped = structuredClone(saved.document); shaped.geometry.components.c.features.push(round);
    await openFile(page, alone(project, shaped)); await checked(page).catch(() => {}); await node(page, 'mesh');
    await page.waitForFunction(() => /pin/.test(document.getElementById('m3-estimate')?.textContent || ''), null, {timeout: 20000}).catch(() => {});
    const why = await page.textContent('#m3-estimate'), blocked = await page.evaluate(() => { const b = document.getElementById('m3-run'); return b.disabled || b.getAttribute('aria-disabled') === 'true'; });
    record(`S8 ${name}`, /pin/.test(why) && /normal to x, y or z/.test(why) && blocked, {why, blocked});
    await page.close();
  }
} finally {
  await browser.close();
  await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 1));
}
process.exit(failed ? 1 : 0);
