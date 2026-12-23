// Real-browser check of answers that come late, and of accepted values, on Studio's 3D page.
// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//
// It needs Playwright with a Chromium it can launch (tools/studio_browser/package-lock.json). From the repository root,
// with a Studio server running:
//   python -m simcase.studio --no-browser --port 8769 &
//   node tools/studio_browser/model3d_late_answers_browser.mjs http://127.0.0.1:8769 out-dir
// For steady heat, transient heat, induction heating and a thermoelectric device, each answer is held back until another
// document is open:
//  run     the late start of a run is cancelled and does not reach the open document, which still runs;
//          (while the page waits for an answer it asks to wait or cancel; it opens another document after 15 s of silence);
//  record  a finished run whose record comes late does not reach it either;
//  mesh    the late start of a mesh is cancelled and no mesh is drawn; the open document still meshes;
//  twice   Run pressed twice before the server names the run starts one run, and Mesh one mesh;
//  section, cut, probe   a late answer changes nothing and writes nothing to Messages.
//  accepted  values written {"value", "accept"} show as the value; the document sent keeps the reason until the value changes, and it
//            meshes and runs.
// It writes report.json to out-dir and exits non-zero if a check fails.
import {createRequire} from 'node:module';
import {mkdir, readFile, writeFile} from 'node:fs/promises';
import {dirname, join} from 'node:path';
import {fileURLToPath} from 'node:url';

const {chromium} = createRequire(import.meta.url)('playwright');
const [,, base, out] = process.argv;
if (!base || !out) { console.error('usage: model3d_late_answers_browser.mjs URL OUT-DIR'); process.exit(2); }
await mkdir(out, {recursive: true});
const root = join(dirname(fileURLToPath(import.meta.url)), '..', '..');
const read = async (...parts) => JSON.parse(await readFile(join(root, ...parts), 'utf8'));
const heat = await read('packages', 'simcase', 'src', 'simcase', 'studio', 'static', 'model3d-layer-stack-3d.json');
const transient = structuredClone(heat);
Object.assign(Object.values(transient.physics)[0], {type: 'thermal.transient3d', initial_temperature: '300 K'});
transient.study = {type: 'transient', time: {unit: 's', values: [0, 1e-6, 2e-6]}};
for (const m of Object.values(transient.materials)) m.volumetric_heat_capacity = '1.6e6 J/(m^3 K)';
const documents = {'steady heat': heat, 'transient heat': transient, 'induction heating': await read('examples', 'simcase', 'induction_rod_in_solenoid.json'),
  thermoelectric: await read('examples', 'simcase', 'thermoelectric_generator_leg.json')};
const other = await read('examples', 'simcase', 'thermoelectric_pulse_cooling.json');      // the document opened meanwhile
const OTHER = '[data-m3-node="te:inward_current:z0"]';

const report = {}; let failed = 0;
const record = (name, ok, detail) => { report[name] = {ok, ...detail}; if (!ok) failed++; console.log(`${ok ? 'PASS' : 'FAIL'} ${name}${ok ? '' : ' ' + JSON.stringify(detail)}`); };
const browser = await chromium.launch();
const openFile = (page, name, doc) => page.setInputFiles('#session-file', {name: `${name}.json`, mimeType: 'application/json', buffer: Buffer.from(JSON.stringify(doc))});
async function start(name, doc) {
  const page = await browser.newPage({viewport: {width: 1440, height: 1000}}), errors = [];
  page.on('pageerror', e => errors.push(String(e)));
  await page.goto(`${base}/workspace?lang=en`); await page.waitForSelector('[data-template="physics2d"]');
  await openFile(page, name, doc); await page.waitForSelector('#m3-run:not([disabled])', {timeout: 60000});
  return {page, errors};
}
/** Hold the next answer of a path back; the result lets it go. */
async function hold(page, pattern) {
  let go, came; const free = new Promise(r => { go = r; }), asked = new Promise(r => { came = r; });
  await page.route(pattern, async route => { const reply = await route.fetch(); came(); await free; await route.fulfill({response: reply}).catch(() => {}); }, {times: 1});
  return {go, asked};
}
/** Open the other document; `held`: the page asks to wait for a run or mesh until the server has been silent for 15 s. */
async function openOther(page, held = false) {
  if (held) await page.waitForFunction(() => /The Studio server has not answered/.test(document.querySelector('#mp-messages').innerText), null, {timeout: 30000});
  await openFile(page, 'other', other);
  await page.click('#leave-go', {timeout: 1500}).catch(() => {});
  await page.waitForSelector(OTHER, {timeout: 20000}); await page.waitForSelector('#m3-run:not([disabled])', {timeout: 60000});
}
const messages = page => page.innerText('#mp-messages');
const runs = page => page.locator('[data-m3-node^="run:"], .m3-run-job').count();
async function finishRun(page) { await page.click('#m3-run'); await page.waitForSelector('[data-m3-node="run:1"]', {timeout: 180000}); await page.waitForSelector('#m3-values'); }

for (const [name, doc] of Object.entries(documents)) {
  {
    const {page, errors} = await start(name, doc), cancelled = [];
    page.on('request', r => { if (/\/runs\/[^/]+\/cancel$/.test(r.url())) cancelled.push(r.url()); });
    const late = await hold(page, '**/api/model3d/run');
    await page.click('#m3-run'); await late.asked; await openOther(page, true); late.go(); await page.waitForTimeout(1500);
    const reached = await runs(page);
    await page.waitForTimeout(1500); await finishRun(page);                       // the open document still runs
    record(`${name}: run`, reached === 0 && cancelled.length === 1 && !errors.length, {reached, cancelled: cancelled.length, errors});
    await page.close();
  }
  {
    const {page, errors} = await start(name, doc), late = await hold(page, '**/api/model3d/runs/*/record*');
    await page.click('#m3-run'); await late.asked; await openOther(page, true);
    const before = await messages(page); late.go(); await page.waitForTimeout(1500);
    const reached = await runs(page), said = await messages(page);
    record(`${name}: record`, reached === 0 && said === before && !errors.length, {reached, before, said, errors});
    await page.close();
  }
  {
    const {page, errors} = await start(name, doc), cancelled = [];
    page.on('request', r => { if (/\/jobs\/[^/]+\/cancel$/.test(r.url())) cancelled.push(r.url()); });
    const late = await hold(page, '**/api/model3d/mesh');
    await page.click('#m3-mesh'); await late.asked; await openOther(page, true);
    const before = await messages(page); late.go(); await page.waitForTimeout(2500);
    const jobs = await page.locator('.m3-mesh-job').count(), said = await messages(page);
    await page.click('#m3-mesh'); await page.waitForFunction(() => /nodes/.test(document.querySelector('#mp-messages')?.innerText ?? ''), null, {timeout: 60000});
    record(`${name}: mesh`, jobs === 0 && said === before && cancelled.length === 1 && !errors.length, {jobs, before, said, cancelled: cancelled.length, errors});
    await page.close();
  }
  {
    const {page, errors} = await start(name, doc), asked = {run: 0, mesh: 0};
    page.on('request', r => { const m = /\/api\/model3d\/(run|mesh)$/.exec(r.url()); if (m) asked[m[1]]++; });
    const mesh = await hold(page, '**/api/model3d/mesh');
    await page.evaluate(() => { const b = document.querySelector('#m3-mesh'); b.click(); b.click(); }); await mesh.asked; mesh.go();
    await page.waitForFunction(() => /nodes/.test(document.querySelector('#mp-messages')?.innerText ?? ''), null, {timeout: 60000});
    const run = await hold(page, '**/api/model3d/run');
    await page.evaluate(() => { const b = document.querySelector('#m3-run'); b.click(); b.click(); }); await run.asked; run.go();
    await page.waitForSelector('[data-m3-node="run:1"]', {timeout: 180000}); await page.waitForSelector('#m3-values'); await page.waitForTimeout(1000);
    const kept = await page.locator('[data-m3-node^="run:"]').count();
    record(`${name}: twice`, asked.run === 1 && asked.mesh === 1 && kept === 1 && !errors.length, {asked, kept, errors});

    // on the same page: a section, a cut and a probe of the shown run, each late (the document is opened again between them)
    const wrong = [];
    for (const [what, pattern] of [['section', '**/api/model3d/section'], ['cut', '**/api/model3d/runs/*/cut'], ['probe', '**/api/model3d/runs/*/probe']]) {
      if (what !== 'section') { await openFile(page, name, doc); await page.click('#leave-go', {timeout: 1500}).catch(() => {});
        await page.waitForSelector(OTHER, {state: 'detached', timeout: 20000}); await page.waitForSelector('#m3-run:not([disabled])', {timeout: 60000}); await finishRun(page); }
      const late = await hold(page, pattern);
      if (what === 'probe') { for (const a of ['x', 'y', 'z']) await page.fill(`[data-m3-probe] [name="${a}"]`, '0.1'); await page.press('[data-m3-probe] [name="z"]', 'Enter'); }
      else { await page.selectOption('#m3-section-axis', 'z'); await page.fill('#m3-section-at', '0.1'); await page.click('#m3-section-go'); }
      await late.asked; await openOther(page);
      const before = await messages(page), pane = await page.innerText('#inspector'); late.go(); await page.waitForTimeout(1500);
      if (await messages(page) !== before || await page.innerText('#inspector') !== pane) wrong.push([what, before, await messages(page)]);
    }
    record(`${name}: section, cut, probe`, !wrong.length && !errors.length, {wrong, errors});
    await page.close();
  }
}
{
  const doc = structuredClone(documents.thermoelectric), entry = Object.values(doc.physics)[0], face = Object.keys(entry.prescribed_temperature)[0];
  const value = entry.prescribed_temperature[face], as = v => ({value: v, accept: {'W-MAGNITUDE': 'checked by hand'}});
  entry.prescribed_temperature[face] = as(value); doc.mesh.element_size = as(doc.mesh.element_size);
  const {page, errors} = await start('accepted', doc), field = `[data-m3-te="prescribed_temperature"][data-m3-te-key="${face}"]`, sent = [];
  page.on('request', r => { if (/\/api\/model3d\/check$/.test(r.url())) sent.push(Object.values(r.postDataJSON().doc.physics)[0].prescribed_temperature[face]); });
  await page.click(`[data-m3-node="te:prescribed_temperature:${face}"]`);
  const shown = await page.inputValue(field), at = () => page.waitForTimeout(800);
  await page.fill(field, '301 K'); await page.press(field, 'Tab'); await at();
  await page.click('#undo-edit'); await at();
  const same = (a, b) => JSON.stringify(a) === JSON.stringify(b);
  // it meshes and runs, and the page knows the run as the one of these inputs
  await page.waitForSelector('#m3-run:not([disabled])', {timeout: 60000}); await finishRun(page);
  const current = /up to date/.test(await page.innerText('#m3-run-why').catch(() => '')) || /up to date/.test(await page.evaluate(() => document.body.innerText));
  record('accepted', current && shown === value && sent.length === 2 && sent[0] === '301 K' && same(sent[1], as(value)) && !errors.length, {current, shown, sent, errors});
  await page.close();
}
await browser.close();
await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 1));
process.exit(failed ? 1 : 0);
