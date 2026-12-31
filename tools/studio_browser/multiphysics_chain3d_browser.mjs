// Real-browser walk of the 3D chain on Studio's multiphysics page (electric conduction, heat, thermal stress).
// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//
// A local check: it does not run in CI and not in the default pytest. It needs Playwright with a Chromium it can
// launch. From the repository root, with a Studio server running:
//   python -m simcase.studio --workspace --no-browser --port 8791 &
//   node tools/studio_browser/multiphysics_chain3d_browser.mjs http://127.0.0.1:8791 out-dir
// Checks (registered before the code, thresholds fixed):
//  W1  the shipped example opens from its file: a picture of the 3D body with its boundary names, the three entries in
//      the tree by their names, Run enabled.
//  W2  the template opens from inside the page (Model › Open the 3D chain template…) and is the shipped example.
//  W3  the model is built without writing the file by hand: the stress entry and its coupling are removed, the
//      entry is added from the dialog and linked from the page's suggestion, its supports are set; with the
//      keyboard only where the walk says so. The run that follows has three physics and two coupling records.
//  W4  what is shown is the run's reply: for every physics, the legend's two numbers and the two rows of the extremes
//      table are the reply's float64 numbers to seven digits; the coupling page shows the reply's two totals.
//  W5  what is drawn is what is stored. Every corner colour handed to the picture is the colour of the reply's value
//      at that node, or in the tetrahedron behind that triangle, times the face's shade (to 1e-6). Looking along z,
//      the pixel under the centre of each of 12 triangles of the upper side is that colour for a value per
//      tetrahedron, and lies between the three corner colours for a value per node (within 3 of 255 per channel).
//      Values shifted by a tenth of the range fail both comparisons (the check can fail).
//  W6  an extreme inside the body is said to be inside, with its place, and the legend says the colours span the
//      range on the surface and gives the range of the whole body.
//  W7  an edit after a run marks the run: the Results line says the model changed and that the result is unchanged,
//      the sequence says "Out of date", and the legend still shows the run's numbers.
//  W8  Stop during a run keeps the physics solved before it under "Stopped run · not complete", never in the run
//      list, and not in the saved file.
//  W9  what the page does not run is refused in words: a model above the size the page runs, with both numbers,
//      before anything is solved. The refused run leaves what the stop kept, and that page says the model changed
//      since (the edit that made the model too large), with its rows "Out of date".
//  W10 File › Save writes the session; opened again after a reload, the run is read from the file (said so), with
//      the same legend, the same extremes and the same pixels.
//  W11 the keyboard reaches it: Tab to the field picker and the canvas; arrow keys turn the view, 5 looks along z.
//  W12 at 390 × 844 the page has no horizontal scroll and shows the result; pictures at both sizes.
//  W13 no page error, no CSP violation, and no console error other than the browser's own line for each refused run
//      (a refusal answers 400).
//  W14 a run read without its maps says so and shows its ranges and numbers; Recompute solves its stored model again
//      and, the numbers being the stored ones, shows the picture with the same legend.
//  T1  the first picture of a result is on screen within 3 s of the reply's arrival (software GL), measured.
// It writes report.json and screenshots to out-dir and exits non-zero if a check fails.
import {createRequire} from 'node:module';
import {mkdir, writeFile, readFile} from 'node:fs/promises';
import {join, dirname} from 'node:path';
import {fileURLToPath} from 'node:url';

const require = createRequire(import.meta.url);
const {chromium} = require('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8791';
const out = process.argv[3] || 'multiphysics-chain3d-browser';
const root = join(dirname(fileURLToPath(import.meta.url)), '..', '..');
const EXAMPLE = join(root, 'examples', 'simcase', 'multiphysics_joule_thermoelastic_bar3d.json');
await mkdir(out, {recursive: true});
const report = {base, checks: {}, timing: {}};
let failed = false;
const check = (name, ok, detail = {}) => { report.checks[name] = {ok: !!ok, ...detail}; if (!ok) failed = true; console.log(`${ok ? 'PASS' : 'FAIL'} ${name} ${JSON.stringify(detail).slice(0, 400)}`); };
const seven = x => Number(Number(x).toPrecision(7));
const first = text => Number(/-?[0-9.]+(?:e[-+]?[0-9]+)?/.exec(text)[0]);

async function openPage(browser, viewport) {
  const context = await browser.newContext({viewport, deviceScaleFactor: 1, acceptDownloads: true});
  const page = await context.newPage();
  const seen = {console: [], pageErrors: [], replies: [], refused: 0};
  page.on('console', m => { if (m.type() === 'error') seen.console.push(m.text()); });
  page.on('pageerror', e => seen.pageErrors.push(String(e)));
  page.on('response', async r => {
    const url = r.url();
    if (/\/api\/multiphysics\/run$/.test(url) && r.status() === 400) seen.refused++;
    if (/\/api\/multiphysics\/jobs\/[^/]+\/result$/.test(url) && r.ok()) { try { seen.replies.push({at: Date.now(), body: await r.json()}); } catch {} }
  });
  await page.addInitScript(() => { window.__csp = []; document.addEventListener('securitypolicyviolation', e => window.__csp.push(e.violatedDirective + ' ' + e.blockedURI)); });
  await page.goto(base + '/workspace');
  await page.waitForSelector('[data-template="heated-waveguide"]');
  const text = sel => page.$eval(sel, e => e.textContent.replace(/\s+/g, ' ').trim()).catch(() => null);
  const node = id => page.click(`#tree [data-mp-node="${id}"]`);
  const tab = id => page.click(`#canvas [data-mp-node="${id}"]`);
  const set = async (sel, value) => { await page.fill(sel, String(value)); await page.press(sel, 'Tab'); await page.waitForTimeout(300); };
  const opened = () => page.waitForFunction(() => document.querySelector('#leave-confirm')?.open || document.querySelector('[data-geometry-3d]') || document.querySelector('[data-mp-run-line]'), null, {timeout: 20000});
  const openFile = async path => { await page.setInputFiles('#session-file', path); await opened(); if (await page.$eval('#leave-confirm', d => d.open)) { await page.click('#leave-go'); await page.waitForFunction(() => !document.querySelector('#leave-confirm').open && (document.querySelector('[data-geometry-3d]') || document.querySelector('[data-mp-run-line]')), null, {timeout: 20000}); } };
  const run = async () => { const before = seen.replies.length; await page.click('#run-multiphysics'); const until = Date.now() + 180000; while (seen.replies.length === before && Date.now() < until) await page.waitForTimeout(50); if (seen.replies.length === before) throw new Error('no reply of the run arrived'); const reply = seen.replies.at(-1); await page.waitForSelector('#mp-chain-canvas', {timeout: 15000}); await page.waitForFunction(() => document.querySelector('#mp-chain-canvas')?.dataset.field, null, {timeout: 15000}); return {reply: reply.body, drawn_ms: Date.now() - reply.at}; };
  const drawn = () => page.waitForFunction(() => document.querySelector('#mp-chain-canvas')?.dataset.field && document.querySelector('[data-mp-chain-stage] canvas'), null, {timeout: 15000});
  return {page, seen, text, node, tab, set, openFile, run, drawn, context};
}
// the page's numbers for the physics page shown, against a field of the reply
async function shownAgainst(s, field) {
  const low = await s.text('[data-mp-chain-low]'), high = await s.text('[data-mp-chain-high]');
  const rows = await s.page.$$eval('[data-mp-chain-extremes] tbody tr', a => a.map(r => ({value: r.querySelector('[data-value]').textContent, place: r.querySelector('[data-place]').textContent, inside: r.hasAttribute('data-inside')})));
  return {ok: first(low) === seven(field.surface.min) && first(high) === seven(field.surface.max) && first(rows[0].value) === seven(field.volume.min.value) && first(rows[1].value) === seven(field.volume.max.value)
    && rows[0].inside === !field.volume.min.on_surface && rows[1].inside === !field.volume.max.on_surface, low, high, rows};
}
// W5: what the picture is drawn from and what it shows, against the reply's values (shift: a planted fault, in
// tenths of the range). The reply is read here, not by the page's code: base64 float32, one per surface node or one
// per surface triangle. (i) every corner colour handed to the picture is the colour of the reply's value there, times
// the face's shade; (ii) looking along z, the pixel under the centre of sampled triangles of the upper side: for a
// value per tetrahedron it is that colour; for a value per node it lies between the three corner colours.
async function pixels(s, reply, physics, id, {shift = 0, samples = 12} = {}) {
  return s.page.evaluate(async ([reply, physics, id, shift, samples]) => {
    const M = await import('/workspace-assets/workspace-multiphysics-view3d.mjs'), W = await import('/workspace-assets/workspace-model3d.mjs'), G = await import('/model3d-assets/model3d-model.mjs');
    const {view, canvas} = M.drawn(), field = reply.physics[physics].fields.find(f => (f.component === null ? f.name : `${f.name}.${f.component}`) === id);
    const bytes = Uint8Array.from(atob(field.values), c => c.charCodeAt(0)), values = new Float32Array(bytes.buffer), T = reply.mesh.triangles, node = field.location === 'node';
    const lo = field.surface.min, hi = field.surface.max, span = hi - lo, colour = v => W.temperatureColor(v + shift * span, lo, hi);
    // (i) the colour buffer of the drawn mesh: triangle t, corner j
    const drawn = view.mesh.geometry.getAttribute('color').array, names = reply.mesh.boundaries.names; let buffer = 0, corners = 0;
    if (drawn.length !== 9 * T.length) buffer = Infinity;
    else for (let t = 0; t < T.length; t++) { const shade = G.SHADE[view.view.faces[view.owner[t]].axis];
      for (let j = 0; j < 3; j++) { const c = colour(node ? values[T[t][j]] : values[t]); for (let q = 0; q < 3; q++) { buffer = Math.max(buffer, Math.abs(drawn[9 * t + 3 * j + q] - W.srgbToLinear(c[q] * shade))); } corners++; } }
    // (ii) pixels of the upper side
    view.setView('+z'); const gl = view.renderer.getContext(); view.render(); gl.finish();
    const snap = document.createElement('canvas'); snap.width = canvas.width; snap.height = canvas.height; const g = snap.getContext('2d'); g.drawImage(canvas, 0, 0);
    const face = names.indexOf('z1'), tris = []; for (let k = 0; k < T.length; k++) if (reply.mesh.boundaries.triangle[k] === face) tris.push(k);
    const pos = view.rest || view.positions, at = i => node ? [pos[3 * i], pos[3 * i + 1], pos[3 * i + 2]] : null, worst = {diff: 0}; let checked = 0;
    const sx = canvas.width / canvas.clientWidth, sy = canvas.height / canvas.clientHeight;
    for (let n = 0; n < samples; n++) {
      const k = tris[Math.floor((n + 0.5) * tris.length / samples)], ids = node ? T[k] : [3 * k, 3 * k + 1, 3 * k + 2], P = ids.map(i => [view.positions[3 * i], view.positions[3 * i + 1], view.positions[3 * i + 2]]);
      const centre = [0, 1, 2].map(a => (P[0][a] + P[1][a] + P[2][a]) / 3), where = view.projectPoint(...centre);
      const px = [...g.getImageData(Math.floor(where[0] * sx), Math.floor(where[1] * sy), 1, 1).data].slice(0, 3);
      const cs = (node ? T[k].map(i => values[i]) : [values[k]]).map(v => colour(v).map(x => Math.round(x * 255)));
      const low = [0, 1, 2].map(q => Math.min(...cs.map(c => c[q]))), high = [0, 1, 2].map(q => Math.max(...cs.map(c => c[q])));
      const diff = Math.max(...px.map((x, q) => Math.max(low[q] - x, x - high[q], 0)));
      checked++; if (diff >= worst.diff) Object.assign(worst, {diff, pixel: px, between: [low, high], triangle: k});
    }
    view.setView('iso');
    return {checked, buffer, corners, worst, upper: tris.length, low: lo, high: hi, used: [view.tmin, view.tmax]};
  }, [reply, physics, id, shift, samples]);
}
// a picture of a result page: the legend at the top of what is seen, then the picture and the table under it
const shot = async (page, name) => { await page.evaluate(() => document.querySelector('[data-mp-chain-legend], [data-mp-no-maps]')?.scrollIntoView({block: 'start'})); await page.waitForTimeout(200); await page.screenshot({path: join(out, name + '.png')}); };
const fieldOf = (reply, physics, id) => reply.physics[physics].fields.find(f => (f.component === null ? f.name : `${f.name}.${f.component}`) === id);

const browser = await chromium.launch();
try {
  // ---- wide: the whole walk --------------------------------------------------------------------------------------
  const s = await openPage(browser, {width: 1440, height: 900}), {page} = s;
  await s.openFile(EXAMPLE);
  const tree = await page.$$eval('#tree [data-mp-node^="physics:"]', a => a.map(b => b.textContent.replace(/\s+/g, ' ').trim()));
  const names = await page.$$eval('[data-geometry-3d] [data-boundary]', a => a.map(t => t.dataset.boundary).sort());
  check('W1 the shipped example opens', tree.length === 3 && /Electric conduction/.test(tree[0]) && /Heat transfer/.test(tree[1]) && /Thermal stress/.test(tree[2]) && names.join() === 'bottom,left,right,top,z0,z1' && !(await page.$eval('#run-multiphysics', b => b.disabled)), {tree, names});
  await page.screenshot({path: join(out, 'wide-1-model.png')});

  // W2: the template from inside the page (the model was not edited, so nothing is asked)
  await s.node('model'); await page.click('[data-mp-chain-template]'); await page.waitForFunction(() => /ready\. Edit settings/.test(document.querySelector('#file-status')?.textContent || ''), null, {timeout: 15000});
  const shipped = JSON.parse(await readFile(EXAMPLE, 'utf8'));
  check('W2 the template opens inside the page', (await s.text('#tree .model-root')).includes(shipped.name) && (await page.$$('#tree [data-mp-node^="coupling:"]')).length === 2, {root: await s.text('#tree .model-root')});

  // W3: build by hand
  await s.node('physics:structure'); await page.click('[data-mp-remove-physics]'); await s.node('coupling:expansion'); await page.click('[data-mp-remove-coupling]'); await page.waitForTimeout(300);
  await page.focus('#add-physics'); await page.keyboard.press('Enter'); await page.waitForSelector('dialog.mp-dialog [data-add-chain]');
  await page.focus('dialog.mp-dialog [data-add-chain="mechanics.thermoelastic3d"]'); await page.keyboard.press('Enter'); await page.waitForSelector('#mp-messages [data-mp-add-coupling]');
  await page.focus('#mp-messages [data-mp-add-coupling]'); await page.keyboard.press('Enter'); await page.waitForSelector('#mp-coupling-add'); await page.focus('#mp-coupling-add'); await page.keyboard.press('Enter'); await page.waitForTimeout(400);
  await s.node('physics:structure1');
  for (const [side, kind] of [['left', 'roller'], ['right', 'roller'], ['bottom', 'roller'], ['z0', 'roller']]) { await page.selectOption(`[data-mp-chain-side][data-side="${side}"]`, kind); await page.waitForTimeout(250); }
  await page.waitForFunction(() => !document.querySelector('#run-multiphysics').disabled, null, {timeout: 15000});
  let {reply, drawn_ms} = await s.run();
  report.timing.first_picture_ms_example = drawn_ms;
  check('W3 the model is built from the dialogs', Object.keys(reply.physics).join() === 'dc,heat,structure1' && Object.keys(reply.couplings).length === 2 && reply.couplings.heat_to_structure1?.max_abs_difference.value === 0, {physics: Object.keys(reply.physics), couplings: Object.keys(reply.couplings)});
  check('T1 the first picture is on screen within 3 s', drawn_ms <= 3000, {drawn_ms});

  // W4: every physics page against the reply
  const pages = {};
  for (const [name, id] of [['dc', 'electric_potential'], ['heat', 'temperature'], ['structure1', 'displacement.magnitude']]) {
    await s.tab('results:' + name); await s.drawn(); pages[name] = await shownAgainst(s, fieldOf(reply, name, id));
  }
  await s.tab('results:check'); const sent = await s.text('[data-coupling="dc_to_heat"] [data-sent]') ?? await s.text('[data-coupling="joule_heat"] [data-sent]'), received = await s.text('[data-coupling="joule_heat"] [data-received]');
  const handed = reply.handed_over.joule_heat;
  check('W4 the pages show the reply\'s numbers', Object.values(pages).every(p => p.ok) && Number(sent.split(' W')[0]) === handed.sent.values[0].value && Number(received.split(' W')[0]) === handed.received.values[0].value && /dc: balance\.joule_power$/.test(sent) && /heat: generated_heat_rate$/.test(received), {pages, sent, received});
  await page.screenshot({path: join(out, 'wide-2-couplings.png')});

  // W5: pixels, per tetrahedron and per node; and the same comparison with a planted shift
  await s.tab('results:structure1'); await page.selectOption('[data-mp-chain-field]', 'stress.stress_xx'); await s.drawn(); await page.waitForTimeout(200);
  const element = await pixels(s, reply, 'structure1', 'stress.stress_xx');
  const planted = await pixels(s, reply, 'structure1', 'stress.stress_xx', {shift: 0.1});
  await s.tab('results:heat'); await s.drawn(); await page.waitForTimeout(200);
  const nodal = await pixels(s, reply, 'heat', 'temperature');
  check('W5 the picture has the stored values\' colours', element.checked === 12 && nodal.checked === 12 && element.buffer <= 1e-6 && nodal.buffer <= 1e-6 && element.worst.diff <= 3 && nodal.worst.diff <= 3 && element.used[0] === element.low && element.used[1] === element.high && planted.buffer > 1e-3 && planted.worst.diff > 3,
    {corners: element.corners, buffer: [element.buffer, nodal.buffer], element: element.worst, nodal: nodal.worst, planted: [planted.buffer, planted.worst.diff], upper: element.upper});
  await shot(page, 'wide-3-heat');

  // W11: keyboard
  await page.focus('[data-mp-chain-field]'); await page.keyboard.press('ArrowDown'); await page.waitForTimeout(400); const picked = await page.$eval('[data-mp-chain-field]', e => e.value), focused = await page.evaluate(() => document.activeElement?.matches('[data-mp-chain-field]'));
  await s.drawn(); await page.focus('#mp-chain-canvas'); await page.keyboard.press('ArrowRight'); const turned = await page.$eval('#mp-chain-canvas', c => c.dataset.camera); await page.keyboard.press('5'); const along = await page.$eval('#mp-chain-canvas', c => c.dataset.camera);
  const ring = await page.$eval('#mp-chain-canvas', c => getComputedStyle(c).outlineStyle);
  check('W11 the keyboard reaches the field picker and the canvas', picked === 'heat_flux.x' && focused && turned === 'rotate' && along === '+z' && ring !== 'none', {picked, focused, turned, along, ring});

  // W7: an edit marks the run
  const before = await s.text('[data-mp-chain-high]');
  await s.node('physics:heat'); await s.set('#mp-f-physics-heat-prescribed_temperature-left', 310);
  const sequence = await s.text('#sequence'); await page.click('nav [data-page=Results]'); await s.drawn();
  const line = await s.text('[data-mp-run-line]'), after = await s.text('[data-mp-chain-high]');
  check('W7 an edit marks the run as not the model\'s', /the model changed since this run; this result is unchanged/.test(line) && /Out of date/.test(sequence) && before === after, {line, sequence: sequence.slice(0, 160), before, after});
  await shot(page, 'wide-4-stale');

  // W6: cooled on four sides, the hottest node is inside
  await s.node('physics:heat'); await s.set('#mp-f-physics-heat-prescribed_temperature-left', 300);
  for (const side of ['bottom', 'top', 'z0', 'z1']) { await page.selectOption(`[data-mp-chain-side="heat"][data-side="${side}"]`, 'convection'); await page.waitForTimeout(250); await s.set(`#mp-f-physics-heat-convection-${side}-heat_transfer_coefficient`, 2000); }
  await page.waitForFunction(() => !document.querySelector('#run-multiphysics').disabled, null, {timeout: 15000});
  ({reply} = await s.run()); await s.tab('results:heat'); await s.drawn(); await page.selectOption('[data-mp-chain-field]', 'temperature'); await s.drawn();
  const hot = fieldOf(reply, 'heat', 'temperature'), inside = await shownAgainst(s, hot), note = await s.text('[data-mp-chain-range]'), cell = await s.text('[data-mp-chain-extremes] tr[data-end="max"] [data-shown]');
  check('W6 an extreme inside the body is said to be inside', hot.volume.max.on_surface === false && inside.ok && inside.rows[1].inside && /inside the body/.test(cell) && note.includes(`The whole body goes from ${seven(hot.volume.min.value)} to ${seven(hot.volume.max.value)} K`) && /mm$/.test(inside.rows[1].place), {note, row: inside.rows[1], cell});
  await shot(page, 'wide-5-inside');

  // W10: save, reload, open the file
  const legend = [await s.text('[data-mp-chain-low]'), await s.text('[data-mp-chain-high]')], extremes = await s.text('[data-mp-chain-extremes] tbody');
  await page.evaluate(() => document.querySelector('#save-session').click());
  const asked = await page.waitForSelector('#save-name-dialog[open] input', {timeout: 5000}).catch(() => null);
  const [download] = await Promise.all([page.waitForEvent('download'), asked ? page.press('#save-name-dialog input', 'Enter') : Promise.resolve()]);
  const saved = join(out, 'saved-session.json'); await download.saveAs(saved);
  const file = JSON.parse(await readFile(saved, 'utf8')), stored = (file.models || [file]).map(m => m.session || m).find(m => m.application === 'multiphysics') || file;
  report.saved = {bytes: (await readFile(saved)).length, keys: Object.keys(file)};
  const again = await openPage(browser, {width: 1440, height: 900});
  await again.openFile(saved); await again.page.click('nav [data-page=Results]'); await again.tab('results:heat'); await again.drawn();
  const line2 = await again.text('[data-mp-run-line]'), legend2 = [await again.text('[data-mp-chain-low]'), await again.text('[data-mp-chain-high]')], extremes2 = await again.text('[data-mp-chain-extremes] tbody');
  const reread = await pixels(again, reply, 'heat', 'temperature');
  check('W10 a saved session opens with the run read from the file', /Loaded from file, not recomputed/.test(line2) && legend2.join() === legend.join() && extremes2 === extremes && reread.buffer <= 1e-6 && reread.worst.diff <= 3 && again.seen.replies.length === 0, {line: line2, legend, legend2, same_extremes: extremes2 === extremes, bytes: report.saved.bytes, buffer: reread.buffer, pixel: reread.worst, replies: again.seen.replies.length});
  await shot(again.page, 'wide-6-reopened');
  check('W13 (reopened page) no error', again.seen.pageErrors.length === 0 && again.seen.console.length === 0 && (await again.page.evaluate(() => window.__csp)).length === 0, {errors: [...again.seen.pageErrors, ...again.seen.console].slice(0, 4)});
  // W14: the same session with the maps of its runs let go, written by the page's own module
  const bare = await again.page.evaluate(async text => {
    const S = await import('/workspace-assets/workspace-multiphysics-session.mjs'), file = JSON.parse(text), session = file.models ? file.models.find(m => m.kind === 'multiphysics').session : file;
    const read = S.readMultiphysicsSession(session); read.runs.forEach(r => S.letGoMaps(r));
    return S.writeMultiphysicsSession({document: read.document, runs: read.runs, baselines: {}, selected: read.selected, view: read.view}).text;
  }, await readFile(saved, 'utf8'));
  const valuesOnly = join(out, 'saved-session-values-only.json'); await writeFile(valuesOnly, bare);
  await again.context.close();
  const v = await openPage(browser, {width: 1440, height: 900});
  await v.openFile(valuesOnly); await v.page.click('nav [data-page=Results]'); await v.tab('results:heat'); await v.page.waitForSelector('[data-mp-values-only]');
  const said = await v.text('[data-mp-values-only]'), bareExtremes = await v.text('[data-mp-chain-extremes] tbody'), noCanvas = (await v.page.$$('#mp-chain-canvas')).length === 0, noMaps = await v.text('[data-mp-no-maps]');
  await shot(v.page, 'wide-6b-values-only');
  await v.page.click('[data-mp-recompute]'); await v.page.waitForFunction(() => !document.querySelector('[data-mp-values-only]') && document.querySelector('#mp-chain-canvas')?.dataset.field, null, {timeout: 60000});
  await v.tab('results:heat'); await v.drawn(); const back = [await v.text('[data-mp-chain-low]'), await v.text('[data-mp-chain-high]')], recomputed = await v.text('#file-status');
  await shot(v.page, 'wide-6c-recomputed');
  check('W14 a run without its maps shows its numbers, and Recompute brings the picture back', /maps are not kept; its numbers, the ranges of its fields and its coupling records are/.test(said) && bareExtremes === extremes && noCanvas && !!noMaps && back.join() === legend.join() && v.seen.pageErrors.length === 0 && v.seen.console.length === 0,
    {said: said.slice(0, 160), same_extremes: bareExtremes === extremes, noCanvas, back, legend, recomputed: (recomputed || '').slice(0, 160), errors: [...v.seen.pageErrors, ...v.seen.console].slice(0, 3)});
  await v.context.close();

  // W8: stop during a run of a finer mesh
  await s.node('mesh'); await s.set('#mp-f-mesh-element_size', 0.3);
  const runsBefore = (await page.$$eval('#tree [data-mp-node="results:runs"]', a => a.map(b => b.textContent))).join();
  await page.click('#run-multiphysics'); await page.waitForSelector('#mp-stop', {timeout: 15000});
  await page.waitForFunction(() => /dc · Done/.test(document.querySelector('#sequence')?.textContent || ''), null, {timeout: 180000});
  await page.click('#mp-stop'); await page.waitForFunction(() => /Stopping after|already finished/.test(document.querySelector('#file-status')?.textContent || ''), null, {timeout: 15000}); const stopping = await s.text('#file-status');
  await page.waitForSelector('[data-mp-stopped]', {timeout: 180000}); await s.drawn();
  const stoppedLine = await s.text('[data-mp-run-line]'), stoppedNote = await s.text('[data-mp-stopped]'), solved = await page.$$eval('[data-mp-chain-solved] option', a => a.map(o => o.textContent)), tabs = await page.$$eval('.mp-result-tabs button', a => a.map(b => b.textContent + (b.getAttribute('aria-selected') === 'true' ? '*' : '')));
  const runsAfter = (await page.$$eval('#tree [data-mp-node="results:runs"]', a => a.map(b => b.textContent))).join();
  await page.evaluate(() => document.querySelector('#save-session').click()); const asked2 = await page.waitForSelector('#save-name-dialog[open] input, #download-again[open]', {timeout: 5000}).catch(() => null);
  const [download2] = await Promise.all([page.waitForEvent('download'), asked2 ? asked2.evaluate(e => e.closest('dialog').id).then(id => id === 'save-name-dialog' ? page.press('#save-name-dialog input', 'Enter') : page.click('#download-again-confirm')) : Promise.resolve()]);
  const second = await readFile(await download2.path(), 'utf8');
  check('W8 Stop keeps what was solved, as a run that is not complete', /kept and shown, as a run that is not complete/.test(stopping) && stoppedLine === 'Stopped run · the current model.' && /^Stopped after (dc|heat): /.test(stoppedNote) && /not a complete run/.test(stoppedNote) && solved.length >= 1 && solved.length < 3 && tabs.at(-1) === 'Stopped run · not complete*' && runsBefore === runsAfter && !second.includes('"stopped"'), {stopping, stoppedNote, solved, tabs, runs: runsAfter});
  await shot(page, 'wide-7-stopped');

  // W9: a model above the size the page runs
  const limit = await page.evaluate(async () => (await (await fetch('/api/multiphysics/capabilities')).json()).limits.chain3d_tetrahedra);
  await s.node('geometry'); await s.set('#mp-f-geometry-components-bar-features-0-layers-0-thickness', 5); await s.node('mesh'); await s.set('#mp-f-mesh-element_size', 0.28);
  await page.waitForFunction(() => !document.querySelector('#run-multiphysics').disabled, null, {timeout: 15000});
  const refusedBefore = s.seen.refused; await page.click('#run-multiphysics'); await page.waitForFunction(() => /^Run refused: /.test(document.querySelector('#file-status')?.textContent || ''), null, {timeout: 60000});
  const refusal = await s.text('#file-status');
  // what the stop kept is still there after the refused run, and is marked: the model is no longer the one it solved
  await page.click('nav [data-page=Results]'); await page.click('#canvas [data-mp-node="results:stopped"]'); await page.waitForSelector('[data-mp-stopped]');
  const keptLine = await s.text('[data-mp-run-line]'), keptRows = await s.text('#sequence');
  check('W9 a model above the page\'s size is refused in words before it is solved', s.seen.refused === refusedBefore + 1 && refusal.includes('tetrahedra') && (refusal.includes(limit.toLocaleString('en-US')) || refusal.includes('600,000')) && /Use a larger mesh\.element_size/.test(refusal) && !(await page.$('#mp-stop'))
    && keptLine === 'Stopped run · the model changed since this run; this result is unchanged.' && /Out of date/.test(keptRows), {refusal, limit, keptLine, keptRows: keptRows.slice(0, 160)});

  const csp = await page.evaluate(() => window.__csp), other = s.seen.console.filter(t => !/status of 400/.test(t));
  check('W13 no page error, no CSP violation, no console error but the refused runs\' own', s.seen.pageErrors.length === 0 && csp.length === 0 && other.length === 0 && s.seen.console.length === s.seen.refused, {pageErrors: s.seen.pageErrors.slice(0, 3), csp, console: s.seen.console.slice(0, 4), refused: s.seen.refused});
  await s.context.close();

  // ---- narrow ----------------------------------------------------------------------------------------------------
  const n = await openPage(browser, {width: 390, height: 844});
  await n.openFile(EXAMPLE); await n.page.screenshot({path: join(out, 'narrow-1-model.png'), fullPage: true});
  const narrow = await n.run(); await n.page.waitForTimeout(300);
  const scroll = await n.page.evaluate(() => [document.documentElement.scrollWidth, innerWidth]), box = await n.page.$eval('#mp-chain-canvas', c => { const r = c.getBoundingClientRect(); return [Math.round(r.width), Math.round(r.height)]; });
  const narrowShown = await shownAgainst(n, fieldOf(narrow.reply, 'dc', 'electric_potential'));
  await n.page.$eval('#mp-chain-canvas', c => c.scrollIntoView({block: 'center'})); await n.page.waitForTimeout(300); await n.page.screenshot({path: join(out, 'narrow-2-result.png')});
  await n.page.screenshot({path: join(out, 'narrow-3-result-full.png'), fullPage: true});
  check('W12 at 390 × 844 the result is shown without horizontal scroll', scroll[0] <= scroll[1] && box[0] >= 200 && narrowShown.ok && n.seen.pageErrors.length === 0 && n.seen.console.length === 0, {scroll, canvas: box, errors: [...n.seen.pageErrors, ...n.seen.console].slice(0, 3)});
  report.timing.first_picture_ms_narrow = narrow.drawn_ms;
  await n.context.close();
} catch (e) { check('the walk ran to its end', false, {error: String(e && e.stack || e).slice(0, 900)}); }
finally { await browser.close(); await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 1)); }
console.log(failed ? 'FAILED' : `ALL PASSED (${Object.keys(report.checks).length} checks)`);
process.exit(failed ? 1 : 0);
