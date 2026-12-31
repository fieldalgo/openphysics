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
//  W15 a run with warnings says so on its first screen, nothing scrolled and nothing hidden by the panel it is in:
//      a line under the run's title with how many warnings the run has and a button per physics with the count of
//      its page, the count on that physics' row of the Study sequence, each warning in Messages (not "No
//      problems"), and the count in the words of the finished run. The number of warnings is the number of the
//      reply's own list (reply.diagnostics); the counts by physics and the words are those of each summary. The
//      line is on the Runs and Coupling check pages too. A button opens the physics at its warnings, inside the
//      results panel and with the focus, measured once the picture is in place; so does a button pressed in a tab
//      that has drawn no picture yet (the session saved and opened in a new page). A run without warnings adds
//      none of this, and after an edit the rows and Messages no longer carry the old run's warnings. A second
//      run, with two values of a material outside their usual range: a warning that two physics carry is one
//      warning of the run (the run's count is below the counts by physics added up), and a warning the check
//      already lists is not listed again in Messages.
//  W16 after a refused run Messages shows the refusal, in the words of the notice, and not "No problems: the model
//      passes the check.": for the page's own bound (W9's model) and, above the engine's limit, for the engine's
//      words with this page's bound, which a higher mesh.element_count_limit does not change. An edit clears it.
//      A run that cannot start because two others are running is said in the notice only.
//  W17 a geometry that is not a stack of layers (a cylinder) is drawn as its domain box: dashed, said to be the box
//      and not the shape, with no boundary names; the settings of each physics say what the boundaries listed are.
//      Above the engine's limit the check refuses it in the engine's words, with this page's bound.
//  W18 a stopped run's warnings (one warning written into every physics of the stopped reply on its way to the
//      page, since a run coarse enough to warn is over before it can be stopped): the line on the stopped page, the
//      rows, one entry in Messages with the physics that carry it, and a button that stays on the stopped page.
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
// what the page adds to the engine's refusal of a mesh above mesh.element_count_limit
const NOTE = limit => ` Studio's multiphysics page runs a 3D chain of up to ${limit.toLocaleString('en-US')} tetrahedra whatever mesh.element_count_limit is: raising it helps simcase run, not a run on this page.`;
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
    if (/\/api\/multiphysics\/run$/.test(url) && (r.status() === 400 || r.status() === 429)) seen.refused++;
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

  // W15: the warnings of a run, on its first screen
  const w = await openPage(browser, {width: 1440, height: 900}), wp = w.page;
  const byPhysics = r => Object.entries(r.physics).map(([name, p]) => [name, (p.summary.diagnostics || []).filter(d => d.severity === 'warning')]).filter(([, list]) => list.length);
  const ofRun = r => (r.diagnostics || []).filter(d => d.severity === 'warning');
  // inside the window and inside every panel that clips it (the results panel, the dock, Messages)
  const SEEN = `e => { const b = e.getBoundingClientRect(); if (!(b.width > 0 && b.top >= 0 && b.bottom <= innerHeight)) return false; for (let p = e.parentElement; p; p = p.parentElement) { if (/auto|scroll|hidden/.test(getComputedStyle(p).overflowY)) { const c = p.getBoundingClientRect(); if (b.top < c.top - 1 || b.bottom > c.bottom + 1) return false; } } return true; }`;
  const firstScreen = (page = wp) => page.evaluate(SEEN => {
    const seen = eval(SEEN), clean = e => e ? e.textContent.replace(/\s+/g, ' ').trim() : null;
    const line = document.querySelector('[data-mp-run-warnings]'), rowButtons = [...document.querySelectorAll('#sequence [data-mp-warning-go]')], listed = [...document.querySelectorAll('#mp-messages [data-mp-run-warning]')];
    return {line: clean(line), count: clean(line?.querySelector('[data-mp-run-warning-count]')), lineSeen: !!line && seen(line), buttons: [...(line?.querySelectorAll('[data-mp-warning-go]') || [])].map(b => `${b.dataset.mpWarningGo}=${clean(b)}`),
      rows: [...document.querySelectorAll('#sequence .mp-row')].map(clean), rowButtons: rowButtons.map(b => `${b.dataset.mpWarningGo}=${clean(b)}`), rowsSeen: rowButtons.every(seen),
      messages: listed.map(m => `${m.dataset.mpRunWarning}=${clean(m.querySelector('p'))}`), firstMessageSeen: !listed.length || seen(listed[0]), checked: [...document.querySelectorAll('#mp-messages [data-mp-message] > p')].map(clean),
      box: clean(document.querySelector('#mp-messages')), notice: clean(document.querySelector('#file-status')), scrolled: [...document.querySelectorAll('#canvas, main, body, html')].some(e => e.scrollTop > 0)};
  }, SEEN);
  const many = n => `${n} warning${n === 1 ? '' : 's'}`, plural = list => list.map(([name, found]) => `${name} · ${found.length}`);
  // each warning of the run once, with the physics that carry it, as Messages words it; without those the check lists
  const listedOf = (r, run, checked) => { const out = new Map(); for (const [name, list] of byPhysics(r)) for (const d of list) { const key = `${d.code}|${d.path}|${d.message}`; out.has(key) ? out.get(key).names.push(name) : out.set(key, {d, names: [name]}); }
    return [...out.values()].filter(({d}) => !checked.some(t => t.includes(d.message))).map(({d, names}) => `${names.join(' ')}=${names.join(', ')}, ${run}: ${d.message}`); };
  const opened = async (click, page = wp) => { await click(); await page.waitForFunction(() => document.querySelector('#canvas [data-mp-chain-stage] canvas') && document.querySelector('#mp-chain-canvas')?.dataset.field, null, {timeout: 20000}); await page.waitForTimeout(400); return page.evaluate(SEEN => { const seen = eval(SEEN), h = document.querySelector('#canvas [data-mp-chain-warnings]');
    return {tab: [...document.querySelectorAll('.mp-result-tabs button')].find(t => t.getAttribute('aria-selected') === 'true')?.textContent, focused: !!h && document.activeElement === h, seen: !!h && seen(h), warnings: [...document.querySelectorAll('#canvas [data-mp-chain-warning]')].map(p => p.firstChild.textContent.trim())}; }, SEEN); };
  await w.openFile(EXAMPLE);
  const quietRun = await w.run(), quiet = await firstScreen();
  await w.node('physics:dc'); await w.set('#mp-f-physics-dc-prescribed_electric_potential-left', 10); await w.node('mesh'); await w.set('#mp-f-mesh-element_size', 5);
  await wp.waitForFunction(() => !document.querySelector('#run-multiphysics').disabled, null, {timeout: 15000});
  const unrun = await w.text('#mp-messages'), warnedRun = await w.run(), expected = byPhysics(warnedRun.reply), total = ofRun(warnedRun.reply).length;
  await wp.waitForTimeout(300); await wp.screenshot({path: join(out, 'wide-8-warnings-first-screen.png')});
  const onFirst = await firstScreen();
  const onPages = {}; for (const id of ['results:runs', 'results:check']) { await w.tab(id); await wp.waitForTimeout(200); onPages[id] = await w.text('[data-mp-run-warnings]'); }
  // the session, saved with the Coupling check page shown: opened in a new page it draws no picture until a button is pressed
  await wp.evaluate(() => document.querySelector('#save-session').click()); const askedW = await wp.waitForSelector('#save-name-dialog[open] input, #download-again[open]', {timeout: 5000}).catch(() => null);
  const [downloadW] = await Promise.all([wp.waitForEvent('download'), askedW ? askedW.evaluate(e => e.closest('dialog').id).then(id => id === 'save-name-dialog' ? wp.press('#save-name-dialog input', 'Enter') : wp.click('#download-again-confirm')) : Promise.resolve()]);
  const warnedFile = join(out, 'saved-session-warnings.json'); await downloadW.saveAs(warnedFile);
  const last = expected.at(-1), byLine = await opened(() => wp.click(`[data-mp-run-warnings] [data-mp-warning-go="${last[0]}"]`));
  await wp.screenshot({path: join(out, 'wide-8b-warnings-opened.png')});
  const byRow = await opened(() => wp.click(`#sequence [data-mp-warning-go="${expected[0][0]}"]`)), byMessage = await opened(() => wp.click(`#mp-messages [data-mp-run-warning="${last[0]}"] [data-mp-warning-go]`));
  const fresh = await openPage(browser, {width: 1440, height: 900}); await fresh.openFile(warnedFile); await fresh.page.waitForSelector('[data-mp-run-warnings]');
  await fresh.page.waitForFunction(() => !document.querySelector('#run-multiphysics').disabled, null, {timeout: 15000});      // the check of the opened model has answered
  const noPicture = (await fresh.page.$$('#mp-chain-canvas')).length === 0, freshLine = await fresh.text('[data-mp-run-warnings]');
  const byFresh = await opened(() => fresh.page.click(`[data-mp-run-warnings] [data-mp-warning-go="${last[0]}"]`), fresh.page);
  const freshErrors = [...fresh.seen.pageErrors, ...fresh.seen.console]; await fresh.context.close();
  await w.node('mesh'); await w.set('#mp-f-mesh-element_size', 2.5); const edited = await firstScreen();
  await wp.click('nav [data-page=Results]'); await wp.waitForSelector('[data-mp-run-line]'); const lineAfterEdit = await w.text('[data-mp-run-warnings]');
  const lineOf = (run, n, list) => `${run} has ${many(n)} · by physics: ${plural(list).join(' ')} A button opens that physics at its warnings.`;
  check('W15 a run with warnings says so on its first screen', byPhysics(quietRun.reply).length === 0 && ofRun(quietRun.reply).length === 0 && quiet.line === null && quiet.rowButtons.length === 0 && quiet.messages.length === 0 && quiet.box === 'No problems: the model passes the check.' && !/warning/.test(quiet.notice)
    && unrun === 'No problems: the model passes the check.' && expected.length >= 2 && total >= 2 && !onFirst.scrolled
    && onFirst.line === lineOf('Run 2', total, expected) && onFirst.count === many(total) && onFirst.lineSeen && onFirst.buttons.join() === expected.map(([name, list]) => `${name}=${name} · ${list.length}`).join()
    && onFirst.rowButtons.join() === expected.map(([name, list]) => `${name}=${many(list.length)}`).join() && onFirst.rowsSeen && onFirst.rows.filter(r => /warning/.test(r)).length === expected.length
    && onFirst.messages.join('|') === listedOf(warnedRun.reply, 'Run 2', []).join('|') && onFirst.messages.length === total && onFirst.firstMessageSeen && !/No problems/.test(onFirst.box)
    && onFirst.notice.endsWith(` It has ${many(total)} (by physics: ${plural(expected).join(', ')}).`)
    && onPages['results:runs'] === onFirst.line && onPages['results:check'] === onFirst.line
    && byLine.tab === last[0] && byLine.focused && byLine.seen && byLine.warnings.join('|') === last[1].map(d => d.message).join('|')
    && byRow.tab === expected[0][0] && byRow.focused && byRow.seen && byRow.warnings.join('|') === expected[0][1].map(d => d.message).join('|') && byMessage.tab === last[0] && byMessage.focused && byMessage.seen
    && noPicture && freshLine === onFirst.line && byFresh.tab === last[0] && byFresh.focused && byFresh.seen && freshErrors.length === 0
    && edited.messages.length === 0 && edited.rowButtons.length === 0 && edited.rows.every(r => /Out of date/.test(r)) && lineAfterEdit === onFirst.line,
    {quiet: {line: quiet.line, box: quiet.box}, expected: plural(expected), total, line: onFirst.line, lineSeen: onFirst.lineSeen, scrolled: onFirst.scrolled, rows: onFirst.rows, rowsSeen: onFirst.rowsSeen, messages: onFirst.messages.map(m => m.slice(0, 60)), firstMessageSeen: onFirst.firstMessageSeen,
      notice: onFirst.notice, onPages, byLine: {...byLine, warnings: byLine.warnings.length}, byRow: {...byRow, warnings: byRow.warnings.length}, byMessage: {...byMessage, warnings: byMessage.warnings.length}, fresh: {noPicture, ...byFresh, warnings: byFresh.warnings.length, errors: freshErrors.slice(0, 3)}, edited: {messages: edited.messages.length, rows: edited.rows}, lineAfterEdit});
  // a second run: two values of the material outside their usual range. The check lists both; the engine writes the
  // conductivity's into the summary of each physics that reads it
  await w.node('mesh'); await w.set('#mp-f-mesh-element_size', 5); await w.node('material:alloy'); await w.set('#mp-f-materials-alloy-thermal_conductivity', 1e9); await w.set('#mp-f-materials-alloy-youngs_modulus', 2e-7);
  await wp.waitForFunction(() => !document.querySelector('#run-multiphysics').disabled && document.querySelectorAll('#mp-messages [data-mp-message]').length >= 2, null, {timeout: 15000});
  const sharedRun = await w.run(); await wp.waitForTimeout(300);
  const shared = await firstScreen(), parts = byPhysics(sharedRun.reply), distinct = ofRun(sharedRun.reply).length, added = parts.reduce((n, [, list]) => n + list.length, 0), listed = listedOf(sharedRun.reply, 'Run 3', shared.checked);
  const carried = new Map(); for (const [name, list] of parts) for (const d of list) carried.set(`${d.code}|${d.path}`, [...(carried.get(`${d.code}|${d.path}`) || []), name]);
  check('W15 a warning that two physics carry is one warning of the run, and one the check lists is not listed again', shared.checked.length === 2 && shared.checked.every(t => /outside the usual range/.test(t))
    && [...carried.values()].some(names => names.length >= 2) && parts.some(([, list]) => list.length >= 2) && added > distinct && distinct >= 3
    && shared.line === lineOf('Run 3', distinct, parts) && shared.count === many(distinct) && shared.rowButtons.join() === parts.map(([name, list]) => `${name}=${many(list.length)}`).join()
    && shared.messages.join('|') === listed.join('|') && listed.length === distinct - 2 && listed.length >= 1 && shared.messages.every(m => !/outside the usual range/.test(m))
    && shared.notice.endsWith(` It has ${many(distinct)} (by physics: ${plural(parts).join(', ')}).`) && w.seen.pageErrors.length === 0 && w.seen.console.length === 0,
    {checked: shared.checked.map(t => t.slice(0, 50)), parts: plural(parts), distinct, added, line: shared.line, rows: shared.rowButtons, messages: shared.messages.map(m => m.slice(0, 70)), notice: shared.notice.slice(-70), errors: [...w.seen.pageErrors, ...w.seen.console].slice(0, 3)});
  await w.context.close();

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
  await s.node('geometry'); await s.set('#mp-f-geometry-components-bar-features-0-layers-0-thickness', 5); await s.node('mesh'); await s.set('#mp-f-mesh-element_size', 0.28);      // above this page's bound, under the engine's limit
  await page.waitForFunction(() => !document.querySelector('#run-multiphysics').disabled, null, {timeout: 15000});
  const passes = await s.text('#mp-messages');
  const refusedBefore = s.seen.refused; await page.click('#run-multiphysics'); await page.waitForFunction(() => /^Run refused: /.test(document.querySelector('#file-status')?.textContent || ''), null, {timeout: 60000});
  const refusal = await s.text('#file-status'), refusedBox = await s.text('#mp-messages'), refusedMessage = await s.text('#mp-messages [data-mp-run-refused]');
  await page.screenshot({path: join(out, 'wide-9-refused.png')});
  // what the stop kept is still there after the refused run, and is marked: the model is no longer the one it solved
  await page.click('nav [data-page=Results]'); await page.click('#canvas [data-mp-node="results:stopped"]'); await page.waitForSelector('[data-mp-stopped]');
  const keptLine = await s.text('[data-mp-run-line]'), keptRows = await s.text('#sequence');
  check('W9 a model above the page\'s size is refused in words before it is solved', s.seen.refused === refusedBefore + 1 && refusal === `Run refused: This model has 442,368 tetrahedra. Studio's multiphysics page runs a 3D chain of up to ${limit.toLocaleString('en-US')}. Use a larger mesh.element_size, or run it with simcase run.` && !(await page.$('#mp-stop'))
    && keptLine === 'Stopped run · the model changed since this run; this result is unchanged.' && /Out of date/.test(keptRows), {refusal, limit, keptLine, keptRows: keptRows.slice(0, 160)});

  // W16: Messages after the refused run, and after the edit that follows it
  // above the engine's own limit: the engine's words, and this page's bound with them
  await s.node('mesh'); await s.set('#mp-f-mesh-element_size', 0.26); await page.waitForFunction(() => !document.querySelector('#run-multiphysics').disabled, null, {timeout: 15000});
  const passes2 = await s.text('#mp-messages');
  await page.click('#run-multiphysics'); await page.waitForFunction(() => /^Run refused: component bar/.test(document.querySelector('#file-status')?.textContent || ''), null, {timeout: 60000});
  const refusal2 = await s.text('#file-status'), refusedBox2 = await s.text('#mp-messages');
  await page.screenshot({path: join(out, 'wide-9b-refused-engine-limit.png')});
  await s.set('#mp-f-mesh-element_size', 0.5); const afterEdit = await s.text('#mp-messages');
  // a run that cannot start because two others are running (the server's 429, answered here in its place) is no
  // problem of the model: the notice says it, Messages does not keep it
  const BUSY = 'Studio is already running 2 multiphysics models; wait for one to finish.';
  await page.waitForFunction(() => !document.querySelector('#run-multiphysics').disabled, null, {timeout: 15000});
  await page.route('**/api/multiphysics/run', route => route.fulfill({status: 429, contentType: 'application/json', body: JSON.stringify({detail: BUSY})}), {times: 1});
  await page.click('#run-multiphysics'); await page.waitForFunction(() => /^Run refused: Studio is already running/.test(document.querySelector('#file-status')?.textContent || ''), null, {timeout: 15000});
  const busyNotice = await s.text('#file-status'), busyBox = await s.text('#mp-messages');
  check('W16 after a refused run Messages shows the refusal, not that the model has no problems', passes === 'No problems: the model passes the check.' && refusedMessage === refusal && refusedBox === refusal && !/No problems|passes the check/.test(refusedBox)
    && passes2 === 'No problems: the model passes the check.' && refusedBox2 === refusal2 && !/No problems|passes the check/.test(refusedBox2)
    && refusal2 === `Run refused: component bar: 983,040 tetrahedra on the extrude route (3 x footprint triangles x sub-layers); the limit is 600,000. Use a larger mesh.element_size or raise mesh.element_count_limit.${NOTE(limit)}`
    && afterEdit === 'No problems: the model passes the check.' && busyNotice === 'Run refused: ' + BUSY && busyBox === 'No problems: the model passes the check.' && !(await page.$('#mp-messages [data-mp-run-refused]')), {passes, refusedBox, passes2, refusedBox2, afterEdit, busyNotice, busyBox});

  // W18: the warnings of a stopped run. One warning is written into every physics of the stopped reply on its way
  // to the page: a run coarse enough to warn is over before it can be stopped
  let plantedIn = null; const PLANTED = 'a warning written into the stopped reply by the walk';
  const resultRoute = /\/api\/multiphysics\/jobs\/[^/]+\/result$/;
  await page.route(resultRoute, async route => { const response = await route.fetch(); let body = null; try { body = await response.json(); } catch {}
    if (body?.stopped) { plantedIn = Object.keys(body.physics); for (const name of plantedIn) (body.physics[name].summary.diagnostics ||= []).push({code: 'W-PLANTED', severity: 'warning', path: 'physics.' + plantedIn[0], message: PLANTED}); return route.fulfill({response, json: body}); }
    return route.fulfill({response}); });
  await s.node('mesh'); await s.set('#mp-f-mesh-element_size', 0.3); await page.waitForFunction(() => !document.querySelector('#run-multiphysics').disabled, null, {timeout: 15000});
  await page.click('#run-multiphysics'); await page.waitForSelector('#mp-stop', {timeout: 15000});
  await page.waitForFunction(() => /dc · Done/.test(document.querySelector('#sequence')?.textContent || ''), null, {timeout: 180000});
  await page.click('#mp-stop'); await page.waitForSelector('[data-mp-stopped]', {timeout: 180000}); await s.drawn(); await page.unroute(resultRoute);
  const stoppedTab = () => page.$$eval('.mp-result-tabs button', a => a.find(b => b.getAttribute('aria-selected') === 'true')?.textContent);
  const stoppedScreen = await page.evaluate(() => { const clean = e => e ? e.textContent.replace(/\s+/g, ' ').trim() : null, line = document.querySelector('[data-mp-run-warnings]');
    return {line: clean(line), lineButtons: [...(line?.querySelectorAll('[data-mp-warning-go]') || [])].map(b => `${b.dataset.mpWarningGo}${b.hasAttribute('data-stopped') ? '!' : ''}`), rowButtons: [...document.querySelectorAll('#sequence [data-mp-warning-go]')].map(b => `${b.dataset.mpWarningGo}${b.hasAttribute('data-stopped') ? '!' : ''}=${clean(b)}`),
      messages: [...document.querySelectorAll('#mp-messages [data-mp-run-warning]')].map(m => `${m.dataset.mpRunWarning}=${clean(m.querySelector('p'))}|${m.querySelector('[data-mp-warning-go]').hasAttribute('data-stopped')}`), box: clean(document.querySelector('#mp-messages'))}; });
  const goStopped = async click => { await click(); await page.waitForFunction(() => document.querySelector('#canvas [data-mp-chain-stage] canvas'), null, {timeout: 20000}); await page.waitForTimeout(400);
    return page.evaluate(() => { const h = document.querySelector('#canvas [data-mp-chain-warnings]'); return {solved: document.querySelector('[data-mp-chain-solved]')?.value, focused: !!h && document.activeElement === h, warnings: [...document.querySelectorAll('#canvas [data-mp-chain-warning]')].map(q => q.firstChild.textContent.trim())}; }); };
  const inStopped = plantedIn || [], firstStopped = await goStopped(() => page.click(`#sequence [data-mp-warning-go="${inStopped[0]}"]`)), tabAfterRow = await stoppedTab();
  const lastStopped = await goStopped(() => page.click(`[data-mp-run-warnings] [data-mp-warning-go="${inStopped.at(-1)}"]`)), tabAfterLine = await stoppedTab();
  check('W18 a stopped run\'s warnings are on its page, its rows and in Messages, and their buttons stay on the stopped page', inStopped.length >= 1 && inStopped.length < 3
    && stoppedScreen.line === `The stopped run has 1 warning · by physics: ${inStopped.map(n => `${n} · 1`).join(' ')} A button opens that physics at its warnings.` && stoppedScreen.lineButtons.join() === inStopped.map(n => n + '!').join()
    && stoppedScreen.rowButtons.join() === inStopped.map(n => `${n}!=1 warning`).join() && stoppedScreen.messages.join() === `${inStopped.join(' ')}=${inStopped.join(', ')}, the stopped run: ${PLANTED}|true` && !/No problems/.test(stoppedScreen.box)
    && firstStopped.solved === inStopped[0] && firstStopped.focused && firstStopped.warnings.join() === PLANTED && tabAfterRow === 'Stopped run · not complete'
    && lastStopped.solved === inStopped.at(-1) && lastStopped.focused && lastStopped.warnings.join() === PLANTED && tabAfterLine === 'Stopped run · not complete', {inStopped, ...stoppedScreen, firstStopped, tabAfterRow, lastStopped, tabAfterLine});

  // W17: a geometry that is not a stack of layers, on the page
  const cylinder = JSON.parse(await readFile(EXAMPLE, 'utf8')), block = cylinder.geometry.components.bar;
  block.features = [{name: 'cyl', type: 'cylinder', cx: 10, cy: 5, r: 2.5, zmin: 0, zmax: 5, axis: 'z', material: 'alloy'}]; block.background = {material: null};
  cylinder.physics.dc.prescribed_electric_potential = {z0: '0.1 V', z1: '0 V'}; cylinder.physics.heat.prescribed_temperature = {z0: '300 K', z1: '300 K'}; cylinder.physics.structure.supports = {z0: 'roller', z1: 'roller'};
  const cylinderFile = join(out, 'cylinder-chain.json'); await writeFile(cylinderFile, JSON.stringify(cylinder, null, 1));
  const g = await openPage(browser, {width: 1440, height: 900}), gp = g.page; await g.openFile(cylinderFile);
  const picture = await gp.$eval('[data-geometry-3d]', e => ({boxOnly: e.hasAttribute('data-geometry-box-only'), label: e.getAttribute('aria-label'), names: e.querySelectorAll('[data-boundary]').length, picks: e.querySelectorAll('[data-mp-pick]').length,
    dashed: [...e.querySelectorAll('polygon')].every(q => q.getAttribute('stroke-dasharray') === '5 4'), polygons: e.querySelectorAll('polygon').length, note: e.querySelector('[data-geometry-box-note]')?.textContent, title: e.querySelector('text')?.textContent}));
  await gp.screenshot({path: join(out, 'wide-10-domain-box.png')});
  const notes = {}; for (const name of ['dc', 'heat', 'structure']) { await g.node('physics:' + name); await gp.waitForTimeout(250);
    notes[name] = await gp.evaluate(() => { const all = [...document.querySelectorAll('#inspector [data-mp-chain-box-note]')], n = all[0]; return {count: all.length, text: n?.textContent, under: n?.previousElementSibling?.textContent, before: n?.nextElementSibling?.matches('[data-mp-chain-boundary]'), sides: [...document.querySelectorAll('#inspector [data-mp-chain-boundary]')].map(f => f.dataset.mpChainBoundary).join()}; }); }
  const passesCheck = await g.text('#mp-messages'), canRun = await gp.$eval('#run-multiphysics', b => !b.disabled);
  // the same shape with a mesh above the engine's limit: the check refuses it, and the page's bound is said with it
  await g.node('mesh'); await g.set('#mp-f-mesh-element_size', 0.05); await gp.waitForFunction(() => document.querySelector('#mp-messages [data-mp-message]'), null, {timeout: 20000});
  const tooFine = await g.text('#mp-messages [data-mp-message] > p'), blocked = await gp.$eval('#run-multiphysics', b => b.disabled);
  const BOX = 'This geometry is not a stack of layers. The boundaries listed are the six sides of its domain box and the names written in the file; the shape may not have every side of the box. The check refuses a boundary the mesh does not have.';
  check('W17 a geometry that is not a stack of layers is drawn as its domain box and said to be one', picture.boxOnly && picture.names === 0 && picture.picks === 0 && picture.dashed && picture.polygons === 3
    && picture.note === 'The domain box, not the shape: the feature of the file is kept as written and not drawn here.' && picture.title.startsWith('Domain box 20 × 10 × 5 mm') && /the domain box of a 3D body; its shape is not drawn$/.test(picture.label)
    && Object.entries(notes).every(([name, n]) => n.count === 1 && n.text === BOX && n.under === (name === 'structure' ? 'Supports' : 'Boundaries') && n.before && n.sides === 'x0,x1,y0,y1,z0,z1')
    && passesCheck === 'No problems: the model passes the check.' && canRun
    && /^component 'bar': about \d+ tetrahedra from the element sizes .*the limit is 600000 \(mesh\.element_count_limit\)/.test(tooFine) && tooFine.endsWith(NOTE(limit).trim()) && blocked
    && g.seen.pageErrors.length === 0 && g.seen.console.length === 0, {picture, notes: Object.fromEntries(Object.entries(notes).map(([k, n]) => [k, {...n, text: (n.text || '').slice(0, 40)}])), passesCheck, canRun, tooFine: tooFine.slice(0, 80) + ' … ' + tooFine.slice(-90), blocked, errors: [...g.seen.pageErrors, ...g.seen.console].slice(0, 3)});
  await g.context.close();

  const csp = await page.evaluate(() => window.__csp), other = s.seen.console.filter(t => !/status of 4(00|29)/.test(t));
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
