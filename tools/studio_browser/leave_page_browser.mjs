// Real-browser check of leaving a page of Studio's workspace for another model: nothing is lost or changed unseen.
// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//
// It needs Playwright with a Chromium it can launch (tools/studio_browser/package-lock.json). From the repository
// root, with a Studio server running:
//   python -m simcase.studio --no-browser --port 8769 &
//   node tools/studio_browser/leave_page_browser.mjs http://127.0.0.1:8769 out-dir
// Checks:
//  R   2D physics, plates and shells, 2D magnetics, particles and rays: with a document run, a multiphysics file is
//      opened; the Library's card says "Return to" and shows the document with its run.
//  G   a 3D run that is going is not ended by opening a multiphysics file, another 3D file or a card: the page says to
//      wait, the run comes in, and the words go.
//  T   the same for particles and rays, whose card and Library lead back while the run goes on.
//  S   a server that has stopped answering holds nobody: after a while the page says so and another model opens, from the
//      3D page, there also after a Cancel without an answer, and from particles and rays.
//  L   a server that takes longer for each answer than a question is waited for: the result still comes, on the 3D page and
//      from particles and rays.
//  H   a heat plate's run that is going when another model is opened: the page says that its result is discarded.
//  W   a reload while a 3D run is going asks first, and no other reload does.
//  A   the reason of an accepted ply thickness goes with the ply when plies are moved or removed.
//  B   a 3D model opened from a file has a way back in the Library.
//  U   an edited optical model is not changed by Undo (the button, Ctrl+Z) while 2D physics is shown.
//  Q   the card "Return to Optical waveguide" leaves the modes to find, the group index, the index searched near and the
//      open boundary as they were when another page was shown; from the optical model's own Library it sets them back, and the card says so.
//  E   on the 3D page, what an entry was refused for goes once another entry is taken.
//  J   an optical project opened from the 3D page leaves no 3D Run button.
//  N   a 2D run that ends after its page was left is not announced on the other model's page, and is there on return.
// It writes report.json to out-dir and exits non-zero if a check fails.
import {createRequire} from 'node:module';
import {mkdir, readFile, writeFile} from 'node:fs/promises';
import {dirname, join} from 'node:path';
import {fileURLToPath} from 'node:url';

const require = createRequire(import.meta.url);
const {chromium} = require('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8769', out = process.argv[3] || 'leave-page-browser';
const root = join(dirname(fileURLToPath(import.meta.url)), '..', '..');
const example = async name => JSON.parse(await readFile(join(root, 'examples', 'simcase', name + '.json'), 'utf8'));
await mkdir(out, {recursive: true});
const report = {base, checks: {}};
let failed = false;
const record = (name, ok, detail) => {
  report.checks[name] = {ok, ...detail}; if (!ok) failed = true;
  console.log(`${ok ? 'PASS' : 'FAIL'} ${name}${ok ? '' : ' ' + JSON.stringify(detail)}`);
};
const TREE = {'3D model': 'm3-node', '2D physics': 'p2d-select', shells: 'shell-select', '2D magnetics': 'mag-select', tracing: 'trace-select', multiphysics: 'mp-node', optical: 'node'};
const browser = await chromium.launch();
const wall = await example('layered_wall');
const optical = JSON.parse(await readFile(join(root, 'tests', 'simcase', 'studio_session_fixtures', 'inputs-v7-optical.json'), 'utf8'));

async function start() {
  const page = await browser.newPage({viewport: {width: 1440, height: 900}}), errors = [];
  page.on('pageerror', e => errors.push(String(e)));
  await page.goto(base + '/workspace'); await page.waitForSelector('[data-template="physics2d"]');
  let n = 0;
  return {page, errors,
    shown: () => page.evaluate(tree => Object.keys(tree).filter(k => document.querySelector(`#tree [data-${tree[k]}]`)).join(), TREE),
    status: () => page.textContent('#file-status'),
    /** Opens a document as a file, answering the questions; `wait` is what the messages then say (its name). */
    async open(doc, wait) {
      const file = `file-${++n}.json`;
      await page.setInputFiles('#session-file', {name: file, mimeType: 'application/json', buffer: Buffer.from(JSON.stringify(doc))});
      await page.waitForFunction(text => {
        for (const id of ['leave-go', 'confirm-load']) { const b = document.getElementById(id); if (b?.offsetParent) { b.click(); return false; } }
        return document.querySelector('#file-status').textContent.includes(text);
      }, wait ?? file, {timeout: 20000});
      await page.waitForTimeout(150);
    },
    library: async () => { await page.click('.page-tabs [data-page="Applications"]'); await page.waitForSelector('[data-template="physics2d"]'); },
  };
}
const attempt = async (name, body) => {
  const s = await start(), detail = {};
  let ok = false;
  try { ok = await body(s, detail); } catch (e) { detail.error = String(e).slice(0, 300); detail.said = await s.status(); }
  record(name, ok && s.errors.length === 0, {...detail, errors: s.errors});
  await s.page.close();
};

for (const [name, file, card, run] of [['2D physics', 'flow_channel_post', 'physics2d', '[data-p2d-run]'], ['shells', 'plate_mindlin_square', 'plates-shells', '[data-shell-run]'],
  ['2D magnetics', 'transient_eddy_busbar_pair', 'transient-magnetics', '[data-mag-run]'], ['tracing', 'tracing_proton_cyclotron', 'tracing', '[data-trace-run]']])
  await attempt(`R ${name}`, async (s, d) => {
    const doc = {...await example(file), name: 'my edited one'};
    await s.open(doc); await s.page.click(run + ':not([disabled])');
    await s.library(); await s.page.waitForFunction(c => /\(1 run\)/.test(document.querySelector(`[data-template="${c}"]`).textContent) || !document.querySelector('.page-tabs'), card, {timeout: 60000})
      .catch(() => {});
    await s.open(wall); d.other = await s.shown();
    await s.library(); d.card = await s.page.textContent(`[data-template="${card}"] .card-action`);
    await s.page.click(`[data-template="${card}"]`); await s.page.waitForTimeout(400);
    d.back = await s.shown(); d.named = (await s.page.textContent('body')).includes('my edited one');
    return d.other === 'multiphysics' && /^Return to .*\(1 run\)$/.test(d.card) && d.back === name && d.named;
  });

const bar = await example('plasticity_bar_cycle');
await attempt('G', async (s, d) => {
  await s.open(bar); await s.page.click('#m3-run:not([disabled])');
  await s.open(wall, 'Wait for the 3D run to finish'); d.kept = await s.shown();
  await s.library(); await s.page.click('[data-template="physics2d"]'); d.card = await s.status(); d.still = await s.shown();
  await s.page.click('#file-status [data-held-return]'); d.cancel = await s.page.isVisible('#m3-run-cancel');
  await s.open({...bar, name: 'another part'}, 'Wait for the 3D run to finish'); d.first = !(await s.page.textContent('body')).includes('another part');
  await s.page.waitForSelector('[data-m3-node="run:1"]', {timeout: 90000}); d.after = await s.status();
  return d.kept === '3D model' && d.still === '3D model' && d.card.includes('Wait for the 3D run to finish') && d.first && d.cancel && d.after === '';
});
const proton = await example('tracing_proton_cyclotron');
await attempt('T', async (s, d) => {
  let hold = true;                                                         // the run is kept going until the page was tried
  await s.page.route(/\/api\/tracing\/runs\/[^/]+$/, async r => hold ? r.fulfill({status: 200, contentType: 'application/json', body: '{"status":"running"}'}) : r.continue());
  await s.open(proton); await s.page.click('[data-trace-run]:not([disabled])'); await s.page.waitForSelector('[data-trace-cancel]'); await s.page.waitForTimeout(400);
  const wait = 'Wait for the run of Particles and rays to finish';
  await s.open(wall, wait); d.file = await s.shown();
  await s.page.setInputFiles('[data-trace-file]', {name: 'b.json', mimeType: 'application/json', buffer: Buffer.from(JSON.stringify({...proton, name: 'another tracing'}))}); await s.page.waitForTimeout(400);
  d.own = !(await s.page.textContent('body')).includes('another tracing');
  await s.library(); await s.page.click('[data-template="physics2d"]'); await s.page.waitForTimeout(200); d.card = await s.shown();
  await s.library(); await s.page.click('[data-template="tracing"]'); await s.page.waitForTimeout(200); d.going = await s.page.isVisible('[data-trace-cancel]'); d.held = await s.status();
  hold = false; await s.page.waitForSelector('[data-trace-arrivals]', {timeout: 60000}); await s.page.waitForTimeout(200); d.after = await s.status();
  await s.open(wall); d.then = await s.shown();
  return d.file === 'tracing' && d.own && d.card === 'tracing' && d.going && !d.after.includes(wait) && d.then === 'multiphysics';
});
for (const [name, cancel] of [['S 3D', false], ['S 3D after Cancel', true]]) await attempt(name, async (s, d) => {
  await s.open(bar); await s.page.route(/\/api\/model3d\/runs\//, () => {}); await s.page.click('#m3-run:not([disabled])'); await s.page.waitForSelector('#m3-run-cancel');
  await s.open(wall, 'Wait for the 3D run to finish'); const since = Date.now(); if (cancel) await s.page.click('#m3-run-cancel');
  await s.page.waitForFunction(() => /The Studio server has not answered/.test(document.body.innerText), null, {timeout: 40000}); d.seconds = Math.round((Date.now() - since) / 1000);
  d.said = await s.status(); await s.open(wall); d.then = await s.shown();
  return d.then === 'multiphysics' && !d.said.includes('Wait for') && d.seconds <= (cancel ? 8 : 25);
});
await attempt('S tracing', async (s, d) => {
  await s.page.route(/\/api\/tracing\/runs\//, () => {}); await s.open(proton); await s.page.click('[data-trace-run]:not([disabled])'); await s.page.waitForTimeout(600);
  await s.open(wall, 'Wait for the run'); await s.page.waitForFunction(() => /The Studio server has not answered/.test(document.querySelector('#file-status').textContent), null, {timeout: 40000});
  await s.open(wall); d.then = await s.shown(); return d.then === 'multiphysics';
});
// every answer about a run takes 6.5 s, longer than a question is waited for before it counts as unanswered
const late = (s, path) => s.page.route(path, async r => { await new Promise(ok => setTimeout(ok, 6500)); await r.continue().catch(() => {}); });
await attempt('L 3D', async (s, d) => {
  await s.open(bar); await late(s, /\/api\/model3d\/runs\/[^/]+$/); await s.page.click('#m3-run:not([disabled])');
  await s.page.waitForSelector('[data-m3-node="run:1"]', {timeout: 45000}); d.said = await s.page.innerText('body'); return !/has not answered/.test(d.said);
});
await attempt('L tracing', async (s, d) => {
  await s.open(proton); await late(s, /\/api\/tracing\/runs\/[^/]+$/); await s.page.click('[data-trace-run]:not([disabled])');
  await s.page.waitForSelector('[data-trace-arrivals]', {timeout: 45000}); d.said = await s.status(); return !/has not answered/.test(d.said);
});
await attempt('H', async (s, d) => {
  await s.page.click('[data-template="heat"]'); await s.page.waitForTimeout(300); await s.page.route(/\/api\/jobs\//, () => {});
  await s.page.click('#run-heat:not([disabled])'); await s.page.waitForFunction(() => /Solving heat/.test(document.querySelector('#file-status').textContent)); await s.page.waitForTimeout(900);
  await s.open(optical); d.said = await s.status(); return /The heat run that was going .* its result is discarded/.test(d.said);
});
await attempt('W', async (s, d) => {
  const asked = []; s.page.on('dialog', x => { asked.push(x.type()); x.accept(); });
  await s.open(bar); await s.page.reload(); d.idle = asked.length; await s.page.waitForSelector('[data-template="physics2d"]');
  await s.open(bar); await s.page.route(/\/api\/model3d\/runs\//, () => {}); await s.page.click('#m3-run:not([disabled])'); await s.page.waitForSelector('#m3-run-cancel');
  await s.page.reload(); d.asked = asked; return d.idle === 0 && asked.join() === 'beforeunload';
});
await attempt('A', async (s, d) => {
  const ply = await example('plate_angle_ply_clamped'), entry = Object.values(ply.physics)[0], [first] = entry.layers; let sent = null;
  entry.layers = [{...first, thickness: {value: first.thickness, accept: {'W-MAGNITUDE': 'measured'}}}, first];
  s.page.on('request', r => { if (/\/api\/shell\/check$/.test(r.url())) sent = r.postDataJSON().doc; });
  const reasons = async () => { await s.page.waitForTimeout(400); return Object.values(sent.physics)[0].layers.map(l => !!l.thickness.accept).join(); };
  await s.open(ply); d.opened = await reasons();
  await s.page.evaluate(() => { for (const b of document.querySelectorAll('#tree [data-shell-select]')) { b.click(); if (document.querySelector('[data-shell-ply-down]')) break; } });
  await s.page.click('[data-shell-ply-down="0"]'); d.moved = await reasons();
  await s.page.click('[data-shell-ply-remove="0"]'); d.left = await reasons();
  return d.opened === 'true,false' && d.moved === 'false,true' && d.left === 'true';
});
await attempt('B', async (s, d) => {
  await s.open({...bar, name: 'part from a file'}); await s.open(await example('flow_channel_post')); await s.library();
  d.way = await s.page.textContent('[data-m3-return]').catch(() => null);
  await s.page.click('[data-m3-return]'); await s.page.waitForTimeout(300); d.back = await s.shown();
  return d.back === '3D model' && (await s.page.textContent('body')).includes('part from a file');
});
await attempt('U', async (s, d) => {
  const size = () => s.page.inputValue('#core-mesh-number');
  await s.open(optical); await s.page.click('#tree [data-node="Mesh"]'); await s.page.fill('#core-mesh-number', '33'); await s.page.press('#core-mesh-number', 'Tab');
  await s.page.waitForTimeout(200); d.before = await s.page.isDisabled('#undo-edit');
  await s.page.click('.page-tabs [data-page="Applications"]'); await s.page.click('[data-template="physics2d"]'); await s.page.waitForSelector('[data-p2d-select]');
  d.off = await s.page.isDisabled('#undo-edit'); await s.page.evaluate(() => document.activeElement?.blur()); await s.page.keyboard.press('Control+z');
  await s.library(); await s.page.click('[data-template="optical"]'); await s.page.waitForSelector('#tree [data-node="Mesh"]'); await s.page.click('#tree [data-node="Mesh"]');
  d.size = await size(); d.on = await s.page.isDisabled('#undo-edit');
  return d.before === false && d.off === true && d.size === '33' && d.on === false;
});
await attempt('Q', async (s, d) => {
  const near = {...optical, version: 10, model: {...optical.model, modeCount: 4, groupIndex: true, searchTarget: 2.2}};
  const open = {...optical, version: 9, model: {...optical.model, modeCount: 3, openBoundary: {edges: {left: 'open', right: 'open', bottom: 'open', top: 'closed'}, target: 2.3}}};
  const read = () => s.page.evaluate(() => { document.querySelector('#tree [data-node="Optical modes"]').click(); const q = i => document.querySelector(i);
    return [q('#mode-count-number').value, q('#group-index-check').checked, q('#closed-search-nearest')?.checked, q('#closed-target-number')?.value, q('input[name="outer-boundary"][value="open"]').checked].join(); });
  for (const [name, doc] of [['near', near], ['open', open]]) {
    await s.open(doc); const was = await read(); d[name] = [was];
    for (const other of ['physics2d', 'plates-shells']) {
      await s.library(); await s.page.click(`[data-template="${other}"]`); await s.page.waitForTimeout(500); await s.library();
      d.card = await s.page.textContent('[data-template="optical"] .card-action'); await s.page.click('[data-template="optical"]'); await s.page.waitForTimeout(200); d[name].push(await read());
    }
  }
  // from the optical model's own Library the card sets them back; it and the message say so
  await s.library(); d.own = await s.page.textContent('[data-template="optical"] .card-action'); await s.page.click('[data-template="optical"]'); await s.page.waitForTimeout(200); d.over = await s.status(); d.fresh = await read();
  await s.page.click('#undo-edit'); await s.page.waitForTimeout(200); d.undone = await read();
  await s.open(optical); await s.library(); d.plain = await s.page.textContent('[data-template="optical"] .card-action');
  return /^Return to Optical waveguide/.test(d.card) && [d.near, d.open].every(all => all.every(x => x === all[0])) && d.near[0] === '4,true,true,2.200,false' && d.open[0].startsWith('3,false') && d.open[0].endsWith('true')
    && d.own === 'Open Optical waveguide with default study settings' && d.plain === 'Return to Optical waveguide' && /study settings are back at their defaults; Undo restores them/.test(d.over) && d.fresh.startsWith('2,false,false') && d.undone === d.open[0];
});
await attempt('E', async (s, d) => {
  await s.open(await example('contact_sphere_on_block'));
  const says = () => s.page.$$eval('.mp-message', all => all.map(x => x.innerText).join(' | '));
  d.before = await says(); await s.page.click('#tree [data-m3-node="solid"]');
  await s.page.fill('[data-m3-nl-prescribed] [name="name"]', ''); await s.page.press('[data-m3-nl-prescribed] [name="name"]', 'Enter'); await s.page.waitForTimeout(600); d.refused = await says();
  await s.page.click('#tree [data-m3-node="solid:material"]'); const young = s.page.locator('#inspector input[data-m3-heat]').first();
  await young.fill('2 GPa'); await young.press('Tab'); await s.page.waitForTimeout(700); d.taken = await says();
  return d.refused !== d.before && d.taken === d.before;
});
await attempt('J', async (s, d) => {
  await s.open(optical); await s.page.evaluate(() => document.querySelector('#save-session').click()); await s.page.waitForSelector('#save-name-dialog[open] input');
  const [download] = await Promise.all([s.page.waitForEvent('download'), s.page.press('#save-name-dialog input', 'Enter')]);
  const project = JSON.parse(await readFile(await download.path(), 'utf8'));
  await s.open(bar); await s.open(project); d.shown = await s.shown(); d.run = await s.page.isVisible('#run-model3d');
  return d.shown === 'optical' && !d.run;
});
await attempt('N', async (s, d) => {
  await s.open(await example('transient_eddy_busbar_pair')); await s.page.click('[data-mag-run]:not([disabled])'); await s.page.waitForTimeout(150);
  await s.open(wall); d.said = [];
  for (let i = 0; i < 120; i++) {
    await s.page.waitForTimeout(250); const said = await s.status(); if (!d.said.includes(said)) d.said.push(said);
    if (i % 8 === 7) { await s.library(); const text = await s.page.textContent('[data-template="transient-magnetics"] .card-action'); if (/1 run/.test(text)) break; }
  }
  await s.page.click('[data-template="transient-magnetics"]'); await s.page.waitForTimeout(400); d.back = (await s.page.textContent('body')).includes('Run 1 complete');
  return d.back && !d.said.some(t => /Run 1 complete/.test(t));
});
await browser.close();
await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 1));
process.exit(failed ? 1 : 0);
