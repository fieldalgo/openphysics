// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Studio 3D view backlog P1–P3 (agent round 3D-5) in a real browser, against a local Studio on this branch:
//   node tools/studio_browser/model3d_p_browser.mjs http://127.0.0.1:8765 out-dir [P1,P2,P3]
// Pre-registered checks (accepted by the coordinator before implementation); each check's own comment
// below states what it requires. It writes report.json to out-dir and exits non-zero if a check fails.
import {createRequire} from 'node:module';
import {mkdir, readFile, writeFile} from 'node:fs/promises';
import {dirname, join} from 'node:path';
import {fileURLToPath, pathToFileURL} from 'node:url';

const require = createRequire(import.meta.url);
const {chromium} = require('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8765';
const out = process.argv[3] || 'model3d-p-browser';
const ROOT = join(dirname(fileURLToPath(import.meta.url)), '..', '..');
const STATIC = join(ROOT, 'packages/simcase/src/simcase/studio/static');
await mkdir(out, {recursive: true});
const M = await import(pathToFileURL(join(STATIC, 'workspace-model3d.mjs')).href);
const origin = new URL(base).origin;
const report = {base, checks: {}};
let failed = false;
const record = (name, ok, detail) => { report.checks[name] = {ok, ...detail}; if (!ok) failed = true; console.log(`${ok ? 'PASS' : 'FAIL'} ${name}`); };

async function open(browser, viewport = {width: 1440, height: 900}) {
  const ctx = await browser.newContext({viewport, acceptDownloads: true});
  const page = await ctx.newPage();
  const seen = {pageErrors: [], foreign: []};
  page.on('pageerror', e => seen.pageErrors.push(String(e)));
  page.on('request', r => { if (/^(https?|wss?):/.test(r.url()) && new URL(r.url()).origin !== origin) seen.foreign.push(r.url()); });
  await page.goto(base + '/workspace');
  return {page, seen, ctx};
}
const checked = page => page.waitForFunction(() => { const box = document.getElementById('mp-messages');
  return box && !box.hidden && box.dataset.m3State === 'checked' && document.querySelector('#m3-faces li'); }, null, {timeout: 30000});
const settled = page => page.waitForFunction(() => document.getElementById('mp-messages')?.dataset.m3State === 'checked', null, {timeout: 30000})
  .then(() => page.waitForTimeout(200));
async function card(page, id) {
  await page.waitForSelector(`[data-model3d-card="${id}"]`);
  await page.click(`[data-model3d-card="${id}"]`); await checked(page);
}
async function setField(page, key, value) {
  const sel = `[data-m3-field="${key}"]`;
  await page.fill(sel, value); await page.press(sel, 'Enter'); await settled(page);
}
async function setParam(page, name, value) {
  await page.click('#tree [data-m3-node="parameters"]');
  await page.fill(`[data-m3-param="${name}"]`, value); await page.press(`[data-m3-param="${name}"]`, 'Enter');
  await page.waitForTimeout(200); await checked(page);
}
// Run, and wait for "Run n complete" in Messages and the result view; the run's id from /api/model3d/run
async function run(page, n) {
  const id = page.waitForResponse(r => r.url().endsWith('/api/model3d/run') && r.request().method() === 'POST').then(r => r.json()).then(j => j.run);
  await page.click('#m3-run');
  await page.waitForFunction(n => (document.getElementById('mp-messages')?.textContent || '').includes(`Run ${n} complete`)
    && document.getElementById('m3-result-canvas'), n, {timeout: 240000});
  return id;
}
const heading = page => page.$eval('.dock-title>span', e => e.textContent);
const get = (page, url) => page.evaluate(async u => (await fetch(u)).json(), url);

const only = process.argv[4] ? new Set(process.argv[4].split(',')) : null;
const want = name => !only || only.has(name);
const browser = await chromium.launch();
try {
  // P1: card 1 at t_ox 5 µm: choosing "oxide (stack) · 500–505 µm" in #m3-section-layer sets #m3-section-axis to z
  // and #m3-section-at to 502.5 and applies the section (its /api/model3d/section request has axis z, at 502.5);
  // the choice is view state: Undo then takes back t_ox (no Undo step of its own); and the P10 rows below: 6/6.
  if (want('P1')) {
    const {page, seen, ctx} = await open(browser);
    await card(page, 'layer-stack-3d'); await setParam(page, 't_ox', '5 um');
    const sent = page.waitForRequest(r => r.url().endsWith('/api/model3d/section') && r.method() === 'POST', {timeout: 30000}).then(r => r.postDataJSON()).catch(() => null);
    const options = await page.evaluate(() => [...document.querySelectorAll('#m3-section-layer option')].map(o => [o.textContent, o.value]));
    const chosen = options.find(o => o[0] === 'oxide (stack) · 500–505 µm');
    if (chosen) await page.selectOption('#m3-section-layer', chosen[1]);
    const body = chosen ? await sent : null; await page.waitForTimeout(300);
    const shown = await page.evaluate(() => ({axis: document.getElementById('m3-section-axis')?.value ?? null, at: document.getElementById('m3-section-at')?.value ?? null}));
    await page.click('#undo-edit'); await page.waitForTimeout(300); await settled(page);
    await page.click('#tree [data-m3-node="parameters"]'); await page.waitForTimeout(200);
    const tox = await page.evaluate(() => document.querySelector('[data-m3-param="t_ox"]')?.value ?? null);
    const rows = [!!chosen && chosen[1] === '502.5', shown.axis === 'z' && shown.at === '502.5' && body?.axis === 'z' && body?.at === 502.5, tox === '10 um'];
    await ctx.close();
    // P10: card 1 with the domain's zmax at 550 µm: the select offers the top layer clipped, "top (stack) · 510–550
    // µm" at 530; choosing it draws z = 530. Then z = 560 typed and Apply: Messages carries the server's sentence,
    // the box returns to 530 and the drawn view is unchanged. With zmax "t_missing" (the geometry refused) the
    // select's one option reads "No layers to offer: the geometry is refused (see Messages)"
    const ten = await open(browser);
    const p = ten.page;
    const pixels = () => p.evaluate(() => { const c = document.getElementById('m3-canvas'), q = document.createElement('canvas'); q.width = c.width; q.height = c.height;
      const g = q.getContext('2d'); g.drawImage(c, 0, 0); const d = g.getImageData(0, 0, q.width, q.height).data; let h = 0;
      for (let i = 0; i < d.length; i += 4) h = (h * 31 + d[i] + 7 * d[i + 1] + 13 * d[i + 2]) % 1000000007; return h; });
    await card(p, 'layer-stack-3d');
    await p.click('#tree [data-m3-node="domain"]'); await p.waitForTimeout(200);
    await p.fill('[data-m3-field="domain.zmax"]', '550'); await p.press('[data-m3-field="domain.zmax"]', 'Enter'); await settled(p);
    const clipped = await p.evaluate(() => [...document.querySelectorAll('#m3-section-layer option')].map(o => [o.textContent, o.value]));
    const top = clipped.find(o => o[0] === 'top (stack) · 510–550 µm');
    if (top) { await p.selectOption('#m3-section-layer', top[1]); await p.waitForTimeout(500); }
    const drawn = await pixels(), boxBefore = await p.$eval('#m3-section-at', e => e.value);
    await p.fill('#m3-section-at', '560'); await p.click('#m3-section-go'); await p.waitForTimeout(600);
    const after = {box: await p.$eval('#m3-section-at', e => e.value), pixels: await pixels(),
      messages: await p.evaluate(() => document.getElementById('mp-messages')?.textContent || '')};
    const sentence = "section z = 560 um is outside the domain of 'stack3d' (0 to 550 um)";
    await p.click('#tree [data-m3-node="domain"]'); await p.waitForTimeout(200);
    await p.fill('[data-m3-field="domain.zmax"]', 't_missing'); await p.press('[data-m3-field="domain.zmax"]', 'Enter');
    await p.waitForFunction(() => document.getElementById('mp-messages')?.dataset.m3State === 'checked', null, {timeout: 30000}); await p.waitForTimeout(300);
    const refusedText = await p.evaluate(() => { const s = document.getElementById('m3-section-layer'); return s ? {disabled: s.disabled, options: [...s.options].map(o => o.textContent)} : null; });
    await ten.ctx.close();
    rows.push(!!top && top[1] === '530' && !clipped.some(o => /510–610/.test(o[0])) && boxBefore === '530',
      after.messages.includes(sentence) && after.box === '530' && after.pixels === drawn,
      !!refusedText && refusedText.disabled && refusedText.options.length === 1 && refusedText.options[0] === 'No layers to offer: the geometry is refused (see Messages)');
    record('P1', rows.every(Boolean) && !seen.pageErrors.length && !ten.seen.pageErrors.length, {passed: rows.filter(Boolean).length, of: rows.length, options, shown,
      body: body && {axis: body.axis, at: body.at}, tox, clipped, boxBefore, after: {...after, messages: after.messages.slice(0, 300)}, refusedText});
  }
  // P2: in each 3D view (geometry #m3-canvas, mesh #m3-mesh-canvas, result #m3-result-canvas, Compare
  // #m3-compare-canvas) a .m3-triad sits in the canvas's container with pointer-events none, and the point at its
  // centre is the canvas; in the geometry view, after key 5 (+z) the x line ends right of centre and the y line
  // above it, and after key 1 (+x) the x line is a dot (under 1 px); in the geometry lab the triad lies inside the
  // canvas, 8 px from its left and bottom edges, over the canvas itself: 5/5.
  if (want('P2')) {
    const {page, seen, ctx} = await open(browser);
    const triad = id => page.evaluate(id => { const c = document.getElementById(id), t = c?.parentElement?.querySelector('.m3-triad');
      if (!c || !t) return {present: false};
      t.scrollIntoView({block: 'center'});
      const b = t.getBoundingClientRect(), hit = document.elementFromPoint(b.left + b.width / 2, b.top + b.height / 2);
      const line = a => { const l = t.querySelector(`line[data-axis="${a}"]`); return ['x1', 'y1', 'x2', 'y2'].map(k => Number(l.getAttribute(k))); };
      const cb = c.getBoundingClientRect();
      return {present: true, pointer: getComputedStyle(t).pointerEvents, hidden: t.getAttribute('aria-hidden'), throughToCanvas: hit === c, x: line('x'), y: line('y'),
        hit: hit ? `${hit.tagName}#${hit.id}.${hit.className?.baseVal ?? hit.className}` : null, triadBox: [b.left, b.top, b.width, b.height].map(Math.round),
        canvasBox: [cb.left, cb.top, cb.width, cb.height].map(Math.round), parent: `${t.parentElement.tagName}#${t.parentElement.id}.${t.parentElement.className}`}; }, id);
    const ok = t => t.present && t.pointer === 'none' && t.hidden === 'true' && t.throughToCanvas && t.triadBox[2] === 56 && t.triadBox[3] === 56;
    await card(page, 'layer-stack-3d');
    await page.focus('#m3-canvas'); await page.keyboard.press('5'); await page.waitForTimeout(150);
    const plusZ = await triad('m3-canvas');
    await page.keyboard.press('1'); await page.waitForTimeout(150);
    const plusX = await triad('m3-canvas');
    const geometry = ok(plusZ) && plusZ.x[2] > plusZ.x[0] + 5 && Math.abs(plusZ.x[3] - plusZ.x[1]) < 1 && plusZ.y[3] < plusZ.y[1] - 5
      && plusX.present && Math.hypot(plusX.x[2] - plusX.x[0], plusX.x[3] - plusX.x[1]) < 1;
    await page.click('#m3-mesh');
    await page.waitForFunction(() => /Meshed Component 1/.test(document.getElementById('mp-messages')?.textContent || ''), null, {timeout: 120000});
    await page.click('[data-m3-pane="mesh"]'); await page.waitForTimeout(300);
    const meshT = await triad('m3-mesh-canvas');
    await run(page, 1); await page.waitForTimeout(300);
    const result = await triad('m3-result-canvas');
    await page.click('#tree [data-m3-node="heat:fixed:z0"]'); await page.fill('[data-m3-heat="fixed"][data-m3-key="z0"]', '310');
    await page.press('[data-m3-heat="fixed"][data-m3-key="z0"]', 'Enter'); await settled(page);
    await run(page, 2);
    await page.click('[data-page="Compare"]'); await page.waitForSelector('#m3-compare-canvas', {timeout: 30000}).catch(() => {}); await page.waitForTimeout(500);
    const compare = await triad('m3-compare-canvas');
    await ctx.close();
    // P11: the geometry lab's 3D view (#canvas3d, whose container #view3d also holds the toolbar, the Names and
    // the Mesh sections): the triad's box lies inside the canvas's box, 8 px from its left and bottom edges, and
    // the element under its centre is the canvas, not a control (it was BUTTON#mesh-start)
    const lab = await ctx.browser().newContext({viewport: {width: 1440, height: 900}});
    const lp = await lab.newPage(); const labErrors = []; lp.on('pageerror', e => labErrors.push(String(e)));
    await lp.goto(base + '/geometry-lab'); await lp.selectOption('#starter', 'model3d_via_stack');
    await lp.waitForFunction(() => /^Shown /.test(document.querySelector('#status').textContent), null, {timeout: 30000});
    const labT = await lp.evaluate(() => { const c = document.getElementById('canvas3d'), t = c.parentElement.querySelector('.m3-triad');
      if (!t) return {present: false};
      t.scrollIntoView({block: 'center'});
      const b = t.getBoundingClientRect(), cb = c.getBoundingClientRect(), hit = document.elementFromPoint(b.left + b.width / 2, b.top + b.height / 2);
      return {present: true, triadBox: [b.left, b.top, b.right, b.bottom].map(Math.round), canvasBox: [cb.left, cb.top, cb.right, cb.bottom].map(Math.round),
        inside: b.left >= cb.left && b.right <= cb.right && b.top >= cb.top && b.bottom <= cb.bottom,
        inset: [Math.round(b.left - cb.left), Math.round(cb.bottom - b.bottom)], hit: hit ? `${hit.tagName}#${hit.id}` : null, throughToCanvas: hit === c}; });
    await lab.close();
    const labOk = labT.present && labT.inside && labT.throughToCanvas && labT.inset[0] === 8 && labT.inset[1] === 8 && !labErrors.length;
    const rows = [geometry, ok(meshT), ok(result), ok(compare), labOk];
    record('P2', rows.every(Boolean) && !seen.pageErrors.length, {passed: rows.filter(Boolean).length, of: rows.length, plusZ, plusX, mesh: meshT, result, compare, lab: labT, errors: seen.pageErrors});
  }
  // P3: card 1 at 1440 × 600 (the page scrolls): (a) the wheel over #m3-canvas without focus does not zoom
  // (dataset.camera not "zoom") and the page scrolls; (b) after a click on the canvas the wheel zooms and the page
  // does not scroll; (c) after a click outside (#m3-names) the wheel over the canvas scrolls again, no zoom; (d)
  // Ctrl+wheel without focus zooms; (e) after Run, the same (a) and (b) on #m3-result-canvas; (f) P13's engaging
  // click below: 6/6.
  if (want('P3')) {
    const {page, seen, ctx} = await open(browser, {width: 1440, height: 600});
    await card(page, 'layer-stack-3d');
    // the scroll position of every scrolled box (the page and the panels), summed
    const scrolled = () => page.evaluate(() => [document.scrollingElement, ...document.querySelectorAll('*')]
      .reduce((t, e) => t + (e && e.scrollHeight > e.clientHeight ? e.scrollTop : 0), 0));
    const camera = id => page.evaluate(id => document.getElementById(id)?.dataset.camera ?? null, id);
    const reset = id => page.evaluate(id => { const c = document.getElementById(id); if (c) c.dataset.camera = 'none'; }, id);
    const over = async id => { await page.evaluate(id => document.getElementById(id).scrollIntoView({block: 'center'}), id); await page.waitForTimeout(100);
      const b = await page.$eval(`#${id}`, e => { const r = e.getBoundingClientRect(); return [r.left + r.width / 2, r.top + r.height / 2]; });
      await page.mouse.move(b[0], b[1]); return b; };
    const turn = async () => { await page.mouse.wheel(0, 240); await page.waitForTimeout(250); };
    const blur = () => page.evaluate(() => document.activeElement?.blur());
    const step = async (id, setup) => { await reset(id); await setup(); const before = await scrolled(); await turn();
      return {camera: await camera(id), moved: (await scrolled()) - before}; };
    await blur(); await over('m3-canvas');
    const a = await step('m3-canvas', async () => {});
    const b = await step('m3-canvas', async () => { const at = await over('m3-canvas'); await page.mouse.click(at[0], at[1]); await page.waitForTimeout(150); });
    const c = await step('m3-canvas', async () => { await page.click('#m3-names h3'); await over('m3-canvas'); });
    await reset('m3-canvas'); await blur(); await over('m3-canvas');
    await page.keyboard.down('Control'); await page.mouse.wheel(0, -240); await page.waitForTimeout(250); await page.keyboard.up('Control');
    const d = {camera: await camera('m3-canvas')};
    await run(page, 1); await page.waitForTimeout(300); await blur();
    const ea = await step('m3-result-canvas', async () => { await over('m3-result-canvas'); });
    const eb = await step('m3-result-canvas', async () => { const at = await over('m3-result-canvas'); await page.mouse.click(at[0], at[1]); await page.waitForTimeout(150); });
    const rows = [a.camera !== 'zoom' && a.moved > 0, b.camera === 'zoom' && b.moved === 0, c.camera !== 'zoom' && c.moved > 0, d.camera === 'zoom',
      ea.camera !== 'zoom' && ea.moved > 0 && eb.camera === 'zoom' && eb.moved === 0];
    await ctx.close();
    // P13: card 1 with Fixed temperature 1's page open and face 5 picked from the Faces list (the view not
    // engaged): one click on an empty corner of #m3-canvas keeps face 5 picked and Add picked face enabled; a
    // second click there (the view now engaged) clears the pick; after a press outside the view, a first click on
    // the view's centre (a face) picks that face
    const t = await open(browser);
    const q = t.page;
    await card(q, 'layer-stack-3d');
    await q.click('#tree [data-m3-node="heat:fixed:z0"]'); await q.waitForTimeout(200);
    await q.click('#m3-faces li[data-face="5"]'); await q.waitForTimeout(200);
    const state = () => q.evaluate(() => ({picked: document.querySelector('#m3-faces li.active')?.dataset.face ?? null,
      add: (b => b ? !b.disabled : null)(document.getElementById('m3-sel-add'))}));
    const corner = async () => { await q.evaluate(() => document.getElementById('m3-canvas').scrollIntoView({block: 'center'})); await q.waitForTimeout(100);
      const r = await q.$eval('#m3-canvas', e => { const b = e.getBoundingClientRect(); return [b.left, b.top, b.width, b.height]; }); return r; };
    const r = await corner();
    const start = await state();
    await q.mouse.click(r[0] + r[2] - 12, r[1] + 12); await q.waitForTimeout(300);
    const first = await state();
    const r2 = await corner(); await q.mouse.click(r2[0] + r2[2] - 12, r2[1] + 12); await q.waitForTimeout(300);
    const second = await state();
    await q.click('#m3-names h3').catch(() => {}); await q.waitForTimeout(150);
    const r3 = await corner(); await q.mouse.click(r3[0] + r3[2] / 2, r3[1] + r3[3] / 2); await q.waitForTimeout(300);
    const centre = await state();
    await t.ctx.close();
    rows.push(start.picked === '5' && start.add === true && first.picked === '5' && first.add === true && second.picked === null && centre.picked !== null);
    record('P3', rows.every(Boolean) && !seen.pageErrors.length && !t.seen.pageErrors.length, {passed: rows.filter(Boolean).length, of: rows.length, a, b, c, d, result: {a: ea, b: eb},
      engage: {start, first, second, centre}});
  }
} finally {
  await browser.close();
  await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 2));
}
process.exit(failed ? 1 : 0);
