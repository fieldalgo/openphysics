// Real-browser checks of the 3D model's reduced models (thermal.state_space3d and mechanics.state_space3d) in the workspace.
// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//
// A local check, not wired into CI: it needs Playwright with a Chromium it can launch
// (not a repository dependency). From the repository root, with a Studio server running:
//   python -m simcase.studio --no-browser --port 8765 &
//   node tools/studio_browser/model3d_reduced_browser.mjs http://127.0.0.1:8765 out-dir
// Gates T6 to T8 of the registration of 2026-12-23, in English and Korean at 1440 × 900 and 1024 × 768:
//  A  each shipped example set on screen from its geometry is the shipped document; Undo to the start and Redo to the end;
//     Run; the verdict, the table, the curve and the coloured view are there; Save and Open give the same digest;
//  B  the same with the keyboard only (Tab, arrows, Enter, typing), from the open geometry to the saved curve of another cell;
//  C  a warning is text in sight beside the downloads, and each download holds bytes; the FMU names the warning;
//  D  a refusal is shown on its row; Cancel during the reduction keeps nothing, and the next run finishes;
//  E  no control of the settings page overlaps another or leaves its panel, no horizontal page scroll; in Korean no text of
//     these pages stays English except names, numbers, units and the engine's own sentences.
// It writes report.json and screenshots to out-dir and exits non-zero if a check fails.
import {createRequire} from 'node:module';
import {mkdir, readFile, writeFile} from 'node:fs/promises';
import {join, dirname} from 'node:path';
import {fileURLToPath} from 'node:url';

const require = createRequire(import.meta.url);
const {chromium} = require('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8765';
const out = process.argv[3] || 'model3d-reduced-browser';
const EXAMPLES = join(dirname(fileURLToPath(import.meta.url)), '..', '..', 'examples', 'simcase');
await mkdir(out, {recursive: true});
const report = {base, checks: {}};
let failed = false;
const record = (name, ok, detail = {}) => { report.checks[name] = {ok, ...detail}; if (!ok) failed = true; console.log(`${ok ? 'PASS' : 'FAIL'} ${name}`, ok ? '' : JSON.stringify(detail).slice(0, 1500)); };
const canonical = v => Array.isArray(v) ? `[${v.map(canonical).join(',')}]`
  : v && typeof v === 'object' ? `{${Object.keys(v).sort().map(k => `${JSON.stringify(k)}:${canonical(v[k])}`).join(',')}}` : JSON.stringify(v);
const example = async name => JSON.parse(await readFile(join(EXAMPLES, `${name}.json`), 'utf8'));
const session = doc => JSON.stringify({format: 'openphysics-studio-session', version: doc.physics ? 2 : 1, application: 'model3d', document: doc});

async function open(browser, viewport, lang) {
  const page = await browser.newPage({viewport, acceptDownloads: true, deviceScaleFactor: 2});
  const seen = [];
  page.on('console', m => { if (m.type() === 'error') seen.push(m.text()); });
  page.on('pageerror', e => seen.push(String(e)));
  await page.addInitScript(() => { delete window.showSaveFilePicker; delete Window.prototype.showSaveFilePicker;
    document.addEventListener('securitypolicyviolation', e => console.error('CSP ' + e.violatedDirective)); });
  await page.goto(`${base}/workspace?lang=${lang}`);
  await page.waitForSelector('[data-model3d-card]');
  return {page, seen};
}
const checked = page => page.waitForFunction(() => { const box = document.getElementById('mp-messages');
  return box && !box.hidden && box.dataset.m3State === 'checked' && document.querySelector('#m3-faces li'); }, null, {timeout: 120000});
const load = async (page, doc) => { await page.setInputFiles('#session-file', {name: 'part.json', mimeType: 'application/json', buffer: Buffer.from(typeof doc === 'string' ? doc : session(doc))});
  await page.waitForSelector('#leave-confirm[open]', {timeout: 1500}).then(() => page.click('#leave-go'), () => {}); await page.waitForTimeout(100); await checked(page); };
const ran = (page, n) => page.waitForFunction(k => document.querySelector(`[data-m3-node="run:${k}"]`) && document.getElementById('m3-rd-verdict') && document.getElementById('m3-result-canvas'), n, {timeout: 300000});
async function download(page, trigger) {
  const done = page.waitForEvent('download', {timeout: 30000}).catch(async e => { await page.screenshot({path: join(out, 'no-download.png')}); throw e; });
  await trigger();
  // the file's name is asked once, then whether to download it again
  const asked = await Promise.race([done.then(() => null, () => null), page.waitForSelector('#save-name-download:visible, #download-again-confirm:visible', {timeout: 30000}).catch(() => null)]);
  if (asked) await asked.click();
  return readFile(await (await done).path());
}
const save = async page => (await download(page, async () => { await page.click('#file-menu-button'); await page.click('#menu-save'); })).toString('utf8');
const entry = text => JSON.parse(text).models.find(m => m.kind === 'model3d');
const node = (page, key) => page.click(`[data-m3-node="${key}"]`);
async function form(page, kind, values) {
  await node(page, 'rd');
  const at = `[data-m3-rd-form="${kind}"]`;
  if (values.type) await page.selectOption(`${at} [name=type]`, values.type);
  for (const [k, v] of Object.entries(values)) if (k !== 'type') await (['region', 'kind'].includes(k) ? page.selectOption(`${at} [name=${k}]`, v) : page.fill(`${at} [name=${k}]`, v));
  await page.click(`${at} button[type=submit]`); await checked(page);
}
async function setting(page, key, value) {
  await node(page, 'rd:settings');
  const at = `[data-m3-heat="rd"][data-m3-key="${key}"]`; await page.fill(at, value); await page.press(at, 'Enter'); await checked(page);
}
const EDITS = {
  state_space_chip_plate: [p => form(p, 'conv', {name: 'z1', coefficient: '10 W/(m^2 K)', value: '300 K'}), p => form(p, 'in', {name: 'power', type: 'heat_rate', region: 'chip', boundary: ''}),
    p => form(p, 'in', {name: 'coolant', type: 'ambient_temperature', boundary: 'z0', coefficient: '500 W/(m^2 K)', start: '300 K'}), p => form(p, 'out', {name: 'chip', type: 'mean_temperature', region: 'chip', boundary: ''}),
    p => form(p, 'out', {name: 'corner', type: 'temperature', point: '0 mm, 0 mm, 7 mm'}), p => setting(p, 't0', '0.1 s'), p => setting(p, 't1', '1000 s')],
  state_space_arm: [p => form(p, 'support', {name: 'left', kind: 'fixed'}), p => form(p, 'if', {name: 'tip', boundary: 'right', reference: '100 mm, 10 mm, 2.5 mm'}),
    p => form(p, 'in', {name: 'push', type: 'traction', boundary: 'z1', direction: '0, 0, -1'}), p => form(p, 'out', {name: 'middle', type: 'displacement', point: '50 mm, 10 mm, 5 mm', direction: '0, 0, 1'}),
    p => setting(p, 'f', '2 kHz'), p => setting(p, 'zeta', '0.02')],
};
const KIND = {state_space_chip_plate: 'heat', state_space_arm: 'part'};
/** The physics entry has the page's own name; everything else is the shipped document. */
const renamed = (doc, wanted) => ({...doc, physics: {[Object.keys(wanted.physics)[0]]: Object.values(doc.physics)[0]}});

/** Controls and text of the settings panel that overlap or leave the panel, and the page's horizontal scroll. */
const layout = page => page.evaluate(() => {
  const panel = document.getElementById('inspector'), box = panel.getBoundingClientRect(), problems = [];
  const shown = [...panel.querySelectorAll('input,select,button,a,h3,h4,p,legend,figcaption,svg.m3-graph,small')].filter(x => x.getClientRects().length && x.textContent + (x.value ?? '') !== '' && !x.closest('.m3-rd-scroll'));
  for (const x of shown) { const r = x.getBoundingClientRect(); if (r.right > box.right + 1 || r.left < box.left - 1) problems.push(`outside: ${x.tagName} ${x.name || x.id || x.textContent.slice(0, 30)}`); }
  for (let i = 0; i < shown.length; i++) for (let j = i + 1; j < shown.length; j++) { const a = shown[i], b = shown[j]; if (a.contains(b) || b.contains(a)) continue;
    for (const p of a.getClientRects()) for (const q of b.getClientRects()) if (Math.min(p.right, q.right) - Math.max(p.left, q.left) > 2 && Math.min(p.bottom, q.bottom) - Math.max(p.top, q.top) > 2)
      problems.push(`overlap: ${a.tagName} "${(a.name || a.textContent).slice(0, 30)}" and ${b.tagName} "${(b.name || b.textContent).slice(0, 30)}"`); }
  if (document.documentElement.scrollWidth > innerWidth) problems.push('the page scrolls sideways');
  return problems;
});
/** English words left on the settings panel and in the tree in Korean. */
const english = (page, own) => page.evaluate(names => {
  const left = [], known = new Set([...names, 'FMU', 'NumPy', 'MATLAB', 'JSON', 'CSV', 'npz', 'mat', 'fmu', 'Hz', 'kHz', 'MHz', 'GPa', 'mm', 'ms', 'extrude', 'meshloom', 'mapped', 'time', 'start']);
  for (const host of ['#inspector', '#tree', '#breadcrumb', '#sequence']) {
    const walk = document.createTreeWalker(document.querySelector(host), NodeFilter.SHOW_TEXT);
    for (let t; (t = walk.nextNode());) { if (!t.parentElement.getClientRects().length || t.parentElement.closest('svg,[translate=no],[data-m3-rd-warning] span,option')) continue;
      const words = t.data.replace(/[WKJmskgPaNHz°]+(\/|\^|\()[^ ,]*/g, ' ').match(/[A-Za-z][A-Za-z_]{2,}/g) || []; if (words.some(w => !known.has(w) && !w.split('_').every(x => known.has(x) || /^[xyz]$/.test(x)))) left.push(t.data.trim()); } }
  return [...new Set(left)];
}, own);
const OWN = ['x', 'y', 'z', 'stack', 'chip', 'plate', 'silicon', 'aluminium', 'arm', 'power', 'coolant', 'corner', 'tip', 'push', 'middle', 'left', 'right', 'lift', 'root', 'pull', 'side', 'end', 'force', 'moment', 'displacement', 'rotation'];
const canvasDrawn = page => page.evaluate(() => { const c = document.getElementById('m3-result-canvas'), p = document.createElement('canvas'); p.width = c.width; p.height = c.height;
  const g = p.getContext('2d'); g.drawImage(c, 0, 0); const d = g.getImageData(0, 0, p.width, p.height).data; let n = 0; for (let i = 0; i < d.length; i += 4) if (Math.abs(d[i] - d[0]) + Math.abs(d[i + 1] - d[1]) + Math.abs(d[i + 2] - d[2]) > 24) n++; return n; });

const browser = await chromium.launch();
try {
  // ---- A, E: set on screen ----
  for (const [name, viewport, lang] of [['state_space_chip_plate', {width: 1440, height: 900}, 'en'], ['state_space_arm', {width: 1024, height: 768}, 'ko'],
    ['state_space_chip_plate', {width: 1024, height: 768}, 'ko'], ['state_space_arm', {width: 1440, height: 900}, 'en']]) {
    const tag = `${KIND[name]} ${lang} ${viewport.width}`, file = tag.replaceAll(' ', '-');
    const wanted = await example(name), {page, seen} = await open(browser, viewport, lang), laid = {}, left = {};
    const look = async key => { laid[key] = await layout(page); if (lang === 'ko') left[key] = await english(page, OWN); await page.screenshot({path: join(out, `${file}-${key.replaceAll(':', '_')}.png`)}); };
    const bare = {...wanted}; delete bare.physics;
    await load(page, bare); await node(page, 'heat'); await page.click(`[data-m3-rd="${KIND[name]}"]`); await checked(page); await look('new');
    for (const step of EDITS[name]) await step(page);
    await look('settings');
    for (const key of ['rd', 'rd:material', ...(KIND[name] === 'heat' ? ['rd:in:coolant', 'rd:conv:z1'] : ['rd:if:tip', 'rd:out:middle'])]) { await node(page, key); await look(key); }
    const made = entry(await save(page)).session.document, same = canonical(renamed(made, wanted)) === canonical(wanted);
    let undone = 0; while (await page.isEnabled('#undo-edit').catch(() => false)) { await page.click('#undo-edit'); undone++; if (undone > 40) break; }
    await checked(page); const start = entry(await save(page)).session.document;
    for (let i = 0; i < undone; i++) await page.click('#redo-edit'); await checked(page);
    const redone = entry(await save(page)).session.document;
    await page.click('#m3-run'); await ran(page, 1); await page.waitForTimeout(400); await look('run');
    const cells = await page.locator('[data-m3-rd-pair]').count();
    await page.locator('[data-m3-rd-pair]').last().click(); await page.waitForTimeout(200);
    const focus = await page.evaluate(() => document.activeElement?.dataset.m3RdPair ?? null);
    await page.evaluate(() => document.getElementById('m3-rd-curve').scrollIntoView()); await look('curve');
    const drawn = await canvasDrawn(page), bar = await page.getAttribute('.m3-colourbar', 'aria-label');
    const first = await save(page); await load(page, first); const again = await save(page);
    await node(page, 'run:1'); await page.waitForSelector('#m3-rd-recompute'); await look('reopened');
    record(`A ${tag}`, same && undone >= EDITS[name].length && canonical(start) === canonical(bare) && canonical(redone) === canonical(made) && cells === (KIND[name] === 'heat' ? 4 : 49)
      && focus === (KIND[name] === 'heat' ? '1:1' : '6:6') && drawn > 1000 && /\d (K|m)[ (]/.test(bar) && entry(first).digest === entry(again).digest && !seen.length,
      {same, undone, startSame: canonical(start) === canonical(bare), cells, focus, drawn, bar, digest: entry(first).digest === entry(again).digest, seen});
    record(`E layout ${tag}`, Object.values(laid).every(x => !x.length), {laid});
    if (lang === 'ko') record(`E Korean ${tag}`, Object.values(left).every(x => !x.length), {left});
    await page.close();
  }

  // ---- B: the keyboard only ----
  {
    const {page, seen} = await open(browser, {width: 1024, height: 768}, 'en'), k = page.keyboard, wanted = await example('state_space_arm'), bare = {...wanted}; delete bare.physics;
    await load(page, bare);
    const at = sel => page.evaluate(s => !!document.activeElement?.matches(s), sel);
    const tab = async (sel, limit = 200) => { for (let i = 0; i < limit; i++) { if (await at(sel)) return; await k.press('Tab'); } throw new Error(`Tab never reached ${sel}`); };
    const tree = async key => { await tab('#tree [data-m3-node]'); await k.press('Home'); for (let i = 0; i < 60 && !await at(`[data-m3-node="${key}"]`); i++) await k.press('ArrowDown'); if (!await at(`[data-m3-node="${key}"]`)) throw new Error(`no row ${key}`); await k.press('Enter'); await page.waitForTimeout(80); };
    const type = async (sel, value) => { await tab(sel); await k.press('Control+A'); await k.type(value); };
    const choose = async (sel, value) => { await tab(sel); for (let i = 0; i < 10 && await page.$eval(sel, x => x.value) !== value; i++) await k.press('ArrowDown'); };
    const add = async (kind, fields) => { await tree('rd'); const f = `[data-m3-rd-form="${kind}"]`; for (const [n, v] of fields) await (['type', 'kind'].includes(n) ? choose : type)(`${f} [name=${n}]`, v); await k.press('Enter'); await page.waitForSelector('[data-m3-rd-del]'); await checked(page); };
    let error = null, made = null, chosen = null;
    try {
      await tree('heat'); await tab('[data-m3-rd="part"]'); await k.press('Enter'); await page.waitForSelector('[data-m3-rd-form="support"]'); await checked(page);
      await add('support', [['name', 'left']]); await add('if', [['name', 'tip'], ['boundary', 'right'], ['reference', '100 mm, 10 mm, 2.5 mm']]);
      await add('in', [['name', 'push'], ['boundary', 'z1'], ['direction', '0, 0, -1']]); await add('out', [['name', 'middle'], ['point', '50 mm, 10 mm, 5 mm'], ['direction', '0, 0, 1']]);
      for (const [key, value] of [['f', '2 kHz'], ['zeta', '0.02']]) { await tree('rd:settings'); await type(`[data-m3-key="${key}"]`, value); await k.press('Enter'); await checked(page); }
      made = entry(await save(page)).session.document;
      await tab('#m3-run'); await k.press('Enter'); await ran(page, 1);
      await tab('[data-m3-rd-pair="6:2"]'); await k.press('Enter'); await page.waitForTimeout(300);
      chosen = await page.evaluate(() => ({words: document.getElementById('m3-rd-size-words')?.textContent, pressed: document.querySelector('[data-m3-rd-pair][aria-pressed=true]')?.dataset.m3RdPair, focus: document.activeElement?.dataset.m3RdPair}));
    } catch (e) { error = String(e); }
    record('B keyboard only', !error && canonical(renamed(made, wanted)) === canonical(wanted) && chosen.words === 'middle per unit of tip.force_z: size' && chosen.pressed === '6:2' && chosen.focus === '6:2' && !seen.length, {error, made: made?.physics, chosen, seen});
    await page.screenshot({path: join(out, 'keyboard.png')}); await page.close();
  }

  // ---- C, D: a warning, a refusal, Cancel ----
  for (const lang of ['en', 'ko']) {
    const {page, seen} = await open(browser, {width: 1440, height: 900}, lang), doc = await example('state_space_arm'), arm = doc.physics.arm;
    arm.supports = {left: 'fixed'}; arm.outputs.root = {type: 'displacement', position: ['0 mm', '10 mm', '2.5 mm'], direction: [0, 0, 1]};
    await load(page, doc); await page.click('#m3-run'); await ran(page, 1);
    const seenWarning = await page.evaluate(() => { const w = document.querySelector('[data-m3-rd-warning]'), r = w.getBoundingClientRect(), d = document.querySelector('.m3-rd-downloads').getBoundingClientRect(), p = document.getElementById('inspector').getBoundingClientRect();
      return {text: w.innerText, inSight: r.height > 0 && r.top >= p.top && r.top < innerHeight, gap: d.top - r.bottom}; });
    await page.screenshot({path: join(out, `warning-${lang}.png`)});
    const files = {}; for (const kind of ['npz', 'mat', 'fmu']) files[kind] = await download(page, () => page.click(`#m3-rd-${kind}`));
    record(`C warning ${lang}`, /W-NO-EFFECT: output root: it is always 0/.test(seenWarning.text) && seenWarning.inSight && seenWarning.gap < 200 && Object.values(files).every(f => f.length > 1000)
      && files.npz.subarray(0, 2).toString() === 'PK' && files.fmu.subarray(0, 2).toString() === 'PK' && files.mat.subarray(0, 6).toString() === 'MATLAB' && !seen.length, {seenWarning, sizes: Object.fromEntries(Object.entries(files).map(([k, f]) => [k, f.length])), seen});
    // a refusal: the boundary of an input that does not exist
    await node(page, 'rd:in:push'); await page.fill('[data-m3-rd-form="in"] [name=boundary]', 'lid'); await page.click('[data-m3-rd-form="in"] button[type=submit]'); await checked(page);
    await page.waitForFunction(() => document.querySelector('[data-m3-node="rd:in:push"]')?.classList.contains('has-problem'), null, {timeout: 30000}).catch(() => {});
    const refused = await page.evaluate(() => ({rows: [...document.querySelectorAll('[data-m3-node^="rd"].has-problem')].map(x => x.dataset.m3Node), text: document.getElementById('m3-rd-refused')?.textContent}));
    await page.screenshot({path: join(out, `refusal-${lang}.png`)});
    record(`D refusal ${lang}`, refused.rows.join() === 'rd:in:push' && /no tag of that name/.test(refused.text || ''), refused);
    await page.click('#undo-edit'); await checked(page);
    // Cancel while a finer model is reduced
    const slow = await example('state_space_arm'); slow.mesh.element_size = '2.5 mm'; slow.physics.arm.frequency_limit = '20 kHz';
    await load(page, slow); await page.click('#m3-run');
    if (await page.waitForSelector('#m3-run-confirm', {timeout: 6000}).then(() => true, () => false)) await page.click('#m3-run-confirm');
    // the button is there from the start of the job; the child is solving when the progress line says so
    await page.waitForFunction(() => /Solving|해석 중/.test(document.querySelector('.m3-run-job [aria-current], .m3-run-job')?.textContent || '') && document.getElementById('m3-run-cancel'), null, {timeout: 60000});
    await page.waitForTimeout(3000);
    const t0 = Date.now(); await page.click('#m3-run-cancel'); await page.waitForFunction(() => !document.getElementById('m3-run-cancel'), null, {timeout: 10000}); const took = Date.now() - t0;
    const runs = await page.locator('[data-m3-node^="run:"]').count();
    await load(page, await example('state_space_arm')); await page.click('#m3-run'); await ran(page, 1);
    record(`D cancel ${lang}`, took <= 2000 && runs === 0, {took, runs});
    await page.close();
  }
} finally {
  await browser.close();
  await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 1));
}
process.exit(failed ? 1 : 0);
