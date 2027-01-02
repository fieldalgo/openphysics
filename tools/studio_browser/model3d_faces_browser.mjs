// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Studio 3D: the faces of fixed temperatures and named selections, in a real browser, against a local Studio:
//   node tools/studio_browser/model3d_faces_browser.mjs http://127.0.0.1:8765 out-dir [notice-undo,...]
// Pre-registered checks:
//  notice-undo
//      the Undo button of a Messages notice: on "Selection lid made from face 5." and on "Face 6 added to lid."
//      a click raises no page error and brings the document back (its digest equals the one before the edit): 2/2.
//  generated-selection-lock
//      card 1: face 5 → Use for → Fixed temperature 310, Add picked face 11 (Fixed temperature 2 on the generated
//      selection fixed_temperature_2); its selection page shows "fixed_temperature_2 belongs to Fixed temperature 2; add or
//      remove its faces there." with no Add picked face, Remove or Delete, and its Open button opens Fixed temperature 2;
//      the document is unchanged by visiting it, and the run line reads as before: 3/3.
//  changed-while-checking
//      the check of an edit delayed 3 s, and another edit made meanwhile (Fixed temperature 1 at 305 K): Add picked face
//      (face 6 on Fixed temperature 1) and Use for → Fixed temperature (face 5, 310 K) write nothing, keep the 305 K and say
//      "The model changed while the check ran; nothing was added. Add the face again." / "…; nothing was written.": 2/2.
//  follow-feature
//      an open Fixed temperature follows its feature: (a) card 2, Fixed temperature 2 set to 300 K (grouped with 1 on the
//      builder route); (b) card 1, Add picked face 6 on Fixed temperature 1, then Edit › Undo: Settings shows the feature (not
//      blank), the tree's selected row is that feature, and after Undo Messages has no line of the undone edit: 2/2.
//  generated-names
//      a generated name is never renumbered: card 1, Add fixed temperature z1 300 K, Add picked face 13 on it (its name its
//      position, fixed_temperature_2), Run 1, Delete Fixed temperature 1 (z0), Run 2: (1) the key fixed_temperature_2 and its
//      entry are unchanged by the delete; (2) the tree and Run 2 name the same feature ("Fixed temperature 1 · 2 faces · 300 K",
//      "Heat rate through Fixed temperature 1 (fixed_temperature_2)", the page "Key: fixed_temperature_2"); (3) a new
//      two-face feature at position 2 gets fixed_temperature_3 (2 is taken); (4) Run 1 and Run 2 show the boundary under one
//      key: 4/4.
//  current-geometry-highlight
//      lit faces and the pick only on a view of the current geometry: card 1, Add fixed temperature z1 310 K, Mesh, Run 1,
//      delete the via, open Fixed temperature (z1): (1) the Mesh view of the earlier geometry marks nothing (data-highlight "",
//      0 pick-colour pixels); (2) the Result view of Run 1 marks nothing; (3) after Mesh again, the current mesh marks z1
//      (data-highlight = the node's faces, more than 0 pick-colour pixels from the top view): 3/3.
//  selector-forms
//      any selector the server takes: card 1 with around {of via}, cu {region}, mixed {any [z0,
//      {of via}]}, feat (a feature id), f2 {feature}, prov {provenance} and a chain a → b → c → d → z1: each tree note and page
//      count equals the server's entries (a region selection reads "region" and lights nothing), each page's lit faces are the
//      entries, and "[object Object]" appears 0 times; and with a 2D component first, Add picked face on lid writes into the 3D
//      component: 3/3.
//  extrude-selection-list
//      the Selection list of a fixed temperature on the extrude route: a lone layers document (card 1
//      without its via), Fixed temperature 1 (z0) + Add picked face on an x0 face and a y1 face: the list names z0, left and
//      top, and each item's faces equal the server's boundary_keys faces for that key (left: the x0 side, top: the y1 side),
//      none empty: 1/1.
//  route-from-check
//      the face's route is the current document's check answer: the lone layers document (card 1 without its via) with
//      mesh size 0.5 um (the estimate refused, the route answered as extrude): (1) pick an x0 face, Use for → Fixed
//      temperature fills "left", and Apply at 300 K writes the key left with no selection; (2) with the check delayed 3 s,
//      mesh size 2 um: while it runs, Fixed temperature (z0) shows "The check is running: adding or removing faces and
//      Delete wait for its answer.", the tree lists z0 and left as written, Use for → Fixed temperature on the x0 face says "Wait for the
//      check to answer, then use the face." and the document is unchanged: 2/2.
//  one-fixed-per-face
//      one fixed temperature per face: card 1 with z0 300 K and fixed_temperature_2 (stack.sub.domain.x0 and
//      stack.top.domain.x1) 310 K: (1) face 6, Use for → Fixed temperature fills stack.sub.domain.x0, Apply at 320 says
//      "Face 6 is already in Fixed temperature 2."; (2) Heat transfer → Add fixed temperature on stack.top.domain.x1 at 330
//      says "Face 13 is already in Fixed temperature 2."; the keys and selections are unchanged: 2/2.
//  fixed-selection-forms
//      a selection named fixed_temperature_2 that a key names is locked whatever its form: card 1 with z0 300 K and
//      Fixed temperature 2 (310 K) on (1) fixed_temperature_2 = {boundary: stack.top.domain.x1}: its page says it belongs to
//      Fixed temperature 2; the feature lists the one entry; Add picked face 6 writes {any: [stack.top.domain.x1,
//      stack.sub.domain.x0]}; Delete removes the key and the selection; (2) = {boundary: {provenance:
//      stack.top.domain.x1}}: locked; the feature shows "fixed_temperature_2 is written in a form this page does not edit;
//      it is shown as the server resolves it." and face 13, no Add picked face; Delete removes both: 2/2.
//  new-selection-guard
//      Use for → New selection is not written over a model changed while its request ran: card 1, face 5, New selection
//      with /api/model3d/selection delayed 3 s; Fixed temperature 1 set to 305 K meanwhile: Messages says "The model
//      changed while the check ran; no selection was made. Use the face again.", z0 stays 305 K and no selection is
//      added: 1/1.
//  selection-page-follows
//      the open page of a generated selection follows its feature on Undo: card 1, Fixed temperature 1 (z0), Add picked
//      face 6 (the key becomes fixed_temperature_1), open Selection fixed_temperature_1 (locked to Fixed temperature 1),
//      Undo: the page is Fixed temperature 1 on z0 with its Temperature field: 1/1.
//  route-selection-words
//      a named selection on a route that takes none says the server's words: lid = {boundary: domain.z1} on the lone
//      layers document (extrude) and on card 2 (builder): the tree note and the selection page read "the extrude route
//      takes no selections" and "the builder route takes no selections": 1/1.
//  named-selection-lock
//      a selection the user named is its fixed temperature's when a key names it: (a) card 1, Add fixed temperature
//      stack.sub.domain.x0 305, face 13 → New selection lid, Add fixed temperature lid 310: lid's page says "lid belongs to
//      Fixed temperature 3; add or remove its faces there." with no Add picked face, Remove or Delete; on Fixed
//      temperature 3, Add picked face 6 says "Face 6 is already in Fixed temperature 2." and nothing changes; (b) card 1
//      with lid = {any: [stack.top.domain.x1, stack.oxide.domain.x1]} at 310 K: lid's page is locked to Fixed temperature
//      2, and its Delete removes the key and the selection: 2/2.
//  fixed-page-without-route
//      the Fixed temperature page without a route says what holds it back and keeps the key's Temperature: (1) card 1
//      with an unknown key on the via (refused): Fixed temperature 1 reads "The geometry is refused (see Messages): fix
//      it, then add or remove faces or delete this fixed temperature.", has its Temperature and no Delete, and 305
//      Enter writes z0 305 K; (2) card 1 with its check delayed 3 s: after 310 Enter the page keeps its heading and
//      Temperature with "The check is running: adding or removing faces and Delete wait for its answer.", and after the
//      answer has its Temperature and Delete and no such words: 2/2.
//  selection-chain-lock
//      every selection reached from a fixed-temperature key through selection names is that feature's: card 1 with lid =
//      {boundary: inner}, inner = {boundary: stack.top.domain.x1}: (1) keys z0, stack.sub.domain.x0 and lid: inner's
//      page says "inner belongs to Fixed temperature 3 (through lid); …" with no Add picked face or Delete, and its Open
//      button opens Fixed temperature 3 (lid); (2) keys z0 and lid: inner is locked to Fixed temperature 2, and Form
//      result's Delete of inner is refused in those words with the selections unchanged: 2/2.
//  route-memory-per-document
//      a route remembered from an answer counts only for its own document: (1) card 1 answered, then card 2 with z0 and x0
//      at 300 K and its check held 4 s: Fixed temperature (z0) says "Only z0 is set here; the fixed temperature's other
//      keys, if any, appear when the check answers." and 310 writes z0 only; (2) card 2 answered, then card 1 with z0 and
//      z1 at 300 K held: "On z0." with the same words, and 320 leaves z1 at 300 K; (4) card 1 answered, then card 2
//      refused (an unknown key on its first feature): the same words beside the refusal's, and 330 writes z0 only: 3/3.
//  face-in-two
//      a session that already holds a face in two fixed temperatures says so on open: card 1 with z0, lid = {any:
//      [stack.sub.domain.x0, stack.top.domain.x1]} at 310 K and stack.sub.domain.x0 at 320 K: Messages reads "Face 6 is
//      in Fixed temperature 2 and Fixed temperature 3; a face takes one fixed temperature: remove it from one of them."
//      and not "No problems": 1/1.
//  open-resets
//      Open leaves nothing of the previous model: (1) card 1 with lid = {boundary: stack.top.domain.x1} at 310 K, Fixed
//      temperature (lid) Delete, then another session opened: Messages has no line of the delete and no Undo; (2) face 6
//      picked on card 1, then card 2 opened: no face is picked: 2/2.
//  general-curved-keys
//      a component that takes no selections (card 2 with its via short of the slab's top: a cylinder in no builder
//      shape, the meshloom route): (1) Fixed temperature 1 (z0), Add picked face 2 (x0) writes the key x0 at 300 K and
//      no selection; (2) Use for → New selection says "A component with cylinders or spheres takes no selections
//      yet." with no name and Apply off: 2/2.
//  compare-keys
//      Compare keys rows by the key and marks a selection key defined differently: card 1, Add fixed temperature z1 300 K,
//      Add picked face 13 (fixed_temperature_2), Run 1; Delete Fixed temperature 2, Add fixed temperature z1 300 K, Add picked
//      face 6 (fixed_temperature_2 again, other faces), Run 2; mesh size 35 um, Run 3. (1) Compare Run 1 / Run 2: the row
//      "Heat rate through fixed_temperature_2" has the note "fixed_temperature_2 is defined differently in run B (see Inputs
//      that differ)" and keeps A, B and B − A; (2) the tag key z0's row has no note; (3) Run 2 / Run 3 (the selection
//      unchanged): no note, and Run 3's Run (JSON) export keys its heat rates z0, fixed_temperature_2 with no label: 3/3.
// It writes report.json to out-dir and exits non-zero if a check fails.
import {createRequire} from 'node:module';
import {mkdir, readFile, writeFile} from 'node:fs/promises';
import {dirname, join} from 'node:path';
import {fileURLToPath} from 'node:url';

const require = createRequire(import.meta.url);
const {chromium} = require('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8765';
const out = process.argv[3] || 'model3d-y6b-browser';
const ROOT = join(dirname(fileURLToPath(import.meta.url)), '..', '..');
await mkdir(out, {recursive: true});
const CARD = JSON.parse(await readFile(join(ROOT, 'packages/simcase/src/simcase/studio/static/model3d-layer-stack-3d.json'), 'utf8'));
const CARD2 = JSON.parse(await readFile(join(ROOT, 'packages/simcase/src/simcase/studio/static/model3d-via-slab-3d.json'), 'utf8'));
const origin = new URL(base).origin;
const report = {base, checks: {}};
let failed = false;
const record = (name, ok, detail) => { report.checks[name] = {ok, ...detail}; if (!ok) failed = true; console.log(`${ok ? 'PASS' : 'FAIL'} ${name}`); };

async function open(browser, viewport = {width: 1440, height: 900}, url = '/workspace', context = null) {
  const ctx = context || await browser.newContext({viewport, acceptDownloads: true});
  const page = await ctx.newPage();
  const seen = {console: [], pageErrors: [], foreign: []};
  page.on('console', m => { if (m.type() === 'error') seen.console.push(m.text()); });
  page.on('pageerror', e => seen.pageErrors.push(String(e)));
  page.on('request', r => { if (/^(https?|wss?):/.test(r.url()) && new URL(r.url()).origin !== origin) seen.foreign.push(r.url()); });
  await page.addInitScript(() => {
    delete window.showSaveFilePicker; delete Window.prototype.showSaveFilePicker;
    // a file opened over edits asks first (open_asks_browser.mjs checks the question): here it opens without saving
    new MutationObserver(() => { if (document.getElementById('leave-confirm')?.open) document.getElementById('leave-go').click(); })
      .observe(document, {subtree: true, childList: true, attributes: true, attributeFilter: ['open']});
    window.__csp = []; document.addEventListener('securitypolicyviolation', e => window.__csp.push(e.violatedDirective + ' ' + e.blockedURI));
  });
  await page.goto(base + url);
  return {page, seen, ctx};
}
const checked = page => page.waitForFunction(() => { const box = document.getElementById('mp-messages');
  return box && !box.hidden && box.dataset.m3State === 'checked' && document.querySelector('#m3-faces li'); }, null, {timeout: 30000});
const serverCheck = (page, doc) => page.evaluate(async d => (await fetch('/api/model3d/check', {method: 'POST', headers: {'Content-Type': 'application/json'},
  body: JSON.stringify({doc: d})})).json(), doc);
async function setField(page, key, value) {
  const sel = `[data-m3-field="${key}"]`;
  await page.fill(sel, value); await page.press(sel, 'Enter');
  await page.waitForFunction(() => document.getElementById('mp-messages')?.dataset.m3State === 'checked', null, {timeout: 30000});
  await page.waitForTimeout(200);
}
// occurrences of a text in the page's rendered text (Details closed or open both count once)
const occurrences = (page, text) => page.evaluate(t => document.body.innerText.split(t).length - 1 + [...document.querySelectorAll('details:not([open])')]
  .reduce((n, d) => n + ([...d.childNodes].filter(c => c.nodeName !== 'SUMMARY').map(c => c.textContent).join('').split(t).length - 1), 0), text);

async function download(page, trigger) {
  const done = page.waitForEvent('download', {timeout: 30000});
  await trigger();
  // the first save names the file; a later one asks "Download again?" (a download cannot replace the file)
  const asked = await Promise.race([page.waitForSelector('#save-name-dialog[open]', {timeout: 3000}).then(() => 'name'),
    page.waitForSelector('#download-again[open]', {timeout: 3000}).then(() => 'again')]).catch(() => null);
  if (asked === 'name') await page.click('#save-name-download');
  if (asked === 'again') await page.getByRole('button', {name: 'Download again', exact: true}).click();
  return readFile(await (await done).path(), 'utf8');
}
const openFile = (page, name, text) => page.setInputFiles('#session-file', {name, mimeType: 'application/json', buffer: Buffer.from(text)});
const session = doc => JSON.stringify({format: 'openphysics-studio-session', version: 1, application: 'model3d', document: doc});
const save = page => download(page, async () => { await page.click('#file-menu-button'); await page.click('#menu-save'); });
const completed = (page, n) => page.waitForFunction(n => (document.getElementById('mp-messages')?.textContent || '').includes(`Run ${n} complete`)
  && document.getElementById('m3-result-canvas'), n, {timeout: 180000});

const W4 = ['stack.sub.domain.x0', 'stack.oxide.domain.y1', 'stack.top.domain.x1', 'stack.top.top', 'via.x0', 'via.x1',
  'via.y0', 'via.y1', 'via.z0', 'via.z1'];
const docNow = async page => JSON.parse(await save(page)).models.find(m => m.kind === 'model3d').session.document;
const faceIds = async (page, doc) => Object.fromEntries((await serverCheck(page, doc)).display.faces.flatMap(f => f.alone.map(n => [n, f.id])));
async function pickFace(page, id) {
  await page.click(`#m3-faces li[data-face="${id}"]`);
  await page.waitForFunction(i => document.getElementById('m3-names')?.dataset.face === String(i), id, {timeout: 10000});
}
async function addPicked(page, text) {
  await page.click('#m3-sel-add');
  await page.waitForFunction(t => (document.getElementById('mp-messages')?.textContent || '').includes(t), text, {timeout: 30000});
  await checked(page);
}
// the faces the server resolves each selection of `sels` to, in card's geometry
async function resolveAll(page, card, sels) {
  const doc = structuredClone(card); Object.values(doc.geometry.components)[0].selections = sels;
  return Object.fromEntries((await serverCheck(page, doc)).selections.map(s => [s.name, s.entries]));
}
// the page's own state: the number of checks it has answered (Messages' data-m3-checks), and an answer after n
const checks = page => page.evaluate(() => Number(document.getElementById('mp-messages')?.dataset.m3Checks ?? 0));
const answeredAfter = (page, n) => page.waitForFunction(n => { const box = document.getElementById('mp-messages');
  return box && box.dataset.m3State === 'checked' && Number(box.dataset.m3Checks) > n; }, n, {timeout: 30000});
// open a file and wait until the page has answered that file's check: checked() alone can return on the
// previous document's "checked" state before the opened file's check has started
async function openChecked(page, name, text) {
  const n = await checks(page); await openFile(page, name, text); await answeredAfter(page, n); await checked(page);
}
// a tree node's page is open once Settings shows its heading
const opened = (page, heading) => page.waitForFunction(h => document.querySelector('#inspector h3')?.textContent === h, heading, {timeout: 10000});
const note = (page, key) => page.evaluate(k => document.querySelector(`#tree [data-m3-node="${CSS.escape(k)}"]`)?.textContent ?? null, key);
const only = process.argv[4] ? new Set(process.argv[4].split(',')) : null;
const want = name => !only || only.has(name);
const browser = await chromium.launch();
try {
  if (want('notice-undo')) {
    const {page, seen, ctx} = await open(browser);
    await page.waitForSelector('[data-model3d-card="layer-stack-3d"]');
    await page.click('[data-model3d-card="layer-stack-3d"]'); await checked(page);
    const before = JSON.stringify(await docNow(page));
    await page.click('#m3-faces li[data-face="5"]'); await page.selectOption('#m3-use', 'new'); await page.fill('#m3-use-name', 'lid'); await page.click('#m3-use-go');
    await page.waitForSelector('#tree [data-m3-node="selection:lid"]', {timeout: 30000}); await checked(page);
    const made = JSON.stringify(await docNow(page));
    await page.click('#tree [data-m3-node="selection:lid"]'); await page.waitForSelector('#m3-sel-add');
    await page.click('#m3-faces li[data-face="6"]'); await page.click('#m3-sel-add');
    await page.waitForFunction(() => (document.getElementById('mp-messages')?.textContent || '').includes('Face 6 added to lid.'), null, {timeout: 30000}); await checked(page);
    const errors0 = seen.pageErrors.length;
    await page.click('[data-m3-undo]'); await page.waitForTimeout(400); await checked(page);
    const one = {error: seen.pageErrors.length > errors0, back: JSON.stringify(await docNow(page)) === made};
    // the first notice again: Use for → New selection on a fresh card
    await page.click('#tree [data-m3-node="selection:lid"]').catch(() => {});
    const errors1 = seen.pageErrors.length;
    await page.click('#m3-faces li[data-face="13"]'); await page.selectOption('#m3-use', 'new'); await page.fill('#m3-use-name', 'side'); await page.click('#m3-use-go');
    await page.waitForSelector('#tree [data-m3-node="selection:side"]', {timeout: 30000}); await checked(page);
    await page.click('[data-m3-undo]'); await page.waitForTimeout(400); await checked(page);
    const two = {error: seen.pageErrors.length > errors1, back: JSON.stringify(await docNow(page)) === made};
    const rows = [!one.error && one.back, !two.error && two.back];
    record('notice-undo', rows.every(Boolean), {passed: rows.filter(Boolean).length, of: 2, one, two, before: before.length, pageErrors: seen.pageErrors});
    await ctx.close();
  }
  if (want('generated-selection-lock')) {
    const {page, seen, ctx} = await open(browser);
    await page.waitForSelector('[data-model3d-card="layer-stack-3d"]');
    await page.click('[data-model3d-card="layer-stack-3d"]'); await checked(page);
    await page.click('#m3-faces li[data-face="5"]'); await page.selectOption('#m3-use', 'fixed'); await page.fill('#m3-use-temp', '310'); await page.click('#m3-use-go');
    await page.waitForSelector('#tree [data-m3-node="heat:fixed:z1"]', {timeout: 30000}); await checked(page);
    await page.click('#m3-faces li[data-face="11"]'); await page.click('#m3-sel-add');
    await page.waitForFunction(() => (document.getElementById('mp-messages')?.textContent || '').includes('Face 11 added to Fixed temperature 2.'), null, {timeout: 30000}); await checked(page);
    const before = JSON.stringify(await docNow(page));
    const runLine = () => page.evaluate(() => document.getElementById('m3-study-why')?.textContent ?? document.getElementById('m3-run-why')?.textContent ?? '');
    const line0 = await runLine();
    await page.click('#tree [data-m3-node="selection:fixed_temperature_2"]'); await page.waitForTimeout(300);
    const pageState = await page.evaluate(() => ({locked: document.getElementById('m3-sel-locked')?.textContent ?? null,
      add: !!document.getElementById('m3-sel-add'), remove: document.querySelectorAll('[data-m3-sel-remove]').length, del: document.querySelectorAll('[data-m3-unselect]').length}));
    await page.click('#m3-sel-owner'); await page.waitForTimeout(300);
    const opened = await page.evaluate(() => document.querySelector('#tree [aria-current="true"], #tree .selected, #tree [aria-selected="true"]')?.dataset.m3Node ?? null);
    const after = JSON.stringify(await docNow(page)), line1 = await runLine();
    const rows = [pageState.locked === 'fixed_temperature_2 belongs to Fixed temperature 2; add or remove its faces there.' && !pageState.add && pageState.remove === 0 && pageState.del === 0,
      opened === 'heat:fixed:fixed_temperature_2', after === before && line1 === line0];
    record('generated-selection-lock', rows.every(Boolean) && !seen.pageErrors.length, {passed: rows.filter(Boolean).length, of: 3, pageState, opened, line0, line1, same: after === before, pageErrors: seen.pageErrors});
    await ctx.close();
  }
  if (want('changed-while-checking')) {
    const {page, seen, ctx} = await open(browser);
    await page.waitForSelector('[data-model3d-card="layer-stack-3d"]');
    await page.click('[data-model3d-card="layer-stack-3d"]'); await checked(page);
    // the next check request is answered 3 s late; the ones after it at once
    let hold = 0;
    await page.route('**/api/model3d/check', async route => { if (hold > 0) { hold--; await new Promise(r => setTimeout(r, 3000)); } await route.continue(); });
    // Fixed temperature 1's value, whatever its key is by then
    const setFirst = async v => { await page.click('#tree [data-m3-node^="heat:fixed:"]'); const s = '[data-m3-heat="fixed"]';
      await page.waitForSelector(s); await page.fill(s, v); await page.press(s, 'Enter'); };
    const edit305 = () => setFirst('305');
    const say = t => page.waitForFunction(t => (document.getElementById('mp-messages')?.textContent || '').includes(t), t, {timeout: 30000}).then(() => true, () => false);
    // (a) Add picked face waits for its check; meanwhile Fixed temperature 1 goes to 305 K
    await page.click('#tree [data-m3-node="heat:fixed:z0"]'); await page.waitForSelector('#m3-sel-add');
    await page.click('#m3-faces li[data-face="6"]'); hold = 1; await page.click('#m3-sel-add'); await page.waitForTimeout(300);
    await edit305();
    const saidA = await say('The model changed while the check ran; nothing was added. Add the face again.'); await page.waitForTimeout(3500); await checked(page);
    const a = await docNow(page);
    // (b) Use for → Fixed temperature waits for its check; meanwhile Fixed temperature 1 goes to 300 K again (the edit)
    await page.click('#m3-faces li[data-face="5"]'); await page.selectOption('#m3-use', 'fixed'); await page.fill('#m3-use-temp', '310');
    hold = 1; await page.click('#m3-use-go'); await page.waitForTimeout(300);
    await setFirst('300');
    const saidB = await say('The model changed while the check ran; nothing was written.'); await page.waitForTimeout(3500); await checked(page);
    const b = await docNow(page);
    const ptA = a.physics.heat.prescribed_temperature, ptB = b.physics.heat.prescribed_temperature, comp = d => d.geometry.components.stack3d;
    const rows = [saidA && JSON.stringify(ptA) === JSON.stringify({z0: '305 K'}) && !comp(a).selections,
      saidB && JSON.stringify(ptB) === JSON.stringify({z0: '300 K'})];
    record('changed-while-checking', rows.every(Boolean) && !seen.pageErrors.length, {passed: rows.filter(Boolean).length, of: 2, saidA, ptA, selectionsA: comp(a).selections ?? null, saidB, ptB, pageErrors: seen.pageErrors});
    await ctx.close();
  }
  if (want('follow-feature')) {
    const {page, seen, ctx} = await open(browser);
    const state = () => page.evaluate(() => ({settings: (document.getElementById('inspector')?.textContent || '').trim().slice(0, 120),
      selected: document.querySelector('#tree [aria-selected="true"]')?.dataset.m3Node ?? null, messages: document.getElementById('mp-messages')?.textContent || ''}));
    // (a) card 2: Fixed temperature 2 (z1, 301 K) set to 300 K joins Fixed temperature 1 (equal values group on the builder route)
    await page.waitForSelector('[data-model3d-card="via-slab-3d"]');
    await page.click('[data-model3d-card="via-slab-3d"]'); await checked(page);
    await page.click('#tree [data-m3-node="heat:fixed:z1"]'); const s = '[data-m3-heat="fixed"][data-m3-key="z1"]';
    await page.fill(s, '300'); await page.press(s, 'Enter'); await checked(page); await page.waitForTimeout(300);
    const a = await state();
    // (b) card 1 in a new page: Add picked face 6 on Fixed temperature 1, then Edit › Undo
    const {page: p2, seen: s2} = await open(browser, undefined, '/workspace', ctx);
    await p2.waitForSelector('[data-model3d-card="layer-stack-3d"]');
    await p2.click('[data-model3d-card="layer-stack-3d"]'); await checked(p2);
    await p2.click('#tree [data-m3-node="heat:fixed:z0"]'); await p2.waitForSelector('#m3-sel-add');
    await p2.click('#m3-faces li[data-face="6"]'); await p2.click('#m3-sel-add');
    await p2.waitForFunction(() => (document.getElementById('mp-messages')?.textContent || '').includes('Face 6 added to Fixed temperature 1.'), null, {timeout: 30000}); await checked(p2);
    await p2.click('#undo-edit'); await checked(p2); await p2.waitForTimeout(300);
    const b = await p2.evaluate(() => ({settings: (document.getElementById('inspector')?.textContent || '').trim().slice(0, 120),
      selected: document.querySelector('#tree [aria-selected="true"]')?.dataset.m3Node ?? null, messages: document.getElementById('mp-messages')?.textContent || ''}));
    const rows = [a.selected === 'heat:fixed:z0' && /^Fixed temperature/.test(a.settings),
      b.selected === 'heat:fixed:z0' && /^Fixed temperature/.test(b.settings) && !b.messages.includes('Face 6 added to Fixed temperature 1.')];
    record('follow-feature', rows.every(Boolean) && !seen.pageErrors.length && !s2.pageErrors.length, {passed: rows.filter(Boolean).length, of: 2,
      a: {...a, messages: a.messages.slice(0, 160)}, b: {...b, messages: b.messages.slice(0, 160)}, pageErrors: [...seen.pageErrors, ...s2.pageErrors]});
    await ctx.close();
  }
  if (want('generated-names')) {
    const {page, seen, ctx} = await open(browser);
    await page.waitForSelector('[data-model3d-card="layer-stack-3d"]');
    await page.click('[data-model3d-card="layer-stack-3d"]'); await checked(page);
    const addFixed = async (name, value) => { await page.click('#tree [data-m3-node="heat"]'); await page.waitForSelector('[data-m3-add-fixed]');
      await page.fill('[data-m3-add-fixed] input[name=name]', name); await page.fill('[data-m3-add-fixed] input[name=value]', value);
      await page.click('[data-m3-add-fixed] button[type=submit]');      // written once the server's check of the edit answers
      await page.waitForSelector(`#tree [data-m3-node="heat:fixed:${name}"]`, {timeout: 30000}); await checked(page); };
    const addFace = async (node, id) => { await page.click(`#tree [data-m3-node="${node}"]`); await page.waitForSelector('#m3-sel-add');
      await page.click(`#m3-faces li[data-face="${id}"]`); await page.click('#m3-sel-add');
      await page.waitForFunction(id => (document.getElementById('mp-messages')?.textContent || '').includes(`Face ${id} added to`), id, {timeout: 30000}); await checked(page); };
    const labels = () => page.evaluate(() => [...document.querySelectorAll('#m3-values tr th')].map(t => t.textContent));
    await addFixed('z1', '300'); await addFace('heat:fixed:z1', 13);
    let d = await docNow(page); const key = Object.keys(d.physics.heat.prescribed_temperature).find(k => k.startsWith('fixed_temperature_'));
    const entry = JSON.stringify(d.geometry.components.stack3d.selections[key]);
    await page.click('#m3-run'); await completed(page, 1); await page.waitForTimeout(300);
    await page.click('#tree [data-m3-node="heat:fixed:z0"]'); await page.click('[data-m3-unfixed="z0"]'); await checked(page);
    d = await docNow(page);
    const one = key === 'fixed_temperature_2' && JSON.stringify(d.geometry.components.stack3d.selections[key]) === entry && Object.keys(d.physics.heat.prescribed_temperature).join() === key;
    await page.click('#m3-run'); await completed(page, 2); await page.waitForTimeout(300);
    const run2 = await labels();
    const row = await page.evaluate(k => document.querySelector(`#tree [data-m3-node="heat:fixed:${k}"]`)?.textContent ?? '', key);
    await page.click(`#tree [data-m3-node="heat:fixed:${key}"]`); await page.waitForTimeout(200);
    const keyLine = await page.evaluate(() => document.getElementById('m3-fixed-key')?.textContent ?? '');
    const two = /Fixed temperature 1.*2 faces · 300 K/.test(row) && run2.includes(`Heat rate through Fixed temperature 1 (${key})`) && keyLine === `Key: ${key}`;
    await addFixed('z0', '300'); await addFace('heat:fixed:z0', 20);
    d = await docNow(page); const keys = Object.keys(d.physics.heat.prescribed_temperature);
    const three = keys.includes('fixed_temperature_3') && !keys.some(k => /_\d+_\d+$/.test(k));
    await page.click('#tree [data-m3-node="run:1"]'); await page.waitForTimeout(300); const run1 = await labels();
    const four = run1.some(l => l.endsWith(`(${key})`)) && run2.some(l => l.endsWith(`(${key})`));
    const rows = [one, two, three, four];
    record('generated-names', rows.every(Boolean) && !seen.pageErrors.length, {passed: rows.filter(Boolean).length, of: 4, key, row, keyLine, run1, run2, keys, pageErrors: seen.pageErrors});
    await ctx.close();
  }
  if (want('current-geometry-highlight')) {
    const {page, seen, ctx} = await open(browser);
    await page.waitForSelector('[data-model3d-card="layer-stack-3d"]');
    await page.click('[data-model3d-card="layer-stack-3d"]'); await checked(page);
    const red = id => page.evaluate(async id => { await new Promise(r => requestAnimationFrame(() => requestAnimationFrame(r)));
      const c = document.getElementById(id); if (!c) return null; const t = document.createElement('canvas'); t.width = c.width; t.height = c.height;
      const g = t.getContext('2d'); g.drawImage(c, 0, 0); const d = g.getImageData(0, 0, t.width, t.height).data; let n = 0;
      for (let i = 0; i < d.length; i += 4) if (Math.abs(d[i] - 209) <= 12 && Math.abs(d[i + 1] - 36) <= 12 && Math.abs(d[i + 2] - 47) <= 12) n++;
      return n; }, id);
    const lit = id => page.evaluate(i => document.getElementById(i)?.dataset.highlight ?? null, id);
    // read only once the check of the current model has answered: while it runs no face is lit (Y6b-4), which would
    // pass (1) and (2) for the wrong reason; the pixels are read after two frames (red)
    await page.click('#tree [data-m3-node="heat"]'); await page.waitForSelector('[data-m3-add-fixed]');
    await page.fill('[data-m3-add-fixed] input[name=name]', 'z1'); await page.fill('[data-m3-add-fixed] input[name=value]', '310');
    await page.click('[data-m3-add-fixed] button[type=submit]');
    await page.waitForSelector('#tree [data-m3-node="heat:fixed:z1"]', {timeout: 30000}); await checked(page);
    await page.click('#m3-mesh'); await page.waitForFunction(() => /^Ready/.test(document.getElementById('m3-mesh-progress')?.textContent || ''), null, {timeout: 180000});
    await page.click('#m3-run'); await completed(page, 1);
    await page.click('#tree [data-m3-node="feature:1"]');
    const n = await checks(page); await page.click('[data-m3-act="delete"]'); await answeredAfter(page, n);
    await page.click('#tree [data-m3-node="heat:fixed:z1"]'); await opened(page, 'Fixed temperature');
    // the kept mesh and Run 1 are of the earlier geometry: read each once its stage shows the banner that says so
    await page.click('[data-m3-pane="mesh"]'); await page.waitForSelector('#m3-mesh-canvas'); await page.waitForSelector('.m3-last');
    await page.click('[data-m3-view="+z"]');
    const mesh = {lit: await lit('m3-mesh-canvas'), red: await red('m3-mesh-canvas'), banner: await page.evaluate(() => document.querySelector('.m3-last')?.textContent ?? '')};
    await page.click('[data-m3-pane="result"]'); await page.waitForSelector('#m3-result-canvas');
    await page.waitForFunction(() => /^Run 1: inputs changed/.test(document.querySelector('.m3-last')?.textContent || ''), null, {timeout: 10000});
    await page.click('[data-m3-view="+z"]');
    const result = {lit: await lit('m3-result-canvas'), red: await red('m3-result-canvas'), banner: await page.evaluate(() => document.querySelector('.m3-last')?.textContent ?? '')};
    await page.click('[data-m3-pane="geometry"]'); await page.click('#m3-mesh');
    await page.waitForFunction(() => /^Ready/.test(document.getElementById('m3-mesh-progress')?.textContent || ''), null, {timeout: 180000});
    await page.click('#tree [data-m3-node="heat:fixed:z1"]'); await opened(page, 'Fixed temperature');
    // the new mesh is the one shown once the stage has no "earlier geometry" banner
    await page.click('[data-m3-pane="mesh"]'); await page.waitForFunction(() => document.getElementById('m3-mesh-canvas') && !document.querySelector('.m3-last'), null, {timeout: 30000});
    await page.click('[data-m3-view="+z"]');
    const z1 = (await serverCheck(page, await docNow(page))).display.faces.filter(f => f.tag === 'z1').map(f => f.id).join(',');
    const current = {lit: await lit('m3-mesh-canvas'), red: await red('m3-mesh-canvas'), z1};
    const rows = [mesh.lit === '' && mesh.red === 0, result.lit === '' && result.red === 0, !!current.lit && current.lit === z1 && current.red > 0];
    record('current-geometry-highlight', rows.every(Boolean) && !seen.pageErrors.length, {passed: rows.filter(Boolean).length, of: 3, mesh, result, current, pageErrors: seen.pageErrors});
    await ctx.close();
  }
  if (want('selector-forms')) {
    const {page, seen, ctx} = await open(browser);
    await page.waitForSelector('[data-model3d-card="layer-stack-3d"]');
    await page.click('[data-model3d-card="layer-stack-3d"]'); await checked(page);
    const doc = structuredClone(CARD), sel = doc.geometry.components.stack3d.selections = {around: {boundary: {of: 'via'}}, cu: {region: {material: 'Cu'}},
      mixed: {boundary: {any: ['z0', {of: 'via'}]}}, feat: {boundary: 'via'}, f2: {boundary: {feature: 'via'}}, prov: {boundary: {provenance: 'stack.top.top'}},
      a: {boundary: 'b'}, b: {boundary: 'c'}, c: {boundary: 'd'}, d: {boundary: 'z1'}};
    let n = await checks(page); await openFile(page, 'selections.json', session(doc)); await answeredAfter(page, n);
    const server = Object.fromEntries((await serverCheck(page, doc)).selections.map(s => [s.name, s]));
    const rows = [];let objects = 0;
    for (const name of Object.keys(sel)) {
      const rowNote = await note(page, `selection:${name}`);
      await page.click(`#tree [data-m3-node="selection:${name}"]`); await opened(page, `Selection ${name}`);
      const got = await page.evaluate(() => ({faces: document.getElementById('m3-sel-faces')?.textContent ?? '', lit: document.getElementById('m3-canvas')?.dataset.highlight ?? null,
        text: document.getElementById('inspector')?.textContent ?? ''}));
      objects += got.text.split('[object Object]').length - 1;
      const s = server[name], region = s.kind === 'region', n = s.entries.length;
      const want = region ? 'region' : `${n} face${n === 1 ? '' : 's'}`;
      rows.push({name, note: rowNote, faces: got.faces, lit: got.lit, entries: s.entries,
        counts: (rowNote || '').endsWith(want) && (region ? /region selection/.test(got.faces) : got.faces.startsWith(want)),
        lights: region ? got.lit === '' : got.lit === s.entries.join(',')});
    }
    const one = rows.every(r => r.counts), two = rows.every(r => r.lights) && objects === 0;
    // a 2D component first: the 3D component is the one written
    const twoDoc = structuredClone(CARD);
    twoDoc.geometry.components = {fp: {dimension: '2d', length_unit: 'um', depth: null, domain: {xmin: 0, xmax: 1, ymin: 0, ymax: 1}, background: {material: 'Si'}, features: []}, ...twoDoc.geometry.components};
    twoDoc.geometry.components.stack3d.selections = {lid: {boundary: 'stack.top.top'}};
    n = await checks(page); await openFile(page, 'two-components.json', session(twoDoc)); await answeredAfter(page, n);
    const lidNote = await note(page, 'selection:lid');
    await page.click('#tree [data-m3-node="selection:lid"]'); await page.waitForSelector('#m3-sel-add');
    await page.click('#m3-faces li[data-face="6"]'); await page.click('#m3-sel-add');
    const added = await page.waitForFunction(() => (document.getElementById('mp-messages')?.textContent || '').includes('Face 6 added to lid.'), null, {timeout: 30000}).then(() => true, () => false);
    await answeredAfter(page, n + 1).catch(() => {});
    const after = await docNow(page);
    const three = added && /1 face$/.test(lidNote || '') && JSON.stringify(after.geometry.components.stack3d.selections.lid) === JSON.stringify({boundary: {any: ['stack.top.top', 'stack.sub.domain.x0']}}) && !after.geometry.components.fp.selections;
    record('selector-forms', one && two && three && !seen.pageErrors.length, {passed: [one, two, three].filter(Boolean).length, of: 3, rows, objects, lidNote, added, lid: after.geometry.components.stack3d.selections.lid, fp: after.geometry.components.fp.selections ?? null, pageErrors: seen.pageErrors});
    await ctx.close();
  }
  if (want('extrude-selection-list')) {
    const {page, seen, ctx} = await open(browser);
    await page.waitForSelector('[data-model3d-card="layer-stack-3d"]');
    await page.click('[data-model3d-card="layer-stack-3d"]'); await checked(page);
    const lone = structuredClone(CARD), comp = lone.geometry.components.stack3d;
    comp.features = comp.features.filter(f => f.type === 'layers'); delete lone.physics.heat.heat_source_density;
    delete lone.mesh.controls;      // written here, not through Delete: the card's via control goes by hand, as a lone layers feature takes none
    await openChecked(page, 'lone-layers.json', session(lone));
    const ids = await faceIds(page, lone);
    await page.click('#tree [data-m3-node="heat:fixed:z0"]'); await page.waitForSelector('#m3-sel-add');
    await pickFace(page, ids['stack.sub.domain.x0']); await addPicked(page, `Face ${ids['stack.sub.domain.x0']} added to Fixed temperature 1.`);
    await pickFace(page, ids['stack.oxide.domain.y1']); await addPicked(page, `Face ${ids['stack.oxide.domain.y1']} added to Fixed temperature 1.`);
    await checked(page).catch(() => {});
    const doc = await docNow(page), a = await serverCheck(page, doc);
    const server = Object.fromEntries((a.boundary_keys || []).map(k => [k.key, k.faces ? k.faces.map(i => `face ${i}`).join(', ') : null]));
    const items = await page.evaluate(() => [...document.querySelectorAll('#m3-sel-list [data-m3-sel-item]')].map(li => [li.dataset.m3SelItem, li.querySelector('small')?.textContent ?? '']));
    const ok = a.mesh?.estimate?.route === 'extrude' && JSON.stringify(items.map(x => x[0])) === JSON.stringify(['z0', 'left', 'top'])
      && items.every(([k, s]) => s !== '' && s === server[k]);
    record('extrude-selection-list', ok && !seen.pageErrors.length, {passed: ok ? 1 : 0, of: 1, items, server, pageErrors: seen.pageErrors});
    await ctx.close();
  }
  if (want('route-from-check')) {
    const {page, seen, ctx} = await open(browser);
    await page.waitForSelector('[data-model3d-card="layer-stack-3d"]');
    await page.click('[data-model3d-card="layer-stack-3d"]'); await checked(page);
    const lone = structuredClone(CARD), comp = lone.geometry.components.stack3d;
    comp.features = comp.features.filter(f => f.type === 'layers'); delete lone.physics.heat.heat_source_density; lone.mesh.element_size = '0.5 um';
    delete lone.mesh.controls;      // written here, not through Delete: the card's via control goes by hand, as a lone layers feature takes none
    await openChecked(page, 'lone-layers-fine.json', session(lone));
    // the route is the check answer's, answered while the mesh size is refused: Use for -> Fixed temperature names the side and writes it
    const ids = await faceIds(page, lone), x0 = ids['stack.sub.domain.x0'];
    const answered = (await serverCheck(page, await docNow(page)));
    await page.click(`#m3-faces li[data-face="${x0}"]`); await page.selectOption('#m3-use', 'fixed'); await page.waitForTimeout(150);
    const fill = await page.evaluate(() => document.getElementById('m3-use-name')?.value ?? null);
    await page.fill('#m3-use-temp', '300'); await page.click('#m3-use-go');
    await page.waitForFunction(() => /left/.test(document.getElementById('mp-messages')?.textContent || ''), null, {timeout: 30000}).catch(() => {});
    await checked(page).catch(() => {});
    const after = await docNow(page), pt = after.physics.heat.prescribed_temperature;
    const one = answered.route === 'extrude' && answered.mesh?.ok === false && fill === 'left' && pt.left === '300 K'
      && JSON.stringify(after.geometry.components.stack3d.selections ?? {}) === JSON.stringify(comp.selections ?? {});
    // while the current document's check has not answered, the route is not known: the page says to wait and writes nothing
    const WAIT = 'Wait for the check to answer, then use the face.', FIXED = 'The check is running: adding or removing faces and Delete wait for its answer.';
    await page.route('**/api/model3d/check', async r => { await new Promise(res => setTimeout(res, 3000)); await r.continue().catch(() => {}); });
    await page.click('#tree [data-m3-node="mesh"]');
    await page.fill('[data-m3-field="mesh.element_size"]', '2 um'); await page.press('[data-m3-field="mesh.element_size"]', 'Enter');
    await page.waitForFunction(() => document.getElementById('mp-messages')?.dataset.m3State === 'checking', null, {timeout: 2000}).catch(() => {});
    await page.click('#tree [data-m3-node="heat:fixed:z0"]');
    const wait = await page.waitForFunction(() => document.getElementById('m3-fixed-wait')?.textContent ?? null, null, {timeout: 2000}).then(h => h.jsonValue()).catch(() => null);
    const rows = await page.evaluate(() => [...document.querySelectorAll('#tree [data-m3-node^="heat:fixed:"]')].map(n => n.dataset.m3Node));
    await page.click(`#m3-faces li[data-face="${x0}"]`).catch(() => {}); await page.selectOption('#m3-use', 'fixed').catch(() => {});
    const useWhy = await page.evaluate(() => { const e = document.getElementById('m3-use-route'); return e && !e.hidden ? e.textContent : null; });
    const go = await page.evaluate(() => document.getElementById('m3-use-go')?.disabled ?? null);
    await page.unroute('**/api/model3d/check'); await checked(page).catch(() => {});
    const later = await docNow(page);      // the page saves no file while a check runs, so the document is read after it
    const two = wait === FIXED && useWhy === WAIT && go === true && rows.includes('heat:fixed:left') && rows.includes('heat:fixed:z0')
      && JSON.stringify(later.physics.heat.prescribed_temperature) === JSON.stringify(pt)
      && JSON.stringify(later.geometry.components.stack3d.selections ?? {}) === JSON.stringify(comp.selections ?? {});
    record('route-from-check', one && two && !seen.pageErrors.length, {passed: [one, two].filter(Boolean).length, of: 2, fill, pt, route: answered.route,
      wait, useWhy, go, rows, pageErrors: seen.pageErrors});
    await ctx.close();
  }
  if (want('one-fixed-per-face')) {
    const {page, seen, ctx} = await open(browser);
    await page.waitForSelector('[data-model3d-card="layer-stack-3d"]');
    await page.click('[data-model3d-card="layer-stack-3d"]'); await checked(page);
    const two = structuredClone(CARD), comp = two.geometry.components.stack3d;
    comp.selections = {...(comp.selections || {}), fixed_temperature_2: {boundary: {any: ['stack.sub.domain.x0', 'stack.top.domain.x1']}}};
    two.physics.heat.prescribed_temperature = {z0: '300 K', fixed_temperature_2: '310 K'};
    await openChecked(page, 'two-fixed.json', session(two));
    const said = text => page.waitForFunction(t => (document.getElementById('mp-messages')?.textContent || '').includes(t), text, {timeout: 30000})
      .then(() => true).catch(() => false);
    // (1) face 6 (stack.sub.domain.x0, in Fixed temperature 2): Use for → Fixed temperature 320
    await pickFace(page, 6); await page.selectOption('#m3-use', 'fixed'); await page.waitForTimeout(150);
    const fill = await page.evaluate(() => document.getElementById('m3-use-name')?.value ?? null);
    await page.fill('#m3-use-temp', '320'); await page.click('#m3-use-go');
    const one = fill === 'stack.sub.domain.x0' && await said('Face 6 is already in Fixed temperature 2.');
    // (2) Heat transfer → Add fixed temperature on stack.top.domain.x1 (face 13, in Fixed temperature 2), 330
    await page.click('#tree [data-m3-node="heat"]'); await page.waitForSelector('[data-m3-add-fixed]');
    await page.fill('[data-m3-add-fixed] input[name=name]', 'stack.top.domain.x1'); await page.fill('[data-m3-add-fixed] input[name=value]', '330');
    await page.click('[data-m3-add-fixed] button[type=submit]');
    const second = await said('Face 13 is already in Fixed temperature 2.');
    await checked(page).catch(() => {});
    const after = await docNow(page), pt = after.physics.heat.prescribed_temperature;
    const same = JSON.stringify(pt) === JSON.stringify(two.physics.heat.prescribed_temperature)
      && JSON.stringify(after.geometry.components.stack3d.selections) === JSON.stringify(comp.selections);
    record('one-fixed-per-face', one && second && same && !seen.pageErrors.length, {passed: [one, second && same].filter(Boolean).length, of: 2, fill, pt,
      pageErrors: seen.pageErrors});
    await ctx.close();
  }
  if (want('fixed-selection-forms')) {
    const {page, seen, ctx} = await open(browser);
    await page.waitForSelector('[data-model3d-card="layer-stack-3d"]');
    await page.click('[data-model3d-card="layer-stack-3d"]'); await checked(page);
    const withFixed2 = selector => { const d = structuredClone(CARD), c = d.geometry.components.stack3d;
      c.selections = {...(c.selections || {}), fixed_temperature_2: {boundary: selector}};
      d.physics.heat.prescribed_temperature = {z0: '300 K', fixed_temperature_2: '310 K'}; return d; };
    const LOCK = 'fixed_temperature_2 belongs to Fixed temperature 2; add or remove its faces there.';
    const pageOf = () => page.evaluate(() => ({items: [...document.querySelectorAll('#m3-sel-list [data-m3-sel-item]')].map(li => li.dataset.m3SelItem),
      add: !!document.getElementById('m3-sel-add'), readOnly: document.getElementById('m3-fixed-readonly')?.textContent ?? null,
      faces: document.getElementById('m3-fixed-faces')?.textContent ?? null, del: !!document.querySelector('[data-m3-unfixed="fixed_temperature_2"]')}));
    const lockOf = async () => { await page.click('#tree [data-m3-node="selection:fixed_temperature_2"]');
      return page.evaluate(() => ({locked: document.getElementById('m3-sel-locked')?.textContent ?? null})); };
    const deleteFeature = async () => { await page.click('#tree [data-m3-node="heat:fixed:fixed_temperature_2"]');
      const n = await checks(page); await page.click('[data-m3-unfixed="fixed_temperature_2"]'); await answeredAfter(page, n);
      const d = await docNow(page); return {pt: d.physics.heat.prescribed_temperature, sel: d.geometry.components.stack3d.selections?.fixed_temperature_2 ?? null}; };
    // (1) a plain name: locked, listed as one entry, Add picked face 6 makes a list of two, Delete removes key and selection
    await openChecked(page, 'plain.json', session(withFixed2('stack.top.domain.x1')));
    const lock1 = await lockOf();
    await page.click('#tree [data-m3-node="heat:fixed:fixed_temperature_2"]'); const page1 = await pageOf();
    await pickFace(page, 6); const n = await checks(page); await page.click('#m3-sel-add');
    await page.waitForFunction(() => (document.getElementById('mp-messages')?.textContent || '').includes('Face 6 added to Fixed temperature 2.'), null, {timeout: 30000}).catch(() => {});
    await answeredAfter(page, n);
    const added = (await docNow(page)).geometry.components.stack3d.selections.fixed_temperature_2;
    const del1 = await deleteFeature();
    const one = lock1.locked === LOCK && JSON.stringify(page1.items) === '["stack.top.domain.x1"]' && page1.add && page1.del
      && JSON.stringify(added) === JSON.stringify({boundary: {any: ['stack.top.domain.x1', 'stack.sub.domain.x0']}})
      && JSON.stringify(del1.pt) === '{"z0":"300 K"}' && del1.sel === null;
    // (2) a form the page does not edit: locked, read-only with the server's faces, no Add picked face; Delete removes both
    await openChecked(page, 'other.json', session(withFixed2({provenance: 'stack.top.domain.x1'})));
    const lock2 = await lockOf();
    await page.click('#tree [data-m3-node="heat:fixed:fixed_temperature_2"]'); const page2 = await pageOf();
    const del2 = await deleteFeature();
    const two = lock2.locked === LOCK && page2.readOnly === 'fixed_temperature_2 is written in a form this page does not edit; it is shown as the server resolves it.'
      && page2.faces === 'face 13' && !page2.add && page2.items.length === 0 && page2.del
      && JSON.stringify(del2.pt) === '{"z0":"300 K"}' && del2.sel === null;
    record('fixed-selection-forms', one && two && !seen.pageErrors.length, {passed: [one, two].filter(Boolean).length, of: 2, lock1, page1, added, del1, lock2, page2, del2,
      pageErrors: seen.pageErrors});
    await ctx.close();
  }
  if (want('new-selection-guard')) {
    const {page, seen, ctx} = await open(browser);
    await page.waitForSelector('[data-model3d-card="layer-stack-3d"]');
    await page.click('[data-model3d-card="layer-stack-3d"]'); await checked(page);
    // Use for → New selection on face 5, its request delayed 3 s; Fixed temperature 1 set to 305 K meanwhile
    await page.route('**/api/model3d/selection', async r => { await new Promise(res => setTimeout(res, 3000)); await r.continue().catch(() => {}); });
    await pickFace(page, 5); await page.selectOption('#m3-use', 'new'); await page.click('#m3-use-go');
    await page.click('#tree [data-m3-node="heat:fixed:z0"]');
    const field = '[data-m3-heat="fixed"][data-m3-key="z0"]';
    await page.waitForSelector(field); await page.fill(field, '305'); await page.press(field, 'Enter');
    const words = 'The model changed while the check ran; no selection was made. Use the face again.';
    const said = await page.waitForFunction(t => (document.getElementById('mp-messages')?.textContent || '').includes(t), words, {timeout: 30000})
      .then(() => true).catch(() => false);
    await page.unroute('**/api/model3d/selection'); await checked(page).catch(() => {});
    const after = await docNow(page);
    const kept = after.physics.heat.prescribed_temperature.z0 === '305 K'
      && JSON.stringify(after.geometry.components.stack3d.selections ?? {}) === JSON.stringify(CARD.geometry.components.stack3d.selections ?? {});
    record('new-selection-guard', said && kept && !seen.pageErrors.length, {passed: said && kept ? 1 : 0, of: 1, said, z0: after.physics.heat.prescribed_temperature.z0,
      selections: after.geometry.components.stack3d.selections ?? null, pageErrors: seen.pageErrors});
    await ctx.close();
  }
  if (want('selection-page-follows')) {
    const {page, seen, ctx} = await open(browser);
    await page.waitForSelector('[data-model3d-card="layer-stack-3d"]');
    await page.click('[data-model3d-card="layer-stack-3d"]'); await checked(page);
    // Fixed temperature 1 (z0), Add picked face 6: the key becomes fixed_temperature_1; open that selection's page, then Undo
    await page.click('#tree [data-m3-node="heat:fixed:z0"]'); await page.waitForSelector('#m3-sel-add');
    await pickFace(page, 6); await page.click('#m3-sel-add');
    await page.waitForSelector('#tree [data-m3-node="selection:fixed_temperature_1"]', {timeout: 30000}); await checked(page);
    await page.click('#tree [data-m3-node="selection:fixed_temperature_1"]');
    const before = await page.evaluate(() => document.getElementById('m3-sel-locked')?.textContent ?? null);
    await page.click('[data-m3-undo]'); await checked(page);
    await page.waitForSelector('[data-m3-heat="fixed"][data-m3-key="z0"]', {timeout: 30000}).catch(() => {});
    const after = await page.evaluate(() => ({open: document.querySelector('#tree [aria-current], #tree .selected, #tree [aria-selected="true"]')?.dataset.m3Node ?? null,
      heading: document.querySelector('#inspector h3')?.textContent ?? null, field: !!document.querySelector('[data-m3-heat="fixed"][data-m3-key="z0"]')}));
    const ok = before === 'fixed_temperature_1 belongs to Fixed temperature 1; add or remove its faces there.' && after.heading === 'Fixed temperature' && after.field;
    record('selection-page-follows', ok && !seen.pageErrors.length, {passed: ok ? 1 : 0, of: 1, before, after, pageErrors: seen.pageErrors});
    await ctx.close();
  }
  if (want('route-selection-words')) {
    const {page, seen, ctx} = await open(browser);
    await page.waitForSelector('[data-model3d-card="layer-stack-3d"]');
    await page.click('[data-model3d-card="layer-stack-3d"]'); await checked(page);
    // the lone layers document (extrude route) with lid = {boundary: domain.z1}, then card 2 (builder route) with the same
    const lone = structuredClone(CARD), comp = lone.geometry.components.stack3d;
    comp.features = comp.features.filter(f => f.type === 'layers'); delete lone.physics.heat.heat_source_density;
    delete lone.mesh.controls;      // written here, not through Delete: the card's via control goes by hand, as a lone layers feature takes none
    comp.selections = {lid: {boundary: 'domain.z1'}};
    const card2 = structuredClone(CARD2);
    Object.values(card2.geometry.components).find(c => c.dimension === '3d').selections = {lid: {boundary: 'domain.z1'}};
    const seenOf = async (name, doc, route) => { await openChecked(page, name, session(doc));
      // the opened file's tree once its own check has answered: a note that names this route, or a face count
      const note = await page.waitForFunction(r => { const t = document.querySelector('#tree [data-m3-node="selection:lid"] .m3-note')?.textContent || '';
        return t.includes(`the ${r} route`) || / faces?$/.test(t) ? t : null; }, route, {timeout: 30000}).then(h => h.jsonValue()).catch(() => null);
      await page.click('#tree [data-m3-node="selection:lid"]');
      return {note, page: await page.evaluate(() => document.getElementById('m3-sel-faces')?.textContent ?? null)}; };
    const extrude = await seenOf('lone.json', lone, 'extrude'), builder = await seenOf('card2.json', card2, 'builder');
    const ok = extrude.note === 'the extrude route takes no selections' && extrude.page === 'the extrude route takes no selections'
      && builder.note === 'the builder route takes no selections' && builder.page === 'the builder route takes no selections';
    record('route-selection-words', ok && !seen.pageErrors.length, {passed: ok ? 1 : 0, of: 1, extrude, builder, pageErrors: seen.pageErrors});
    await ctx.close();
  }
  if (want('named-selection-lock')) {
    const {page, seen, ctx} = await open(browser);
    await page.waitForSelector('[data-model3d-card="layer-stack-3d"]');
    await page.click('[data-model3d-card="layer-stack-3d"]'); await checked(page);
    const LOCK = n => `lid belongs to Fixed temperature ${n}; add or remove its faces there.`;
    const addFixed = async (name, value) => { await page.click('#tree [data-m3-node="heat"]'); await page.waitForSelector('[data-m3-add-fixed]');
      await page.fill('[data-m3-add-fixed] input[name=name]', name); await page.fill('[data-m3-add-fixed] input[name=value]', value);
      await page.press('[data-m3-add-fixed] input[name=value]', 'Enter');
      await page.waitForSelector(`#tree [data-m3-node="heat:fixed:${name}"]`, {timeout: 30000}); await checked(page); };
    const lidPage = async () => { await page.click('#tree [data-m3-node="selection:lid"]'); await opened(page, 'Selection lid');
      return page.evaluate(() => ({locked: document.getElementById('m3-sel-locked')?.textContent ?? null, add: !!document.getElementById('m3-sel-add'),
        remove: document.querySelectorAll('[data-m3-sel-remove]').length, del: !!document.querySelector('#inspector [data-m3-unselect]')})); };
    // (a) Add fixed temperature stack.sub.domain.x0 305; face 13 → New selection lid; Add fixed temperature lid 310; face 6 on lid
    await addFixed('stack.sub.domain.x0', '305');
    await pickFace(page, 13); await page.selectOption('#m3-use', 'new'); await page.fill('#m3-use-name', 'lid'); await page.click('#m3-use-go');
    await page.waitForSelector('#tree [data-m3-node="selection:lid"]', {timeout: 30000}); await checked(page);
    await addFixed('lid', '310');
    const pageA = await lidPage();
    await page.click('#tree [data-m3-node="heat:fixed:lid"]'); await opened(page, 'Fixed temperature');
    await pickFace(page, 6); await page.click('#m3-sel-add');
    const said = await page.waitForFunction(() => (document.getElementById('mp-messages')?.textContent || '').includes('Face 6 is already in Fixed temperature 2.'),
      null, {timeout: 30000}).then(() => true, () => false);
    const docA = await docNow(page);
    const one = pageA.locked === LOCK(3) && !pageA.add && pageA.remove === 0 && !pageA.del && said
      && JSON.stringify(docA.physics.heat.prescribed_temperature) === JSON.stringify({z0: '300 K', 'stack.sub.domain.x0': '305 K', lid: '310 K'})
      && JSON.stringify(docA.geometry.components.stack3d.selections) === JSON.stringify({lid: {boundary: 'stack.top.domain.x1'}});
    // (b) lid = {any: [stack.top.domain.x1, stack.oxide.domain.x1]} at 310 K: locked; Fixed temperature 2's Delete removes key and selection
    const doc = structuredClone(CARD), comp = doc.geometry.components.stack3d;
    comp.selections = {lid: {boundary: {any: ['stack.top.domain.x1', 'stack.oxide.domain.x1']}}};
    doc.physics.heat.prescribed_temperature = {z0: '300 K', lid: '310 K'};
    let n = await checks(page); await openFile(page, 'lid.json', session(doc)); await answeredAfter(page, n);
    const pageB = await lidPage();
    await page.click('#tree [data-m3-node="heat:fixed:lid"]'); await opened(page, 'Fixed temperature');
    n = await checks(page); await page.click('[data-m3-unfixed="lid"]'); await answeredAfter(page, n);
    const docB = await docNow(page);
    const two = pageB.locked === LOCK(2) && !pageB.add && pageB.remove === 0 && !pageB.del
      && JSON.stringify(docB.physics.heat.prescribed_temperature) === '{"z0":"300 K"}' && !docB.geometry.components.stack3d.selections?.lid;
    record('named-selection-lock', one && two && !seen.pageErrors.length, {passed: [one, two].filter(Boolean).length, of: 2, pageA, said,
      a: {pt: docA.physics.heat.prescribed_temperature, sel: docA.geometry.components.stack3d.selections}, pageB,
      b: {pt: docB.physics.heat.prescribed_temperature, sel: docB.geometry.components.stack3d.selections ?? null}, pageErrors: seen.pageErrors});
    await ctx.close();
  }
  if (want('fixed-page-without-route')) {
    const {page, seen, ctx} = await open(browser);
    await page.waitForSelector('[data-model3d-card="layer-stack-3d"]');
    await page.click('[data-model3d-card="layer-stack-3d"]'); await checked(page);
    const field = '[data-m3-heat="fixed"][data-m3-key="z0"]';
    const pageOf = () => page.evaluate(f => ({heading: document.querySelector('#inspector h3')?.textContent ?? null, field: !!document.querySelector(f),
      words: document.getElementById('m3-fixed-wait')?.textContent ?? null, del: !!document.querySelector('[data-m3-unfixed]')}), field);
    // (1) a refused geometry (an unknown key on the via): Fixed temperature 1 says what blocks it and keeps its Temperature
    const bad = structuredClone(CARD); bad.geometry.components.stack3d.features[1].x = -1e6;
    let n = await checks(page); await openFile(page, 'refused.json', session(bad)); await answeredAfter(page, n);
    await page.click('#tree [data-m3-node="heat:fixed:z0"]'); await opened(page, 'Fixed temperature');
    const refusedPage = await pageOf();
    n = await checks(page); await page.fill(field, '305'); await page.press(field, 'Enter'); await answeredAfter(page, n);
    const refusedValue = (await docNow(page)).physics.heat.prescribed_temperature.z0;
    const one = refusedPage.field && !refusedPage.del && refusedPage.words === 'The geometry is refused (see Messages): fix it, then add or remove faces or delete this fixed temperature.'
      && refusedValue === '305 K';
    // (2) card 1, its check delayed 3 s: after Enter on the Temperature the page keeps the field while the check runs, then is whole
    n = await checks(page); await openFile(page, 'card.json', session(structuredClone(CARD))); await answeredAfter(page, n);
    await page.click('#tree [data-m3-node="heat:fixed:z0"]'); await opened(page, 'Fixed temperature');
    await page.route('**/api/model3d/check', async r => { await new Promise(res => setTimeout(res, 3000)); await r.continue().catch(() => {}); });
    n = await checks(page); await page.fill(field, '310'); await page.press(field, 'Enter');
    await page.waitForFunction(() => document.getElementById('mp-messages')?.dataset.m3State === 'checking', null, {timeout: 2000}).catch(() => {});
    const pending = await pageOf();
    await answeredAfter(page, n); await page.unroute('**/api/model3d/check');
    const answered = await pageOf();
    const two = pending.heading === 'Fixed temperature' && pending.field && pending.words === 'The check is running: adding or removing faces and Delete wait for its answer.'
      && answered.field && answered.del && answered.words === null;
    record('fixed-page-without-route', one && two && !seen.pageErrors.length, {passed: [one, two].filter(Boolean).length, of: 2, refusedPage, refusedValue,
      pending, answered, pageErrors: seen.pageErrors});
    await ctx.close();
  }
  if (want('selection-chain-lock')) {
    const {page, seen, ctx} = await open(browser);
    await page.waitForSelector('[data-model3d-card="layer-stack-3d"]');
    await page.click('[data-model3d-card="layer-stack-3d"]'); await checked(page);
    const docOf = prescribed => { const d = structuredClone(CARD);
      d.geometry.components.stack3d.selections = {lid: {boundary: 'inner'}, inner: {boundary: 'stack.top.domain.x1'}};
      d.physics.heat.prescribed_temperature = prescribed; return d; };
    const innerPage = async () => { await page.click('#tree [data-m3-node="selection:inner"]'); await opened(page, 'Selection inner');
      return page.evaluate(() => ({locked: document.getElementById('m3-sel-locked')?.textContent ?? null, add: !!document.getElementById('m3-sel-add'),
        del: !!document.querySelector('#inspector [data-m3-unselect]'), owner: document.getElementById('m3-sel-owner')?.dataset.m3OpenNode ?? null})); };
    // (1) lid → inner, keys z0, stack.sub.domain.x0 (face 6) and lid: inner is locked to Fixed temperature 3 through lid; its Open opens lid
    let n = await checks(page);
    await openFile(page, 'chain.json', session(docOf({z0: '300 K', 'stack.sub.domain.x0': '305 K', lid: '310 K'}))); await answeredAfter(page, n);
    const one = await innerPage();
    await page.click('#m3-sel-owner'); await opened(page, 'Fixed temperature');
    const ownerOpened = await page.evaluate(() => !!document.querySelector('[data-m3-heat="fixed"][data-m3-key="lid"]'));
    // (2) keys z0 and lid: inner is still locked; Form result's Delete of inner and of lid is refused in words naming the use
    n = await checks(page); await openFile(page, 'chain2.json', session(docOf({z0: '300 K', lid: '310 K'}))); await answeredAfter(page, n);
    const two = await innerPage();
    await page.click('#tree [data-m3-node="form"]'); await opened(page, 'Form result');
    await page.click('[data-m3-unselect="inner"]');
    const saidInner = await page.evaluate(() => document.getElementById('mp-messages')?.textContent || '');
    const after = await docNow(page);
    const LOCK = m => `inner belongs to Fixed temperature ${m} (through lid); add or remove its faces there.`;
    const ok1 = one.locked === LOCK(3) && !one.add && !one.del && one.owner === 'heat:fixed:lid' && ownerOpened;
    const ok2 = two.locked === LOCK(2) && !two.add && !two.del && /inner belongs to Fixed temperature 2 \(through lid\)/.test(saidInner)
      && JSON.stringify(after.geometry.components.stack3d.selections) === JSON.stringify({lid: {boundary: 'inner'}, inner: {boundary: 'stack.top.domain.x1'}});
    record('selection-chain-lock', ok1 && ok2 && !seen.pageErrors.length, {passed: [ok1, ok2].filter(Boolean).length, of: 2, one, ownerOpened, two,
      saidInner: saidInner.slice(0, 300), selections: after.geometry.components.stack3d.selections, pageErrors: seen.pageErrors});
    await ctx.close();
  }
  if (want('route-memory-per-document')) {
    const {page, seen, ctx} = await open(browser);
    await page.waitForSelector('[data-model3d-card="layer-stack-3d"]');
    await page.click('[data-model3d-card="layer-stack-3d"]'); await checked(page);
    const ONE = 'Only z0 is set here; the fixed temperature\'s other keys, if any, appear when the check answers.';
    const field = '[data-m3-heat="fixed"][data-m3-key="z0"]';
    const hold = () => page.route('**/api/model3d/check', async r => { await new Promise(res => setTimeout(res, 4000)); await r.continue().catch(() => {}); });
    // open a document (answered first, or with its check held), set Fixed temperature (z0) while no route is known, then read the document
    const setOnOpen = async (name, doc, value, held) => {
      if (held) await hold();
      let n = await checks(page); await openFile(page, name, session(doc));
      if (!held) await answeredAfter(page, n);
      await page.click('#tree [data-m3-node="heat:fixed:z0"]'); await opened(page, 'Fixed temperature');
      const shown = await page.evaluate(() => ({on: document.querySelector('#inspector h3 + p')?.textContent ?? null,
        one: document.getElementById('m3-fixed-one-key')?.textContent ?? null, words: document.getElementById('m3-fixed-wait')?.textContent ?? null}));
      n = await checks(page); await page.fill(field, value); await page.press(field, 'Enter');
      if (held) await page.unroute('**/api/model3d/check');
      await answeredAfter(page, n);
      return {shown, pt: (await docNow(page)).physics.heat.prescribed_temperature}; };
    const c2 = structuredClone(CARD2); c2.physics.heat.prescribed_temperature = {z0: '300 K', x0: '300 K', z1: '301 K'};
    const c1 = structuredClone(CARD); c1.physics.heat.prescribed_temperature = {z0: '300 K', z1: '300 K'};
    const bad = structuredClone(c2); Object.values(bad.geometry.components)[0].features[0].q = 1;
    // (1) card 1 answered, then card 2 with its check held: z0 alone, said
    const one = await setOnOpen('card2.json', c2, '310', true);
    // (2) card 2 answered, then card 1 with its check held: z0 alone, z1 untouched
    await setOnOpen('card2-again.json', c2, '300', false);
    const two = await setOnOpen('card1.json', c1, '320', true);
    // (4) card 1 answered, then card 2 refused: z0 alone, said, with the refusal's words
    await setOnOpen('card1-again.json', structuredClone(CARD), '300', false);
    const four = await setOnOpen('refused.json', bad, '330', false);
    const ok1 = one.shown.one === ONE && JSON.stringify(one.pt) === JSON.stringify({z0: '310 K', x0: '300 K', z1: '301 K'});
    const ok2 = two.shown.on === 'On z0.' && two.shown.one === ONE && JSON.stringify(two.pt) === JSON.stringify({z0: '320 K', z1: '300 K'});
    const ok4 = four.shown.one === ONE && /^The geometry is refused/.test(four.shown.words || '') && JSON.stringify(four.pt) === JSON.stringify({z0: '330 K', x0: '300 K', z1: '301 K'});
    record('route-memory-per-document', ok1 && ok2 && ok4 && !seen.pageErrors.length, {passed: [ok1, ok2, ok4].filter(Boolean).length, of: 3, one, two, four,
      pageErrors: seen.pageErrors});
    await ctx.close();
  }
  if (want('face-in-two')) {
    const {page, seen, ctx} = await open(browser);
    await page.waitForSelector('[data-model3d-card="layer-stack-3d"]');
    await page.click('[data-model3d-card="layer-stack-3d"]'); await checked(page);
    const doc = structuredClone(CARD);
    doc.geometry.components.stack3d.selections = {lid: {boundary: {any: ['stack.sub.domain.x0', 'stack.top.domain.x1']}}};
    doc.physics.heat.prescribed_temperature = {z0: '300 K', lid: '310 K', 'stack.sub.domain.x0': '320 K'};
    const n = await checks(page); await openFile(page, 'twice.json', session(doc)); await answeredAfter(page, n);
    const said = await page.evaluate(() => [...document.querySelectorAll('[data-m3-face-twice]')].map(e => e.textContent));
    const noProblems = await page.evaluate(() => /No problems/.test(document.getElementById('mp-messages')?.textContent || ''));
    const lidNote = await page.evaluate(() => document.querySelector('#tree [data-m3-node="heat:fixed:lid"] .m3-note')?.textContent ?? null);
    const ok = JSON.stringify(said) === JSON.stringify(['Face 6 is in Fixed temperature 2 and Fixed temperature 3; a face takes one fixed temperature: remove it from one of them.'])
      && !noProblems;
    record('face-in-two', ok && !seen.pageErrors.length, {passed: ok ? 1 : 0, of: 1, said, noProblems, lidNote, pageErrors: seen.pageErrors});
    await ctx.close();
  }
  if (want('open-resets')) {
    const {page, seen, ctx} = await open(browser);
    await page.waitForSelector('[data-model3d-card="layer-stack-3d"]');
    await page.click('[data-model3d-card="layer-stack-3d"]'); await checked(page);
    // (1) Fixed temperature (lid) deleted, then another session opened: no notice of the earlier model, no Undo
    const lidDoc = structuredClone(CARD); lidDoc.geometry.components.stack3d.selections = {lid: {boundary: 'stack.top.domain.x1'}};
    lidDoc.physics.heat.prescribed_temperature = {z0: '300 K', lid: '310 K'};
    let n = await checks(page); await openFile(page, 'lid.json', session(lidDoc)); await answeredAfter(page, n);
    await page.click('#tree [data-m3-node="heat:fixed:lid"]'); await opened(page, 'Fixed temperature');
    n = await checks(page); await page.click('[data-m3-unfixed="lid"]'); await answeredAfter(page, n);
    const deleted = await page.evaluate(() => (document.getElementById('mp-messages')?.textContent || '').includes('deleted'));
    const other = structuredClone(CARD); other.physics.heat.prescribed_temperature = {z0: '305 K'};
    n = await checks(page); await openFile(page, 'other.json', session(other)); await answeredAfter(page, n);
    const messages = await page.evaluate(() => ({text: document.getElementById('mp-messages')?.textContent || '', undo: !!document.querySelector('#mp-messages [data-m3-undo]')}));
    // (2) face 6 picked on card 1, then card 2 opened: nothing is picked
    await pickFace(page, 6);
    n = await checks(page); await openFile(page, 'card2.json', session(structuredClone(CARD2))); await answeredAfter(page, n);
    const names = await page.evaluate(() => ({face: document.getElementById('m3-names')?.dataset.face ?? null, text: document.getElementById('m3-names')?.textContent?.slice(0, 80) ?? null}));
    const ok1 = deleted && !/deleted/.test(messages.text) && !messages.undo;
    const ok2 = names.face === null || names.face === '' || names.face === undefined;
    record('open-resets', ok1 && ok2 && !seen.pageErrors.length, {passed: [ok1, ok2].filter(Boolean).length, of: 2, deleted,
      messages: {...messages, text: messages.text.slice(0, 200)}, names, pageErrors: seen.pageErrors});
    await ctx.close();
  }
  if (want('general-curved-keys')) {
    const {page, seen, ctx} = await open(browser);
    await page.waitForSelector('[data-model3d-card="layer-stack-3d"]');
    await page.click('[data-model3d-card="layer-stack-3d"]'); await checked(page);
    // card 2 with its via short of the slab's top: a cylinder in no builder shape, meshed on the meshloom route
    const doc = structuredClone(CARD2); doc.geometry.components.c.features[0].zmax = 0.6;
    doc.physics.heat.prescribed_temperature = {z0: '300 K'};
    let n = await checks(page); await openFile(page, 'general.json', session(doc)); await answeredAfter(page, n);
    // (1) Fixed temperature 1 (z0), Add picked face 2 (the x0 side): one key per face, no selection
    await page.click('#tree [data-m3-node="heat:fixed:z0"]'); await opened(page, 'Fixed temperature');
    await pickFace(page, 2);
    n = await checks(page); await page.click('#m3-sel-add'); await answeredAfter(page, n);
    const after = await docNow(page);
    const one = JSON.stringify(after.physics.heat.prescribed_temperature) === JSON.stringify({z0: '300 K', x0: '300 K'})
      && !after.geometry.components.c.selections;
    // (2) Use for → New selection on face 3 says the component takes no selections, and offers no name
    await pickFace(page, 3); await page.selectOption('#m3-use', 'new'); await page.waitForTimeout(100);
    const use = await page.evaluate(() => ({why: document.getElementById('m3-use-route')?.hidden === false ? document.getElementById('m3-use-route').textContent : null,
      name: !document.getElementById('m3-use-name')?.hidden, go: document.getElementById('m3-use-go')?.disabled}));
    const two = use.why === 'A component with cylinders or spheres takes no selections yet.' && !use.name && use.go === true;
    record('general-curved-keys', one && two && !seen.pageErrors.length, {passed: [one, two].filter(Boolean).length, of: 2,
      pt: after.physics.heat.prescribed_temperature, selections: after.geometry.components.c.selections ?? null, use, pageErrors: seen.pageErrors});
    await ctx.close();
  }
  if (want('compare-keys')) {
    const {page, seen, ctx} = await open(browser);
    await page.waitForSelector('[data-model3d-card="layer-stack-3d"]');
    await page.click('[data-model3d-card="layer-stack-3d"]'); await checked(page);
    const addFixed = async (name, value) => { await page.click('#tree [data-m3-node="heat"]'); await page.waitForSelector('[data-m3-add-fixed]');
      await page.fill('[data-m3-add-fixed] input[name=name]', name); await page.fill('[data-m3-add-fixed] input[name=value]', value);
      await page.click('[data-m3-add-fixed] button[type=submit]');      // written once the server's check of the edit answers
      await page.waitForSelector(`#tree [data-m3-node="heat:fixed:${name}"]`, {timeout: 30000}); await checked(page); };
    const addFace = async (node, id) => { await page.click(`#tree [data-m3-node="${node}"]`); await page.waitForSelector('#m3-sel-add');
      await page.click(`#m3-faces li[data-face="${id}"]`); await page.click('#m3-sel-add');
      await page.waitForFunction(id => (document.getElementById('mp-messages')?.textContent || '').includes(`Face ${id} added to`), id, {timeout: 30000}); await checked(page); };
    const run = async n => { await page.click('#m3-run'); await completed(page, n).catch(async e => { console.error('compare-keys messages', await page.evaluate(() => document.getElementById('mp-messages')?.textContent?.slice(-700))); throw e; }); await page.waitForTimeout(300); };
    await addFixed('z1', '300'); await addFace('heat:fixed:z1', 13); const k1 = Object.keys((await docNow(page)).physics.heat.prescribed_temperature); await run(1);
    await page.click('#tree [data-m3-node="heat:fixed:fixed_temperature_2"]'); await page.click('[data-m3-unfixed="fixed_temperature_2"]'); await checked(page);
    await addFixed('z1', '300'); await addFace('heat:fixed:z1', 6); const k2 = Object.keys((await docNow(page)).physics.heat.prescribed_temperature); await run(2);
    await page.click('#tree [data-m3-node="mesh"]'); await setField(page, 'mesh.element_size', '35 um');
    await run(3);
    const table = async (a, b) => { await page.click('#page-tab-Compare'); await page.waitForSelector('#m3-compare-values');
      await page.selectOption('#m3-compare-a', String(a)); await page.waitForTimeout(150); await page.selectOption('#m3-compare-b', String(b)); await page.waitForTimeout(300);
      return page.evaluate(() => Object.fromEntries([...document.querySelectorAll('#m3-compare-values tbody tr')].map(tr => [tr.querySelector('th').firstChild.textContent,
        {note: tr.querySelector('[data-m3-key-note]')?.textContent ?? null, cells: [...tr.querySelectorAll('td')].map(td => td.textContent)}]))); };
    // the exports keep the key as before: Run (JSON) of Run 3 holds heat_rate_by_selection by key, with no label
    await page.click('#tree [data-m3-node="run:3"]'); await page.waitForSelector('[data-m3-run-act="json"]');
    const exported = await download(page, () => page.click('[data-m3-run-act="json"]'));
    const exportKeys = Object.keys(JSON.parse(exported).values.heat_rate_by_selection), exportLabel = exported.includes('Fixed temperature 2 (');
    const t12 = await table(0, 1), t23 = await table(1, 2), ft = 'Heat rate through fixed_temperature_2';
    const one = t12[ft]?.note === 'fixed_temperature_2 is defined differently in run B (see Inputs that differ)' && t12[ft].cells.every(c => c && c !== '—');
    const two = t12['Heat rate through z0'] && t12['Heat rate through z0'].note === null;
    const three = t23[ft] && Object.values(t23).every(r => r.note === null) && JSON.stringify(exportKeys) === '["z0","fixed_temperature_2"]' && !exportLabel;
    record('compare-keys', one && two && three && !seen.pageErrors.length, {passed: [one, two, three].filter(Boolean).length, of: 3, k1, k2, exportKeys, exportLabel, t12, t23, pageErrors: seen.pageErrors});
    await ctx.close();
  }
} finally {
  await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 2) + '\n');
  await browser.close();
}
if (failed) process.exit(1);
