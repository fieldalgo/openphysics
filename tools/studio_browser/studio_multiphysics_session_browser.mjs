// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Real-browser check of multiphysics session files (version 8, 15 and 17): Save session and Open session in
// every model, a multiphysics model saved with its runs and opened again, the run list with names
// and pins, browser recovery, the 16 MiB limit and the refusals of a damaged or newer file. The
// checks S1, S2 and S5-S8 and S10 of docs/packages/simcase/workspace.md ("Session files"): every
// stored array is compared as Float64 bytes with the server's own reply for the run, fetched
// separately (in Node and again in Python), and a file saved again after an open is
// byte-identical. Any page exception or console.error fails the check.
// Drives a preinstalled Chrome through the DevTools protocol with Node's built-in fetch and
// WebSocket; no npm package and no browser download. Fails, never skips, when no browser is found.
//
//   node tools/studio_browser/studio_multiphysics_session_browser.mjs --python <python> --output <dir> [--simcase tree|installed] [--chrome <path>]
import assert from 'node:assert/strict';
import {perCard, rowCounts, START_CARDS} from './start_cards.mjs';
import {readdir, rename} from 'node:fs/promises';
import {basename} from 'node:path';
import {spawn, spawnSync} from 'node:child_process';
import {existsSync} from 'node:fs';
import {mkdir, mkdtemp, rm, writeFile} from 'node:fs/promises';
import {createServer} from 'node:net';
import {tmpdir} from 'node:os';
import {join, resolve} from 'node:path';
import {endScript, launchBrowser} from './browser_launch.mjs';
import {readSettled} from './download_wait.mjs';
import {assertLibraryRestore, libraryRestore} from './library_restore_checks.mjs';
import {fileURLToPath} from 'node:url';
import {requireOrigin} from './served_origin.mjs';

const args = Object.fromEntries(process.argv.slice(2).reduce((pairs, value, index, all) =>
  index % 2 ? pairs : [...pairs, [value.replace(/^--/, ''), all[index + 1]]], []));
if (!args.python || !args.output) throw new Error('usage: --python <python> --output <dir> [--simcase tree|installed] [--chrome <path>]');
requireOrigin(args.python, args.simcase);
const out = resolve(args.output);
await mkdir(out, {recursive: true});
const report = {status: 'incomplete', node: process.version, platform: process.platform, stages: [], exceptions: [], consoleErrors: []};
const sleep = ms => new Promise(r => setTimeout(r, ms));
const save = () => writeFile(join(out, 'report.json'), JSON.stringify(report, null, 1) + '\n', 'utf8');
const stage = (name, data = {}) => { report.stages.push({name, ...data}); console.log('[session browser]', name, JSON.stringify(data)); };

function findChrome() {
  const candidates = [args.chrome, process.env.CHROME_PATH];
  if (process.platform === 'win32') {
    for (const base of [process.env.PROGRAMFILES, process.env['PROGRAMFILES(X86)'], process.env.LOCALAPPDATA])
      if (base) candidates.push(join(base, 'Google', 'Chrome', 'Application', 'chrome.exe'), join(base, 'Microsoft', 'Edge', 'Application', 'msedge.exe'));
  } else if (process.platform === 'darwin') {
    candidates.push('/Applications/Google Chrome.app/Contents/MacOS/Google Chrome', '/Applications/Chromium.app/Contents/MacOS/Chromium');
  } else {
    const found = spawnSync('which', ['google-chrome', 'google-chrome-stable', 'chromium', 'chromium-browser'], {encoding: 'utf8'});
    candidates.push(...found.stdout.split('\n'), '/opt/pw-browsers/chromium');
  }
  return candidates.find(path => path && existsSync(path.trim()))?.trim();
}
async function freePort() {
  const server = createServer();
  await new Promise(r => server.listen(0, '127.0.0.1', r));
  const port = server.address().port;
  await new Promise(r => server.close(r));
  return port;
}
const owned = [];
function launch(command, argv, name) {
  const child = spawn(command, argv, {stdio: ['ignore', 'pipe', 'pipe'], env: {...process.env, OPENBLAS_NUM_THREADS: '1', OMP_NUM_THREADS: '1', MKL_NUM_THREADS: '1'}});
  owned.push(child);
  let log = '';
  child.stdout.on('data', x => { log += x; });
  child.stderr.on('data', x => { log += x; });
  child.on('error', e => { log += String(e); });
  child.done = new Promise(r => child.on('close', (exit, signal) => { report[name] = {exit, signal}; writeFile(join(out, name + '.log'), log, 'utf8').then(r, r); }));
  return child;
}

const CLICK = function (selector) { return this.on('function(s){const e=this.querySelector(s);if(!e)throw Error("missing "+s);e.click();return true}', selector); };
class Page {
  constructor(url) {
    this.id = 0; this.pending = new Map(); this.ws = new WebSocket(url);
    this.ready = new Promise((r, j) => { this.ws.addEventListener('open', r, {once: true}); this.ws.addEventListener('error', j, {once: true}); });
    this.ws.addEventListener('message', event => {
      const message = JSON.parse(event.data);
      if (message.id) {
        const call = this.pending.get(message.id); if (!call) return;
        this.pending.delete(message.id); clearTimeout(call.timer);
        message.error ? call.reject(new Error(JSON.stringify(message.error))) : call.resolve(message.result);
      } else if (message.method === 'Runtime.exceptionThrown') report.exceptions.push(message.params.exceptionDetails?.exception?.description || message.params.exceptionDetails?.text);
      else if (message.method === 'Runtime.consoleAPICalled' && message.params.type === 'error') report.consoleErrors.push(message.params.args.map(a => a.value ?? a.description).join(' '));
    });
  }
  call(method, params = {}) {
    const id = ++this.id;
    return new Promise((resolve, reject) => {
      const timer = setTimeout(() => { this.pending.delete(id); reject(new Error('timeout: ' + method)); }, 60000);
      this.pending.set(id, {resolve, reject, timer});
      this.ws.send(JSON.stringify({id, method, params}));
    });
  }
  async eval(expression) {
    const result = await this.call('Runtime.evaluate', {expression, awaitPromise: true, returnByValue: true});
    if (result.exceptionDetails) throw new Error('page: ' + (result.exceptionDetails.exception?.description || result.exceptionDetails.text));
    return result.result.value;
  }
  async until(expression, label, ms = 60000) {
    const end = Date.now() + ms;
    while (Date.now() < end) { if (await this.eval(expression).catch(() => false)) return; await sleep(150); }
    throw new Error('timed out waiting for ' + label);
  }
  // Runs a fixed function on the document with the arguments as values, so no page code is built from them.
  async on(declaration, ...values) {
    const {result: document} = await this.call('Runtime.evaluate', {expression: 'document'});
    const result = await this.call('Runtime.callFunctionOn', {objectId: document.objectId, functionDeclaration: declaration,
      arguments: values.map(value => ({value})), awaitPromise: true, returnByValue: true});
    if (result.exceptionDetails) throw new Error('page: ' + (result.exceptionDetails.exception?.description || result.exceptionDetails.text));
    return result.result.value;
  }
  // A model tree node by role and accessible name, as assistive technology finds it (the
  // accessibility tree): exactly one tree item must have the name.
  async treeItem(name) {
    // a background tab does not answer accessibility queries: the tab asked comes to the front
    await this.call('Page.bringToFront');
    const {result: document} = await this.call('Runtime.evaluate', {expression: 'document'});
    const {nodes} = await this.call('Accessibility.queryAXTree', {objectId: document.objectId, accessibleName: name, role: 'treeitem'});
    const found = nodes.filter(n => !n.ignored);
    if (found.length !== 1) throw new Error(`${found.length} tree items named ${JSON.stringify(name)}`);
    const {object} = await this.call('DOM.resolveNode', {backendNodeId: found[0].backendDOMNodeId});
    return object.objectId;
  }
  // A tree item whose accessible name matches a pattern (a name with a count in it): exactly one
  async clickTreeItemLike(pattern) {
    await this.call('Page.bringToFront');
    const {result: document} = await this.call('Runtime.evaluate', {expression: 'document'});
    const {nodes} = await this.call('Accessibility.queryAXTree', {objectId: document.objectId, role: 'treeitem'});
    const found = nodes.filter(n => !n.ignored && pattern.test(n.name?.value ?? ''));
    if (found.length !== 1) throw new Error(`${found.length} tree items match ${pattern}`);
    const {object} = await this.call('DOM.resolveNode', {backendNodeId: found[0].backendDOMNodeId});
    const result = await this.call('Runtime.callFunctionOn', {objectId: object.objectId, functionDeclaration: 'function(){this.click();return true}', returnByValue: true});
    if (result.exceptionDetails) throw new Error('page: ' + result.exceptionDetails.text);
  }
  async clickTreeItem(name) {
    const result = await this.call('Runtime.callFunctionOn', {objectId: await this.treeItem(name), functionDeclaration: 'function(){this.click();return true}', returnByValue: true});
    if (result.exceptionDetails) throw new Error('page: ' + result.exceptionDetails.text);
  }
  // Every tree item and the tree itself in the accessibility tree: [{role, name, level, selected, expanded}]
  async axTree() {
    const {result: document} = await this.call('Runtime.evaluate', {expression: 'document'});
    const prop = (n, key) => n.properties?.find(p => p.name === key)?.value?.value;
    const read = async role => (await this.call('Accessibility.queryAXTree', {objectId: document.objectId, role})).nodes.filter(n => !n.ignored)
      .map(n => ({role, name: n.name?.value ?? '', level: prop(n, 'level') ?? null, selected: prop(n, 'selected') ?? null, expanded: prop(n, 'expanded') ?? null}));
    return [...await read('tree'), ...await read('treeitem')];
  }
  async click(selector) { const out = await CLICK.call(this, selector); if (selector === '#run-optical') { await this.answerGroupCarry(); await this.answerSlabQuestion(); } return out; }
  // Round 27 (D2): Run study in a closed window with the slab warning shown and Highest n_eff asks
  // once first. The stages written before the question answer Run as set, which runs exactly as
  // before; each question is checked (its words and buttons) and noted after the last stage name.
  // A stage that tests the question itself sets slabAsIs = false.
  async answerSlabQuestion() {
    if (this.slabAsIs === false) return;
    const q = await this.eval("(()=>{const d=document.getElementById('slab-question');return d&&d.open?{text:document.getElementById('slab-question-text').textContent,buttons:[...d.querySelectorAll('button')].map(b=>b.textContent)}:null})()");
    if (!q) return;
    (report.slabQuestions ??= []).push({after: report.stages.at(-1)?.name ?? null, ...q}); console.log('[slab question] after', JSON.stringify(report.stages.at(-1)?.name ?? null));
    assert.match(q.text, /^.+ touches the window edge, so a closed-window run returns its slab modes first\. Search near the core instead\?$/);
    assert.match(q.buttons[0], /^Set search near [\d.]+ · 4 modes and run$/); assert.deepEqual(q.buttons.slice(1), ['Run as set', 'Cancel']);
    await CLICK.call(this, '#slab-question-run');
  }
  // Round 31 (K2): Run study for an open boundary with group index carried over from the last run
  // completed in the tab asks first. The stages written before the question answer Run with group
  // index, which runs exactly as before; each question is checked and noted like the slab question.
  // A stage that tests the question itself sets groupCarryAsIs = false.
  async answerGroupCarry() {
    if (this.groupCarryAsIs === false) return;
    const q = await this.eval("(()=>{const d=document.getElementById('group-carry-question');return d&&d.open?{title:document.getElementById('group-carry-title').textContent,text:document.getElementById('group-carry-text').textContent,buttons:[...d.querySelectorAll('button')].map(b=>b.textContent)}:null})()");
    if (!q) return;
    (report.groupCarryQuestions ??= []).push({after: report.stages.at(-1)?.name ?? null, ...q}); console.log('[group index question] after', JSON.stringify(report.stages.at(-1)?.name ?? null));
    assert.equal(q.title, 'Group index is still on');
    assert.match(q.text, /^This open-boundary run with group index takes about (?:\d+ (?:s|min)|three times as long) \(3 solves\)\.$/);
    assert.deepEqual(q.buttons, ['Run with group index', 'Turn off group index and run', 'Cancel']);
    await CLICK.call(this, '#group-carry-run');
  }

  text(selector) { return this.on('function(s){const e=this.querySelector(s);return e?e.innerText.replace(/\\s+/g," ").trim():null}', selector); }
  attr(selector, name) { return this.on('function(s,n){const e=this.querySelector(s);return e?e.getAttribute(n):null}', selector, name); }
  exists(selector) { return this.on('function(s){return !!this.querySelector(s)}', selector); }
  async type(selector, text) {
    await this.on('function(s){const e=this.querySelector(s);if(!e)throw Error("missing "+s);e.focus();e.select();return true}', selector);
    await this.call('Input.insertText', {text: String(text)});
    await this.on('function(s){const e=this.querySelector(s);e.dispatchEvent(new Event("change",{bubbles:true}));e.blur();return true}', selector);
    await sleep(150);
  }
  async choose(selector, value) {
    await this.on('function(s,v){const e=this.querySelector(s);if(!e)throw Error("missing "+s);e.value=v;e.dispatchEvent(new Event("change",{bubbles:true}));return true}', selector, value);
    await sleep(150);
  }
  // the accessible name Chrome computes, as a screen reader gets it
  async axName(selector) {
    const {root} = await this.call('DOM.getDocument');
    const {nodeId} = await this.call('DOM.querySelector', {nodeId: root.nodeId, selector});
    const {nodes} = await this.call('Accessibility.getPartialAXTree', {nodeId, fetchRelatives: false});
    return nodes[0]?.name?.value ?? null;
  }
  async screenshot(name) { const png = await this.call('Page.captureScreenshot', {format: 'png', captureBeyondViewport: true}); await writeFile(join(out, name + '.png'), Buffer.from(png.data, 'base64')); }
}

let diagnose = async () => null;
const profile = await mkdtemp(join(tmpdir(), 'openphysics-session-browser-'));
try {
  const chrome = findChrome();
  report.chrome = chrome || null;
  if (!chrome) throw new Error('No preinstalled Chrome, Chromium or Edge found; set --chrome or CHROME_PATH. No browser is downloaded.');
  const apiPort = await freePort(), base = `http://127.0.0.1:${apiPort}`;
  launch(args.python, ['-I', '-m', 'simcase.studio', '--workspace', '--no-browser', '--port', String(apiPort)], 'server');
  let up = false;
  for (let i = 0; i < 240 && !up; i++) { try { up = (await fetch(base + '/workspace')).ok; } catch {} if (!up) await sleep(250); }
  if (!up) throw new Error('Studio did not start');
  const sandbox = process.getuid?.() === 0 ? ['--no-sandbox'] : [];
  // the launch alone is retried once when the DevTools endpoint does not answer (browser_launch.mjs)
  const {target, port: debugPort} = await launchBrowser({launch: (command, argv, attempt) => launch(command, argv, attempt === 1 ? 'browser' : 'browser-' + attempt), command: chrome, freePort, report,
    argv: (port, attempt) => ['--headless=new', '--disable-gpu', ...sandbox, '--no-first-run', '--no-default-browser-check', '--remote-debugging-address=127.0.0.1',
      '--remote-debugging-port=' + port, '--user-data-dir=' + join(profile, 'attempt-' + attempt), '--window-size=1440,900', 'about:blank']});
  const page = new Page(target.webSocketDebuggerUrl); await page.ready;
  await page.call('Runtime.enable'); await page.call('Page.enable'); await page.call('DOM.enable'); await page.call('Accessibility.enable');
  const size = (width, height, mobile = false) => page.call('Emulation.setDeviceMetricsOverride', {width, height, deviceScaleFactor: 1, mobile});
  const overflow = () => page.eval('document.documentElement.scrollWidth-document.documentElement.clientWidth');
  const runReady = () => page.until("!document.getElementById('run-multiphysics').disabled", 'Run enabled', 60000);
  const notice = () => page.text('#file-status');
  diagnose = () => page.eval("({notice:document.getElementById('file-status').textContent,dock:document.querySelector('.dock-title>span')?.textContent,status:document.getElementById('status').textContent,saved:document.getElementById('autosave-status').textContent,dialogs:[...document.querySelectorAll('dialog[open]')].map(d=>d.id||d.className),reason:document.getElementById('run-multiphysics-reason')?.textContent})");
  const clearNotice = () => page.eval("document.getElementById('file-status').textContent=''");
  await size(1440, 900);
  const downloads = join(out, 'downloads');
  await mkdir(downloads, {recursive: true});
  await page.call('Page.setDownloadBehavior', {behavior: 'allow', downloadPath: downloads});
  // This browser has a save picker on 127.0.0.1, which a headless run cannot answer: it is removed
  // at document start, so Save asks for a name in Studio's dialog and the browser downloads the
  // file under the name Studio suggests, as before the File menu.
  await page.call('Page.addScriptToEvaluateOnNewDocument', {source: 'delete window.showSaveFilePicker;delete Window.prototype.showSaveFilePicker;'});
  const confirmName = async label => { await page.until("document.getElementById('save-name-dialog')?.open", label + ': name dialog'); await page.click('#save-name-download'); };
  const listed = async () => new Set(await readdir(downloads));
  await mkdir(join(out, 'saved'), {recursive: true});
  let savedCount = 0;
  // the next file the page sends to the browser's downloads
  async function nextDownload(before, label) {
    const end = Date.now() + 60000;
    while (Date.now() < end) {
      // the session file only: Chrome on Windows can leave other files there (downloads.htm)
      const fresh = [...await listed()].filter(f => !before.has(f) && f.endsWith('.json'));
      if (fresh.length) {
        const path = join(downloads, fresh[0]);
        // read once the browser has written all of it (download_wait.mjs), within the same 60 s
        const text = await readSettled(path, {kind: 'json', deadline: end});
        // kept under a name of its own: the next file of the same minute has the same name
        const kept = join(out, 'saved', String(++savedCount).padStart(2, '0') + '-' + fresh[0]);
        await rename(path, kept);
        return {path: kept, name: fresh[0], text};
      }
      await sleep(150);
    }
    throw new Error('no download: ' + label);
  }
  // P3: File › Save writes the project file; the session file of the model shown is File › Export ›
  // Model with runs, which always asks for the name. named: the model has a current file (an
  // opened file, or a name chosen before), which the name dialog offers (round 13, O1)
  async function saveSession(label, {named = false} = {}) {
    const before = await listed(); await clearNotice(); await page.click('#menu-export-session');
    await page.until("document.getElementById('save-name-dialog')?.open", label + ': name dialog');
    const offered = await page.eval("document.getElementById('save-name-input').value");
    if (named) assert.doesNotMatch(offered, /^heated-silicon-waveguide-session-/, label + ': the current file offered');
    await page.click('#save-name-download');
    const file = await nextDownload(before, label);
    await page.until("/^Session file .* sent to your browser's Downloads: /.test(document.getElementById('file-status').textContent)", 'save notice ' + label);
    return file;
  }
  const setFile = async (selector, path) => {
    const {root} = await page.call('DOM.getDocument');
    const {nodeId} = await page.call('DOM.querySelector', {nodeId: root.nodeId, selector});
    await page.call('DOM.setFileInputFiles', {nodeId, files: [path]});
  };
  // Open session with a file: answers the leave and open questions, then waits for the notice
  async function openSession(path, {expectFailure = false} = {}) {
    await clearNotice(); await setFile('#session-file', path);
    const end = Date.now() + 60000;
    while (Date.now() < end) {
      const state = await page.eval("({leave:document.getElementById('leave-confirm').open,load:document.getElementById('load-confirm').open,notice:document.getElementById('file-status').textContent})");
      if (state.leave) await page.click('#leave-go');
      else if (state.load) await page.click('#confirm-load');
      else if (/^Session open failed: /.test(state.notice)) { if (!expectFailure) throw new Error(state.notice); return state.notice; }
      else if (/^Opened /.test(state.notice)) { if (expectFailure) throw new Error('opened: ' + state.notice); return state.notice; }
      await sleep(150);
    }
    throw new Error('open did not finish: ' + path);
  }
  const replies = new Map();
  // the server's reply for a job, as raw text: fetched separately from the page's own copy
  async function fetchReplies(sessionText) {
    const session = JSON.parse(sessionText);
    for (const job of [...session.runs.map(r => r.job), ...Object.values(session.baselines).map(b => b.job)])
      if (!replies.has(job)) replies.set(job, await page.on('function(j){return fetch("/api/multiphysics/jobs/"+j+"/result").then(r=>{if(!r.ok)throw Error("no reply "+j);return r.text()})}', job));
    for (const [job, text] of replies) await writeFile(join(out, 'replies', job + '.json'), text, 'utf8');
  }
  await mkdir(join(out, 'replies'), {recursive: true});
  // S1: every stored array against the server's reply, as Float64 bytes (Node's JSON.parse)
  const ARRAYS = [['mesh', 'node_coordinates'], ['mesh', 'triangles'], ['mesh', 'regions'], ['physics', 'heat1', 'temperature', 'values'],
    ['physics', 'modes1', 'coupled', 'temperature', 'values'], ['physics', 'modes1', 'coupled', 'refractive_index', 'n'], ['physics', 'modes1', 'coupled', 'refractive_index', 'k'],
    ['physics', 'modes1', 'coupled', 'index_change'], ['physics', 'modes1', 'effective_index', 'values']];
  const bytesOf = value => value === null ? 'null' : Buffer.from(new Float64Array([value].flat(Infinity)).buffer).toString('hex');
  // compact maps (multiphysics session version 17, f32-offset-base64-v1), written by this script from the
  // server's reply as the workspace page documents them, independent of the page's encoder: the mesh as
  // float64 coordinates, uint32 triangles and uint8 regions; node temperatures as float32 offsets from
  // range.min; n, k and index_change as float32 offsets from a float64 base per region (its first
  // triangle's value, 0 for none); the coupled temperature left out
  const b64 = (Type, values) => Buffer.from(Type.from(values).buffer).toString('base64');
  const regionBases = (values, regions, count) => Array.from({length: count}, (_, k) => {const i = regions.indexOf(k); return i < 0 ? 0 : values[i];});
  function compactOf(reply) {
    const m = reply.mesh, R = m.regions, count = m.region_names.length;
    const mesh = {encoding: 'f32-offset-base64-v1', counts: {nodes: m.node_coordinates.length, triangles: m.triangles.length}};
    for (const [k, v] of Object.entries(m)) mesh[k] = k === 'node_coordinates' ? b64(Float64Array, v.flat()) : k === 'triangles' ? b64(Uint32Array, v.flat()) : k === 'regions' ? b64(Uint8Array, v) : v;
    const offsets = (values, base) => b64(Float32Array, values.map((x, i) => x - base(i)));
    const physics = {};
    for (const [name, p] of Object.entries(reply.physics)) {
      if (p.type === 'thermal.steady2d' && Array.isArray(p.temperature?.values)) physics[name] = {...p, temperature: {...p.temperature, values: offsets(p.temperature.values, () => p.range.min)}};
      else if (p.type === 'em.modes2d' && p.coupled) {
        const coupled = {};
        for (const [k, v] of Object.entries(p.coupled)) {
          if (k === 'temperature') {const {values, ...rest} = v; coupled[k] = rest;}
          else if (k === 'refractive_index') {const o = {}; for (const [q, a] of Object.entries(v)) {if ((q === 'n' || q === 'k') && Array.isArray(a)) {const base = regionBases(a, R, count); o[q] = offsets(a, i => base[R[i]]); o[q + '_base'] = base;} else o[q] = a;} coupled[k] = o;}
          else if (k === 'index_change' && Array.isArray(v)) {const base = regionBases(v, R, count); coupled[k] = offsets(v, i => base[R[i]]); coupled.index_change_base = base;}
          else coupled[k] = v;
        }
        physics[name] = {...p, coupled};
      } else physics[name] = p;
    }
    return Object.fromEntries(Object.entries(reply).map(([k, v]) => [k, k === 'mesh' ? mesh : k === 'physics' ? physics : v]));
  }
  // a compact run's arrays as HQ1: coordinates, triangles and regions bitwise the server's, every map
  // value bitwise base + fround(x − base), decoded here from the file's strings
  function compareCompact(run, reply) {
    const r = run.result, m = reply.mesh, R = m.regions, buf = s => Buffer.from(s, 'base64'), hex = a => Buffer.from(new Float64Array(a).buffer).toString('hex');
    const f32 = s => {const b = buf(s); return Array.from({length: b.length / 4}, (_, i) => b.readFloatLE(4 * i));};
    assert.equal(buf(r.mesh.node_coordinates).toString('hex'), Buffer.from(new Float64Array(m.node_coordinates.flat()).buffer).toString('hex'), `run ${run.number} coordinates`);
    assert.deepEqual([...new Uint32Array(Uint8Array.from(buf(r.mesh.triangles)).buffer)], m.triangles.flat(), `run ${run.number} triangles`);
    assert.deepEqual([...buf(r.mesh.regions)], R, `run ${run.number} regions`);
    let arrays = 3, values = m.node_coordinates.length * 2 + m.triangles.length * 4;
    const check = (what, text, sent, base) => {const got = f32(text).map((y, i) => base(i) + y), want = sent.map((x, i) => base(i) + Math.fround(x - base(i)));
      assert.equal(hex(got), hex(want), `run ${run.number} ${what}`); arrays++; values += sent.length;};
    const T = reply.physics.heat1.temperature.values, min = reply.physics.heat1.range.min; check('node temperature', r.physics.heat1.temperature.values, T, () => min);
    const c = reply.physics.modes1.coupled, k = r.physics.modes1.coupled, count = m.region_names.length;
    for (const [what, sent, text, base] of [['n', c.refractive_index.n, k.refractive_index.n, k.refractive_index.n_base], ['k', c.refractive_index.k, k.refractive_index.k, k.refractive_index.k_base], ['index_change', c.index_change, k.index_change, k.index_change_base]]) {
      if (sent == null) {assert.equal(text, null, `run ${run.number} ${what}`); continue;}
      assert.deepEqual(base, regionBases(sent, R, count), `run ${run.number} ${what} bases`); check(what, text, sent, i => base[R[i]]);
    }
    assert.equal(bytesOf(r.physics.modes1.effective_index.values), bytesOf(reply.physics.modes1.effective_index.values), `run ${run.number} n_eff`); arrays++; values++;
    return {arrays, values};
  }
  function compareArrays(sessionText, {valuesOnly = []} = {}) {
    const session = JSON.parse(sessionText);
    let arrays = 0, values = 0;
    for (const run of session.runs) {
      const reply = JSON.parse(replies.get(run.job));
      const residuals = r => (r.loops || []).map(l => l.residuals.map(x => x.value));
      assert.equal(bytesOf(residuals(run.result)), bytesOf(residuals(reply)), `run ${run.number} loop residuals`);
      if (run.maps === 'compact') {const c = compareCompact(run, reply); arrays += c.arrays; values += c.values; continue;}
      for (const path of ARRAYS) {
        // a run whose maps were not kept holds n_eff and the loop residuals of its arrays
        if (run.maps === 'not kept' && path.join('.') !== 'physics.modes1.effective_index.values') continue;
        const get = o => path.reduce((x, k) => x?.[k], o), stored = get(run.result), sent = get(reply);
        if (sent === undefined) continue;
        assert.equal(bytesOf(stored), bytesOf(sent), `run ${run.number} ${path.join('.')}`); arrays++; values += sent === null ? 0 : [sent].flat(Infinity).length;
      }
      if (valuesOnly.includes(run.number)) assert.equal(run.maps, 'not kept');
    }
    for (const [name, b] of Object.entries(session.baselines)) {
      const reply = JSON.parse(replies.get(b.job));
      assert.equal(bytesOf(b.result.effective_index.values), bytesOf(reply.physics[name].effective_index.values), 'baseline ' + name); arrays++; values++;
    }
    return {arrays, values};
  }
  // the same comparison in Python: json.loads and float.hex, independent of the browser and Node
  function comparePython(sessionPath) {
    const code = `import json,sys,os
s=json.load(open(sys.argv[1],encoding='utf-8'));d=sys.argv[2];n=0
def flat(x): return [v for i in x for v in flat(i)] if isinstance(x,list) else [x]
def hexes(x): return None if x is None else [float(v).hex() for v in flat(x)]
paths=[p.split('.') for p in sys.argv[3].split(',')]
import base64,struct
def f32(x): return struct.unpack('<f',struct.pack('<f',x))[0]
def floats(t,c): b=base64.b64decode(t,validate=True); return list(struct.unpack('<%d%s'%(len(b)//struct.calcsize(c),c),b))
def bases(v,R,count): return [v[R.index(k)] if k in R else 0.0 for k in range(count)]
for run in s['runs']:
  reply=json.load(open(os.path.join(d,run['job']+'.json'),encoding='utf-8'))
  if run['maps']=='compact':
    r,m=run['result'],reply['mesh'];R=m['regions']
    assert [float(v).hex() for v in floats(r['mesh']['node_coordinates'],'d')]==hexes(m['node_coordinates']),(run['number'],'coordinates');n+=1
    assert floats(r['mesh']['triangles'],'I')==flat(m['triangles']),(run['number'],'triangles');n+=1
    assert floats(r['mesh']['regions'],'B')==R,(run['number'],'regions');n+=1
    lo=reply['physics']['heat1']['range']['min'];T=reply['physics']['heat1']['temperature']['values']
    assert [(lo+y).hex() for y in floats(r['physics']['heat1']['temperature']['values'],'f')]==[(lo+f32(x-lo)).hex() for x in T],(run['number'],'node temperature');n+=1
    c,k=reply['physics']['modes1']['coupled'],r['physics']['modes1']['coupled']
    for sent,text,base in [(c['refractive_index']['n'],k['refractive_index']['n'],k['refractive_index'].get('n_base')),(c['refractive_index']['k'],k['refractive_index']['k'],k['refractive_index'].get('k_base')),(c['index_change'],k['index_change'],k.get('index_change_base'))]:
      if sent is None: assert text is None;continue
      assert base==bases(sent,R,len(m['region_names'])),(run['number'],'bases')
      assert [(base[R[i]]+y).hex() for i,y in enumerate(floats(text,'f'))]==[(base[R[i]]+f32(x-base[R[i]])).hex() for i,x in enumerate(sent)],(run['number'],'triangle map');n+=1
    assert hexes(r['physics']['modes1']['effective_index']['values'])==hexes(reply['physics']['modes1']['effective_index']['values']);n+=1
    continue
  for p in paths:
    def get(o):
      for k in p: o=o.get(k) if isinstance(o,dict) else None
      return o
    sent,stored=get(reply),get(run['result'])
    if sent is None and stored is None: continue
    if run['maps']=='not kept' and p!=['physics','modes1','effective_index','values']: continue
    assert hexes(sent)==hexes(stored),(run['number'],p);n+=1
for name,b in s['baselines'].items():
  reply=json.load(open(os.path.join(d,b['job']+'.json'),encoding='utf-8'))
  assert hexes(b['result']['effective_index']['values'])==hexes(reply['physics'][name]['effective_index']['values']);n+=1
print(n)`;
    const done = spawnSync(args.python, ['-I', '-c', code, sessionPath, join(out, 'replies'), ARRAYS.map(p => p.join('.')).join(',')], {encoding: 'utf8'});
    assert.equal(done.status, 0, done.stderr);
    return Number(done.stdout.trim());
  }
  const shown = () => page.eval("['[data-neff=\"1\"]','[data-neff-alone=\"1\"]','[data-neff-shift=\"1\"]'].map(s=>document.querySelector(s)?.textContent??null)");
  const runAndWait = async number => {
    await runReady(); await clearNotice(); await page.click('#run-multiphysics');
    await page.until(`/^Run ${number} · /.test(document.querySelector('.dock-title>span').textContent)`, 'run ' + number, 180000);
    await runReady();     // the without-heater solve that may follow is done too
  };
  // the template card: waits for the template's own notice (another model has the same tree)
  const openTemplate = async (on = page) => {
    // P3: the card of a multiphysics model in the project shows that model, so a fresh template
    // needs a fresh tab: the page is reloaded first (files and browser recovery keep the runs)
    if (await on.eval("!!document.querySelector('#tree [data-mp-node]')||!!document.querySelector('[data-template=heated-waveguide] .card-project')")) {
      await on.call('Page.reload'); await on.until("!!document.querySelector('[data-template=heated-waveguide]')", 'start page for a fresh template');
    }
    await on.eval("document.getElementById('file-status').textContent=''");
    await on.click('[data-template=heated-waveguide]');
    const end = Date.now() + 60000;
    while (Date.now() < end) {
      if (await on.eval("document.getElementById('leave-confirm').open")) await on.click('#leave-go');
      // the notice comes as the model's check is sent; a tree item's name ("solve order 1 Heat 1 · …")
      // has its solve order once the check's reply is in (workspace-multiphysics-view.mjs, check.solve_order)
      if (await on.eval("/^Heated silicon waveguide ready\\./.test(document.getElementById('file-status').textContent)")) {
        await on.until("!!document.querySelector('#tree .order-badge')", 'solve order in the tree');
        return;
      }
      await sleep(150);
    }
    throw new Error('template not opened');
  };
  const workspace = () => page.eval("({tree:document.getElementById('tree').innerText,project:document.getElementById('project').textContent,undo:document.getElementById('undo-edit').disabled,redo:document.getElementById('redo-edit').disabled})");
  const template = JSON.parse(await (await fetch(base + '/api/multiphysics/template')).text());
  const variant = (size, near) => { const d = structuredClone(template); d.mesh.element_size = size; for (const c of d.mesh.controls) { c.near = near; c.far = size; } return d; };
  const openInputs = async (name, doc) => {
    const path = join(out, name); await writeFile(path, JSON.stringify(doc, null, 2), 'utf8');
    await clearNotice(); await setFile('#project-file', path);
    const end = Date.now() + 60000;
    while (Date.now() < end) {
      if (await page.eval("document.getElementById('leave-confirm').open")) await page.click('#leave-go');
      if (/ ready\. Edit settings/.test(await notice())) return;
      await sleep(150);
    }
    throw new Error('inputs file not opened: ' + name);
  };

  // S10: one Open and one Save in every model (P2: the File menu's shortcuts), the model file in File › Export, no
  // "Runs stay in this tab", no horizontal overflow, at 1440 x 900 and 390 x 844
  await page.call('Page.navigate', {url: base + '/workspace'});
  await page.until("!!document.querySelector('[data-template=heated-waveguide]')", 'start page');
  const words = {};
  for (const [width, height, tag, mobile] of [[1440, 900, 'wide', false], [390, 844, 'phone', true]]) {
    await size(width, height, mobile); await sleep(300);
    // every card of the registry (start_cards.mjs), the coupled model last
    for (const card of [...START_CARDS.filter(id => id !== 'heated-waveguide'), 'heated-waveguide']) {
      await page.click('nav [data-page=Applications]');
      await page.until(`!!document.querySelector('[data-template="${card}"]')`, 'card ' + card);
      await page.click(`[data-template="${card}"]`);
      if (await page.eval("document.getElementById('leave-confirm').open")) await page.click('#leave-go');
      await page.until(card === 'heated-waveguide' ? "!!document.querySelector('#tree [data-mp-node=\"physics:heat1\"]')" : "!document.querySelector('[data-template]')", 'model ' + card);
      await sleep(300);
      const seen = await page.eval(`(()=>{const visible=b=>!b.hidden&&getComputedStyle(b).display!=='none'&&b.getClientRects().length>0;
        const all=[...document.querySelectorAll('button')].filter(visible).map(b=>b.innerText.trim());
        const group=[...document.getElementById('open-session').parentElement.children].filter(b=>b.tagName==='BUTTON'&&visible(b)).map(b=>b.innerText.trim());
        const menu=[...document.querySelectorAll('#export-menu [role=menuitem]')].filter(b=>!b.hidden).map(b=>b.textContent.trim());
        return {open:all.filter(t=>t==='Open…').length,save:all.filter(t=>t==='Save').length,first:group.slice(0,2),menu:menu.slice(0,2),
          stay:/runs stay in this tab/i.test(document.body.innerText+document.body.textContent),overflow:document.documentElement.scrollWidth-document.documentElement.clientWidth}})()`);
      words[`${tag}-${card}`] = seen;
      assert.deepEqual([seen.open, seen.save, seen.first, seen.menu, seen.stay, seen.overflow], [1, 1, ['Open…', 'Save'], ['Model file…', 'Model with runs (session file)…'], false, 0], `${tag} ${card}: ${JSON.stringify(seen)}`);
      await page.screenshot(`s10-${tag}-${card}`);
    }
  }
  await size(1440, 900); await sleep(300);
  stage('S10 words', words);

  // a coupling added and undone leaves no selection the file could not hold: the file reopens
  await page.clickTreeItem('Heat 1 temperature → Modes 1 temperature');
  await page.until("!!document.querySelector('[data-mp-remove-coupling]')", 'coupling settings');
  await page.click('[data-mp-remove-coupling]');
  await page.until("!!document.querySelector('#mp-messages [data-mp-add-coupling]')", 'suggestion');
  await page.click('#mp-messages [data-mp-add-coupling]');
  await page.until("!!document.querySelector('dialog.mp-dialog #mp-to')", 'coupling dialog');
  await page.click('#mp-coupling-add');
  await page.until("!document.querySelector('dialog[open]')&&!!document.querySelector('#tree [data-mp-node=\"coupling:heat1_to_modes1\"]')", 'coupling added');
  await page.click('#undo-edit');
  await page.until("!document.querySelector('#tree [data-mp-node=\"coupling:heat1_to_modes1\"]')", 'undone');
  const undone = await saveSession('after undo');
  assert.equal(JSON.parse(undone.text).view.selection, 'model');
  await openSession(undone.path);
  await page.click('nav [data-page=Applications]');
  await openTemplate();
  stage('selection after Undo', {selection: JSON.parse(undone.text).view.selection});

  // S1 and S2, the template: run, save, open, save again
  await runAndWait(1);
  await page.until("/^[+−]0\\.\\d{8}$/.test(document.querySelector('[data-neff-shift=\"1\"]')?.textContent||'')", 'heater-off column', 180000);
  await runReady();
  const before = await shown();
  // the values shown are the installed engine's runs of the template and of its optical model
  // alone (the mesh, and so n_eff, depends on the installed mesher: 2.44565013 / 2.44349927 /
  // +0.00215086 with one, 2.44556247 / 2.44341167 / +0.00215081 on the Linux and Windows runners,
  // 2.44564247 / 2.44349160 / +0.00215087 on the macOS runner)
  const engineNeff = tree => {
    const done = spawnSync(args.python, ['-I', '-c', 'import json,sys\nfrom simcase import Document, multiphysics, run\nd=Document.from_dict(json.loads(sys.stdin.read()))\nr=multiphysics.run(d,verbose=False).results["modes1"] if d["openphysics"]==multiphysics.ENVELOPE else run(d,verbose=False)\nprint(repr(float(r.effective_index[0][0])))'],
      {input: JSON.stringify(tree), encoding: 'utf8'});
    assert.equal(done.status, 0, done.stderr);
    return Number(done.stdout.trim());
  };
  const alone = await page.on('function(t){return import("/workspace-assets/workspace-multiphysics.mjs").then(m=>m.uncoupledDocument(t,"modes1"))}', template);
  const coupledEngine = engineNeff(template), aloneEngine = engineNeff(alone), shiftEngine = coupledEngine - aloneEngine;
  assert.deepEqual(before, [coupledEngine.toFixed(8), aloneEngine.toFixed(8), (shiftEngine < 0 ? '−' : '+') + Math.abs(shiftEngine).toFixed(8)], 'the template values are the engine runs');
  await page.until("/kept for recovery in this browser/.test(document.getElementById('autosave-status').textContent)", 'recovery kept');
  assert.equal(await page.text('#autosave-status'), 'Not saved to a file · kept for recovery in this browser');
  const a1 = await saveSession('template');
  assert.match(a1.name, /^heated-silicon-waveguide-session-\d{4}-\d\d-\d\d-\d{4}\.json$/);
  assert.match(await notice(), /^Session file heated-silicon-waveguide-session-.*\.json sent to your browser's Downloads: the model, 1 run and the without-heater result\.$/);
  assert.match(await page.text('#autosave-status'), /^heated-silicon-waveguide-session-.*\.json · downloaded \d{1,2}:\d\d(?: [AP]M)?$/);
  await fetchReplies(a1.text);
  const openedA = await openSession(a1.path);
  assert.equal(openedA, `Opened ${basename(a1.path)}. Its results were read from the file, not recomputed; input undo starts here.`);
  assert.equal(await page.text('#autosave-status'), `Opened ${basename(a1.path)}`);
  await page.clickTreeItem('Modes 1');
  await page.until("!!document.querySelector('[data-neff-shift=\"1\"]')", 'opened results');
  const after = await shown();
  assert.deepEqual(after, before, 'S2: the same strings after the open');
  // round 14 (Q5): the checksum words, with the provenance caveat as the span's title text
  assert.match(await page.text('[data-mp-run-line]'), /Loaded from file, not recomputed\. Results match the file's checksum\.$/);
  assert.equal(await page.eval("document.querySelector('[data-mp-run-line] [data-mp-checksum]')?.title"), "The checksum detects a damaged or hand-edited file; it does not show who made the file: whoever edits a file can recompute it.");
  // the dock, the footer and the step rows say the result was read from the file, with no solve times
  const openedDock = await page.eval("({heading:document.querySelector('.dock-title>span').textContent,status:document.getElementById('status').textContent,sequence:document.getElementById('sequence').textContent})");
  stage('opened run status', openedDock);
  assert.equal(openedDock.heading, 'Run 1 · read from file, not recomputed');
  assert.equal(openedDock.status, 'Run 1 · read from file, not recomputed · has the results of the current model');
  assert.match(openedDock.sequence, /Heat 1 · From file.*Modes 1 · From file/); assert.doesNotMatch(openedDock.sequence, /Done in/);
  const a2 = await saveSession('template again', {named: true});
  assert.equal(a2.text, a1.text, 'S1: the second file is byte-identical');
  const s1Template = {...compareArrays(a1.text), python: comparePython(a1.path), bytes: Buffer.byteLength(a1.text)};
  stage('S1 S2 template', {before, after, ...s1Template});

  // the 0.12 µm variant
  await openInputs('variant-012.json', variant('0.12 um', '0.015 um'));
  await runAndWait(1);
  await page.until("/^[+−]0\\.\\d{8}$/.test(document.querySelector('[data-neff-shift=\"1\"]')?.textContent||'')", 'heater-off 0.12', 180000);
  await runReady();
  // round 13 (O1): the model file opened above is the current file, so Save keeps its name
  const b0 = await shown(), b1 = await saveSession('0.12', {named: true}); assert.match(b1.name, /^variant-012(?: \(\d\))?\.json$/);
  await fetchReplies(b1.text);
  await openSession(b1.path);
  await page.clickTreeItem('Modes 1');
  await page.until("!!document.querySelector('[data-neff-shift=\"1\"]')", 'opened 0.12');
  assert.deepEqual(await shown(), b0);
  const b2 = await saveSession('0.12 again', {named: true});
  assert.equal(b2.text, b1.text, 'S1: 0.12 µm second file byte-identical');
  const s1Fine = {...compareArrays(b1.text), python: comparePython(b1.path), bytes: Buffer.byteLength(b1.text), triangles: JSON.parse(b1.text).runs[0].result.mesh.triangles.length};
  stage('S1 0.12 um', {shown: b0, ...s1Fine});

  // two runs, the first named and pinned
  await page.click('nav [data-page=Applications]');
  await openTemplate();
  await runAndWait(1);
  await page.until("/^[+−]0\\.\\d{8}$/.test(document.querySelector('[data-neff-shift=\"1\"]')?.textContent||'')", 'heater-off two runs', 180000);
  await runReady();
  await page.clickTreeItemLike(/^Runs · \d+ of 20$/);
  await page.until("!!document.getElementById('mp-run-name-input')", 'run list');
  await page.type('#mp-run-name-input', 'Heater 2e14');
  await page.click('#mp-rename-run');
  await page.until("/^Run named “Heater 2e14” and pinned/.test(document.getElementById('file-status').textContent)", 'named');
  // round 10 (K11): the dock and the footer name the run as "Run N · name", as the optical app does
  const namedDock = await page.eval("({heading:document.querySelector('.dock-title>span').textContent,status:document.getElementById('status').textContent})");
  stage('K11 named run in the dock', namedDock);
  assert.match(namedDock.heading, /^Run 1 · Heater 2e14 · /); assert.match(namedDock.status, /^Run 1 · Heater 2e14 /);
  await page.clickTreeItem('solve order 1 Heat 1 · Heat transfer');
  await page.until("!!document.getElementById('mp-f-physics-heat1-heat_source_density-heater')", 'heat settings');
  await page.type('#mp-f-physics-heat1-heat_source_density-heater', '1e14');
  await runAndWait(2);
  await page.clickTreeItemLike(/^Runs · \d+ of 20$/);
  await page.until("document.querySelectorAll('[data-mp-run]').length===2", 'two runs listed');
  const listedRuns = await page.eval("[...document.querySelectorAll('[data-mp-run]')].map(b=>b.textContent)");
  assert.match(listedRuns[0], /^Run 2 · \d{1,2}:\d\d(?: [AP]M)?$/); assert.match(listedRuns[1], /^Pinned · Run 1 · Heater 2e14 · \d{1,2}:\d\d(?: [AP]M)?$/);
  assert.match(await page.text('#mp-run-list-heading'), /^Runs · 2 of 20 · 1 pinned$/);
  const c1 = await saveSession('two runs');
  assert.match(await notice(), /the model, 2 runs and the without-heater result\.$/);
  await fetchReplies(c1.text);
  // a fresh template in a fresh tab (P3: in this tab the card shows the model of the project)
  await page.call('Page.reload'); await page.until("!!document.querySelector('[data-template=heated-waveguide]')", 'start page for a fresh template');
  await page.click('[data-template=heated-waveguide]');
  await page.until("/^Heated silicon waveguide ready\\./.test(document.getElementById('file-status').textContent)&&!document.getElementById('leave-confirm').open", 'a fresh template');
  // the open question names the runs that come back
  await runAndWait(1);
  await page.until("/^[+−]0\\.\\d{8}$/.test(document.querySelector('[data-neff-shift=\"1\"]')?.textContent||'')", 'heater-off before the open', 180000);
  await runReady();
  await setFile('#session-file', c1.path);
  await page.until("document.getElementById('leave-confirm').open", 'leave question before the open');
  // P3: a file replaces the project, and the question names the model whose run no file holds
  assert.equal(await page.text('#leave-confirm-title'), 'Replace Untitled project?');
  assert.equal(await page.text('#leave-confirm-description'), 'Heated silicon waveguide (1 run) has a run in no file. Save project first to keep it.');
  assert.deepEqual(await page.eval("[...document.querySelectorAll('#leave-confirm button')].filter(b=>!b.hidden).map(b=>b.textContent)"), ['Cancel', 'Save project, then open', 'Open without saving']);
  await page.click('#leave-stay');
  await page.until("document.getElementById('file-status').textContent==='Kept the current project and its runs.'", 'kept');
  await openSession(c1.path);
  await page.clickTreeItemLike(/^Runs · \d+ of 20$/);
  await page.until("document.querySelectorAll('[data-mp-run]').length===2", 'two runs back');
  const back = await page.eval("[...document.querySelectorAll('[data-mp-run]')].map(b=>b.textContent)");
  assert.match(back[0], /^Run 2 · \d{1,2}:\d\d(?: [AP]M)? · from file$/); assert.match(back[1], /^Pinned · Run 1 · Heater 2e14 · \d{1,2}:\d\d(?: [AP]M)? · from file$/);
  const c2 = await saveSession('two runs again', {named: true});
  // round 13 (O1): the opened file's name is the model's current file, which Export offers
  assert.match(c2.name, /^\d\d-heated-silicon-waveguide-session-.*\.json$/, 'Export after Open offers the opened name');
  // P3: the project file follows the same rules. The session file opened made an untitled project:
  // Save As offers untitled-project.json; the name given becomes the project's name; Save then
  // downloads under it again with no name dialog (round 25, A2: after Download again), and the title
  // bar and the footer name the file
  { const before = await listed(); await clearNotice(); await page.click('#menu-save-as'); await page.until("document.getElementById('save-name-dialog')?.open", 'O1 Save As');
    assert.equal(await page.eval("document.getElementById('save-name-input').value"), 'untitled-project.json');
    await page.eval("(()=>{const i=document.getElementById('save-name-input');i.value='heated-design';})()"); await page.click('#save-name-download');
    const first = await nextDownload(before, 'O1 Save As'); assert.equal(first.name, 'heated-design.json');
    assert.match(await page.text('#file-status'), /^Project file heated-design\.json sent to your browser's Downloads: Heated silicon waveguide \(2 runs, the without-heater result\)\.$/);
    const again = await listed(); await clearNotice(); await page.click('#menu-save');
    await page.until("document.getElementById('download-again')?.open", 'A2 O1 Save asks');
    assert.equal(await page.text('#download-again-description'), 'Download heated-design.json again? This browser cannot replace the earlier file and may name the new one heated-design (1).json.');
    await page.click('#download-again-confirm');
    for (let i = 0; i < 5; i++) { assert.equal(await page.eval("!!document.getElementById('save-name-dialog').open"), false, 'O1 Save: no name dialog'); await sleep(100); }
    const second = await nextDownload(again, 'O1 Save'); const message = await page.text('#file-status'), footer = await page.text('#autosave-status'), title = await page.text('#project');
    stage('O1 multiphysics Save after Save As', {first: first.name, second: second.name, message, footer, title});
    const sessionOf = text => JSON.parse(text).models.find(m => m.kind === 'multiphysics').session;
    assert.match(second.name, /^heated-design(?: \(\d\))?\.json$/); assert.deepEqual(sessionOf(second.text).runs.map(r => r.job), sessionOf(first.text).runs.map(r => r.job), 'the same runs');
    assert.equal(JSON.stringify(sessionOf(first.text)), JSON.stringify(JSON.parse(c2.text)), 'the project entry is the session file of the same state');
    assert.match(message, /^Downloaded heated-design\.json again: Heated silicon waveguide \(2 runs, the without-heater result\)\. A download cannot replace the earlier file, so your browser may add a number such as “ \(1\)” to its name\.$/);
    assert.match(footer, /^heated-design\.json · downloaded \d{1,2}:\d\d(?: [AP]M)?$/);
    // round 26 (C3): after Download again the header says so until the next Save As or Open
    assert.match(title, /^heated-design · heated-design\.json · downloaded again \d{1,2}:\d\d(?: [AP]M)? \(your browser may have named it heated-design \(1\)\.json\)$/);
    assert.equal(await page.eval("document.getElementById('project').title"), 'Your browser may have added “ (1)” to the file name.'); }
  assert.equal(c2.text, c1.text, 'S1: the two-run file byte-identical');
  // the next run is numbered after the highest stored
  await runAndWait(3);
  const s1Two = {...compareArrays(c1.text), python: comparePython(c1.path), bytes: Buffer.byteLength(c1.text)};
  stage('S1 two runs', {listed: back, ...s1Two});

  // S6 and S7: each damaged or newer file is refused by name; the tab stays as it was
  const {recordDigest, sessionJson} = await import(new URL('../../packages/simcase/src/simcase/studio/static/workspace-multiphysics-session.mjs', import.meta.url));
  const redigest = d => { for (const r of d.runs) r.digest = recordDigest(r); for (const b of Object.values(d.baselines)) b.digest = recordDigest(b); return d; };
  // the node count of the template's mesh, from the file (it depends on the installed mesher)
  const N = JSON.parse(c1.text).runs[0].result.mesh.node_coordinates.length;
  const MUTATIONS = [
    ['S6 an array value changed', d => { d.runs[0].result.physics.modes1.coupled.refractive_index.n[5] += 1e-6; }, /Run 1 changed after it was saved \(its check value does not match\)\./, false],
    ['S6 one array shortened', d => { d.runs[0].result.physics.heat1.temperature.values.pop(); }, new RegExp(`Run 1's stored maps are not well formed: Heat 1 node temperature has ${N - 1} values for ${N} nodes\\.`)],
    ['S6 a triangle index out of range', d => { d.runs[0].result.mesh.triangles[7][2] = N; }, new RegExp(`Run 1's stored maps are not well formed: triangle 7 names node ${N}, outside 0–${N - 1}\\.`)],
    ['S6 a non-finite value', d => { d.runs[0].result.physics.modes1.coupled.refractive_index.n[3] = 7777.25; }, /Run 1's stored maps are not well formed: refractive_index\.n holds a value that is not a finite number\./, true, t => t.replace('7777.25', '1e999')],
    ['S6 a solve order swapped', d => { d.runs[0].result.solve_order.reverse(); }, /Run 1's solve order \[\["modes1"\],\["heat1"\]\] is not the order of its model \(\[\["heat1"\],\["modes1"\]\]\)\./],
    ['S6 a coupling renamed', d => { const c = d.runs[0].result.couplings; c.renamed = c.heat1_to_modes1; delete c.heat1_to_modes1; }, /Run 1's coupling records do not match its model's couplings\./],
    ['S6 a duplicate job', d => { d.runs[1].job = d.runs[0].job; }, /Two runs have the same job identifier mp-[0-9a-f]{12}\./],
    ['S6 a model that fails the check', d => { d.runs[0].document.physics.modes1.vacuum_wavelength = 'warm'; }, /Run 1's model does not pass today's check: physics\.modes1\.vacuum_wavelength: /],
    ['S6 a baseline document changed', d => { d.baselines.modes1.document.physics.modes1.vacuum_wavelength = '1551 nm'; }, /The without-heater result of Modes 1 belongs to no run in this file and not to its model\./],
    // version 9 is an optical session since the number of modes: a newer file is version 10, and a
    // multiphysics layout under version 9 is refused by its first key
    // version 10 is the optical open boundary (slice P2), 11 the closed-window search (slice C2), 13 the
    // optical session of up to 20 runs, 14 its compact fields, 15 more than six heated runs (H1):
    // version 18 is the newer one
    ['S7 version 18', d => { d.version = 18; }, /This session file is version 18, newer than this Studio reads \(versions 6–17\)\. Open it in a newer Studio\./],
    ['S7 a version 8 layout under version 9', d => { d.version = 9; }, /Unknown key "document" in the session file\./],
    ['S7 another application', d => { d.application = 'other'; }, /This session file holds a “other” model, which this Studio does not read\./],
    ['S7 another result', d => { d.runs[0].result.result = 'multiphysics-run-v2'; }, /Run 1 was saved as result “multiphysics-run-v2”, which this Studio does not read\./],
    ['S7 another document envelope', d => { d.runs[0].document.openphysics = '0.3/multiphysics.2'; }, /Run 1's model does not pass today's check: openphysics: openphysics is "0\.3\/multiphysics\.2"; this reader reads the format "0\.3"\./],
  ];
  await page.clickTreeItem('Modes 1');
  await page.until("/kept for recovery in this browser$/.test(document.getElementById('autosave-status').textContent)", 'recovery settled before the refusals');
  const kept = await workspace(), refusals = {};
  for (const [what, change, message, recompute = true, finish = t => t] of MUTATIONS) {
    const d = JSON.parse(c1.text); change(d); if (recompute) redigest(d);
    const path = join(out, what.replace(/\W+/g, '-') + '.json'); await writeFile(path, finish(sessionJson(d)), 'utf8');
    const said = await openSession(path, {expectFailure: true});
    assert.match(said, message, what); assert.match(said, /Current inputs and results kept\.$/);
    assert.deepEqual(await workspace(), kept, what + ': the workspace, runs and Undo are unchanged');
    refusals[what] = said;
  }
  stage('S6 S7 refusals', refusals);

  // S8: browser recovery after a reload: the runs come back as recovered, with S1 identity
  await page.until("/kept for recovery in this browser/.test(document.getElementById('autosave-status').textContent)", 'recovery of three runs');
  await page.call('Page.reload');
  await page.until("!!document.querySelector('[data-template=heated-waveguide]')&&!document.getElementById('recover-notebook').disabled", 'reload');
  await clearNotice(); await page.click('#recover-notebook');
  await page.until("/^Recovered from this browser/.test(document.getElementById('file-status').textContent)", 'recovered');
  assert.match(await notice(), /^Recovered from this browser \(Browser recovery · .*\), not recomputed\. Last session file .*; changed since\. Input undo starts here\.$/);
  await page.clickTreeItemLike(/^Runs · \d+ of 20$/);
  await page.until("document.querySelectorAll('[data-mp-run]').length===3", 'three runs recovered');
  const recoveredRuns = await page.eval("[...document.querySelectorAll('[data-mp-run]')].map(b=>b.textContent)");
  assert.ok(recoveredRuns.every(t => / · recovered$/.test(t)), JSON.stringify(recoveredRuns));
  await page.clickTreeItem('Modes 1');
  assert.match(await page.text('[data-mp-run-line]'), /Recovered from this browser, not recomputed\.$/);
  const recoveredDock = await page.eval("({heading:document.querySelector('.dock-title>span').textContent,sequence:document.getElementById('sequence').textContent})");
  stage('recovered run status', recoveredDock);
  assert.match(recoveredDock.heading, /^Run \d · recovered from this browser, not recomputed$/);
  assert.match(recoveredDock.sequence, /Heat 1 · From this browser.*Modes 1 · From this browser/); assert.doesNotMatch(recoveredDock.sequence, /Done in/);
  const r1 = await saveSession('recovered');
  await fetchReplies(r1.text);
  const s8Identity = {...compareArrays(r1.text), python: comparePython(r1.path)};
  stage('S8 recovered', {runs: recoveredRuns, ...s8Identity});
  // round 11 (L7): after a restart the Heated silicon waveguide card restores its own newest record,
  // which the box above does not list again; the record is the same as the file just saved, so the
  // card names that file with its save time, and the restored title says "same as file"
  // the session's own file name (the browser may give the download another name)
  const r1Name = (await page.text('#autosave-status')).match(/^(\S+\.json) · downloaded /)?.[1];
  assert.ok(r1Name, await page.text('#autosave-status'));
  await page.until(`import('/workspace-assets/workspace-notebook-recovery.mjs').then(async m=>{const r=await m.indexedNotebookStore().load();return r?.savedFile?.name===${JSON.stringify(r1Name)}&&r.savedFile.current===true})`, 'record of the saved session', 30000);
  await page.call('Page.reload');
  // after rounds 26–30 (coordinator ruling 2026-11-26, A4): the box's newest offer carries the heated
  // record, its detail line says it is the same as the file (string 2), and the heated card only says so
  await page.until("!!document.getElementById('resume-newest')&&!!document.querySelector('[data-template=heated-waveguide] .card-kept')", 'heated restore offer');
  const heatedOffer = await page.eval(`import('/workspace-assets/workspace-notebook-recovery.mjs').then(async m=>{const s=m.indexedNotebookStore(),latest=await s.load(),earlier=await s.loadEarlier();
    const b=document.getElementById('resume-newest'),i=Number(b.dataset.resumeRecord),record=i<0?latest:earlier[i];
    return {text:b.textContent,record:b.dataset.resumeRecord,application:JSON.parse(record.session).application??null,detail:document.getElementById('resume-newest-detail').textContent,line:document.querySelector('[data-template=heated-waveguide] .card-kept')?.textContent??null};})`);
  const l7 = await libraryRestore(page);
  stage('L7 heated restore offer', {heatedOffer, l7});
  assert.ok(heatedOffer.text.startsWith('Restore newest from this browser: Heated silicon waveguide · '), heatedOffer.text);
  assert.equal(heatedOffer.application, 'multiphysics', 'the newest offer carries the heated record');
  assert.ok(heatedOffer.detail.includes(' · same as ' + r1Name + ', saved '), heatedOffer.detail);
  assert.match(heatedOffer.detail, /^Kept in this browser .+ · same as .+, saved .+$/);
  assert.match(heatedOffer.line, /^Kept in this browser · \d+ runs? · Restore at the top of the page$/);
  assertLibraryRestore(l7, {visible: 1, cards: {'heated-waveguide': Number(heatedOffer.line.match(/· (\d+) runs? ·/)[1])}}, 'L7');
  for (const [width, height, mobile, tag] of [[1440, 900, false, 'wide'], [390, 844, true, 'phone']]) {
    await size(width, height, mobile); await sleep(300); assert.equal(await overflow(), 0, 'L7 ' + tag);
  }
  await size(1440, 900); await sleep(300);
  await clearNotice(); await page.click('#resume-newest');
  await page.until("/^Recovered from this browser/.test(document.getElementById('file-status').textContent)", 'heated card restored');
  assert.equal(await page.text('#autosave-status'), `Recovered from this browser · same as file ${r1Name}`);
  // round 14 (Q3): the file the restored record still matched is the current file: Save As suggests it
  // (P3: the session file's name is the model's, which Export › Model with runs offers)
  await page.click('#menu-export-session'); await page.until("document.getElementById('save-name-dialog').open", 'Q3 Save As after a restore');
  assert.equal(await page.eval("document.getElementById('save-name-input').value"), r1Name, 'Q3 Save As prefill');
  await page.click('#save-name-cancel'); await page.until("!document.getElementById('save-name-dialog').open", 'Q3 Save As cancelled');
  assert.equal(await page.text('#autosave-status'), `Recovered from this browser · same as file ${r1Name}`);
  // a per-card restore never makes a session file the project file (P3 D6); since session version 12
  // the record keeps the project's name (heated-design, from the project saved above), which comes back
  // round 23 (E5): the record no longer matched the session file it was opened from (it read "not saved to a file")
  assert.match(await page.text('#project'), /^heated-design · recovered from this browser · changed since 06-heated-silicon-waveguide-session-\d{4}-\d{2}-\d{2}-\d{4}\.json, not saved · /);

  // S8: three earlier sessions, from four pages that each edited the model
  for (const power of ['3e14', '4e14', '5e14', '6e14']) {
    await page.call('Page.reload');
    await page.until("!!document.querySelector('[data-template=heated-waveguide]')&&!document.getElementById('recover-notebook').disabled", 'reload ' + power);
    await openTemplate();
    await page.clickTreeItem('solve order 1 Heat 1 · Heat transfer');
    await page.until("!!document.getElementById('mp-f-physics-heat1-heat_source_density-heater')", 'heat settings ' + power);
    await page.type('#mp-f-physics-heat1-heat_source_density-heater', power);
    await page.until("/kept for recovery in this browser/.test(document.getElementById('autosave-status').textContent)", 'edited model kept ' + power);
  }
  await page.call('Page.reload');
  await page.until("document.querySelectorAll('#earlier-sessions button').length===3", 'three earlier sessions');
  const earlier = await page.eval("[...document.querySelectorAll('#earlier-sessions button')].map(b=>b.textContent)");
  // round 11: the Workspace tools say Restore … from this browser, as the Library page does
  assert.ok(earlier.every(t => /^Restore earlier session from this browser · Heated silicon waveguide · \d+ runs · /.test(t)), JSON.stringify(earlier));
  // every entry names its runs: one name (or "Run N") per run
  for (const t of earlier) {
    const m = /^Restore earlier session from this browser · Heated silicon waveguide · (\d+) runs?(?: · (.+?))? · ([^·]+)$/.exec(t);
    assert.ok(m, t); assert.equal(m[2] ? m[2].split(', ').length : 0, Number(m[1]), t);
  }
  await page.click('#earlier-sessions button');
  await page.until("/^Recovered from this browser \\(Earlier browser session/.test(document.getElementById('file-status').textContent)", 'earlier recovered');
  stage('S8 earlier sessions', {earlier});

  // S8: two tabs: another tab writes browser recovery, then this one finds the conflict
  const second = await (await fetch(`http://127.0.0.1:${debugPort}/json/new?${encodeURIComponent(base + '/workspace')}`, {method: 'PUT'})).json();
  const other = new Page(second.webSocketDebuggerUrl); await other.ready; await other.call('Runtime.enable'); await other.call('DOM.enable'); await other.call('Accessibility.enable');
  await other.until("!!document.querySelector('[data-template=heated-waveguide]')&&!document.getElementById('recover-notebook').disabled", 'second tab');
  await openTemplate(other);
  await other.clickTreeItem('solve order 1 Heat 1 · Heat transfer');
  await other.until("!!document.getElementById('mp-f-physics-heat1-heat_source_density-heater')", 'second tab settings');
  await other.type('#mp-f-physics-heat1-heat_source_density-heater', '7e14');
  await other.until("/kept for recovery in this browser/.test(document.getElementById('autosave-status').textContent)", 'second tab kept');
  await page.clickTreeItem('solve order 1 Heat 1 · Heat transfer');
  await page.until("!!document.getElementById('mp-f-physics-heat1-heat_source_density-heater')", 'first tab settings');
  await page.type('#mp-f-physics-heat1-heat_source_density-heater', '8e14');
  await page.until("/browser recovery changed in another tab/.test(document.getElementById('autosave-status').textContent)", 'conflict');
  const conflict = await page.text('#autosave-status');
  await fetch(`http://127.0.0.1:${debugPort}/json/close/${second.id}`).catch(() => {});
  stage('S8 two tabs', {conflict});

  // R1-R3, a restart: two optical runs, then the two-run heated session file opened over them.
  // After a reload and the same file opened again, the Optical waveguide card offers the optical
  // runs, now through the box with a line on the card (R1), every recovery entry is shown once (R2), and a tab click keeps
  // the opened file in the title (R3).
  await page.call('Page.reload');
  await page.until("!!document.querySelector('[data-template=optical]')", 'start page for R1');
  await page.click('[data-template=optical]');
  if (await page.eval("document.getElementById('leave-confirm').open")) await page.click('#leave-go');
  await page.until("!!document.getElementById('shape-w')&&!document.getElementById('run-optical').disabled", 'optical model for R1', 60000);
  const runOptical = async label => {
    await page.eval("document.getElementById('job-message').textContent=''"); await page.click('#run-optical');
    await page.until("/complete/i.test(document.getElementById('job-message').textContent)&&document.getElementById('run-optical').textContent==='Run study'", 'optical ' + label, 120000);
  };
  await runOptical('run 1');
  await page.click('nav [data-page=Model]'); await sleep(200); await page.clickTreeItem('Geometry'); await page.until("!!document.getElementById('shape-w')", 'geometry inspector');
  await page.type('#shape-w', 600);
  await runOptical('run 2');
  const opticalNeff = () => page.eval("[...document.querySelectorAll('#modes-table [data-neff]')].map(e=>e.textContent)");
  await page.until("!!document.getElementById('modes-table')", 'optical results'); const neffBefore = await opticalNeff();
  await page.until("/kept for recovery in this browser/.test(document.getElementById('autosave-status').textContent)", 'optical runs kept');
  await page.click('nav [data-page=Applications]'); await page.until("!!document.querySelector('[data-template=heated-waveguide]')", 'models page R1');
  // the tab holds the optical runs, so the card offers nothing yet
  assert.equal(await page.exists('#resume-optical'), false); assert.equal(await page.exists('[data-template=optical] .card-kept'), false);
  // the switch note says the tab holds the runs until it is closed or reloaded, then how to get them back
  await openTemplate();
  // round 9 (J7): one short line, the rest behind More
  assert.match(await page.eval("document.getElementById('file-status').textContent"), / Optical waveguide runs stay in this tab · Library › Optical waveguide returns to them More\s*This tab holds 2 runs until it is closed or reloaded\. After that, Library › Continue where you left off › Restore \(browser recovery, which keeps the four newest sessions\) brings them back\.$/);
  assert.equal(await page.eval("document.querySelector('#file-status details.message-more')?.open"), false, 'the rest is behind More, closed');
  // round 10 (K10): Save session of the heated model says the optical runs of the tab are not in its file
  const heatedWithOptical = await saveSession('heated with optical runs'); const savedWords = await notice();
  stage('K10 heated save with optical runs', {file: String(heatedWithOptical?.path ?? heatedWithOptical), savedWords});
  assert.ok(savedWords.endsWith(' The 2 Optical waveguide runs of this tab are not in this file; File › Save keeps them with this model in one project file.'), savedWords);
  // round 10 (K7): the Library page has one phrase for browser recovery
  await page.click('nav [data-page=Applications]'); await page.until("!!document.querySelector('[data-template=optical]')", 'models page K7');
  assert.doesNotMatch(await page.text('#canvas'), /Recover|\(this browser/);
  await page.click('nav [data-page=Model]'); await page.until("!!document.querySelector('#tree [data-mp-node=\"physics:heat1\"]')", 'heated model again');
  await openSession(c1.path);
  await page.until("/kept for recovery in this browser/.test(document.getElementById('autosave-status').textContent)||/^Opened /.test(document.getElementById('autosave-status').textContent)", 'heated session kept');
  await page.until("/^Browser recovery updated/.test(document.getElementById('notebook-recovery-detail').textContent)", 'heated session in browser recovery', 20000);
  // the restart, and the same file opened again
  await page.call('Page.reload');
  await page.until("!!document.querySelector('[data-template=optical]')&&!document.getElementById('recover-notebook').disabled", 'reload R1');
  await openSession(c1.path);
  await page.until("/^Browser recovery updated/.test(document.getElementById('notebook-recovery-detail').textContent)", 'reopened session in browser recovery', 20000);
  const openedTitle = `Opened ${basename(c1.path)}`;
  assert.equal(await page.text('#autosave-status'), openedTitle);
  // R3: tab clicks are not edits: the opened file stays in the title and the footer
  const titles = {};
  for (const tab of ['Applications', 'Connections', 'Results', 'Model', 'Applications']) {
    await page.click(`nav [data-page=${tab}]`); await sleep(300);
    titles[tab] = {project: await page.text('#project'), footer: await page.text('#autosave-status')};
    // the title bar names the project: a session file opened makes an untitled one (P3)
    assert.equal(titles[tab].footer, openedTitle, tab); assert.ok(titles[tab].project.startsWith('Untitled project · not saved to a file · '), titles[tab].project);
  }
  // R1, after rounds 26–30 (coordinator ruling 2026-11-26, A4): the box offers the optical runs through
  // the button that carries that record (#resume-newest, or an earlier copy), and the Optical waveguide
  // card only says so
  await page.until("[...document.querySelectorAll('.resume-card [data-resume-record]')].some(b=>/Optical waveguide · 2 runs · Run 1, Run 2$/.test(b.textContent))&&!!document.querySelector('[data-template=optical] .card-kept')", 'optical restore offer');
  const offer = await page.eval("(()=>{const b=[...document.querySelectorAll('.resume-card [data-resume-record]')].find(b=>/Optical waveguide · 2 runs · Run 1, Run 2$/.test(b.textContent));return {resume:b.textContent,id:b.id||null,record:b.dataset.resumeRecord,detail:(b.id?document.getElementById(b.id+'-detail'):b.nextElementSibling)?.textContent??null,line:document.querySelector('[data-template=optical] .card-kept')?.textContent??null,heatedLine:document.querySelector('[data-template=heated-waveguide] .card-kept')?.textContent??null}})()");
  const r1Library = await libraryRestore(page); stage('R1 Library restore', {offer, r1Library});
  // the optical record is the newest stored session with runs (the heated session this tab opened is its own)
  assert.equal(offer.id, 'resume-newest'); assert.equal(offer.resume, 'Restore newest from this browser: Optical waveguide · 2 runs · Run 1, Run 2');
  assert.match(offer.detail, /^Kept in this browser \d{1,2}:\d\d(?: [AP]M)? · not saved to a file$/);
  assert.equal(offer.line, 'Kept in this browser · 2 runs · Restore at the top of the page'); assert.equal(offer.heatedLine, null, 'the heated runs are in the tab');
  assertLibraryRestore(r1Library, {visible: 1, cards: {optical: 2}}, 'R1');
  // round 15 (R10): each card says what it does; the card offer keeps its words
  // round 16 (S10): the button reads Open model; the description line ends in the stay sentence,
  // since round 28 (G4) "Runs stay in this tab when you switch models; this browser can bring
  // completed runs back after you close it." ("Runs stay in this tab until you close it." before)
  {const cards = await page.eval("[...document.querySelectorAll('.cards [data-template]')].map(b=>[b.dataset.template,b.querySelector('.card-action')?.textContent??null,(()=>{const r=b.querySelector('.card-action')?.getBoundingClientRect();return !!r&&r.width>0&&r.height>0})(),b.querySelector('p')?.textContent.endsWith(' Runs stay in this tab when you switch models; this browser can bring completed runs back after you close it.')??false])");
   // round 28 (G4): the longer sentence keeps each card whole at 1440 × 900 and 390 × 844: its text and
   // button inside the card, the card on screen, no page overflow
   const cardLayout = {};
   for (const [width, height, mobile] of [[1440, 900, false], [390, 844, true]]) {
     await size(width, height, mobile); await sleep(300);
     cardLayout[width] = await page.eval(`(()=>{const out=[...document.querySelectorAll('.cards [data-template]')].map(b=>{const c=b.getBoundingClientRect(),inside=e=>{if(!e)return false;const r=e.getBoundingClientRect();return r.left>=c.left-1&&r.right<=c.right+1&&r.top>=c.top-1&&r.bottom<=c.bottom+1;};
       return [b.dataset.template,inside(b.querySelector('p')),inside(b.querySelector('.card-action')),c.left>=0&&c.right<=innerWidth+0.5,b.scrollWidth<=b.clientWidth];});return {cards:out,page:document.documentElement.scrollWidth-document.documentElement.clientWidth};})()`);
   }
   await size(1440, 900); await sleep(300);
   stage('R28 G4 card layout', cardLayout);
   for (const width of [1440, 390]) { assert.equal(cardLayout[width].page, 0, `G4 page overflow at ${width}`); for (const c of cardLayout[width].cards) assert.deepEqual(c.slice(1), [true, true, true, true], `G4 card ${c[0]} at ${width}`); }
   stage('R10 card actions', {cards});
   // round 18 (X10): the heated model is in this tab's project (two runs): its card reads Return to model
   assert.deepEqual(cards, START_CARDS.map(id => [id, id === 'heated-waveguide' ? 'Return to Heated silicon waveguide (2 runs)' : 'Open model', true, true]));}
  // R2: each stored session once, newest first, the file named where a record came from one
  const lists = await page.eval("({resume:[...document.querySelectorAll('.resume-actions [data-resume-earlier], #resume-newest')].map(b=>b.textContent),earlier:[...document.querySelectorAll('#earlier-sessions button')].map(b=>b.textContent)})");
  stage('R1 R2 R3 restart', {titles, offer, lists, neffBefore});
  // the sessions behind the listed entries, as stored: no two are the same session (compared
  // without their view), and none is the session this tab wrote as the latest record. Their texts
  // can read alike (two unedited 0-run models of different heat power), so the check reads storage.
  const stored = await page.eval(`import('/workspace-assets/workspace-notebook-recovery.mjs').then(async m=>{const s=m.indexedNotebookStore();const latest=await s.load(),earlier=await s.loadEarlier();
    const listed=[...document.querySelectorAll('#earlier-sessions button')].map(b=>Number(b.dataset.earlier));
    const keys=listed.map(i=>m.sessionKey(earlier[i].session));return {listed,stored:earlier.length,distinct:new Set(keys).size,latestListed:keys.includes(m.sessionKey(latest.session))};})`);
  stage('R2 stored sessions', stored);
  assert.equal(stored.distinct, stored.listed.length, JSON.stringify(stored)); assert.equal(stored.latestListed, false);
  // the resume card lists the same entries (round 19, Y1: the one the Optical waveguide card resumes too)
  assert.equal(lists.resume.length, stored.listed.length, 'the resume card lists the same entries');
  assert.equal(lists.resume.filter(t => /Optical waveguide · 2 runs · Run 1, Run 2/.test(t)).length, 1, 'the optical session is listed once in the box: ' + JSON.stringify(lists.resume));
  // the heated session open in this tab is not offered again, and its earlier copy is gone
  assert.ok(!lists.earlier.some(t => t.includes('Heated silicon waveguide · 2 runs · Run 2, Run 1 · Heater 2e14')), JSON.stringify(lists.earlier));
  assert.ok(lists.earlier.some(t => /^Restore earlier session from this browser · Optical waveguide · 2 runs · Run 1, Run 2 · /.test(t)), JSON.stringify(lists.earlier));
  for (const [width, height, mobile, tag] of [[1440, 900, false, 'wide'], [390, 844, true, 'phone']]) {
    await size(width, height, mobile); await sleep(300); assert.equal(await overflow(), 0, 'R1 ' + tag); await page.screenshot('r1-' + tag);
  }
  await size(1440, 900); await sleep(300);
  // Resume brings the two optical runs back, not recomputed, with the same n_eff
  // the button that carries the optical record (an earlier copy is behind the closed disclosure)
  await page.eval("document.getElementById('earlier-copies')&&(document.getElementById('earlier-copies').open=true)"); await sleep(200);
  await clearNotice(); await page.click(`.resume-card [data-resume-record="${offer.record}"]`);
  const end = Date.now() + 60000;
  while (Date.now() < end && !/^Recovered from this browser/.test(await notice())) { if (await page.eval("document.getElementById('load-confirm').open")) await page.click('#confirm-load'); if (await page.eval("document.getElementById('leave-confirm').open")) await page.click('#leave-go'); await sleep(150); }
  assert.match(await notice(), /^Recovered from this browser \(Earlier browser session · /);
  await page.click('nav [data-page=Results]'); await page.until("document.querySelectorAll('.run-item').length===2&&!!document.getElementById('modes-table')", 'optical runs back');
  assert.deepEqual(await opticalNeff(), neffBefore);
  stage('R1 resumed', {neff: await opticalNeff()});

  // S5 (run retention of the heated model, H1, pre-registered HK10 a and b; replaces the 16 MiB question,
  // the pinned loop and the refusal, which a tab within the budget no longer reaches): runs of the
  // 0.08 µm mesh (core near 0.01 µm), about 3.4 MB of maps each as text and 1.3 MB compact.
  // The expected values were re-registered AFTER THE RESULT (HQ decision 2026-11-25-openphysics-studio-
  // h1-hk10-after-result): as registered they came from the near-0.015 µm mesh (five maps fit), which
  // failed; the count is derived from the measured map bytes below, not from the product's chooser.
  // Re-registered again by design (HQ decision 2026-11-26-openphysics-studio-hk10-compact; design
  // "Session versions 16 and 17" §3.1: the tab converts to compact maps when text would not fit): six
  // runs no longer let a map go, so the stage runs until the first map is let go and one result more;
  // the result that converts, the runs the first let-go result and the next one let go, and the runs the
  // recompute lets go are derived (the let-go sets by the arrival's order rule, coordinator ruling
  // 2026-11-26: the sizes differ by platform, so no run is named here) from the file's own records,
  // each written here by an encoder of this script (f32-offset-base64-v1), and the arrays are compared as HQ1: decoded = base + fround(x − base).
  // HQ (design "Session versions 16 and 17", S3; compact maps, multiphysics session version 17), in this
  // sequence (it converts at an early result): no Messages sentence at the conversion; the maps of a
  // compact run carry "Maps at single precision (float32). The values above are the engine's.", the
  // run list adds "When maps would not all fit, they are kept at single precision."; Run 1's heat,
  // core temperature and index maps before and after the conversion, read at each drawn triangle's
  // centroid pixel, differ by at most one colour level on at most 0.1 % of triangles (5 % for the core
  // temperature, HQ5 c, d; changed after the result, coordinator ruling 2026-11-26: the whole canvas
  // differed by two levels on 0.17 % of the core temperature map's pixels, at triangle edges); and the
  // selected run's canvases are bit-identical after Save and Open and after Restore.
  await page.call('Page.reload');
  await page.until("!!document.querySelector('[data-template=heated-waveguide]')", 'reload for S5');
  await openTemplate();
  await openInputs('variant-008.json', variant('0.08 um', '0.01 um'));
  const s5Started = Date.now();
  // the server keeps the replies of its last 8 finished jobs (multiphysics_api MAX_FINISHED), fewer than
  // this stage's runs: the page's result requests are noted (the job ids only) and each reply is fetched
  // here, separately from the page's copy, right after its run
  await page.eval("(()=>{const f=window.fetch;window.__jobs=new Set();window.fetch=(u,o)=>{const m=/\\/api\\/multiphysics\\/jobs\\/(mp-[0-9a-f]{12})\\/result/.exec(String(u));if(m)window.__jobs.add(m[1]);return f(u,o);};return true})()");
  const keepReplies = async () => {
    for (const job of await page.eval('[...window.__jobs]')) if (!replies.has(job))
      replies.set(job, await page.on('function(j){return fetch("/api/multiphysics/jobs/"+j+"/result").then(r=>{if(!r.ok)throw Error("no reply "+j);return r.text()})}', job));
  };
  const keep = (key, sel) => page.on('function(key,sel){const c=this.querySelector(sel);if(!c)return null;(window.__hq??={})[key]=c.getContext("2d").getImageData(0,0,c.width,c.height);return [c.width,c.height]}', key, sel);
  // the colour change at the given pixels ([x, y], the centroids of the drawn triangles), against the
  // pixels kept before: {maxDelta, changed, points}
  const differAt = (key, sel, points) => page.on('function(key,sel,points){const a=window.__hq?.[key],c=this.querySelector(sel);if(!a||!c)return {missing:true};const b=c.getContext("2d").getImageData(0,0,c.width,c.height);if(a.width!==b.width||a.height!==b.height)return {size:[a.width,a.height,b.width,b.height]};let max=0,n=0;for(const [x,y] of points){const i=4*(y*a.width+x),d=Math.max(Math.abs(a.data[i]-b.data[i]),Math.abs(a.data[i+1]-b.data[i+1]),Math.abs(a.data[i+2]-b.data[i+2]));if(d){n++;if(d>max)max=d;}}return {maxDelta:max,changed:n,points:points.length}}', key, sel, points);
  // a canvas's pixels as SHA-256 (with its size), kept here: a reload clears the page's own copies
  const digest = sel => page.on('async function(sel){const c=this.querySelector(sel);if(!c)return null;const d=c.getContext("2d").getImageData(0,0,c.width,c.height).data;const h=await crypto.subtle.digest("SHA-256",d);return c.width+"x"+c.height+":"+[...new Uint8Array(h)].map(b=>b.toString(16).padStart(2,"0")).join("")}', sel);
  // the maps of the Results page: [key, tree item, canvas, region drawn (core, or every triangle), share limit]
  const CANVASES = [['heat', 'Heat 1', 'canvas[data-mp-map=temperature]', null, 0.001], ['T', 'Modes 1', 'canvas[data-mp-map=T]', 'core', 0.05], ['n', 'Modes 1', 'canvas[data-mp-map=n]', 'core', 0.001]];
  const showRun = async n => {
    await page.clickTreeItemLike(/^Runs · \d+ of 20$/); await page.until("document.querySelectorAll('[data-mp-run]').length>0", 'HQ run list');
    await page.on('function(n){const b=[...this.querySelectorAll("[data-mp-run]")].find(b=>new RegExp("^(?:Pinned · )?Run "+n+" ").test(b.textContent));b.click();return true}', n);
    await page.until(`/^Run ${n} /.test(document.querySelector('.dock-title>span').textContent)`, `HQ Run ${n} shown`);
    return page.on('function(n){return [...this.querySelectorAll("[data-mp-run]")].find(b=>new RegExp("^(?:Pinned · )?Run "+n+" ").test(b.textContent)).dataset.mpRun}', n);
  };
  const capture = async (tag, how = 'keep', points = null) => {
    const out = {};
    for (const [key, item, sel] of CANVASES) {
      await page.clickTreeItem(item);
      for (const end = Date.now() + 60000; !(await page.on('function(s){return !!this.querySelector(s)}', sel)); await sleep(150)) assert.ok(Date.now() < end, `HQ ${tag} ${key}`);
      await sleep(400);
      out[key] = how === 'digest' ? await digest(sel) : how === 'differ' ? await differAt(key, sel, points[key]) : await keep(key, sel);
      out[key + ' note'] = await page.eval("document.querySelector('[data-mp-map-precision]')?.textContent??null");
    }
    return out;
  };
  // each drawn triangle's centroid pixel on a canvas of width W and height H, as drawMap places the map
  // (workspace-multiphysics-view.mjs: a 16 px pad, a 46 px colour bar, the drawn triangles' extent)
  const centroidPixels = (reply, region, [W, H]) => {
    const m = reply.mesh, P = m.node_coordinates, keepRegion = region === null ? null : m.region_names.indexOf(region);
    const tris = m.triangles.map((t, i) => i).filter(i => keepRegion === null || keepRegion < 0 || m.regions[i] === keepRegion);
    let x0 = Infinity, x1 = -Infinity, y0 = Infinity, y1 = -Infinity;
    for (const i of tris) for (const k of m.triangles[i]) {x0 = Math.min(x0, P[k][0]); x1 = Math.max(x1, P[k][0]); y0 = Math.min(y0, P[k][1]); y1 = Math.max(y1, P[k][1]);}
    const pad = 16, bar = 46, sc = Math.min((W - 2 * pad - bar) / (x1 - x0 || 1), (H - 2 * pad) / (y1 - y0 || 1));
    return tris.map(i => {const t = m.triangles[i], cx = (P[t[0]][0] + P[t[1]][0] + P[t[2]][0]) / 3, cy = (P[t[0]][1] + P[t[1]][1] + P[t[2]][1]) / 3;
      return [Math.floor(pad + (cx - x0) * sc), Math.floor(H - pad - (cy - y0) * sc)];});
  };
  const hq = {results: []};
  let converted = null;
  const s5Messages = [];
  let firstLetGo = null, fifthMessage = null, letGoMessage = null, fifthButtons = null, letGoButtons = null;
  // the runs whose maps a result let go, as Messages names them (one or more, singular or plural words),
  // and the page's "Recompute Run N's maps" buttons; compared below with the sets derived from the file
  const LET_GO = /((?:Run \d+ \(run at [^)]+\)(?:, | and )?)+) (keeps its values; its maps were not kept|keep their values; their maps were not kept) \(16\.8 MB limit\)\./;
  const letGoOf = text => {const m = LET_GO.exec(text); if (!m) return null; const runs = [...m[1].matchAll(/Run (\d+) \(/g)].map(x => +x[1]); return {runs, plural: m[2].startsWith('keep their')};};
  const recomputeButtons = () => page.eval("[...document.querySelectorAll('#file-status [data-recompute-run]')].map(b=>[+b.dataset.recomputeRun,b.textContent])");
  for (let n = 1; n <= 20; n++) {
    await runAndWait(n); await keepReplies();
    const m = await notice(), note = await page.eval("document.querySelector('[data-mp-map-precision]')?.textContent??null"); s5Messages.push(m);
    hq.results.push({run: n, note});
    assert.doesNotMatch(m, /single precision/, `S5 result ${n}: no Messages sentence at the conversion`);
    if (n === 1) { hq.run1 = await showRun(1); hq.before = await capture('before'); }
    if (converted === null && note !== null) {
      converted = n;
      // Run 1's maps, now compact: read at the centroid pixel of each drawn triangle
      const reply = JSON.parse(replies.get(hq.run1)), points = Object.fromEntries(CANVASES.map(([key, , , region]) => [key, centroidPixels(reply, region, hq.before[key])]));
      await showRun(1); hq.after = await capture('after', 'differ', points);
    }
    if (firstLetGo === null && letGoOf(m)) { firstLetGo = n; fifthMessage = m; fifthButtons = await recomputeButtons(); continue; }
    if (firstLetGo !== null) break;
  }
  // HQ: the conversion said nothing in Messages (above); the note under the maps from the converting result on
  assert.ok(converted > 1, JSON.stringify(hq.results));
  assert.ok(hq.results.every(r => r.note === (r.run < converted ? null : "Maps at single precision (float32). The values above are the engine's.")), JSON.stringify(hq.results));
  assert.ok(CANVASES.every(([key]) => hq.before[key + ' note'] === null), JSON.stringify(hq.before));
  for (const [key, , , , share] of CANVASES) {const v = hq.after[key];
    assert.ok(!v.missing && !v.size && v.maxDelta <= 1 && v.changed <= share * v.points, `HQ ${key}: ${JSON.stringify(v)}`);
    assert.equal(hq.after[key + ' note'], "Maps at single precision (float32). The values above are the engine's.", `HQ ${key} note`);}

  assert.ok(firstLetGo !== null, JSON.stringify(s5Messages));
  const lastRunNumber = firstLetGo + 1;
  // HK10 a (after the result): the first let-go result let Run 1's maps go, with Recompute Run 1's maps
  assert.match(fifthMessage, new RegExp(`^Run ${firstLetGo} complete\\. `));
  await page.until("/^[+−]0\\.\\d{8}$/.test(document.querySelector('[data-neff-shift=\"1\"]')?.textContent||'')", 'heater-off 0.08', 180000);
  // HK10 a (after the result): the next result lets more maps go; which runs, derived from the file's
  // records below (coordinator ruling 2026-11-26: the sizes differ by platform, so the runs are derived,
  // not named here); Messages names them with one "Recompute Run N's maps" each
  await page.until(`(()=>{const t=document.getElementById('file-status').textContent;return t.startsWith('Run ${lastRunNumber} complete. ')&&/maps were not kept \\(16\\.8 MB limit\\)\\./.test(t)&&!!document.querySelector('#file-status [data-recompute-run]')})()`, 'the next result lets maps go', 60000);
  letGoMessage = await notice(); letGoButtons = await recomputeButtons();
  for (const [width, height, mobile, tag] of [[1440, 900, false, 'wide'], [390, 844, true, 'phone']]) { await size(width, height, mobile); await sleep(300); assert.equal(await overflow(), 0, 'HK10 a ' + tag); await page.screenshot('hk10a-' + tag); }
  await size(1440, 900);
  // the tab is the file: recovery holds it whole, and Export › Model with runs writes without a question
  await page.until("/kept for recovery in this browser$/.test(document.getElementById('autosave-status').textContent)", 'recovery of the tab', 60000);
  const recoveryWhole = await page.text('#autosave-status');
  // HQ: the note under the run list; the selected run's canvases (the newest run, compact) before Save,
  // to compare after Open and Restore
  await page.clickTreeItemLike(/^Runs · \d+ of 20$/); await page.until("!!document.querySelector('[data-mp-runs-kept]')", 'HQ run list note');
  hq.runList = await page.text('[data-mp-runs-kept]');
  assert.match(hq.runList, / File › Save keeps every run in one file\. When maps would not all fit, they are kept at single precision\.$/);
  hq.tab = await capture('tab', 'digest');
  const before5 = await listed(); await clearNotice(); await page.click('#menu-export-session');
  // round 13 (O1): the model file opened above (variant-008.json) is the current file, which the name dialog offers
  await page.until("document.getElementById('save-name-dialog')?.open", 'the 0.08 runs: name dialog');
  assert.equal(await page.eval("document.getElementById('session-overflow').open"), false);
  assert.equal(await page.eval("document.getElementById('save-name-input').value"), 'variant-008.json'); await page.click('#save-name-download');
  const big = await nextDownload(before5, 'the 0.08 runs'); assert.match(big.name, /^variant-008(?: \(\d\))?\.json$/);
  await page.until("/values only, without maps\\.$/.test(document.getElementById('file-status').textContent)", 'values-only notice');
  const bigNotice = await notice(), bigSession = JSON.parse(big.text);
  assert.ok(Buffer.byteLength(big.text) <= 16 * 1024 * 1024 - 16 * 1024);
  assert.equal(bigSession.version, 17);
  assert.equal(bigSession.runs.length, lastRunNumber);
  await fetchReplies(big.text);
  // the counts, derived independently of the product's chooser: each run's map bytes are its record
  // with the server's reply (as text, version 15's layout, or compact, encoded here) less its record
  // without maps, the base is the file less the maps it holds, and the maps are added in the order of
  // 3.2 (the selected run, then newest first; none pinned) while the total stays within 16,760,832 bytes
  const utf8 = t => Buffer.byteLength(t, 'utf8'), BUDGET = 16 * 1024 * 1024 - 16 * 1024;
  const stripMaps = result => {const {mesh, ...rest} = result, physics = {};
    for (const [n, p] of Object.entries(result.physics)) {
      if (p.type === 'thermal.steady2d') {const {temperature, ...k} = p; physics[n] = {...k, temperature: {unit: temperature.unit, location: temperature.location}};}
      else if (p.type === 'em.modes2d' && p.coupled) physics[n] = {...p, coupled: {temperature: {unit: p.coupled.temperature.unit, location: p.coupled.temperature.location}, refractive_index: {location: p.coupled.refractive_index.location}}};
      else physics[n] = p;}
    return {...rest, physics};};
  const recordText = (r, how) => {const reply = JSON.parse(replies.get(r.job)), {digest, counts, result, maps, ...head} = r;
    const kept = how !== 'not kept', record = {...head, maps: how, ...(kept ? {} : {counts: {nodes: reply.mesh.node_coordinates.length, triangles: reply.mesh.triangles.length}}),
      result: how === 'kept' ? reply : how === 'compact' ? compactOf(reply, r.document) : stripMaps(reply)};
    return sessionJson({...record, digest: recordDigest(record)});};
  // the records as the file holds them are those written here (the measurement is of the file's layout)
  bigSession.runs.forEach(r => assert.equal(sessionJson(r), recordText(r, r.maps), `run ${r.number}: record layout`));
  const mapsOf = how => bigSession.runs.map(r => utf8(recordText(r, how)) - utf8(recordText(r, 'not kept')));
  const textBytes = mapsOf('kept'), compactBytes = mapsOf('compact');
  const keptBytes = bigSession.runs.reduce((t, r, i) => t + (r.maps === 'compact' ? compactBytes[i] : 0), 0), baseMeasured = utf8(big.text) - keptBytes;
  // the base after result k: the file's base less the values-only records of the later runs (and their
  // commas), with the version text of that result's file (8 up to six runs as text, 15 above, 17 compact)
  const recordBytes = bigSession.runs.map(r => utf8(recordText(r, 'not kept')));
  const baseAt = (k, version) => baseMeasured - recordBytes.slice(k).reduce((t, b) => t + b + 1, 0) - 2 + String(version).length;
  const fitAt = (k, bytes, version, order) => {let total = baseAt(k, version); const fit = [];
    for (const i of order) if (total + bytes[i] <= BUDGET) {total += bytes[i]; fit.push(i + 1);}
    return fit;};
  const newestFirst = k => Array.from({length: k}, (_, j) => k - 1 - j);
  const derived = {conversion: null, firstLetGo: null};
  for (let k = 1; k <= lastRunNumber; k++) {
    if (derived.conversion === null && fitAt(k, textBytes, k > 6 ? 15 : 8, newestFirst(k)).length < k) derived.conversion = k;
    if (derived.conversion !== null && derived.firstLetGo === null && fitAt(k, compactBytes, 17, newestFirst(k)).length < k) derived.firstLetGo = k;
  }
  const fitRuns = fitAt(lastRunNumber, compactBytes, 17, newestFirst(lastRunNumber));
  stage('HK10 a measured map bytes', {textBytes, compactBytes, base: baseMeasured, budget: BUDGET, fit: fitRuns, derived, observed: {firstLetGo}});
  assert.ok(derived.conversion > 1 && derived.conversion < derived.firstLetGo, JSON.stringify(derived));
  assert.equal(firstLetGo, derived.firstLetGo, 'the first map is let go at the result the arithmetic says');
  assert.equal(converted, derived.conversion, 'the maps become compact at the result the arithmetic says');
  assert.deepEqual(bigSession.runs.filter(r => r.maps === 'compact').map(r => r.number), [...fitRuns].sort((a, b) => a - b), 'the screen keeps the maps the arithmetic fits');
  // the runs each result lets go, by the same rule as the arrival (coordinator ruling 2026-11-26): from
  // the conversion on, the runs that still hold maps and the new one, in the order of 3.2 (the new,
  // selected run, then newest first), each kept while the total stays within the budget
  const byOrder = (held, order) => order.filter(i => held.has(i));
  const greedy = (k, held, order) => {let total = baseAt(k, 17); const fit = new Set();
    for (const i of byOrder(held, order)) if (total + compactBytes[i] <= BUDGET) {total += compactBytes[i]; fit.add(i);}
    return fit;};
  let held = new Set(); const released = {};
  for (let k = 1; k <= lastRunNumber; k++) {
    held.add(k - 1); if (k < derived.conversion) continue;
    const fit = greedy(k, held, newestFirst(k)); released[k] = [...held].filter(i => !fit.has(i)).map(i => i + 1).sort((a, b) => a - b); held = fit;
  }
  const valuesOnly = bigSession.runs.map(r => r.number).filter(n => !held.has(n - 1));
  const seen = (message, buttons) => ({message, named: letGoOf(message), buttons});
  stage('HK10 a derived let-go', {compactBytes, base: baseMeasured, budget: BUDGET, released, valuesOnly, conversion: derived.conversion, firstLetGo,
    page: {first: seen(fifthMessage, fifthButtons), next: seen(letGoMessage, letGoButtons), saved: bigNotice}});
  const sameRuns = (message, buttons, runs, tag) => {
    assert.ok(runs.length > 0, `${tag}: the derived set is empty`);
    const named = letGoOf(message); assert.ok(named, `${tag}: ${message}`);
    assert.deepEqual([...named.runs].sort((a, b) => a - b), runs, `${tag}: the runs Messages names`);
    assert.equal(named.plural, runs.length > 1, `${tag}: singular or plural words`);
    assert.deepEqual(buttons.map(b => b[0]).sort((a, b) => a - b), runs, `${tag}: one Recompute button per run`);
    for (const [n, text] of buttons) assert.equal(text, `Recompute Run ${n}'s maps`, tag);
  };
  for (let k = derived.conversion; k < firstLetGo; k++) assert.deepEqual(released[k], [], `result ${k} lets no map go`);
  sameRuns(fifthMessage, fifthButtons, released[firstLetGo], 'the first let-go result');
  sameRuns(letGoMessage, letGoButtons, released[lastRunNumber], 'the next result');
  assert.deepEqual(valuesOnly, [...released[firstLetGo], ...released[lastRunNumber]].sort((a, b) => a - b));
  assert.ok(valuesOnly.includes(1), 'Run 1 keeps values only (HK10 b recomputes it)');
  assert.deepEqual([...held].map(i => i + 1).sort((a, b) => a - b), [...fitRuns].sort((a, b) => a - b), 'the order kept the maps the arithmetic fits');
  assert.deepEqual(bigSession.runs.map(r => r.maps), bigSession.runs.map(r => valuesOnly.includes(r.number) ? 'not kept' : 'compact'));
  assert.equal(bigNotice, `Session file variant-008.json sent to your browser's Downloads: the model, ${lastRunNumber} runs and the without-heater result. ${valuesOnly.length} runs (${valuesOnly.map(n => 'Run ' + n).join(', ')}) keep values only, without maps.`);
  const s5Arrays = {...compareArrays(big.text, {valuesOnly}), python: comparePython(big.path)};
  // HK10 b: Recompute Run 1's maps, its words read while the job's replies are held in the page
  await page.clickTreeItemLike(/^Runs · \d+ of 20$/);
  await page.until(`document.querySelectorAll('[data-mp-run]').length===${lastRunNumber}`, 'run list for the recompute');
  await page.click('[data-mp-run]:last-of-type');
  await page.until("!!document.querySelector('[data-mp-values-only] [data-mp-recompute]')", 'Run 1 without its maps');
  const valuesOnlyBanner = await page.text('[data-mp-values-only]');
  await page.eval("(()=>{const f=window.fetch;window.__held=[];window.__hold=true;window.fetch=(u,o)=>{const s=String(u);if(window.__hold&&s.includes('/api/multiphysics/jobs/'))return new Promise(go=>window.__held.push(()=>go(f(u,o))));return f(u,o);};window.__release=()=>{window.__hold=false;const h=window.__held;window.__held=[];h.forEach(x=>x());};})()");
  await clearNotice(); const recomputeStarted = Date.now(); await page.click('[data-mp-values-only] [data-mp-recompute]'); await page.until("window.__held.length>0", 'recompute started');
  const during = await page.eval("({heading:document.querySelector('.dock-title>span').textContent,status:document.getElementById('status').textContent,message:document.getElementById('file-status').textContent})");
  for (const [width, height, mobile, tag] of [[1440, 900, false, 'wide'], [390, 844, true, 'phone']]) { await size(width, height, mobile); await sleep(300); assert.equal(await overflow(), 0, 'HK10 b during ' + tag); }
  await size(1440, 900);
  await page.eval('window.__release()');
  await page.until("/^Run 1's maps recomputed from its stored model; its values match\\./.test(document.getElementById('file-status').textContent)", 'recompute matched', 180000);
  const recomputeSeconds = (Date.now() - recomputeStarted) / 1000, recomputed = await notice();
  await runReady();
  await page.clickTreeItem('Heat 1');
  await page.until("!!document.querySelector('canvas[data-mp-map=temperature]')", 'Run 1 heat map drawn again');
  for (const [width, height, mobile, tag] of [[1440, 900, false, 'wide'], [390, 844, true, 'phone']]) { await size(width, height, mobile); await sleep(300); assert.equal(await overflow(), 0, 'HK10 b after ' + tag); await page.screenshot('hk10b-' + tag); }
  await size(1440, 900);
  await page.clickTreeItemLike(/^Runs · \d+ of 20$/);
  await page.until(`document.querySelectorAll('[data-mp-run]').length===${lastRunNumber}`, 'run list after the recompute');
  const afterRecompute = await page.eval("[...document.querySelectorAll('[data-mp-run]')].map(b=>b.textContent)");
  // the order after a recompute (after the result): the selected run (Run 1), then the newest
  const afterFit = fitAt(lastRunNumber, compactBytes, 17, [0, ...newestFirst(lastRunNumber).filter(i => i !== 0)]), afterGo = bigSession.runs.map(r => r.number).filter(n => !(valuesOnly.includes(n) && n !== 1) && !afterFit.includes(n));
  // by the arrival's rule: the runs holding maps and Run 1, Run 1 first, then newest first
  const recomputeHeld = new Set([...held, 0]), recomputeFit = greedy(lastRunNumber, recomputeHeld, [0, ...newestFirst(lastRunNumber).filter(i => i !== 0)]);
  const recomputeGo = [...recomputeHeld].filter(i => !recomputeFit.has(i)).map(i => i + 1).sort((a, b) => a - b);
  stage('HK10 b derived', {recomputeGo, afterGo, page: seen(recomputed, [])});
  stage('HK10 a b', {fifthMessage, letGoMessage, recoveryWhole, bigNotice, valuesOnlyBanner, during, recomputed, recomputeSeconds, afterRecompute, afterFit, s5Seconds: (Date.now() - s5Started) / 1000, runs: lastRunNumber});
  assert.match(letGoMessage, new RegExp(`^Run ${lastRunNumber} complete\\. `));
  assert.match(valuesOnlyBanner, /^Run 1's maps are not kept; its n_eff, coupling check and iteration history are kept\. Maps are kept up to 16\.8 MB\. When a result or a recompute arrives, Studio keeps the selected run's maps first, then pinned runs', then the newest\. Selecting a run does not bring its maps back; Recompute does\./);
  assert.match(during.heading, /^Recomputing Run 1's maps · about \d+ (?:s|min)$/); assert.equal(during.status, during.heading); assert.equal(during.message, during.heading);
  // Run 1 is back (compact); the runs the arithmetic says go (Run 3 on Linux); the other values-only runs stay so
  assert.ok(recomputeGo.length > 0 && !recomputeGo.includes(1), JSON.stringify(recomputeGo));
  assert.deepEqual(afterGo, recomputeGo, JSON.stringify(afterFit));
  assert.match(recomputed, /^Run 1's maps recomputed from its stored model; its values match\. /);
  const named = letGoOf(recomputed); assert.ok(named, recomputed);
  assert.deepEqual([...named.runs].sort((a, b) => a - b), recomputeGo, 'the runs the recompute lets go'); assert.equal(named.plural, recomputeGo.length > 1);
  const valuesOnlyAfter = new Set([...valuesOnly.filter(n => n !== 1), ...recomputeGo]);
  assert.deepEqual(afterRecompute.map(t => / · values only$/.test(t)), [...bigSession.runs].reverse().map(r => valuesOnlyAfter.has(r.number)), JSON.stringify(afterRecompute));
  // opened, the saved file's values-only runs say so in the list and on their map pages
  await openSession(big.path);
  hq.opened = await capture('opened', 'digest');
  // HQ: the opened file saved again holds the same run records (its view and selection follow the
  // page); an opened, unchanged file leaves no new recovery record, so Restore restores that save's
  // record, which draws the same canvases
  const bigAgain = await saveSession('HQ compact again', {named: true});
  assert.deepEqual(JSON.parse(bigAgain.text).runs.map(r => sessionJson(r)), bigSession.runs.map(r => sessionJson(r)), 'the run records saved again are the file\'s');
  await page.until(`import('/workspace-assets/workspace-notebook-recovery.mjs').then(async m=>{const r=await m.indexedNotebookStore().load();return r?.savedFile?.name===${JSON.stringify(bigAgain.name)}&&r.savedFile.current===true})`, 'HQ record of the saved file', 60000);
  await page.call('Page.reload');
  await page.until("!!document.querySelector('[data-template=heated-waveguide]')&&!document.getElementById('recover-notebook').disabled", 'HQ reload');
  await clearNotice(); await page.click('#recover-notebook');
  await page.until("/^Recovered from this browser/.test(document.getElementById('file-status').textContent)", 'HQ recovered');
  hq.restored = await capture('restored', 'digest');
  for (const tag of ['opened', 'restored']) for (const [key] of CANVASES) {assert.ok(hq.tab[key], `HQ tab ${key}`); assert.equal(hq[tag][key], hq.tab[key], `HQ ${tag} ${key}: the same pixels as the tab`);
    assert.equal(hq[tag][key + ' note'], "Maps at single precision (float32). The values above are the engine's.", `HQ ${tag} ${key} note`);}
  await page.clickTreeItemLike(/^Runs · \d+ of 20$/);
  await page.until(`document.querySelectorAll('[data-mp-run]').length===${lastRunNumber}`, 'the runs opened');
  const bigList = await page.eval("[...document.querySelectorAll('[data-mp-run]')].map(b=>b.textContent)");
  // the saved file's values-only runs (derived above, coordinator ruling 2026-11-26), exactly
  assert.deepEqual(bigList.map(t => / · values only$/.test(t)), [...bigSession.runs].reverse().map(r => valuesOnly.includes(r.number)), JSON.stringify(bigList));
  await page.click('[data-mp-run]:last-of-type');
  await page.until("!!document.querySelector('[data-mp-values-only]')", 'values-only run shown');
  await page.clickTreeItem('Heat 1');
  await page.until("!!document.querySelector('[data-mp-no-maps]')", 'values-only heat page');
  assert.equal(await page.text('[data-mp-no-maps]'), 'Maps not kept in this file: n_eff, the coupling check and the iteration history are.');
  assert.equal(await page.exists('canvas[data-mp-map]'), false);
  await page.clickTreeItem('Modes 1');
  await page.until("!!document.querySelector('[data-mp-no-maps]')&&!!document.querySelector('[data-neff=\"1\"]')", 'values-only modes page');
  await page.clickTreeItem('Coupling check');
  await page.until("/Coupling check/.test(document.getElementById('canvas').innerText)", 'values-only coupling check');
  const counts = bigSession.runs[0].counts, us = n => n.toLocaleString('en-US');
  assert.match(await page.text('.mp-check tbody'), new RegExp(`${us(counts.nodes)} node temperatures, 300\\.0–[0-9.]+ K .*${us(counts.triangles)} triangle means \\(mean of 3 nodes\\) Passed · max \\|received − sent\\| = 0 K`));
  await page.screenshot('s5-values-only');
  for (const [width, height, mobile, tag] of [[1440, 900, false, 'wide'], [390, 844, true, 'phone']]) { await size(width, height, mobile); await sleep(300); assert.equal(await overflow(), 0, 'HQ ' + tag); await page.screenshot('hq-' + tag); }
  await size(1440, 900);
  stage('HQ compact maps in the tab', {converted, ...hq});
  stage('S5', {bigNotice, bytes: Buffer.byteLength(big.text), recoveryWhole, list: bigList, ...s5Arrays});

  // R19 (round 19, pre-registered): a real mouse click on the heater-off label ticks and unticks
  // its box (Y6), and the heated model's Run study asks before the six-run limit drops a run (Y4).
  await page.call('Page.reload');
  await page.until("!!document.querySelector('[data-template=heated-waveguide]')", 'reload for R19');
  await openTemplate(); await runReady();
  const mouseClick = async (selector, dx = null) => {
    // the selector is passed as an argument, not built into code
    const box = await page.on('function(s){const r=this.querySelector(s).getBoundingClientRect();return {left:r.left,top:r.top,width:r.width,height:r.height}}', selector);
    const at = {x: box.left + (dx === null ? box.width / 2 : dx), y: box.top + box.height / 2};
    for (const type of ['mousePressed', 'mouseReleased']) await page.call('Input.dispatchMouseEvent', {type, x: at.x, y: at.y, button: 'left', clickCount: 1});
    await sleep(300);
  };
  const baseline = () => page.eval("({checked:document.getElementById('run-baseline').checked,for:document.getElementById('run-baseline-option').htmlFor})");
  const y6 = {start: await baseline()};
  await mouseClick('#run-baseline-option', 40); y6.text = await baseline();   // on "Also solve without heater"
  await mouseClick('#run-baseline-time'); y6.note = await baseline();          // on "(about 1 s more)"
  stage('R19 Y6 heater-off label', y6);
  assert.deepEqual(y6, {start: {checked: true, for: 'run-baseline'}, text: {checked: false, for: 'run-baseline'}, note: {checked: true, for: 'run-baseline'}});
  // R21 (round 21, pre-registered; replaces round 19's Y4 and round 20's Z7 dialog stages): 20 runs (six
  // before run retention, H1 HK10 c: the run numbers 14 higher),
  // then W5 no drop line while the model equals a run's, W2 Run study starting at once with the line
  // during the run, Pin during the run, the drop when the result arrives and the swap in Messages
  const r21Started = Date.now();
  for (let n = 1; n <= 20; n++) await runAndWait(n);
  const twentyRunsSeconds = (Date.now() - r21Started) / 1000;
  const mpDrop = () => page.eval("({hidden:document.getElementById('mp-run-drop').hidden,text:document.getElementById('mp-run-drop-text').textContent,pin:document.getElementById('mp-run-drop-pin').hidden?null:document.getElementById('mp-run-drop-pin').textContent})");
  const w5 = {matched: await mpDrop()};
  await page.clickTreeItem('solve order 1 Heat 1 · Heat transfer');
  await page.until("!!document.getElementById('mp-f-physics-heat1-heat_source_density-heater')", 'R21 heat settings');
  await page.type('#mp-f-physics-heat1-heat_source_density-heater', '9e14'); await sleep(600); await runReady();
  w5.differ = await mpDrop();
  stage('R21 W5 heated drop line', w5);
  assert.equal(w5.matched.hidden, true);
  assert.equal(w5.differ.hidden, false); assert.match(w5.differ.text, /^If you run: drops Run 1 \(run at \d{1,2}:\d\d(?: [AP]M)?\) · pin it to keep it$/); assert.equal(w5.differ.pin, 'Pin Run 1');
  // W2: the job's status replies are held in the page until released, so the line during the run is read deterministically
  await page.eval("(()=>{const f=window.fetch;window.__held=[];window.__hold=true;window.fetch=(u,o)=>{const s=String(u);if(window.__hold&&s.includes('/api/multiphysics/jobs/'))return new Promise(go=>window.__held.push(()=>go(f(u,o))));return f(u,o);};window.__release=()=>{window.__hold=false;const h=window.__held;window.__held=[];h.forEach(x=>x());};})()");
  await clearNotice(); await page.click('#run-multiphysics'); await page.until("window.__held.length>0", 'R21 heated run started');
  const w2 = {during: {...await mpDrop(), dialog: await page.eval("!!document.getElementById('run-drop-confirm')"), run: await page.text('#run-multiphysics')}};
  for (const [width, height, mobile, tag] of [[1440, 900, false, 'wide'], [390, 844, true, 'phone']]) { await size(width, height, mobile); await sleep(300); assert.equal(await overflow(), 0, 'R21 heated line during the run ' + tag); }
  await size(1440, 900);
  await page.click('#mp-run-drop-pin'); await sleep(300); w2.pinned = await mpDrop();
  await page.eval('window.__release()');
  await page.until("/^Run 21 · /.test(document.querySelector('.dock-title>span').textContent)", 'R21 heated run 21', 180000); await runReady();
  await page.until("!!document.querySelector('#file-status [data-keep-run]')", 'R21 heated swap offered', 60000);
  w2.after = {message: await page.text('#file-status'), keep: await page.eval("document.querySelector('#file-status [data-keep-run]').textContent")};
  for (const [width, height, mobile, tag] of [[1440, 900, false, 'wide'], [390, 844, true, 'phone']]) { await size(width, height, mobile); await sleep(300); assert.equal(await overflow(), 0, 'R21 heated swap button ' + tag); }
  await size(1440, 900);
  await page.click('#file-status [data-keep-run]'); await sleep(300);
  w2.swapped = {message: await page.text('#file-status'), keep: await page.eval("!!document.querySelector('#file-status [data-keep-run]')")};
  await page.clickTreeItemLike(/^Runs · \d+ of 20$/); await page.until("document.querySelectorAll('[data-mp-run]').length===20", 'R21 heated run list');
  w2.runs = await page.eval("[...document.querySelectorAll('[data-mp-run]')].map(b=>b.textContent.replace('Pinned · ','').split(' · ')[0])");
  stage('R21 W2 heated run at once, drop at the result, swap', {...w2, twentyRunsSeconds});
  assert.equal(w2.during.dialog, false); assert.equal(w2.during.run, 'Running… (stop it under Study)');
  assert.equal(w2.during.hidden, false); assert.match(w2.during.text, /^When this run finishes, Run 1 \(run at \d{1,2}:\d\d(?: [AP]M)?\) is dropped$/); assert.equal(w2.during.pin, 'Pin Run 1');
  assert.match(w2.pinned.text, /^When this run finishes, Run 2 \(run at [^)]+\) is dropped$/); assert.equal(w2.pinned.pin, 'Pin Run 2');
  assert.match(w2.after.message, / Run 2 \(run at [^)]+\) was dropped Keep Run 2, drop Run 3 \(run at [^)]+\) instead$/);
  assert.match(w2.after.keep, /^Keep Run 2, drop Run 3 \(run at [^)]+\) instead$/);
  assert.match(w2.swapped.message, /^Run 2 \(run at [^)]+\) is back; Run 3 \(run at [^)]+\) was dropped instead\.$/); assert.equal(w2.swapped.keep, false);
  assert.deepEqual(w2.runs, ['Run 21', ...Array.from({length: 17}, (_, i) => `Run ${20 - i}`), 'Run 2', 'Run 1']);
  // R22 (round 22 V4, pre-registered P4): Pin Run N names the run the next result drops instead; with
  // every other earlier run pinned the result drops the last unpinned one and says why there is no swap
  await page.clickTreeItem('solve order 1 Heat 1 · Heat transfer');
  await page.until("!!document.getElementById('mp-f-physics-heat1-heat_source_density-heater')", 'R22 heat settings');
  await page.type('#mp-f-physics-heat1-heat_source_density-heater', '8e14'); await sleep(600); await runReady();
  const v4 = {line: await mpDrop(), pins: []};
  const earlierRuns = [2, ...Array.from({length: 17}, (_, i) => i + 4)];
  for (const n of earlierRuns) {
    assert.equal((await mpDrop()).pin, `Pin Run ${n}`);
    await page.click('#mp-run-drop-pin'); await sleep(300);
    v4.pins.push({message: await page.text('#file-status'), ...await mpDrop()});
  }
  for (const [width, height, mobile, tag] of [[1440, 900, false, 'wide'], [390, 844, true, 'phone']]) { await size(width, height, mobile); await sleep(300); assert.equal(await overflow(), 0, 'R22 heated pinned ' + tag); }
  await size(1440, 900);
  await clearNotice(); await page.click('#run-multiphysics');
  await page.until("/^Run 22 · /.test(document.querySelector('.dock-title>span').textContent)", 'R22 heated run 22', 180000); await runReady();
  await page.until("document.getElementById('file-status').textContent.includes('every other earlier run is pinned')", 'R22 heated no-swap words', 120000);
  v4.after = {message: await page.text('#file-status'), keep: await page.eval("!!document.querySelector('#file-status [data-keep-run]')")};
  await page.clickTreeItemLike(/^Runs · \d+ of 20$/); await page.until("document.querySelectorAll('[data-mp-run]').length===20", 'R22 heated run list');
  v4.runs = await page.eval("[...document.querySelectorAll('[data-mp-run]')].map(b=>b.textContent.replace('Pinned · ','').split(' · ')[0])");
  stage('R22 V4 heated pin and no swap', v4);
  assert.match(v4.line.text, /^If you run: drops Run 2 \(run at [^)]+\) · pin it to keep it$/);
  const order = [...earlierRuns, 21];
  v4.pins.forEach((p, i) => assert.match(p.message, new RegExp(`^Run ${order[i]} pinned\\. If you run: drops Run ${order[i + 1]} \\(run at [^)]+\\) · pin it to keep it$`)));
  assert.equal(v4.pins.at(-1).pin, null);
  assert.match(v4.after.message, / Run 21 \(run at [^)]+\) was dropped; every other earlier run is pinned, so no other run can be dropped instead$/);
  assert.equal(v4.after.keep, false);
  assert.deepEqual(v4.runs, ['Run 22', ...Array.from({length: 17}, (_, i) => `Run ${20 - i}`), 'Run 2', 'Run 1']);

  // the 3D frames page draws with WebGL. A browser without it (the hosted macOS runners) logs three.js's own message for
  // each canvas; only that message, and only where a canvas gives no WebGL context, is reported apart, not failed
  report.webgl = await page.eval("!!(document.createElement('canvas').getContext('webgl2'))");
  const noWebgl = text => /^THREE\.WebGLRenderer: (A WebGL context could not be created|THREE\.WebGLRenderer: Error creating WebGL context)/.test(text);
  report.webglMessages = report.webgl ? [] : report.consoleErrors.filter(noWebgl);
  const consoleErrors = report.webgl ? report.consoleErrors : report.consoleErrors.filter(text => !noWebgl(text));
  assert.deepEqual(report.exceptions, []); assert.deepEqual(consoleErrors, []);
  report.status = 'passed';
} catch (error) {
  report.status = 'failed'; report.error = String(error?.stack || error);
  // what the page said when it failed
  try { report.screen = await diagnose(); } catch {}
  process.exitCode = 1;
} finally {
  for (const child of owned) child.kill();
  await save();
  await rm(profile, {recursive: true, force: true}).catch(() => {});
  await endScript(owned, ['[session browser]', report.status, report.error || ''].join(' '));
}
