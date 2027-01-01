// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Real-browser check of project files (P3, docs/packages/simcase/workspace.md "Project files"):
// every model of a Studio tab in one file. At 1440 × 900 and at 390 × 844, by role and accessible
// name (the accessibility tree), with no horizontal page overflow at any step (V-P13):
//   Optical waveguide, 600 × 300 nm, run; 700 × 300 nm with Modes to find 4, run; Heated silicon
//   waveguide, run (with the without-heater result); the project named "Heater study" and File ›
//   Save As heater-study.json (its suggested name); then (V-P7)
//   the Studio server restarted and a new browser with a new profile; File › Open of the file; both
//   models read back the same value strings, marked as read from the file, and no run starts
//   (every POST after the open is a model check, /api/multiphysics/validate).
// Also: V-P1 the file opened and saved again equals the first save but for its save time; V-P11
// the name dialog, Save again under the remembered name and the "downloaded" title; V-P10 the save
// picker stubbed at window.showSaveFilePicker (navigator.webdriver false): Save As writes the
// project, Save writes it again with no dialog, a cancel writes nothing, a failed write leaves the
// old file whole; V-P3 three damaged files refused by name with the tab unchanged. With
// --old-python <python> (a Python whose simcase is an older checkout's), V-P9: that Studio
// refuses the project file with its existing message and keeps its workspace.
// Drives a preinstalled Chrome through the DevTools protocol with Node's built-in fetch and
// WebSocket; no npm package and no browser download. Fails, never skips, when no browser is found.
//
//   node tools/studio_browser/studio_project_browser.mjs --python <python> --output <dir> [--chrome <path>] [--old-python <python>]
import assert from 'node:assert/strict';
import {spawn, spawnSync} from 'node:child_process';
import {existsSync, realpathSync} from 'node:fs';
import {mkdir, mkdtemp, readdir, readFile, rm, stat, writeFile} from 'node:fs/promises';
import {createServer} from 'node:net';
import {tmpdir} from 'node:os';
import {basename, dirname, join, resolve} from 'node:path';
import {fileURLToPath} from 'node:url';
import {endScript, launchBrowser} from './browser_launch.mjs';
import {reload} from './reload.mjs';
import {perCard, rowCounts, START_CARDS} from './start_cards.mjs';
import {assertFirstScreen, assertLibraryRestore, assertNewestDescription, libraryRestore} from './library_restore_checks.mjs';
import {servedOriginLine} from './served_origin.mjs';

const args = Object.fromEntries(process.argv.slice(2).reduce((pairs, value, index, all) =>
  index % 2 ? pairs : [...pairs, [value.replace(/^--/, ''), all[index + 1]]], []));
if (!args.python || !args.output) throw new Error('usage: --python <python> --output <dir> [--chrome <path>] [--old-python <python>]');
console.log(servedOriginLine(args.python));
if (args['old-python']) console.log(servedOriginLine(args['old-python']));
const out = resolve(args.output);
await mkdir(out, {recursive: true});
const report = {status: 'incomplete', node: process.version, platform: process.platform, stages: [], exceptions: [], consoleErrors: []};
const sleep = ms => new Promise(r => setTimeout(r, ms));
const save = () => writeFile(join(out, 'report.json'), JSON.stringify(report, null, 1) + '\n', 'utf8');
const stage = (name, data = {}) => { report.stages.push({name, ...data}); console.log('[project browser]', name, JSON.stringify(data)); };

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
function launch(command, argv, name, env = {}) {
  const child = spawn(command, argv, {stdio: ['ignore', 'pipe', 'pipe'], env: {...process.env, OPENBLAS_NUM_THREADS: '1', OMP_NUM_THREADS: '1', MKL_NUM_THREADS: '1', ...env}});
  owned.push(child);
  let log = '';
  child.stdout.on('data', x => { log += x; });
  child.stderr.on('data', x => { log += x; });
  child.on('error', e => { log += String(e); });
  child.done = new Promise(r => child.on('close', (exit, signal) => { report[name] = {exit, signal}; writeFile(join(out, name + '.log'), log, 'utf8').then(r, r); }));
  return child;
}
async function stopProcess(child) {
  child.kill(process.platform === 'win32' ? undefined : 'SIGINT');
  await Promise.race([child.done, sleep(15000)]);
  if (child.exitCode === null && child.signalCode === null) { child.kill('SIGKILL'); await Promise.race([child.done, sleep(5000)]); }
}

// Run retention (design "Keeping more runs"): the optical model keeps 20 runs. K4 adds fourteen pinned
// runs without fields (a design no stage computes) by Add runs from file right before the run that
// reaches the limit, so every older run is the stage's own and the limit drops the same run as at
// six runs; the later runs are numbered 14 higher.
const VALUES_ONLY_RUNS = fileURLToPath(new URL('../../tests/simcase/studio_session_fixtures/optical-values-only-14.json', import.meta.url));
async function addValuesOnlyRuns(p, label) {
  const {root} = await p.call('DOM.getDocument');
  const {nodeId} = await p.call('DOM.querySelector', {nodeId: root.nodeId, selector: '#run-import-file'});
  await p.call('DOM.setFileInputFiles', {nodeId, files: [VALUES_ONLY_RUNS]});
  await p.until("document.getElementById('run-import-confirm')?.open", label + ': add runs question');
  await p.eval("document.getElementById('confirm-run-import').click()");
  await p.until("/^Saved runs imported\\./.test(document.getElementById('file-status').textContent)", label + ': fourteen runs added');
}
const CLICK = function (selector) { return this.on('function(s){const e=this.querySelector(s);if(!e)throw Error("missing "+s);e.click();return true}', selector); };
class Page {
  constructor(url) {
    this.id = 0; this.pending = new Map(); this.ws = new WebSocket(url); this.events = [];
    // the browser's own download events (Browser.setDownloadBehavior eventsEnabled); newDownload
    // takes them in order from downloadsRead
    this.downloads = []; this.downloadsRead = 0;
    this.ready = new Promise((r, j) => { this.ws.addEventListener('open', r, {once: true}); this.ws.addEventListener('error', j, {once: true}); });
    this.ws.addEventListener('message', event => {
      const message = JSON.parse(event.data);
      if (message.id) {
        const call = this.pending.get(message.id); if (!call) return;
        this.pending.delete(message.id); clearTimeout(call.timer);
        message.error ? call.reject(new Error(JSON.stringify(message.error))) : call.resolve(message.result);
      } else if (message.method === 'Runtime.exceptionThrown') report.exceptions.push(message.params.exceptionDetails?.exception?.description || message.params.exceptionDetails?.text);
      else if (message.method === 'Runtime.consoleAPICalled' && message.params.type === 'error') report.consoleErrors.push(message.params.args.map(a => a.value ?? a.description).join(' '));
      else if (message.method === 'Network.requestWillBeSent' || message.method === 'Page.fileChooserOpened') this.events.push(message);
      else if (message.method === 'Browser.downloadWillBegin' || message.method === 'Browser.downloadProgress') this.downloads.push({...message, at: Math.round(performance.now())});
      else if (message.method && this.onEvent) this.onEvent(message);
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
    throw new Error('timed out waiting for ' + label + ' · ' + await this.eval("document.getElementById('file-status')?.textContent").catch(() => ''));
  }
  // Runs a fixed function on the document with the arguments as values, so no page code is built from them.
  async on(declaration, ...values) {
    const {result: document} = await this.call('Runtime.evaluate', {expression: 'document'});
    const result = await this.call('Runtime.callFunctionOn', {objectId: document.objectId, functionDeclaration: declaration,
      arguments: values.map(value => ({value})), awaitPromise: true, returnByValue: true});
    if (result.exceptionDetails) throw new Error('page: ' + (result.exceptionDetails.exception?.description || result.exceptionDetails.text));
    return result.result.value;
  }
  text(selector) { return this.on('function(s){const e=this.querySelector(s);return e?e.textContent:null}', selector); }
  texts(selector) { return this.on('function(s){return [...this.querySelectorAll(s)].map(e=>e.textContent)}', selector); }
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

  // The one element with this role and accessible name, as assistive technology finds it (the
  // accessibility tree). match: 'exact', or 'start' for a card whose name begins with its title.
  async role(role, name, match = 'exact') {
    const {result: document} = await this.call('Runtime.evaluate', {expression: 'document'});
    const query = match === 'exact' ? {objectId: document.objectId, accessibleName: name, role} : {objectId: document.objectId, role};
    const {nodes} = await this.call('Accessibility.queryAXTree', query);
    // 'start': the name begins with the text, after a card's icon character
    const found = nodes.filter(n => !n.ignored && (match === 'exact' || (n.name?.value ?? '').replace(/^[^\p{L}\p{N}]+/u, '').startsWith(name)));
    if (found.length !== 1) throw new Error(`${found.length} ${role} named ${JSON.stringify(name)}`);
    const {object} = await this.call('DOM.resolveNode', {backendNodeId: found[0].backendDOMNodeId});
    return object.objectId;
  }
  async act(objectId, declaration, ...values) {
    // userGesture: a click by role is a user's click (File › Open's file chooser needs one)
    const result = await this.call('Runtime.callFunctionOn', {objectId, functionDeclaration: declaration, arguments: values.map(value => ({value})), awaitPromise: true, returnByValue: true, userGesture: true});
    if (result.exceptionDetails) throw new Error('page: ' + (result.exceptionDetails.exception?.description || result.exceptionDetails.text));
    return result.result.value;
  }
  // A redraw between finding the control and clicking it leaves the found element out of the page,
  // where a click does nothing; a user's click lands on the control drawn, so it is found again.
  async press(role, name, match) {
    for (let tries = 0; !await this.act(await this.role(role, name, match), 'function(){if(!this.isConnected)return false;this.click();return true}');)
      if (++tries === 5) throw new Error(`${role} named ${JSON.stringify(name)} was redrawn ${tries} times before the click`);
    if (role === 'button' && name === 'Run study') await this.answerSlabQuestion(); await sleep(200);
  }
  // typing as a user does: focus, select, insert the text, leave the field
  async fill(role, name, text, match = 'exact') {
    const id = await this.role(role, name, match);
    await this.act(id, 'function(){this.focus();this.select();return true}');
    await this.call('Input.insertText', {text: String(text)});
    await this.act(id, 'function(){this.dispatchEvent(new Event("change",{bubbles:true}));this.blur();return true}');
    await sleep(200);
  }
  async screenshot(name) { const png = await this.call('Page.captureScreenshot', {format: 'png'}); await writeFile(join(out, name + '.png'), Buffer.from(png.data, 'base64')); }
}

const profiles = await mkdtemp(join(tmpdir(), 'openphysics-project-browser-'));
const downloads = join(out, 'downloads');
await mkdir(downloads, {recursive: true});
let browser = null;
try {
  const chrome = findChrome();
  report.chrome = chrome || null;
  if (!chrome) throw new Error('No preinstalled Chrome, Chromium or Edge found; set --chrome or CHROME_PATH. No browser is downloaded.');
  const apiPort = await freePort(), base = `http://127.0.0.1:${apiPort}`;
  // python: another Python, whose simcase is an older checkout's (V-P9)
  const startServer = async (name, python = args.python) => {
    const child = launch(python, ['-I', '-m', 'simcase.studio', '--workspace', '--no-browser', '--port', String(apiPort)], name);
    for (let i = 0; i < 240; i++) { try { if ((await fetch(base + '/workspace')).ok) return child; } catch {} await sleep(250); }
    throw new Error('Studio did not start: ' + name);
  };
  const sandbox = process.getuid?.() === 0 ? ['--no-sandbox'] : [];
  // a browser with a profile of its own; the save picker removed at document start (a headless run
  // cannot answer it), so Save asks for a name in Studio's dialog and the browser downloads the file
  // reuse: the number of an earlier profile, to start the browser again on it (its browser recovery kept)
  let browsers = 0;
  const startBrowser = async (reuse = null) => {
    const n = reuse ?? ++browsers, dir = join(profiles, 'profile-' + n);
    const {target} = await launchBrowser({launch: (command, argv, attempt) => launch(command, argv, `browser-${n}-${attempt}`), command: chrome, freePort, report,
      argv: (port, attempt) => ['--headless=new', '--disable-gpu', '--enable-unsafe-swiftshader', ...sandbox, '--no-first-run', '--no-default-browser-check', '--remote-debugging-address=127.0.0.1',
        '--remote-debugging-port=' + port, '--user-data-dir=' + join(dir, 'attempt-' + attempt), '--window-size=1440,900', 'about:blank']});
    const page = new Page(target.webSocketDebuggerUrl); await page.ready;
    for (const domain of ['Runtime', 'Page', 'DOM', 'Accessibility', 'Network']) await page.call(domain + '.enable');
    await page.call('Browser.setDownloadBehavior', {behavior: 'allow', downloadPath: downloads, eventsEnabled: true});
    // the browser's product and version, for a download it cancels (Windows: canceled while "Scanning for malware")
    if (!report.browserVersion) { const {product, revision, userAgent} = await page.call('Browser.getVersion'); report.browserVersion = {product, revision, userAgent}; }
    await page.call('Page.addScriptToEvaluateOnNewDocument', {source: 'delete window.showSaveFilePicker;delete Window.prototype.showSaveFilePicker;'});
    await page.call('Page.setInterceptFileChooserDialog', {enabled: true});
    page.process = owned.at(-1);
    return page;
  };
  const stopBrowser = async page => { try { await page.call('Browser.close'); } catch {} await Promise.race([page.process.done, sleep(10000)]); };
  const listDownloads = async () => Object.fromEntries(await Promise.all((await readdir(downloads)).filter(n => n.endsWith('.json')).map(async n => [n, (await stat(join(downloads, n))).mtimeMs])));
  // The next download the page starts, by the browser's own events: Browser.downloadWillBegin for it,
  // then Browser.downloadProgress until it is completed (or canceled), within the same 30 s as before.
  // The file must then be in downloads/ and new or rewritten since `before`, as before.
  const newDownload = async before => {
    const end = Date.now() + 30000, events = () => page.downloads.slice(page.downloadsRead);
    let begun = null, last = null;
    while (Date.now() < end) {
      begun ??= events().find(e => e.method === 'Browser.downloadWillBegin') ?? null;
      if (begun) last = events().filter(e => e.method === 'Browser.downloadProgress' && e.params.guid === begun.params.guid).at(-1) ?? last;
      if (last && last.params.state !== 'inProgress') break;
      await sleep(100);
    }
    if (last?.params.state === 'completed') {
      page.downloadsRead = page.downloads.indexOf(last) + 1;
      const file = last.params.filePath, name = basename(file), now = await listDownloads();
      // both folders as the file system names them (a short 8.3 name, a symbolic link or the drive
      // letter's case may differ between the path given and the one Chrome reports)
      assert.equal(realpathSync.native(dirname(file)), realpathSync.native(downloads), 'the download is saved in downloads/: ' + file);
      assert.ok(name in now && before[name] !== now[name], 'the download is a new or rewritten file: ' + name);
      return name;
    }
    // the step fails as before (the same 30 s, no retry); first it keeps the page's state for the artifact
    // (main run 46194215735, Windows: "no new download" at R16 S5 with nothing else recorded) and
    // the browser's download events since the last download taken
    try {
      report.missingDownload = {after: report.stages.at(-1)?.name ?? null, downloads: Object.keys(await listDownloads()),
        events: events().map(e => ({method: e.method, at: e.at, ...e.params})), browserVersion: report.browserVersion ?? null, now: Math.round(performance.now()),
        ...await page.eval("({status:document.getElementById('file-status')?.textContent??null,dialogs:[...document.querySelectorAll('dialog[open]')].map(d=>d.textContent.slice(0,600)),active:document.activeElement?.id||document.activeElement?.tagName||null})")};
      console.log('[project browser] missing download', JSON.stringify(report.missingDownload));
      await page.screenshot('missing-download'); await save();
      // the browser's own reason for a download it began and did not complete, as chrome://downloads
      // shows it (lastReasonText, e.g. "Failed - Download error"; state 5 is interrupted): the page
      // leaves the tab, which this failure ends anyway
      if (begun) {
        await page.call('Page.navigate', {url: 'chrome://downloads'}); await sleep(1500);
        report.missingDownload.browserDownloads = await page.eval("[...document.querySelector('downloads-manager')?.shadowRoot.querySelectorAll('downloads-item')??[]].map(i=>({name:i.data?.fileName??null,state:i.data?.state??null,reason:i.data?.lastReasonText??null,danger:i.data?.dangerType??null,text:i.shadowRoot.textContent.replace(/\\s+/g,' ').trim().slice(0,300)}))");
        console.log('[project browser] browser downloads', JSON.stringify(report.missingDownload.browserDownloads)); await save();
      }
    } catch (e) { report.missingDownload = {...report.missingDownload, recordError: String(e)}; }
    throw new Error(!begun ? 'no new download (the browser began none)' : `no new download (${begun.params.suggestedFilename}: ${last?.params.state ?? 'no progress'})`); };
  const withoutTime = text => String(text).replace(/"savedAt":"[^"]*"/, '"savedAt":""');

  let server = await startServer('server-1');
  let page = await startBrowser();
  const size = (width, height, mobile) => page.call('Emulation.setDeviceMetricsOverride', {width, height, deviceScaleFactor: 1, mobile});
  const overflow = () => page.eval('document.documentElement.scrollWidth-document.documentElement.clientWidth');
  const noOverflow = async label => { const over = await overflow(); assert.ok(over <= 0, `${label}: the page overflows by ${over}px`); };
  const status = () => page.text('#file-status');
  const title = () => page.text('#project');
  const footer = () => page.text('#autosave-status');
  // File › Open by role and name: the file chooser it opens is answered at the DevTools boundary
  const openFile = async path => {
    const seen = page.events.length;
    await page.press('button', 'File'); await page.press('menuitem', 'Open…');
    for (let i = 0; i < 100 && !page.events.slice(seen).some(e => e.method === 'Page.fileChooserOpened'); i++) await sleep(100);
    const chooser = page.events.slice(seen).find(e => e.method === 'Page.fileChooserOpened');
    assert.ok(chooser, 'File › Open opens a file chooser');
    await page.call('DOM.setFileInputFiles', {files: [path], backendNodeId: chooser.params.backendNodeId});
  };
  const opticalValues = () => page.eval("({neff:[...document.querySelectorAll('#modes-table [data-neff]')].map(e=>e.textContent),te:[...document.querySelectorAll('#modes-table tbody tr')].map(r=>r.cells[2]?.textContent??null)})");
  const heatedValues = () => page.eval("['[data-neff=\"1\"]','[data-neff-alone=\"1\"]','[data-neff-shift=\"1\"]'].map(s=>document.querySelector(s)?.textContent??null)");
  const runOptical = async label => {
    await page.until("!document.getElementById('run-optical').disabled", label + ': Run enabled', 60000);
    await page.eval("document.getElementById('job-message').textContent=''");
    await page.press('button', 'Run study');
    await page.until("/complete/i.test(document.getElementById('job-message').textContent)&&document.getElementById('run-optical').textContent==='Run study'", label, 180000);
    await page.until("!!document.getElementById('modes-table')", label + ': modes table');
  };
  // the run list item whose text begins with the run's number, by its own text
  const showRun = async number => {
    await page.on('function(prefix){const b=[...this.querySelectorAll(".run-item")].find(e=>e.textContent.startsWith(prefix)||e.textContent.includes(" · "+prefix));if(!b)throw Error("no "+prefix);b.click();return true}', `Run ${number} `);
    await sleep(400); await page.until("!!document.getElementById('modes-table')", 'run ' + number + ' shown');
  };

  const values = {};
  for (const [width, height, mobile, tag] of [[1440, 900, false, 'wide'], [390, 844, true, 'phone']]) {
    if (tag === 'phone') { await stopBrowser(page); page = await startBrowser(); }
    await size(width, height, mobile);
    await page.call('Page.navigate', {url: base + '/workspace'});
    await page.until("/^Connected/.test(document.getElementById('connection-status').textContent)&&!!document.querySelector('[data-template=optical]')", 'start page ' + tag);
    // V-P13: every step by role and name, no horizontal overflow at any of them
    await page.press('button', 'Optical waveguide', 'start'); await page.until("!!document.getElementById('shape-w')", 'optical model ' + tag); await noOverflow(tag + ' optical');
    assert.match(await title(), /^Untitled project · not saved to a file · /);
    await page.fill('spinbutton', 'Width [nm]', 600); await page.fill('spinbutton', 'Height [nm]', 300); await noOverflow(tag + ' 600 × 300');
    await runOptical(tag + ' run 1'); await noOverflow(tag + ' run 1');
    const run1 = await opticalValues();
    await page.press('tab', 'Model'); await page.press('treeitem', 'Geometry'); await page.until("!!document.getElementById('shape-w')", 'geometry ' + tag);
    await page.fill('spinbutton', 'Width [nm]', 700);
    await page.press('treeitem', 'Optical modes'); await page.until("!!document.getElementById('mode-count-number')", 'optical modes ' + tag);
    await page.fill('spinbutton', 'Modes to find', 4, 'start'); await noOverflow(tag + ' Modes to find 4');
    await runOptical(tag + ' run 2'); await noOverflow(tag + ' run 2');
    const run2 = await opticalValues();
    await page.press('tab', 'Library'); await page.until("!!document.querySelector('[data-template=heated-waveguide]')", 'Library ' + tag); await noOverflow(tag + ' Library');
    await page.press('button', 'Heated silicon waveguide', 'start');
    await page.until("/^Heated silicon waveguide ready\\./.test(document.getElementById('file-status').textContent)", 'heated model ' + tag, 60000);
    assert.equal(await page.eval("!!document.querySelector('dialog[open]')"), false, 'switching models inside a project asks nothing');
    await page.until("!document.getElementById('run-multiphysics').disabled", 'heated Run ' + tag, 60000); await noOverflow(tag + ' heated');
    await page.press('button', 'Run study');
    await page.until("/^[+−]0\\.\\d{8}$/.test(document.querySelector('[data-neff-shift=\"1\"]')?.textContent||'')", 'heated run with the without-heater result ' + tag, 240000);
    await page.until("!document.getElementById('run-multiphysics').disabled", 'heated run done ' + tag, 60000); await noOverflow(tag + ' heated results');
    const heated = await heatedValues();
    // an untitled project suggests untitled-project.json; Cancel writes nothing
    let before = await listDownloads();
    await page.press('button', 'File'); await page.press('menuitem', 'Save As…');
    await page.until("document.getElementById('save-name-dialog').open", 'Save As name dialog ' + tag); await noOverflow(tag + ' name dialog');
    assert.equal(await page.eval("document.getElementById('save-name-input').value"), 'untitled-project.json', 'an untitled project suggests untitled-project.json');
    await page.press('button', 'Cancel'); assert.equal(await status(), 'Save As cancelled; nothing was written.');
    // the project named "Heater study" in the Library (Project name, Rename); File › Save As then
    // suggests its slug, heater-study.json, which Download keeps (the name dialog; no picker here)
    await page.press('tab', 'Library'); await page.until("!!document.getElementById('project-name-input')", 'Library project name ' + tag);
    await page.fill('textbox', 'Project name', 'Heater study'); await page.press('button', 'Rename');
    assert.equal(await status(), 'Project renamed to “Heater study”. File › Save writes the new name.');
    assert.match(await title(), /^Heater study · not saved to a file · /); await noOverflow(tag + ' renamed');
    await page.press('button', 'File'); await page.press('menuitem', 'Save As…');
    await page.until("document.getElementById('save-name-dialog').open", 'Save As name dialog ' + tag);
    assert.equal(await page.eval("document.getElementById('save-name-input').value"), 'heater-study.json', 'the slug of the project name');
    await page.press('button', 'Download');
    const fileName = await newDownload(before), path = join(downloads, fileName), text = await readFile(path, 'utf8'), message = await status();
    stage(`V-P13 ${tag} saved`, {fileName, bytes: Buffer.byteLength(text), message, title: await title(), run1, run2, heated});
    assert.equal(fileName, 'heater-study.json');
    assert.equal(message, "Project file heater-study.json sent to your browser's Downloads: Optical waveguide (2 runs, the comparison) and Heated silicon waveguide (1 run, the without-heater result).");
    assert.ok(!message.includes('not in this file') && !(await page.eval('document.body.innerText')).includes('not in this file'), 'no "not in this file" after Save');
    assert.match(await title(), /^Heater study · heater-study\.json · downloaded \d{1,2}:\d\d(?: [AP]M)?$/);
    assert.equal(await page.eval("document.getElementById('project').title"), 'Your browser may have added “ (1)” to the file name.');
    const doc = JSON.parse(text);
    assert.deepEqual([doc.format, doc.version, doc.name, doc.active, doc.models.map(m => [m.id, m.kind, m.title, m.card])],
      ['openphysics-studio-project', 1, 'Heater study', 'm2', [['m1', 'workspace', 'Optical waveguide', 'optical'], ['m2', 'multiphysics', 'Heated silicon waveguide', 'heated-waveguide']]]);
    assert.equal(doc.models[0].session.input.model.modeCount, 4); assert.equal(doc.models[0].session.version, 9); assert.equal(doc.models[1].session.version, 8);
    // V-P11: Save again downloads under the remembered name with no name dialog. Round 25 (A2,
    // pre-registered P2): it asks first, [Download again] [Save As…] [Cancel] by role and name
    if (tag === 'wide') {
      before = await listDownloads(); await page.press('button', 'File'); await page.press('menuitem', 'Save');
      await page.until("document.getElementById('download-again')?.open", 'A2 Save asks');
      const asked = await page.eval("({description:document.getElementById('download-again-description').textContent,buttons:[...document.querySelectorAll('#download-again button')].map(b=>b.textContent)})");
      stage('A2 Save again asks', asked);
      assert.deepEqual(asked, {description: 'Download heater-study.json again? This browser cannot replace the earlier file and may name the new one heater-study (1).json.', buttons: ['Download again', 'Save As…', 'Cancel']});
      await page.press('button', 'Cancel'); await sleep(800);
      assert.deepEqual(await listDownloads(), before, 'A2 Cancel downloads nothing'); assert.equal(await status(), 'Save cancelled; nothing was written.');
      await page.press('button', 'File'); await page.press('menuitem', 'Save'); await page.until("document.getElementById('download-again')?.open", 'A2 Save asks again');
      await page.press('button', 'Download again');
      for (let i = 0; i < 5; i++) { assert.equal(await page.eval("!!document.getElementById('save-name-dialog').open"), false, 'Save: no name dialog'); await sleep(100); }
      const again = await newDownload(before), againMessage = await status();
      stage('V-P11 Save again', {again, message: againMessage, title: await title()});
      assert.match(again, /^heater-study(?: \(\d\))?\.json$/);
      assert.equal(againMessage, "Downloaded heater-study.json again: Optical waveguide (2 runs, the comparison) and Heated silicon waveguide (1 run, the without-heater result). A download cannot replace the earlier file, so your browser may add a number such as “ (1)” to its name.");
      assert.equal(withoutTime(await readFile(join(downloads, again), 'utf8')), withoutTime(text), 'the same project but for its save time');
    }
    // V-P7: the server restarted, a new browser with a new profile, then File › Open
    await stopBrowser(page); await stopProcess(server); server = await startServer('server-' + tag + '-restarted');
    page = await startBrowser(); await size(width, height, mobile);
    await page.call('Page.navigate', {url: base + '/workspace'});
    await page.until("/^Connected/.test(document.getElementById('connection-status').textContent)&&!!document.querySelector('[data-template=optical]')", 'fresh start page ' + tag);
    const posts = page.events.length;
    await openFile(path);
    await page.until("/^Opened project Heater study \\(heater-study\\.json\\)/.test(document.getElementById('file-status').textContent)", 'project opened ' + tag, 60000);
    const opened = {message: await status(), title: await title(), footer: await footer()};
    assert.equal(opened.message, 'Opened project Heater study (heater-study.json): Optical waveguide (2 runs, the comparison) and Heated silicon waveguide (1 run, the without-heater result). Results were read from the file, not recomputed; nothing was run. Optical waveguide: current inputs are Run 2\'s.');
    assert.equal(opened.title, 'Heater study · heater-study.json · opened');
    // round 18 (X8): the heated model is shown, with the other model in the project: its status bar speaks about it in the project
    assert.equal(opened.footer, 'Heated silicon waveguide · in project heater-study.json · opened');
    await noOverflow(tag + ' opened');
    if (tag === 'wide') {
      // V-P1 (a): the opened project saved again at once differs from the first save only in its
      // save time and, in the workspace model, each optical run's origin ("local" → "imported", as
      // a session file opened and saved again has since version 9) with that run's digest, and so
      // the model's size and check value
      const save = async () => { const before = await listDownloads(); await page.press('button', 'File'); await page.press('menuitem', 'Save');
        const name = await newDownload(before); return {name, text: await readFile(join(downloads, name), 'utf8')}; };
      const second = await save();
      // the JSON paths whose values differ (keys and array lengths included), listed and compared
      const differing = (x, y, path = '') => {
        if (Object.is(x, y)) return [];
        if (x && y && typeof x === 'object' && typeof y === 'object' && Array.isArray(x) === Array.isArray(y)) {
          const keys = Array.isArray(x) ? (x.length === y.length ? [...x.keys()] : null) : [...new Set([...Object.keys(x), ...Object.keys(y)])];
          if (keys) return keys.flatMap(k => differing(x[k], y[k], Array.isArray(x) ? `${path}[${k}]` : `${path}.${k}`));
        }
        return [path];
      };
      const origins = t => JSON.parse(t).models.find(m => m.kind === 'workspace').session.runs.map(r => r.origin);
      await writeFile(join(out, 'v-p1-first.json'), text); await writeFile(join(out, 'v-p1-second.json'), second.text);
      const paths = differing(JSON.parse(text), JSON.parse(second.text)), w = JSON.parse(text).models.findIndex(m => m.kind === 'workspace');
      const runCount = JSON.parse(text).models[w].session.runs.length;
      const expected = ['.savedAt', `.models[${w}].bytes`, `.models[${w}].digest`, ...Array.from({length: runCount}, (_, i) => [`.models[${w}].session.runs[${i}].origin`, `.models[${w}].session.runs[${i}].digest`]).flat()];
      stage('V-P1 (a) differing paths', {paths, bytes: [JSON.parse(text).models[w].bytes, JSON.parse(second.text).models[w].bytes]});
      assert.deepEqual([...paths].sort(), [...expected].sort(), 'V-P1 (a): save, open, save differ only in savedAt and, in the workspace entry, each run\'s origin and digest and the entry\'s bytes and digest');
      assert.deepEqual([origins(text), origins(second.text)], [['local', 'local'], ['imported', 'imported']]);
      assert.equal(JSON.stringify(JSON.parse(second.text).models[1]), JSON.stringify(JSON.parse(text).models[1]), 'the multiphysics model unchanged');
      // V-P1 (b): opened and saved again, byte-identical but for the save time
      await openFile(join(downloads, second.name));
      await page.until("/^Opened project Heater study/.test(document.getElementById('file-status').textContent)", 'V-P1 second open');
      const third = await save(); await writeFile(join(out, 'v-p1-third.json'), third.text);
      stage('V-P1 save, open, save', {first: Buffer.byteLength(text), second: Buffer.byteLength(second.text), third: Buffer.byteLength(third.text), origins: [origins(text), origins(second.text)]});
      assert.equal(withoutTime(third.text), withoutTime(second.text), 'V-P1 (b): byte-identical but for savedAt');
      assert.notEqual(JSON.parse(third.text).savedAt, JSON.parse(second.text).savedAt);
    }
    // the heated model is shown (active in the file): its values and the checksum words
    await page.press('tab', 'Results'); await page.until("!!document.querySelector('[data-neff-shift=\"1\"]')", 'heated results after the open ' + tag);
    const heatedBack = await heatedValues();
    const heatedWords = await page.eval('document.getElementById("canvas").innerText');
    assert.deepEqual(heatedBack, heated, 'the heated values read back as the same strings');
    assert.ok(heatedWords.includes("Loaded from file, not recomputed. Results match the file's checksum."), 'the heated results are marked as read from the file');
    // the optical model of the project: its card reads "In this project · 2 runs"
    await page.press('tab', 'Library'); await page.until("!!document.querySelector('[data-template=optical] .card-project')", 'optical card in the project ' + tag);
    assert.equal(await page.text('[data-template=optical] .card-project'), 'In this project · 2 runs');
    assert.equal(await page.text('#view-detail'), await title(), 'the Library is headed by the project line');
    assert.match(await title(), tag === 'wide' ? /^Heater study · heater-study\.json · downloaded / : /^Heater study · heater-study\.json · opened$/); await noOverflow(tag + ' Library after the open');
    await page.press('button', 'Optical waveguide', 'start'); await page.press('tab', 'Results');
    await page.until("document.querySelectorAll('.run-item').length===2", 'two optical runs back ' + tag);
    await showRun(1); const run1Back = await opticalValues(); await showRun(2); const run2Back = await opticalValues();
    assert.deepEqual(run1Back, run1); assert.deepEqual(run2Back, run2);
    const later = page.events.slice(posts).filter(e => e.method === 'Network.requestWillBeSent' && e.params.request.method === 'POST').map(e => new URL(e.params.request.url).pathname);
    stage(`V-P7 ${tag} reopened`, {opened, heated: heatedBack, run1: run1Back, run2: run2Back, posts: later});
    assert.ok(later.every(p => p === '/api/multiphysics/validate'), 'no run starts after the open: ' + JSON.stringify(later));
    assert.equal(await page.eval("document.getElementById('job-message').textContent"), '');
    values[tag] = {run1, run2, heated};
  }
  stage('V-P13 values', values);
  assert.deepEqual(values.phone, values.wide, 'the same values at both sizes');

  // V-P3: three damaged files refused by name; the tab unchanged (the runs, the inputs, Undo, the title)
  const saved = join(downloads, 'heater-study.json'), goodText = await readFile(saved, 'utf8'), good = JSON.parse(goodText);
  const snapshot = () => page.eval("({runs:[...document.querySelectorAll('.run-item')].map(b=>b.textContent),width:document.getElementById('shape-w')?.value??null,undo:document.getElementById('undo-edit').disabled,redo:document.getElementById('redo-edit').disabled,title:document.getElementById('project').textContent,footer:document.getElementById('autosave-status').textContent})");
  // each damage made on the text (the first occurrence of a literal, so every other byte, -0.0
  // included, is as written)
  const once = (t, from, to) => { const i = t.indexOf(from); assert.ok(i >= 0, from); return t.slice(0, i) + to + t.slice(i + from.length); };
  const damaged = [
    ['value', t => { const [stamp, year] = t.match(/"completedAt":"(\d{4})/); return once(t, stamp, `"completedAt":"${Number(year) + 1}`); }, 'Project not opened: Optical waveguide changed after it was saved (its check value does not match). The current project is unchanged.'],
    ['duplicate id', t => once(t, '"id":"m2"', '"id":"m1"'), 'Project not opened: Two models have the same id m1. The current project is unchanged.'],
    ['unknown key', t => once(t, '{"format":', '{"comparisons":[],"format":'), 'Project not opened: Unknown key "comparisons" in the project file. The current project is unchanged.']];
  await page.press('tab', 'Results'); await page.until("document.querySelectorAll('.run-item').length===2", 'runs before V-P3');
  for (const [name, change, expected] of damaged) {
    const before = await snapshot();
    const file = join(out, 'damaged-' + name.replace(/ /g, '-') + '.json'); await writeFile(file, change(goodText), 'utf8');
    await page.eval("document.getElementById('file-status').textContent=''");
    await openFile(file); await page.until("/^Project not opened: /.test(document.getElementById('file-status').textContent)", 'refusal ' + name);
    const message = await status(), after = await snapshot();
    stage('V-P3 ' + name, {message});
    assert.equal(message, expected); assert.deepEqual(after, before, name + ': the tab unchanged');
  }
  // a project file newer than this Studio
  { const file = join(out, 'project-v4.json'); await writeFile(file, once(goodText, '"version":1,', '"version":4,'), 'utf8');
    await page.eval("document.getElementById('file-status').textContent=''"); await openFile(file); await page.until("/^Project not opened: /.test(document.getElementById('file-status').textContent)", 'newer version');
    assert.equal(await status(), 'Project not opened: This project file is version 4, newer than this Studio reads (version 3). Open it in a newer Studio. The current project is unchanged.'); }

  // V-P10: the save picker, stubbed at window.showSaveFilePicker with navigator.webdriver false
  await page.eval("Object.defineProperty(navigator,'webdriver',{get:()=>false,configurable:true})");
  await page.eval(`(()=>{window.__picker={calls:[],files:{'study.json':'OLD CONTENT'},writes:0,aborts:0,mode:'ok',failWrite:false};
    window.showSaveFilePicker=async options=>{const p=window.__picker;p.calls.push({suggestedName:options.suggestedName,types:options.types,id:options.id,startIn:options.startIn?'handle:'+options.startIn.name:null});
      if(p.mode==='abort')throw new DOMException('The user aborted a request.','AbortError');
      const name='study.json';return {kind:'file',name,createWritable:async()=>{let buffer='';return {write:async t=>{if(p.failWrite)throw new DOMException('Disk full','QuotaExceededError');buffer+=t;},close:async()=>{p.files[name]=buffer;p.writes++;},abort:async()=>{p.aborts++;}};}};};})()`);
  const picker = () => page.eval("JSON.parse(JSON.stringify({calls:window.__picker.calls,writes:window.__picker.writes,aborts:window.__picker.aborts,content:window.__picker.files['study.json']}))");
  let before = await listDownloads();
  await page.press('button', 'File'); await page.press('menuitem', 'Save As…');
  await page.until("/^Saved Heater study to study\\.json: /.test(document.getElementById('file-status').textContent)", 'V-P10 Save As');
  let p = await picker();
  assert.equal(p.calls.length, 1); assert.equal(p.writes, 1);
  assert.deepEqual(p.calls[0], {suggestedName: 'heater-study.json', types: [{description: 'OpenPhysics project file (JSON)', accept: {'application/json': ['.json']}}], id: 'openphysics-project', startIn: null});
  // the same models (the view and the model shown differ from the first save's)
  assert.deepEqual(JSON.parse(p.content).models.map(m => [m.id, m.kind, m.title]), good.models.map(m => [m.id, m.kind, m.title]), 'the picker file is the project file');
  assert.equal(await status(), 'Saved Heater study to study.json: Optical waveguide (2 runs, the comparison) and Heated silicon waveguide (1 run, the without-heater result).');
  assert.match(await title(), /^Heater study · study\.json · saved \d{1,2}:\d\d(?: [AP]M)?$/); assert.equal(await page.eval("document.getElementById('project').hasAttribute('title')"), false);
  assert.deepEqual(await listDownloads(), before, 'a picker save downloads nothing');
  await page.eval("document.getElementById('file-status').textContent=''");
  await page.press('button', 'File'); await page.press('menuitem', 'Save');
  await page.until("/^Saved Heater study to study\\.json/.test(document.getElementById('file-status').textContent)", 'V-P10 Save');
  p = await picker(); assert.equal(p.calls.length, 1, 'Save asks nothing'); assert.equal(p.writes, 2);
  await page.eval("window.__picker.mode='abort'"); await page.press('button', 'File'); await page.press('menuitem', 'Save As…'); await sleep(500);
  p = await picker(); assert.equal(await status(), 'Save As cancelled; nothing was written.'); assert.equal(p.writes, 2); assert.equal(p.calls[1].startIn, 'handle:study.json');
  await page.eval("window.__picker.mode='ok';window.__picker.files['study.json']='OLD CONTENT';window.__picker.failWrite=true");
  await page.press('button', 'File'); await page.press('menuitem', 'Save'); await sleep(500);
  p = await picker(); stage('V-P10 picker', {calls: p.calls.length, writes: p.writes, aborts: p.aborts, message: await status()});
  assert.equal(await status(), 'Project not saved: study.json could not be written (Disk full); the file is unchanged.');
  assert.equal(p.content, 'OLD CONTENT'); assert.equal(p.aborts, 1); assert.equal(p.writes, 2);
  assert.deepEqual(await listDownloads(), before, 'nothing downloaded on the picker path');
  await stopBrowser(page);

  // Round 16 (pre-registered), at 1440 × 900 in a new profile: Library › Open returns to a model's
  // page and run (S9); a pair of two named runs stays on Compare when a third run comes, and the
  // project file keeps it (S3); a project save relinks the record of the model not shown (S5); a
  // restore of a record that matched its project file names that file again (S4)
  {
    page = await startBrowser(); await size(1440, 900, false);
    await page.call('Page.navigate', {url: base + '/workspace'});
    await page.until("/^Connected/.test(document.getElementById('connection-status').textContent)&&!!document.querySelector('[data-template=optical]')", 'R16 start page');
    // a model's browser recovery record is written 0.7 s after a change: each model shown waits for it
    const recorded = async label => { await page.until("/^Browser recovery updated/.test(document.getElementById('notebook-recovery-detail').textContent)", label, 20000); await sleep(500); };
    await page.eval("document.getElementById('notebook-recovery-detail').textContent=''");
    await openFile(saved); await page.until("/^Opened project Heater study/.test(document.getElementById('file-status').textContent)", 'R16 open', 60000);
    await recorded('R16 heated record');
    const shownPage = () => page.eval("document.querySelector('nav [data-page][aria-selected=true]')?.dataset.page??null");
    const pressedRun = () => page.eval("document.querySelector('.run-item[aria-pressed=true]')?.textContent??null");
    // the heated model is shown (active in the file): to its Results; then the optical model's Run 1 in Results
    await page.press('tab', 'Results'); await page.until("!!document.querySelector('[data-neff-shift=\"1\"]')", 'R16 heated results');
    await page.press('tab', 'Library'); await page.until("!!document.querySelector('[data-template=optical]')", 'R16 Library');
    await page.eval("document.getElementById('notebook-recovery-detail').textContent=''");
    await page.press('button', 'Optical waveguide', 'start'); await page.until("document.querySelectorAll('.run-item').length===2", 'R16 optical runs');
    await recorded('R16 optical record');
    await page.press('tab', 'Results'); await showRun(1);
    // S9: Library › Heated silicon waveguide lands on its Results; Library › Optical waveguide on Results with Run 1
    await page.press('tab', 'Library'); await page.until("!!document.querySelector('[data-template=heated-waveguide]')", 'R16 Library 2');
    await page.eval("document.getElementById('notebook-recovery-detail').textContent=''");
    await page.press('button', 'Heated silicon waveguide', 'start'); await page.until("!!document.querySelector('[data-neff-shift=\"1\"]')", 'R16 heated back on Results');
    await recorded('R16 heated record again');
    const heatedBack = await shownPage();
    await page.press('tab', 'Library'); await page.until("!!document.querySelector('[data-template=optical]')", 'R16 Library 3');
    await page.press('button', 'Optical waveguide', 'start'); await page.until("!!document.getElementById('modes-table')", 'R16 optical back on Results');
    const opticalBack = {page: await shownPage(), run: await pressedRun()};
    stage('R16 S9 return', {heated: heatedBack, optical: opticalBack});
    assert.equal(heatedBack, 'Results'); assert.equal(opticalBack.page, 'Results'); assert.ok(opticalBack.run.includes('Run 1 · '), opticalBack.run);
    // S3: Run 1 named Design A, Run 2 Design B; a third run keeps them on Compare
    await page.fill('textbox', 'Run name', 'Design A'); await showRun(2); await page.fill('textbox', 'Run name', 'Design B');
    await page.press('tab', 'Model'); await page.press('treeitem', 'Geometry'); await page.until("!!document.getElementById('shape-w')", 'R16 geometry');
    await page.fill('spinbutton', 'Width [nm]', 650); await runOptical('R16 run 3');
    await page.press('tab', 'Compare'); await page.until("!!document.getElementById('compare-a')", 'R16 Compare');
    const pair = () => page.eval("['compare-a','compare-b'].map(id=>document.getElementById(id).selectedOptions[0].textContent)");
    const kept = {pair: await pair(), newer: await page.eval("document.getElementById('compare-newer')?.textContent??null")};
    stage('R16 S3 kept pair', kept);
    assert.ok(kept.pair[0].startsWith('Run 1 · Design A · ') && kept.pair[1].startsWith('Run 2 · Design B · '), JSON.stringify(kept.pair));
    // round 24 (B4): a named pair, not picked by hand, is offered the two newest (it read "Compare Run 3 with B")
    assert.equal(kept.newer, 'Run 3 is newer than this pair · Compare the two newest: Run 2 and Run 3');
    await noOverflow('R16 Compare with the newer line');
    // S5 and S6: Save As design-ab.json with the optical model shown; the name set in the file
    // (Heater study, not the file's stem) stays
    await page.eval("document.getElementById('notebook-recovery-detail').textContent=''");
    let before = await listDownloads();
    await page.press('button', 'File'); await page.press('menuitem', 'Save As…'); await page.until("document.getElementById('save-name-dialog').open", 'R16 Save As');
    await page.fill('textbox', 'File name', 'design-ab'); await page.press('button', 'Download');
    const abName = await newDownload(before), ab = JSON.parse(await readFile(join(downloads, abName), 'utf8'));
    assert.equal(abName, 'design-ab.json'); assert.equal(ab.name, 'Heater study');
    assert.match(await title(), /^Heater study · design-ab\.json · downloaded /);
    const abSession = ab.models.find(m => m.kind === 'workspace').session, jobs = abSession.runs.map(r => r.job);
    assert.deepEqual(abSession.comparison, [jobs[0], jobs[1]], 'the project file keeps the pair Design A, Design B');
    await page.until("/^Browser recovery updated/.test(document.getElementById('notebook-recovery-detail').textContent)", 'R16 recovery updated', 20000); await sleep(1500);
    // S5: after a reload the heated card names the newest project file, although the heated model was not shown when it was saved
    await reload(page);
    // after rounds 26–30: the project file holds both models, so the box offers them as one piece of
    // work (pair: one button) with its detail line; each card only says it has a kept record
    try { await page.until("!!document.getElementById('resume-newest')&&document.querySelectorAll('.card-kept').length===2", 'R16 restore offer', 30000); }
    catch (error) { stage('R16 restore offer missing', {buttons: await page.eval("[...document.querySelectorAll('button')].map(b=>(b.id||'')+': '+b.textContent.slice(0,120))"), page: await page.eval("document.querySelector('nav [data-page][aria-selected=true]')?.dataset.page??null")}); throw error; }
    const r16 = await libraryRestore(page);
    stage('R16 S5 restore offer', r16);
    // S5 and round 18 (X7): the offer names the newest project file and both models of the project
    assert.equal(r16.newest.pair, 'true', JSON.stringify(r16.newest));
    assert.match(r16.newest.text, /^Restore newest from this browser: (?:Optical waveguide \(\d+ runs?\) and Heated silicon waveguide|Heated silicon waveguide \(\d+ runs?\) and Optical waveguide) \(\d+ runs?\)$/);
    assert.match(r16.newest.detail, /^Kept in this browser .+ · same as design-ab\.json, saved .+$/);
    assertLibraryRestore(r16, {visible: 1, cards: Object.fromEntries(Object.entries(r16.cardLines).map(([k, v]) => [k, Number(v.match(/· (\d+) runs? ·/)[1])]))}, 'R16');
    assert.deepEqual(Object.keys(r16.cardLines).sort(), ['heated-waveguide', 'optical']);
    // S4: restore the project's models; the header names the project file and Save suggests it
    await page.click('#resume-newest');
    for (let i = 0; i < 2; i++) { await sleep(800); if (await page.eval("!!document.getElementById('load-confirm')?.open")) await page.eval("document.getElementById('confirm-load').click()"); }
    if (await page.eval("!!document.getElementById('load-confirm')?.open")) await page.eval("document.getElementById('confirm-load').click()");
    // the pair restore names both models (Z2)
    await page.until("/^Restored (?:Optical waveguide|Heated silicon waveguide) \\(\\d+ runs?\\) and (?:Optical waveguide|Heated silicon waveguide) \\(\\d+ runs?\\) from this browser, not recomputed\\./.test(document.getElementById('file-status').textContent)", 'R16 restored', 60000);
    const restoredTitle = await title();
    await page.press('button', 'File'); await page.press('menuitem', 'Save As…'); await page.until("document.getElementById('save-name-dialog').open", 'R16 Save As after restore');
    const prefill = await page.eval("document.getElementById('save-name-input').value"); await page.press('button', 'Cancel');
    stage('R16 S4 restore', {title: restoredTitle, prefill});
    assert.match(restoredTitle, /^Heater study · design-ab\.json · saved \d{1,2}:\d\d(?: [AP]M)?$/); assert.equal(prefill, 'design-ab.json');
    // S3: the project file opened again shows that pair
    await openFile(join(downloads, abName)); await sleep(500); if (await page.eval("document.getElementById('leave-confirm').open")) await page.eval("document.getElementById('leave-go').click()");
    await page.until("/^Opened project Heater study \\(design-ab\\.json\\)/.test(document.getElementById('file-status').textContent)", 'R16 reopen', 60000);
    // round 33 (M1): the open names the run whose inputs are current (650 × 300 nm, Modes to find 4: Run 3)
    assert.ok((await status()).endsWith(" nothing was run. Optical waveguide: current inputs are Run 3's."), await status());
    await page.press('tab', 'Library'); await page.press('button', 'Optical waveguide', 'start'); await page.press('tab', 'Compare'); await page.until("!!document.getElementById('compare-a')", 'R16 Compare reopened');
    const reopened = await pair(); stage('R16 S3 reopened', {pair: reopened});
    assert.ok(reopened[0].startsWith('Run 1 · Design A · ') && reopened[1].startsWith('Run 2 · Design B · '), JSON.stringify(reopened));
    // round 17 (U7, pre-registered): the optical model left on Compare comes back on Results with the
    // run last viewed, and each model switched to starts at the top of its page
    const viewed = await page.eval("document.querySelector('.compare-selection')?document.getElementById('compare-b').selectedOptions[0].textContent.split(' · ').slice(0,2).join(' · '):null");
    await page.eval("document.getElementById('canvas').scrollTop=400");
    await page.press('tab', 'Library'); await page.press('button', 'Heated silicon waveguide', 'start'); await page.until("!!document.querySelector('[data-neff-shift=\"1\"]')", 'R17 heated on Results');
    const heated = {page: await shownPage(), top: await page.eval("document.getElementById('canvas').scrollTop")};
    await page.eval("document.getElementById('canvas').scrollTop=400");
    await page.press('tab', 'Library'); await page.press('button', 'Optical waveguide', 'start'); await page.until("!!document.getElementById('modes-table')", 'R17 optical back on Results');
    const optical = {page: await shownPage(), run: await pressedRun(), top: await page.eval("document.getElementById('canvas').scrollTop")};
    stage('R17 U7 Library › Open', {viewed, heated, optical});
    assert.equal(heated.page, 'Results'); assert.equal(heated.top, 0);
    assert.equal(optical.page, 'Results'); assert.equal(optical.top, 0); assert.ok(optical.run && optical.run.replace('Pinned · ', '').startsWith('Run '), optical.run);
    // round 25 (A3, pre-registered P3): the named pair read from the file is kept because it is
    // named, not as picked by hand, so after one new run Compare offers the two newest (it read
    // "Compare Run 4 with B")
    await page.press('tab', 'Model'); await page.press('treeitem', 'Geometry'); await page.until("!!document.getElementById('shape-w')", 'R25 geometry');
    await page.fill('spinbutton', 'Width [nm]', 600); await runOptical('R25 run 4');
    await page.press('tab', 'Compare'); await page.until("!!document.getElementById('compare-a')", 'R25 Compare');
    const offered = {pair: await pair(), newer: await page.eval("document.getElementById('compare-newer')?.textContent??null")};
    stage('R25 A3 newest pair offered after Open', offered);
    assert.ok(offered.pair[0].startsWith('Run 1 · Design A · ') && offered.pair[1].startsWith('Run 2 · Design B · '), JSON.stringify(offered.pair));
    assert.equal(offered.newer, 'Run 4 is newer than this pair · Compare the two newest: Run 3 and Run 4');
    await stopBrowser(page);
  }

  // Round 17 (U8, pre-registered), a new profile at 1440 × 900: a project file saved by download with
  // the optical model alone; after the heated model joins, Save asks (Save As, prefilled, saying why);
  // Cancel writes nothing; saved under that name, the next Save downloads (round 25, A2: after Download again)
  {
    page = await startBrowser(); await size(1440, 900, false);
    await page.call('Page.navigate', {url: base + '/workspace'});
    await page.until("/^Connected/.test(document.getElementById('connection-status').textContent)&&!!document.querySelector('[data-template=optical]')", 'R17 start page');
    await page.click('[data-template=optical]'); await page.until("!!document.getElementById('shape-w')", 'R17 optical model');
    let before = await listDownloads();
    await page.press('button', 'File'); await page.press('menuitem', 'Save As…'); await page.until("document.getElementById('save-name-dialog').open", 'R17 Save As');
    // round 18 (X5): the dialog names what the file will hold, also when the model list did not change
    const holds1 = await page.eval("document.getElementById('save-name-contents').hidden?null:document.getElementById('save-name-contents').textContent");
    assert.equal(holds1, 'The file will hold Optical waveguide (no runs).');
    await page.fill('textbox', 'File name', 'u8-optical'); await page.press('button', 'Download');
    assert.equal(await newDownload(before), 'u8-optical.json');
    await page.press('tab', 'Library'); await page.press('button', 'Heated silicon waveguide', 'start'); await page.until("!document.querySelector('[data-template=optical]')", 'R17 heated added');
    // round 18 (X8): the heated model's status bar speaks about the model within the project, as the header does
    const joined = {title: await title(), footer: await footer()}; stage('R18 X8 joined', joined);
    assert.ok(joined.title.includes(' · u8-optical.json · changed since downloaded '), joined.title);
    assert.ok(joined.footer.startsWith('Heated silicon waveguide · in project u8-optical.json · not saved since it joined · '), joined.footer);
    before = await listDownloads();
    await page.press('button', 'File'); await page.press('menuitem', 'Save'); await page.until("document.getElementById('save-name-dialog').open", 'R17 Save asks');
    const asked = await page.eval("({title:document.getElementById('save-name-title').textContent,prefill:document.getElementById('save-name-input').value,why:document.getElementById('save-name-unavailable').hidden?null:document.getElementById('save-name-unavailable').textContent})");
    assert.equal(await page.eval("document.getElementById('save-name-contents').textContent"), 'The file will hold Optical waveguide (no runs) and Heated silicon waveguide (no runs).');
    await page.press('button', 'Cancel'); await sleep(500);
    const cancelled = {downloads: await listDownloads(), status: await status()};
    stage('R17 U8 Save asks', {asked, cancelled: cancelled.status});
    assert.deepEqual(asked, {title: 'Save As', prefill: 'u8-optical.json', why: 'This project now holds Optical waveguide and Heated silicon waveguide; u8-optical.json holds Optical waveguide. Save under this name or another.'});
    assert.deepEqual(cancelled.downloads, before, 'Cancel downloads nothing'); assert.equal(cancelled.status, 'Save As cancelled; nothing was written.');
    await page.press('button', 'File'); await page.press('menuitem', 'Save'); await page.until("document.getElementById('save-name-dialog').open", 'R17 Save asks again');
    await page.press('button', 'Download'); const both = await newDownload(before);
    before = await listDownloads();
    await page.press('button', 'File'); await page.press('menuitem', 'Save'); await page.until("document.getElementById('download-again')?.open", 'A2 R17 Save asks');
    await page.press('button', 'Download again'); const again = await newDownload(before);
    const dialogAgain = await page.eval("document.getElementById('save-name-dialog').open");
    stage('R17 U8 saved with both models', {both, again, dialogAgain});
    // round 18 (X8): saved with both models, the status bar says so in the header's words
    const savedBoth = {title: await title(), footer: await footer()}; stage('R18 X8 saved', savedBoth);
    // round 26 (C3): after Download again, in the header's words
    assert.ok(/^Heated silicon waveguide · in project u8-optical\.json · downloaded again \d{1,2}:\d\d(?: [AP]M)? \(your browser may have named it u8-optical \(1\)\.json\)$/.test(savedBoth.footer), savedBoth.footer);
    assert.ok(savedBoth.title.includes(' · u8-optical.json · downloaded '), savedBoth.title);
    // round 18 (X10): on the Library, both models of the project read Return to model
    await page.press('tab', 'Library'); await page.until("!!document.querySelector('[data-template=optical] .card-action')", 'R18 Library');
    const actions = await page.eval("Object.fromEntries([...document.querySelectorAll('.cards [data-template]')].map(b=>[b.dataset.template,b.querySelector('.card-action').textContent]))");
    stage('R18 X10 cards', actions);
    // every card of the registry (start_cards.mjs), the two of the project returning to their model
    assert.deepEqual(actions, perCard(id => ({optical: 'Return to Optical waveguide', 'heated-waveguide': 'Return to Heated silicon waveguide'})[id] || 'Open model'));
    // a download cannot replace the earlier file: a browser may add " (1)" (headless Chromium here writes the name again)
    assert.equal(dialogAgain, false); assert.ok(both.startsWith('u8-optical') && again.startsWith('u8-optical'), JSON.stringify({both, again}));
    const file = JSON.parse(await readFile(join(downloads, both), 'utf8')); assert.deepEqual(file.models.map(m => m.kind).sort(), ['multiphysics', 'workspace']);
    await noOverflow('R17 U8');
    await stopBrowser(page);
  }

  // After rounds 26–30 (pre-registered, draft §5): two pieces of work. In a new profile an optical run
  // and a heated run, neither saved to a file, then a reload: the box has two buttons, the newest
  // (the heated record) and the other model's (optical) with "Older · kept in this browser …"; each
  // card says it keeps its record; the second button restores the optical model alone.
  {
    page = await startBrowser(); await size(1440, 900, false);
    await page.call('Page.navigate', {url: base + '/workspace'});
    await page.until("/^Connected/.test(document.getElementById('connection-status').textContent)&&!!document.querySelector('[data-template=optical]')", 'two pieces start page');
    const recorded = async label => { await page.until("/^Browser recovery updated/.test(document.getElementById('notebook-recovery-detail').textContent)", label, 30000); await sleep(800); };
    const clearRecorded = () => page.eval("document.getElementById('notebook-recovery-detail').textContent=''");
    await page.press('button', 'Optical waveguide', 'start'); await page.until("!!document.getElementById('shape-w')", 'two pieces optical');
    await clearRecorded(); await runOptical('two pieces optical run'); await recorded('two pieces optical record');
    await page.press('tab', 'Library'); await page.until("!!document.querySelector('[data-template=heated-waveguide]')", 'two pieces Library');
    await page.press('button', 'Heated silicon waveguide', 'start');
    await page.until("!document.getElementById('run-multiphysics').disabled", 'two pieces heated Run', 60000);
    await clearRecorded(); await page.press('button', 'Run study');
    await page.until("/^[+−]0\\.\\d{8}$/.test(document.querySelector('[data-neff-shift=\"1\"]')?.textContent||'')", 'two pieces heated run', 240000);
    await page.until("!document.getElementById('run-multiphysics').disabled", 'two pieces heated run done', 60000);
    await recorded('two pieces heated record');
    await reload(page);
    await page.until("!!document.getElementById('resume-newest')&&!!document.getElementById('resume-other')", 'two pieces offers', 30000); await sleep(500);
    const two = await libraryRestore(page); stage('two pieces of work', two);
    assertLibraryRestore(two, {visible: 2, cards: {optical: 1, 'heated-waveguide': 1}}, 'two pieces');
    assert.equal(two.newest.text, 'Restore newest from this browser: Heated silicon waveguide · 1 run · Run 1');
    assert.match(two.newest.detail, /^Kept in this browser \d{1,2}:\d\d(?: [AP]M)? · not saved to a file$/);
    assert.equal(two.other.text, 'Restore from this browser: Optical waveguide · 1 run · Run 1');
    assert.match(two.other.detail, /^Older · kept in this browser \d{1,2}:\d\d(?: [AP]M)? · not saved to a file$/);
    assert.equal(two.other.describedBy, 'resume-other-detail');
    stage('two pieces first screen', await assertFirstScreen(page, size, 'two pieces', [1440, 900, false]));
    await page.eval("document.getElementById('file-status').textContent=''"); await page.click('#resume-other');
    if (await page.eval("!!document.getElementById('load-confirm')?.open")) await page.eval("document.getElementById('confirm-load').click()");
    await page.until("/^Recovered from this browser/.test(document.getElementById('file-status').textContent)", 'two pieces optical restored', 30000);
    await page.until("document.querySelectorAll('.run-item').length===1", 'two pieces optical run back');
    await page.press('tab', 'Library'); await page.until("!!document.querySelector('[data-template=optical] .card-action')", 'two pieces Library after');
    const afterTwo = await libraryRestore(page); stage('two pieces after the restore', afterTwo);
    // the tab holds optical runs: the box is hidden; the heated card still says it keeps its record
    assertLibraryRestore(afterTwo, {visible: 0, cards: {'heated-waveguide': 1}}, 'two pieces after'); assert.equal(afterTwo.box, null);
    await noOverflow('two pieces Library after');
    await stopBrowser(page);
  }

  // R19 Y3 (round 19, pre-registered): a browser restore keeps the project's name and file, or names
  // its source. Opened: the record holds the file it was opened from, not the project's name.
  {
    page = await startBrowser(); await size(1440, 900, false);
    await page.call('Page.navigate', {url: base + '/workspace'});
    await page.until("/^Connected/.test(document.getElementById('connection-status').textContent)&&!!document.querySelector('[data-template=optical]')", 'R19 start page');
    const recorded = async label => { await page.until("/^Browser recovery updated/.test(document.getElementById('notebook-recovery-detail').textContent)", label, 30000); await sleep(800); };
    const clearRecorded = () => page.eval("document.getElementById('notebook-recovery-detail').textContent=''");
    const restoreOptical = async label => {
      // after rounds 26–30 the optical record is the box's newest offer (only the optical model wrote a record)
      await reload(page); await page.until("!!document.getElementById('resume-newest')", label + ': restore offer', 30000);
      const library = await libraryRestore(page); stage(label + ' Library restore', library);
      assert.ok(library.newest.text.startsWith('Restore newest from this browser: Optical waveguide · '), library.newest.text); assert.equal(library.newest.pair, null);
      assertLibraryRestore(library, {visible: 1, cards: {optical: Number(library.newest.text.match(/· (\d+) runs? ·/)[1])}}, label);
      await page.eval("document.getElementById('file-status').textContent=''"); await page.click('#resume-newest');
      await page.until("/^Recovered from this browser/.test(document.getElementById('file-status').textContent)", label + ': restored', 30000);
      await page.press('tab', 'Library'); await page.until("!!document.querySelector('[data-template=optical]')", label + ': Library');
      return {title: await title(), footer: await footer(), message: await status(), detail: library.newest.detail};
    };
    await openFile(saved); await page.until("/^Opened project Heater study/.test(document.getElementById('file-status').textContent)", 'R19 open', 60000);
    await page.press('tab', 'Library'); await page.until("!!document.querySelector('[data-template=optical]')", 'R19 Library');
    await page.press('button', 'Optical waveguide', 'start'); await page.until("document.querySelectorAll('.run-item').length===2", 'R19 optical runs');
    await clearRecorded();
    await page.press('tab', 'Model'); await page.press('treeitem', 'Geometry'); await page.until("!!document.getElementById('shape-w')", 'R19 geometry');
    await page.fill('spinbutton', 'Width [nm]', 640); await runOptical('R19 run 3'); await recorded('R19 opened record');
    const opened = await restoreOptical('R19 opened');
    // Saved: Save As r19-saved.json, run again, restore: the name and file come back, changed since
    let before = await listDownloads();
    await page.press('button', 'File'); await page.press('menuitem', 'Save As…'); await page.until("document.getElementById('save-name-dialog').open", 'R19 Save As');
    await page.fill('textbox', 'File name', 'r19-saved'); await page.press('button', 'Download');
    const savedName = await newDownload(before); assert.equal(savedName, 'r19-saved.json');
    await clearRecorded();
    await page.press('tab', 'Model'); await page.press('treeitem', 'Geometry'); await page.until("!!document.getElementById('shape-w')", 'R19 geometry 2');
    await page.fill('spinbutton', 'Width [nm]', 660); await runOptical('R19 run after save'); await recorded('R19 saved record');
    const savedCase = await restoreOptical('R19 saved');
    stage('R19 Y3 restore names', {opened, saved: savedCase});
    // since session version 12 the record keeps the project's name (Heater study, from the file
    // opened), so the header names it; a record without a name still reads "recovered from a copy of"
    // round 23 (E5): the record no longer matched the file it was opened from (it read "not saved to a file")
    // after rounds 26–30 the detail line: changed since a file opened here (string 5), then since a file saved here (string 4)
    assert.match(opened.detail, /^Kept in this browser \d{1,2}:\d\d(?: [AP]M)? · newer than heater-study\.json as opened$/);
    assert.match(savedCase.detail, /^Kept in this browser \d{1,2}:\d\d(?: [AP]M)? · newer than r19-saved\.json, saved here \d{1,2}:\d\d(?: [AP]M)?$/);
    assert.match(opened.title, /^Heater study · recovered from this browser · changed since heater-study\.json, not saved · /);
    assert.equal(opened.footer, 'Recovered from this browser (opened from heater-study.json; changed since)');
    // the restored name Heater study is the user's (set with Rename), so Save As r19-saved.json keeps it
    assert.match(savedCase.title, /^Heater study · r19-saved\.json · changed since saved \d\d:\d\d(?: [AP]M)? · /);
    assert.match(savedCase.footer, /^Recovered from this browser \(last sent to a file: r19-saved\.json at \d\d:\d\d(?: [AP]M)?; changed since\)$/);
    await noOverflow('R19 Y3 Library');
    await stopBrowser(page);
  }

  // R20 (round 20, pre-registered): Z2 the newest offer of a project with both models restores both
  // in one click; Z4 the box and the card name one time for one record; Z3 the return cards name
  // their model. A new profile: heater-study.json opened, both models shown (each writes its record),
  // saved as r20-both.json (the record of the model not shown is linked to the file), then a reload.
  {
    page = await startBrowser(); await size(1440, 900, false);
    await page.call('Page.navigate', {url: base + '/workspace'});
    await page.until("/^Connected/.test(document.getElementById('connection-status').textContent)&&!!document.querySelector('[data-template=optical]')", 'R20 start page');
    const recorded = async label => { await page.until("/^Browser recovery updated/.test(document.getElementById('notebook-recovery-detail').textContent)", label, 30000); await sleep(800); };
    const clearRecorded = () => page.eval("document.getElementById('notebook-recovery-detail').textContent=''");
    const shownPage = () => page.eval("document.querySelector('nav [data-page][aria-selected=true]')?.dataset.page??null");
    await openFile(saved); await page.until("/^Opened project Heater study/.test(document.getElementById('file-status').textContent)", 'R20 open', 60000);
    await clearRecorded();
    await page.press('tab', 'Library'); await page.until("!!document.querySelector('[data-template=optical]')", 'R20 Library');
    await page.press('button', 'Heated silicon waveguide', 'start'); await page.until("!!document.querySelector('[data-neff-shift=\"1\"]')", 'R20 heated');
    await recorded('R20 heated record');
    // Z4 needs the heated record and the file save in different minutes: wait for the next minute
    await sleep(61000 - Date.now() % 60000);
    await page.press('tab', 'Library'); await page.until("!!document.querySelector('[data-template=optical]')", 'R20 Library 2');
    await page.press('button', 'Optical waveguide', 'start'); await page.until("document.querySelectorAll('.run-item').length===2", 'R20 optical runs');
    await recorded('R20 optical record');
    const before = await listDownloads();
    await page.press('button', 'File'); await page.press('menuitem', 'Save As…'); await page.until("document.getElementById('save-name-dialog').open", 'R20 Save As');
    await clearRecorded();
    await page.fill('textbox', 'File name', 'r20-both'); await page.press('button', 'Download');
    assert.equal(await newDownload(before), 'r20-both.json');
    await recorded('R20 records after the save'); await sleep(1500);
    await reload(page);
    await page.until("!!document.getElementById('resume-newest')&&document.querySelectorAll('.card-kept').length===2", 'R20 offers', 30000);
    const offers = await page.eval("({newest:document.getElementById('resume-newest').textContent,detail:document.getElementById('resume-newest-detail').textContent,pair:document.getElementById('resume-newest').dataset.resumePair??null,box:[...document.querySelectorAll('.resume-actions button')].map(b=>b.textContent)})");
    const library = await libraryRestore(page);
    stage('R20 Z2 Z4 offers', {offers, library});
    // after rounds 26–30 (state S2, both records the same as the file): the label names the pair, the
    // detail line the browser copy, the file and its save time (string 2)
    assert.equal(offers.newest, 'Restore newest from this browser: Optical waveguide (2 runs) and Heated silicon waveguide (1 run)');
    assert.match(offers.detail, /^Kept in this browser \d{1,2}:\d\d(?: [AP]M)? · same as r20-both\.json, saved \d{1,2}:\d\d(?: [AP]M)?$/);
    assert.equal(offers.pair, 'true');
    // round 21 (W4, pre-registered): while the newest offer restores the pair, the box does not list the
    // heated record again, neither as a second button nor as an earlier copy
    assert.equal(offers.box.find(t => t.includes('Heated silicon waveguide · ') && t !== offers.newest), undefined, JSON.stringify(offers.box));
    assertLibraryRestore(library, {visible: 1, cards: {optical: 2, 'heated-waveguide': 1}}, 'R20 S2');
    assert.equal(library.other, null);
    // Z4 is moot (a card names no time): the detail line names the file's save time, a minute after the
    // heated record was written, as "saved", and the browser copy's time as "Kept in this browser"
    stage('R20 Z4 times', {detail: offers.detail});
    stage('R20 accessible description', {description: await assertNewestDescription(page, 'R20')});
    stage('R20 first screen', await assertFirstScreen(page, size, 'R20 pair', [1440, 900, false]));
    await noOverflow('R20 offers');
    await page.eval("document.getElementById('file-status').textContent=''");
    // the server's model check answers after 5 s, as on a slow machine: longer than the first
    // restored model's automatic recovery save (0.7 s), which then writes during the second restore
    await page.call('Fetch.enable', {patterns: [{urlPattern: '*/api/multiphysics/validate*'}]});
    page.onEvent = message => { if (message.method === 'Fetch.requestPaused') setTimeout(() => page.call('Fetch.continueRequest', {requestId: message.params.requestId}).catch(() => {}), 5000); };
    const confirmLoad = () => page.eval("(()=>{const d=document.getElementById('load-confirm');if(d?.open){document.getElementById('confirm-load').click();return true;}return false;})()");
    await page.click('#resume-newest');
    await sleep(800); await confirmLoad();
    // (12-24) File › Save while the server checks the second model: before, it wrote r20-both.json with the
    // optical model alone and said nothing of the other. Now a save waits for both and says so; a file
    // written holds both models, never the first alone
    await sleep(1700);
    const midBefore = await listDownloads();
    await page.press('button', 'File'); await page.press('menuitem', 'Save'); await sleep(400);
    if (await page.eval("!!document.getElementById('download-again')?.open")) await page.press('button', 'Download again');
    await sleep(1500);
    const midAfter = await listDownloads(), midNames = Object.keys(midAfter).filter(n => !(n in midBefore) || midAfter[n] !== midBefore[n]);
    const midStatus = await status();
    const midFiles = await Promise.all(midNames.map(async n => JSON.parse(await readFile(join(downloads, n), 'utf8'))));
    stage('R20 save during the pair restore', {status: midStatus, files: midFiles.map(d => d.models?.map(m => m.title))});
    for (const d of midFiles) assert.deepEqual(d.models.map(m => m.kind).sort(), ['multiphysics', 'workspace'], `R20: a save during the pair restore wrote ${JSON.stringify(d.models.map(m => m.title))}`);
    if (!midFiles.length) assert.match(midStatus, /^Project not saved: both models are still being restored from this browser; save once they are both back\. Nothing was written\.$/, 'R20: the save during the pair restore neither wrote nor said why');
    for (let i = 0; i < 40 && !(await page.eval("/^Restored Optical waveguide/.test(document.getElementById('file-status').textContent)")); i++) { await confirmLoad(); await sleep(500); }
    await page.until("/^Restored Optical waveguide \\(2 runs\\) and Heated silicon waveguide \\(1 run\\) from this browser/.test(document.getElementById('file-status').textContent)", 'R20 both restored', 60000);
    const restored = {message: await status(), title: await title(), page: await shownPage(), optical: await page.eval("document.querySelectorAll('.run-item').length")};
    await page.call('Fetch.disable'); page.onEvent = null;
    await page.press('tab', 'Library'); await page.until("!!document.querySelector('[data-template=optical] .card-action')", 'R20 Library after');
    const after = await page.eval("({actions:Object.fromEntries([...document.querySelectorAll('.cards [data-template]')].map(b=>[b.dataset.template,b.querySelector('.card-action').textContent])),offers:[...document.querySelectorAll('.resume-actions button,.card-resume button,.card-kept')].map(b=>b.textContent),names:[...document.querySelectorAll('.cards [data-template]')].map(b=>b.querySelector('.card-action').textContent)})");
    stage('R20 Z2 restored', {restored, after});
    assert.equal(restored.message, "Restored Optical waveguide (2 runs) and Heated silicon waveguide (1 run) from this browser, not recomputed. Optical waveguide: current inputs are Run 2's.");
    assert.match(restored.title, /^Heater study · r20-both\.json · saved \d{1,2}:\d\d(?: [AP]M)?$/);
    assert.equal(restored.page, 'Results'); assert.equal(restored.optical, 2);
    // Z3: both cards name their model; no restore offer is left. The optical model, shown, has study settings of its own
    // (its Run 2's), which its card would set back: the card says so
    assert.deepEqual(after.actions, perCard(id => ({optical: 'Open Optical waveguide with default study settings (2 runs kept)', 'heated-waveguide': 'Return to Heated silicon waveguide (1 run)'})[id] || 'Open model'));
    assert.deepEqual(after.offers, []);
    assert.equal(new Set(after.names.filter(n => /^(Return to |Open Optical waveguide )/.test(n))).size, 2);
    await noOverflow('R20 Library 1440');
    await size(390, 844, true); await sleep(400); await noOverflow('R20 Library 390');
    // round 20 follow-up (pre-registered): after the pair restore browser recovery keeps writing in
    // this one tab: the restores' own records, then an edit, are written with no "changed in another
    // tab", and after a reload the newest record holds that edit
    await size(1440, 900, false);
    const recoveryNow = () => page.eval("({title:document.getElementById('project').textContent,footer:document.getElementById('autosave-status').textContent,detail:document.getElementById('notebook-recovery-detail').textContent})");
    await sleep(3000); const settled = await recoveryNow();
    await page.eval("document.getElementById('notebook-recovery-detail').textContent=''");
    await page.press('tab', 'Model'); await page.press('treeitem', 'Optical modes'); await page.until("!!document.getElementById('mode-count-number')", 'R20 Optical modes');
    await page.fill('spinbutton', 'Modes to find', 3);
    await page.until("/^Browser recovery updated/.test(document.getElementById('notebook-recovery-detail').textContent)||/another tab/.test(document.getElementById('autosave-status').textContent+document.getElementById('project').textContent)", 'R20 edit recorded', 30000);
    await sleep(1500); const edited = await recoveryNow();
    stage('R20 pair restore keeps recovery', {settled, edited});
    for (const state of [settled, edited]) { assert.ok(!(state.title + state.footer).includes('another tab'), JSON.stringify(state)); }
    assert.match(edited.detail, /^Browser recovery updated /);
    // after rounds 26–30 the edited optical record is the newest offer (the pair): it restores the edit
    // the first #resume-newest the page shows after the reload is already the pair: the box waits
    // until the earlier records are read (before, a click in that window restored one model; macos-15,
    // run 45891974567). The observer records the button as a click could find it, after each task.
    const firstNewest = await page.call('Page.addScriptToEvaluateOnNewDocument', {source: "new MutationObserver(()=>{const b=document.getElementById('resume-newest');if(b&&!window.__firstNewest)window.__firstNewest={pair:b.dataset.resumePair??null,text:b.textContent};}).observe(document,{subtree:true,childList:true,attributes:true});"});
    await reload(page); await page.until("!!document.getElementById('resume-newest')", 'R20 offers after the edit', 30000);
    await page.call('Page.removeScriptToEvaluateOnNewDocument', {identifier: firstNewest.identifier});
    const firstSeen = await page.eval('window.__firstNewest ?? null'); stage('R20 first offer after the reload', firstSeen);
    assert.equal(firstSeen?.pair, 'true', `R20: the first newest offer is the pair ${JSON.stringify(firstSeen)}`);
    await page.click('#resume-newest');
    for (let i = 0; i < 2; i++) { await sleep(800); if (await page.eval("!!document.getElementById('load-confirm')?.open")) await page.eval("document.getElementById('confirm-load').click()"); }
    await page.until("/^Restored Optical waveguide \\(2 runs\\) and Heated silicon waveguide \\(1 run\\) from this browser/.test(document.getElementById('file-status').textContent)", 'R20 edited record restored', 60000);
    await page.press('tab', 'Model'); await page.press('treeitem', 'Optical modes'); await page.until("!!document.getElementById('mode-count-number')", 'R20 Optical modes again');
    const kept = await page.eval("document.getElementById('mode-count-number').value"); stage('R20 edit kept', {kept});
    assert.equal(kept, '3');
    // round 21 (W3, pre-registered): the run of Modes to find 4 says so in the run list and the Compare
    // pickers, before the geometry, so a picker cut at its end at 390 px still shows it
    // (the optical model restored by the stage above is shown)
    await page.press('tab', 'Results'); await page.until("document.querySelectorAll('.run-item').length===2", 'R21 optical runs');
    const w3items = await page.eval("[...document.querySelectorAll('.run-item')].map(b=>b.textContent)");
    await page.press('tab', 'Compare'); await page.until("!!document.getElementById('compare-a')", 'R21 Compare');
    const w3 = {items: w3items};
    for (const [width, height, mobile] of [[1440, 900, false], [390, 844, true]]) {
      await size(width, height, mobile); await sleep(400);
      w3[width] = await page.eval("[...document.querySelectorAll('#compare-a,#compare-b')].map(s=>{const t=s.selectedOptions[0].textContent,c=document.createElement('canvas').getContext('2d');c.font=getComputedStyle(s).font;const i=t.indexOf(' modes'),tags=i>0?t.slice(0,i+6):t;return {text:t,title:s.title,tagsWidth:Math.ceil(c.measureText(tags).width),room:s.clientWidth-28}})");
      await noOverflow('R21 W3 Compare ' + width);
    }
    stage('R21 W3 run labels', w3);
    assert.equal(w3items.filter(t => t.includes(' · closed · 4 modes · ')).length, 1, JSON.stringify(w3items));
    assert.equal(w3items.filter(t => t.includes(' · closed · ') && !t.includes(' modes · ')).length, 1, JSON.stringify(w3items));
    for (const width of [1440, 390]) for (const picker of w3[width]) {
      assert.equal(picker.title, picker.text);
      if (picker.text.includes(' · 4 modes · ')) assert.ok(picker.tagsWidth <= picker.room, `${width}: "${picker.text}" shows ${picker.room} px, its tags need ${picker.tagsWidth}`);
    }
    await size(1440, 900, false);
    await stopBrowser(page);
  }

  // Stable run numbers and the project name after recovery (pre-registered K4 and K5, the T17 and
  // T20 flows): heater-study.json opened, the project renamed both-models, five more optical runs
  // (seven in all, so Run 1 is dropped) and the project saved as both-models.json; the browser closed
  // and started again on its profile, File › Open: the run list, the drop line, "Pin Run N", the
  // Compare picker and "No need to run: Run N" read the same numbers, no numbering sentence is said,
  // and the next run is Run 8 (K4). Then the browser closed again and Restore newest from this browser
  // (both models): the same numbers for both models, and the header names the recovered project (K5).
  {
    page = await startBrowser(); const profile = browsers; await size(1440, 900, false);
    const recorded = async label => { await page.until("/^Browser recovery updated/.test(document.getElementById('notebook-recovery-detail').textContent)", label, 30000); await sleep(800); };
    const clearRecorded = () => page.eval("document.getElementById('notebook-recovery-detail').textContent=''");
    const runItems = () => page.eval("[...document.querySelectorAll('.run-item')].map(b=>b.textContent)");
    const startPage = async label => { await page.call('Page.navigate', {url: base + '/workspace'}); await page.until("/^Connected/.test(document.getElementById('connection-status').textContent)&&!!document.querySelector('[data-template=optical]')", label); };
    const width = async w => { await page.press('tab', 'Model'); await page.press('treeitem', 'Geometry'); await page.until("!!document.getElementById('shape-w')", 'geometry ' + w); await page.fill('spinbutton', 'Width [nm]', w); };
    // what names the optical runs by number: the run list, the drop line and its pin button (new
    // inputs, 640 nm), "No need to run: Run 5" (Run 5's inputs, 560 nm) and the Compare picker
    const numbersNow = async label => {
      await width(640); await sleep(300);
      const drop = await page.eval("({hidden:document.getElementById('run-drop').hidden,text:document.getElementById('run-drop-text').textContent,pin:document.getElementById('run-drop-pin').textContent})");
      await page.eval("document.getElementById('file-status').textContent=''");
      await width(560); await page.until("!!document.getElementById('match-offer')", label + ': No need to run');
      const need = await page.eval("({text:document.getElementById('match-offer').textContent,show:document.querySelector('#match-offer button').textContent})");
      await page.press('tab', 'Results'); await page.until("document.querySelectorAll('.run-item').length===20", label + ': 20 runs');
      const items = await runItems();
      await page.press('tab', 'Compare'); await page.until("!!document.getElementById('compare-a')", label + ': Compare');
      const compare = await page.eval("[...document.getElementById('compare-a').options].map(o=>o.textContent)");
      await noOverflow(label + ' 1440'); await size(390, 844, true); await sleep(400); await noOverflow(label + ' 390'); await size(1440, 900, false);
      // a run read from a file or recovered ends with its origin (· from file, · recovered): left out,
      // since the numbers and the runs are what is compared
      const plain = list => list.map(t => t.replace(/ · (?:from file|recovered)( · values only)?$/, '$1'));
      return {items: plain(items), drop, need, compare: plain(compare)};
    };
    const heatedItems = async label => {
      await page.press('tab', 'Library'); await page.until("!!document.querySelector('[data-template=optical]')", label + ': Library');
      await page.press('button', 'Heated silicon waveguide', 'start'); await page.until("/^Heated silicon waveguide shown/.test(document.getElementById('file-status').textContent)||!!document.querySelector('[data-mp-node]')", label + ': heated model');
      await sleep(400); await page.press('tab', 'Results'); await page.until("!!document.querySelector('[data-mp-node=\"results:runs\"]')", label + ': heated Results');
      await page.click('[data-mp-node="results:runs"]'); await page.until("!!document.querySelector('[data-mp-run]')", label + ': heated runs');
      return page.eval("[...document.querySelectorAll('[data-mp-run]')].map(b=>b.textContent)");
    };
    const toOptical = async label => {
      await page.press('tab', 'Library'); await page.until("!!document.querySelector('[data-template=optical]')", label + ': Library');
      await page.press('button', 'Optical waveguide', 'start'); await page.until("document.querySelectorAll('.run-item').length>0", label + ': optical runs');
    };
    await startPage('K4 start page');
    await openFile(saved); await page.until("/^Opened project Heater study/.test(document.getElementById('file-status').textContent)", 'K4 open heater-study', 60000);
    await page.press('tab', 'Library'); await page.until("!!document.getElementById('project-name-input')", 'K4 project name');
    await page.fill('textbox', 'Project name', 'both-models'); await page.press('button', 'Rename');
    // round 25: the name typed survives a Library re-render (a browser recovery update after Open),
    // which on macOS 15 landed between the typing and Rename and put "Heater study" back
    await page.until("document.getElementById('file-status').textContent==='Project renamed to “both-models”. File › Save writes the new name.'", 'K4 renamed');
    await toOptical('K4 optical');
    // the project's two runs and four more (Runs 1 to 6), the fourteen values-only runs (Runs 7 to 20),
    // then Run 21, which drops Run 1
    for (const w of [520, 540, 560, 580, 620]) { if (w === 620) await addValuesOnlyRuns(page, 'K4'); await width(w); await runOptical('K4 run at ' + w); }
    const k4 = {before: await numbersNow('K4 before')};
    await recorded('K4 optical record'); const before = await listDownloads();
    await page.press('button', 'File'); await page.press('menuitem', 'Save As…'); await page.until("document.getElementById('save-name-dialog').open", 'K4 Save As');
    await clearRecorded();
    // the project opened from heater-study.json offers that file; the new name is typed
    await page.fill('textbox', 'File name', 'both-models'); await page.press('button', 'Download'); assert.equal(await newDownload(before), 'both-models.json');
    await recorded('K4 saved');
    await stopBrowser(page); page = await startBrowser(profile); await size(1440, 900, false); await startPage('K4 start page again');
    await openFile(join(downloads, 'both-models.json')); await page.until("/^Opened project both-models/.test(document.getElementById('file-status').textContent)", 'K4 open both-models', 60000);
    k4.opened = await status();
    // both models write their records from the file opened: the heated one first, then the optical one
    await clearRecorded(); k4.heated = await heatedItems('K4'); await recorded('K4 heated record');
    await toOptical('K4 optical again');
    k4.after = await numbersNow('K4 after');
    // R24 P1 (B2): a project opened from a file, then changed: the header names that file and the change
    await width(660);
    await page.until("/ · kept for recovery in this browser$/.test(document.getElementById('project').textContent)", 'R24 P1 opened file changed', 30000);
    k4.changedTitle = await title();
    await clearRecorded(); await runOptical('K4 next run'); await recorded('K4 next run recorded'); await page.press('tab', 'Results'); k4.next = await runItems();
    stage('K4 numbers after Open project', k4);
    assert.deepEqual(k4.after, k4.before);
    assert.deepEqual(k4.before.items.map(t => t.replace('Pinned · ', '').split(' · ')[0]), ['Run 21', 'Run 20', 'Run 19', 'Run 18', 'Run 17', 'Run 16', 'Run 15', 'Run 14', 'Run 13', 'Run 12', 'Run 11', 'Run 10', 'Run 9', 'Run 8', 'Run 7', 'Run 6', 'Run 5', 'Run 4', 'Run 3', 'Run 2']);
    assert.deepEqual(k4.before.drop, {hidden: false, text: k4.before.drop.text, pin: 'Pin Run 2'}); assert.match(k4.before.drop.text, /^If you run: drops Run 2 \(/);
    assert.match(k4.before.need.text, /No need to run: Run 5 /); assert.equal(k4.before.need.show, 'Show Run 5');
    assert.deepEqual(k4.before.compare.map(t => t.split(' · ')[0]), ['Run 2', 'Run 3', 'Run 4', 'Run 5', 'Run 6', 'Run 7', 'Run 8', 'Run 9', 'Run 10', 'Run 11', 'Run 12', 'Run 13', 'Run 14', 'Run 15', 'Run 16', 'Run 17', 'Run 18', 'Run 19', 'Run 20', 'Run 21']);
    assert.doesNotMatch(k4.opened, /numbered from 1/); assert.match(k4.opened, /^Opened project both-models \(both-models\.json\): /);
    assert.equal(k4.next[0].split(' · ')[0], 'Run 22'); assert.equal(k4.next.length, 20);
    assert.equal(k4.changedTitle, 'both-models · both-models.json · changed since opened · kept for recovery in this browser');
    // K5: the browser closed and started again; Restore newest restores both models with their numbers
    await clearRecorded(); const k5 = {before: await numbersNow('K5 before')}; await recorded('K5 record');
    await stopBrowser(page); page = await startBrowser(profile); await size(1440, 900, false); await startPage('K5 start page');
    await page.until("!!document.getElementById('resume-newest')", 'K5 offers', 30000);
    k5.offer = {text: await page.text('#resume-newest'), pair: await page.eval("document.getElementById('resume-newest').dataset.resumePair??null")};
    // after rounds 26–30 (state S3: the browser copy changed since the file): one button, the detail line
    // says the browser copy is newer than the file, the older copies are folded (closed) or absent
    k5.library = await libraryRestore(page); stage('K5 Library restore', k5.library);
    assert.equal(k5.offer.text, 'Restore newest from this browser: Optical waveguide (20 runs) and Heated silicon waveguide (1 run)');
    // both-models.json was opened from disk in this profile (it has no save time here): string 5
    assert.match(k5.library.newest.detail, /^Kept in this browser \d{1,2}:\d\d(?: [AP]M)? · newer than both-models\.json as opened$/);
    assertLibraryRestore(k5.library, {visible: 1, cards: {optical: 20, 'heated-waveguide': 1}}, 'K5 S3');
    assert.ok(k5.library.copies === null || k5.library.copies.open === false, JSON.stringify(k5.library.copies));
    stage('K5 first screen', await assertFirstScreen(page, size, 'K5', [1440, 900, false]));
    await page.eval("document.getElementById('file-status').textContent=''");
    await page.click('#resume-newest');
    for (let i = 0; i < 2; i++) { await sleep(800); if (await page.eval("!!document.getElementById('load-confirm')?.open")) await page.eval("document.getElementById('confirm-load').click()"); }
    await page.until("/^Restored Optical waveguide \\(20 runs\\) and Heated silicon waveguide \\(1 run\\) from this browser/.test(document.getElementById('file-status').textContent)", 'K5 both restored', 60000);
    // round 23 (E5): the record no longer matched both-models.json, opened from disk: the header says so,
    // read once browser recovery has kept the restored session
    await page.until("/ · kept for recovery in this browser$/.test(document.getElementById('project').textContent)", 'K5 header kept', 30000);
    k5.message = await status(); k5.title = await title();
    await noOverflow('K5 restored 1440'); await size(390, 844, true); await sleep(400); await noOverflow('K5 restored 390'); await size(1440, 900, false);
    k5.heated = await heatedItems('K5'); await toOptical('K5 optical');
    k5.after = await numbersNow('K5 after');
    stage('K5 numbers after Restore newest', k5);
    assert.equal(k5.offer.pair, 'true', JSON.stringify(k5.offer));
    assert.equal(k5.message, "Restored Optical waveguide (20 runs) and Heated silicon waveguide (1 run) from this browser, not recomputed. Optical waveguide: current inputs are Run 5's.");
    assert.equal(k5.title, 'both-models · recovered from this browser · changed since both-models.json, not saved · kept for recovery in this browser');
    assert.deepEqual(k5.after, k5.before); assert.deepEqual(k5.heated.map(t => t.replace(/ · (?:from file|recovered)$/, '')), k4.heated.map(t => t.replace(/ · (?:from file|recovered)$/, ''))); assert.match(k5.heated[0], /^Run 1 /);
    assert.deepEqual(k5.before.items.map(t => t.replace('Pinned · ', '').split(' · ')[0]), ['Run 22', 'Run 21', 'Run 20', 'Run 19', 'Run 18', 'Run 17', 'Run 16', 'Run 15', 'Run 14', 'Run 13', 'Run 12', 'Run 11', 'Run 10', 'Run 9', 'Run 8', 'Run 7', 'Run 6', 'Run 5', 'Run 4', 'Run 3']);
    // after a change the header leaves "recovered" (the drop-line check above ends on the restored
    // inputs, 560 nm, so the header still reads as recovered there, as loadedSession does); round 24
    // (B2): it keeps naming both-models.json (it read "both-models · not saved to a file · …")
    assert.match(await title(), /^both-models · recovered from this browser · /);
    await width(600); await sleep(300);
    await page.until("/ · kept for recovery in this browser$/.test(document.getElementById('project').textContent)", 'K5 header kept after a change', 30000);
    k5.changed = await title(); stage('K5 header after a change', {title: k5.changed});
    assert.equal(k5.changed, 'both-models · changed since both-models.json, not saved · kept for recovery in this browser');
    // R24 P1 (B2): the same recovered project, changed, with 8-mode runs of a 2800 nm wide core on a
    // fine mesh (the field grows with the core's triangles, as R23's substrate does) until a result's
    // fields would not all fit as text (compact fields: they are then kept at single precision, and
    // recovery holds the tab); the header keeps naming both-models.json
    const r24 = {runs: []};
    await width(2800);
    await page.press('tab', 'Model'); await page.press('treeitem', 'Optical modes'); await page.until("!!document.getElementById('mode-count-number')", 'R24 Optical modes');
    await page.fill('spinbutton', 'Modes to find', 8);
    for (const nm of [20, 21, 22, 23, 24, 25]) {
      await page.press('tab', 'Model'); await page.press('treeitem', 'Mesh'); await page.until("!!document.getElementById('core-mesh-number')", 'R24 mesh ' + nm);
      await page.fill('spinbutton', 'Core mesh size [nm]', nm); await runOptical('R24 run at ' + nm); r24.runs.push(nm);
      // round 27 (D1): the conversion has no Messages sentence; the selected run's field shows the
      // single-precision line in Results once the tab converted
      await page.press('tab', 'Results'); await page.until("!!document.querySelector('.run-item')", 'R24 Results ' + nm);
      if (await page.eval("!!document.getElementById('field-precision')")) break;
    }
    await page.until("/ · kept for recovery in this browser$/.test(document.getElementById('project').textContent)", 'R24 header kept', 30000);
    r24.title = await title(); r24.message = await status();
    await page.press('tab', 'Results'); await page.until("!!document.querySelector('.run-item')", 'R24 run list'); r24.items = await runItems();
    // the field storage changed: the selected run's field is compact
    await page.until("!!document.getElementById('field-precision')", 'R24 single-precision line'); r24.precision = await page.eval("document.getElementById('field-precision').textContent");
    await noOverflow('R24 P1 header after the conversion 1440'); await size(390, 844, true); await sleep(400); await noOverflow('R24 P1 header after the conversion 390'); await size(1440, 900, false);
    stage('R24 P1 header after the conversion', r24);
    assert.ok(!r24.message.includes('More field plots now fit') && !r24.message.includes('single precision'), r24.message);
    assert.equal(r24.precision, "Field at single precision (float32). The values above are the engine's.");
    // every field is kept: the only runs without fields are the pinned values-only imports (640 × 210 nm)
    assert.ok(r24.items.filter(t => t.endsWith(' · values only')).every(t => t.includes(' · 640 × 210 nm · ')), JSON.stringify(r24.items));
    assert.match(r24.title, /^both-models · changed since both-models\.json, not saved · kept for recovery in this browser$/);
    await stopBrowser(page);
  }

  // V-P9: an older Studio given the project file: its existing refusal, its workspace unchanged
  if (args['old-python']) {
    await stopProcess(server); server = await startServer('server-old', args['old-python']);
    page = await startBrowser(); await page.call('Page.navigate', {url: base + '/workspace'});
    await page.until("!!document.querySelector('[data-template=optical]')", 'older Studio start page');
    await page.click('[data-template=optical]'); await page.until("!!document.getElementById('shape-w')", 'older Studio optical model');
    const beforeOld = await page.eval("({title:document.getElementById('project').textContent,width:document.getElementById('shape-w').value})");
    await page.on('function(){document.getElementById("file-status").textContent="";return true}');
    const {root} = await page.call('DOM.getDocument'); const {nodeId} = await page.call('DOM.querySelector', {nodeId: root.nodeId, selector: '#session-file'});
    await page.call('DOM.setFileInputFiles', {nodeId, files: [saved]});
    await page.until("document.getElementById('file-status').textContent.length>0", 'older Studio refusal');
    const old = {message: await status(), after: await page.eval("({title:document.getElementById('project').textContent,width:document.getElementById('shape-w').value})"), before: beforeOld};
    stage('V-P9 older Studio', old); report.olderStudio = old;
    assert.deepEqual(old.after, old.before, 'the older workspace is unchanged');
    await stopBrowser(page);
  } else stage('V-P9 older Studio not run here (no --old-python)');

  assert.deepEqual(report.exceptions, [], 'no uncaught page exceptions');
  assert.deepEqual(report.consoleErrors, [], 'no console.error calls');
  await stopProcess(server);
  report.status = 'passed';
} catch (error) {
  report.status = 'failed'; report.error = String(error?.stack || error);
  process.exitCode = 1;
} finally {
  for (const child of owned) if (child.exitCode === null && child.signalCode === null) child.kill();
  await Promise.race([Promise.all(owned.map(c => c.done)), sleep(10000)]);
  await rm(profiles, {recursive: true, force: true}).catch(() => {});
  await save();
  await endScript(owned, ['[project browser]', report.status, report.error || ''].join(' '));
}
