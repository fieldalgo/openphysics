// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Sections 3 and 4 of docs/getting-started/first-15-minutes.md, followed in a real browser against
// a Studio that tools/first_run_check.py started with the page's own command. The labels, statuses,
// edited values and rounded results are read from the page, not retyped here. Checks:
//   B1 every bold label of sections 3-4 is the exact text of an element of the Studio page;
//   B2 after Open... the status reads the page's first italic status;
//   B3 after Validate and Run it reads the page's second italic status within 60 s;
//   B4 temperature 280 ... 315 and qx = -12.5 * 35 / 0.030 in every cell within 1e-9 relative,
//      rounding to the page's first value;
//   B5 after the page's edit, Apply JSON, Validate and Run: 280 ... 350 and qx doubled likewise;
//   B6 no console error, no uncaught exception and no failed request.
// Uses the runner's preinstalled Chrome or Chromium (no download), as studio_thermal_browser.mjs does.
//   node first_run_browser.mjs --url URL --page PAGE.md --example thermal_slab.json --output DIR [--browser PATH]
import {spawn, spawnSync} from 'node:child_process';
import {readFile, writeFile, mkdir, mkdtemp} from 'node:fs/promises';
import {tmpdir} from 'node:os';
import {join, resolve} from 'node:path';
import {createServer} from 'node:net';
import {launchBrowser, endScript} from './browser_launch.mjs';

const args = process.argv.slice(2);
const arg = (name, fallback) => { const i = args.indexOf(name); if (i < 0 || !args[i + 1]) { if (fallback !== undefined) return fallback; throw Error('Missing ' + name); } return args[i + 1]; };
const base = arg('--url').replace(/\/$/, ''), out = resolve(arg('--output')), example = resolve(arg('--example'));
const page = await readFile(arg('--page'), 'utf8');
await mkdir(out, {recursive: true});
const report = {status: 'incomplete', checks: {}, console: [], exceptions: [], failedRequests: [], node: process.version};
const owned = [];
const sleep = ms => new Promise(r => setTimeout(r, ms));
const fail = (id, message) => { report.checks[id] = {ok: false, message}; throw Error(id + ': ' + message); };
// A page's text as a literal inside the code evaluated in Studio, with no character that could end it early
const literal = value => JSON.stringify(value).replace(/[<>\u2028\u2029]/g, c => '\\u' + c.charCodeAt(0).toString(16).padStart(4, '0'));
const pass = (id, detail) => { report.checks[id] = {ok: true, ...(detail ? {detail} : {})}; };

// What the page says, sections 3 and 4 only
const start = page.indexOf('\n## 3.'), stop = page.indexOf('\n## ', page.indexOf('\n## 4.') + 1);
if (start < 0 || stop < 0) throw Error('sections 3 and 4 not found in the page');
let prose = page.slice(start, stop);
for (let before = ''; before !== prose;) { before = prose; prose = prose.replace(/<!--[\s\S]*?-->/g, ''); }
const steps = prose.replace(/```[\s\S]*?```/g, '');
const labels = [...steps.matchAll(/\*\*([^*]+)\*\*/g)].map(m => m[1]);
const statuses = [...steps.matchAll(/(?<!\*)\*([^*\s][^*]*)\*(?!\*)/g)].map(m => m[1]);
const edit = steps.match(/`"([^"`]+)"`[^`]*`"([^"`]+)"`/);
const rounded = [...steps.matchAll(/−(\d+\.\d{2}) W\/m²/g)].map(m => -Number(m[1]));
report.fromPage = {labels, statuses, edit: edit && [edit[1], edit[2]], rounded};
if (labels.length < 5 || statuses.length < 2 || !edit || rounded.length < 2) throw Error('the page does not hold the expected labels, statuses, edit and values: ' + JSON.stringify(report.fromPage));

class CDP {
  constructor(url) {
    this.id = 0; this.pending = new Map(); this.handlers = [];
    this.ws = new WebSocket(url);
    this.ready = new Promise((r, j) => { this.ws.addEventListener('open', r, {once: true}); this.ws.addEventListener('error', j, {once: true}); });
    this.ws.addEventListener('message', e => {
      const x = JSON.parse(e.data);
      if (x.id) { const p = this.pending.get(x.id); if (p) { clearTimeout(p.timer); this.pending.delete(x.id); x.error ? p.reject(Error(JSON.stringify(x.error))) : p.resolve(x.result); } }
      else for (const h of this.handlers) h(x);
    });
  }
  async call(method, params = {}) {
    await this.ready; const id = ++this.id;
    return new Promise((resolve, reject) => { const timer = setTimeout(() => { this.pending.delete(id); reject(Error('CDP timeout ' + method)); }, 30000); this.pending.set(id, {resolve, reject, timer}); this.ws.send(JSON.stringify({id, method, params})); });
  }
  async eval(expression) { const r = await this.call('Runtime.evaluate', {expression, awaitPromise: true, returnByValue: true}); if (r.exceptionDetails) throw Error(JSON.stringify(r.exceptionDetails)); return r.result.value; }
}

async function freePort() { const s = createServer(); await new Promise(r => s.listen(0, '127.0.0.1', r)); const p = s.address().port; await new Promise(r => s.close(r)); return p; }
async function wait(fn, label, ms = 60000) { const end = Date.now() + ms; while (Date.now() < end) { try { const x = await fn(); if (x) return x; } catch {} await sleep(100); } throw Error('Timeout: ' + label); }
function launch(command, argv) { const p = spawn(command, argv, {stdio: ['ignore', 'ignore', 'pipe']}); owned.push(p); return p; }

let line = 'first-run browser: fail';
try {
  let chrome = arg('--browser', '');
  if (!chrome) {
    const found = spawnSync(process.platform === 'win32' ? 'where' : 'which', ['google-chrome', 'chromium', 'chromium-browser', 'google-chrome-stable'], {encoding: 'utf8'});
    chrome = found.stdout.trim().split(/\r?\n/).find(Boolean);
  }
  if (!chrome) throw Error('No preinstalled browser; no download attempted');
  const profile = await mkdtemp(join(tmpdir(), 'first-run-browser-'));
  const {target} = await launchBrowser({launch, command: chrome, freePort, report,
    argv: (port, attempt) => ['--headless=new', '--disable-gpu', '--enable-unsafe-swiftshader', '--no-first-run', '--no-default-browser-check', '--remote-debugging-address=127.0.0.1', '--remote-debugging-port=' + port, '--user-data-dir=' + profile + '-' + attempt, '--window-size=1400,900', 'about:blank']});
  const cdp = new CDP(target.webSocketDebuggerUrl);
  cdp.handlers.push(x => {
    if (x.method === 'Runtime.consoleAPICalled' && x.params.type === 'error') report.console.push(x.params.args.map(a => a.value ?? a.description).join(' '));
    if (x.method === 'Runtime.exceptionThrown') report.exceptions.push(x.params.exceptionDetails.text + ' ' + (x.params.exceptionDetails.exception?.description || ''));
    if (x.method === 'Network.loadingFailed') report.failedRequests.push(x.params.errorText);
    // The browser asks for /favicon.ico on its own and Studio has none; that 404 is recorded, not
    // failed (post hoc, results R3). Every request the page itself makes must succeed.
    if (x.method === 'Network.responseReceived' && x.params.response.status >= 400) {
      if (new URL(x.params.response.url).pathname === '/favicon.ico') report.faviconStatus = x.params.response.status;
      else report.failedRequests.push(x.params.response.status + ' ' + x.params.response.url);
    }
  });
  for (const m of ['Runtime.enable', 'Page.enable', 'Network.enable', 'DOM.enable']) await cdp.call(m);
  await cdp.call('Page.navigate', {url: base + '/'});
  await wait(() => cdp.eval("document.readyState==='complete' && !!document.querySelector('#openFile') && document.querySelector('#log').textContent.includes('loaded example')"), 'Studio page and its first example');

  // B1: every bold label is the exact text of an element
  const missing = await cdp.eval(`(()=>{const want=${literal(labels)};const own=e=>[...e.childNodes].filter(n=>n.nodeType===3).map(n=>n.textContent).join('').trim();
    const all=[...document.querySelectorAll('button,option,label,span,a,summary,th,td,h1,h2,h3')];return want.filter(w=>!all.some(e=>own(e)===w||e.textContent.trim()===w));})()`);
  if (missing.length) fail('B1', 'labels of the page that Studio does not show: ' + JSON.stringify(missing));
  pass('B1', labels);

  const status = () => cdp.eval("document.querySelector('#status').textContent.trim()");
  const byText = async (text, kind) => cdp.eval(`(()=>{const e=[...document.querySelectorAll(${literal(kind)})].find(e=>e.textContent.trim()===${literal(text)});if(!e||e.disabled)throw Error('missing or disabled: '+${literal(text)});e.click();return true})()`);
  const tab = text => byText(text, '.tabs button');
  const button = text => byText(text, 'button');

  // B2: Open... the page's example through the file input
  const {root} = await cdp.call('DOM.getDocument');
  const {nodeId} = await cdp.call('DOM.querySelector', {nodeId: root.nodeId, selector: '#fileInput'});
  await cdp.call('DOM.setFileInputFiles', {nodeId, files: [example]});
  await wait(async () => (await cdp.eval("document.querySelector('#log').textContent")).includes('opened thermal_slab.json'), 'the example opened');
  await wait(async () => (await status()) === statuses[0], 'status ' + statuses[0], 10000).catch(async () => fail('B2', `status ${JSON.stringify(await status())}, the page says ${JSON.stringify(statuses[0])}`));
  pass('B2', statuses[0]);

  const runAndRead = async (id, high) => {
    await button('Validate');
    await wait(async () => (await status()) === statuses[0], 'validated', 20000);
    const t0 = Date.now();
    await button('Run');
    await wait(async () => (await status()) === statuses[1], 'status ' + statuses[1], 60000).catch(async () => fail(id, `status ${JSON.stringify(await status())}, the page says ${JSON.stringify(statuses[1])}`));
    const seconds = (Date.now() - t0) / 1000;
    await tab('Results');
    await cdp.eval("(()=>{const s=document.querySelector('#thermalField');s.value='temperature';s.dispatchEvent(new Event('change',{bubbles:true}));return true})()");
    await sleep(300);
    const temperature = await cdp.eval("document.querySelector('#resInfo').textContent");
    const option = await cdp.eval(`(()=>{const s=document.querySelector('#thermalField');const o=[...s.options].find(o=>o.textContent.trim()===${literal(labels.find(l => l.startsWith('qx')))});if(!o)throw Error('no qx option');s.value=o.value;s.dispatchEvent(new Event('change',{bubbles:true}));return o.value})()`);
    await sleep(300);
    const flux = await cdp.eval("document.querySelector('#resInfo').textContent");
    const range = s => { const m = s.match(/raw\s+([-+\d.eE]+)\s+…\s+([-+\d.eE]+)/); return m && [Number(m[1]), Number(m[2])]; };
    const [tLow, tHigh] = range(temperature) || [], [qLow, qHigh] = range(flux) || [];
    const exact = -12.5 * (high - 280) / 0.030;
    const close = v => Math.abs(v - exact) <= 1e-9 * Math.abs(exact);
    const detail = {seconds, temperature: temperature.trim(), flux: flux.trim(), option, exact};
    if (tLow !== 280 || tHigh !== high) fail(id, `temperature range ${temperature.trim()}, expected 280 … ${high}`);
    if (!close(qLow) || !close(qHigh)) fail(id, `qx range ${flux.trim()}, expected ${exact} in every cell`);
    return detail;
  };

  // B3, B4: the example as opened
  const first = await runAndRead('B3', 315);
  pass('B3', statuses[1]);
  if (Math.round(first.exact * 100) / 100 !== rounded[0]) fail('B4', `the page says ${rounded[0]}, the closed form rounds to ${Math.round(first.exact * 100) / 100}`);
  pass('B4', first);

  // B5: the page's edit
  await tab('JSON');
  const [from, to] = [edit[1], edit[2]];
  const replaced = await cdp.eval(`(()=>{const e=document.querySelector('#json');const t=e.value;const n=t.split(${literal('"' + from + '"')}).length-1;if(n!==1)return n;e.value=t.replace(${literal('"' + from + '"')},${literal('"' + to + '"')});e.dispatchEvent(new Event('input',{bubbles:true}));return 1})()`);
  if (replaced !== 1) fail('B5', `the JSON holds ${replaced} copies of "${from}", the page edits one`);
  await button('Apply JSON');
  const second = await runAndRead('B5', Number(to.split(' ')[0]));
  if (Math.round(second.exact * 100) / 100 !== rounded[1]) fail('B5', `the page says ${rounded[1]}, the closed form rounds to ${Math.round(second.exact * 100) / 100}`);
  pass('B5', second);

  // B6
  await sleep(500);
  if (report.console.length || report.exceptions.length || report.failedRequests.length) fail('B6', JSON.stringify({console: report.console, exceptions: report.exceptions, failedRequests: report.failedRequests}));
  pass('B6');
  report.status = 'pass';
  line = 'first-run browser: pass (' + Object.keys(report.checks).join(', ') + ')';
} catch (e) {
  report.status = 'fail';
  report.error = String(e.stack || e);
  line = 'first-run browser: fail: ' + String(e.message || e);
  process.exitCode = 1;
}
await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 1));
await endScript(owned, line);
