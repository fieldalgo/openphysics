// Real-browser checks of Studio's parameter-fit page (/fit).
// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//
// A local check, run in the browser job, not in the default pytest: it needs Playwright with a Chromium it can launch.
// From the repository root, with a Studio server running:
//   python -m simcase.studio --no-browser --port 8790 &
//   node tools/studio_browser/fit_browser.mjs http://127.0.0.1:8790 out-dir
// Checks (registered before the code, thresholds fixed):
//  G9   at 1440 × 900 and 390 × 844: the slab example from load to band; a refusal with its CSV line; Cancel during a
//       fit of runs of at least 0.5 s ("cancelled" within 2 s, the next fit starts); no console error, no CSP
//       violation, no inline script or style attribute; no horizontal scroll at 390.
//  G1   the parameter table's text equals the page's formatter applied to the record's values (G13 in the DOM).
//  G12a the residuals drawn equal data − model of the record's rows, sign included.
//  G6   in Korean, the status in Hangul; the fit's message verbatim (English), labelled.
//  G10  toggling the band and switching a parameter's unit redraw within 100 ms (median of 20, 1440 × 900).
//  1g   a reload during a fit picks it up; a fit of another document is not added to the open one; Cancel before
//       the run id arrives cancels; a refusal is cleared by a fit that finishes (amendment 1g, 5-7).
//  M9g  at 1440 × 900 and 390 × 844: two rows of the slab left out (Fit disabled, with its words, until each has a
//       reason), the fit run, the line of the points left out shown as the record gives it, two hollow markers; no
//       console error, no CSP violation, no horizontal scroll at 390 (FIT_BROWSER_ONLY=left runs only these).
//  C11  at 1440 × 900 and 390 × 844: the slab with 19 probes whose data carry a smooth wiggle: the fit flags
//       W-FIT-CORRELATED; the page shows the sentence and the sentence that only positive correlation is tested, as
//       correlationLines gives them from the record, the mark beside every interval in English and in Korean, no
//       console error, no CSP violation, no horizontal scroll at 390 (FIT_BROWSER_ONLY=correlated runs only these).
//  S3c  at 1440 × 900 (fit amendment 6c, R3): the wiggle slab fitted with Strict ticked (refused by strict for
//       W-FIT-CORRELATED), then without; choosing fit 1 again shows its refusal and the list marks it, fit 2 shows
//       none; the same after the session is written and reopened (FIT_BROWSER_ONLY=strict runs only these).
// It writes report.json and screenshots to out-dir and exits non-zero if a check fails.
import {createRequire} from 'node:module';
import {mkdir, writeFile} from 'node:fs/promises';
import {join} from 'node:path';

const require = createRequire(import.meta.url);
const {chromium} = require('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8790';
const out = process.argv[3] || 'fit-browser';
await mkdir(out, {recursive: true});
const report = {base, checks: {}};
let failed = false;
const check = (name, ok, detail = {}) => { report.checks[name] = {ok, ...detail}; if (!ok) failed = true; console.log(`${ok ? 'PASS' : 'FAIL'} ${name} ${JSON.stringify(detail).slice(0, 300)}`); };

async function openPage(browser, viewport) {
  const page = await browser.newPage({viewport});
  const seen = {console: [], pageErrors: []};
  page.on('console', m => { if (m.type() === 'error') seen.console.push(m.text()); });
  page.on('pageerror', e => seen.pageErrors.push(String(e)));
  await page.addInitScript(() => {
    window.__csp = []; document.addEventListener('securitypolicyviolation', e => window.__csp.push(e.violatedDirective + ' ' + e.blockedURI));
  });
  await page.goto(base + '/fit');
  await page.waitForSelector('body[data-fit-ready="true"]');
  return {page, seen};
}
const waitReady = page => page.waitForFunction(() => /^(Ready|준비됨)/.test(document.getElementById('status').textContent), null, {timeout: 30000});
async function runFit(page, timeout = 120000) {
  const before = await page.evaluate(() => window.fitPage.state.records.length);
  await page.click('#run');
  await page.waitForFunction(n => window.fitPage.state.records.length > n && !window.fitPage.state.running, before, {timeout});
  return page.evaluate(() => window.fitPage.state.records.at(-1));
}

async function slabChecks(browser, viewport, tag) {
  const {page, seen} = await openPage(browser, viewport);
  await page.selectOption('#example', 'slab');
  await waitReady(page);
  const rec = await runFit(page);
  const dom = await page.evaluate(() => {
    const M = window.fitPage.model, r = window.fitPage.state.records.at(-1);
    const rows = [...document.querySelectorAll('[data-fit-parameter]')].map(tr => ({
      name: tr.dataset.fitParameter, value: tr.querySelector('[data-fit-value]').textContent,
      title: tr.querySelector('[data-fit-value]').title, se: tr.querySelector('[data-fit-se]').textContent}));
    const want = r.fit.parameters.map(p => ({name: p.name, value: M.formatValue(p.value, p.standard_error).text,
      title: M.full(p.value), se: M.formatValue(p.standard_error, p.standard_error).text}));
    const residualTitles = [...document.querySelectorAll('[data-fit-residual] title')].map(t => t.textContent);
    const residualWant = r.fit.residuals.map(x => `${x.name}: ${M.full(x.data - x.model)} ${r.fit.residuals[0].unit}`);
    return {rows, want, band: !!document.querySelector('[data-fit-band]'), residualTitles, residualWant,
      inlineScripts: document.querySelectorAll('script:not([src])').length, styled: document.querySelectorAll('[style]').length,
      scroll: document.documentElement.scrollWidth - window.innerWidth, csp: window.__csp.slice(),
      status: document.querySelector('[data-fit-status]')?.dataset.fitStatus};
  });
  await page.screenshot({path: join(out, `slab-${tag}.png`), fullPage: true});
  check(`G9 ${tag}: the slab from load to band`, rec.fit.status === 'converged' && dom.band && dom.status === 'converged', {status: dom.status, band: dom.band});
  check(`G1/G13 ${tag}: the table equals the formatter on the record`, JSON.stringify(dom.rows) === JSON.stringify(dom.want), {rows: dom.rows});
  check(`G12a ${tag}: the residuals drawn are data − model`, dom.residualTitles.length === 5 && JSON.stringify(dom.residualTitles) === JSON.stringify(dom.residualWant), {residuals: dom.residualTitles});
  check(`G9 ${tag}: no inline script or style, no CSP violation`, dom.inlineScripts === 0 && dom.styled === 0 && dom.csp.length === 0, {csp: dom.csp, styled: dom.styled});
  if (viewport.width === 390) check('G9 390: no horizontal scroll', dom.scroll <= 0, {overflow: dom.scroll});

  // a refusal: a row whose value is not a number, shown with its path and CSV line
  const csv = await page.inputValue('#csv');
  await page.fill('#csv', csv.replace('T2,475.037', 'T2,abc'));
  await page.waitForSelector('#refusal:not([hidden])', {timeout: 20000});
  const refusal = await page.textContent('#refusal');
  check(`G9 ${tag}: a refusal with its path and CSV line`, /data\.csv\[2\]/.test(refusal) && /CSV line 4/.test(refusal), {refusal});
  await page.fill('#csv', csv);
  await waitReady(page);
  check(`G9 ${tag}: no console error`, seen.console.length === 0 && seen.pageErrors.length === 0, seen);
  return page;
}

async function timings(page) {
  const median = list => list.slice().sort((a, b) => a - b)[Math.floor(list.length / 2)];
  const band = [], unit = [];
  for (let i = 0; i < 20; i++) {
    band.push(await page.evaluate(async () => {
      const t0 = performance.now(); document.getElementById('show-band').click();
      await new Promise(r => requestAnimationFrame(() => r())); return performance.now() - t0;
    }));
    unit.push(await page.evaluate(async i => {
      const select = document.querySelector('[data-fit-unit="q"]'), t0 = performance.now();
      select.value = select.options[i % select.options.length].value; select.dispatchEvent(new Event('change', {bubbles: true}));
      await new Promise(r => requestAnimationFrame(() => r())); return performance.now() - t0;
    }, i + 1));
  }
  check('G10: band toggle and unit switch redraw within 100 ms (median of 20)', median(band) <= 100 && median(unit) <= 100,
    {band_ms: median(band), unit_ms: median(unit)});
}

async function korean(page) {
  await page.selectOption('#language', 'ko');
  const ko = await page.evaluate(() => ({status: document.querySelector('[data-fit-status]').textContent,
    label: document.querySelector('.message small').textContent, message: document.querySelector('[data-fit-message]').textContent,
    record: window.fitPage.state.records.at(-1).fit.message}));
  check('G6: Korean status, the fit message verbatim and labelled', /[\uac00-\ud7a3]/.test(ko.status) && /영어 원문/.test(ko.label) && ko.message === ko.record, ko);
  await page.selectOption('#language', 'en');
}

async function cancelCheck(page) {
  // a slab meshed at 0.1 mm: each run takes about 0.6 s
  await page.evaluate(async () => {
    const x = window.fitPage.state.examples.find(e => e.id === 'slab'), doc = JSON.parse(JSON.stringify(x.document));
    doc.mesh.element_size = '0.1 mm';
    await window.fitPage.open(doc, {title: 'slab-fine', spec: x.spec, csvText: x.csv});
  });
  await waitReady(page);
  await page.click('#run');
  await page.waitForFunction(() => { const m = /(\d+) run/.exec(document.getElementById('status').textContent); return m && Number(m[1]) >= 2; }, null, {timeout: 60000});
  const t0 = Date.now();
  await page.click('#cancel');
  await page.waitForFunction(() => /cancelled/.test(document.getElementById('status').textContent), null, {timeout: 10000});
  const seconds = (Date.now() - t0) / 1000;
  const kept = await page.evaluate(() => window.fitPage.state.records.length);
  check('G9: Cancel during a fit reads cancelled within 2 s, nothing kept', seconds <= 2 && kept === 0, {seconds, kept});
  await page.selectOption('#example', 'slab');
  await waitReady(page);
  const next = await runFit(page);
  check('G9: the next fit starts and finishes', next.fit.status === 'converged', {status: next.fit.status});
}

async function openFine(page, title = 'slab-fine') {
  await page.evaluate(async t => {
    const x = window.fitPage.state.examples.find(e => e.id === 'slab'), doc = JSON.parse(JSON.stringify(x.document));
    doc.mesh.element_size = '0.1 mm';
    await window.fitPage.open(doc, {title: t, spec: x.spec, csvText: x.csv});
  }, title);
  await waitReady(page);
}
const runsAtLeast = (page, n) => page.waitForFunction(k => {
  const m = /(\d+) run/.exec(document.getElementById('status').textContent); return m && Number(m[1]) >= k; }, n, {timeout: 60000});

// amendment 1g, 5: a reload during a fit picks the running fit up and shows its record when it ends
async function reloadCheck(browser) {
  const {page} = await openPage(browser, {width: 1440, height: 900});
  await openFine(page);
  await page.click('#run');
  await runsAtLeast(page, 2);
  await page.reload();
  await page.waitForSelector('body[data-fit-ready="true"]');
  let picked = false, records = 0;
  try {
    await page.waitForFunction(() => window.fitPage.state.records.length > 0 && !window.fitPage.state.running, null, {timeout: 180000});
    picked = true; records = await page.evaluate(() => window.fitPage.state.records.length);
  } catch { picked = false; }
  check('1g-5: a reload during a fit picks the run up and shows its record', picked && records === 1, {picked, records});
  await page.close();
}

// amendment 1g, 6: a fit finished after another document was opened is not added to that document's runs
async function otherDocumentCheck(browser) {
  const {page} = await openPage(browser, {width: 1440, height: 900});
  await openFine(page);
  await page.click('#run');
  await runsAtLeast(page, 1);
  await page.selectOption('#example', 'bar');
  await page.waitForFunction(() => !window.fitPage.state.running, null, {timeout: 180000});
  const records = await page.evaluate(() => window.fitPage.state.records.length);
  check('1g-6: a fit of another document is not added to the open one', records === 0, {records});
  await page.close();
}

// amendment 1g, 7: Cancel before the run id arrives cancels; a refusal is cleared by a fit that finishes
async function earlyCancelAndRefusalCheck(browser) {
  const {page} = await openPage(browser, {width: 1440, height: 900});
  await openFine(page);
  await page.evaluate(() => { document.getElementById('run').click(); document.getElementById('cancel').click(); });
  let cancelled = false;
  try {
    await page.waitForFunction(() => /cancelled/.test(document.getElementById('status').textContent), null, {timeout: 15000});
    cancelled = true;
  } catch { cancelled = false; }
  await page.waitForFunction(() => !window.fitPage.state.running, null, {timeout: 180000});
  check('1g-7: Cancel at once after Run ends cancelled', cancelled, {cancelled,
    status: await page.evaluate(() => document.getElementById('status').textContent)});
  // a busy server refuses a second fit (429); after it, a fit that finishes clears that refusal
  await page.selectOption('#example', 'slab');
  await waitReady(page);
  const runId = await page.evaluate(async () => {
    const s = window.fitPage.state, x = s.examples.find(e => e.id === 'bar');
    const body = {doc: x.document, spec: x.spec, csv: btoa(x.csv)};
    const reply = await fetch('/api/fit/run', {method: 'POST', credentials: 'same-origin',
      headers: {'Content-Type': 'application/json'}, body: JSON.stringify(body)});
    return (await reply.json()).run;
  });
  await page.click('#run');
  await page.waitForFunction(() => !document.getElementById('refusal').hidden, null, {timeout: 15000});
  await page.evaluate(async id => {                 // until the other fit has ended
    for (let i = 0; i < 600; i++) {
      if ((await (await fetch(`/api/fit/runs/${id}`)).json()).status !== 'running') return;
      await new Promise(r => setTimeout(r, 200));
    }
  }, runId);
  await runFit(page);
  const stale = await page.evaluate(() => !document.getElementById('refusal').hidden);
  check('1g-7: a refusal is cleared by a fit that finishes', !stale, {stale});
  await page.close();
}

async function leftOutCheck(browser, viewport, tag) {
  const {page, seen} = await openPage(browser, viewport);
  await page.selectOption('#example', 'slab');
  await waitReady(page);
  for (const row of ['T1', 'T3']) await page.check(`[data-fit-leave="${row}"] input[type=checkbox]`);
  await page.waitForFunction(() => document.querySelector('#run').disabled &&
    document.querySelector('#status').textContent === window.fitPage.model.words('reason_needed'), null, {timeout: 20000});
  const blocked = await page.evaluate(() => ({disabled: document.querySelector('#run').disabled,
    status: document.querySelector('#status').textContent}));
  check(`M9g ${tag}: Fit is disabled until each point left out has a reason`, blocked.disabled, blocked);
  await page.fill('input[data-row="T1"][data-k="reason"]', 'the probe came loose');
  await page.fill('input[data-row="T3"][data-k="reason"]', 'outlier');
  await waitReady(page);
  const rec = await runFit(page);
  const dom = await page.evaluate(() => {
    const M = window.fitPage.model, r = window.fitPage.state.records.at(-1);
    return {line: document.querySelector('[data-fit-left-out-line]')?.textContent, want: M.leftOutLine(r),
      hollow: document.querySelectorAll('[data-fit-left-out]').length, residuals: document.querySelectorAll('[data-fit-residual]').length,
      scroll: document.documentElement.scrollWidth - window.innerWidth, csp: window.__csp.slice(),
      styled: document.querySelectorAll('[style]').length};
  });
  await page.screenshot({path: join(out, `left-out-${tag}.png`), fullPage: true});
  check(`M9g ${tag}: the line of the points left out is the record's`, rec.fit.status === 'converged' && dom.line === dom.want &&
    /^Points left out \(not in the fit\): 2 of 5 — T1 \(line 3\): the probe came loose; T3 \(line 5\): outlier$/.test(dom.line), dom);
  check(`M9g ${tag}: two hollow markers, three residuals`, dom.hollow === 2 && dom.residuals === 3, dom);
  check(`M9g ${tag}: no console error, no CSP violation, no inline style`, seen.console.length === 0 && seen.pageErrors.length === 0 &&
    dom.csp.length === 0 && dom.styled === 0, {seen, csp: dom.csp});
  if (viewport.width === 390) check('M9g 390: no horizontal scroll', dom.scroll <= 0, {overflow: dom.scroll});
  await page.close();
}

// the slab's temperatures at x = 1..19 mm plus 0.3 K sin(2 pi x / 20 mm), rounded to 1 mK
const WIGGLE = [319.829, 339.164, 357.978, 376.265, 394.055, 411.265, 427.978, 444.161, 459.822, 475.005, 489.637,
  503.809, 517.492, 530.694, 543.455, 555.694, 567.492, 578.812, 589.649];
async function correlatedCheck(browser, viewport, tag) {
  const {page, seen} = await openPage(browser, viewport);
  await page.evaluate(async values => {
    const x = window.fitPage.state.examples.find(e => e.id === 'slab'), doc = JSON.parse(JSON.stringify(x.document));
    doc.results.derived[0].points = values.map((_, i) => [`${i + 1} mm`, '1 mm']);
    const csv = 'name,value,unit,sigma\n' + values.map((v, i) => `T${i},${v},K,0.05`).join('\n') + '\n';
    await window.fitPage.open(doc, {title: 'slab-wiggle', spec: x.spec, csvText: csv});
  }, WIGGLE);
  await waitReady(page);
  const rec = await runFit(page);
  const read = () => page.evaluate(() => {
    const M = window.fitPage.model, r = window.fitPage.state.records.at(-1);
    return {lines: [...document.querySelectorAll('[data-fit-correlated]')].map(p => p.textContent), want: M.correlationLines(r),
      marks: [...document.querySelectorAll('[data-fit-correlated-mark]')].map(s => s.textContent),
      intervals: document.querySelectorAll('[data-fit-interval]').length,
      scroll: document.documentElement.scrollWidth - window.innerWidth, csp: window.__csp.slice(),
      styled: document.querySelectorAll('[style]').length};
  });
  const dom = await read();
  await page.screenshot({path: join(out, `correlated-${tag}.png`), fullPage: true});
  const flagged = (rec.fit.warnings ?? []).some(w => w.code === 'W-FIT-CORRELATED');
  check(`C11 ${tag}: the fit flags W-FIT-CORRELATED and the page shows its sentences as the record gives them`,
    rec.fit.status === 'converged' && flagged && dom.lines.length === 2 && JSON.stringify(dom.lines) === JSON.stringify(dom.want) &&
    /^the residuals are correlated in row order \(Durbin–Watson d = /.test(dom.lines[0]) &&
    /the model misses a smooth trend/.test(dom.lines[0]) && /^only positive correlation is tested/.test(dom.lines[1]), dom);
  check(`C11 ${tag}: the mark beside every interval`, dom.intervals === 2 && dom.marks.length === 2 &&
    dom.marks.every(m => m === 'too narrow if the residuals are correlated (W-FIT-CORRELATED)'), dom);
  check(`C11 ${tag}: no console error, no CSP violation, no inline style`, seen.console.length === 0 &&
    seen.pageErrors.length === 0 && dom.csp.length === 0 && dom.styled === 0, {seen, csp: dom.csp});
  if (viewport.width === 390) check('C11 390: no horizontal scroll', dom.scroll <= 0, {overflow: dom.scroll});
  if (viewport.width === 1440) {
    await page.selectOption('#language', 'ko');
    await page.waitForFunction(() => document.documentElement.lang === 'ko' || /잔차/.test(document.body.textContent), null, {timeout: 20000});
    const ko = await read();
    check('C11 1440: in Korean, the sentences and the mark', ko.lines.length === 2 && JSON.stringify(ko.lines) === JSON.stringify(ko.want) &&
      /^잔차가 행 순서로 상관되어 있습니다/.test(ko.lines[0]) && ko.marks.length === 2 &&
      ko.marks.every(m => m === '잔차가 상관되어 있으면 너무 좁음 (W-FIT-CORRELATED)'), ko);
  }
  await page.close();
}

async function strictCheck(browser) {
  const {page, seen} = await openPage(browser, {width: 1440, height: 900});
  await page.evaluate(async values => {
    const x = window.fitPage.state.examples.find(e => e.id === 'slab'), doc = JSON.parse(JSON.stringify(x.document));
    doc.results.derived[0].points = values.map((_, i) => [`${i + 1} mm`, '1 mm']);
    const csv = 'name,value,unit,sigma\n' + values.map((v, i) => `T${i},${v},K,0.05`).join('\n') + '\n';
    await window.fitPage.open(doc, {title: 'slab-wiggle', spec: x.spec, csvText: csv});
  }, WIGGLE);
  await waitReady(page);
  const runnable = () => page.waitForFunction(() => !document.getElementById('run').disabled, null, {timeout: 30000});
  await page.check('#strict');
  await runnable();
  const first = await runFit(page);
  await page.uncheck('#strict');
  await runnable();
  const second = await runFit(page);
  const shown = () => page.evaluate(() => ({box: !document.getElementById('strict-refusal').hidden,
    lines: [...document.querySelectorAll('[data-fit-strict-line]')].map(s => s.textContent),
    options: [...document.querySelectorAll('#runs option')].map(o => o.textContent)}));
  await page.selectOption('#runs', '0');
  const one = await shown();
  await page.selectOption('#runs', '1');
  const two = await shown();
  await page.selectOption('#runs', '0');
  const back = await shown();
  const want = await page.evaluate(() => window.fitPage.model.strictLines(window.fitPage.state.records[0]));
  check('S3c: fit 1 refused by strict, fit 2 not', !!first.strict_refusal && !second.strict_refusal &&
    first.strict_refusal.code === 'E-FIT-STRICT', {first: first.strict_refusal, second: second.strict_refusal ?? null});
  check('S3c: choosing fit 1 again shows its refusal; fit 2 shows none; the list marks fit 1',
    one.box && JSON.stringify(one.lines) === JSON.stringify(want) && !two.box && back.box &&
    /, refused by strict$/.test(one.options[0]) && !/refused by strict/.test(one.options[1]), {one, two, back});
  await page.evaluate(async () => {
    const st = window.fitPage.state, M = window.fitPage.model;
    const text = M.writeSession({document: st.doc, spec: null, csvText: st.csvText, runs: st.records});
    const s = M.readSession(text);
    await window.fitPage.open(s.document, {spec: s.spec, csvText: s.csvText, runs: s.runs});
  });
  await page.selectOption('#runs', '0');
  const reopened = await shown();
  await page.selectOption('#runs', '1');
  const reopenedTwo = await shown();
  await page.screenshot({path: join(out, 'strict-1440.png'), fullPage: true});
  check('S3c: after the session is written and reopened, the same', reopened.box &&
    JSON.stringify(reopened.lines) === JSON.stringify(want) && !reopenedTwo.box &&
    /, refused by strict$/.test(reopened.options[0]), {reopened, reopenedTwo});
  const policy = await page.evaluate(() => ({csp: window.__csp.slice(),
    styled: [...document.querySelectorAll('[style]')].filter(e => e.getAttribute('style')).map(e => e.id || e.tagName)}));
  check('S3c: no console error, no CSP violation, no inline style', seen.console.length === 0 && seen.pageErrors.length === 0 &&
    policy.csp.length === 0 && policy.styled.length === 0, {seen, ...policy});
  await page.close();
}

const browser = await chromium.launch();
try {
  if (process.env.FIT_BROWSER_ONLY === 'strict') {       // only the checks of the strict refusal (R3)
    await strictCheck(browser);
    throw null;
  }
  if (process.env.FIT_BROWSER_ONLY === 'correlated') {   // only the checks of correlated residuals
    await correlatedCheck(browser, {width: 1440, height: 900}, '1440');
    await correlatedCheck(browser, {width: 390, height: 844}, '390');
    throw null;
  }
  if (process.env.FIT_BROWSER_ONLY === 'left') {   // only the checks of the points left out
    await leftOutCheck(browser, {width: 1440, height: 900}, '1440');
    await leftOutCheck(browser, {width: 390, height: 844}, '390');
    throw null;
  }
  if (process.env.FIT_BROWSER_ONLY === '1g') {     // only the checks of amendment 1g
    await reloadCheck(browser);
    await otherDocumentCheck(browser);
    await earlyCancelAndRefusalCheck(browser);
    throw null;
  }
  const wide = await slabChecks(browser, {width: 1440, height: 900}, '1440');
  await timings(wide);
  await korean(wide);
  await wide.close();
  const narrow = await slabChecks(browser, {width: 390, height: 844}, '390');
  await narrow.close();
  const {page} = await openPage(browser, {width: 1440, height: 900});
  await cancelCheck(page);
  await page.close();
  await reloadCheck(browser);
  await otherDocumentCheck(browser);
  await earlyCancelAndRefusalCheck(browser);
  await leftOutCheck(browser, {width: 1440, height: 900}, '1440');
  await leftOutCheck(browser, {width: 390, height: 844}, '390');
  await correlatedCheck(browser, {width: 1440, height: 900}, '1440');
  await correlatedCheck(browser, {width: 390, height: 844}, '390');
  await strictCheck(browser);
} catch (e) {
  if (e !== null) check('the browser run completed', false, {error: String(e && e.stack || e)});
} finally {
  await browser.close();
  await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 1) + '\n');
}
process.exit(failed ? 1 : 0);
