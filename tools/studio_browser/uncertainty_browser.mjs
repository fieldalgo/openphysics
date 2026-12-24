// Real-browser check of Studio's read-only uncertainty page (/uncertainty): P15 of the uncertainty-propagation study.
// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//
// A local check, not wired into CI: it needs Playwright with a Chromium it can launch (not a repository
// dependency). From the repository root, with a Studio server running and a v2 record written first:
//   python -m simcase.studio --no-browser --port 8792 &
//   node tools/studio_browser/uncertainty_browser.mjs http://127.0.0.1:8792 out-dir v2-record.json
// At 1440 × 900 and 390 × 844 it shows the v2 record (a flagged delta method beside samples, a ranking) and the
// stored v1 record (tests/simcase/uncertainty_v1_record.json): the rows, the flag and check sentences and the bars as
// the page model gives them, in English and Korean; no console error, no CSP violation, no inline style, no
// horizontal scroll at 390. It writes report.json and screenshots and exits non-zero if a check fails.
import {createRequire} from 'node:module';
import {mkdir, readFile, writeFile} from 'node:fs/promises';
import {join} from 'node:path';

const require = createRequire(import.meta.url);
const {chromium} = require('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8792';
const out = process.argv[3] || 'uncertainty-browser';
const v2 = JSON.parse(await readFile(process.argv[4], 'utf8'));
const v1 = JSON.parse(await readFile('tests/simcase/uncertainty_v1_record.json', 'utf8'));
await mkdir(out, {recursive: true});
const report = {base, checks: {}};
let failed = false;
const check = (name, ok, detail = {}) => {
  report.checks[name] = {ok, ...detail}; if (!ok) failed = true;
  console.log(`${ok ? 'PASS' : 'FAIL'} ${name} ${JSON.stringify(detail).slice(0, 300)}`);
};

async function view(browser, viewport, tag) {
  const page = await browser.newPage({viewport});
  const seen = {console: [], pageErrors: []};
  page.on('console', m => { if (m.type() === 'error') seen.console.push(m.text()); });
  page.on('pageerror', e => seen.pageErrors.push(String(e)));
  await page.addInitScript(() => { window.__csp = []; document.addEventListener('securitypolicyviolation',
    e => window.__csp.push(e.violatedDirective + ' ' + e.blockedURI)); });
  const response = await page.goto(base + '/uncertainty');
  const policy = response.headers()['content-security-policy'] || '';
  await page.waitForSelector('body[data-unc-ready="true"]');
  const read = () => page.evaluate(() => {
    const M = window.uncertaintyPage.model, r = window.uncertaintyPage.state.record;
    return {rows: document.querySelectorAll('[data-unc-row]').length, wantRows: M.statisticsRows(r).length,
      flags: [...document.querySelectorAll('[data-unc-flag]')].map(p => p.textContent), wantFlags: M.flagLines(r),
      checks: [...document.querySelectorAll('[data-unc-check]')].map(p => p.textContent), wantChecks: M.checkLines(r),
      bars: document.querySelectorAll('[data-unc-ranking] li').length,
      wantBars: M.rankingBlocks(r).filter(b => b.items).reduce((n, b) => n + b.items.length, 0),
      scroll: document.documentElement.scrollWidth - window.innerWidth, csp: window.__csp.slice(),
      styled: document.querySelectorAll('[style]:not([style=""])').length,
      styledWhat: [...document.querySelectorAll('[style]:not([style=""])')].map(e => e.outerHTML.slice(0, 120))};
  });
  await page.evaluate(r => window.uncertaintyPage.show(r, 'v2.json'), v2);
  const en = await read();
  await page.screenshot({path: join(out, `v2-${tag}.png`), fullPage: true});
  check(`P15 ${tag}: the v2 record's rows, flag, check and bars as the model gives them`, en.rows === en.wantRows &&
    en.rows >= 2 && en.flags.length >= 1 && JSON.stringify(en.flags) === JSON.stringify(en.wantFlags) &&
    /^.+: the delta method's mean and standard deviation are first-order/.test(en.flags[0]) &&
    JSON.stringify(en.checks) === JSON.stringify(en.wantChecks) && en.bars === en.wantBars && en.bars >= 1, en);
  check(`P15 ${tag}: the page policy allows only its own files`, /script-src 'self'/.test(policy) && /connect-src 'none'/.test(policy), {policy});
  if (viewport.width === 1440) {
    await page.selectOption('#language', 'ko');
    const ko = await read();
    check('P15 1440: in Korean', /델타 방법의 평균과 표준편차는 1차일 뿐입니다/.test(ko.flags[0] ?? '') &&
      JSON.stringify(ko.flags) === JSON.stringify(ko.wantFlags), ko);
    await page.selectOption('#language', 'en');
  }
  await page.evaluate(r => window.uncertaintyPage.show(r, 'v1.json'), v1);
  const old = await read();
  check(`P15 ${tag}: the stored v1 record`, old.rows === 1 && old.flags.length === 0 && old.bars === 0, old);
  check(`P15 ${tag}: no console error, no CSP violation, no inline style`, seen.console.length === 0 &&
    seen.pageErrors.length === 0 && en.csp.length === 0 && old.csp.length === 0 && en.styled === 0 && old.styled === 0, {seen, csp: en.csp, styled: old.styledWhat});
  if (viewport.width === 390) check('P15 390: no horizontal scroll', en.scroll <= 0 && old.scroll <= 0, {en: en.scroll, old: old.scroll});
  await page.close();
}

const browser = await chromium.launch();
try {
  await view(browser, {width: 1440, height: 900}, '1440');
  await view(browser, {width: 390, height: 844}, '390');
} catch (e) {
  check('the browser run completed', false, {error: String(e && e.stack || e)});
} finally {
  await browser.close();
  await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 1) + '\n');
}
process.exit(failed ? 1 : 0);
