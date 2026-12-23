// Real-browser check of File › Open for every shipped example document.
// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//
// A local check, not wired into CI: it needs Playwright with a Chromium it can launch
// (not a repository dependency). From the repository root, with a Studio server running:
//   python -m simcase.studio --no-browser --port 8765 &
//   node tools/studio_browser/open_documents_browser.mjs http://127.0.0.1:8765 [report.json]
// Each file of examples/simcase is opened in a new page. It must open ("Opened …") with no uncaught error in the
// page, or be refused with the name of its type and "simcase run". The three laminate documents are refused by the
// key the page does not show yet (as tests/simcase/studio_open_documents.cjs checks without a browser). Exits
// non-zero if one does not.
import {createRequire} from 'node:module';
import {readFileSync, readdirSync, writeFileSync} from 'node:fs';
import {join, dirname} from 'node:path';
import {fileURLToPath} from 'node:url';

const {chromium} = createRequire(import.meta.url)('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8765';
const EXAMPLES = join(dirname(fileURLToPath(import.meta.url)), '..', '..', 'examples', 'simcase');
const names = readdirSync(EXAMPLES).filter(n => n.endsWith('.json')).sort();
const SAID = /(Session open failed[^\n]*|Opened [^\n]*)/;
// named laminates and ply failure have no page yet: these are refused by that key, the file left as it is
const REFUSED = {'plate_laminate_reserve.json': 'laminate', 'shell_laminate_cylinder.json': 'laminate',
  'shell_ply_discount_panel.json': 'laminate'};
const refusedByKey = (said, key) => new RegExp(`does not show named laminates .* uses "${key}"\\. Run it with simcase`).test(said);

async function openOne(browser, name) {
  const text = readFileSync(join(EXAMPLES, name), 'utf8');
  const type = Object.values(JSON.parse(text).physics)[0].type;
  const page = await browser.newPage({viewport: {width: 1440, height: 900}});
  const errors = [];
  page.on('pageerror', e => errors.push(String(e)));
  await page.goto(base + '/workspace');
  await page.waitForSelector('[data-model3d-card]');
  await page.setInputFiles('#session-file', {name, mimeType: 'application/json', buffer: Buffer.from(text)});
  await page.waitForFunction(p => new RegExp(p).test(document.body.innerText), SAID.source, {timeout: 60000});
  await page.waitForTimeout(500);                                    // what the opened page draws after its message
  const said = (await page.evaluate(() => document.body.innerText)).match(SAID)[0];
  await page.close();
  const ok = !errors.length && (REFUSED[name] ? refusedByKey(said, REFUSED[name])
    : said.startsWith('Opened ') || (said.includes(type) && said.includes('simcase run')));
  return {name, type, ok, said, errors: errors.slice(0, 2)};
}

const browser = await chromium.launch();
const queue = names.slice(), report = [];
await Promise.all([0, 1, 2].map(async () => {
  while (queue.length) {
    const name = queue.shift();
    report.push(await openOne(browser, name).catch(e => ({name, ok: false, said: String(e).slice(0, 200), errors: []})));
  }
}));
await browser.close();
report.sort((a, b) => a.name.localeCompare(b.name));
for (const r of report) if (!r.ok) console.log(`FAIL ${r.name}: ${r.said} ${r.errors.join(' ')}`);
const opened = report.filter(r => r.ok && r.said.startsWith('Opened ')).length;
console.log(`${report.length} documents: ${opened} opened, ${report.filter(r => r.ok).length - opened} refused by type or key, ${report.filter(r => !r.ok).length} failed`);
if (process.argv[3]) writeFileSync(process.argv[3], JSON.stringify(report, null, 2));
process.exit(report.every(r => r.ok) ? 0 : 1);
