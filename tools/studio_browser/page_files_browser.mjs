// Real-browser check of File › Save and File › Export on the pages of their own.
// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//
// Run by the validate.yml job studio-3d-faces-browser. It needs Playwright with a Chromium it can launch
// (tools/studio_browser/package.json). From the repository root, with a Studio server running:
//   python -m simcase.studio --no-browser --port 8765 &
//   node tools/studio_browser/page_files_browser.mjs http://127.0.0.1:8765 [out-dir]
// On each page (transient magnetics, plates and shells, 2D physics, 3D frames) an example is opened; Ctrl+S and
// Export › Model with runs must write a session that holds that document, and Export › Model file the document
// itself; a frame without a run is saved as its document. Each file must open again on the same page. Particles and rays keeps no session: there Ctrl+S and Export ›
// Model with runs must write nothing and say so. Exits non-zero if one does not.
import {createRequire} from 'node:module';
import {readFileSync, writeFileSync} from 'node:fs';
import {join} from 'node:path';

const {chromium} = createRequire(import.meta.url)('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8765';
const NAMES = ['transient_eddy_busbar_pair', 'plate_mindlin_square', 'flow_channel_post', 'frame_portal_lateral_load', 'tracing_electron_gap'];
const NO_SESSION = ['tracing_electron_gap'];
const COMMANDS = {'Ctrl+S': page => page.keyboard.press('Control+s'),
  'Export › Model with runs': page => page.evaluate(() => document.getElementById('menu-export-session').click()),
  'Export › Model file': page => page.evaluate(() => document.getElementById('save-project').click())};
const open = async (page, name, text) => {
  await page.goto(base + '/workspace');
  await page.waitForSelector('[data-model3d-card]');
  await page.setInputFiles('#session-file', {name, mimeType: 'application/json', buffer: Buffer.from(text)});
  await page.waitForFunction(() => /Opened /.test(document.getElementById('file-status').textContent), null, {timeout: 30000});
  return page.locator('#view-title').innerText();
};
const same = (a, b) => JSON.stringify(a) === JSON.stringify(b);
let failed = 0;
const report = [];
const browser = await chromium.launch();
for (const name of NAMES) {
  const text = readFileSync(new URL(`../../examples/simcase/${name}.json`, import.meta.url), 'utf8'), document = JSON.parse(text);
  for (const [command, press] of Object.entries(COMMANDS)) {
    const page = await browser.newPage({viewport: {width: 1440, height: 900}, acceptDownloads: true});
    const title = await open(page, `${name}.json`, text);
    const waiting = page.waitForEvent('download', {timeout: 8000}).catch(() => null);
    await press(page);
    const download = await waiting, said = await page.locator('#file-status').innerText();
    let ok = false, file = null, again = null;
    if (download) {
      file = readFileSync(await download.path(), 'utf8');
      const written = JSON.parse(file), held = command === 'Export › Model file' || name.startsWith('frame_') ? written : written.document;   // a frame without a run is saved as its document
      ok = same(held, document);
      again = await open(page, download.suggestedFilename(), file).catch(e => String(e).slice(0, 80));
      ok = ok && again === title;
    }
    if (NO_SESSION.includes(name) && command !== 'Export › Model file') ok = !download && /^Nothing was saved: this page has no session file/.test(said);
    if (!ok) failed++;
    report.push({name, command, ok, said, again});
    console.log(`${ok ? 'PASS' : 'FAIL'} ${name} · ${command}: ${download ? download.suggestedFilename() : 'no file'} · ${said}${ok ? '' : ` · opened again on ${again}`}`);
    await page.close();
  }
}
await browser.close();
if (process.argv[3]) writeFileSync(join(process.argv[3], 'report.json'), JSON.stringify(report, null, 1));
process.exit(failed ? 1 : 0);
