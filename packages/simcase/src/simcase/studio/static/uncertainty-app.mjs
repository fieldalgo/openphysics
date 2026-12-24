// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The read-only uncertainty page (/uncertainty): opens an uncertainty.json in the browser and draws what
// uncertainty-model.mjs gives. It runs nothing and sends nothing.
import * as M from '/uncertainty-assets/uncertainty-model.mjs';

const $ = id => document.getElementById(id);
const esc = s => String(s).replace(/[&<>"']/g, c => ({'&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;'}[c]));
const state = {record: null, file: null};

function words() {
 document.documentElement.lang = M.language();
 for (const el of document.querySelectorAll('[data-words]')) el.textContent = M.words(el.dataset.words);
}

function render() {
 words();
 const r = state.record, main = $('record');
 if (!r) { main.innerHTML = ''; return; }
 $('status').textContent = M.words('opened', {file: state.file, status: r.status, count: (r.samples ?? []).length,
  failed: (r.failures ?? []).length});
 const level = `${Math.round(100 * (r.spec?.analysis?.confidence ?? 0.95))} %`;
 let html = `<h2>${esc(M.words('statistics'))}</h2>`;
 const rows = M.statisticsRows(r);
 html += `<div class="table-wrap"><table data-unc-statistics><tr><th>${esc(M.words('output'))}</th><th>${esc(M.words('method'))}</th>` +
  `<th>${esc(M.words('mean'))}</th><th>${esc(M.words('interval_of', {level}))}</th><th>${esc(M.words('std'))}</th>` +
  `<th>${esc(M.words('interval_of', {level}))}</th><th>${esc(M.words('unit'))}</th></tr>` +
  rows.map(x => x.withheld ? `<tr data-unc-row><td>${esc(x.output)}</td><td>${esc(x.method)}</td><td colspan="5">${esc(x.withheld)}</td></tr>`
   : `<tr data-unc-row${x.flagged ? ' class="flag" data-unc-flagged' : ''}><td>${esc(x.output)}</td><td>${esc(x.method)}</td>` +
     `<td class="num">${esc(x.mean)}</td><td>${esc(x.meanInterval)}</td><td class="num">${esc(x.std)}</td><td>${esc(x.stdInterval)}</td>` +
     `<td>${esc(x.unit)}</td></tr>`).join('') + `</table></div>`;
 if (!r.statistics || !Object.keys(r.statistics).length) html += `<p class="muted">${esc(M.words('sampling_none'))}</p>`;
 html += M.flagLines(r).map(l => `<p class="flag" data-unc-flag>${esc(l)}</p>`).join('');
 html += M.checkLines(r).map(l => `<p data-unc-check>${esc(l)}</p>`).join('');
 html += M.warningLines(r).map(l => `<p class="flag" data-unc-warning>${esc(l)}</p>`).join('');
 const blocks = M.rankingBlocks(r);
 if (blocks.length) {
  html += `<h2>${esc(M.words('ranking'))}</h2>`;
  for (const b of blocks) {
   if (b.sentence) { html += `<p class="flag" data-unc-rank-differs>${esc(b.output)}: ${esc(b.sentence)}</p>`; continue; }
   html += `<h3>${esc(b.output)} · ${esc(b.label)}</h3><ul class="bars" data-unc-ranking>` + b.items.map(e =>
    `<li data-unc-input="${esc(e.input)}"><span>${esc(e.input)}</span><span class="bar-track"><span class="bar w${e.width}"></span></span>` +
    `<span>${esc(e.value)} ${esc(e.interval)}${e.notSeparated ? ` <em data-unc-not-separated>${esc(e.notSeparated)}</em>` : ''}</span></li>`).join('') + `</ul>`;
  }
 }
 main.innerHTML = html;
}

async function open(file) {
 $('refusal').hidden = true;
 try {
  const r = M.checkRecord(JSON.parse(await file.text()));
  state.record = r;
  state.file = file.name;
  render();
 } catch (e) {
  $('refusal').hidden = false;
  $('refusal').textContent = M.words('refused', {why: e.message});
 }
}

$('open-file').addEventListener('click', () => $('file').click());
$('file').addEventListener('change', e => { if (e.target.files[0]) open(e.target.files[0]); });
$('language').addEventListener('change', e => { M.setLanguage(e.target.value); render(); });
window.uncertaintyPage = {model: M, state, show(record, name = 'record.json') { state.record = M.checkRecord(record); state.file = name; render(); }};
document.body.dataset.uncReady = 'true';
render();
