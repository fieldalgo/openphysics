// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Studio's read-only uncertainty page model (uncertainty-model.mjs) without a server: P15 of the
// uncertainty-propagation study. English and Korean words, the record's check, the statistics rows with the delta
// method beside the samples, the flag, refusal and check sentences, and the ranking with "not separated".
const test = require('node:test');
const assert = require('node:assert/strict');
const fs = require('node:fs');
const path = require('node:path');
const root = '../../packages/simcase/src/simcase/studio/static/';
let M;
test.before(async () => { M = await import(root + 'uncertainty-model.mjs'); });
const hangul = /[\uac00-\ud7a3]/;

function v2({flagged = true, withheld = false} = {}) {
 const surrogate = withheld ? {withheld: 'a surrogate run failed (x+); the surrogate is withheld'} : {
  method: 'delta', step: 1, mean: 1, std: 0.5211, interval: [-0.0213, 2.021], interval_note: '…', jacobian: {x: 1.04},
  shares: {x: 1}, curvature: {x: 0.2449, output_direction: 0.2449}, flagged, words: flagged ? '…' : null, runs: 3};
 return {format: 'simcase-uncertainty-v2', status: 'complete', inputs: [{name: 'x'}],
  outputs: [{name: 'y', result: null, unit: '1'}], spec: {analysis: {}},
  statistics: {y: {unit: '1', mean: {value: 1.1335, interval: [1.12, 1.15]}, std: {value: 0.62, interval: [0.6, 0.64]}}},
  surrogate: {y: surrogate}, failures: [], samples: [],
  surrogate_check: withheld ? {} : {y: {std_ratio: 0.8408, mean_shift_sd: -0.215, disagrees: ['mean', 'std'], words: '…'}},
  ranking: {y: {surrogate: withheld ? undefined : [{input: 'x', share: 1, not_separated: []}]}},
  warnings: flagged && !withheld ? {'W-UNCERTAINTY-SURROGATE': 2} : {}};
}

test('P15: every page string has an English and a Korean entry', () => {
 assert.deepEqual(M.missingKeys('ko'), []);
 assert.deepEqual(Object.keys(M.STRINGS.ko).sort(), Object.keys(M.STRINGS.en).sort());
 for (const [k, v] of Object.entries(M.STRINGS.ko)) if (!['and'].includes(k)) assert.match(v, hangul, k);
});

test('P15: the record check refuses what is not an uncertainty record', () => {
 assert.throws(() => M.checkRecord([]), /not a JSON object/);
 assert.throws(() => M.checkRecord({format: 'simcase-fit-v1'}), /simcase-uncertainty-v1 or simcase-uncertainty-v2/);
 assert.throws(() => M.checkRecord({format: 'simcase-uncertainty-v2', status: 'complete'}), /it has no outputs/);
 assert.equal(M.checkRecord(v2()).format, 'simcase-uncertainty-v2');
});

test('P15: the delta method beside the samples, and its flag in English and Korean', () => {
 const r = v2();
 const rows = M.statisticsRows(r);
 assert.equal(rows.length, 2);
 assert.deepEqual([rows[0].method, rows[0].mean, rows[0].std], ['samples', '1.133', '0.62']);
 assert.deepEqual([rows[1].method, rows[1].mean, rows[1].std, rows[1].flagged], ['delta method', '1', '0.5211', true]);
 const flag = M.flagLines(r);
 assert.equal(flag.length, 1);
 assert.match(flag[0], /^y: the delta method's mean and standard deviation are first-order: the output curves within ±1 σ of the inputs \(curvature ratio 0\.2449 along x, above 0\.1\)/);
 assert.deepEqual(M.checkLines(r), ['y: delta against the samples: std ratio 0.8408, mean shift -0.215 sampling standard deviations',
  'y: the delta method disagrees with the samples: mean and std']);
 assert.deepEqual(M.warningLines(r), ['W-UNCERTAINTY-SURROGATE (unacknowledged) for 2 output(s)']);
 try {
  M.setLanguage('ko');
  assert.match(M.flagLines(r)[0], /^y: 델타 방법의 평균과 표준편차는 1차일 뿐입니다/);
  assert.match(M.checkLines(r)[1], /델타 방법이 표본과 어긋남: 평균, 표준편차/);
  assert.equal(M.statisticsRows(r)[1].method, '델타 방법');
 } finally { M.setLanguage('en'); }
 assert.deepEqual(M.flagLines(v2({flagged: false})), []);
});

test('P15: a withheld surrogate is shown with its words', () => {
 const rows = M.statisticsRows(v2({withheld: true}));
 assert.equal(rows[1].withheld, 'withheld: a surrogate run failed (x+); the surrogate is withheld');
 assert.deepEqual(M.flagLines(v2({withheld: true})), []);
});

test('P15: the ranking with bars, intervals and "not separated"', () => {
 const r = v2();
 r.ranking.y = {surrogate: [{input: 'x1', share: 0.5, not_separated: ['x2']}, {input: 'x2', share: 0.5, not_separated: ['x1']},
  {input: 'x3', share: 0.005, not_separated: []}],
  sampling: [{input: 'x2', first: 0.49, interval: [0.45, 0.53], not_separated: ['x1']}, {input: 'x1', first: 0.48,
   interval: [0.44, 0.52], not_separated: ['x2']}, {input: 'x3', first: 0.0049, interval: [0.004, 0.006], not_separated: []}],
  disagreements: ['the surrogate and the samples rank x1 and x3 differently']};
 const blocks = M.rankingBlocks(r);
 assert.equal(blocks.length, 3);
 assert.deepEqual(blocks[0].items.map(e => [e.input, e.width, e.notSeparated]),
  [['x1', 50, 'not separated from x2'], ['x2', 50, 'not separated from x1'], ['x3', 1, '']]);
 assert.equal(blocks[1].label, 'first-order Sobol indices');
 assert.equal(blocks[1].items[0].interval, '[0.45, 0.53]');
 assert.equal(blocks[2].sentence, 'the surrogate and the samples rank x1 and x3 differently');
 try {
  M.setLanguage('ko');
  assert.equal(M.rankingBlocks(r)[0].items[0].notSeparated, 'x2와 구분되지 않음');
  assert.equal(M.rankingBlocks(r)[2].sentence, '대리 모델과 표본이 x1와 x3의 순위를 다르게 매김');
 } finally { M.setLanguage('en'); }
});

test('P15: a v1 record (the stored one) is shown without a surrogate or a ranking', () => {
 const r = M.checkRecord(JSON.parse(fs.readFileSync(path.join(__dirname, 'uncertainty_v1_record.json'), 'utf8')));
 const rows = M.statisticsRows(r);
 assert.equal(rows.length, 1);
 assert.equal(rows[0].method, 'samples');
 assert.deepEqual([M.flagLines(r), M.checkLines(r), M.rankingBlocks(r), M.warningLines(r)], [[], [], [], []]);
});
