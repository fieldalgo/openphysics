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
  shares: {x: 1}, curvature: {x: 0.2449, output_direction: 0.2449, outer: {x: 0.2449, output_direction: 0.2449}, bias: 0.2449,
   inflation: 0.0583, odd: {x: 0.0416, output_direction: 0.0416}, steps: {x: 1.5, output_direction: 1.5}},
  reasons: flagged ? [{reason: 'curvature', value: 0.2449, direction: 'x', step: 1}] : [], flagged,
  words: flagged ? ['…'] : [], notes: [], runs: 5};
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
 for (const [k, v] of Object.entries(M.STRINGS.ko)) if (!['and', 'skew_and'].includes(k)) assert.match(v, hangul, k);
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
 assert.match(flag[0], /^y: the delta method's mean and standard deviation are first-order: the output curves within ±1 σ of the inputs \(curvature ratio 0\.245 over one standard deviation along x, above 0\.1\)/);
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

// Two delta-method records as simcase.uncertainty wrote them (amendments 3 and 3a), copied here: the page's sentences
// must be the record's own words, and its notes for the checks that could not be made.
const WROTE = [{"step": 1.6, "jacobian": {"a": 6.3761671594523035, "b": 2.0240000000000005, "c": 0.9999999999999999}, "curvature": {"a": 0.10685594277617294, "b": 0.0, "c": 5.99637593425156e-17, "output_direction": 0.05348772064104373, "outer": {"a": 0.10685594277617293, "b": 2.665055970778471e-17, "c": null, "output_direction": 0.05348772064104388}, "bias": 0.10685594277617289, "inflation": 0.01135373881405588, "odd": {"a": 6.159539509947314e-17, "b": 0.138267015286112, "c": null, "output_direction": 0.05420337546306199}, "steps": {"a": 2.4000000000000004, "b": 2.4000000000000004, "c": null, "output_direction": 2.4000000000000004}}, "reasons": [{"reason": "curvature", "value": 0.10685594277617294, "direction": "a", "step": 1.6}, {"reason": "bias", "value": 0.10685594277617289, "estimate": true, "skewed": ["a"]}, {"reason": "odd", "value": 0.138267015286112, "direction": "b", "step": 2.4000000000000004}], "words": ["the delta method's mean and standard deviation are first-order: the output curves within ±1.6 σ of the inputs (curvature ratio 0.107 over one standard deviation along a, above 0.1); its mean is biased and its spread can be off; sample the inputs", "the mean is biased by about 0.11 standard deviations of the output (the second differences add up) (an estimate: a is skewed); sample the inputs", "the output's slope changes between ±1.6 σ and ±2.4 σ along b (odd-curvature ratio 0.138, above 0.04): the standard deviation can be far off; sample the inputs"], "notes": ["the odd-curvature check along c could not be made: a step beyond ±1.6 σ leaves its support"], "flagged": true, "runs": 15},
 {"step": 1.0, "jacobian": {"x1": 1.0, "x2": 1.0}, "curvature": {"x1": 0.21213203435596428, "x2": 0.21213203435596428, "output_direction": 0.0, "outer": {"x1": 0.21213203435596417, "x2": 0.21213203435596417, "output_direction": 0.0}, "bias": 0.0, "inflation": 0.08627804912002168, "odd": {"x1": 0.0, "x2": 0.0, "output_direction": 0.0}, "steps": {"x1": 1.5, "x2": 1.5, "output_direction": 1.5}}, "reasons": [{"reason": "curvature", "value": 0.21213203435596428, "direction": "x1", "step": 1.0}, {"reason": "inflation", "value": 0.08627804912002168, "estimate": false, "skewed": []}], "words": ["the delta method's mean and standard deviation are first-order: the output curves within ±1 σ of the inputs (curvature ratio 0.212 over one standard deviation along x1, above 0.1); its mean is biased and its spread can be off; sample the inputs", "the curvatures together widen the output by about 9 % beyond the delta method's standard deviation; sample the inputs"], "notes": [], "flagged": true, "runs": 13}];

test('P15: one sentence per reason and the checks not made, as the record words them', () => {
 for (const s of WROTE) {
  const r = {...v2(), surrogate: {y: {...v2().surrogate.y, ...s}}};
  assert.deepEqual(M.flagLines(r), [...s.words, ...s.notes].map(w => `y: ${w}`));
 }
 try {
  M.setLanguage('ko');
  const lines = M.flagLines({...v2(), surrogate: {y: {...v2().surrogate.y, ...WROTE[0]}}});
  assert.equal(lines.length, 4);
  for (const l of lines) assert.match(l, hangul);
  assert.match(lines[1], /\(추정값: a의 분포가 치우침\)/);
  assert.match(lines[2], /^y: b 방향에서 ±1\.6 σ와 ±2\.4 σ 사이에 출력의 기울기가 바뀝니다\(홀수 곡률 비 0\.138, 0\.04 초과\)/);
  assert.match(lines[3], /^y: c 방향의 홀수 곡률 검사를 할 수 없었습니다: ±1\.6 σ를/);
  const two = M.flagLines({...v2(), surrogate: {y: {...v2().surrogate.y, ...WROTE[1]}}});
  assert.match(two[1], /^y: 곡률이 모여 출력의 퍼짐을 델타 방법의 표준편차보다 약 9 % 넓힙니다\. /);
 } finally { M.setLanguage('en'); }
 // one input: its axis is the direction, so a check not made is named once
 const one = {...v2(), surrogate: {y: {...v2().surrogate.y, reasons: [], flagged: false,
  curvature: {...v2().surrogate.y.curvature, odd: {x: null, output_direction: null}}}}};
 assert.deepEqual(M.flagLines(one), ['y: the odd-curvature check along x could not be made: a step beyond ±1 σ leaves its support']);
});
