// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The read-only uncertainty page's model: the words in English and Korean, the record's check, and the rows and
// sentences the page shows, from the record's numbers alone (it computes nothing but formatting). The record is an
// uncertainty.json of simcase.uncertainty, format v1 or v2 (the uncertainty-propagation study, P15).

export const FORMATS = Object.freeze(['simcase-uncertainty-v1', 'simcase-uncertainty-v2']);
export const SURROGATE_CODE = 'W-UNCERTAINTY-SURROGATE';

export const STRINGS = Object.freeze({
 en: Object.freeze({app: 'Uncertainty', language: 'Language', open: 'Open uncertainty.json',
  none: 'Open an uncertainty.json that simcase.uncertainty wrote.',
  scope: 'Read-only: this page shows a saved record of simcase.uncertainty. It runs nothing and stores nothing.',
  opened: 'Opened {file}: {status}, {count} sample(s), {failed} failed', refused: 'Not an uncertainty record: {why}',
  statistics: 'Statistics', output: 'Output', unit: 'Unit', mean: 'Mean', std: 'Standard deviation',
  interval_of: '{level} interval', samples: 'samples', delta: 'delta method', method: 'Method',
  sampling_none: 'no sampling in this record', withheld: 'withheld: {why}',
  surrogate: 'Delta method', normal_interval: 'interval if the output is normal',
  ranking: 'Ranking of the inputs', shares: 'first-order shares, delta method', sobol: 'first-order Sobol indices',
  not_separated: 'not separated from {names}',
  flag: 'the delta method\'s mean and standard deviation are first-order: the output curves within ±{h} σ of the inputs (curvature ratio {r} over one standard deviation along {direction}, above 0.1); its mean is biased and its spread can be off; sample the inputs',
  bias: 'the mean is biased by about {b} standard deviations of the output (the second differences add up){skew}; sample the inputs',
  inflation: 'the curvatures together widen the output by about {p} % beyond the delta method\'s standard deviation{skew}; sample the inputs',
  odd: 'the output\'s slope changes between ±{h} σ and ±{t} σ along {direction} (odd-curvature ratio {r}, above 0.04): the standard deviation can be far off; sample the inputs',
  not_made: 'the odd-curvature check along {direction} could not be made: a step beyond ±{h} σ leaves its support',
  skew: ' (an estimate: {names} {verb} skewed)', skew_and: ' and ', skew_one: 'is', skew_many: 'are',
  direction: 'the output\'s direction',
  disagrees: 'the delta method disagrees with the samples: {which}', which_mean: 'mean', which_std: 'std', and: ' and ',
  rank_differs: 'the surrogate and the samples rank {a} and {b} differently',
  check: 'delta against the samples: std ratio {ratio}, mean shift {shift} sampling standard deviations',
  warning: '{code} (unacknowledged) for {count} output(s)'}),
 ko: Object.freeze({app: '불확도', language: '언어', open: 'uncertainty.json 열기',
  none: 'simcase.uncertainty가 쓴 uncertainty.json을 여세요.',
  scope: '읽기 전용: 이 페이지는 simcase.uncertainty가 저장한 기록을 보여 줍니다. 아무것도 실행하거나 저장하지 않습니다.',
  opened: '{file} 열었음: {status}, 표본 {count}개, 실패 {failed}개', refused: '불확도 기록이 아님: {why}',
  statistics: '통계', output: '출력', unit: '단위', mean: '평균', std: '표준편차',
  interval_of: '{level} 구간', samples: '표본', delta: '델타 방법', method: '방법',
  sampling_none: '이 기록에는 표본 추출이 없음', withheld: '보류: {why}',
  surrogate: '델타 방법', normal_interval: '출력이 정규분포일 때의 구간',
  ranking: '입력의 순위', shares: '1차 기여 비율, 델타 방법', sobol: '1차 Sobol 지수',
  not_separated: '{names}와 구분되지 않음',
  flag: '델타 방법의 평균과 표준편차는 1차일 뿐입니다: 출력이 입력의 ±{h} σ 안에서 휩니다({direction} 방향의 표준편차 하나당 곡률 비 {r}, 0.1 초과). 평균은 치우치고 퍼짐은 틀릴 수 있습니다. 입력을 표본 추출하세요',
  bias: '평균이 출력 표준편차의 약 {b}배만큼 치우쳤습니다(2차 차분이 더해짐){skew}. 입력을 표본 추출하세요',
  inflation: '곡률이 모여 출력의 퍼짐을 델타 방법의 표준편차보다 약 {p} % 넓힙니다{skew}. 입력을 표본 추출하세요',
  odd: '{direction} 방향에서 ±{h} σ와 ±{t} σ 사이에 출력의 기울기가 바뀝니다(홀수 곡률 비 {r}, 0.04 초과): 표준편차가 크게 틀릴 수 있습니다. 입력을 표본 추출하세요',
  not_made: '{direction} 방향의 홀수 곡률 검사를 할 수 없었습니다: ±{h} σ를 넘는 걸음이 분포의 범위를 벗어납니다',
  skew: ' (추정값: {names}의 분포가 치우침)', skew_and: ', ', skew_one: '하나', skew_many: '여럿',
  direction: '출력',
  disagrees: '델타 방법이 표본과 어긋남: {which}', which_mean: '평균', which_std: '표준편차', and: ', ',
  rank_differs: '대리 모델과 표본이 {a}와 {b}의 순위를 다르게 매김',
  check: '델타 방법과 표본: 표준편차 비 {ratio}, 평균 차이는 표본 표준편차의 {shift}배',
  warning: '{code}(인정되지 않음): 출력 {count}개'}),
});

let LANG = 'en';
export const setLanguage = lang => {
 if (!STRINGS[lang]) throw new Error(`No words in ${JSON.stringify(lang)}; the page has ${Object.keys(STRINGS).join(', ')}.`);
 LANG = lang;
};
export const language = () => LANG;
export const words = (key, vars = {}) => String(STRINGS[LANG][key] ?? STRINGS.en[key] ?? key)
 .replace(/\{(\w+)\}/g, (_, k) => String(vars[k] ?? ''));
export const missingKeys = lang => Object.keys(STRINGS.en).filter(k => !(k in STRINGS[lang]));

const isObject = v => v !== null && typeof v === 'object' && !Array.isArray(v);
const isNumber = v => typeof v === 'number' && Number.isFinite(v);
/** Four significant digits, as text (the page's one formatter). */
export const num = v => isNumber(v) ? (v === 0 ? '0' : Number(v.toPrecision(4)).toString()) : '—';

/** The record, or an Error that says why it is not one. */
export function checkRecord(r) {
 if (!isObject(r)) throw new Error('the file is not a JSON object');
 if (!FORMATS.includes(r.format)) throw new Error(`its format is ${JSON.stringify(r.format)}, not ${FORMATS.join(' or ')}`);
 for (const key of ['status', 'outputs', 'inputs', 'statistics', 'failures']) if (r[key] === undefined) throw new Error(`it has no ${key}`);
 return r;
}

/** One row per output: its unit, the samples' mean and SD with their intervals, and the delta method's beside. */
export function statisticsRows(r) {
 const rows = [];
 for (const o of r.outputs) {
  const st = r.statistics?.[o.name], su = r.surrogate?.[o.name];
  const unit = o.unit === '1' ? '' : o.unit;
  if (isObject(st)) {
   if (st.withheld) rows.push({output: o.name, unit, method: words('samples'), withheld: words('withheld', {why: st.withheld})});
   else rows.push({output: o.name, unit, method: words('samples'), mean: num(st.mean.value),
    meanInterval: `[${num(st.mean.interval[0])}, ${num(st.mean.interval[1])}]`, std: num(st.std.value),
    stdInterval: `[${num(st.std.interval[0])}, ${num(st.std.interval[1])}]`});
  }
  if (isObject(su)) {
   if (su.withheld) rows.push({output: o.name, unit, method: words('delta'), withheld: words('withheld', {why: su.withheld})});
   else rows.push({output: o.name, unit, method: words('delta'), mean: num(su.mean), std: num(su.std),
    meanInterval: `[${num(su.interval[0])}, ${num(su.interval[1])}] (${words('normal_interval')})`, stdInterval: '',
    flagged: !!su.flagged});
  }
 }
 return rows;
}

/** The flag sentence of each flagged output, in the page's language, from the record's numbers. */
export function flagLines(r) {
 const out = [];
 // the record's own rounding: {r:.3g}, {b:.2g}, {p:.0f}, {t:.3g}
 const sig = (v, n) => isNumber(v) ? Number(v.toPrecision(n)).toString() : '—';
 const along = key => key === 'output_direction' ? words('direction') : key;
 const skew = e => e.estimate && e.skewed?.length ? words('skew', {names: e.skewed.join(words('skew_and')),
  verb: words(e.skewed.length === 1 ? 'skew_one' : 'skew_many')}) : '';
 for (const [name, s] of Object.entries(r.surrogate ?? {})) {
  if (!isObject(s) || !Array.isArray(s.reasons)) continue;
  // one sentence per reason, as the record's own (amendments 3 and 3a)
  for (const e of s.reasons) {
   if (e.reason === 'curvature') out.push(`${name}: ${words('flag', {h: num(e.step), r: sig(e.value, 3), direction: along(e.direction)})}`);
   else if (e.reason === 'bias') out.push(`${name}: ${words('bias', {b: sig(e.value, 2), skew: skew(e)})}`);
   else if (e.reason === 'inflation') out.push(`${name}: ${words('inflation', {p: isNumber(e.value) ? (100 * e.value).toFixed(0) : '—', skew: skew(e)})}`);
   else if (e.reason === 'odd') out.push(`${name}: ${words('odd', {h: num(s.step), t: sig(e.step, 3), r: sig(e.value, 3), direction: along(e.direction)})}`);
  }
  // the checks that could not be made: an odd ratio of null (with one input, the direction is that input's axis)
  const odd = s.curvature?.odd;
  const one = Object.keys(s.jacobian ?? {}).length === 1;
  if (isObject(odd)) for (const [k, v] of Object.entries(odd)) {
   if (v === null && !(one && k === 'output_direction')) out.push(`${name}: ${words('not_made', {direction: along(k), h: num(s.step)})}`);
  }
 }
 return out;
}

/** The surrogate's check against the samples, per output, and the disagreement sentence where it applies. */
export function checkLines(r) {
 const out = [];
 for (const [name, c] of Object.entries(r.surrogate_check ?? {})) {
  out.push(`${name}: ${words('check', {ratio: num(c.std_ratio), shift: num(c.mean_shift_sd)})}`);
  if (c.disagrees?.length) out.push(`${name}: ${words('disagrees', {which: c.disagrees.map(w => words(`which_${w}`)).join(words('and'))})}`);
 }
 return out;
}

/** The ranking of each output: the inputs in order with their value as a bar (0 to 100) and the "not separated"
 * words, for the delta method's shares and the samples' first-order indices; and the sentences where the two rank
 * a pair differently. */
export function rankingBlocks(r) {
 const blocks = [];
 for (const [name, rank] of Object.entries(r.ranking ?? {})) {
  for (const [key, value, label] of [['surrogate', 'share', 'shares'], ['sampling', 'first', 'sobol']]) {
   if (!Array.isArray(rank[key])) continue;
   blocks.push({output: name, label: words(label), items: rank[key].map(e => ({input: e.input, value: num(e[value]),
    width: Math.max(0, Math.min(100, Math.round(100 * e[value]))),
    interval: Array.isArray(e.interval) ? `[${num(e.interval[0])}, ${num(e.interval[1])}]` : '',
    notSeparated: e.not_separated?.length ? words('not_separated', {names: e.not_separated.join(', ')}) : ''}))});
  }
  for (const d of rank.disagreements ?? []) {
   const m = /^the surrogate and the samples rank (.+) and (.+) differently$/.exec(d);
   blocks.push({output: name, sentence: m ? words('rank_differs', {a: m[1], b: m[2]}) : d});
  }
 }
 return blocks;
}

/** The record's own warnings line for the surrogate's flag, when it has one. */
export const warningLines = r => Object.entries(r.warnings ?? {}).filter(([code]) => code === SURROGATE_CODE)
 .map(([code, count]) => words('warning', {code, count}));
