// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The question before a file replaces models with edits that no file holds, and the browser's record of the pages of their own. The pages
// themselves are pressed in tools/studio_browser/open_asks_browser.mjs.
const {test, before} = require('node:test'), assert = require('node:assert/strict'), path = require('node:path'), {pathToFileURL} = require('node:url');
const STATIC = path.join(__dirname, '../../packages/simcase/src/simcase/studio/static');
let U, R, T;
before(async () => { [U, R, T] = await Promise.all(['open-asks', 'page-recovery', 'typed-forms'].map(n => import(pathToFileURL(path.join(STATIC, `workspace-${n}.mjs`)).href))); });

test('a document that came back from this browser is in no file', async () => {
  const {unsavedWork} = await import(pathToFileURL(path.join(STATIC, 'workspace-unsaved.mjs')).href), runs = [{}], work = unsavedWork({text: () => 'a', records: () => runs, typed: () => false, title: () => 'T', say: () => {}});
  work.opened(); assert.equal(work.any(), false); assert.equal(work.keeps(), false); work.opened({recovered: true}); assert.equal(work.any(), true); work.saved(); assert.equal(work.any(), false);
});

test('the question names what is in no file, in English and Korean, and offers no save where no file can hold it', () => {
  assert.equal(U.replaceProjectQuestion({models: [{title: 'A', runs: 0, edited: false}]}), null);
  const both = {name: 'Study', models: [{title: 'A', runs: 1, edited: true}, {title: 'B', runs: 0, edited: true}, {title: 'C', runs: 0}]};
  assert.deepEqual(U.replaceProjectQuestion(both), {title: 'Replace Study?', description: 'In no file: A (1 run and edits) and B (edits). Save project first to keep them.',
    save: {kind: 'project', label: 'Save project, then open'}, leave: 'Open without saving', stay: 'Cancel'});
  assert.match(U.replaceProjectQuestion({...both, lang: 'ko'}).description, /^파일에 없는 것: A \(실행 1개, 고친 내용\), B \(고친 내용\)\./);
  const heat = U.replaceProjectQuestion({models: [{title: 'Heat', runs: 0, edited: false, result: true}]});
  assert.equal(U.replaceProjectQuestion({models: both.models, lang: 'ko'}).title, '이름 없는 프로젝트를 바꿀까요?'); assert.equal(U.withObject('보강판'), '보강판을'); assert.equal(U.withObject('Study'), 'Study을(를)');
  assert.equal(heat.save, null); assert.match(heat.description, /goes into no file/);
});

const settle = () => new Promise(r => setTimeout(r, 15));
test('a page is kept while no file holds it, once for each state, and its record goes when a file does', async () => {
  const calls = [], left = [], store = {put: async r => { calls.push(r); }, remove: async p => { calls.push(p); }};
  let state = null, stamp = 0; const view = {keeps: () => !!state, stamp: () => String(stamp), title: () => 'T', records: () => [1, 2], recoveryText: () => ({text: 'x', runs: 1})};
  const pages = R.pageKeeper({p: view}, store, {delay: 1, now: () => 'now', onLeftOut: (...of) => left.push(of)});
  pages.look(); await settle(); assert.deepEqual(calls, []);
  state = true;
  pages.look(); pages.look(); await settle(); assert.deepEqual(calls, [{page: 'p', title: 'T', savedAt: 'now', session: 'x', runs: 1, all: 2}]);
  pages.look(); await settle(); assert.equal(calls.length, 1);
  stamp = 1; pages.look(); await settle(); assert.equal(calls.length, 2); assert.deepEqual(left, [['p', 1, 2]]);      // said once
  state = null; pages.look(); await settle(); assert.equal(calls[2], 'p');
});

test('a copy over the limit keeps the newest runs that fit; without a browser database nothing fails', async () => {
  const write = runs => JSON.stringify(runs); assert.deepEqual(R.newestThatFit(write, [1, 2, 3, 4], 5), {text: '[3,4]', runs: 2});
  assert.deepEqual(R.newestThatFit(write, [1, 2], 99), {text: '[1,2]', runs: 2}); assert.deepEqual(R.newestThatFit(write, [1234567], 3), {text: '[]', runs: 0});
  assert.match(R.pageRecoveryWords('en').leftOut(3, 4), /the newest 3 of 4 runs \(16 MiB limit\)/); assert.match(R.pageRecoveryWords('ko').leftOut(0, 4), /하나도 들어 있지 않습니다/);
  const pages = R.pageKeeper({p: {keeps: () => true, stamp: () => '1', title: () => 'T', records: () => [], recoveryText: () => ({text: '', runs: 0})}}, R.pageStore(null, 'tab'), {delay: 1}); pages.look(); await settle();
  assert.equal(R.keptRuns({runs: 1, all: 3}), '1 of 3 runs'); assert.equal(R.keptRuns({runs: 0, all: 0}, 'ko'), '실행 없음');
});

test('a control of a remembered form that shows another value is typed, and typed back it is not', () => {
  const a = {type: 'number', value: '5', getAttribute: () => 'Depth (mm)'}, b = {type: 'checkbox', checked: false, value: 'on', getAttribute: () => 'Flip'}, form = {querySelectorAll: () => [a, b]};
  T.rememberForm(form); assert.deepEqual(T.typedIn([form]), []);
  a.value = '7'; assert.deepEqual(T.typedIn([form]), [a]); b.checked = true; assert.equal(T.typedIn([form]).length, 2); a.value = '5'; b.checked = false; assert.deepEqual(T.typedIn([form, {}]), []);
  assert.match(T.typedText([a]).en, /^“Depth \(mm\)” in the feature list is changed but not applied\./); assert.match(T.typedText([a]).ko, /아직 적용되지 않았습니다/);
});
