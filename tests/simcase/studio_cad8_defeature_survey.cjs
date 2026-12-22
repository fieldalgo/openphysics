// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// cad_document_v16.md section 5.2 (draft, track A), "The sizes a body has": the replay's defeature_survey worded as
// the defeature form's hint, each kind with its smallest and largest size and its groups; none found; an incomplete
// search; the kernel's refusal of the survey.
const test=require('node:test'),assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
let P;
test.before(async()=>{P=await import(root+'workspace-cad-prep.mjs');});
const survey=(over={})=>({body:'body3',groups:[],kinds:{hole:{count:4,smallest_mm:3,largest_mm:6},fillet:{count:1,smallest_mm:2,largest_mm:2},
 chamfer:{count:2,smallest_mm:Math.SQRT2,largest_mm:Math.SQRT2}},complete:true,params:{},...over});

test('each kind with its smallest and largest size and its groups, in the contract\'s order',()=>{
 assert.deepEqual(P.surveyText(survey()),{
  en:'Sizes on body3: smallest hole ⌀ 3 mm (largest 6 mm, 4 found); smallest fillet R 2 mm (1 found); smallest chamfer 1.414 mm wide (2 found). A defeature at other sizes may group faces differently.',
  ko:'body3의 크기: 가장 작은 구멍 ⌀ 3 mm(가장 큰 것 6 mm, 4개 찾음); 가장 작은 필렛 R 2 mm(1개 찾음); 가장 작은 모따기 너비 1.414 mm(2개 찾음). 다른 크기로 지우면 면을 다르게 묶을 수 있습니다.'});
 assert.match(P.surveyText(survey({kinds:{fillet:{count:5,smallest_mm:0.5,largest_mm:1.25}}})).en,/^Sizes on body3: smallest fillet R 0\.5 mm \(largest 1\.25 mm, 5 found\)\./);
});

test('nothing found, an incomplete search, and no survey',()=>{
 assert.deepEqual(P.surveyText(survey({kinds:{}})),{en:'body3 has no holes, fillets or chamfers to remove.',ko:'body3에는 지울 구멍·필렛·모따기가 없습니다.'});
 const part=P.surveyText(survey({complete:false,kinds:{hole:{count:2,smallest_mm:3,largest_mm:4}}}));
 assert.equal(part.en,'The search stopped at its time limit; sizes on body3 so far: smallest hole ⌀ 3 mm (largest 4 mm, 2 found). They are not the whole body\'s.');
 assert.match(part.ko,/^탐색이 시간 한도에서 멈췄습니다\. 지금까지 body3에서 찾은 크기: 가장 작은 구멍 ⌀ 3 mm\(가장 큰 것 4 mm, 2개 찾음\)\. 바디 전체의 크기가 아닙니다\.$/);
 assert.match(P.surveyText(survey({complete:false,kinds:{}})).en,/^The search of body3 stopped at its time limit before it found/);
 assert.equal(P.surveyText(null),null);
 assert.equal(P.surveyText(survey({kinds:{boss:{count:1,smallest_mm:1,largest_mm:1}}})).en,'body3 has no holes, fillets or chamfers to remove.','a kind the hint does not know is left out');
});

test('the kernel\'s refusal of the survey has its own words; a defeature\'s kernel refusal is left to the replay\'s',()=>{
 const t=P.surveyRefusalText({code:'CAD_DEFEATURE',params:{reason:'kernel',message:'x'},path:'/defeature_survey'},'body3');
 assert.match(t.en,/^The sizes of body3's holes, fillets and chamfers could not be found/);
 assert.match(t.ko,/^body3의 구멍·필렛·모따기 크기를 찾지 못했습니다/);
 assert.equal(P.surveyRefusalText({code:'CAD_DEFEATURE',params:{reason:'kernel',failed:[{group:0,kind:'hole'}]}},'body3'),null);
 assert.equal(P.surveyRefusalText({code:'CAD_ID_UNKNOWN',params:{}},'body3'),null);
});

test('a server or worker before the survey: one plain sentence, and the sizes stay the user\'s',()=>{
 assert.deepEqual(P.NO_SURVEY,{en:'This server does not give the sizes a body has yet; give the sizes by hand.',ko:'이 서버는 아직 바디의 크기를 알려 주지 않습니다. 크기를 직접 주세요.'});
});

test('a body the sent document does not make yet (CAD_ID_UNKNOWN at defeature_survey) is said as such',()=>{
 const t=P.surveyRefusalText({code:'CAD_ID_UNKNOWN',params:{},path:'/defeature_survey'},'body7');
 assert.deepEqual(t,{en:'body7 is not made yet at this point of the model, so its sizes cannot be found here.',ko:'body7은(는) 모델의 이 지점에서 아직 만들어지지 않아 여기서는 크기를 찾을 수 없습니다.'});
 assert.equal(P.surveyRefusalText({code:'CAD_ID_UNKNOWN',params:{},path:'/commands/2/body'},'body7'),null,'another path is the replay\x27s own');
});
