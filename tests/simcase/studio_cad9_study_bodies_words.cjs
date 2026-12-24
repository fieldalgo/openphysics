// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD_STUDY_BODIES in words (version 16 section 18): the server's not_built refusal of a study that lists its bodies on several meshes,
// a condition with faces on listed and unlisted bodies, and a study whose structure is coupled both ways.
const test=require('node:test'),assert=require('node:assert/strict');
let K;
test.before(async()=>{K=await import('../../packages/simcase/src/simcase/studio/static/workspace-cad-ko.mjs');});
const doc={studies:[{id:'study9',name:'Parts',kind:'structural',bodies:['body3']}]};

test('not built, on several meshes: the study by id and name, and what to do',()=>{
 assert.deepEqual(K.cadRefusal({code:'CAD_STUDY_BODIES',params:{reason:'not_built',study:'study9'}},doc),{
  en:'Study study9 (Parts) lists the bodies of its elastic solve, and its parts are solved on different meshes; solving on some of the bodies with several meshes is not built yet. Give every part the same mesh settings, or tick every body under Bodies solved.',
  ko:'스터디 study9 (Parts)이(가) 탄성 풀이의 바디를 나열하지만, 그 부분들이 서로 다른 메시에서 풀립니다. 여러 메시에서 일부 바디만 푸는 기능은 아직 만들어지지 않았습니다. 모든 부분의 메시 설정을 같게 하거나, 푸는 바디에서 모든 바디를 체크하세요.'});
 assert.match(K.cadRefusal({code:'CAD_STUDY_BODIES',params:{reason:'not_built',study:'study7'}},doc).en,/^Study study7 lists/,'a study not in the document by its id');
});

test('a condition on both sides: the condition, its first face on a left-out body and that body',()=>{
 const w=K.cadRefusal({code:'CAD_STUDY_BODIES',params:{reason:'condition',condition:'bc14',face:'body6/extrude5/start',body:'body6'}},doc);
 assert.equal(w.en,'Condition bc14 has face body6/extrude5/start on body6, which the study leaves out, beside faces on bodies it solves, so its load would be shared over fewer faces than chosen. Take body6 into the study, or split the condition by body.');
 assert.match(w.ko,/^조건 bc14은\(는\) 스터디가 빼는 body6에 있는 면 body6\/extrude5\/start/);
});

test('coupled both ways: every body is solved',()=>{
 assert.match(K.cadRefusal({code:'CAD_STUDY_BODIES',params:{reason:'coupled'}},doc).en,/^A study whose structure is coupled both ways .* Tick every body, or turn the coupling off\.$/);
 assert.equal(K.cadRefusal({code:'CAD_STUDY_BODIES',params:{reason:'other'}},doc),null,'an unknown reason falls to the generic words');
});
