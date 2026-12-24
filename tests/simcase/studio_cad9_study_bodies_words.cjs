// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD_STUDY_BODIES in words (version 16 section 18): the server's not_built refusal of a study that lists its bodies,
// a condition with faces on listed and unlisted bodies; a study whose structure is coupled both ways is no longer refused.
const test=require('node:test'),assert=require('node:assert/strict');
let K;
test.before(async()=>{K=await import('../../packages/simcase/src/simcase/studio/static/workspace-cad-ko.mjs');});
const doc={studies:[{id:'study9',name:'Parts',kind:'structural',bodies:['body3']}]};

test('not built: a study that lists its bodies on several meshes, by id and name, and what to do',()=>{
 assert.deepEqual(K.cadRefusal({code:'CAD_STUDY_BODIES',params:{reason:'not_built',study:'study9'}},doc),{
  en:'Study study9 (Parts) lists the bodies of its elastic solve and is meshed on several meshes (its heat or electric mesh differs from its own); solving on some of the bodies with several meshes is not built yet. Give the study one mesh, or tick every body under Bodies solved.',
  ko:'스터디 study9 (Parts)이(가) 탄성 풀이의 바디를 나열하면서 여러 메시로 나뉩니다(열이나 전기 메시가 자신의 메시와 다름). 여러 메시에서 일부 바디만 푸는 기능은 아직 만들어지지 않았습니다. 스터디에 메시를 하나만 주거나, 푸는 바디에서 모든 바디를 체크하세요.'});
 assert.match(K.cadRefusal({code:'CAD_STUDY_BODIES',params:{reason:'not_built',study:'study7'}},doc).en,/^Study study7 lists/,'a study not in the document by its id');
});

test('a condition on both sides: the condition, its first face on a left-out body and that body',()=>{
 const w=K.cadRefusal({code:'CAD_STUDY_BODIES',params:{reason:'condition',condition:'bc14',face:'body6/extrude5/start',body:'body6'}},doc);
 assert.equal(w.en,'Condition bc14 has face body6/extrude5/start on body6, which the study leaves out, beside faces on bodies it solves, so its load would be shared over fewer faces than chosen. Take body6 into the study, or split the condition by body.');
 assert.match(w.ko,/^조건 bc14은\(는\) 스터디가 빼는 body6에 있는 면 body6\/extrude5\/start/);
});

test('coupled both ways is no longer refused (v16 section 18.4): its reason has no words of its own',()=>{
 assert.equal(K.cadRefusal({code:'CAD_STUDY_BODIES',params:{reason:'coupled'}},doc),null,'an older server\'s refusal falls to the generic words');
 assert.equal(K.cadRefusal({code:'CAD_STUDY_BODIES',params:{reason:'other'}},doc),null,'an unknown reason falls to the generic words');
});
