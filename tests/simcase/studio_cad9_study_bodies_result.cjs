// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// A run of a study that lists its bodies (version 16 section 18): the result names the bodies it solved and the
// structural conditions that took no part (values.unused_conditions), and the estimate gives the listed bodies' share of
// the tetrahedra (solved_tetrahedra); the server's not_built refusal of a condition on a face that touches a left-out
// body names that condition and face.
const test=require('node:test'),assert=require('node:assert/strict');
const base='../../packages/simcase/src/simcase/studio/static/';
let S,R,K;
test.before(async()=>{S=await import(base+'workspace-cad-structure-results.mjs');R=await import(base+'workspace-cad-run.mjs');K=await import(base+'workspace-cad-ko.mjs');});
const record=(study,values)=>({study:'study9',document:{studies:[{id:'study9',name:'Parts',kind:'structural',...study}]},values});

test('the result names the solved bodies and the conditions that took no part',()=>{
 assert.deepEqual(S.studyBodiesResultText(record({bodies:['body3','body6']},{unused_conditions:['bc12','bc13']})),{
  en:"Solved on the bodies the study lists: body3, body6; the mesh and the heat are the whole model's. Structural conditions on bodies it leaves out took no part: bc12, bc13.",
  ko:'스터디가 나열한 바디에서 풀었습니다: body3, body6. 메시와 열은 모델 전체의 것입니다. 빼낸 바디에 있는 구조 조건은 쓰이지 않았습니다: bc12, bc13.'});
 assert.equal(S.studyBodiesResultText(record({bodies:['body3']},{})).en,"Solved on the bodies the study lists: body3; the mesh and the heat are the whole model's.",'none unused');
 assert.match(S.studyBodiesResultText(record({kind:'thermo_structural',bodies:['body3']},{heat:{},structure:{unused_conditions:['bc12']}})).en,/took no part: bc12\.$/,'a thermo-structural record keeps them under structure');
 assert.equal(S.studyBodiesResultText(record({},{})),null,'every body solved');
});

test('the estimate gives the listed bodies\' share',()=>{
 assert.deepEqual(R.solvedText({tetrahedra:120000,solved_tetrahedra:41234}),{en:'The structure is solved on the bodies the study lists: about 41,234 of these tetrahedra.',ko:'구조는 스터디가 나열한 바디에서 풉니다: 이 가운데 사면체 약 41,234개.'});
 assert.equal(R.solvedText({tetrahedra:120000}),null);
 const words=R.estimateText({ok:true,tetrahedra:120000,solved_tetrahedra:41234,nodes:30000,memory_mb:900,time_s:40,limits:{tetrahedra:600000,memory_mb:8192,time_s:600}});
 assert.match(words.en,/^Up to about 120,000 tetrahedra, .* The structure is solved on the bodies the study lists: about 41,234 of these tetrahedra\.$/);
});

test('not_built with a condition names the condition, its face and what to do',()=>{
 const doc={studies:[{id:'study9',name:'Parts',kind:'structural',bodies:['body3']}]};
 const w=K.cadRefusal({code:'CAD_STUDY_BODIES',params:{reason:'not_built',study:'study9',condition:'bc11',face:'body3/extrude2/start'}},doc);
 assert.equal(w.en,'Condition bc11 of study study9 (Parts) is on face body3/extrude2/start, which touches a body the study leaves out; a support or load there is not built yet. Move the condition to a face that touches no left-out body, or tick that body under Bodies solved.');
 assert.match(w.ko,/^스터디 study9 \(Parts\)의 조건 bc11이\(가\) /);
 assert.match(K.cadRefusal({code:'CAD_STUDY_BODIES',params:{reason:'not_built',study:'study9'}},doc).en,/^Study study9 \(Parts\) lists the bodies/,'without a condition, as before');
});
