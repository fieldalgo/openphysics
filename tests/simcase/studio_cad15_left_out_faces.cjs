// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Selected faces of a body the shown study leaves out (cad_document_v16.md section 18): the model view draws the body
// faded, and the line under the face selection says it is not solved by that study. Drawing and words only.
const test=require('node:test'),assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
let B;
test.before(async()=>{B=await import(root+'workspace-cad-boundaries.mjs');});

test('a face of a left-out body names the body and the study, in both languages',()=>{
 const t=B.leftOutFacesText(['body6/enclosure3/face/1'],{dimmed:['body6'],study:'study9 (Tension)'});
 assert.deepEqual(t.bodies,['body6']);
 assert.equal(t.en,'body6 is not solved by study study9 (Tension), which leaves it out: its faces take no part in that study, so a support or load on them acts in none of its results.');
 assert.equal(t.ko,'body6은(는) 스터디 study9 (Tension)에서 빠져 풀지 않습니다. 그 면은 이 스터디에 쓰이지 않으므로, 그 면의 지지나 하중은 이 스터디의 결과에 들어가지 않습니다.');
});

test('several left-out bodies once each, in selection order; faces of solved bodies are not named',()=>{
 const t=B.leftOutFacesText(['body3/extrude2/sketch1/end','body7/x/face/2','body6/x/face/1','body7/x/face/4'],{dimmed:['body6','body7'],study:'study4 (Load)'});
 assert.deepEqual(t.bodies,['body7','body6']);
 assert.match(t.en,/^body7, body6 are not solved by study study4 \(Load\), which leaves them out: their faces /);
});

test('nothing when no face is on a left-out body, nothing is faded, or nothing is selected',()=>{
 assert.equal(B.leftOutFacesText(['body3/extrude2/sketch1/end'],{dimmed:['body6'],study:'study9 (Tension)'}),null);
 assert.equal(B.leftOutFacesText(['body6/x/face/1'],{dimmed:[],study:'study9 (Tension)'}),null);
 assert.equal(B.leftOutFacesText([],{dimmed:['body6'],study:'study9 (Tension)'}),null);
 assert.equal(B.leftOutFacesText(['body6/x/face/1'],null),null);
 // a study without a name reads without one
 assert.match(B.leftOutFacesText(['body6/x/face/1'],{dimmed:['body6']}).en,/^body6 is not solved by study, which/);
});
