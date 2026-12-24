// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// A defeature preview the kernel refused for groups it cannot remove (cad_document_v16.md section 5.2): previewed again
// in one step with them kept when every one has a face reference and the search was complete; otherwise the refusal
// and its button stay.
const test=require('node:test'),assert=require('node:assert/strict');
const path=require('node:path');
const {pathToFileURL}=require('node:url');
const root=pathToFileURL(path.join(__dirname,'../../packages/simcase/src/simcase/studio/static/')).href;
let P;
test.before(async()=>{P=await import(root+'workspace-cad-prep.mjs');});

const base={commands:[{id:'import1',op:'import',body:'body3'}]};
const defeature={id:'defeature9',op:'defeature',body:'body3',holes_mm:5,keep:['body3/import1/face/7']};
const refused=(failed,complete=true)=>({base,doc:{commands:[...base.commands,defeature]},
 refusal:{code:'CAD_DEFEATURE',params:{reason:'kernel',failed,...(complete?{}:{complete:false})}}});
const hole=(group,faces)=>({group,kind:'hole',size_mm:5,faces});

test('every group keepable and the search complete: one step, the keep list with their faces added',()=>{
 const one=P.oneStepKeep(refused([hole(2,['body3/import1/face/12','body3/import1/face/13'])]));
 assert.deepEqual(one.keep,['body3/import1/face/7','body3/import1/face/12','body3/import1/face/13']);
 assert.deepEqual(one.rows.map(r=>r.group),[2]);
});

test('a group without a face reference, an incomplete search, or another refusal: no step of its own',()=>{
 assert.equal(P.oneStepKeep(refused([hole(2,['body3/import1/face/12']),hole(3,['?4'])])),null);
 assert.equal(P.oneStepKeep(refused([hole(2,['body3/import1/face/12'])],false)),null);
 assert.equal(P.oneStepKeep({...refused([hole(2,['body3/import1/face/12'])]),refusal:{code:'CAD_DEFEATURE',params:{reason:'size'}}}),null);
 assert.equal(P.oneStepKeep({base,doc:base}),null,'no refusal');
});
