// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The clean-up form where its sizes remove nothing (cad_document_v16.md section 5.2): the survey says so and offers the
// smallest group's size, rounded up so that it removes that group, as a click that fills the field of its kind (never
// filled by itself); a preview that leaves the body as it was has nothing to apply.
const test=require('node:test'),assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
let P;
test.before(async()=>{P=await import(root+'workspace-cad-prep.mjs');});
const survey={body:'body3',complete:true,kinds:{},groups:[
 {group:0,kind:'hole',size_mm:32,faces:['body3/import2/face/1']},
 {group:1,kind:'fillet',size_mm:0.6419,faces:['body3/import2/face/2']},
 {group:2,kind:'fillet',size_mm:0.10634,faces:['body3/import2/face/3']},
 {group:3,kind:'chamfer',size_mm:0.5,faces:['body3/import2/face/4']}]};

test('nothing removed: the smallest group, its field and a size that removes it',()=>{
 const rows=P.surveyRows(survey,{holes_mm:0.05,fillets_mm:0.05,chamfers_mm:0.05});
 const o=P.smallestToOffer(rows);
 assert.equal(o.row.group,2);assert.equal(o.field,'fillets_mm');assert.equal(o.mm,0.107);
 // that size removes it, and then nothing is offered
 const after=P.surveyRows(survey,{holes_mm:0.05,fillets_mm:o.mm,chamfers_mm:0.05});
 assert.ok(after.find(r=>r.group===2).removed);assert.equal(P.smallestToOffer(after),null);
 // a kept group is not offered: the next smallest is
 const kept=P.surveyRows(survey,{holes_mm:0.05,fillets_mm:0.05,chamfers_mm:0.05},['body3/import2/face/3']);
 assert.equal(P.smallestToOffer(kept).row.group,3);assert.equal(P.smallestToOffer(kept).mm,0.5);
 // a size already exact to three digits is not raised
 assert.equal(P.smallestToOffer(P.surveyRows({...survey,groups:[survey.groups[3]]},{})).mm,0.5);
 assert.equal(P.smallestToOffer([]),null);
});

test('a preview whose body keeps its faces, volume and area changes nothing',()=>{
 const change=(f,v,a)=>({faces:f,volume:v,area:a,change:0});
 assert.equal(P.bodyUnchanged(change([42,42],[5135.2,5135.2],[5474,5474])),true);
 assert.equal(P.bodyUnchanged(change([42,42],[5135.2,5135.2*(1+1e-12)],[5474,5474])),true);
 assert.equal(P.bodyUnchanged(change([42,38],[5135.2,5135.2],[5474,5474])),false);
 assert.equal(P.bodyUnchanged(change([42,42],[5135.2,5136],[5474,5474])),false);
 assert.equal(P.bodyUnchanged(change([null,42],[null,5135],[null,5474])),false);
 assert.equal(P.bodyUnchanged(null),false);
});
