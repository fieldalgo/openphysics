// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Contract version 16 section 5.2 ("The sizes a body has"): the defeature survey read strictly, in words, against
// the form's sizes, its groups lit in the view, kept by their face references, and its refusals in words.
const test=require('node:test'),assert=require('node:assert/strict');
const base='../../packages/simcase/src/simcase/studio/static/';
let P;
test.before(async()=>{P=await import(base+'workspace-cad-prep.mjs');});
const f=n=>`body3/extrude2/face/${n}`;
const reply={ok:true,display:{faces:[{names:[f(1)]},{names:[f(2)]},{names:[f(3)]},{names:['?body3/4']},{names:[f(5)]}]},
 defeature_survey:{body:'body3',complete:true,
  groups:[{faces:[f(1)],group:0,kind:'hole',size_mm:2},{faces:[f(2)],group:1,kind:'hole',size_mm:6},
   {faces:[f(3),'?body3/4'],group:2,kind:'fillet',size_mm:1},{faces:[f(5)],group:3,kind:'chamfer',size_mm:Math.SQRT2}],
  kinds:{chamfer:{count:1,largest_mm:Math.SQRT2,smallest_mm:Math.SQRT2},fillet:{count:1,largest_mm:1,smallest_mm:1},hole:{count:2,largest_mm:6,smallest_mm:2}},
  params:{tangent_deg:0.5,axis_point:0.5}}};

test('read strictly, and said as counts and size ranges',()=>{
 const s=P.readSurvey(reply);
 assert.equal(s.groups.length,4);
 assert.deepEqual(P.surveySummary(s),{en:'body3: 2 holes ⌀ 2–6 mm · 1 fillet R 1 mm · 1 chamfer 1.414 mm wide.',ko:'body3: 구멍 2개 ⌀ 2–6 mm · 필렛 1개 R 1 mm · 모따기 1개 1.414 mm 너비.'});
 assert.deepEqual(P.surveySummary({body:'body3',complete:true,groups:[],kinds:{}}).en,'No hole, fillet or chamfer was found on body3: there is nothing to remove.');
 assert.equal(P.readSurvey({ok:true}),null);
 assert.equal(P.readSurvey({defeature_survey:{...reply.defeature_survey,groups:[{faces:[],group:0,kind:'boss',size_mm:1}]}}),null);
 assert.equal(P.readSurvey({defeature_survey:{...reply.defeature_survey,kinds:{hole:{count:'2'}}}}),null);
});

test('the sizes decide which groups go; a kept group stays; the view lights the faces of those that go',()=>{
 const s=P.readSurvey(reply);
 let rows=P.surveyRows(s,{holes_mm:3,fillets_mm:1,chamfers_mm:null});
 assert.deepEqual(rows.map(r=>[r.kind,r.removed]),[['hole',true],['hole',false],['fillet',true],['chamfer',false]]);
 // a fillet's unnamed face is lit too (the display names it by its tag)
 assert.deepEqual(P.surveyFaces(reply.display,rows),[0,2,3]);
 const keep=P.surveyKeep([],rows[0],true);
 assert.deepEqual(keep,[f(1)]);
 rows=P.surveyRows(s,{holes_mm:3,fillets_mm:1,chamfers_mm:null},keep);
 assert.deepEqual(rows.map(r=>[r.removed,r.kept]),[[false,true],[false,false],[true,false],[false,false]]);
 assert.deepEqual(P.surveyFaces(reply.display,rows),[2,3]);
 assert.deepEqual(P.surveyKeep(keep,rows[0],false),[]);
 assert.equal(P.surveySizeKey('fillet'),'fillets_mm');
});

test('refusals in words: an assembly, a body not made here, a body the kernel cannot read',()=>{
 assert.match(P.surveyRefusal({code:'CAD_SCHEMA',path:'/defeature_survey'},{kind:'assembly'}).en,/not in an assembly: open the part as its own model/);
 assert.equal(P.surveyRefusal({code:'CAD_ID_UNKNOWN',path:'/defeature_survey',params:{body:'body9'}},{}).en,'The model makes no body body9 at this point of its history.');
 assert.equal(P.surveyRefusal({code:'CAD_DEFEATURE',params:{reason:'kernel',message:'bad face'}},{}).en,'The CAD kernel cannot read this body\'s faces for the search: bad face');
 assert.equal(P.surveyRefusal({code:'CAD_BUSY'},{}),null);
});
