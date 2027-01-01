// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// cad_document_v16.md section 28.1 in Studio: a sweep without a base study (its points are steady heat runs) takes the
// steady heat's element order in its run and estimate settings; a sweep over a base study and every other study keep
// their own key; the order a sweep record's points were solved at, from their summaries (section 28.4).
'use strict';
const test=require('node:test'),assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
let O;
test.before(async()=>{O=await import(root+'workspace-cad-heat-order.mjs');});

test('a sweep of steady heat runs takes the steady heat\'s element order, and nothing else does',()=>{
 const s={h_mm:4},steady={id:'study98',kind:'sweep',parameter:{},values:[20,30]},over={...steady,study:'study8'};
 assert.equal(O.sweepOfSteadyHeat(steady),true);assert.equal(O.sweepOfSteadyHeat({...steady,study:null}),true);
 assert.equal(O.sweepOfSteadyHeat(over),false);assert.equal(O.sweepOfSteadyHeat({id:'s',kind:'structural'}),false);assert.equal(O.sweepOfSteadyHeat(null),false);
 assert.deepEqual(O.studyRunSettings(steady,s,2),{h_mm:4,element_order:2});
 assert.equal(O.studyRunSettings(steady,s,1),s,'untouched: the settings as they were, no element_order');
 assert.deepEqual(O.studyRunSettings(null,s,2),{h_mm:4,element_order:2},'the steady heat run itself');
 for(const study of [over,{id:'s',kind:'structural',element_order:2},{id:'t',kind:'transient_heat'},{id:'e',kind:'electric'},{id:'m',kind:'modes'}])
  assert.equal(O.studyRunSettings(study,s,2),s,`${study.kind}${study.study?' over a base':''} keeps its own key`);
});

test('the order of a sweep record\'s points, from their summaries',()=>{
 const point=(status,order)=>status==='done'?{value:1,status,mesh_key:'m',mesh:{nodes:5,tetrahedra:6},summary:[...(order?[['element_order',order]]:[]),['maximum_k',350]]}
  :{value:1,status,...(status==='refused'?{code:'CAD_HEAT',path:null,params:null}:{})};
 const rec=points=>({values:{parameter:{},points}});
 assert.equal(O.sweepRecordOrder(rec([point('done',2),point('done',2)])),2);
 assert.equal(O.sweepRecordOrder(rec([point('refused'),point('done',2),point('cancelled')])),2);
 assert.equal(O.sweepRecordOrder(rec([point('done'),point('done')])),1,'no element_order entry: first order');
 assert.equal(O.sweepRecordOrder(rec([point('refused'),point('cancelled')])),1);
 assert.equal(O.sweepRecordOrder(null),1);
});
