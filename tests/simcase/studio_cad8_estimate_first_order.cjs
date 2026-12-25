// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The estimate before a second-order run beside first order (cad_document_v16.md section 15.6): Studio asks the estimate
// route again for the same study at first order and shows that answer's memory and time; a second-order run refused for
// a limit whose first-order run is not refused offers Solve at first order. Every figure is the route's.
'use strict';
const test=require('node:test'),assert=require('node:assert/strict');
const base='../../packages/simcase/src/simcase/studio/static/';
const limits={tetrahedra:600000,memory_mb:8192,time_s:900};

const doc={version:16,studies:[{id:'study15',name:'Plate',kind:'structural',element_order:2,element_shape:'curved',mesh:{h_mm:2}},
 {id:'study16',name:'Other',kind:'structural',element_order:2}]};
// a route that answers by the study's order in the document it is sent
const route=(second,first)=>{
 const sent=[];
 return {sent,post:async(url,body)=>{sent.push(body);const s=body.doc.studies.find(x=>x.id===body.study);return s.element_order===2?second:first;}};
};
const UNKNOWNS={ok:false,code:'CAD_MESH_LIMIT',refused:'over',params:{reason:'unknowns',estimate:900000,limit:400000,element_order:2,tetrahedra:200000}};

test('a second-order estimate with the first-order memory and time beside it, asked of the route for the same study at first order',async()=>{
 const R=await import(base+'workspace-cad-run.mjs');
 const r=route({ok:true,tetrahedra:20000,nodes:4000,memory_mb:900,memory_advice_mb:900,time_s:60,limits:{...limits,unknowns:400000},element_order:2,quadratic_nodes:28000,unknowns:84000},
  {ok:true,tetrahedra:20000,nodes:4000,memory_mb:310,memory_advice_mb:310,time_s:20,limits});
 const got=await R.estimateCadRun({post:r.post,doc,study:doc.studies[0],settings:{h_mm:2}});
 assert.equal(r.sent.length,2);
 // the second request: the same study without element_order and element_shape, every other study and key as it is
 assert.deepEqual(r.sent[1].doc.studies,[{id:'study15',name:'Plate',kind:'structural',mesh:{h_mm:2}},doc.studies[1]]);
 assert.deepEqual(r.sent[1].study,'study15');
 assert.equal(doc.studies[0].element_order,2,'the document itself is not changed');
 assert.match(got.words.en,/Second-order elements: about 84,000 unknowns, with about 28,000 edge nodes besides the vertices \(limit 400,000\)\. At first order: about 310 MB and 20 s\.$/);
 assert.match(got.words.ko,/1차이면 약 310 MB, 20초입니다\.$/);
 assert.equal(got.offerFirstOrder,false);
});

test('a second-order run refused for a limit that fits at first order: the refusal as before, the first-order figures, and the offer',async()=>{
 const R=await import(base+'workspace-cad-run.mjs');
 const r=route(UNKNOWNS,{ok:true,tetrahedra:200000,nodes:40000,memory_mb:2100,memory_advice_mb:2100,time_s:180,limits});
 const got=await R.estimateCadRun({post:r.post,doc,study:'study15',settings:{h_mm:1}});
 assert.deepEqual(got.refusal,{code:'CAD_MESH_LIMIT',params:UNKNOWNS.params,path:null});
 assert.match(got.words.en,/ At first order: about 2,100 MB and 180 s\.$/);
 assert.equal(got.offerFirstOrder,true);
 // a memory limit offers it too
 const mem={ok:false,code:'CAD_MESH_LIMIT',refused:'over',params:{reason:'memory',estimate:9000,limit:8192}};
 assert.equal((await R.estimateCadRun({post:route(mem,{ok:true,tetrahedra:1,nodes:1,memory_mb:2000,time_s:9,limits}).post,doc,study:'study15',settings:{h_mm:1}})).offerFirstOrder,true);
});

test('no offer when first order is refused too, or the refusal is not a limit; first order alone asks once',async()=>{
 const R=await import(base+'workspace-cad-run.mjs');
 const elements={ok:false,code:'CAD_MESH_LIMIT',refused:'over',params:{reason:'elements',estimate:700000,limit:600000}};
 const both=await R.estimateCadRun({post:route(elements,elements).post,doc,study:'study15',settings:{h_mm:0.2}});
 assert.equal(both.offerFirstOrder,false);
 assert.match(both.words.en,/ At first order it would be refused too\.$/);
 assert.match(both.words.ko,/ 1차로도 거부됩니다\.$/);
 const table={ok:false,code:'CAD_ELEMENT_ORDER',refused:'table',params:{reason:'table',study:'study15',body:'body3',property:'young_modulus'}};
 assert.equal((await R.estimateCadRun({post:route(table,{ok:true,tetrahedra:1,nodes:1,memory_mb:200,time_s:3,limits}).post,doc,study:'study15',settings:{h_mm:2}})).offerFirstOrder,false);
 const first={version:16,studies:[{id:'study1',name:'P',kind:'structural'}]},r=route(null,{ok:true,tetrahedra:10,nodes:5,memory_mb:150,time_s:3,limits});
 const one=await R.estimateCadRun({post:r.post,doc:first,study:'study1',settings:{h_mm:2}});
 assert.equal(r.sent.length,1);
 assert.equal(one.first,undefined);
 assert.equal(R.isSecondOrderStudy({version:15},{kind:'structural',element_order:2}),false);
 assert.equal(R.isSecondOrderStudy(doc,{kind:'transient_heat',element_order:2}),false);
});
