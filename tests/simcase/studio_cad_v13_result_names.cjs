// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD document version 13 result names in Studio (cad_document_v13.md section 10): runs save the new
// names, and every Studio reader of a saved run takes a record of the earlier name in the same shape.
const test=require('node:test'),assert=require('node:assert/strict');
const base='../../packages/simcase/src/simcase/studio/static/';
const NAMES=[['cad-transient-heat-v1','cad-transient-heat-v2'],['cad-electric-v1','cad-electric-v2'],['cad-joule-v1','cad-joule-v2'],
 ['cad-structural-v1','cad-structural-v2'],['cad-sweep-v1','cad-sweep-v2']];

test('a run expects the new name and takes the earlier one',async()=>{
 const R=await import(base+'workspace-cad-run.mjs');
 assert.deepEqual(Object.values(R.RESULT_KINDS).sort(),['cad-buckling-v1','cad-electric-v2','cad-joule-v2','cad-modes-v1','cad-structural-v2','cad-structural-v2','cad-sweep-v2','cad-transient-heat-v2']);
 const kinds={'cad-transient-heat-v2':'transient_heat','cad-electric-v2':'electric','cad-joule-v2':'joule','cad-structural-v2':'structural','cad-sweep-v2':'sweep'};
 for(const [old,now] of NAMES){
  const study={id:'s',kind:kinds[now]};
  assert.equal(R.isStudyRecord({result:now},study),true,now);
  assert.equal(R.isStudyRecord({result:old},study),true,old);
  assert.equal(R.isStudyRecord({result:now},{id:'s',kind:now==='cad-electric-v2'?'joule':'electric'}),false,now+' for another kind');
 }
 assert.equal(R.isStudyRecord({result:'cad-steady-heat-v4'}),false,'a steady heat run is not a study run');
});

test('heat, electric and structural values of either name',async()=>{
 const V=await import(base+'workspace-cad-study-results.mjs'),S=await import(base+'workspace-cad-structure-results.mjs');
 const heat={times_s:[0,1]},electric={resistance_ohm:0.004};
 for(const result of ['cad-transient-heat-v1','cad-transient-heat-v2'])assert.equal(V.heatValues({result,values:heat}),heat,result);
 for(const result of ['cad-electric-v1','cad-electric-v2'])assert.equal(V.electricValues({result,values:electric}),electric,result);
 for(const result of ['cad-joule-v1','cad-joule-v2']){
  assert.equal(V.heatValues({result,values:{heat,electric}}),heat,result);
  assert.equal(V.electricValues({result,values:{heat,electric}}),electric,result);
 }
 assert.equal(V.heatValues({result:'cad-structural-v2',values:{heat}}),null,'a structural run is not read as heat here');
 assert.equal(S.STRUCTURAL_RECORD,'cad-structural-v2');
 for(const result of ['cad-structural-v1','cad-structural-v2'])assert.equal(S.isStructuralRecord({result}),true,result);
 assert.equal(S.isStructuralRecord({result:'cad-joule-v2'}),false);
});

test('an earlier run compares with a new one of the same study kind; sweeps do not compare',async()=>{
 const C=await import(base+'workspace-cad-compare.mjs');
 const doc={studies:[{id:'study1',kind:'electric'},{id:'study2',kind:'sweep'}]};
 const old={result:'cad-electric-v1',run:'a',study:'study1',document:doc},now={result:'cad-electric-v2',run:'b',study:'study1',document:doc};
 const joule={result:'cad-joule-v2',run:'c',study:'study1',document:{studies:[{id:'study1',kind:'joule'}]}};
 assert.deepEqual(C.comparableRuns([old,now,joule],now),[old]);
 assert.deepEqual(C.comparableRuns([old,now,joule],old),[now]);
 const s1={result:'cad-sweep-v1',run:'d',study:'study2',document:doc},s2={result:'cad-sweep-v2',run:'e',study:'study2',document:doc};
 assert.deepEqual(C.comparableRuns([s1,s2],s2),[]);
});
