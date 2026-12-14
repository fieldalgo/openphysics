// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD stage 7b results in Studio (cad_document_v14.md section 10): the iteration history of a coupled
// solve, steady (one entry per iteration) and transient (one per interval), the thermoelastic heat per
// body, the thermal strain extremes, and the version 14 result names read in the families of version 13
// (cad-joule-v3 extends cad-joule-v2, cad-structural-v3 extends cad-structural-v2).
const test=require('node:test'),assert=require('node:assert/strict');
const base='../../packages/simcase/src/simcase/studio/static/';
let C;
test.before(async()=>{C=await import(base+'workspace-cad-coupled-results.mjs');});

const steady={result:'cad-joule-v3',run:'j1',values:{electric:{},heat:{},coupling:{iterations:4,temperature_change_k:[12.5,0.8,0.004,2e-8],conductivity_change_rel:[0.2,0.01,5e-5,3e-10]}}};
const thermo={result:'cad-structural-v3',run:'s1',values:{
 heat:{times_s:[0,1,2],coupling:{iterations:[3,2],temperature_change_k:[1e-7,4e-8],conductivity_change_rel:[1e-9,2e-9]},
  bodies:{body3:{thermoelastic_w:[-0.12,-0.05]},body5:{outward_w:[1,2]}}},
 structure:{thermal_strain_min:1.2e-4,thermal_strain_max:9.8e-4},
 coupling:{iterations:[3,2],temperature_change_k:[2e-7,9e-8],displacement_change_rel:[4e-9,1e-9]}}};

test('a steady history: one row per iteration, the count, the last changes',()=>{
 const h=C.couplingRows(steady.values.coupling);
 assert.equal(h.transient,false);assert.equal(h.iterations,4);assert.equal(h.rows.length,4);
 assert.deepEqual(h.rows[3],{iteration:4,temperature_change_k:2e-8,conductivity_change_rel:3e-10,displacement_change_rel:null});
 assert.deepEqual(h.has,{conductivity:true,displacement:false});
 assert.deepEqual(C.couplingSummary(h,'electric'),{en:'Electro-thermal coupling: converged in 4 iterations (last: temperature change 2e-8 K, conductivity change 3e-10).',
  ko:'전기-열 연성: 반복 4회에 수렴(마지막: 온도 변화 2e-8 K, 전도율 변화 3e-10).'});
 assert.equal(C.couplingRows(null),null);assert.equal(C.couplingRows({iterations:'x'}),null);
});

test('a transient history: one row per interval with its count; the electric loop of a structural run first',()=>{
 const loops=C.recordCouplings(thermo);
 assert.deepEqual(loops.map(l=>l.loop),['electric','thermoelastic']);
 const t=loops[1].history;
 assert.equal(t.transient,true);assert.equal(t.iterations,3);
 assert.deepEqual(t.rows[1],{interval:2,iterations:2,temperature_change_k:9e-8,conductivity_change_rel:null,displacement_change_rel:1e-9});
 assert.match(C.couplingSummary(t,'thermoelastic').en,/^Thermo-elastic coupling: at most 3 iterations in a time step, over 2 steps \(last: temperature change 9e-8 K, displacement change 1e-9\)\.$/);
 assert.deepEqual(C.recordCouplings(steady).map(l=>l.loop),['electric']);
 // records of version 13 and earlier have no history
 assert.deepEqual(C.recordCouplings({result:'cad-joule-v2',values:{heat:{},electric:{}}}),[]);
});

test('the thermoelastic heat per body and the thermal strain extremes',()=>{
 assert.deepEqual(C.thermoelasticRows(thermo),[{body:'body3',series:[-0.12,-0.05],last:-0.05}]);
 assert.deepEqual(C.thermalStrain(thermo),{min:1.2e-4,max:9.8e-4});
 assert.equal(C.thermalStrain(steady),null);assert.deepEqual(C.thermoelasticRows(steady),[]);
});

test('the version 14 names are study runs of their kind, read in the families of version 13',async()=>{
 const R=await import(base+'workspace-cad-run.mjs'),S=await import(base+'workspace-cad-structure-results.mjs'),V=await import(base+'workspace-cad-study-results.mjs');
 assert.equal(R.cadResultFamily('cad-joule-v3'),'cad-joule');assert.equal(R.cadResultFamily('cad-joule-v1'),'cad-joule');
 assert.equal(R.isStudyRecord({result:'cad-joule-v3'},{id:'s',kind:'joule'}),true);
 assert.equal(R.isStudyRecord({result:'cad-structural-v3'},{id:'s',kind:'thermo_structural'}),true);
 assert.equal(R.isStudyRecord({result:'cad-joule-v3'},{id:'s',kind:'electric'}),false);
 assert.equal(R.isStudyRecord({result:'cad-steady-heat-v4'}),false);
 assert.equal(S.isStructuralRecord({result:'cad-structural-v3'}),true);assert.equal(S.isStructuralRecord({result:'cad-joule-v3'}),false);
 assert.equal(V.heatValues(steady),steady.values.heat);assert.equal(V.electricValues(steady),steady.values.electric);
});
