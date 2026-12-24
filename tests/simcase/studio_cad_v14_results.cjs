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

test('a coupled thermo-elastic record keeps its structure per saved time: the maps, the slider\'s times, one scale',async()=>{
 const S=await import(base+'workspace-cad-structure-results.mjs');
 const f32=a=>Buffer.from(new Float32Array(a).buffer).toString('base64');
 const positions=f32([0,0,0, 0.01,0,0, 0,0.01,0]);
 const disp=[f32([0,0,0, 0,0,0, 0,0,0]),f32([1e-6,0,0, 2e-6,0,0, 0,0,0]),f32([2e-6,0,0, 4e-6,0,0, 0,0,0])];
 const vm=[f32([0,0,0]),f32([1e6,2e6,3e6]),f32([2e6,4e6,6e6])];
 const rec={result:'cad-structural-v3',run:'s1',maps:'kept',field:{saved_s:[0,2,4]},values:{},
  surface:{positions,indices:'',displacement:disp,von_mises:vm,von_mises_min:{value:0,unit:'Pa'},von_mises_max:{value:6e6,unit:'Pa'}}};
 assert.deepEqual(S.structureTimes(rec),{count:3,times:[0,2,4]});
 assert.deepEqual(S.structureMaps(rec).map(m=>m.key),['von_mises','displacement']);
 // one automatic scale over every saved time: the largest displacement of all is 4e-6 m, the diagonal 0.01·√2
 assert.equal(S.surfaceSize(rec).umax,new Float32Array([4e-6])[0]);
 const read=b64=>{const b=Buffer.from(b64,'base64');return Array.from(new Float32Array(b.buffer,b.byteOffset,b.length/4));};
 const mid=S.structureSurface(rec,'von_mises',0,1);
 assert.deepEqual(read(mid.temperature),Array.from(new Float32Array([1e6,2e6,3e6])));
 assert.deepEqual([mid.temperature_min.value,mid.temperature_max.value],[0,6e6],'the range over every saved time');
 assert.deepEqual(read(S.structureSurface(rec,'von_mises',0).temperature),Array.from(new Float32Array([2e6,4e6,6e6])),'the last saved time by default');
 const d=S.structureSurface(rec,'displacement',1,2);
 assert.ok(Math.abs(read(d.positions)[3]-(0.01+4e-6))<1e-9,'displaced at that time');
 assert.equal(d.von_mises,undefined,'the series are not passed to the viewer');
 // a version 13 record keeps one state: no times
 assert.equal(S.structureTimes({surface:{displacement:disp[1],von_mises:vm[1]}}),null);
});

test('the estimate of a coupled study: the typical time and the worst at the iteration limit',async()=>{
 const R=await import(base+'workspace-cad-run.mjs');
 const limits={tetrahedra:2e6,memory_mb:8192,time_s:3600};
 const a={tetrahedra:12000,nodes:2600,memory_mb:300,time_s:20,limits,coupling:{iterations:5,iterations_worst:50,time_worst_s:190}};
 assert.equal(R.estimateText(a).en,'Up to about 12,000 tetrahedra, 2,600 nodes, 300 MB and 20 s (limits 2,000,000 tetrahedra, 8,192 MB, 3,600 s). These are upper figures, set so that a run is not refused late; a run usually needs less. The time is for a typical 5 iterations; at the limit of 50 iterations, about 190 s.');
 assert.match(R.estimateText({...a,coupling:{iterations:3,iterations_worst:50,time_worst_s:900}},{transient:true}).en,/typical 3 iterations per time step; at the limit of 50 iterations, about 900 s\.$/);
 assert.match(R.estimateText(a).ko,/보통 반복 5회 기준입니다\. 한도인 반복 50회이면 약 190초입니다\.$/);
 // a sweep with a coupled point: the worst time beside the sum of the typical ones
 assert.match(R.estimateText({points:[{tetrahedra:1000,memory_mb:200}],time_s:31,time_worst_s:240,limits}).en,/Coupled points take longer if they iterate to their limit: about 240 s in all\.$/);
 // a study without coupling: the words of version 12, unchanged
 const {coupling,...plain}=a;
 assert.equal(R.estimateText(plain).en,'Up to about 12,000 tetrahedra, 2,600 nodes, 300 MB and 20 s (limits 2,000,000 tetrahedra, 8,192 MB, 3,600 s). These are upper figures, set so that a run is not refused late; a run usually needs less.');
});

test('a coupled transient Joule run\'s Joule and thermoelastic heat per interval, at each step',async()=>{
 const V=await import(base+'workspace-cad-study-results.mjs');
 const rec={result:'cad-joule-v3',run:'j2',values:{electric:{bodies:{body3:{joule_w:2.4}}},heat:{times_s:[0,1,2],
  bodies:{body3:{minimum_k:[300,301,302],maximum_k:[300,305,309],stored_j:[0,4,8],generated_w:2.4,joule_w:[2.5,2.4],thermoelastic_w:[-0.1,-0.05]},
   body5:{minimum_k:[300,300,300],maximum_k:[300,301,302],stored_j:[0,1,2],generated_w:0}}}}};
 const at0=V.transientRowsAt(rec,0),at2=V.transientRowsAt(rec,2);
 assert.deepEqual([at0.bodies[0].joule_w,at0.bodies[0].thermoelastic_w],[null,null],'the initial state has no step');
 assert.deepEqual([at2.bodies[0].joule_w,at2.bodies[0].thermoelastic_w],[2.4,-0.05]);
 assert.deepEqual([at2.bodies[1].joule_w,at2.bodies[1].thermoelastic_w],[undefined,undefined],'a body without them');
 // a version 13 transient record: no such fields
 const old={result:'cad-joule-v2',values:{heat:{times_s:[0,1],bodies:{body3:{minimum_k:[300,301],maximum_k:[300,302],stored_j:[0,1],generated_w:1}}}}};
 assert.equal(V.transientRowsAt(old,1).bodies[0].joule_w,undefined);
});
