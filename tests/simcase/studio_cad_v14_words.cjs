// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD stage 7b Studio words (cad_document_v14.md sections 3, 4, 5, 9 and 11): the refusals of
// temperature tables and coupled solves, and the paths of a table point and of a study's coupling, in
// English and Korean from code, params and path only.
const test=require('node:test'),assert=require('node:assert/strict');
const base='../../packages/simcase/src/simcase/studio/static/';
let K;
test.before(async()=>{K=await import(base+'workspace-cad-ko.mjs');});
const doc={format:'openphysics-cad',version:14,name:'Heater',unit:'mm',next_id:20,files:[],workplanes:[],commands:[],
 materials:[{id:'mat4',name:'Doped silicon',thermal_conductivity:150,electrical_conductivity:{kelvin:[250,300,400,500],values:[1200,1000,760,610]}},
  {id:'mat5',name:'Steel',thermal_conductivity:50,young_modulus:2e11,thermal_expansion:{kelvin:[250,500],values:[1.1e-5,1.3e-5]}}],
 bodies:[],interfaces:[],conditions:[],
 studies:[{id:'study9',name:'Heater at 5 V',kind:'joule',coupling:{tolerance_k:1e-6,iterations:50}},
  {id:'study10',name:'Warm-up',kind:'transient_heat',initial_kelvin:300,time:{end_s:4,steps:4}},
  {id:'study11',name:'Quench',kind:'thermo_structural',reference_kelvin:293.15,heat:'study10',coupling:{thermoelastic:true}},
  {id:'study12',name:'Field',kind:'electric'}]};
const both=(t,what)=>{assert.ok(t&&t.en&&t.ko,what);assert.notEqual(t.en,t.ko,what);assert.match(t.ko,/[가-힣]/,what);return t;};
const R=(code,params={},path=null)=>K.cadRefusal({code,params,path},doc);

test('the paths of a table, its points and a study\'s coupling',()=>{
 assert.deepEqual(K.cadPathSubject(doc,'/materials/0/electrical_conductivity'),{en:'the electrical conductivity of material mat4 (Doped silicon)',ko:'재료 mat4(Doped silicon)의 전기 전도율'});
 assert.deepEqual(K.cadPathSubject(doc,'/materials/0/electrical_conductivity/kelvin/2'),
  {en:'the temperature of point 3 of the electrical conductivity table of material mat4 (Doped silicon)',ko:'재료 mat4(Doped silicon)의 전기 전도율 표 3번째 점의 온도'});
 assert.match(K.cadPathSubject(doc,'/materials/1/thermal_expansion/values/0').en,/^the value of point 1 of the thermal expansion coefficient table of material mat5 \(Steel\)$/);
 // a property that takes no table keeps the material as its subject
 assert.deepEqual(K.cadPathSubject(doc,'/materials/1/density'),{en:'material mat5 (Steel)',ko:'재료 mat5(Steel)'});
 assert.deepEqual(K.cadPathSubject(doc,'/studies/0/coupling'),{en:'the coupling of study study9 (Heater at 5 V)',ko:'스터디 study9(Heater at 5 V)의 연성'});
 assert.deepEqual(K.cadPathSubject(doc,'/studies/2/coupling/thermoelastic'),{en:'the thermoelastic heat of the coupling of study study11 (Quench)',ko:'스터디 study11(Quench) 연성의 열탄성 발열'});
 assert.deepEqual(K.cadPathSubject(doc,'/studies/0'),{en:'study study9 (Heater at 5 V)',ko:'스터디 study9(Heater at 5 V)'},'a study path as before');
});

test('table refusals in the reader\'s order of section 4: shape, entries, range, order, values',()=>{
 const shape=both(R('CAD_SCHEMA',{},'/materials/0/electrical_conductivity'),'shape');
 assert.match(shape.en,/^The electrical conductivity of material mat4 \(Doped silicon\) must be a number or a table of 2 to 64 points: "kelvin" then "values"/);
 assert.match(both(R('CAD_SCHEMA',{},'/materials/0/electrical_conductivity/values/1'),'entry').en,/^The value of point 2 of the electrical conductivity table .* must be a number\./);
 assert.match(both(R('CAD_RANGE',{},'/materials/0/electrical_conductivity/kelvin/0'),'range K').en,/^The temperature of point 1 .* is outside its range: from 1 to 5000 K\./);
 assert.match(both(R('CAD_SCHEMA',{},'/materials/0/electrical_conductivity/kelvin/3'),'order').en,/^The temperature of point 4 .* must be a number above the temperature before it/);
 assert.match(both(R('CAD_RANGE',{},'/materials/1/thermal_expansion/values/1'),'range value').en,/outside its range: from −1e-4 to 1e-3 1\/K\./);
 assert.match(R('CAD_RANGE',{},'/materials/0/electrical_conductivity/values/0').en,/above 0 and at most 1e9 S\/m/);
});

test('coupling refusals of section 5: where it is not taken, its keys, its types and ranges',()=>{
 assert.match(both(R('CAD_SCHEMA',{},'/studies/3/coupling'),'kind').en,/^Only a Joule or a thermo-structural study takes a coupling; study study12 \(Field\) does not\./);
 assert.match(both(R('CAD_SCHEMA',{},'/studies/0/coupling'),'joule keys').en,/takes the temperature tolerance, the iteration limit and the relaxation, in this order\./);
 assert.match(R('CAD_SCHEMA',{},'/studies/2/coupling').en,/takes the thermoelastic heat, the temperature tolerance/);
 assert.match(both(R('CAD_SCHEMA',{},'/studies/0/coupling/iterations'),'type').en,/^The iteration limit of the coupling of study study9 \(Heater at 5 V\) must be a whole number\./);
 assert.match(both(R('CAD_RANGE',{},'/studies/0/coupling/relaxation'),'range').en,/outside its range: above 0 and at most 1\./);
 assert.match(R('CAD_RANGE',{},'/studies/0/coupling/tolerance_k').en,/from 1e-12 to 1 K/);
});

test('a temperature outside a table, a table without a temperature, and the reference temperature',()=>{
 const out=both(R('CAD_MATERIAL_RANGE',{reason:'range',material:'mat4',property:'electrical_conductivity',body:'body3',kelvin:612.5,range:[250,500]}),'range');
 assert.equal(out.en,'The solve reached 612.5 K in body3, outside its table from 250 to 500 K: the electrical conductivity of material mat4 (Doped silicon) is not extrapolated. Extend the table to cover it (a last point with the same value holds it constant), or change the loads. Nothing was saved.');
 assert.match(out.ko,/^해석이 body3에서 612\.5 K에 이르렀습니다\. 표의 범위 250~500 K를 벗어납니다\./);
 const none=both(R('CAD_MATERIAL_RANGE',{reason:'no_temperature',material:'mat4',property:'electrical_conductivity',study:'study12'}),'no temperature');
 assert.match(none.en,/study study12 \(Field\) solves no temperature to read it at\. Run it in a Joule study, or give the property as a number\./);
 assert.match(R('CAD_MATERIAL_RANGE',{reason:'no_temperature',material:'mat5',property:'young_modulus',study:'study11'}).en,/Run it in a thermo-structural study/);
 const ref=both(R('CAD_MATERIAL_RANGE',{reason:'range',material:'mat5',property:'thermal_expansion',kelvin:200,range:[250,500]}),'reference');
 assert.match(ref.en,/^The reference temperature 200 K of the thermo-structural study lies outside the thermal expansion coefficient table of material mat5 \(Steel\), outside its table from 250 to 500 K\./);
});

test('a coupled solve that does not converge, and a capacity at constant strain that is not positive',()=>{
 const it=both(R('CAD_COUPLING',{reason:'iterations',iterations:50,temperature_change_k:0.0042,conductivity_change_rel:3.1e-7}),'steady');
 assert.equal(it.en,'The coupled solve did not converge within 50 iterations (last: temperature change 0.0042 K, conductivity change 3.1e-7). Raise the iteration limit, lower the relaxation, or loosen the temperature tolerance. Nothing was saved.');
 assert.match(it.ko,/반복 50회 안에 수렴하지 않았습니다\(마지막: 온도 변화 0\.0042 K, 전도율 변화 3\.1e-7\)/);
 assert.match(both(R('CAD_COUPLING',{reason:'iterations',iterations:3,temperature_change_k:1e-3,displacement_change_rel:2e-6,interval:7}),'transient').en,
  /did not converge in time step 7 within 3 iterations \(last: temperature change 0\.001 K, displacement change 0\.000002\)/);
 const cap=both(R('CAD_MATERIAL_PROPERTY',{reason:'capacity',body:'body3',material:'mat5',property:'specific_heat',capacity_j_m3_k:-1250,kelvin:410}),'capacity');
 assert.match(cap.en,/^The coupled thermo-elastic heat cannot be solved in body3: with its material mat5 \(Steel\), the heat capacity at constant strain, ρc − 3 T₀ α β, is not positive \(-1250 J\/\(m³·K\) at 410 K\)\./);
 // the version 10 missing-property words are unchanged
 assert.match(R('CAD_MATERIAL_PROPERTY',{body:'body3',material:'mat5',property:'density'}).en,/needs the density of body3/);
});

test('a table on a property that takes none is named with the properties that do',()=>{
 const t=both(R('CAD_SCHEMA',{},'/materials/1/density'),'density');
 assert.equal(t.en,"The density of material mat5 (Steel) must be a number: only the electrical conductivity, Young's modulus and thermal expansion take a table against temperature. The last valid model is kept.");
 // a version 13 document keeps the general words
 assert.doesNotMatch(K.cadRefusal({code:'CAD_SCHEMA',params:{},path:'/materials/1/density'},{...doc,version:13}).en,/take a table/);
});

test('the solve reaches the memory cap (section 9): limit and peak, the OpenBLAS case without them, version 12 unchanged',()=>{
 const w=both(R('CAD_RESULT_LIMIT',{reason:'memory',limit:8192,mechanism:'rss_watchdog',peak_mb:7790.6}),'cap');
 assert.equal(w.en,'The solve was stopped: it reached the memory the server allows for one run (limit 8,192 MB, peak 7,791 MB). Nothing was saved. Use a larger mesh size. By default the limit follows this computer\'s memory; the Studio server\'s setting OPENPHYSICS_CAD_MEMORY_LIMIT_MB changes it.');
 assert.equal(w.ko,'풀이를 멈췄습니다. 서버가 실행 하나에 허용하는 메모리에 닿았습니다(한도 8,192 MB, 최고 7,791 MB). 아무것도 저장하지 않았습니다. 메시 크기를 키우세요. 한도는 기본으로 이 컴퓨터의 메모리를 따르며, Studio 서버의 설정 OPENPHYSICS_CAD_MEMORY_LIMIT_MB로 바꿀 수 있습니다.');
 for(const mechanism of ['footprint_watchdog','working_set_watchdog','rlimit_as','job_object'])
  assert.match(R('CAD_RESULT_LIMIT',{reason:'memory',limit:4096,mechanism,peak_mb:4000}).en,/\(limit 4,096 MB, peak 4,000 MB\)/,mechanism);
 // the OpenBLAS abort: mechanism and peak_mb null
 const blas=both(R('CAD_RESULT_LIMIT',{reason:'memory',limit:8192,mechanism:null,peak_mb:null}),'openblas');
 assert.equal(blas.en,'The solve was stopped: it reached the memory the server allows for one run (limit 8,192 MB). Nothing was saved. Use a larger mesh size. By default the limit follows this computer\'s memory; the Studio server\'s setting OPENPHYSICS_CAD_MEMORY_LIMIT_MB changes it.');
 assert.match(blas.ko,/\(한도 8,192 MB\)\. 아무것도/);
 // version 12's check after meshing keeps its words
 assert.match(R('CAD_RESULT_LIMIT',{reason:'memory',values:9100,limit:8192}).en,/^The mesh is made, but solving it would need more memory than the server allows for one run \(9,100 MB, limit 8,192 MB\)/);
});
