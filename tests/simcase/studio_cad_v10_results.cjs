// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD stage 6a results in Studio (cad_document_v10.md section 10), from records shaped as the contract
// writes them: the heat values of a transient run over its intervals, a body's series over the grid,
// the rows at one time, the electric rows, and the resistance of a two-electrode study as derived text
// (R = ΔV / I, checked against an independent value).
const test=require('node:test'),assert=require('node:assert/strict');
const base='../../packages/simcase/src/simcase/studio/static/';
let R;
test.before(async()=>{R=await import(base+'workspace-cad-study-results.mjs');});

// a copper bar 100 mm long, 10 × 5 mm: R = L / (σ A) = 0.1 / (5.8e7 · 5e-5) = 3.448e-5 Ω; 200 A gives
// ΔV = 6.897 mV and I²R = 1.379 W
const sigma=5.8e7,L=0.1,A=5e-5,Rbar=L/(sigma*A),I=200;
const electric={electric:{outward_a:{},conditions:{bc5:{a:-I,v:0},bc6:{a:I,v:I*Rbar}},interfaces:{},
 bodies:{body3:{joule_w:I*I*Rbar,volume_mm3:5000,minimum_v:0,maximum_v:I*Rbar}},balance_a:1e-12,power_w:I*I*Rbar}};
const heat={times_s:[0,60,120,180],outward_w:{f1:[0.5,0.8,0.9]},conditions_w:{bc7:[0.5,0.8,0.9]},interfaces:{},
 bodies:{body3:{generated_w:1.379,volume_mm3:5000,stored_j:[100,180,240,280],minimum_k:[293.15,294,295,296],maximum_k:[293.15,295,297,298.5]}},
 balance_w:[1e-9,2e-9,1e-9],level_error_k:1e-8};
const joule={result:'cad-joule-v1',run:'r7',study:'study9',values:{electric:electric.electric,heat},field:{saved_s:[0,120,180]}};
const el={result:'cad-electric-v1',run:'r8',study:'study8',values:electric.electric};

test('heat and electric values are read by record kind',()=>{
 assert.equal(R.heatValues(joule),heat);assert.equal(R.electricValues(joule),electric.electric);
 assert.equal(R.heatValues(el),null);assert.equal(R.electricValues(el),electric.electric);
 assert.equal(R.isTransientRecord(joule),true);assert.equal(R.isTransientRecord(el),false);
 assert.deepEqual(R.savedTimes(joule),[0,120,180]);
 assert.equal(R.heatValues({result:'cad-steady-heat-v3',values:{}}),null);
});

test('series over intervals (sampled at their ends) and over the grid',()=>{
 assert.deepEqual(R.rateSeries(joule),{bc7:[[60,0.5],[120,0.8],[180,0.9]]});
 assert.deepEqual(R.rateSeries(joule,{faces:true}),{f1:[[60,0.5],[120,0.8],[180,0.9]]});
 assert.deepEqual(R.bodySeries(joule,'maximum_k'),{body3:[[0,293.15],[60,295],[120,297],[180,298.5]]});
});

test('the rows at one time: bodies at t_i, conditions over the interval ending there',()=>{
 const start=R.transientRowsAt(joule,0);
 assert.deepEqual([start.time,start.conditions,start.balance_w],[0,[],null],'the initial state has no rates');
 const at=R.transientRowsAt(joule,2);
 assert.deepEqual(at.bodies,[{body:'body3',minimum_k:295,maximum_k:297,stored_j:240,generated_w:1.379}]);
 assert.deepEqual(at.conditions,[{condition:'bc7',w:0.8}]);assert.equal(at.balance_w,2e-9);
 assert.equal(R.transientRowsAt(joule,99).index,3,'clamped to t_end');
});

test('a two-electrode study gives its resistance as derived text, matching L / (σ A)',()=>{
 const r=R.resistance(el);
 assert.ok(Math.abs(r.ohms-Rbar)<1e-12*Rbar,'R = ΔV / I');
 assert.equal(r.en,'Resistance between bc5 and bc6: 34.4828 µΩ (0.00689655 V / 200 A, derived from the run)');
 assert.match(r.ko,/bc5·bc6 사이 저항: 34\.4828 µΩ/);
 const rows=R.electricRows(el);
 assert.deepEqual(rows.conditions.map(c=>c.condition),['bc5','bc6']);
 assert.ok(Math.abs(rows.bodies[0].joule_w-I*I*Rbar)<1e-12,'I² R');
 const three={...el,values:{...el.values,conditions:{...el.values.conditions,bc9:{a:0,v:1}}}};
 assert.equal(R.resistance(three),null,'only for exactly two electrodes');
 assert.equal(R.resistance({...el,values:{...el.values,conditions:{bc5:{a:0,v:0},bc6:{a:0,v:1}}}}),null,'no current, no resistance');
});

test('the maps a record keeps: the temperature at each saved time and the potential, with their ranges',()=>{
 const surface={origin_m:[0,0,0],unit:'mm',faces:[],positions:'p',indices:'i',triangle_faces:'f',temperature:['t0','t1','t2'],potential:'v',
  temperature_min:{value:300,unit:'K'},temperature_max:{value:310,unit:'K'}};
 const rec={...joule,maps:'kept',surface};
 assert.deepEqual(R.recordMaps(rec).map(m=>[m.key,m.en]),[['temperature:0','Temperature at t = 0 s'],['temperature:1','Temperature at t = 2 min'],['temperature:2','Temperature at t = 3 min'],['potential','Potential']]);
 const t1=R.mapSurface(rec,'temperature:1');
 assert.deepEqual([t1.temperature,t1.temperature_min.value,t1.temperature_max.value,t1.potential],['t1',300,310,undefined],'one colour range over the whole run');
 const v=R.mapSurface(rec,'potential');
 assert.deepEqual([v.temperature,v.temperature_min,v.temperature_max],['v',{value:0,unit:'V'},{value:I*Rbar,unit:'V'}],'the conducting bodies\' potential range');
 assert.equal(R.mapSurface(rec,'temperature:9'),null);
 assert.deepEqual(R.recordMaps({...rec,maps:'dropped'}),[],'no maps when the record keeps none');
 assert.deepEqual(R.recordMaps({...el,maps:'kept',surface:{potential:'v'}}).map(m=>m.key),['potential']);
});
