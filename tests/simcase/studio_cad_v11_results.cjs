// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD stage 6b structural results in Studio (cad_document_v11.md section 10), from a record alone. The
// records here are written by hand in the shape section 10 gives, for a two-element surface whose
// values are known; they test Studio's reading, not a solve (the server's example records are read by
// Studio's reader).
const test=require('node:test'),assert=require('node:assert/strict');
const base='../../packages/simcase/src/simcase/studio/static/';
let T;
test.before(async()=>{T=await import(base+'workspace-cad-structure-results.mjs');});

const f32=a=>Buffer.from(new Float32Array(a).buffer).toString('base64');
const back=b=>Array.from(new Float32Array(Uint8Array.from(Buffer.from(b,'base64')).buffer));
const doc={format:'openphysics-cad',version:11,name:'Bar',unit:'mm',next_id:20,files:[],workplanes:[],commands:[],materials:[],bodies:[],interfaces:[],
 conditions:[{id:'bc5',kind:'fixed',faces:['a'],unresolved:[]},{id:'bc6',kind:'symmetry',faces:['b'],unresolved:[]},{id:'bc7',kind:'force',fx:0,fy:-500,fz:0,faces:['c'],unresolved:[]}],
 studies:[{id:'study10',name:'Tip load',kind:'structural'},{id:'study11',name:'Hot',kind:'thermo_structural',reference_kelvin:293.15,heat:'study12'},
  {id:'study12',name:'Warm-up',kind:'transient_heat',initial_kelvin:293.15,time:{end_s:120,steps:60}}]};
// a 0.1 m bar's surface: four vertices, the far end moved 1 mm down
const surface={positions:f32([0,0,0, 0.1,0,0, 0.1,0.01,0, 0,0.01,0]),indices:Buffer.from(new Uint32Array([0,1,2,0,2,3]).buffer).toString('base64'),
 displacement:f32([0,0,0, 0,-0.001,0, 0,-0.001,0, 0,0,0]),von_mises:f32([3e7,1e6,1e6,3e7]),principal_max:f32([2e7,1e6,1e6,2e7]),principal_min:f32([-2e7,-1e6,-1e6,-2e7]),
 von_mises_min:{value:1e6,unit:'Pa'},von_mises_max:{value:3e7,unit:'Pa'},principal_min_min:{value:-2e7,unit:'Pa'},principal_max_max:{value:2e7,unit:'Pa'}};
const structure={reactions_n:{bc5:[0,480,0],bc6:[0,20,0]},loads_n:{bc7:[0,-500,0]},force_balance_n:[0,1e-10,0],
 overlaps:{'~body3|body8':{max_overlap_mm:0.0042},'~body3|body9':{max_overlap_mm:0}},
 bodies:{body3:{volume_mm3:1e4,max_displacement_mm:1,max_von_mises_pa:3e7,min_principal_pa:-2e7,max_principal_pa:2e7,strain_energy_j:0.125}},
 load_work_j:0.25,stress_work_j:0.25000000001};
const record={result:'cad-structural-v1',run:'run1',document:doc,study:'study10',maps:'kept',values:structure,surface};
const thermo={...record,run:'run2',study:'study11',values:{heat:{times_s:[0,120]},structure:{...structure,load_time_s:120}},
 surface:{...surface,temperature:f32([350,300,300,350]),temperature_min:{value:300,unit:'K'},temperature_max:{value:350,unit:'K'}}};

test('the values of a structural and of a thermo-structural record',()=>{
 assert.equal(T.isStructuralRecord(record),true);
 assert.equal(T.structureValues(record),structure);
 assert.equal(T.structureHeat(record),null);
 assert.deepEqual(T.structureValues(thermo).load_time_s,120);
 assert.deepEqual(T.structureHeat(thermo),{times_s:[0,120]});
 assert.equal(T.structureValues({result:'cad-joule-v1',values:{}}),null);
});

test('reactions per support and loads, with kinds and sizes',()=>{
 const {reactions,loads}=T.forceRows(record);
 assert.deepEqual(reactions.map(r=>[r.condition,r.kind,r.magnitude]),[['bc5','fixed',480],['bc6','symmetry',20]]);
 assert.deepEqual(loads.map(r=>[r.condition,r.kind,r.magnitude]),[['bc7','force',500]]);
 assert.equal(T.forceText([0,-500,0]),'(0, −500, 0) N · 500 N');
 assert.equal(T.forceText([0,-1.958e-13,0]),'(0, −1.958e−13, 0) N · 1.958e−13 N','every minus sign, the exponent too');
});

test('the balance and work checks as the record states them',()=>{
 const c=T.structureChecks(record);
 assert.deepEqual(c.balance_n,[0,1e-10,0]);
 assert.ok(Math.abs(c.balance_rel-1e-10/1000)<1e-20,String(c.balance_rel));
 assert.ok(Math.abs(c.work_rel-4e-11)<1e-15,String(c.work_rel));
});

test('bodies, overlaps and the load time',()=>{
 assert.deepEqual(T.bodyRows(record)[0].body,'body3');
 assert.deepEqual(T.overlapRows(record),[{tag:'~body3|body8',bodies:['body3','body8'],max_overlap_mm:0.0042},{tag:'~body3|body9',bodies:['body3','body9'],max_overlap_mm:0}]);
 assert.equal(T.loadTimeText(record),null);
 assert.deepEqual(T.loadTimeText(thermo),{en:'Loaded by the temperature of its heat solve at t = 2 min (the end time).',ko:'열해석의 t = 2 min(끝 시각) 온도가 하중입니다.'});
 assert.match(T.loadTimeText({...thermo,values:{heat:{},structure:{...structure,load_time_s:null}}}).en,/steady temperature/);
});

test('units that read: stresses and small lengths',()=>{
 assert.equal(T.stressText(3e7),'30 MPa');
 assert.equal(T.stressText(-4500),'−4.5 kPa');
 assert.equal(T.stressText(2.1e9),'2.1 GPa');
 assert.equal(T.lengthMm(1),'1 mm');
 assert.equal(T.lengthMm(0.0042),'4.2 µm');
 assert.equal(T.lengthMm(4.2e-7),'0.42 nm');
});

test('maps: von Mises first, principal stresses over one range, the displacement, the load temperature',()=>{
 assert.deepEqual(T.structureMaps(record).map(m=>m.key),['von_mises','principal_max','principal_min','displacement']);
 assert.deepEqual(T.structureMaps(thermo).map(m=>m.key),['von_mises','principal_max','principal_min','displacement','temperature']);
 assert.deepEqual(T.structureMaps({...record,maps:'not kept'}),[]);
 const s=T.structureSurface(record,'principal_min',0);
 assert.deepEqual([s.temperature_min,s.temperature_max],[{value:-2e7,unit:'Pa'},{value:2e7,unit:'Pa'}]);
 assert.equal(T.structureSurface(record,'principal_max',0).temperature_min.value,-2e7,'both principal maps share one range');
 const d=T.structureSurface(record,'displacement',0);
 assert.deepEqual(back(d.temperature).map(x=>Math.round(x*1e6)/1e6),[0,1,1,0],'the size in mm');
 assert.equal(d.temperature_max.value>0.999&&d.temperature_max.value<1.001,true);
 assert.equal(T.structureSurface(record,'temperature'),null,'a structural run keeps no temperature');
 assert.equal(T.structureSurface(thermo,'temperature').temperature_max.unit,'K');
 for(const k of ['displacement','von_mises','principal_max','principal_min','von_mises_min'])assert.equal(Object.hasOwn(s,k),false,k);
});

test('the deformed shape: an automatic scale draws the largest displacement as 5 % of the model',()=>{
 const {umax,diagonal}=T.surfaceSize(record);
 assert.ok(Math.abs(umax-0.001)<1e-9);
 assert.ok(Math.abs(diagonal-Math.hypot(0.1,0.01))<1e-7);
 assert.equal(T.autoScale(record),Number((0.05*Math.hypot(0.1,0.01)/0.001).toPrecision(2)));
 const s=T.structureSurface(record,'von_mises',10);
 const p=back(s.positions),r=back(s.rest_positions);
 assert.ok(Math.abs(p[4]-(-0.01))<1e-7,'the far end moved by 10 × 1 mm');
 assert.deepEqual(r,back(surface.positions),'the undeformed positions are kept');
 const still={...record,surface:{...surface,displacement:f32(new Array(12).fill(0))}};
 assert.equal(T.autoScale(still),0,'nothing moves');
});
