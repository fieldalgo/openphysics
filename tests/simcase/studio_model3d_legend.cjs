// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The colour bar's title and unit (workspace-model3d-legend.mjs), walked over every run record format of the 3D page.
// Checks:
//  L1  every field each kind colours by is named with its own title and unit;
//  L2  a unit of K is a temperature's only: a surface without a field is the temperature only for a kind that has
//      one, and every other kind's surface without a field, any field its list does not name, and any field of a
//      record format with no list are "no unit known", never a temperature in K;
//  L3  a cut answer keeps the server's unit; one without a unit takes its field's, else "no unit known".
const {test,before}=require('node:test');const assert=require('node:assert/strict');
const fs=require('node:fs');const path=require('node:path');
const STATIC='../../packages/simcase/src/simcase/studio/static/';
let L,S;
before(async()=>{L=await import(STATIC+'workspace-model3d-legend.mjs');S=await import(STATIC+'workspace-model3d-session.mjs');});
// every record format the 3D page keeps: the session module's *_RECORD names (a new kind adds its name there)
const formats=()=>Object.entries(S).filter(([k,v])=>/_RECORD$/.test(k)&&typeof v==='string').map(([,v])=>v);
// a record whose field menu depends on its document (explicit dynamics: the contact force only with contact)
const explicitDoc={physics:{solid:{type:'mechanics.explicit_dynamics3d',contact:{floor:{boundary:'z0'}}}}};
const recordOf=result=>({result,document:result==='mechanics-explicit-dynamics3d-run-v1'?explicitDoc:{physics:{}}});
const isTemperature=q=>q.field==='temperature'||q.field==='temperature_change';      // the second: a reduced heat model's, per unit input

test('L1: every field each kind colours by is named with its own title and unit',()=>{
 const seen=formats();assert.ok(seen.length>=24,String(seen.length));   // 24 when written
 for(const f of [undefined,...seen]){const rec=f?recordOf(f):{};
  for(const q of L.quantitiesFor(rec)){const l=L.legendOf(rec,q.field);
   assert.equal(l.title,q.title,`${f}: ${q.field}`);assert.ok(l.unit&&l.unit!==L.NO_UNIT,`${f}: ${q.field}`);
   if(l.unit==='K')assert.ok(isTemperature(q),`${f}: ${q.field} in K`);}}
 assert.equal(L.legendOf(recordOf('mechanics-explicit-dynamics3d-run-v1'),'contact_force_magnitude').unit,'N');
});

test('L2: K is a temperature\'s only; anything a kind does not name is "no unit known"',()=>{
 for(const f of [undefined,...formats()]){const rec=f?recordOf(f):{},hasT=L.quantitiesFor(rec).some(q=>q.field==='temperature');
  const bare=L.legendOf(rec,undefined);
  if(hasT)assert.equal(bare.unit,'K',String(f));
  else{assert.equal(bare.unit,L.NO_UNIT,String(f));assert.doesNotMatch(bare.title,/temperature/i,String(f));}
  const odd=L.legendOf(rec,'not_a_field');
  assert.equal(odd.unit,L.NO_UNIT,String(f));assert.equal(odd.title,'Surface values (not_a_field)',String(f));}
 const none=L.legendOf({result:'a-kind-with-no-list-v1'},'displacement_magnitude');
 assert.deepEqual([none.title,none.unit],['Surface values (displacement_magnitude)',L.NO_UNIT]);
 assert.equal(L.legendOf({result:'a-kind-with-no-list-v1'},undefined).unit,L.NO_UNIT);
});

test('L3: a cut keeps the server\'s unit; one without takes its field\'s, else "no unit known"',()=>{
 const ex=recordOf('mechanics-explicit-dynamics3d-run-v1'),range=u=>({temperature_min:{value:1,...(u?{unit:u}:{})},temperature_max:{value:2,...(u?{unit:u}:{})}});
 assert.equal(L.withCutUnit({field:'velocity_magnitude',...range('m/s')},ex).temperature_min.unit,'m/s');
 const v=L.withCutUnit({field:'velocity_magnitude',...range()},ex);
 assert.deepEqual([v.temperature_min.unit,v.temperature_max.unit],['m/s','m/s']);
 assert.equal(L.withCutUnit({...range()},ex).temperature_min.unit,L.NO_UNIT);
 assert.equal(L.withCutUnit({...range()},{result:'thermal-steady3d-run-v1'}).temperature_min.unit,'K');
});
