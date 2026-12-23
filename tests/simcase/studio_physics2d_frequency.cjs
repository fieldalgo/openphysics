// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Studio's 2D physics page shell, S15 (pre-registered 2026-12-23, the boundary-layer acoustics page): a record may
// have a frequency axis, `frequency` {values, unit, of?}, with `steps` per frequency, read by the same slider as a
// time axis. instantsOf, atInstant, instantText and frequencyText ("f = 500 Hz (frequency 2 of 4)"), axisOf ('frequency'), the kept note ("fields kept at n of
// m frequencies") and the colour range over all frequencies or this one work on it. A record has at most one axis,
// and the record check refuses a malformed frequency in named words. A record with time or a sweep reads as before.
const test=require('node:test');
const assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
let P;
test.before(async()=>{P=await import(root+'workspace-physics2d.mjs');});
const b64=(Array,values)=>Buffer.from(new Array(values).buffer).toString('base64');
function record(extra={}){
 const steps={fields:{p:[[0,1,2],[3,4,5],[1,1,9]].map(v=>b64(Float32Array,v))},values:[[['f',250,'Hz']],[['f',500,'Hz']],[['f',1000,'Hz']]]};
 return {result:P.RECORD,run:'p2d-test',adapter:'scalar-test',kind:'test.scalar2d',document:{physics:{s:{type:'test.scalar2d'}}},
  mesh:{nodes:b64(Float64Array,[0,0,1,0,0,1]),node_count:3,triangles:b64(Uint32Array,[0,1,2]),triangle_count:1,boundary:{}},
  fields:[{name:'p',title:'|p|',unit:'Pa',where:'nodes',values:steps.fields.p[2]}],default_field:'p',vector:null,
  values:steps.values[2],frequency:{values:[250,500,1000],unit:'Hz',of:5},steps,...extra};
}

test('S15: the slider reads a frequency axis: count, label, kept note, each frequency its fields and values',()=>{
 const r=record();
 assert.ok(P.checkRecord(r));
 assert.equal(P.instantsOf(r),3);
 assert.equal(P.instantText(r,1),'f = 500 Hz (frequency 2 of 3)');
 assert.equal(P.keptText(r),'fields kept at 3 of 5 frequencies (evenly spaced); the rows and the graph have every frequency');
 assert.equal(P.keptText(record({frequency:{values:[250,500,1000],unit:'Hz'}})),'');
 const a=P.atInstant(r,1);
 assert.deepEqual(Array.from(P.fieldValues(a,'p')),[3,4,5]);
 assert.deepEqual(P.valueRows(a),[['f','500 Hz']]);
 assert.equal(P.axisOf(r),'frequency');
 assert.equal(P.frequencyText(r,2),'f = 1000 Hz (frequency 3 of 3)');
});

test('S15: the colour range is over all frequencies or this one, and its note says which',()=>{
 const r=record(),a=P.atInstant(r,1);
 const all=P.fieldModel(a,'p'),one=P.fieldModel(a,'p',{range:'instant'});
 assert.deepEqual([all.min,all.max],[0,9]);
 assert.deepEqual([one.min,one.max],[3,5]);
 assert.equal(all.rangeNote,'Colour range over all 3 frequencies: 0 to 9 Pa');
 assert.equal(one.rangeNote,'Colour range at this frequency: 3 to 5 Pa');
});

test('S15: one axis only, and a frequency is a list of numbers above 0 with a unit',()=>{
 assert.throws(()=>P.checkRecord(record({path:{points:[1,2,3].map(i=>({index:i,load_factor:i/3}))}})),/has one axis: a time axis, a sweep, a load path or a frequency, not two\./);
 assert.throws(()=>P.checkRecord(record({time:{values:[0,1,2],unit:'s'}})),/has one axis: a time axis, a sweep, a load path or a frequency, not two\./);
 for(const bad of [{values:[],unit:'Hz'},{values:[250,0,1000],unit:'Hz'},{values:[250,500,1000]},{values:[250,NaN,1]}])
  assert.throws(()=>P.checkRecord(record({frequency:bad})),/frequency gives its frequencies \(numbers above 0\) and their unit\./);
 const short=record();short.steps.fields.p=short.steps.fields.p.slice(1);
 assert.throws(()=>P.checkRecord(short),/field p has 2 instants, not 3\./);
});

test('S15: a time record and a sweep record read as before',()=>{
 const t=record({frequency:undefined,time:{values:[0,0.5,1],unit:'s'}});
 assert.ok(P.checkRecord(t));
 assert.equal(P.instantText(t,1),'t = 0.5 s (instant 2 of 3)');
 assert.equal(P.axisOf(t),'time');
 assert.equal(P.fieldModel(P.atInstant(t,1),'p').rangeNote,'Colour range over all 3 instants: 0 to 9 Pa');
 const s=record({frequency:undefined,sweep:{points:[0,1,2].map(i=>({index:i,voltages:{a:i/10}}))}});
 assert.ok(P.checkRecord(s));
 assert.equal(P.axisOf(s),'sweep');
 assert.equal(P.axisOf(record({frequency:undefined,steps:undefined})),null);
 assert.equal(P.fieldModel(P.atInstant(s,1),'p').rangeNote,'Colour range over all 3 points: 0 to 9 Pa');
});
