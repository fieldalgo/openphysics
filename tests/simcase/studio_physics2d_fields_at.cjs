// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Studio's 2D physics page shell, steps.fields_at (after review of the boundary-layer acoustics page): a record's
// axis lists every instant and its rows, values and balance are given at each; the optional steps.fields_at lists
// the instants that hold fields (steps.fields, steps.vector, steps.deformation are given at those only). The slider
// steps through every instant; at one without fields the map is empty (no paint, no probe value, no arrows) and says
// "the fields of this frequency were not kept"; the rows, the balance and the graph keep its numbers. Without the key
// every instant holds fields, as in every older record. The record check refuses a malformed fields_at in named words.
const test=require('node:test');
const assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
let P;
test.before(async()=>{P=await import(root+'workspace-physics2d.mjs');});
const b64=(Array,values)=>Buffer.from(new Array(values).buffer).toString('base64');
const MESH={nodes:b64(Float64Array,[0,0,1,0,0,1]),node_count:3,triangles:b64(Uint32Array,[0,1,2]),triangle_count:1,boundary:{}};
const balance=k=>({what:'power',unit:'W/m',input:k+1,viscous:k+1,thermal:0,absorbed:0,ratio:0,bound:1e-9});
function record(axis,extra={},stepsExtra={}){
 const values=[0,1,2,3].map(k=>[['f',250*2**k,'Hz']]);
 const steps={fields:{p:[[0,1,2],[3,4,5]].map(v=>b64(Float32Array,v))},values,balance:[0,1,2,3].map(balance),fields_at:[0,3],...stepsExtra};
 return {result:P.RECORD,run:'p2d-test',adapter:'scalar-test',kind:'test.scalar2d',document:{physics:{s:{type:'test.scalar2d'}}},
  mesh:MESH,fields:[{name:'p',title:'|p|',unit:'Pa',where:'nodes',values:steps.fields.p[1]}],default_field:'p',vector:null,
  values:values[3],balance:balance(3),steps,...axis,...extra};
}
const FREQ={frequency:{values:[250,500,1000,2000],unit:'Hz'}};

test('fields_at: the slider steps through every frequency; those with fields show their own, the others none',()=>{
 const r=record(FREQ);
 assert.ok(P.checkRecord(r));
 assert.equal(P.instantsOf(r),4);
 assert.equal(P.instantText(r,1),'f = 500 Hz (frequency 2 of 4)');
 assert.equal(P.keptText(r),'fields kept at 2 of 4 frequencies; the rows, the balance and the graph have every frequency');
 assert.deepEqual(Array.from(P.fieldValues(P.atInstant(r,0),'p')),[0,1,2]);
 assert.deepEqual(Array.from(P.fieldValues(P.atInstant(r,3),'p')),[3,4,5]);
 for(const k of [1,2]){const a=P.atInstant(r,k);
  assert.deepEqual(P.valueRows(a),[['f',`${250*2**k} Hz`]]);            // the rows are this frequency's own
  assert.equal(a.balance.input,k+1);
  const m=P.fieldModel(a,'p');
  assert.equal(m.absent,true);assert.equal(m.absentNote,'the fields of this frequency were not kept');
  const image={width:8,height:8,data:new Uint8ClampedArray(256)},tr=P.makeTransform(P.meshOf(a).domain,8,8,{margin:0});
  assert.equal(P.paintField(image,a,'p',tr),0);                         // an empty map
  assert.ok(image.data.every(x=>x===0));
  assert.match(P.probeText(a,'p',[0.2,0.2]),/^the fields of this frequency were not kept \(/);
  assert.equal(a.vector,null);}
 // the colour range over all frequencies is over those with fields only
 assert.deepEqual([P.fieldModel(P.atInstant(r,0),'p').min,P.fieldModel(P.atInstant(r,0),'p').max],[0,5]);
});

test('fields_at: the words of an instant without fields follow the axis',()=>{
 const time=record({time:{values:[0,1,2,3],unit:'s'}}),sweep=record({sweep:{points:[0,1,2,3].map(i=>({index:i,voltages:{a:i}}))}});
 assert.equal(P.fieldModel(P.atInstant(time,1),'p').absentNote,'the fields of this instant were not kept');
 assert.equal(P.keptText(time),'fields kept at 2 of 4 instants; the rows and values have every instant');
 assert.equal(P.fieldModel(P.atInstant(sweep,2),'p').absentNote,'the fields of this point were not kept');
});

test('fields_at: a record without it reads as before (every instant holds fields)',()=>{
 const r=record({frequency:{values:[250,500],unit:'Hz',of:4}},{},{fields_at:undefined,values:[[['f',250,'Hz']],[['f',500,'Hz']]],balance:[balance(0),balance(1)]});
 delete r.steps.fields_at;
 assert.ok(P.checkRecord(r));
 assert.equal(P.instantsOf(r),2);
 assert.equal(P.keptText(r),'fields kept at 2 of 4 frequencies (evenly spaced); the rows and the graph have every frequency');
 assert.deepEqual(Array.from(P.fieldValues(P.atInstant(r,1),'p')),[3,4,5]);
 assert.equal(P.fieldModel(P.atInstant(r,1),'p').absent,undefined);
});

test('fields_at: a malformed list is refused in named words, and the fields are counted against it',()=>{
 const words=/steps\.fields_at lists the instants that hold fields: whole numbers from 0 to 3, increasing, at least one\./;
 for(const bad of [[],[0,0],[3,0],[0,4],[-1,3],[0.5,3],'0,3',[0,'3']])
  assert.throws(()=>P.checkRecord(record(FREQ,{},{fields_at:bad})),words,JSON.stringify(bad));
 assert.throws(()=>P.checkRecord(record(FREQ,{},{fields_at:[0,1,3]})),/field p has 2 instants, not 3\./);
 assert.throws(()=>P.checkRecord(record(FREQ,{},{values:[[['f',250,'Hz']]]})),/values has 1 instants, not 4\./);
});
