// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Studio's 2D physics page shell, a load path (pre-registered 2026-12-23, S13): a record may carry `path`
// {points: [{index, load_factor, translations: {pair: [x, y]}}], of, note} instead of `time` or `sweep`, with `steps`
// as for time. The slider reads "step k of K: load factor f; top moved (x, y) mm"; the kept-steps rule applies; the
// colour range over all steps is the steps'; a record with two axes is refused; an older record reads as before.
const test=require('node:test');
const assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
let P;
test.before(async()=>{P=await import(root+'workspace-physics2d.mjs');});
const b64=(Array,values)=>Buffer.from(new Array(values).buffer).toString('base64');
function record(extra={}){
 const steps={fields:{u:[[0,0,0],[1,2,3],[2,4,6]].map(v=>b64(Float32Array,v))},
  boundary_rows:[[{name:'top',force:0}],[{name:'top',force:-1}],[{name:'top',force:-2}]],values:[[['k',0,null]],[['k',1,null]],[['k',2,null]]]};
 return {result:P.RECORD,run:'p2d-test',adapter:'path-test',kind:'test.path2d',document:{physics:{s:{type:'test.path2d'}}},
  mesh:{nodes:b64(Float64Array,[0,0,1,0,0,1]),node_count:3,triangles:b64(Uint32Array,[0,1,2]),triangle_count:1,boundary:{}},
  fields:[{name:'u',title:'|u|',unit:'m',where:'nodes',values:steps.fields.u[2],scale:6}],default_field:'u',vector:null,
  boundary:{columns:[{key:'force',title:'force',unit:'N/m'}],rows:steps.boundary_rows[2]},values:steps.values[2],
  path:{points:[{index:1,load_factor:0.25,translations:{top:[0,-1e-5]}},{index:10,load_factor:0.5,translations:{top:[1.05e-4,-1e-5]}},
   {index:20,load_factor:1,translations:{top:[0.002,-1e-5]}}],of:20},steps,history:null,...extra};
}

test('S13: each step gives its fields, rows and values, and its words',()=>{
 const r=record();
 assert.ok(P.checkRecord(r));
 assert.equal(P.instantsOf(r),3);
 assert.equal(P.axisOf(r),'path');
 const a=P.atInstant(r,1);
 assert.deepEqual(Array.from(P.fieldValues(a,'u')),[1,2,3]);
 assert.deepEqual(a.boundary.rows,[{name:'top',force:-1}]);
 assert.equal(P.instantText(r,1),'step 10 of 20: load factor 0.5; top moved (0.105, -0.01) mm');
 assert.equal(P.instantText(r,0),'step 1 of 20: load factor 0.25; top moved (0, -0.01) mm');
 assert.equal(P.keptText(r),'fields kept at 3 of 20 steps (evenly spaced); the rows and the values have every step');
 const m=P.fieldModel(a,'u');
 assert.equal(m.min,0);assert.equal(m.max,6);               // the range over every kept step
 assert.equal(m.rangeNote,'Colour range over all 3 steps: 0 to 6 m');
 assert.equal(P.fieldModel(a,'u',{range:'instant'}).rangeNote,'Colour range at this step: 1 to 3 m');
});

test('S13: a path without translations reads its load factor only; a step without kept fields keeps them all',()=>{
 const r=record({path:{points:[{index:1,load_factor:0.5},{index:2,load_factor:1}]},steps:{values:[[['k',0,null]],[['k',1,null]]]}});
 assert.ok(P.checkRecord(r));
 assert.equal(P.instantText(r,1),'step 2 of 2: load factor 1');
 assert.equal(P.keptText(r),'');
});

test('S13: a record with two axes, or a malformed path, is refused; an older record reads as before',()=>{
 assert.throws(()=>P.checkRecord(record({time:{values:[0,1,2],unit:'s'}})),/one axis: a time axis, a sweep or a load path, not two\./);
 assert.throws(()=>P.checkRecord(record({path:{points:[{index:0,load_factor:1}]}})),/load path gives its steps/);
 assert.throws(()=>P.checkRecord(record({path:{points:[{index:1,load_factor:1,translations:{top:[0]}}]}})),/load path gives its steps/);
 const short=record();short.steps.values=short.steps.values.slice(1);
 assert.throws(()=>P.checkRecord(short),/values has 2 instants, not 3\./);
 const older=record({path:undefined,steps:undefined});
 assert.equal(P.axisOf(older),null);assert.equal(P.instantsOf(older),0);assert.equal(P.atInstant(older,0),older);
 assert.equal(P.axisOf({time:{values:[0,1]}}),'time');assert.equal(P.axisOf({sweep:{points:[]}}),'sweep');
});

test('S13: a load path\'s place on the axis is the step\'s load factor, so the history range from the shown step works there',()=>{
 const r=record();
 assert.deepEqual([0,1,2].map(k=>P.axisAt(r,k)),[{value:0.25,unit:'1'},{value:0.5,unit:'1'},{value:1,unit:'1'}]);
 assert.equal(P.axisAt(r,3),null);assert.equal(P.axisAt(r,-1),null);assert.equal(P.axisAt(r,1.5),null);
 // a history without its own x.at is marked at the step's load factor
 const h={title:'reaction',unit:'N/m',x:{values:[0.25,0.5,1],unit:'1'},series:[{name:'top',values:[0,-1,-2]}]};
 assert.equal(P.historyMarkAt(P.historyOf({history:h}),r,1),0.5);
 // a time record reads as before
 const t=record({path:undefined,time:{values:[0,1,2],unit:'s'}});
 assert.deepEqual(P.axisAt(t,2),{value:2,unit:'s'});
});
