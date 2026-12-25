// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// A field's own colour range on the 2D page: a record field may give `range: [lo, hi]` (a liquid fraction: 0 to 1);
// the map then spans it whatever the values shown (a uniform field is not drawn flat), the note says it is fixed,
// and the record check refuses a range that is not two numbers in order. A field without it is drawn as before.
const test=require('node:test');
const assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
let P;
test.before(async()=>{P=await import(root+'workspace-physics2d.mjs');});
const b64=(Array,values)=>Buffer.from(new Array(values).buffer).toString('base64');
function record(values,range){
 return {result:P.RECORD,run:'p2d-test',adapter:'scalar-test',kind:'test.scalar2d',document:{physics:{s:{type:'test.scalar2d'}}},
  mesh:{nodes:b64(Float64Array,[0,0,1,0,1,1,0,1]),node_count:4,triangles:b64(Uint32Array,[0,1,2,0,2,3]),triangle_count:2,boundary:{}},
  fields:[{name:'f',title:'f',unit:'1',where:'nodes',scale:1,values:b64(Float32Array,values),...(range===undefined?{}:{range})}],default_field:'f'};
}

test('a fixed range is the model\'s min and max, and its note says so; without one, the values decide', ()=>{
 const m=P.fieldModel(P.checkRecord(record([0.2,0.3,0.4,0.25],[0,1])),'f');
 assert.equal(m.min,0);assert.equal(m.max,1);assert.equal(m.flat,false);assert.equal(m.range,'fixed');
 assert.equal(m.rangeNote,'Colour range fixed at 0 to 1');
 const free=P.fieldModel(record([0.2,0.3,0.4,0.25]),'f');
 assert.ok(Math.abs(free.min-0.2)<1e-7&&Math.abs(free.max-0.4)<1e-7);assert.equal(free.range,undefined);
});

test('a uniform field with a fixed range is painted at its place in the range, not flat', ()=>{
 const r=record([0.4,0.4,0.4,0.4],[0,1]),tr=P.makeTransform(P.meshOf(r).domain,20,20,{margin:0});
 const image={width:20,height:20,data:new Uint8ClampedArray(20*20*4)};
 assert.ok(P.paintField(image,r,'f',tr)>100);
 const want=P.colourOf(Math.fround(0.4),0,1),i=(10*20+10)*4;
 assert.deepEqual([image.data[i],image.data[i+1],image.data[i+2]],want);
 assert.equal(P.fieldModel(record([0.4,0.4,0.4,0.4]),'f').flat,true);     // without the range: one colour, flat
});

test('the record check refuses a range that is not two numbers, the first below the second', ()=>{
 for(const bad of [[1,0],[0,0],[0],[0,1,2],[0,NaN],'0,1',null])
  assert.throws(()=>P.checkRecord(record([0,0,0,0],bad)),/The record's field f gives a colour range of two numbers, the first below the second\./);
 for(const k of ['range_note_fixed'])assert.ok(/[\uac00-\ud7a3]/.test(P.STRINGS.ko[k]),k);
});

test('a dimensionless field (unit "1") gives its range notes without a unit after the number', ()=>{
 const r=record([0.2,0.3,0.4,0.25],[0,1]);r.fields[0].unit='1';
 assert.equal(P.fieldModel(r,'f').rangeNote,'Colour range fixed at 0 to 1');
 const timed=unit=>{const t={...record([0,1,2,3]),time:{values:[0,1],unit:'s'},steps:{fields:{f:[b64(Float32Array,[0,0,0,1]),b64(Float32Array,[0,1,2,3])]}}};
  t.fields[0].unit=unit;return P.atInstant(P.checkRecord(t),1);};
 assert.equal(P.fieldModel(timed('1'),'f').rangeNote,'Colour range over all 2 instants: 0 to 3');
 assert.equal(P.fieldModel(timed(''),'f').rangeNote,'Colour range over all 2 instants: 0 to 3');
 assert.equal(P.fieldModel(timed('K'),'f').rangeNote,'Colour range over all 2 instants: 0 to 3 K');
});
