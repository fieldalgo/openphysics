// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Studio's 2D physics page shell: a record over frequency that keeps fields at some of its frequencies
// (steps.fields_at, an acoustics record) names its colour range by frequencies, not instants, in English and Korean:
// over the kept frequencies, none at a frequency without a value, and none below the first kept frequency.
const test=require('node:test');
const assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
let P;
test.before(async()=>{P=await import(root+'workspace-physics2d.mjs');});
const b64=(Array,values)=>Buffer.from(new Array(values).buffer).toString('base64');
const MESH={nodes:b64(Float64Array,[0,0,1,0,0,1]),node_count:3,triangles:b64(Uint32Array,[0,1,2]),triangle_count:1,boundary:{}};
function record(){
 // fields at frequencies 1 and 3 of 4; the top level holds frequency 3's
 const q=[[10,20,30],[-5,0,5]];
 return {result:P.RECORD,run:'p2d-1',adapter:'acoustics2d',kind:'acoustics.thermoviscous2d',
  document:{openphysics:'0.3',name:'duct',physics:{duct:{type:'acoustics.thermoviscous2d'}}},mesh:MESH,
  fields:[{name:'q',title:'|p|',unit:'Pa',where:'nodes',values:b64(Float32Array,q[1]),scale:30}],
  default_field:'q',vector:null,values:[['n',3,null]],balance:null,frequency:{values:[100,200,300,400],unit:'Hz'},
  steps:{fields:{q:q.map(v=>b64(Float32Array,v))},values:[0,1,2,3].map(k=>[['n',k,null]]),fields_at:[1,3]}};
}
const ko=(key,vars={})=>P.STRINGS.ko[key].replace(/\{(\w+)\}/g,(_,k)=>String(vars[k]??''));

test('over the kept frequencies the colour range says frequencies',()=>{
 const rec=record();
 assert.equal(P.axisOf(rec),'frequency');
 const m=P.fieldModel(P.atInstant(rec,3),'q');
 assert.deepEqual([m.min,m.max],[-5,30]);
 assert.equal(m.rangeNote,'Colour range over the 2 kept frequencies: -5 to 30 Pa');
 assert.equal(P.words('range_kept_frequencies',{n:2}),'over the 2 kept frequencies');
 assert.equal(ko('range_kept_frequencies',{n:2}),'남긴 2개 주파수 전체');
 assert.equal(ko('range_note_kept_frequencies',{n:2,min:-5,max:30,unit:'Pa'}),'남긴 2개 주파수 전체의 색 범위: -5–30 Pa');
});

test('below the first kept frequency there is no range, and the line says frequency',()=>{
 const m=P.fieldModel(P.atInstant(record(),0),'q',{range:'instant'});
 assert.equal(m.none,true);
 assert.equal(m.rangeNote,'Colour range at this frequency: none (no fields are kept at or below this frequency)');
 assert.equal(ko('range_note_unkept_frequency'),'이 주파수의 색 범위: 없음(이 주파수까지 남긴 장이 없음)');
});

test('at a kept frequency without a value the line says frequency',()=>{
 const rec=record();
 rec.steps.fields.q[0]=b64(Float32Array,[NaN,NaN,NaN]);
 const m=P.fieldModel(P.atInstant(rec,1),'q',{range:'instant'});
 assert.equal(m.none,true);
 assert.equal(m.rangeNote,'Colour range at this frequency: none (|p| has no value at this frequency)');
 assert.equal(ko('range_note_none_frequency',{field:'|p|'}),'이 주파수의 색 범위: 없음(|p|: 이 주파수에는 값이 없음)');
});

test('every frequency word is in both languages',()=>{
 for(const key of ['range_kept_frequencies','range_note_kept_frequencies','range_note_none_frequency','range_note_unkept_frequency']){
  assert.notEqual(P.words(key,{n:1,min:0,max:1,unit:'Pa',field:'f'}),key,key);
  assert.notEqual(ko(key,{n:1,min:0,max:1,unit:'Pa',field:'f'}),P.words(key,{n:1,min:0,max:1,unit:'Pa',field:'f'}),key);
 }
});
