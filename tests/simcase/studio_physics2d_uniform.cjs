// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The 2D physics page's flat fields (review, 2026-12-23): a field whose range is at most 1e-12 of its scale is drawn
// in one colour. It is zero to round-off only when its size is that small too (a flow's u_y); a field that is the same
// non-zero value everywhere (a uniform doping's carrier density) is uniform and reads its value.
const test=require('node:test');
const assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
let P;
test.before(async()=>{P=await import(root+'workspace-physics2d.mjs');});
const b64=(Array,values)=>Buffer.from(new Array(values).buffer).toString('base64');
function record(values,{scale,log=false}){
 const f={name:'n',title:'n',unit:'m^-3',where:'nodes',values:b64(Float32Array,values),scale};
 if(log)Object.assign(f,{colour:'log',floor:1});
 return {result:P.RECORD,run:'p2d-test',adapter:'scalar-test',kind:'test.scalar2d',document:{},
  mesh:{nodes:b64(Float64Array,[0,0,1,0,0,1]),node_count:3,triangles:b64(Uint32Array,[0,1,2]),triangle_count:1,boundary:{}},
  fields:[f],default_field:'n',values:[]};
}

test('a uniform non-zero field is flat but not zero, and reads its value',()=>{
 for(const log of [false,true]){
  const m=P.fieldModel(record([1e23,1e23,1e23],{scale:1e23,log}),'n');
  assert.equal(m.flat,true);assert.equal(m.zero,false);
  assert.equal(m.flatNote,'n is uniform: 1e+23 m^-3 everywhere (its range is below 1e-12 of its size): drawn in one colour.');
  assert.equal(m.max,Number(new Float32Array([1e23])[0]));
 }
});

test("a field at round-off of the flow's scale is zero, as before",()=>{
 const m=P.fieldModel(record([1e-17,-2e-17,0],{scale:0.01}),'n');
 assert.equal(m.flat,true);assert.equal(m.zero,true);
 assert.match(m.flatNote,/^n is zero to round-off \(\|values\| ≤ 2e-17 m\^-3, below 1e-12 of the flow's scale\)/);
});

test('a field that varies is neither',()=>{
 const m=P.fieldModel(record([1,2,3],{scale:3}),'n');
 assert.equal(m.flat,false);assert.equal(m.zero,false);assert.equal(m.flatNote,'');
});
