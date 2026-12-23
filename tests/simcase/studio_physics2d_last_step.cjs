// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Studio's 2D physics page shell, a field given at the last step only (pre-registered 2026-12-23, S14):
// fields[].last_step_only (the contact kind's strain and stresses). At another step the map draws nothing and its line
// says "σ_vM is given at the last step only"; the probe says the same; the colour range is the last step's. At the last
// step, and in a record without the key, the field reads as before.
const test=require('node:test');
const assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
let P;
test.before(async()=>{P=await import(root+'workspace-physics2d.mjs');});
const b64=(Array,values)=>Buffer.from(new Array(values).buffer).toString('base64');
function record(last=true){
 const u=[[0,0,0],[1,2,3],[2,4,6]].map(v=>b64(Float32Array,v));
 return {result:P.RECORD,run:'p2d-test',adapter:'path-test',kind:'test.path2d',document:{physics:{s:{type:'test.path2d'}}},
  mesh:{nodes:b64(Float64Array,[0,0,1,0,0,1,1,1]),node_count:4,triangles:b64(Uint32Array,[0,1,2,1,3,2]),triangle_count:2,boundary:{}},
  fields:[{name:'u',title:'|u|',unit:'m',where:'nodes',values:b64(Float32Array,[2,4,6,8]),scale:8},
   {name:'vm',title:'σ_vM',unit:'Pa',where:'triangles',values:b64(Float32Array,[5,9]),scale:9,...(last?{last_step_only:true}:{})}],
  default_field:'u',vector:null,values:[],path:{points:[1,2,3].map(i=>({index:i,load_factor:i/3}))},
  steps:{fields:{u:[...u.slice(0,2),b64(Float32Array,[2,4,6,8])].map((x,i)=>i<2?b64(Float32Array,[i,i,i,i]):x)}},history:null};
}

test('S14: at an earlier step the field is absent: not drawn, its line and the probe say so, the range is the last step\'s',()=>{
 const r=record(),a=P.atInstant(r,0),m=P.fieldModel(a,'vm');
 assert.equal(m.absent,true);
 assert.equal(m.absentNote,'σ_vM is given at the last step only');
 assert.equal(m.min,5);assert.equal(m.max,9);
 assert.equal(P.fieldModel(a,'vm',{range:'instant'}).max,9);
 const image={width:8,height:8,data:new Uint8ClampedArray(256)},tr=P.makeTransform(P.meshOf(r).domain,8,8,{margin:0});
 assert.equal(P.paintField(image,a,'vm',tr),0);
 assert.ok(image.data.every(v=>v===0));
 assert.equal(P.probeText(a,'vm',[0.2,0.2]),'σ_vM is given at the last step only (at x = 0.2 m, y = 0.2 m)');
 assert.match(P.probeText(a,'u',[0.2,0.2]),/^\|u\| = 0 m at/);          // a field of every step reads its value
});

test('S14: at the last step, and without the key, the field reads as before',()=>{
 const r=record(),last=P.atInstant(r,2),m=P.fieldModel(last,'vm');
 assert.equal(m.absent,undefined);assert.equal(m.absentNote,undefined);
 const image={width:8,height:8,data:new Uint8ClampedArray(256)},tr=P.makeTransform(P.meshOf(r).domain,8,8,{margin:0});
 assert.ok(P.paintField(image,last,'vm',tr)>0);
 assert.match(P.probeText(last,'vm',[0.2,0.2]),/^σ_vM = 5 Pa at/);
 const plain=record(false),early=P.atInstant(plain,0);
 assert.equal(P.fieldModel(early,'vm').absent,undefined);
 assert.match(P.probeText(early,'vm',[0.2,0.2]),/^σ_vM = 5 Pa at/);
});
