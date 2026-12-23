// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Studio's 2D physics page shell, the deformed shape (pre-registered 2026-12-23, S10): a record's `deformation` (x and
// y of a displacement at each node, per step in steps.deformation) draws the outline at x + s·u over the undeformed
// outline. The starting scale draws the largest |u| over the kept steps at 5% of the domain's size; the probe reads
// the undeformed position and u there; a record with a deformation and a vector field is refused (a displacement is not
// drawn as arrows); a record without the key reads as before.
const test=require('node:test');
const assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
let P;
test.before(async()=>{P=await import(root+'workspace-physics2d.mjs');});
const b64=(Array,values)=>Buffer.from(new Array(values).buffer).toString('base64');
// a unit square of two triangles, outline on all four sides; u = (0, -a y) at each node, a per step
const U=a=>[0,0, 0,0, 0,-a, 0,-a];
function record(extra={}){
 return {result:P.RECORD,run:'p2d-test',adapter:'path-test',kind:'test.path2d',document:{physics:{s:{type:'test.path2d'}}},
  mesh:{nodes:b64(Float64Array,[0,0,1,0,0,1,1,1]),node_count:4,triangles:b64(Uint32Array,[0,1,2,1,3,2]),triangle_count:2,
   boundary:{all:b64(Uint32Array,[0,1,1,3,3,2,2,0])}},
  fields:[{name:'u',title:'|u|',unit:'m',where:'nodes',values:b64(Float32Array,[0,0,0.002,0.002]),scale:0.002}],default_field:'u',vector:null,
  deformation:{title:'u',unit:'m',values:b64(Float32Array,U(0.002))},values:[],
  path:{points:[{index:1,load_factor:0.5},{index:2,load_factor:1}]},
  steps:{deformation:[b64(Float32Array,U(0.001)),b64(Float32Array,U(0.002))]},history:null,...extra};
}

test('S10: the starting scale draws the largest |u| over the steps at 5% of the domain',()=>{
 const r=P.checkRecord(record());
 assert.ok(Math.abs(P.deformationScale(r)/(0.05/0.002)-1)<1e-6);       // float32 u
 assert.equal(P.deformationScale(P.atInstant(r,0)),P.deformationScale(r));     // one scale along the slider
});

test('S10: the outline at x + s·u over the undeformed outline, at each step',()=>{
 const r=record(),s=10,first=P.atInstant(r,0),o=P.outlineOf(first,s);
 assert.equal(o.undeformed.length,4);assert.equal(o.deformed.length,4);
 assert.deepEqual(o.undeformed[1],[[1,0],[1,1]]);
 const top=o.deformed[2];                                   // the edge 3-2 at y = 1, moved down by s·0.001
 assert.ok(Math.abs(top[0][1]-(1-s*0.001))<1e-9&&Math.abs(top[1][1]-(1-s*0.001))<1e-9);
 const last=P.outlineOf(P.atInstant(r,1),s).deformed[2];
 assert.ok(Math.abs(last[0][1]-(1-s*0.002))<1e-9);             // the step's own displacement, not another's
 assert.equal(P.outlineOf(r,0).deformed[2][0][1],1);        // s = 0: the undeformed shape
});

test('S10: the probe reads the undeformed position and u there',()=>{
 const r=P.atInstant(record(),1);
 assert.equal(P.probeText(r,'u',[0.25,0.5]),'|u| = 0.001 m; u = (0, -0.001) m (at the undeformed position) at x = 0.25 m, y = 0.5 m');
});

test('S10: a deformation with a vector field, or of the wrong length, is refused; a record without it is as before',()=>{
 assert.throws(()=>P.checkRecord(record({vector:{name:'q',title:'q',unit:'m/s',interpolation:'p1',values:b64(Float32Array,[0,0,0,0,0,0,0,0])}})),/a deformation and a vector field/);
 assert.throws(()=>P.checkRecord(record({deformation:{title:'u',unit:'m',values:b64(Float32Array,[0,0])}})),/deformation has 2 values, not 8/);
 const short=record();short.steps.deformation=short.steps.deformation.slice(1);
 assert.throws(()=>P.checkRecord(short),/deformation has 1 instants, not 2\./);
 const plain=record({deformation:undefined,steps:undefined,path:undefined});
 assert.equal(P.outlineOf(plain,5).deformed,null);
 assert.equal(P.deformationAt(plain,[0.2,0.2]),null);
 assert.equal(P.probeText(plain,'u',[0.25,0.25]),'|u| = 0.0005 m at x = 0.25 m, y = 0.25 m');
});
