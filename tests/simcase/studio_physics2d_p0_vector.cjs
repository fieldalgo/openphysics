// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Studio's 2D physics page shell, a vector field given per triangle (pre-registered 2026-12-22, S3; a Darcy velocity
// is constant on each triangle): the record check counts one value per triangle, the probe and vectorAt read the
// triangle's value, the arrows take their lengths from it and stay inside the mesh, and a streamline in a uniform
// field is straight. A P1 or P2 record reads as before.
const test=require('node:test');
const assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
let P;
test.before(async()=>{P=await import(root+'workspace-physics2d.mjs');});
const b64=(Array,values)=>Buffer.from(new Array(values).buffer).toString('base64');
// the square [0, 2] × [0, 1] in four triangles: (0,1,4) (1,2,4)… a fan around the centre node 4
function record(vectors,interpolation='p0'){
 const nodes=[0,0,2,0,2,1,0,1,1,0.5],tri=[0,1,4,1,2,4,2,3,4,3,0,4];
 return {result:P.RECORD,run:'p2d-test',adapter:'scalar-test',kind:'test.scalar2d',document:{physics:{s:{type:'test.scalar2d'}}},
  mesh:{nodes:b64(Float64Array,nodes),node_count:5,triangles:b64(Uint32Array,tri),triangle_count:4,
   boundary:{south:b64(Uint32Array,[0,1]),east:b64(Uint32Array,[1,2]),north:b64(Uint32Array,[2,3]),west:b64(Uint32Array,[3,0])}},
  fields:[{name:'p',title:'p',unit:'Pa',where:'nodes',values:b64(Float32Array,[0,1,1,0,0.5])}],default_field:'p',values:[],
  vector:{name:'q',title:'q',unit:'m/s',interpolation,components:['x','y'],values:b64(Float32Array,vectors)}};
}

test('S3: the record check counts one vector per triangle',()=>{
 assert.ok(P.checkRecord(record([1,0,1,0,1,0,1,0])));
 assert.throws(()=>P.checkRecord(record([1,0,1,0,1,0,1,0,1,0])),/vector field has 10 values, not 8\./);
 assert.throws(()=>P.checkRecord(record([1,0,1,0,1,0,1,0],'p1')),/vector field has 8 values, not 10\./);
});

test('S3: vectorAt and the probe read the triangle\'s value',()=>{
 const r=record([1,0,0,2,-1,0,0,-2]);
 assert.deepEqual(P.vectorAt(r,[1,0.1]),[1,0]);          // the south triangle
 assert.deepEqual(P.vectorAt(r,[1.9,0.5]),[0,2]);        // the east one
 assert.deepEqual(P.vectorAt(r,[1,0.9]),[-1,0]);         // the north one
 assert.deepEqual(P.vectorAt(r,[0.1,0.5]),[0,-2]);       // the west one
 assert.equal(P.vectorAt(r,[3,0.5]),null);
 assert.match(P.probeText(r,'p',[1,0.1]),/; q = \(1, 0\) m\/s at x = 1 m, y = 0\.1 m$/);
});

test('S3: arrows take their lengths from the triangles and stay inside the mesh',()=>{
 const r=record([1,0,0,2,-1,0,0,-2]),tr=P.makeTransform(P.meshOf(r).domain,400,200,{margin:0});
 const arrows=P.arrowsOf(r,tr,20);
 assert.ok(arrows.length>10);
 const longest=Math.max(...arrows.map(a=>a.length));
 for(const a of arrows){
  const v=P.vectorAt(r,a.world),speed=Math.hypot(v[0],v[1]);
  assert.ok(Math.abs(a.length-20*speed/Math.max(...arrows.map(b=>b.speed)))<1e-9);
  assert.ok(P.locate(P.meshOf(r),a.tipWorld));
 }
 assert.ok(longest<=20+1e-9);
});

test('S3: a streamline in a uniform field is straight and stops at the wall',()=>{
 const r=record([1,0,1,0,1,0,1,0]),line=P.streamline(r,[0.1,0.3]);
 assert.equal(line.stopped,'wall');
 for(const [,y] of line.points)assert.ok(Math.abs(y-0.3)<1e-12);
 assert.ok(line.points.at(-1)[0]>2-line.step&&line.points.at(-1)[0]<2);   // the last step's point lies within a step of the wall
});

test('a P1 vector reads as before (linear in the triangle)',()=>{
 const r=record([0,0,2,0,2,0,0,0,1,0],'p1');
 assert.deepEqual(P.vectorAt(r,[1,0.5]),[1,0]);
});
