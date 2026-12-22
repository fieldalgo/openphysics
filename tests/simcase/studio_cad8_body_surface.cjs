// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The surface of chosen bodies of a steady heat run (workspace-cad-body-surface.mjs): two tetrahedra, one per body,
// sharing a face. Each body alone has its four faces turned outward; both together have six (the shared face is
// inside); the temperatures are the field's at the vertices, and the range is the shown surface's.
const test=require('node:test'),assert=require('node:assert/strict');
const path=require('node:path');
const {pathToFileURL}=require('node:url');
const root=pathToFileURL(path.join(__dirname,'../../packages/simcase/src/simcase/studio/static/')).href;
const b64=(Type,values)=>Buffer.from(new Type(values).buffer).toString('base64');
const read=(Type,text)=>{const b=Buffer.from(text,'base64');return new Type(b.buffer,b.byteOffset,b.byteLength/Type.BYTES_PER_ELEMENT);};
// vertices: the shared face (0, 1, 2) in z = 0, one apex above (3) and one below (4)
const X=[0,0,0, 1,0,0, 0,1,0, 0.2,0.2,1, 0.2,0.2,-1].map(v=>v*1e-3);
const record={surface:{origin_m:[0,0,0],unit:'mm'},field:{nodes_m:b64(Float64Array,X),tetrahedra:b64(Uint32Array,[0,1,2,3, 0,2,1,4]),
 regions:b64(Uint32Array,[0,1]),region_names:['body3','body6'],temperature_k:b64(Float64Array,[300,301,302,400,310, 999])}};
const outward=(s,centre)=>{const p=read(Float32Array,s.positions),ix=read(Uint32Array,s.indices);
 for(let t=0;t<ix.length/3;t++){const [a,b,c]=[0,1,2].map(j=>[...p.subarray(3*ix[3*t+j],3*ix[3*t+j]+3)]);
  const u=b.map((v,i)=>v-a[i]),w=c.map((v,i)=>v-a[i]),n=[u[1]*w[2]-u[2]*w[1],u[2]*w[0]-u[0]*w[2],u[0]*w[1]-u[1]*w[0]];
  const m=[0,1,2].map(i=>(a[i]+b[i]+c[i])/3-centre[i]);if(n[0]*m[0]+n[1]*m[1]+n[2]*m[2]<=0)return false;}return true;};

test('one body: its four faces, outward, its vertices\' temperatures and range',async()=>{
 const M=await import(root+'workspace-cad-body-surface.mjs');
 assert.deepEqual(M.fieldBodies(record),['body3','body6']);
 const s=M.bodySurface(record,['body3']);
 assert.deepEqual(s.counts,{faces:1,triangles:4,vertices:4,edges:0});
 assert.deepEqual(s.faces,[{id:0,axis:null,minus:['body3'],plus:[],names:[],first_triangle:0,triangle_count:4}]);
 assert.deepEqual([s.temperature_min.value,s.temperature_max.value],[300,400]);
 assert.ok(outward(s,[0.3e-3,0.3e-3,0.25e-3]));
 const below=M.bodySurface(record,['body6']);
 assert.deepEqual([below.counts.triangles,below.temperature_min.value,below.temperature_max.value],[4,300,310]);
 assert.ok(outward(below,[0.3e-3,0.3e-3,-0.25e-3]));
});

test('both bodies: the shared face is inside and left out; a second-order field\'s edge nodes are not used',async()=>{
 const M=await import(root+'workspace-cad-body-surface.mjs');
 const s=M.bodySurface(record,['body3','body6']);
 assert.equal(s.counts.triangles,6);
 assert.deepEqual(s.faces.map(f=>[f.minus[0],f.triangle_count]),[['body3',3],['body6',3]]);
 assert.equal(s.temperature_max.value,400);   // the sixth value (999) is an edge node's
 assert.equal(M.bodySurface(record,[]),null);
 assert.equal(M.bodySurface({surface:{}},['body3']),null);
});
