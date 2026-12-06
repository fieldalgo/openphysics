// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
const test=require('node:test'), assert=require('node:assert/strict');
const base='../../packages/simcase/src/simcase/studio/static/';
let cad, model;
test.before(async()=>{cad=await import(base+'workspace-sketch-solid.mjs');model=await import(base+'workspace-model3d.mjs');});
const points=[[0,0],[8,0],[8,4],[4,4],[4,8],[0,8]];
const domain=()=>cad.blankDocument().geometry.components.model.domain;
const create=(p=points,z=0,h=5)=>cad.extrudeOutline([],p,z,h,'Solid',domain());
const pick=(solid,name)=>cad.editableFace([solid],{names:['solid1.'+name],exterior:true});
test('a fresh empty component has independent documents and a native signed polygon extrusion',()=>{
 assert.equal(model.freshCard('?fresh=1&card=blank-3d'),cad.BLANK3D);
 assert.equal(model.freshCard('?card=blank-3d'),null);
 const doc=cad.blankDocument(),f=doc.geometry.components.model.features;
 f.push(create([...points].reverse(),2,-4));
 assert.deepEqual(f[0].profile.points,points);assert.deepEqual([f[0].zmin,f[0].zmax],[-2,2]);
 assert.equal(cad.extrudeOutline(f,points,0,1,'Solid',domain()).name,'solid2');
 assert.deepEqual(cad.blankDocument().geometry.components.model.features,[]);
});
test('crossings, touching nonadjacent edges, zero height and out-of-domain geometry are rejected',()=>{
 for(const p of [[[0,0],[6,5],[0,4],[4,0]],[[0,0],[6,0],[6,5],[3,0],[0,4]],[[1,1],[2,2],[3,3]]])
  assert.throws(()=>create(p));
 assert.throws(()=>create(points,3,0));assert.throws(()=>create(points,49,3));
});
test('signed face offsets move either cap and preserve adjacent edge lines on sloped sides',()=>{
 const solid=create([[0,0],[6,0],[6,6],[0,12]]),before=structuredClone(solid);
 assert.equal(cad.offsetFace(solid,pick(solid,'bottom'),2,domain()).zmin,-2);
 assert.equal(cad.offsetFace(solid,pick(solid,'top'),2,domain()).zmax,7);
 const result=cad.offsetFace(solid,pick(solid,'e3'),Math.sqrt(2),domain());
 assert.deepEqual(result.profile.points,[[0,0],[6,0],[6,8],[0,14]]);assert.deepEqual(solid,before);
 assert.throws(()=>cad.offsetFace(solid,pick(solid,'top'),-5,domain()));
 assert.throws(()=>cad.offsetFace(solid,pick(solid,'e2'),-8,domain()));
 assert.equal(cad.editableFace([solid],{names:['solid1.top','second.bottom'],exterior:false}),null);
});
