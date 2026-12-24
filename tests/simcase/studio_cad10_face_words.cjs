// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Where an imported face is, in words (cad_document_v16.md section 10, "Face geometry"): a plane along an axis by its
// position, another plane by its normal, a cylinder by its diameter and axis, in the document unit; the face keeps its
// number, and a face without geometry keeps the words it had.
const test=require('node:test'),assert=require('node:assert/strict');
const path=require('node:path');
const {pathToFileURL}=require('node:url');
const root=pathToFileURL(path.join(__dirname,'../../packages/simcase/src/simcase/studio/static/')).href;
let B,D;
test.before(async()=>{B=await import(root+'workspace-cad-boundaries.mjs');D=await import(root+'workspace-cad-document.mjs');});
const en=(a,b)=>a,ko=(a,b)=>b;

test('planes and cylinders in words, in the document unit',()=>{
 assert.deepEqual(B.faceGeometryWords('plane',{point_mm:[-400,10,20],normal:[-1,0,0]}),['plane at x = −400 mm','평면 x = −400 mm']);
 assert.deepEqual(B.faceGeometryWords('plane',{point_mm:[0,0,150],normal:[0,0,1]},'cm'),['plane at z = 15 cm','평면 z = 15 cm']);
 assert.deepEqual(B.faceGeometryWords('plane',{point_mm:[0,-0.0000001,0],normal:[0,-1,0]}),['plane at y = −1e-7 mm','평면 y = −1e-7 mm']);
 assert.deepEqual(B.faceGeometryWords('plane',{point_mm:[0,0,0],normal:[0,1,0]}),['plane at y = 0 mm','평면 y = 0 mm'],'no −0');
 assert.deepEqual(B.faceGeometryWords('plane',{point_mm:[1,2,3],normal:[Math.SQRT1_2,0,Math.SQRT1_2]}),['plane, normal (0.707, 0, 0.707)','평면, 법선 (0.707, 0, 0.707)']);
 assert.deepEqual(B.faceGeometryWords('cylinder',{axis_point_mm:[0,0,0],axis:[0,0,-1],radius_mm:4}),['cylinder ⌀8 mm, along z','원기둥 ⌀8 mm, z 방향']);
 assert.deepEqual(B.faceGeometryWords('cylinder',{axis_point_mm:[0,0,0],axis:[0,0.6,0.8],radius_mm:12.7},'in'),['cylinder ⌀1 in, axis (0, 0.6, 0.8)','원기둥 ⌀1 in, 축 (0, 0.6, 0.8)']);
 assert.equal(B.faceGeometryWords('cone',{axis_point_mm:[0,0,0],axis:[0,0,1],half_angle_deg:30}),null,'other surfaces: the kind alone');
 assert.equal(B.faceGeometryWords('plane',undefined),null,'no geometry');
});

test('an imported face keeps its number and adds where it is; other faces are unchanged',()=>{
 const doc={unit:'mm',commands:[{id:'import1',op:'import'}]};
 assert.equal(B.importedFaceLabel('body1/import1/face/297',en,doc,'plane',{point_mm:[-400,0,0],normal:[-1,0,0]}),'Face 297 · plane at x = −400 mm');
 assert.equal(B.importedFaceLabel('body1/import1/face/297',ko,doc,'plane',{point_mm:[-400,0,0],normal:[-1,0,0]}),'면 297 · 평면 x = −400 mm');
 assert.equal(B.importedFaceLabel('body1/import1/face/12',en,doc,'cylinder',{axis_point_mm:[0,0,0],axis:[0,0,1],radius_mm:4}),'Face 12 · cylinder ⌀8 mm, along z');
 assert.equal(B.importedFaceLabel('body1/import1/face/297',en,doc,'plane'),'Face 297 · plane','without geometry, as before');
 assert.equal(B.importedFaceLabel('body1/import1/face/5',en,doc,'bspline',null),'Face 5 · B-spline surface');
});

test('the replay asks for face geometry only for a model that imports a body',()=>{
 assert.equal(D.cadImports({commands:[{id:'import1',op:'import'}]}),true);
 assert.equal(D.cadImports({commands:[{id:'sketch1',op:'sketch'}]}),false);
 assert.equal(D.cadImports({kind:'assembly',parts:[{id:'p1',commands:[{id:'import1',op:'import'}]}]}),true);
});
