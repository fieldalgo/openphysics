// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The workspace note under a 3D model and its capability card name every feature type a 3d component takes.
const test=require('node:test');const assert=require('node:assert/strict');
const fs=require('node:fs');const path=require('node:path');
const STATIC='../../packages/simcase/src/simcase/studio/static/';
const STATIC_DIR=path.join(__dirname,'..','..','packages','simcase','src','simcase','studio','static');
let W;
test.before(async()=>{W=await import(STATIC+'workspace-model3d.mjs');});

test('the note names boxes, slab layers, extrudes, cylinders and spheres, and the view shows it',()=>{
 assert.equal(W.MODEL3D_NOTE,'A 3D model of boxes, slab layers, extrudes, cylinders and spheres: Mesh 1 meshes it, Run solves steady heat.');
 const view=fs.readFileSync(path.join(STATIC_DIR,'workspace-model3d-view.mjs'),'utf8');
 assert.match(view,/\.note'\)\.textContent=MODEL3D_NOTE;/);
});

test('the capability card names the same feature types as the note, and the view shows it',()=>{
 assert.equal(W.MODEL3D_CAPABILITY,'Boxes, slab layers, extrudes, cylinders and spheres, checked by the server, meshed and solved in a separate process.');
 const view=fs.readFileSync(path.join(STATIC_DIR,'workspace-model3d-view.mjs'),'utf8');
 assert.match(view,/<strong>3D steady heat \(experimental\)<\/strong><p>\$\{esc\(MODEL3D_CAPABILITY\)\}<\/p>/);
 assert.doesNotMatch(view,/Boxes and slab layers/);
});
