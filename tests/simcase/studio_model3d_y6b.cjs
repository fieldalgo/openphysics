// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Studio 3D Y6b: boundary names in the model's own style, the highlight of the open node, and
// selection lists from picked faces (physics draft §4.1, check PX2).
const test=require('node:test');const assert=require('node:assert/strict');
const fs=require('node:fs');const path=require('node:path');
const STATIC='../../packages/simcase/src/simcase/studio/static/';
const STATIC_DIR=path.join(__dirname,'..','..','packages','simcase','src','simcase','studio','static');
let M;
test.before(async()=>{M=await import(STATIC+'workspace-model3d.mjs');});
const card1=()=>JSON.parse(fs.readFileSync(path.join(STATIC_DIR,'model3d-layer-stack-3d.json'),'utf8'));
const card2=()=>JSON.parse(fs.readFileSync(path.join(STATIC_DIR,'model3d-via-slab-3d.json'),'utf8'));
// the faces of card 1's check display that matter here (ids, tags and alone-names as the server gives them)
const VIEW1={faces:[{id:0,tag:'z0',alone:['domain.z0','stack.sub.bottom']},{id:5,tag:'z1',alone:['domain.z1','stack.top.top']},
 {id:6,tag:'x0',alone:['stack.sub.domain.x0']},{id:7,tag:'x0',alone:['stack.oxide.domain.x0']},{id:30,tag:null,alone:['via.z1']}]};

test('Y6b-2: a filled boundary name follows the model\'s style: its tag when the model names boundaries by tag and the tag is the face\'s alone',()=>{
 const f=id=>VIEW1.faces.find(x=>x.id===id),ids=d=>d.geometry.components[Object.keys(d.geometry.components)[0]].features.map(x=>x.name);
 assert.equal(M.styledBoundaryName(f(5),card1(),VIEW1,ids(card1())),'z1','card 1 holds z0: the top is z1');
 const plain=card1();plain.physics.heat.prescribed_temperature={'stack.sub.bottom':'300 K'};
 assert.equal(M.styledBoundaryName(f(5),plain,VIEW1,ids(plain)),'stack.top.top','no tag-named boundary: the latest feature\'s name');
 assert.equal(M.styledBoundaryName(f(30),card1(),VIEW1,ids(card1())),'via.z1','no tag on the face: its own name');
 assert.equal(M.styledBoundaryName(f(6),card1(),VIEW1,ids(card1())),'stack.sub.domain.x0','x0 names three faces: not the face alone');
 const view2={faces:[{id:1,tag:'z1',alone:['domain.z1']}]};
 assert.equal(M.styledBoundaryName(view2.faces[0],card2(),view2,ids(card2())),'z1','card 2 (z0 and z1 held)');
});

test('Y6b-1: the faces a node\'s boundary names, from the check\'s display: a name, a tag, a selection and an any-list',()=>{
 const view={faces:[{id:0,tag:'z0',names:['domain.z0','stack.sub.bottom']},{id:5,tag:'z1',names:['domain.z1','stack.top.top']},
  {id:6,tag:'x0',names:['stack.sub.domain.x0']},{id:7,tag:'x0',names:['stack.oxide.domain.x0']}]};
 const doc=card1();doc.geometry.components.stack3d.selections={top:{boundary:'stack.top.top'},two:{boundary:{any:['z0','stack.sub.domain.x0']}}};
 assert.deepEqual(M.boundaryFaces(view,doc,'z0'),[0],'a tag');
 assert.deepEqual(M.boundaryFaces(view,doc,'x0'),[6,7],'a tag on several faces');
 assert.deepEqual(M.boundaryFaces(view,doc,'stack.top.top'),[5],'a name');
 assert.deepEqual(M.boundaryFaces(view,doc,'top'),[5],'a selection');
 assert.deepEqual(M.boundaryFaces(view,doc,'two'),[0,6],'an any-list');
 assert.deepEqual(M.nodeBoundary('heat:fixed:z0'),'z0');
 assert.deepEqual(M.nodeBoundary('selection:top'),'top');
 assert.equal(M.nodeBoundary('mesh'),null);
 // the tree: a node per selection under Form result, with its face count
 const rows=M.treeRows(doc,{ok:true,regions:[],display:view},null,{estimateText:()=>'',meshBlocked:()=>null});
 const sel=rows.filter(r=>r.key.startsWith('selection:')).map(r=>[r.key,r.label,r.note]);
 assert.deepEqual(sel,[['selection:top','top','1 face'],['selection:two','two','2 faces']]);
});
