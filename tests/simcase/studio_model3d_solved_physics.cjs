// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// What the 3D page's study says Run solves (review): the model tree's physics row, not "Heat transfer (3D)" for every
// kind (a 3D flow document's page said "solves Heat transfer (3D)").
const test=require('node:test');
const assert=require('node:assert/strict');
const fs=require('node:fs');
const path=require('node:path');
const root='../../packages/simcase/src/simcase/studio/static/';
const load=name=>JSON.parse(fs.readFileSync(path.join(__dirname,'../../examples/simcase',name),'utf8'));
let M;
test.before(async()=>{M=await import(root+'workspace-model3d.mjs');});

test('the study names the physics of the document', ()=>{
 assert.equal(M.solvedPhysics(load('flow_duct_stokes3d.json')),'Stokes flow (3D)');
 assert.equal(M.solvedPhysics(load('flow_duct_navier_stokes3d.json')),'Navier–Stokes flow (3D)');
 assert.equal(M.solvedPhysics(load('conjugate_block_duct3d.json')),'Conjugate heat (3D)');
 assert.equal(M.solvedPhysics(load('plasticity_bar_cycle.json')),'Plasticity (3D)');
 const heat={...load('flow_duct_stokes3d.json'),physics:{heat:{type:'thermal.steady3d'}}};
 assert.equal(M.solvedPhysics(heat),'Heat transfer (3D)');
});

test('the page\'s two study sentences, of the study step, name the same physics', async()=>{
 const S=await import(root+'workspace-model3d-study.mjs'),view=fs.readFileSync(path.join(__dirname,root,'workspace-model3d-view.mjs'),'utf8');
 assert.doesNotMatch(view,/solves Heat transfer \(3D\)/);
 assert.ok(view.includes('plan=studyPlanHtml(treeRows(doc))')&&view.includes('sequenceText(treeRows(doc),'));
 for(const name of ['flow_duct_stokes3d.json','flow_duct_navier_stokes3d.json','conjugate_block_duct3d.json','plasticity_bar_cycle.json']){
  const doc=load(name),rows=M.treeRows(doc),named=M.solvedPhysics(doc);
  assert.ok(S.sequenceText(rows,false,'en').includes(named),`${name}: ${S.sequenceText(rows,false,'en')}`);assert.ok(S.studyPlanHtml(rows,'en').includes(named),name);
 }
});
