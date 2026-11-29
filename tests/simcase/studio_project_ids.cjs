// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The ids of a project's models, one per entry (workspace-project-ids.mjs; slice S1 of several 3D
// components, pre-registered): (a) workspace, multiphysics, model3d:0 and model3d:1 get four
// distinct ids, the same on every call; (b) the ids of an opened version 2 file are its own and the
// next follows the largest; (c) two model3d entries take slots 0 and 1 in file order; (d) a dropped
// entry's id is not given again.
const test=require('node:test');const assert=require('node:assert/strict');
const STATIC='../../packages/simcase/src/simcase/studio/static/';
let I;
test.before(async()=>{I=await import(STATIC+'workspace-project-ids.mjs');});

test('(a) one id per entry, in the order the entries ask, stable', ()=>{
 const ids=I.createProjectIds();
 const keys=['workspace','model3d:0','multiphysics','model3d:1'];
 assert.deepEqual(keys.map(k=>ids.id(k)),['m1','m2','m3','m4']);
 assert.deepEqual(keys.map(k=>ids.id(k)),['m1','m2','m3','m4']);
 assert.equal(ids.get('model3d:2'),null);
 assert.deepEqual(ids.entries(),[['workspace','m1'],['model3d:0','m2'],['multiphysics','m3'],['model3d:1','m4']]);
 for(const bad of ['model3d','model3d:01','optical',3,null])assert.throws(()=>ids.id(bad),/Not a project entry key/);
});

test('(b) an opened version 2 file keeps its ids; the next follows the largest', ()=>{
 const ids=I.createProjectIds();
 ids.fromEntries([{kind:'workspace',id:'m1'},{kind:'model3d',id:'m3'}]);
 assert.equal(ids.get('workspace'),'m1');assert.equal(ids.get('model3d:0'),'m3');
 assert.equal(ids.id('multiphysics'),'m4');
 assert.throws(()=>ids.fromEntries([{kind:'workspace',id:'x1'}]),/Not a project model id/);
});

test('(c) model3d entries take slots in file order', ()=>{
 assert.deepEqual(I.entryKeys([{kind:'model3d'},{kind:'workspace'},{kind:'model3d'},{kind:'multiphysics'}]),
  ['model3d:0','workspace','model3d:1','multiphysics']);
 const ids=I.createProjectIds();
 ids.fromEntries([{kind:'model3d',id:'m2'},{kind:'workspace',id:'m5'},{kind:'model3d',id:'m1'}]);
 assert.equal(ids.get('model3d:0'),'m2');assert.equal(ids.get('model3d:1'),'m1');assert.equal(ids.id('multiphysics'),'m6');
});

test('(d) a dropped entry gets a fresh id; none is given twice', ()=>{
 const ids=I.createProjectIds();
 assert.equal(ids.id('model3d:0'),'m1');assert.equal(ids.id('workspace'),'m2');
 ids.drop('model3d:0');
 assert.equal(ids.get('model3d:0'),null);
 assert.equal(ids.id('model3d:0'),'m3');
 ids.clear();assert.equal(ids.id('workspace'),'m1');
});
