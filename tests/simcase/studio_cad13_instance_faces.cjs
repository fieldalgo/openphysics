// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The face list of an assembly names each face's instance first (the walk of batch 13: two instances of one box read
// "Face 166 · plane at z = 5 mm" twice, and only the 3D view told them apart); a part document's faces are as before.
const test=require('node:test'),assert=require('node:assert/strict');
const fs=require('node:fs'),path=require('node:path');
const root='../../packages/simcase/src/simcase/studio/static/';
let B;
test.before(async()=>{B=await import(root+'workspace-cad-boundaries.mjs');});
const pair={kind:'assembly',instances:[{id:'inst3',name:'left',part:'partdef2'},{id:'inst5',part:'partdef2'}]};

test('an instance\'s face is named with the instance first, by its name where it has one',()=>{
 assert.equal(B.instanceFaceLabel('inst3:body2/import1/face/166',pair,'Face 166 · plane at z = 5 mm'),'left · Face 166 · plane at z = 5 mm');
 assert.equal(B.instanceFaceLabel('inst5:body2/import1/face/166',pair,'Face 166 · plane at z = 10 mm'),'inst5 · Face 166 · plane at z = 10 mm');
 // an instance the assembly no longer has: its id
 assert.equal(B.instanceFaceLabel('inst9:body2/import1/face/1',pair,'Face 1'),'inst9 · Face 1');
 // a part document, or a reference without an instance: as before
 assert.equal(B.instanceFaceLabel('body3/import2/face/1',{version:16,commands:[]},'Face 1'),'Face 1');
 assert.equal(B.instanceFaceLabel('body3/import2/face/1',pair,'Face 1'),'Face 1');
});

test('the face list uses it',()=>{
 const src=fs.readFileSync(path.join(__dirname,root,'workspace-cad-boundaries.mjs'),'utf8');
 assert.ok(src.includes('return instanceFaceLabel(ref,doc,importedFaceLabel(ref,word,doc,f?.surface,f?.placed_geometry??f?.geometry));'));
});
