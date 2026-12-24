// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// What the model view shows of the study whose form is open (cad_document_v16.md sections 18 and 19): the bodies it
// leaves out, washed out, and its acceleration as an arrow; with every body solved, no vector, another study kind or an
// older document nothing changes.
const test=require('node:test'),assert=require('node:assert/strict');
const path=require('node:path'),fs=require('node:fs');
const {pathToFileURL}=require('node:url');
const root=pathToFileURL(path.join(__dirname,'../../packages/simcase/src/simcase/studio/static/')).href;
const fixture=JSON.parse(fs.readFileSync(path.join(__dirname,'cad9_study_bodies_record.json'),'utf8')).records.two_blocks;
let T;
test.before(async()=>{T=await import(root+'workspace-cad-studies.mjs');});

test('every body solved: the model as before',()=>{
 const doc=structuredClone(fixture.document);
 const s={id:'s',name:'S',kind:'structural'};
 assert.deepEqual(T.studyLook(doc,s),{dimmed:[]});
 assert.deepEqual(T.studyLook(doc,{...s,bodies:['body3','body6']}),{dimmed:[]},'both listed');
});

test('a body left out is washed out, in a structural and a thermo-structural study',()=>{
 const doc=structuredClone(fixture.document);
 const s={id:'s',name:'S',kind:'structural',bodies:['body3']};
 assert.deepEqual(T.studyLook(doc,s),{dimmed:['body6']});
 assert.deepEqual(T.studyLook(doc,{...s,bodies:['body6']}),{dimmed:['body3']});
 assert.deepEqual(T.studyLook(doc,{...s,kind:'thermo_structural'}),{dimmed:['body6']});
});

test('another study kind, an older document or no study shows nothing',()=>{
 const doc=structuredClone(fixture.document);
 const s={id:'s',name:'S',kind:'heat',bodies:['body3']};
 assert.deepEqual(T.studyLook(doc,s),{dimmed:[]});
 assert.deepEqual(T.studyLook({...doc,version:15},{...s,kind:'structural'}),{dimmed:[]});
 assert.deepEqual(T.studyLook(doc,null),{dimmed:[]});
});

// section 19: the study's acceleration, drawn as an arrow from the middle of the model
test('the arrow: a nonzero vector of a structural study, nothing otherwise',()=>{
 const doc=structuredClone(fixture.document);
 const s={id:'s',name:'S',kind:'structural',acceleration_m_s2:[0,0,-9.80665]};
 assert.deepEqual(T.studyArrow(doc,s),[0,0,-9.80665]);
 assert.deepEqual(T.studyArrow(doc,{...s,kind:'thermo_structural'}),[0,0,-9.80665]);
 assert.equal(T.studyArrow(doc,{...s,acceleration_m_s2:[0,0,0]}),null,'a zero vector');
 assert.equal(T.studyArrow(doc,{...s,acceleration_m_s2:undefined}),null,'no vector');
 assert.equal(T.studyArrow(doc,{...s,kind:'heat'}),null,'another kind');
 assert.equal(T.studyArrow({...doc,version:15},s),null,'an older document');
 assert.equal(T.studyArrow(doc,null),null);
});
