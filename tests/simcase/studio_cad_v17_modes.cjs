// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD document version 17 sections 1 and 2 (docs/packages/simcase/cad_document_v17.md) in Studio: a `modes` study.
// Studio's reader answers every case of cad_v17_modes.json as the fixture says (the worker is held to the same cases
// in test_studio_cad_v17_modes.py). addStudy writes `count`, `element_order`, `bodies` and `mesh` in that order;
// editStudy sets and clears them; a kind change between `structural` and `modes` keeps the order, the bodies and the
// mesh and drops `element_shape` and `acceleration_m_s2`; a version 16 document reads as version 17 by its version
// only; undo and redo give back each document as it was.
'use strict';
const test=require('node:test'),assert=require('node:assert/strict');
const fs=require('node:fs'),path=require('node:path');
const root='../../packages/simcase/src/simcase/studio/static/';
const CASES=JSON.parse(fs.readFileSync(path.join(__dirname,'cad_v17_modes.json'),'utf8'));
let S,P,H;
test.before(async()=>{
 S=await import(root+'workspace-cad-schema.mjs');P=await import(root+'workspace-cad-physics.mjs');H=await import(root+'workspace-history.mjs');
});
const refused=(f,code,where)=>assert.throws(f,e=>e instanceof S.CadDocumentError&&e.code===code&&e.path===where,`${code} at ${where}`);
const doc=studies=>({...structuredClone(CASES.base),studies:structuredClone(studies)});
const study=(d,id)=>d.studies.find(x=>x.id===id);

test('the version, the kind and its constants',()=>{
 assert.equal(S.CAD_DOCUMENT_VERSION,17);
 assert.equal(S.CAD_MODES_SINCE,17);
 assert.deepEqual(S.CAD_MODES_COUNT,[1,40]);
 assert.deepEqual(S.CAD_STUDY_KEYS.modes,['id','name','kind','count']);
 assert.deepEqual(S.CAD_STUDY_MESH_KEYS.modes,['mesh']);
});

test('Studio\'s reader answers every case of the shared fixture',()=>{
 for(const c of CASES.reader){
  const d={...doc(c.studies),...(c.version?{version:c.version}:{})};
  if(c.expect===null)assert.equal(JSON.stringify(S.readCadDocument(d)),JSON.stringify(d),c.name);
  else refused(()=>S.readCadDocument(d),c.expect.code,c.expect.path);
 }
});

test('a version 16 document reads as version 17 by its version only, and keeps no modes study',()=>{
 const v16={...doc([{id:'study6',name:'Load',kind:'structural',element_order:2}]),version:16};
 assert.equal(JSON.stringify(S.readCadDocument(v16)),JSON.stringify({...v16,version:17}));
 refused(()=>S.readCadDocument({...v16,studies:[{id:'study7',name:'Frequencies',kind:'modes',count:6}]}),'CAD_SCHEMA','/studies/0/kind');
 const newer={...v16,version:18};
 assert.throws(()=>S.readCadDocument(newer),e=>e.code==='CAD_VERSION_NEWER'&&e.path==='/version');
});

test('addStudy writes count, element_order, bodies and mesh in that order, and element_order 1 as no key',()=>{
 const {doc:d,id}=P.addStudy(doc([]),{mesh:{h_mm:2},bodies:['body3'],element_order:2,count:6,kind:'modes',name:'Frequencies'});
 assert.deepEqual(Object.keys(study(d,id)),['id','name','kind','count','element_order','bodies','mesh']);
 const first=P.addStudy(doc([]),{name:'Frequencies',kind:'modes',count:3,element_order:1}).doc;
 assert.deepEqual(first.studies[0],{id:first.studies[0].id,name:'Frequencies',kind:'modes',count:3});
});

test('addStudy refuses as the reader does',()=>{
 refused(()=>P.addStudy(doc([]),{name:'Frequencies',kind:'modes'}),'CAD_SCHEMA','/studies/0/count');
 refused(()=>P.addStudy(doc([]),{name:'Frequencies',kind:'modes',count:0}),'CAD_RANGE','/studies/0/count');
 refused(()=>P.addStudy(doc([]),{name:'Frequencies',kind:'modes',count:41}),'CAD_RANGE','/studies/0/count');
 refused(()=>P.addStudy(doc([]),{name:'Frequencies',kind:'modes',count:2.5}),'CAD_SCHEMA','/studies/0/count');
 refused(()=>P.addStudy(doc([]),{name:'Frequencies',kind:'modes',count:6,element_order:2,element_shape:'curved'}),'CAD_SCHEMA','/studies/0/element_shape');
 refused(()=>P.addStudy(doc([]),{name:'Frequencies',kind:'modes',count:6,acceleration_m_s2:[0,0,-9.80665]}),'CAD_SCHEMA','/studies/0/acceleration_m_s2');
});

test('editStudy sets and clears the count, the order, the bodies and the mesh',()=>{
 const {doc:d,id}=P.addStudy(doc([]),{name:'Frequencies',kind:'modes',count:6});
 const more=P.editStudy(d,id,{count:12,element_order:2,bodies:['body3'],mesh:{h_mm:1.5}});
 assert.deepEqual(study(more,id),{id,name:'Frequencies',kind:'modes',count:12,element_order:2,bodies:['body3'],mesh:{h_mm:1.5}});
 const less=P.editStudy(more,id,{element_order:1,bodies:null,mesh:null});
 assert.deepEqual(study(less,id),{id,name:'Frequencies',kind:'modes',count:12});
 refused(()=>P.editStudy(d,id,{count:null}),'CAD_SCHEMA','/studies/0/count');
 refused(()=>P.editStudy(d,id,{count:41}),'CAD_RANGE','/studies/0/count');
 assert.equal(P.editStudy(d,id,{count:6}),d,'no change gives the same document');
});

test('a kind change between structural and modes keeps the order, the bodies and the mesh, and drops the shape and the acceleration',()=>{
 const {doc:d,id}=P.addStudy(doc([]),{name:'Plate',kind:'structural',element_order:2,element_shape:'curved',bodies:['body3'],
  acceleration_m_s2:[0,0,-9.80665],mesh:{h_mm:2}});
 const modes=P.editStudy(d,id,{kind:'modes',count:6});
 assert.deepEqual(study(modes,id),{id,name:'Plate',kind:'modes',count:6,element_order:2,bodies:['body3'],mesh:{h_mm:2}});
 const back=P.editStudy(modes,id,{kind:'structural'});
 assert.deepEqual(study(back,id),{id,name:'Plate',kind:'structural',element_order:2,bodies:['body3'],mesh:{h_mm:2}},'the count goes');
 refused(()=>P.editStudy(d,id,{kind:'modes'}),'CAD_SCHEMA','/studies/0/count');
 // to a kind that takes none of them: the order and the bodies go, the mesh stays
 const heat=P.editStudy(modes,id,{kind:'electric'});
 assert.deepEqual(study(heat,id),{id,name:'Plate',kind:'electric',mesh:{h_mm:2}});
});

test('a sweep may run a modes study',()=>{
 const {doc:d,id}=P.addStudy(doc([]),{name:'Frequencies',kind:'modes',count:6});
 const swept=P.addStudy(d,{name:'Stiffness',kind:'sweep',study:id,parameter:{kind:'material',material:'mat10',key:'young_modulus'},
  values:[1.5e11,2e11]}).doc;
 assert.equal(swept.studies[1].study,id);
});

test('undo and redo give back each document as it was',()=>{
 const before=P.addStudy(doc([]),{id:'study7',name:'Frequencies',kind:'modes',count:6}).doc;
 const after=P.editStudy(before,'study7',{kind:'structural'});
 const history=new H.EditHistory(before);history.record(after);
 assert.deepEqual(history.undo().studies,before.studies);
 assert.deepEqual(history.redo().studies,after.studies);
 assert.deepEqual(before.studies[0],{id:'study7',name:'Frequencies',kind:'modes',count:6},'the input is left unchanged');
});
