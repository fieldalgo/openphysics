// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD document version 16 sections 15.1 and 17.1 (docs/packages/simcase/cad_document_v16.md) in Studio: editing a
// study's element_shape. addStudy and editStudy write it right after element_order; an element_order set to 1
// or cleared clears it unless the same edit gives it a value; one left beside an order other than 2 is refused
// with the reader's CAD_SCHEMA at /studies/<i>/element_shape; changing the kind between structural and
// thermo_structural keeps it, another kind drops it. The readers are tested in
// test_studio_cad_v16_element_shape.py.
'use strict';
/** A fixture's CAD documents of version 16 as the current version 17, which only changes the version (version 17 section 1). */
const current=(k,v)=>v&&v.format==='openphysics-cad'&&v.version===16?{...v,version:17}:v;
const test=require('node:test'),assert=require('node:assert/strict');
const fs=require('node:fs'),path=require('node:path');
const root='../../packages/simcase/src/simcase/studio/static/';
const BASE=JSON.parse(fs.readFileSync(path.join(__dirname,'cad_v16_element_order.json'),'utf8'),current).base;
let S,P;
test.before(async()=>{S=await import(root+'workspace-cad-schema.mjs');P=await import(root+'workspace-cad-physics.mjs');});
const refused=(f,code,where)=>assert.throws(f,e=>e instanceof S.CadDocumentError&&e.code===code&&e.path===where);
/** The base document with one curved structural study, and that study's ID. */
function curved(){
 const {doc,id}=P.addStudy(structuredClone(BASE),{name:'Plate',kind:'structural',element_order:2,element_shape:'curved',mesh:{h_mm:2}});
 return {doc,id};
}

test('addStudy writes element_shape right after element_order',()=>{
 const {doc,id}=curved(),s=doc.studies.find(x=>x.id===id);
 assert.deepEqual(Object.keys(s),['id','name','kind','element_order','element_shape','mesh']);
 assert.equal(s.element_shape,'curved');
});

test('addStudy refuses element_shape without element_order 2',()=>{
 refused(()=>P.addStudy(structuredClone(BASE),{name:'Plate',kind:'structural',element_shape:'curved'}),'CAD_SCHEMA','/studies/0/element_shape');
 refused(()=>P.addStudy(structuredClone(BASE),{name:'Plate',kind:'structural',element_order:2,element_shape:'straight'}),'CAD_SCHEMA','/studies/0/element_shape');
});

test('element_order set to 1 or cleared clears element_shape',()=>{
 for(const order of [1,null]){
  const {doc,id}=curved(),out=P.editStudy(doc,id,{element_order:order}),s=out.studies.find(x=>x.id===id);
  assert.ok(!Object.hasOwn(s,'element_shape'),String(order));
  assert.ok(!Object.hasOwn(s,'element_order'),String(order));
  assert.deepEqual(Object.keys(s),['id','name','kind','mesh']);
 }
});

test('element_order 1 with element_shape null, as the Studies panel sends it, clears both',()=>{
 const {doc,id}=curved(),s=P.editStudy(doc,id,{element_order:1,element_shape:null}).studies.find(x=>x.id===id);
 assert.deepEqual(Object.keys(s),['id','name','kind','mesh']);
});

test('an edit that gives element_shape beside an order other than 2 is refused',()=>{
 const {doc,id}=curved();
 refused(()=>P.editStudy(doc,id,{element_order:1,element_shape:'curved'}),'CAD_SCHEMA','/studies/0/element_shape');
 const plain=P.editStudy(doc,id,{element_order:1});
 refused(()=>P.editStudy(plain,id,{element_shape:'curved'}),'CAD_SCHEMA','/studies/0/element_shape');
});

test('element_shape is set and cleared on its own at order 2',()=>{
 const {doc,id}=curved(),straight=P.editStudy(doc,id,{element_shape:null});
 assert.deepEqual(Object.keys(straight.studies.find(x=>x.id===id)),['id','name','kind','element_order','mesh']);
 const again=P.editStudy(straight,id,{element_shape:'curved'});
 assert.deepEqual(again.studies.find(x=>x.id===id),doc.studies.find(x=>x.id===id));
});

test('element_order kept at 2 keeps element_shape',()=>{
 const {doc,id}=curved();
 assert.equal(P.editStudy(doc,id,{element_order:2}),doc);
});

test('a kind changed between structural and thermo_structural keeps both keys; another kind drops them',()=>{
 const {doc,id}=curved();
 const warm=P.editStudy(doc,id,{kind:'thermo_structural',reference_kelvin:293.15}).studies.find(x=>x.id===id);
 assert.deepEqual(Object.keys(warm),['id','name','kind','reference_kelvin','element_order','element_shape','mesh']);
 const field=P.editStudy(doc,id,{kind:'electric'}).studies.find(x=>x.id===id);
 assert.ok(!Object.hasOwn(field,'element_order')&&!Object.hasOwn(field,'element_shape'));
});
