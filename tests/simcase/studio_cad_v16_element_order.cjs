// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD document version 16 section 15.1 (docs/packages/simcase/cad_document_v16.md) in Studio: a structural or
// thermo_structural study's optional element_order. The reader's answers for the shared cases of
// cad_v16_element_order.json (the worker gives the same, tests/simcase/test_studio_cad_v16_element_order.py),
// every run case read (its run-time answer is the run's and Studio's check before a run, section 15.3), and
// addStudy and editStudy: the key written in the order of version 15 section 5, removed when set to 1, and
// refused on another kind.
'use strict';
/** A fixture's CAD documents of version 16 as the current version 17, which only changes the version (version 17 section 1). */
const current=(k,v)=>v&&v.format==='openphysics-cad'&&v.version===16?{...v,version:17}:v;
const test=require('node:test'),assert=require('node:assert/strict');
const fs=require('node:fs'),path=require('node:path');
const root='../../packages/simcase/src/simcase/studio/static/';
const CASES=JSON.parse(fs.readFileSync(path.join(__dirname,'cad_v16_element_order.json'),'utf8'),current);
let S,P;
test.before(async()=>{S=await import(root+'workspace-cad-schema.mjs');P=await import(root+'workspace-cad-physics.mjs');});
/** A case's document: the fixture's base with the case's studies, and its version and materials where given. */
function document(c){
 const doc=structuredClone(CASES.base);
 doc.studies=structuredClone(c.studies);
 if(Object.hasOwn(c,'version'))doc.version=c.version;
 if(Object.hasOwn(c,'materials'))doc.materials=structuredClone(c.materials);
 return doc;
}
const answer=doc=>{
 try{return {ok:S.readCadDocument(doc)};}
 catch(e){if(!(e instanceof S.CadDocumentError))throw e;return {error:{code:e.code,path:e.path,params:e.params}};}
};
const study=doc=>doc.studies.at(-1);

test('the fixture is well formed',()=>{
 assert.equal(typeof CASES.about,'string');
 assert.equal(CASES.base.version,17);assert.deepEqual(CASES.base.studies,[]);
 const names=[...CASES.reader,...CASES.run].map(c=>c.name);
 assert.equal(new Set(names).size,names.length,'the names are distinct');
 for(const c of CASES.reader){
  assert.ok(Array.isArray(c.studies)&&c.studies.length,c.name);
  if(c.expect!==null){
   assert.deepEqual(Object.keys(c.expect),['code','path'],c.name);
   assert.ok(['CAD_SCHEMA','CAD_RANGE'].includes(c.expect.code),c.name);
   assert.match(c.expect.path,/^\/studies\/\d+\/element_order$/,c.name);
  }
 }
 const reasons=[];
 for(const c of CASES.run){
  assert.ok(!Object.hasOwn(c,'version'),c.name);
  if(c.expect===null)continue;
  assert.deepEqual(Object.keys(c.expect),['code','path','params'],c.name);
  assert.equal(c.expect.code,'CAD_ELEMENT_ORDER',c.name);
  assert.match(c.expect.path,/^\/studies\/\d+\/element_order$/,c.name);
  const p=c.expect.params,extra={heat_study:['study'],tables:['bodies','properties'],meshes:[]}[p.reason];
  assert.ok(extra,`${c.name}: reason ${p.reason}`);
  assert.deepEqual(Object.keys(p),['reason','element_order',...extra],c.name);
  assert.equal(p.element_order,2,c.name);
  reasons.push(p.reason);
 }
 for(const r of ['heat_study','tables','meshes'])assert.ok(reasons.includes(r),r);
 assert.ok(CASES.run.some(c=>c.expect===null),'one run case goes ahead at order 2');
});

test('the shared reader cases: Studio reads each document as the fixture says',()=>{
 assert.ok(CASES.reader.length>=20);
 for(const c of CASES.reader){
  const doc=document(c),got=answer(doc);
  if(c.expect===null){
   assert.ok(got.ok,`${c.name}: ${JSON.stringify(got.error)}`);
   assert.equal(JSON.stringify(got.ok),JSON.stringify(doc),c.name);  // read as written, a written 1 kept
  }else{
   assert.ok(got.error,`${c.name}: read`);
   assert.deepEqual({code:got.error.code,path:got.error.path},c.expect,c.name);
  }
 }
});

test('every run case is a document the reader accepts',()=>{
 for(const c of CASES.run){
  const doc=document(c),got=answer(doc);
  assert.ok(got.ok,`${c.name}: ${JSON.stringify(got.error)}`);
  assert.equal(JSON.stringify(got.ok),JSON.stringify(doc),c.name);
 }
});

test('the kinds that take element_order and the orders it takes',()=>{
 assert.deepEqual(S.CAD_ELEMENT_ORDER_KINDS,['structural','thermo_structural']);
 assert.deepEqual(S.CAD_ELEMENT_ORDERS,[1,2]);
});

/** The fixture's base with a study, as the panel would start. */
function base(){return S.validateCadDocument(structuredClone(CASES.base));}

test('addStudy writes element_order before the mesh settings and coupling, and not at 1',()=>{
 const doc=base(),before=JSON.stringify(doc);
 const made=P.addStudy(doc,{coupling:{iterations:20},heat_mesh:{h_mm:2},mesh:{h_mm:2},element_order:2,
  reference_kelvin:293.15,kind:'thermo_structural',name:'Warm plate'});
 assert.equal(JSON.stringify(doc),before,'the input is unchanged');
 assert.deepEqual(Object.keys(study(made.doc)),['id','name','kind','reference_kelvin','element_order','mesh','heat_mesh','coupling']);
 assert.equal(study(made.doc).element_order,2);
 const first=P.addStudy(doc,{name:'Plate',kind:'structural',element_order:1}).doc;
 assert.deepEqual(Object.keys(study(first)),['id','name','kind'],'writers leave it out at 1');
});

test('editStudy sets element_order to 2, and setting it to 1 or null removes the key',()=>{
 const {doc,id}=P.addStudy(base(),{name:'Plate',kind:'structural',mesh:{h_mm:2}});
 const two=P.editStudy(doc,id,{element_order:2});
 assert.deepEqual(study(two),{id,name:'Plate',kind:'structural',element_order:2,mesh:{h_mm:2}});
 assert.equal(P.editStudy(two,id,{element_order:2}),two,'an edit that changes nothing returns its input');
 const one=P.editStudy(two,id,{element_order:1});
 assert.deepEqual(study(one),{id,name:'Plate',kind:'structural',mesh:{h_mm:2}},'setting 1 removes the key');
 assert.deepEqual(study(P.editStudy(two,id,{element_order:null})),study(one),'null clears it');
 // another edit keeps it; a kind change to thermo_structural keeps it, to another kind drops it
 assert.equal(study(P.editStudy(two,id,{name:'Bracket'})).element_order,2);
 const thermo=P.editStudy(two,id,{kind:'thermo_structural',reference_kelvin:293.15});
 assert.deepEqual(Object.keys(study(thermo)),['id','name','kind','reference_kelvin','element_order','mesh']);
 const electric=P.editStudy(two,id,{kind:'electric'});
 assert.deepEqual(Object.keys(study(electric)),['id','name','kind','mesh'],'a kind that takes no element_order drops it');
});

test('the reader refuses element_order on another kind, out of range or not whole, through the operations',()=>{
 const {doc,id}=P.addStudy(base(),{name:'Field',kind:'electric'});
 const refused=(f,code,at)=>assert.throws(f,e=>e instanceof S.CadDocumentError&&e.code===code&&e.path===at,at);
 refused(()=>P.editStudy(doc,id,{element_order:2}),'CAD_SCHEMA','/studies/0/element_order');
 refused(()=>P.addStudy(doc,{name:'Heater',kind:'joule',element_order:2}),'CAD_SCHEMA','/studies/1/element_order');
 refused(()=>P.addStudy(doc,{name:'Plate',kind:'structural',element_order:3}),'CAD_RANGE','/studies/1/element_order');
 refused(()=>P.addStudy(doc,{name:'Plate',kind:'structural',element_order:1.5}),'CAD_SCHEMA','/studies/1/element_order');
 refused(()=>P.editStudy(doc,id,{elements:2}),'CAD_SCHEMA','');
});
