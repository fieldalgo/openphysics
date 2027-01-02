// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD document version 17 section 17.2 (docs/packages/simcase/cad_document_v17.md) in Studio: the study kind `buckling`.
// Studio's reader answers every case of cad_v17_buckling.json as the fixture says (the worker is held to the same cases
// on its side), and the editor writes what the reader reads.
'use strict';
const test=require('node:test'),assert=require('node:assert/strict');
const fs=require('node:fs'),path=require('node:path');
const root='../../packages/simcase/src/simcase/studio/static/';
const CASES=JSON.parse(fs.readFileSync(path.join(__dirname,'cad_v17_buckling.json'),'utf8'));
let S,P;
test.before(async()=>{
 S=await import(root+'workspace-cad-schema.mjs');P=await import(root+'workspace-cad-physics.mjs');
});
const refused=(f,code,where)=>assert.throws(f,e=>e instanceof S.CadDocumentError&&e.code===code&&e.path===where,`${code} at ${where}`);
const doc=c=>({...structuredClone(CASES.base),studies:structuredClone(c.studies),...(c.version?{version:c.version}:{})});

test('Studio\'s reader answers every case of the shared fixture',()=>{
 assert.ok(CASES.reader.length>=21);
 for(const c of CASES.reader){
  const d=doc(c);
  if(c.expect===null)assert.equal(JSON.stringify(S.readCadDocument(d)),JSON.stringify(d),c.name);
  else refused(()=>S.readCadDocument(d),c.expect.code,c.expect.path);
 }
});

test('the editor writes a new buckling study the reader reads, and a kind change gives its count',()=>{
 const base=doc({studies:[]});
 const made=P.addStudy(base,{name:'Buckling',kind:'buckling',count:4,element_order:2});
 assert.deepEqual(made.doc.studies.at(-1),{id:made.id,name:'Buckling',kind:'buckling',count:4,element_order:2});
 assert.equal(JSON.stringify(S.readCadDocument(made.doc)),JSON.stringify(made.doc));
 const s=P.addStudy(base,{name:'S',kind:'structural',element_order:2,acceleration_m_s2:[0,0,-9.80665]});
 refused(()=>P.editStudy(s.doc,s.id,{kind:'buckling'}),'CAD_SCHEMA',`/studies/${s.doc.studies.length-1}/count`);
 const changed=P.editStudy(s.doc,s.id,{kind:'buckling',count:4});
 assert.deepEqual(changed.studies.at(-1),{id:s.id,name:'S',kind:'buckling',count:4,element_order:2,acceleration_m_s2:[0,0,-9.80665]});
});
