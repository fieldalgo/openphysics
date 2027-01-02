// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD document version 17 section 17.6 (docs/packages/simcase/cad_document_v17.md) in Studio: the material property
// `yield_strength`. Studio's reader answers every case of cad_v17_yield.json as the fixture says (the worker is held to
// the same cases in test_studio_cad_v17_yield.py). setMaterialProperty writes it after `thermal_expansion`, clears it,
// refuses it out of range and as a table (editing works on
// version 17 documents only; the fixture holds a version 16 one to its reader); addStudy refuses a sweep of it.
'use strict';
const test=require('node:test'),assert=require('node:assert/strict');
const fs=require('node:fs'),path=require('node:path');
const root='../../packages/simcase/src/simcase/studio/static/';
const CASES=JSON.parse(fs.readFileSync(path.join(__dirname,'cad_v17_yield.json'),'utf8'));
let S,P;
test.before(async()=>{
 S=await import(root+'workspace-cad-schema.mjs');P=await import(root+'workspace-cad-physics.mjs');
});
const refused=(f,code,where)=>assert.throws(f,e=>e instanceof S.CadDocumentError&&e.code===code&&e.path===where,`${code} at ${where}`);
const doc=c=>({...structuredClone(CASES.base),materials:structuredClone(c.materials),studies:structuredClone(c.studies),
 ...(c.version?{version:c.version}:{})});

test('Studio\'s reader answers every case of the shared fixture',()=>{
 for(const c of CASES.reader){
  const d=doc(c);
  if(c.expect===null)assert.equal(JSON.stringify(S.readCadDocument(d)),JSON.stringify(d),c.name);
  else refused(()=>S.readCadDocument(d),c.expect.code,c.expect.path);
 }
});

test('setMaterialProperty writes the yield strength last and clears it',()=>{
 const d=doc({materials:CASES.base.materials,studies:[]});
 const set=P.setMaterialProperty(d,'mat10','yield_strength',355e6);
 assert.deepEqual(Object.keys(set.materials[0]),['id','name','thermal_conductivity','density','specific_heat',
  'young_modulus','poisson_ratio','thermal_expansion','yield_strength']);
 assert.equal(set.materials[0].yield_strength,355e6);
 // an elastic property set afterwards keeps the writers' order
 const again=P.setMaterialProperty(set,'mat10','poisson_ratio',0.29);
 assert.deepEqual(Object.keys(again.materials[0]),Object.keys(set.materials[0]));
 const cleared=P.setMaterialProperty(set,'mat10','yield_strength',null);
 assert.equal(JSON.stringify(cleared),JSON.stringify(d));
 assert.equal(P.setMaterialProperty(d,'mat10','yield_strength',null),d,'clearing an absent property records nothing');
 assert.equal(P.setMaterialProperty(set,'mat10','yield_strength',355e6),set,'an unchanged value records nothing');
});

test('setMaterialProperty refuses as the reader does',()=>{
 const d=doc({materials:CASES.base.materials,studies:[]});
 refused(()=>P.setMaterialProperty(d,'mat10','yield_strength',0),'CAD_RANGE','/materials/0/yield_strength');
 refused(()=>P.setMaterialProperty(d,'mat10','yield_strength',1.5e10),'CAD_RANGE','/materials/0/yield_strength');
 refused(()=>P.setMaterialProperty(d,'mat10','yield_strength',{kelvin:[293.15,500],values:[355e6,300e6]}),
  'CAD_SCHEMA','/materials/0/yield_strength');
});

test('a sweep does not take the yield strength',()=>{
 const d=P.setMaterialProperty(doc({materials:CASES.base.materials,studies:[]}),'mat10','yield_strength',355e6);
 const {doc:withLoad,id}=P.addStudy(d,{name:'Load',kind:'structural'});
 refused(()=>P.addStudy(withLoad,{name:'Yield sweep',kind:'sweep',study:id,
  parameter:{kind:'material',material:'mat10',key:'yield_strength'},values:[250e6,355e6]}),'CAD_SCHEMA','/studies/1/parameter/key');
});
