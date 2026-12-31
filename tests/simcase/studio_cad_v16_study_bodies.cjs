// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// A study's bodies in Studio's study edits (cad_document_v16.md section 18.1): editStudy sets and clears `bodies` on a
// structural study, writes it after `element_order` and `element_shape` and before the mesh settings, keeps it across
// a change between the structural kinds and drops it with another kind; the reader refuses an empty list, a body named
// twice and a body the model does not have.
/** A fixture's CAD documents of version 16 as the current version 17, which only changes the version (version 17 section 1). */
const current=(k,v)=>v&&v.format==='openphysics-cad'&&v.version===16?{...v,version:17}:v;
const test=require('node:test'),assert=require('node:assert/strict');
const path=require('node:path'),fs=require('node:fs');
const {pathToFileURL}=require('node:url');
const root=pathToFileURL(path.join(__dirname,'../../packages/simcase/src/simcase/studio/static/')).href;
const fixture=JSON.parse(fs.readFileSync(path.join(__dirname,'cad_v16_element_order.json'),'utf8'),current);
let P;
test.before(async()=>{P=await import(root+'workspace-cad-physics.mjs');});

test('editStudy sets bodies in place, keeps them across a structural kind change and drops them with another kind',()=>{
 const doc={...fixture.base,studies:[{id:'study15',name:'Plate',kind:'structural',element_order:2,mesh:{h_mm:2}}]};
 assert.equal(doc.version,17);
 const listed=P.editStudy(doc,'study15',{bodies:['body3']});
 assert.deepEqual(listed.studies[0],{id:'study15',name:'Plate',kind:'structural',element_order:2,bodies:['body3'],mesh:{h_mm:2}},
  'the key sits after the order and before the mesh');
 assert.deepEqual(P.editStudy(listed,'study15',{element_shape:'curved'}).studies[0],
  {id:'study15',name:'Plate',kind:'structural',element_order:2,element_shape:'curved',bodies:['body3'],mesh:{h_mm:2}});
 assert.deepEqual(P.editStudy(listed,'study15',{kind:'thermo_structural',reference_kelvin:293.15}).studies[0],
  {id:'study15',name:'Plate',kind:'thermo_structural',reference_kelvin:293.15,element_order:2,bodies:['body3'],mesh:{h_mm:2}});
 assert.deepEqual(P.editStudy(listed,'study15',{kind:'electric'}).studies[0],{id:'study15',name:'Plate',kind:'electric',mesh:{h_mm:2}});
 assert.deepEqual(P.editStudy(listed,'study15',{bodies:null}).studies[0],{id:'study15',name:'Plate',kind:'structural',element_order:2,mesh:{h_mm:2}});
});

test('the reader refuses an empty list, a body named twice and a body the model does not have',()=>{
 const doc={...fixture.base,studies:[{id:'study15',name:'Plate',kind:'structural'}]};
 const refused=(bodies,where)=>assert.throws(()=>P.editStudy(doc,'study15',{bodies}),e=>e.code==='CAD_SCHEMA'&&e.path===where);
 refused([],'/studies/0/bodies');
 refused(['body3','body3'],'/studies/0/bodies/1');
 refused(['body9'],'/studies/0/bodies/0');
});
