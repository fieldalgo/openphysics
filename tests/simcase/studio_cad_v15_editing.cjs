// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD document version 15 section 7: addStudy and editStudy take `mesh`, a joule study's `electric_mesh`
// and a thermo_structural study's `heat_mesh`, writing them in the order of section 5 and leaving out
// empty settings; editStudy clears any of them with null; a kind change keeps `mesh` and drops the other
// keys a new kind does not take; setting `heat` drops `heat_mesh`; a unit change leaves them unchanged.
const test=require('node:test'),assert=require('node:assert/strict');
const fs=require('node:fs'),path=require('node:path');
const root='../../packages/simcase/src/simcase/studio/static/';
let P,S,D;
test.before(async()=>{
 P=await import(root+'workspace-cad-physics.mjs');S=await import(root+'workspace-cad-schema.mjs');D=await import(root+'workspace-cad-document.mjs');
});
/** Track E's valid CR1 base document (tests/simcase/cad_v14_cr1.json) at the current version, as
 * test_studio_cad_upgrade.py's cr1_document builds it. */
function base(){
 const cr1=JSON.parse(fs.readFileSync(path.join(__dirname,'cad_v14_cr1.json'),'utf8'));
 const doc=S.readCadDocument(structuredClone(cr1.plate));
 doc.materials=[{id:'mat0',name:'Material',...structuredClone(cr1.material)}];
 doc.bodies=[{body:cr1.body,material:'mat0'}];
 doc.next_id=Math.max(doc.next_id,10);
 return S.validateCadDocument(doc);
}
const study=doc=>doc.studies.at(-1);

test('addStudy writes the mesh settings in the order of section 5, without empty ones',()=>{
 const doc=base(),before=JSON.stringify(doc);
 const joule=P.addStudy(doc,{name:'Heater',kind:'joule',coupling:{iterations:20},
  electric_mesh:{curve_tolerance_mm:0.02,h_mm:0.5},mesh:{}}).doc;
 assert.equal(JSON.stringify(doc),before,'the input is unchanged');
 assert.deepEqual(Object.keys(study(joule)),['id','name','kind','electric_mesh','coupling'],'an empty mesh is not written');
 assert.deepEqual(Object.keys(study(joule).electric_mesh),['h_mm','curve_tolerance_mm']);
 const bracket=P.addStudy(joule,{heat_mesh:{h_mm:2},mesh:{h_mm:1.3},reference_kelvin:300,kind:'thermo_structural',name:'Bracket'}).doc;
 assert.deepEqual(Object.keys(study(bracket)),['id','name','kind','reference_kelvin','mesh','heat_mesh']);
 // a setting equal to a run's is still written: the run's settings are not part of the document
 const plain=P.addStudy(doc,{name:'Field',kind:'electric',mesh:{h_mm:2,curve_tolerance_mm:0.1}}).doc;
 assert.deepEqual(study(plain).mesh,{h_mm:2,curve_tolerance_mm:0.1});
});

test('the reader refuses a key the kind does not take, and heat_mesh beside heat',()=>{
 const doc=P.addStudy(base(),{name:'Heater',kind:'joule'});
 const refused=(f,code,at)=>assert.throws(f,e=>e.code===code&&e.path===at,at);
 refused(()=>P.addStudy(doc.doc,{name:'Field',kind:'electric',electric_mesh:{h_mm:1}}),'CAD_SCHEMA','/studies/1/electric_mesh');
 refused(()=>P.addStudy(doc.doc,{name:'Over',kind:'thermo_structural',reference_kelvin:300,heat:doc.id,heat_mesh:{h_mm:2}}),
  'CAD_SCHEMA','/studies/1/heat_mesh');
 refused(()=>P.addStudy(doc.doc,{name:'Field',kind:'electric',mesh:{h_mm:0}}),'CAD_RANGE','/studies/1/mesh/h_mm');
 refused(()=>P.editStudy(doc.doc,doc.id,{electric_mesh:{h_mm:1,curve_tolerance_mm:2}}),'CAD_RANGE','/studies/0/electric_mesh/curve_tolerance_mm');
});

test('editStudy sets, changes and clears mesh settings',()=>{
 const {doc,id}=P.addStudy(base(),{name:'Bracket',kind:'thermo_structural',reference_kelvin:300});
 const set=P.editStudy(doc,id,{mesh:{h_mm:1.3},heat_mesh:{curve_tolerance_mm:0.05,h_mm:2}});
 assert.deepEqual(study(set).mesh,{h_mm:1.3});
 assert.deepEqual(Object.keys(study(set).heat_mesh),['h_mm','curve_tolerance_mm']);
 assert.equal(P.editStudy(set,id,{mesh:{h_mm:1.3}}),set,'an edit that changes nothing returns its input');
 // settings given replace the study's, as a coupling does (version 14 section 7)
 const field=P.editStudy(set,id,{heat_mesh:{curve_tolerance_mm:0.05}});
 assert.deepEqual(study(field).heat_mesh,{curve_tolerance_mm:0.05});
 const cleared=P.editStudy(field,id,{mesh:null,heat_mesh:{curve_tolerance_mm:null}});
 assert.deepEqual(Object.keys(study(cleared)),['id','name','kind','reference_kelvin'],'null clears; settings left empty are removed');
});

test('a kind change keeps mesh and drops the keys the new kind does not take',()=>{
 const {doc,id}=P.addStudy(base(),{name:'Heater',kind:'joule',mesh:{h_mm:1},electric_mesh:{h_mm:0.5}});
 const electric=P.editStudy(doc,id,{kind:'electric'});
 assert.deepEqual(Object.keys(study(electric)),['id','name','kind','mesh']);
 const bracket=P.editStudy(doc,id,{kind:'thermo_structural',reference_kelvin:300,heat_mesh:{h_mm:2}});
 assert.deepEqual(Object.keys(study(bracket)),['id','name','kind','reference_kelvin','mesh','heat_mesh']);
 const back=P.editStudy(bracket,id,{kind:'joule'});
 assert.deepEqual(Object.keys(study(back)),['id','name','kind','mesh'],'heat_mesh is dropped, electric_mesh is not restored');
});

test('setting heat drops heat_mesh',()=>{
 let {doc,id:heat}=P.addStudy(base(),{name:'Heater',kind:'joule'});
 const made=P.addStudy(doc,{name:'Bracket',kind:'thermo_structural',reference_kelvin:300,mesh:{h_mm:1.3},heat_mesh:{h_mm:2}});
 const named=P.editStudy(made.doc,made.id,{heat});
 assert.deepEqual(study(named),{id:made.id,name:'Bracket',kind:'thermo_structural',reference_kelvin:300,heat,mesh:{h_mm:1.3}});
 // both given at once: the reader refuses heat_mesh beside heat
 assert.throws(()=>P.editStudy(made.doc,made.id,{heat,heat_mesh:{h_mm:2}}),e=>e.code==='CAD_SCHEMA'&&e.path==='/studies/1/heat_mesh');
 // clearing heat does not bring heat_mesh back
 assert.deepEqual(Object.keys(study(P.editStudy(named,made.id,{heat:null}))),['id','name','kind','reference_kelvin','mesh']);
});

test('a sweep takes no mesh settings; a study that becomes one drops them',()=>{
 const {doc,id}=P.addStudy(base(),{name:'Field',kind:'electric',mesh:{h_mm:1}});
 const sweep=P.addStudy(doc,{name:'Sweep',kind:'sweep',study:id,parameter:{kind:'material',material:'mat0',key:'thermal_conductivity'},values:[10,20]});
 assert.throws(()=>P.editStudy(sweep.doc,sweep.id,{mesh:{h_mm:1}}),e=>e.code==='CAD_SCHEMA'&&e.path==='/studies/1/mesh');
 const other=P.addStudy(sweep.doc,{name:'Other',kind:'electric',mesh:{h_mm:2}});
 const turned=P.editStudy(other.doc,other.id,{kind:'sweep',study:id,parameter:{kind:'material',material:'mat0',key:'thermal_conductivity'},values:[1,2]});
 assert.equal(Object.hasOwn(study(turned),'mesh'),false);
});

test('a unit change leaves the mesh settings unchanged',()=>{
 let {doc}=P.addStudy(base(),{name:'Heater',kind:'joule',mesh:{h_mm:1},electric_mesh:{h_mm:0.5,curve_tolerance_mm:0.02}});
 doc=P.addStudy(doc,{name:'Bracket',kind:'thermo_structural',reference_kelvin:300,heat_mesh:{h_mm:2}}).doc;
 const next=D.changeCadUnit(doc,doc.unit==='mm'?'in':'mm');
 assert.notEqual(next.unit,doc.unit);
 assert.deepEqual(next.studies,doc.studies,'h_mm and curve_tolerance_mm are millimetres in every unit');
});
