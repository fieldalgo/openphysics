// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD document version 14 section 7: setMaterialProperty takes a temperature table for σ, E and α and
// a number replaces it; materialTable reads it back; addStudy and editStudy take `coupling`, writing
// its keys in order and leaving out a field set to its default; a unit change leaves both unchanged.
const test=require('node:test'),assert=require('node:assert/strict');
const fs=require('node:fs'),path=require('node:path');
const root='../../packages/simcase/src/simcase/studio/static/';
let P,S,D;
test.before(async()=>{
 P=await import(root+'workspace-cad-physics.mjs');S=await import(root+'workspace-cad-schema.mjs');D=await import(root+'workspace-cad-document.mjs');
});
/** The acceptance cases' valid CR1 base document (tests/simcase/cad_v14_cr1.json): its plate read as Studio reads it,
 * with its material, as test_studio_cad_upgrade.py's cr1_document builds it. */
function base(){
 const cr1=JSON.parse(fs.readFileSync(path.join(__dirname,'cad_v14_cr1.json'),'utf8'));
 const doc=S.readCadDocument(structuredClone(cr1.plate));
 doc.materials=[{id:'mat0',name:'Material',...structuredClone(cr1.material)}];
 doc.bodies=[{body:cr1.body,material:'mat0'}];
 doc.next_id=Math.max(doc.next_id,10);
 return S.validateCadDocument(doc);
}
const sigma={kelvin:[250,600],values:[5e4,4e5]};

test('a table replaces a number and a number replaces the table',()=>{
 const doc=base(),id=doc.materials[0].id;
 const before=JSON.stringify(doc);
 const tabled=P.setMaterialProperty(doc,id,'electrical_conductivity',{values:[5e4,4e5],kelvin:[250,600]});
 assert.equal(JSON.stringify(doc),before,'the input is unchanged');
 assert.deepEqual(Object.keys(tabled.materials[0].electrical_conductivity),['kelvin','values'],'written in the writers\' order');
 assert.deepEqual(P.materialTable(tabled,id,'electrical_conductivity'),sigma);
 assert.equal(P.setMaterialProperty(tabled,id,'electrical_conductivity',structuredClone(sigma)),tabled,'the same table changes nothing');
 const back=P.setMaterialProperty(tabled,id,'electrical_conductivity',1e5);
 assert.equal(back.materials[0].electrical_conductivity,1e5);
 assert.equal(P.materialTable(back,id,'electrical_conductivity'),null,'a number has no table');
 assert.equal(P.materialTable(back,id,'young_modulus'),null,'nor an unset property');
 const copy=P.materialTable(tabled,id,'electrical_conductivity');copy.kelvin[0]=1;
 assert.equal(tabled.materials[0].electrical_conductivity.kelvin[0],250,'materialTable gives a copy');
 for(const key of ['young_modulus','thermal_expansion']){
  const t=key==='young_modulus'?{kelvin:[200,800],values:[7e10,5e10]}:{kelvin:[200,800],values:[2e-5,3e-5]};
  assert.deepEqual(P.materialTable(P.setMaterialProperty(doc,id,key,t),id,key),t,key);
 }
});

test('a table is checked by the reader, at the property or the entry',()=>{
 const doc=base(),id=doc.materials[0].id;
 const refused=(key,value,code,where)=>assert.throws(()=>P.setMaterialProperty(doc,id,key,value),e=>e.code===code&&e.path===where,JSON.stringify(value));
 refused('electrical_conductivity',{kelvin:[300],values:[1]},'CAD_SCHEMA','/materials/0/electrical_conductivity');
 refused('electrical_conductivity',{kelvin:[300,200],values:[1,1]},'CAD_SCHEMA','/materials/0/electrical_conductivity/kelvin/1');
 refused('electrical_conductivity',{kelvin:[300,6000],values:[1,1]},'CAD_RANGE','/materials/0/electrical_conductivity/kelvin/1');
 refused('young_modulus',{kelvin:[300,400],values:[1,-1]},'CAD_RANGE','/materials/0/young_modulus/values/1');
 refused('poisson_ratio',{kelvin:[300,400],values:[0.3,0.3]},'CAD_SCHEMA','/materials/0/poisson_ratio');
 refused('density',{kelvin:[300,400],values:[1,1]},'CAD_SCHEMA','/materials/0/density');
});

test('addStudy writes a coupling in order, without its defaults',()=>{
 const doc=base();
 const {doc:a,id}=P.addStudy(doc,{name:'Heater',kind:'joule',coupling:{relaxation:0.5,iterations:50,tolerance_k:1e-8}});
 assert.deepEqual(a.studies.at(-1),{id,name:'Heater',kind:'joule',coupling:{tolerance_k:1e-8,relaxation:0.5}});
 const {doc:b}=P.addStudy(doc,{name:'Plain',kind:'joule',coupling:{tolerance_k:1e-6,iterations:50,relaxation:1}});
 assert.equal(Object.hasOwn(b.studies.at(-1),'coupling'),false,'all defaults: no coupling');
 const {doc:c,id:heat}=P.addStudy(doc,{name:'Warm-up',kind:'transient_heat',initial_kelvin:300,time:{end_s:10,steps:5}});
 const {doc:d,id:solid}=P.addStudy(c,{name:'Quench',kind:'thermo_structural',reference_kelvin:293.15,heat,
  coupling:{iterations:3,thermoelastic:true}});
 assert.deepEqual(d.studies.find(x=>x.id===solid).coupling,{thermoelastic:true,iterations:3});
 assert.throws(()=>P.addStudy(doc,{name:'Bad',kind:'joule',coupling:{thermoelastic:true}}),e=>e.code==='CAD_SCHEMA'&&/\/coupling$/.test(e.path));
 assert.throws(()=>P.addStudy(doc,{name:'Bad',kind:'joule',coupling:{iterations:201}}),e=>e.code==='CAD_RANGE'&&/\/coupling\/iterations$/.test(e.path));
});

test('editStudy sets, changes and clears a coupling',()=>{
 const {doc,id}=P.addStudy(base(),{name:'Heater',kind:'joule'});
 const a=P.editStudy(doc,id,{coupling:{iterations:20}});
 assert.deepEqual(a.studies.at(-1).coupling,{iterations:20});
 assert.equal(P.editStudy(a,id,{coupling:{iterations:20}}),a,'the same coupling changes nothing');
 const b=P.editStudy(a,id,{coupling:{iterations:50}});
 assert.equal(Object.hasOwn(b.studies.at(-1),'coupling'),false,'set back to the default: removed');
 assert.equal(Object.hasOwn(P.editStudy(a,id,{coupling:null}).studies.at(-1),'coupling'),false,'null clears it');
 const named=P.editStudy(a,id,{name:'Renamed'});
 assert.deepEqual(named.studies.at(-1).coupling,{iterations:20},'another edit keeps it');
});

test('a kind change keeps the coupling fields the new kind takes',()=>{
 const doc=base();
 const {doc:a,id:heat}=P.addStudy(doc,{name:'Warm-up',kind:'transient_heat',initial_kelvin:300,time:{end_s:10,steps:5}});
 const {doc:b,id}=P.addStudy(a,{name:'Quench',kind:'thermo_structural',reference_kelvin:293.15,heat,coupling:{thermoelastic:true,iterations:3}});
 const joule=P.editStudy(b,id,{kind:'joule'});
 assert.deepEqual(joule.studies.find(x=>x.id===id),{id,name:'Quench',kind:'joule',coupling:{iterations:3}});
 const onlyThermo=P.editStudy(P.editStudy(b,id,{coupling:{thermoelastic:true}}),id,{kind:'joule'});
 assert.equal(Object.hasOwn(onlyThermo.studies.find(x=>x.id===id),'coupling'),false,'nothing left to keep');
 const heatOnly=P.editStudy(b,id,{kind:'structural'});
 assert.equal(Object.hasOwn(heatOnly.studies.find(x=>x.id===id),'coupling'),false,'structural takes no coupling');
});

test('a unit change leaves tables and couplings unchanged',()=>{
 let doc=base();const id=doc.materials[0].id;
 doc=P.setMaterialProperty(doc,id,'electrical_conductivity',sigma);
 doc=P.addStudy(doc,{name:'Heater',kind:'joule',coupling:{tolerance_k:1e-8}}).doc;
 const next=D.changeCadUnit(doc,doc.unit==='mm'?'in':'mm');
 assert.notEqual(next.unit,doc.unit);
 assert.deepEqual(next.materials[0].electrical_conductivity,sigma);
 assert.deepEqual(next.studies.at(-1).coupling,{tolerance_k:1e-8});
});
