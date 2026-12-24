// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// A structural study's `acceleration_m_s2` (cad_document_v16.md section 19.1): three finite numbers in m/s², after
// `bodies` and before the mesh settings; on structural and thermo-structural studies of version 16 only; refused
// otherwise with CAD_SCHEMA at S/acceleration_m_s2. Writers leave out [0, 0, 0]; readers take it as no key.
const test=require('node:test'),assert=require('node:assert/strict');
const path=require('node:path'),fs=require('node:fs');
const {pathToFileURL}=require('node:url');
const root=pathToFileURL(path.join(__dirname,'../../packages/simcase/src/simcase/studio/static/')).href;
const records=JSON.parse(fs.readFileSync(path.join(__dirname,'cad_structure_records.json'),'utf8'));
let S,P;
test.before(async()=>{S=await import(root+'workspace-cad-schema.mjs');P=await import(root+'workspace-cad-physics.mjs');});
const base=()=>S.readCadDocument({...structuredClone(records.records.thermo_separated_overlap.document),conditions:[],studies:[]});
const withStudy=study=>({...base(),studies:[{id:'study20',name:'Hung',kind:'structural',...study}]});
const refused=doc=>{try{S.validateCadDocument(doc);}catch(e){return {code:e.code,path:e.path};}return null;};

test('three finite numbers after bodies and before the mesh are read; [0, 0, 0] too',()=>{
 assert.equal(refused(withStudy({bodies:['body3'],acceleration_m_s2:[0,0,-9.80665],mesh:{h_mm:2}})),null);
 assert.equal(refused(withStudy({acceleration_m_s2:[0,0,0]})),null);
 assert.equal(refused(withStudy({acceleration_m_s2:[1.5,-0,2e3]})),null);
 assert.equal(refused({...base(),studies:[{id:'study20',name:'Heated',kind:'thermo_structural',reference_kelvin:293.15,acceleration_m_s2:[0,0,-9.80665]}]}),null);
 assert.equal(S.cadStudyAccelerated({acceleration_m_s2:[0,0,-1]}),true);
 assert.equal(S.cadStudyAccelerated({acceleration_m_s2:[0,-0,0]}),false);
 assert.equal(S.cadStudyAccelerated({}),false);
});

test('refused at S/acceleration_m_s2: another kind, version 15, out of order, not three finite numbers',()=>{
 const at={code:'CAD_SCHEMA',path:'/studies/0/acceleration_m_s2'};
 assert.deepEqual(refused({...base(),studies:[{id:'study20',name:'Heat',kind:'transient_heat',initial_kelvin:300,time:{end_s:1,steps:1},acceleration_m_s2:[0,0,-1]}]}),at);
 const raw=structuredClone(records.records.thermo_separated_overlap.document);
 let v15=null;try{S.readCadDocument({...raw,version:15,conditions:[],studies:[{id:'study20',name:'Hung',kind:'structural',acceleration_m_s2:[0,0,-1]}]});}catch(e){v15={code:e.code,path:e.path};}
 assert.deepEqual(v15,at,'a version 15 document');
 assert.deepEqual(refused(withStudy({acceleration_m_s2:[0,0,-1],bodies:['body3']})),at,'before bodies');
 assert.deepEqual(refused(withStudy({mesh:{h_mm:2},acceleration_m_s2:[0,0,-1]})),at,'after the mesh');
 for(const bad of [[0,-9.8],[0,0,-9.8,0],[0,0,true],[0,0,'-9.8'],[0,0,null],{z:-9.8},-9.8])
  assert.deepEqual(refused(withStudy({acceleration_m_s2:bad})),at,JSON.stringify(bad));
});

test('the study edit writes it after bodies and before the mesh, and leaves out a zero vector',()=>{
 let doc=P.addStudy(base(),{id:'study20',name:'Hung',kind:'structural',mesh:{h_mm:2}}).doc;
 doc=P.editStudy(doc,'study20',{acceleration_m_s2:[0,0,-9.80665],bodies:['body3']});
 const s=doc.studies.find(x=>x.id==='study20');
 assert.deepEqual(Object.keys(s).slice(-3),['bodies','acceleration_m_s2','mesh']);
 const off=P.editStudy(doc,'study20',{acceleration_m_s2:[0,0,0]}).studies.find(x=>x.id==='study20');
 assert.equal(Object.hasOwn(off,'acceleration_m_s2'),false);
 const cleared=P.editStudy(doc,'study20',{acceleration_m_s2:null}).studies.find(x=>x.id==='study20');
 assert.equal(Object.hasOwn(cleared,'acceleration_m_s2'),false);
 const heat=P.editStudy(doc,'study20',{kind:'transient_heat',initial_kelvin:300,time:{end_s:1,steps:1}}).studies.find(x=>x.id==='study20');
 assert.equal(Object.hasOwn(heat,'acceleration_m_s2'),false,'a kind change to a heat study drops it');
});
