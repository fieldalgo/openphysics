// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// cad_document_v17.md section 11.2: an entry in contact for two bodies that do not touch has no effect. The record
// of a structural run with one reads and saves, and a pair in contact that touches still has to be in
// values.contacts: the field tells the two apart, since a pair that touches is meshed apart.
'use strict';
const test=require('node:test'),assert=require('node:assert/strict');
const fs=require('node:fs'),path=require('node:path');
const root='../../packages/simcase/src/simcase/studio/static/';
// two real records of the server (see "about"): body3 and body12 do not touch
const R=JSON.parse(fs.readFileSync(path.join(__dirname,'cad21_contact_untouched_records.json'),'utf8'));
const UNTOUCHED='~body3|body12';

test('an entry in contact whose bodies do not touch, the only one: no contact keys, and the record reads and saves',async()=>{
 const H=await import(root+'workspace-cad-heat-record.mjs'),M=await import(root+'workspace-model3d-session.mjs');
 const r=R.only;
 assert.deepEqual(r.document.interfaces,[{bodies:['body3','body12'],state:'contact'}]);
 assert.deepEqual(H.solvedContactTags(r.document,r.document.studies[0],r.field.region_names),[UNTOUCHED],'an entry the study may solve');
 for(const k of ['contacts','contact_work_j','warnings'])assert.equal(Object.hasOwn(r.values,k),false,`no values.${k}`);
 assert.equal(Object.hasOwn(r.field,'contacts'),false);
 assert.equal(['contact_pressure','contact_pressure_max','contact_faces'].some(k=>Object.hasOwn(r.surface,k)),false);
 assert.equal(H.isCadStructuralRecord(r),true);
 const file=JSON.parse(M.writeModel3dSession(r.document,null,[r]));
 assert.equal(file.runs.length,1,'the session keeps the run');
 assert.equal(H.isCadStructuralRecord(M.readModel3dSession(file).runs[0]),true,'and reads it back');
 // half the contact keys is not a record of either kind
 const half=structuredClone(r);half.values={...half.values};
 const keys=Object.keys(half.values),at=keys.indexOf('overlaps')+1;
 half.values=Object.fromEntries([...keys.slice(0,at).map(k=>[k,r.values[k]]),['contacts',{}],...keys.slice(at).map(k=>[k,r.values[k]])]);
 assert.equal(H.isCadStructuralRecord(half),false,'an empty contacts');
 const work=structuredClone(r);work.values.contact_work_j=0;
 assert.equal(H.isCadStructuralRecord(work),false,'a contact work without contacts');
});

test('beside three pairs in contact that touch: those three are in contacts, and none of them may be left out',async()=>{
 const H=await import(root+'workspace-cad-heat-record.mjs');
 const r=R.with;
 assert.deepEqual(Object.keys(r.values.contacts),['~body3|body8','~body8|body12','~body12|body16']);
 assert.equal(H.isCadStructuralRecord(r),true);
 const drop=(rec,tags)=>{const x=structuredClone(rec);for(const t of tags){delete x.values.contacts[t];delete x.field.contacts[t];
  if(x.surface.contact_faces)delete x.surface.contact_faces[t];}return x;};
 assert.equal(H.isCadStructuralRecord(drop(r,['~body8|body12'])),false,'a pair that touches left out of contacts');
 // every contact key gone: the field still shows the three pairs meshed apart
 const bare=drop(r,[]);for(const k of ['contacts','contact_work_j','warnings'])delete bare.values[k];delete bare.field.contacts;
 for(const k of ['contact_pressure','contact_pressure_max','contact_faces'])delete bare.surface[k];
 assert.equal(H.isCadStructuralRecord(bare),false,'pairs that touch with none of their keys');
 // a record that keeps no maps cannot show it, and reads by its values
 const kept={...r,maps:'not kept'};delete kept.field;delete kept.surface;
 assert.equal(H.isCadStructuralRecord(kept),true);
});
