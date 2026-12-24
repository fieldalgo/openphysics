// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The study panel's gravity or acceleration (cad_document_v16.md section 19): the group's fields from a study's vector
// and back (off by default, gravity in one click, a direction and size or three components, a zero vector written as no
// key); the notes before a run (a solved body without a density, with its material; the bodies left out not weighed;
// a coupled study weighed from t = 0); the density refusal's words; and the weight a record applied, in words.
const test=require('node:test'),assert=require('node:assert/strict');
const path=require('node:path'),fs=require('node:fs');
const {pathToFileURL}=require('node:url');
const root=pathToFileURL(path.join(__dirname,'../../packages/simcase/src/simcase/studio/static/')).href;
const fixture=JSON.parse(fs.readFileSync(path.join(__dirname,'cad9_study_bodies_record.json'),'utf8')).records.two_blocks;
let T,K,R;
test.before(async()=>{T=await import(root+'workspace-cad-studies.mjs');K=await import(root+'workspace-cad-ko.mjs');R=await import(root+'workspace-cad-structure-results.mjs');});

test('the fields: off with gravity\'s defaults, a direction and size, or the vector; and back',()=>{
 assert.deepEqual(T.accelerationFields(undefined),{on:false,direction:'-z',magnitude:9.80665,vector:[0,0,-9.80665]});
 assert.deepEqual(T.accelerationFields([0,0,0]).on,false);
 assert.deepEqual(T.accelerationFields([0,0,-9.80665]),{on:true,direction:'-z',magnitude:9.80665,vector:[0,0,-9.80665]});
 assert.deepEqual(T.accelerationFields([5,0,0]),{on:true,direction:'+x',magnitude:5,vector:[5,0,0]});
 assert.equal(T.accelerationFields([1,0,-9.8]).direction,'vector');
 assert.deepEqual(T.accelerationOf({on:true,direction:'-z',magnitude:9.80665}),[0,0,-9.80665]);
 assert.deepEqual(T.accelerationOf({on:true,direction:'+y',magnitude:2}),[0,2,0]);
 assert.deepEqual(T.accelerationOf({on:true,direction:'vector',vector:[1,0,-11.80665]}),[1,0,-11.80665]);
 assert.equal(T.accelerationOf({on:false,direction:'-z',magnitude:9.80665}),null,'off writes no key');
 assert.equal(T.accelerationOf({on:true,direction:'-z',magnitude:0}),null,'a zero vector writes no key');
 assert.equal(T.ACCELERATION_DIRECTIONS.map(d=>d.key).join(' '),'-z +z -y +y -x +x');
 assert.match(T.ACCELERATION_SIGN.en,/enter −a, plus gravity where it acts: a part on a lift accelerating upward at 2 m\/s² takes \(0, 0, −11\.80665\)\.$/);
});

test('the notes before a run: a body without a density and its material, bodies left out, a coupled study',()=>{
 const doc=structuredClone(fixture.document);
 const study={id:'s',name:'Hung',kind:'structural',acceleration_m_s2:[0,0,-9.80665]};
 assert.deepEqual(T.accelerationNotes(doc,study),[],'every solved body has a density');
 assert.deepEqual(T.accelerationNotes(doc,{...study,acceleration_m_s2:undefined}),[],'no vector, no note');
 const light={...doc,materials:doc.materials.map(m=>m.id==='mat61'?(({density,...x})=>x)(m):m)};
 const [n]=T.accelerationNotes(light,study);
 assert.equal(n.key,'density');assert.deepEqual(n.bodies.map(b=>[b.body,b.material]),[['body6','mat61']]);
 assert.match(n.en,/^No density for body6 \(Material 1\): with an acceleration every body the study solves is weighed, and the run is refused without it\. Give the material a density\.$/);
 assert.match(n.ko,/body6 \(Material 1\)에 밀도가 없습니다/);
 assert.deepEqual(T.accelerationNotes(light,{...study,bodies:['body3']}).map(x=>x.key),['left_out'],'a left-out body needs no density');
 assert.deepEqual(T.accelerationNotes(doc,{...study,kind:'thermo_structural',reference_kelvin:293.15,coupling:{thermoelastic:true}}).map(x=>x.key),['coupled']);
});

test('the density refusal names every body without one and their materials',()=>{
 const doc=structuredClone(fixture.document);
 const w=K.cadRefusal({code:'CAD_MATERIAL_PROPERTY',params:{body:'body3',material:'mat60',property:'density',bodies:['body3','body6']}},doc);
 assert.equal(w.en,'This study has a gravity or acceleration, so it weighs every body it solves, and body3, body6 have no density (material mat60 (Material 0), mat61 (Material 1)). Enter the density under Materials, or leave the body out under Bodies solved.');
 assert.match(w.ko,/^이 스터디에는 중력이나 가속도가 있어 푸는 모든 바디의 무게를 재는데, body3, body6에 밀도가 없습니다/);
 assert.match(K.cadRefusal({code:'CAD_MATERIAL_PROPERTY',params:{body:'body3',material:'mat60',property:'young_modulus'}},doc).en,/^This study needs the Young's modulus of body3/,'other properties as before');
});

test('the weight a record applied, and what it leaves out',()=>{
 const r=structuredClone(fixture);
 assert.deepEqual(R.weightTexts(r),[]);
 r.document.studies=r.document.studies.map(s=>s.id===r.study?{...s,bodies:['body3'],acceleration_m_s2:[0,0,-9.80665]}:s);
 r.values={...r.values,weight_n:[0,0,-0.0765]};
 const t=R.weightTexts(r);
 assert.deepEqual(t.map(x=>x.key),['weight','left_out']);
 assert.equal(t[0].en,'Weight of the solved bodies under (0, 0, −9.807) m/s²: (0, 0, −0.0765) N · 0.0765 N. Compare it with the part\'s known weight: a vector entered in mm/s² gives a thousand times too much.');
 assert.match(t[0].ko,/^푼 바디의 무게\(\(0, 0, −9\.807\) m\/s²\): \(0, 0, −0\.0765\) N · 0\.0765 N\./);
});
