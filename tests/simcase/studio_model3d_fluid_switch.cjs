// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Adding Acoustic pressure (acoustics.pressure3d) to a model of solids (the stress run record: Si gives youngs_modulus):
// the acoustic reader meshes fluids only, and the server refused the switch with E-CONTRACT "Si gives youngs_modulus,
// a solid; acoustics.pressure3d meshes fluids only".
//  a  the switch is refused before the document changes, naming each solid material with the property that makes it
//     a solid and what a fluid gives instead (mass_density and speed_of_sound), in English and Korean;
//  b  the switch on a model of fluids stays allowed: the acoustic fixture's air, switched from Acoustic modes, then
//     driven on z0 by the page's own field (the server accepts it); a porous absorber's frame is the reader's
//     exception; Acoustic modes, Structure and the other kinds are not refused for solids.
const {test,before}=require('node:test');const assert=require('node:assert/strict');
const fs=require('node:fs');const path=require('node:path');
const STATIC='../../packages/simcase/src/simcase/studio/static/';
let G,W,E,L;
before(async()=>{
 G=await import(STATIC+'workspace-model3d-switches.mjs');W=await import(STATIC+'workspace-model3d-wave.mjs');
 E=await import(STATIC+'workspace-model3d-structure.mjs');L=await import(STATIC+'workspace-cad-language.mjs');
});
const stress=()=>JSON.parse(fs.readFileSync(path.join(__dirname,'studio_session_fixtures','model3d-stress-run-record.json'),'utf8')).document;
const HANGUL=/[\uac00-\ud7a3]/;
// an air box under Acoustic modes (the server accepts it, and the Acoustic pressure model below once driven on z0)
const air=()=>({openphysics:'0.3',name:'Air box',materials:{air:{speed_of_sound:'343 m/s',mass_density:'1.2 kg/m^3'}},
 geometry:{version:1,components:{room:{dimension:'3d',length_unit:'m',domain:{xmin:0,xmax:1,ymin:0,ymax:0.2,zmin:0,zmax:0.2},
  background:{material:'air'},features:[]}}},physics:{acoustics:{type:'acoustics.modes3d',mode_count:6}},mesh:{element_size:'0.05 m'}});

test('a: Acoustic pressure on solids is refused, naming each solid and its property, in both languages',()=>{
 const doc=stress(),kept=JSON.stringify(doc);
 let message=null;try{W.addWave(doc,W.PRESSURE);}catch(e){message=e.message;}
 assert.equal(message,'Acoustic pressure (3D) meshes fluids only, and Si gives youngs_modulus, SiO2 gives youngs_modulus, Si (top) gives youngs_modulus and Cu gives youngs_modulus, solids: give their regions a fluid material, with mass_density and speed_of_sound and without youngs_modulus or poisson_ratio, first.');
 assert.equal(JSON.stringify(doc),kept);
 const ko=L.koreanOf(message);
 assert.equal(ko,'음압 (3D)은(는) 유체만 격자로 만드는데 Si(youngs_modulus), SiO2(youngs_modulus), Si (top)(youngs_modulus), Cu(youngs_modulus)은(는) 고체입니다. 먼저 그 영역에 mass_density와 speed_of_sound를 주고 youngs_modulus와 poisson_ratio는 주지 않는 유체 재료를 지정하세요.');
 assert.match(ko,HANGUL);
 // one solid, by the property it gives
 const one=air();one.materials.air={speed_of_sound:'343 m/s',mass_density:'1.2 kg/m^3',poisson_ratio:0.3};
 assert.throws(()=>W.addWave(one,W.PRESSURE),{message:'Acoustic pressure (3D) meshes fluids only, and air gives poisson_ratio, a solid: give its regions a fluid material, with mass_density and speed_of_sound and without youngs_modulus or poisson_ratio, first.'});
 assert.match(L.koreanOf(G.fluidProblem(one,W.PRESSURE)),/^음압 \(3D\)은\(는\) 유체만 격자로 만드는데 air\(poisson_ratio\)은\(는\) 고체입니다\./);
});

test('b: the switch on fluids, a porous frame and the other kinds stay allowed',()=>{
 const switched=W.addWave(air(),W.PRESSURE).doc;
 assert.equal(switched.physics.acoustics.type,W.PRESSURE);
 const driven=W.setCondition(switched,'outward_normal_velocity','z0','1 mm/s');     // the server accepts this model
 assert.deepEqual(driven.physics.acoustics.outward_normal_velocity,{z0:'1 mm/s'});
 const porous=air();porous.materials.air={...porous.materials.air,airflow_resistivity:'10000 Pa s/m^2',youngs_modulus:'1 MPa'};
 assert.equal(G.fluidProblem(porous,W.PRESSURE),null);
 for(const [kind,change] of [[E.ELASTIC,E.addStructure],[W.DRIVEN,d=>W.addWave(d,W.DRIVEN)]])
  assert.doesNotThrow(()=>change(stress()),kind);
 assert.equal(W.addWave(air(),W.AMODES).doc.physics.acoustics.type,W.AMODES);            // acoustic modes on a fluid
});

test('c: Acoustic modes on a model of solids is refused as Acoustic pressure is (the server: meshes fluids only)',()=>{
 const doc=stress(),kept=JSON.stringify(doc);
 assert.throws(()=>W.addWave(doc,W.AMODES),/^Error: Acoustic modes \(3D\) meshes fluids only, and Si gives youngs_modulus/);
 assert.equal(JSON.stringify(doc),kept);
});
