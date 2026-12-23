// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The 3D model's session reader takes only documents of a kind this Studio runs (its kind table in
// workspace-model3d-session.mjs, one row per kind of the server's run_kinds table): a session of any version
// whose document is of another kind is refused in words that name the kind and the kinds this Studio reads,
// with or without run records, before anything opens. A version 1 session keeps its own words for a known
// kind that version 1 does not hold. Adding a kind is one row of the table.
const {test,before}=require('node:test');const assert=require('node:assert/strict');
const fs=require('node:fs');const path=require('node:path');
const STATIC='../../packages/simcase/src/simcase/studio/static/';
const STATIC_DIR=path.join(__dirname,'..','..','packages','simcase','src','simcase','studio','static');
const FIXTURES=path.join(__dirname,'studio_session_fixtures');
let S;
before(async()=>{S=await import(STATIC+'workspace-model3d-session.mjs');});
const card=()=>JSON.parse(fs.readFileSync(path.join(STATIC_DIR,'model3d-layer-stack-3d.json'),'utf8'));
const fixture=name=>JSON.parse(fs.readFileSync(path.join(FIXTURES,name),'utf8'));
const session=(document,version,runs)=>({format:'openphysics-studio-session',version,application:'model3d',document,...(runs?{runs}:{})});
const throwsWords=(fn,words)=>assert.throws(fn,{message:words});
const of=kind=>{const d=card();d.physics.heat.type=kind;return d;};
const READS='thermal.steady3d, thermal.transient3d, joule.steady3d, mechanics.thermoelastic3d, mechanics.elasticity3d, mechanics.modes3d, '+
 'mechanics.contact3d, mechanics.plasticity3d, mechanics.hyperelasticity3d, mechanics.finite_strain_plasticity3d, em.driven3d, em.induction_heating3d, acoustics.pressure3d, '+
 'acoustics.modes3d, em.magnetostatics3d, em.eddy_current3d, piezoelectric.modes3d, piezoelectric.harmonic3d, '+
 'mechanics.topology3d, thermal.conjugate3d, flow.stokes3d, flow.navier_stokes3d, em.moving_conductor3d, mechanics.explicit_dynamics3d, moisture.transient3d, mechanics.hygrothermal3d, mechanics.prestressed_modes3d, mechanics.homogenization3d, thermal.homogenization3d, thermoelectric.steady3d, thermoelectric.transient3d and mechanics.rotating_modes3d';   // E1, M1, N1, W1, M2, R12, C1, 3D flow, moving conductors, X1, the moisture kinds

test('a document of a kind this Studio does not run is refused by name in every version, with or without runs',()=>{
 for(const kind of ['mechanics.thermoelastic2d','em.cavity3d','thermal.steady2d']){
  const words=`This model3d session holds a ${kind} document, which this Studio does not run; it runs ${READS} documents.`;
  for(const version of [1,2]){
   throwsWords(()=>S.readModel3dSession(session(of(kind),version)),words);
   const record={...fixture('model3d-run-record.json'),document:of(kind)};
   throwsWords(()=>S.readModel3dSession(session(of(kind),version,[record])),words);
  }
 }
});

test('the kinds this Studio runs read as before; version 1 keeps its words for a later kind',()=>{
 assert.deepEqual(S.MODEL3D_KINDS,['thermal.steady3d','thermal.transient3d','joule.steady3d','mechanics.thermoelastic3d',
  'mechanics.elasticity3d','mechanics.modes3d','mechanics.contact3d','mechanics.plasticity3d','mechanics.hyperelasticity3d',
  'mechanics.finite_strain_plasticity3d','em.driven3d','em.induction_heating3d','acoustics.pressure3d','acoustics.modes3d','em.magnetostatics3d','em.eddy_current3d',
  'piezoelectric.modes3d','piezoelectric.harmonic3d','mechanics.topology3d','thermal.conjugate3d','flow.stokes3d','flow.navier_stokes3d',
  'em.moving_conductor3d','mechanics.explicit_dynamics3d','moisture.transient3d',
  'mechanics.hygrothermal3d','mechanics.prestressed_modes3d','mechanics.homogenization3d','thermal.homogenization3d','thermoelectric.steady3d','thermoelectric.transient3d','mechanics.rotating_modes3d']);   // E1, M1 added two kinds, N1 three, W1 four, M2 four, R12 one, C1 one, 3D flow two; large-strain plasticity; moving conductors one; X1 one, a cell two, thermoelectric two
 assert.equal(S.readModel3dSession(session(card(),1)).document.physics.heat.type,'thermal.steady3d');
 for(const kind of ['thermal.transient3d','joule.steady3d','mechanics.thermoelastic3d']){
  assert.equal(S.readModel3dSession(session(of(kind),2)).version,2);
  throwsWords(()=>S.readModel3dSession(session(of(kind),1)),`A version 1 model3d session holds no ${kind} document.`);
 }
 const meshOnly=card();delete meshOnly.physics;
 for(const version of [1,2])assert.equal(S.readModel3dSession(session(meshOnly,version)).document.physics,undefined);
});

test('writing refuses such a document too, in the same words',()=>{
 throwsWords(()=>S.writeModel3dSession(of('mechanics.thermoelastic2d')),
  `This model3d session holds a mechanics.thermoelastic2d document, which this Studio does not run; it runs ${READS} documents.`);
});
