// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The note beside a thermo-structural study's heat mesh while the study lists its bodies (version 16 section 18.3):
// the heat is solved on the whole model, the bodies left out included; and a heat mesh that differs from the study's
// mesh puts it on several meshes, which a list of bodies does not take yet (CAD_STUDY_BODIES not_built).
const test=require('node:test'),assert=require('node:assert/strict');
let S;
test.before(async()=>{S=await import('../../packages/simcase/src/simcase/studio/static/workspace-cad-studies.mjs');});
const study=extra=>({id:'study9',name:'Parts',kind:'thermo_structural',reference_kelvin:293.15,bodies:['body3'],...extra});
const doc=s=>({version:16,studies:[s]});
const run={h_mm:2};

test('with one mesh the note says the heat is the whole model\'s',()=>{
 const s=study();
 assert.deepEqual(S.heatMeshNote(doc(s),s,run),{key:'heat_mesh_whole',
  en:'The heat is solved on the whole model, the bodies this study leaves out included, on the study\'s mesh. While bodies are listed, keep the heat mesh the same as the mesh: a different heat mesh is not built yet with a list.',
  ko:'열은 이 스터디가 빼는 바디까지 포함한 모델 전체에서 스터디의 메시로 풉니다. 바디를 나열한 동안에는 열 메시를 메시와 같게 두세요. 목록이 있을 때 다른 열 메시는 아직 만들어지지 않았습니다.'});
 const same=study({mesh:{h_mm:1},heat_mesh:{h_mm:1}});
 assert.equal(S.heatMeshNote(doc(same),same,run).key,'heat_mesh_whole','both given alike');
});

test('a heat mesh that differs from the mesh warns that the run is refused',()=>{
 const s=study({heat_mesh:{h_mm:4}}),t=S.heatMeshNote(doc(s),s,run);
 assert.equal(t.key,'heat_mesh_several');
 assert.equal(t.en,'This heat mesh differs from the study\'s mesh, so the study is on several meshes: with bodies listed that is not built yet, and the run is refused. Give the heat mesh the same values as the mesh, or tick every body under Bodies solved.');
 assert.match(t.ko,/^이 열 메시는 스터디의 메시와 달라 /);
 const m=study({mesh:{h_mm:1}});
 assert.equal(S.heatMeshNote(doc(m),m,run).key,'heat_mesh_several','the mesh given, the heat mesh the run\'s');
 const tol=study({heat_mesh:{curve_tolerance_mm:0.1}});
 assert.equal(S.heatMeshNote(doc(tol),tol,run).key,'heat_mesh_several','a curve tolerance alone differs');
});

test('no note without a list, with a heat study, for a structural study, or before version 15',()=>{
 const all=study();delete all.bodies;
 assert.equal(S.heatMeshNote(doc(all),all,run),null);
 const named=study({heat:'study4'});
 assert.equal(S.heatMeshNote({version:16,studies:[{id:'study4',name:'Heat',kind:'transient_heat'},named]},named,run),null,'the heat study meshes its own heat');
 const structural={id:'study9',name:'Parts',kind:'structural',bodies:['body3']};
 assert.equal(S.heatMeshNote(doc(structural),structural,run),null);
 const s=study();assert.equal(S.heatMeshNote({version:14,studies:[s]},s,run),null);
});
