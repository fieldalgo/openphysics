// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD stage 7d Studio (cad_document_v15.md section 5): the mesh settings a study kind takes, the settings
// the panel writes from its fields, its check before the edit as the reader words it, and the resolved
// settings of each part of a run in words (track A's cadResolvedMeshSettings).
'use strict';
const test=require('node:test'),assert=require('node:assert/strict');
const base='../../packages/simcase/src/simcase/studio/static/';
let S,K;
test.before(async()=>{S=await import(base+'workspace-cad-studies.mjs');K=await import(base+'workspace-cad-ko.mjs');});
const doc={format:'openphysics-cad',version:15,name:'Heater',unit:'mm',next_id:20,files:[],workplanes:[],commands:[],materials:[],bodies:[],interfaces:[],conditions:[],
 studies:[{id:'study3',name:'Warm',kind:'joule',mesh:{h_mm:1},electric_mesh:{h_mm:0.5,curve_tolerance_mm:0.02}},
  {id:'study4',name:'Quench',kind:'thermo_structural',reference_kelvin:293.15,heat:'study3',mesh:{h_mm:2}},
  {id:'study5',name:'Bracket',kind:'thermo_structural',reference_kelvin:293.15,heat_mesh:{h_mm:3}},
  {id:'study6',name:'Plate',kind:'structural'}]};
const run={h_mm:2.5,curve_tolerance_mm:0.1};

test('the mesh settings each kind takes, none before version 15 or on a sweep, no heat mesh beside a heat study',()=>{
 assert.deepEqual(S.meshKeysOf('joule'),['mesh','electric_mesh']);
 assert.deepEqual(S.meshKeysOf('thermo_structural'),['mesh','heat_mesh']);
 assert.deepEqual(S.meshKeysOf('thermo_structural',{heat:'study3'}),['mesh']);
 for(const k of ['transient_heat','electric','structural'])assert.deepEqual(S.meshKeysOf(k),['mesh'],k);
 assert.deepEqual(S.meshKeysOf('sweep'),[]);
 assert.deepEqual(S.meshKeysOf('joule',{version:14}),[]);
});

test('the panel writes only the fields given, and nothing for two empty fields',()=>{
 assert.equal(S.meshOf({}),null);
 assert.deepEqual(S.meshOf({h_mm:1}),{h_mm:1});
 assert.deepEqual(S.meshOf({curve_tolerance_mm:0.02}),{curve_tolerance_mm:0.02});
 assert.deepEqual(Object.keys(S.meshOf({curve_tolerance_mm:0.02,h_mm:1})),['h_mm','curve_tolerance_mm'],'the writers\' order');
});

test('the check before the edit: the reader\'s codes and paths, worded as the reader\'s refusal',()=>{
 assert.equal(S.meshProblem({mesh:{h_mm:1,curve_tolerance_mm:0.5}},0),null);
 assert.deepEqual(S.meshProblem({mesh:{h_mm:0}},2),{code:'CAD_RANGE',path:'/studies/2/mesh/h_mm',params:{}});
 assert.deepEqual(S.meshProblem({electric_mesh:{h_mm:1,curve_tolerance_mm:2}},0),{code:'CAD_RANGE',path:'/studies/0/electric_mesh/curve_tolerance_mm',params:{}});
 assert.deepEqual(S.meshProblem({heat_mesh:{curve_tolerance_mm:-1}},1),{code:'CAD_RANGE',path:'/studies/1/heat_mesh/curve_tolerance_mm',params:{}});
 assert.deepEqual(S.meshProblem({mesh:{h_mm:NaN}},0),{code:'CAD_SCHEMA',path:'/studies/0/mesh/h_mm',params:{}});
 assert.equal(S.meshProblem({mesh:{curve_tolerance_mm:5}},0),null,'a tolerance alone is checked against the run\'s size by the run request');
 const w=K.cadRefusal({...S.meshProblem({electric_mesh:{h_mm:1,curve_tolerance_mm:2}},0)},doc);
 assert.match(w.en,/^The curve tolerance of the electric mesh of study study3 \(Warm\) must be above 0 mm and at most the element size of that mesh\./);
});

test('the resolved settings of each part, with where each field comes from',()=>{
 assert.equal(S.resolvedMeshText(doc,doc.studies[0],run).en,'Meshes: Electric h 0.5 mm (study), curve tolerance 0.02 mm (study) · Heat h 1 mm (study), curve tolerance 0.1 mm (run)');
 assert.equal(S.resolvedMeshText(doc,doc.studies[0],run).ko,'메시: 전기 h 0.5 mm (스터디), 곡선 허용 오차 0.02 mm (스터디) · 열 h 1 mm (스터디), 곡선 허용 오차 0.1 mm (실행)');
 // a thermo-structural study's heat part is its heat study's, named
 assert.equal(S.resolvedMeshText(doc,doc.studies[1],run).en,'Meshes: Electric h 0.5 mm (study study3), curve tolerance 0.02 mm (study study3) · Heat h 1 mm (study study3), curve tolerance 0.1 mm (run) · Structure h 2 mm (study), curve tolerance 0.1 mm (run)');
 // without a heat study: its own heat mesh
 assert.equal(S.resolvedMeshText(doc,doc.studies[2],{h_mm:2.5}).en,'Meshes: Heat h 3 mm (study) · Structure h 2.5 mm (run)');
 // the draft, not the saved study: the panel shows the settings before Apply
 assert.equal(S.resolvedMeshText(doc,{...doc.studies[3],mesh:{h_mm:0.8}},run).en,'Meshes: Structure h 0.8 mm (study), curve tolerance 0.1 mm (run)');
 assert.equal(S.resolvedMeshText({...doc,version:14},doc.studies[3],run),null,'before version 15');
});
