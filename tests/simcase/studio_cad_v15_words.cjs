// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD stage 7d Studio words (cad_document_v15.md sections 5 and 9.4): the paths of a study's mesh settings,
// their refusals, and CAD_TRANSFER, in English and Korean from code, params and path only.
'use strict';
const test=require('node:test'),assert=require('node:assert/strict');
const base='../../packages/simcase/src/simcase/studio/static/';
let K;
test.before(async()=>{K=await import(base+'workspace-cad-ko.mjs');});
const doc={format:'openphysics-cad',version:15,name:'Heater',unit:'mm',next_id:20,files:[],workplanes:[],commands:[],materials:[],bodies:[],interfaces:[],conditions:[],
 studies:[{id:'study7',name:'Heater',kind:'joule',mesh:{h_mm:1},electric_mesh:{h_mm:0.5}},
  {id:'study8',name:'Bracket',kind:'thermo_structural',heat:'study10'},
  {id:'study9',name:'Plate',kind:'structural'},
  {id:'study11',name:'Quench',kind:'thermo_structural',heat_mesh:{h_mm:2}},
  {id:'study12',name:'Sizes',kind:'sweep',study:'study9',parameter:{kind:'mesh',key:'h_mm'},values:[1,2]}]};
const both=(t,what)=>{assert.ok(t&&t.en&&t.ko,what);assert.notEqual(t.en,t.ko,what);assert.match(t.ko,/[가-힣]/,what);return t;};
const R=(code,params={},path=null)=>K.cadRefusal({code,params,path},doc);

test('the paths of a study\'s mesh, electric mesh and heat mesh, and of their fields',()=>{
 assert.deepEqual(K.cadPathSubject(doc,'/studies/0/mesh'),{en:'the mesh of study study7 (Heater)',ko:'스터디 study7(Heater)의 메시'});
 assert.deepEqual(K.cadPathSubject(doc,'/studies/0/electric_mesh/h_mm'),{en:'the element size of the electric mesh of study study7 (Heater)',ko:'스터디 study7(Heater) 전기 메시의 요소 크기'});
 assert.deepEqual(K.cadPathSubject(doc,'/studies/3/heat_mesh/curve_tolerance_mm'),{en:'the curve tolerance of the heat mesh of study study11 (Quench)',ko:'스터디 study11(Quench) 열 메시의 곡선 허용 오차'});
 assert.deepEqual(K.cadPathSubject(doc,'/studies/0'),{en:'study study7 (Heater)',ko:'스터디 study7(Heater)'},'the study itself, as before');
});

test('CAD_SCHEMA at a mesh: the kind that takes it, heat_mesh beside heat, the keys; at a field: a number',()=>{
 assert.match(both(R('CAD_SCHEMA',{},'/studies/2/electric_mesh'),'electric').en,/^Only a Joule study takes an electric mesh; study study9 \(Plate\) does not\./);
 assert.match(both(R('CAD_SCHEMA',{},'/studies/2/heat_mesh'),'heat kind').en,/^Only a thermo-structural study takes a heat mesh; study study9 \(Plate\) does not\./);
 const beside=both(R('CAD_SCHEMA',{},'/studies/1/heat_mesh'),'beside heat');
 assert.match(beside.en,/^Study study8 \(Bracket\) takes its temperature from heat study study10, which is meshed with its own settings: set the mesh there, not a heat mesh here\./);
 assert.match(beside.ko,/열 스터디 study10의 온도를 쓰고/);
 assert.match(both(R('CAD_SCHEMA',{},'/studies/0/mesh'),'keys').en,/^The mesh of study study7 \(Heater\) takes only the element size \(h_mm\) and the curve tolerance \(curve_tolerance_mm\), in this order, as numbers\./);
 assert.match(both(R('CAD_SCHEMA',{},'/studies/4/mesh'),'sweep').en,/^A sweep takes no mesh settings; each point is meshed with the settings of the study it runs\./);
 assert.match(both(R('CAD_SCHEMA',{},'/studies/0/electric_mesh/h_mm'),'number').en,/^The element size of the electric mesh of study study7 \(Heater\) must be a number\./);
});

test('CAD_RANGE at a mesh field: the run request\'s range',()=>{
 assert.match(both(R('CAD_RANGE',{},'/studies/0/mesh/h_mm'),'h').en,/^The element size of the mesh of study study7 \(Heater\) must be above 0 mm and at least the curve tolerance that mesh uses \(its own, or the run's\)\./);
 const tol=both(R('CAD_RANGE',{},'/studies/3/heat_mesh/curve_tolerance_mm'),'tol');
 assert.match(tol.en,/^The curve tolerance of the heat mesh of study study11 \(Quench\) must be above 0 mm and at most the element size of that mesh\./);
 assert.match(tol.ko,/0 mm보다 크고 그 메시의 요소 크기 이하여야 합니다/);
});

test('CAD_TRANSFER outside: the field, the meshes, the node, its distance and the limit, and what to change',()=>{
 const w=both(R('CAD_TRANSFER',{reason:'outside',from:'heat',to:'structure',body:'body3',node_mm:[10.0004,0,2.5],distance_mm:0.00731,limit_mm:0.0052}),'outside');
 assert.equal(w.en,'Moving the temperature from the heat mesh to the structure mesh failed: a node of body3 at (10, 0, 2.5) mm lies 0.00731 mm outside the heat mesh, beyond the limit of 0.0052 mm. Give both parts the same mesh settings, or a finer curve tolerance on the coarser one. Nothing was saved.');
 assert.equal(w.ko,'열 메시에서 구조 메시로 온도를 옮기지 못했습니다. body3의 절점((10, 0, 2.5) mm)이 열 메시 밖으로 0.00731 mm 떨어져 한도 0.0052 mm를 넘습니다. 두 부분에 같은 메시 설정을 주거나, 더 성긴 쪽의 곡선 허용 오차를 줄이세요. 아무것도 저장하지 않았습니다.');
 assert.match(R('CAD_TRANSFER',{reason:'outside',from:'electric',to:'heat',body:'body5',node_mm:[1,2,3],distance_mm:0.01,limit_mm:0.002}).en,/^Moving the Joule heat from the electric mesh to the heat mesh failed/);
 assert.match(R('CAD_TRANSFER',{reason:'outside',from:'structure',to:'heat',body:'body5',node_mm:[1,2,3],distance_mm:0.01,limit_mm:0.002}).ko,/^구조 메시에서 열 메시로 열탄성 발열을 옮기지 못했습니다/);
 assert.match(R('CAD_TRANSFER',{reason:'outside',from:'heat',to:'electric',body:'body5',node_mm:[1,2,3],distance_mm:0.01,limit_mm:0.002}).en,/^Moving the temperature from the heat mesh to the electric mesh/);
});

test('CAD_TRANSFER bodies: the bodies in one mesh only',()=>{
 const w=both(R('CAD_TRANSFER',{reason:'bodies',from:'electric',to:'heat',bodies:['body5','body6']}),'bodies');
 assert.equal(w.en,'The electric mesh and the heat mesh of this run do not hold the same bodies (body5, body6), so no field can move between them. Nothing was saved.');
 assert.equal(w.ko,'이 실행의 전기 메시와 열 메시가 같은 몸체를 담고 있지 않아(body5, body6) 둘 사이에 장을 옮길 수 없습니다. 아무것도 저장하지 않았습니다.');
});

test('CAD_WORKER display: the face the kernel cannot draw, and the last valid model kept (version 9 section 8)',()=>{
 const t=both(R('CAD_WORKER',{reason:'display',face:'body3/revolve2/sketch1/side/ring'}),'display');
 assert.match(t.en,/^The model cannot be shown: the CAD kernel draws no part of face body3\/revolve2\/sketch1\/side\/ring\./);
 assert.match(t.ko,/body3\/revolve2\/sketch1\/side\/ring/);
 assert.match(t.en,/The last valid model is kept\.$/);
 const none=both(R('CAD_WORKER',{reason:'display'}),'display without a face');
 assert.match(none.en,/draws no part of a face\. /);assert.match(none.ko,/어느 면을\(를\) 전혀/);
});
