// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The count before meshing (cad_document_v16.md section 21.2): over the limit or a count that stopped is refused;
// within the limit at the reply's margin times the count is expected to pass; within the limit but not at the margin
// may still be refused. The margin is the reply's, and the route waits on the worker like a mesh.
const test=require('node:test'),assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
let K,T;
test.before(async()=>{K=await import(root+'workspace-cad-ko.mjs');T=await import(root+'workspace-cad-task.mjs');});
const reply=o=>({ok:true,limit:600000,margin:1.39,whole:true,h_mm:7.5,curve_tolerance_mm:0.2,...o});

test('within the limit at the margin: expected to pass',()=>{
 const t=K.cadMeshCount(reply({estimate:395564}));
 assert.equal(t.verdict,'pass');
 assert.equal(t.en,'At 7.5 mm, curve tolerance 0.2 mm: about 395,564 tetrahedra, limit 600,000. Expected to pass: even 1.39 times this, the most a mesh has had over its estimate, is within the limit.');
 assert.equal(t.ko,'7.5 mm, 곡선 허용오차 0.2 mm에서: 사면체 약 395,564개, 한도 600,000개. 통과할 것으로 봅니다: 메시가 추정보다 가장 많았던 1.39배를 해도 한도 안입니다.');
});

test('within the limit, not at the margin: may still be refused, with the count at the margin',()=>{
 const t=K.cadMeshCount(reply({estimate:433902}));
 assert.equal(t.verdict,'maybe');
 assert.equal(t.en,'At 7.5 mm, curve tolerance 0.2 mm: about 433,902 tetrahedra, limit 600,000. The mesh may still be refused: a mesh has had up to 1.39 times its estimate, about 603,124 here.');
 assert.match(t.ko,/그래도 메시가 거부될 수 있습니다: 메시는 추정의 1\.39배까지 나온 적이 있고, 여기서는 약 603,124개입니다\.$/);
 // the margin is the reply's: a smaller one passes the same count
 assert.equal(K.cadMeshCount(reply({estimate:433902,margin:1.25})).verdict,'pass');
});

test('over the limit, or a count that stopped: refused, at least for the stopped one',()=>{
 const over=K.cadMeshCount(reply({estimate:611876}));
 assert.equal(over.verdict,'refused');
 assert.equal(over.en,'At 7.5 mm, curve tolerance 0.2 mm: about 611,876 tetrahedra, over the limit of 600,000. The mesh would be refused.');
 const stopped=K.cadMeshCount(reply({estimate:1049226,whole:false,h_mm:0.97,curve_tolerance_mm:0.1}));
 assert.equal(stopped.en,'At 0.97 mm, curve tolerance 0.1 mm: at least 1,049,226 tetrahedra, over the limit of 600,000. The mesh would be refused.');
 assert.equal(stopped.ko,'0.97 mm, 곡선 허용오차 0.1 mm에서: 사면체가 적어도 1,049,226개로 한도 600,000개를 넘습니다. 메시는 거부됩니다.');
});

test('a reply without a count gives no words; the route is a worker task',()=>{
 assert.equal(K.cadMeshCount({ok:false,code:'CAD_MESH_SIZE'}),null);
 assert.equal(K.cadMeshCount({ok:true}),null);
 assert.equal(T.cadTaskKind('/api/model3d/cad/count'),'count');
 assert.deepEqual(T.cadTaskWords('count',{}),{en:'Counting the tetrahedra',ko:'사면체를 세는 중'});
});
