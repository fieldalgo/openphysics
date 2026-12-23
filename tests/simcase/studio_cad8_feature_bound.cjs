// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// A mesh held fine by small features (stage 8, the structural walk on NIST CTC-01): when the estimate's tetrahedra are at
// least FEATURE_BOUND times what the target sizes alone give, CAD_MESH_LIMIT (unknowns, elements) says a larger mesh
// size changes little and points to clean-up; below that ratio, or without the two counts, the sentence is as before.
const test=require('node:test'),assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
let K;
test.before(async()=>{K=await import(root+'workspace-cad-ko.mjs');});
const say=(code,params)=>K.cadRefusal({code,params,path:null},null);

test('unknowns at order 2: features hold the mesh, so clean-up or order 1; otherwise the size',()=>{
 assert.equal(K.FEATURE_BOUND,2);
 const held=say('CAD_MESH_LIMIT',{reason:'unknowns',estimate:1232997,limit:820000,element_order:2,tetrahedra:188633,volume_tetrahedra:14500});
 assert.equal(held.en,'Second-order elements would need about 1,232,997 unknowns, more than the 820,000 the solver takes. Small features (holes, fillets, thin walls) hold the mesh fine: at the target size alone it would have about 14,500 tetrahedra, with them about 188,633, so a larger mesh size changes little. Remove small features (Clean-up and regions › Remove small features) or use element order 1.');
 assert.match(held.ko,/작은 형상\(구멍, 필렛, 얇은 벽\)이 메시를 잘게 만들고 있습니다: 목표 크기만으로는 사면체가 약 14,500개인데 그것들 때문에 약 188,633개가 되므로, 메시 크기를 키워도 거의 바뀌지 않습니다\. 작은 형상을 지우거나\(정리와 영역 › 작은 형상 지우기\) 요소 차수를 1로 하세요\.$/);
 const size=say('CAD_MESH_LIMIT',{reason:'unknowns',estimate:900000,limit:820000,element_order:2,tetrahedra:150000,volume_tetrahedra:100000});
 assert.match(size.en,/\. Use a larger mesh size or element order 1\.$/);
 assert.doesNotMatch(size.en,/Small features/);
 const none=say('CAD_MESH_LIMIT',{reason:'unknowns',estimate:900000,limit:820000,element_order:2});
 assert.equal(none.en,'Second-order elements would need about 900,000 unknowns, more than the 820,000 the solver takes. Use a larger mesh size or element order 1.');
});

test('elements: the same rule, with clean-up as the way out',()=>{
 const held=say('CAD_MESH_LIMIT',{reason:'elements',estimate:700000,limit:600000,tetrahedra:700000,volume_tetrahedra:60000});
 assert.match(held.en,/^The mesh would exceed the element limit \(about 700,000 tetrahedra, limit 600,000\)\. Small features .* Remove small features \(Clean-up and regions › Remove small features\)\.$/);
 const plain=say('CAD_MESH_LIMIT',{reason:'elements',estimate:700000,limit:600000});
 assert.equal(plain.en,'The mesh would exceed the element limit (about 700,000 tetrahedra, limit 600,000). Use a larger size, or larger body and face mesh sizes.');
});
