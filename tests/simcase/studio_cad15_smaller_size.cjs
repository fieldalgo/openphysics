// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// A smaller mesh size worth trying (cad_document_v16.md section 21.5): CAD_MESH_QUALITY `sliver` and CAD_MESH_TIMEOUT may
// carry `smaller_size: true` with the refused target size `h_mm`. The words keep what they say and add that a size
// smaller than h_mm may also be worth trying, naming no size and promising no mesh. Without the keys nothing changes.
const test=require('node:test'),assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
let K;
test.before(async()=>{K=await import(root+'workspace-cad-ko.mjs');});
const say=(code,params)=>K.cadRefusal({code,params,path:null},null);

test('a sliver refusal that says so adds a smaller size after its own advice, in both languages',()=>{
 const t=say('CAD_MESH_QUALITY',{reason:'sliver',body:'body3',min_ratio:2.4e-7,smaller_size:true,h_mm:2.5});
 assert.equal(t.en,'The volume mesh of body3 has nearly flat tetrahedra (smallest relative volume 2.4e-7), so its solution cannot be trusted. Try a different curve tolerance or mesh size; the model is unchanged. A mesh size smaller than 2.5 mm may also be worth trying.');
 assert.equal(t.ko,'body3의 체적 메시에 거의 납작한 사면체가 있어(가장 작은 상대 부피 2.4e-7) 해석을 믿을 수 없습니다. 곡선 허용오차나 메시 크기를 바꿔 보세요. 모델은 바뀌지 않았습니다. 2.5 mm보다 작은 메시 크기도 해 볼 만합니다.');
});

test('a mesher time-out that says so: the server\'s sentence and the smaller size; without the keys, the message as before',()=>{
 const t=say('CAD_MESH_TIMEOUT',{smaller_size:true,h_mm:12});
 assert.equal(t.en,'CAD volume meshing timed out. A mesh size smaller than 12 mm may also be worth trying.');
 assert.equal(t.ko,'CAD 체적 메시 생성이 제한 시간을 넘었습니다. 12 mm보다 작은 메시 크기도 해 볼 만합니다.');
 assert.equal(say('CAD_MESH_TIMEOUT',{}),null);
 assert.equal(say('CAD_MESH_TIMEOUT',undefined),null);
});

test('no smaller size without both keys, or with a size that is not one; no size is named and nothing is promised',()=>{
 for(const p of [{},{smaller_size:false,h_mm:2},{smaller_size:true},{smaller_size:true,h_mm:0},{smaller_size:'yes',h_mm:2},{h_mm:2}]){
  assert.equal(K.smallerSizeText(p),null,JSON.stringify(p));
  const t=say('CAD_MESH_QUALITY',{reason:'sliver',...p});
  assert.doesNotMatch(t.en+t.ko,/may also be worth trying|해 볼 만합니다/,JSON.stringify(p));
 }
 const [en,ko]=K.smallerSizeText({smaller_size:true,h_mm:0.75});
 assert.equal(en,' A mesh size smaller than 0.75 mm may also be worth trying.');
 assert.doesNotMatch(en+ko,/will|succeed|fits|됩니다\./);
});
