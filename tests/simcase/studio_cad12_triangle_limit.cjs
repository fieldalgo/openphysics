// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The surface-triangle limit of the worker's sampling (cad_document_v16.md section 21.1): CAD_MESH_UNSUPPORTED reason
// triangles names no face, says "at least" the count where the sampling stopped against the limit, and the two
// settings that lower it; without the numbers it still says what to do.
const test=require('node:test'),assert=require('node:assert/strict');
const path=require('node:path');
const {pathToFileURL}=require('node:url');
const root=pathToFileURL(path.join(__dirname,'../../packages/simcase/src/simcase/studio/static/')).href;
let K;
test.before(async()=>{K=await import(root+'workspace-cad-ko.mjs');});
const say=params=>K.cadRefusal({code:'CAD_MESH_UNSUPPORTED',params:{reason:'triangles',...params},path:null},null);

test('at least the stopped count, over the limit, and a larger size or curve tolerance',()=>{
 const t=say({triangles:314496,limit:300000});
 assert.equal(t.en,"The model's surfaces need more triangles than the CAD worker samples: at least 314,496 at this size, over its limit of 300,000 (the sampling stops once it passes the limit). Use a larger size or a larger curve tolerance. The model itself is valid; you can keep editing and saving it.");
 assert.equal(t.ko,'모델의 표면에 CAD 작업기가 나누는 것보다 많은 삼각형이 필요합니다: 이 크기에서 적어도 314,496개로 한도 300,000개를 넘습니다(한도를 넘으면 더 나누지 않습니다). 크기나 곡선 허용오차를 키우세요. 모델 자체는 유효하므로 계속 편집하고 저장할 수 있습니다.');
 assert.doesNotMatch(t.en,/\bfaces?\b/i);
});

test('without the numbers the advice stays',()=>{
 assert.equal(say({}).en,"The model's surfaces need more triangles than the CAD worker samples. Use a larger size or a larger curve tolerance. The model itself is valid; you can keep editing and saving it.");
});
