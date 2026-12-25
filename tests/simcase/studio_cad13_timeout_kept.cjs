// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The CAD worker's own stop while dividing the surfaces for meshing (version 16: CAD_WORKER timeout, during sampling):
// with "model_kept": true the shape is worked out and kept, so asking again has more time; the words say so and promise
// nothing more. Without the key, or a timeout the server makes (no "during"), the words are as before.
const test=require('node:test'),assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
let K;
test.before(async()=>{K=await import(root+'workspace-cad-ko.mjs');});
const say=(params,during='mesh')=>K.cadRefusal({code:'CAD_WORKER',params},null,{during});

test('a stop while dividing the surfaces, with the shape kept, says that trying again has more time',()=>{
 const t=say({reason:'timeout',during:'sampling',model_kept:true});
 assert.equal(t.en,'The time ran out while the surfaces were being divided for meshing. The shape itself is done and kept, so trying again has more time for the surfaces. If it stops again, use a larger mesh size or curve tolerance. The model is unchanged.');
 assert.equal(t.ko,'메시를 위해 곡면을 나누는 동안 시간이 다 되었습니다. 형상 자체는 완성되어 보관되었으므로, 다시 시도하면 곡면에 쓸 시간이 더 있습니다. 다시 멈추면 메시 크기나 곡선 허용오차를 키우세요. 모델은 바뀌지 않았습니다.');
 assert.ok(!/will work|됩니다\./.test(t.en+t.ko.replace('바뀌지 않았습니다.','')),'no promise that it will work');
});

test('without the key, or with it not true, the words are those of any timeout while preparing the faces',()=>{
 const before=say({reason:'timeout',during:'sampling'}).en;
 assert.match(before,/^The CAD worker did not answer in time while preparing the faces for meshing/);
 assert.equal(say({reason:'timeout',during:'sampling',model_kept:false}).en,before);
 assert.equal(say({reason:'timeout',model_kept:true}).en,say({reason:'timeout'}).en);
});
