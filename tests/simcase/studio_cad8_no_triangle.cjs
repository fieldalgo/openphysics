// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// A condition on a face the volume mesh gives no triangle (version 16 section 11; the server refuses it after meshing
// and before the solve, CAD_MESH_UNSUPPORTED no_triangle with the face and the condition): the words, and the face the
// refusal offers to select. On NIST FTC-11 (AP242 e2) the mesher leaves face 1227 without a triangle.
const test=require('node:test'),assert=require('node:assert/strict');
const base='../../packages/simcase/src/simcase/studio/static/';
let K;
test.before(async()=>{K=await import(base+'workspace-cad-ko.mjs');});
test('a condition on a face with no triangle: the face and condition, what to do, and the face to select',async()=>{
 const reply={ok:false,code:'CAD_MESH_UNSUPPORTED',refused:'x',params:{reason:'no_triangle',face:'body3/import2/face/1227',condition:'bc6'}};
 const r=K.cadRefusal(reply);
 assert.equal(r.en,'Face body3/import2/face/1227 of condition bc6 gets no triangle in the volume mesh, so the condition would act on nothing. Take the face out of the condition, or mesh with a smaller size.');
 assert.equal(r.ko,'조건 bc6의 면 body3/import2/face/1227이(가) 볼륨 메시에서 삼각형을 하나도 받지 못해, 그 조건은 아무것에도 작용하지 않습니다. 그 면을 조건에서 빼거나, 더 작은 크기로 메시를 만드세요.');
 const M=await import(base+'workspace-cad-mesh.mjs');
 const e=M.refusalError(reply,{version:16},'fallback',en=>en);
 assert.equal(e.message,r.en);
 assert.deepEqual(e.faces,['body3/import2/face/1227']);
});
