// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The shared 3D view's edge filter under worker protocol 6 (cad_document_v7.md section 10): a CAD
// display gives two faces per edge and the first segment of each edge; older displays give one face
// per segment.
const test=require('node:test'),assert=require('node:assert/strict');
const base='../../packages/simcase/src/simcase/studio/static/';
const N=0xFFFFFFFF;

test('the 3D view draws a segment when either face of its edge is shown (protocol 6 per edge, else per segment)',async()=>{
 const V=await import(base+'model3d-model.mjs');
 // two edges: [wall, top] over segments 0-1, the seam [wall, 2^32 - 1] over segment 2
 const per=V.segmentFaces(Uint32Array.from([4,7, 4,N]),Uint32Array.from([0,2]),3);
 assert.deepEqual([...per],[4,7, 4,7, 4,N]);
 // an older display: one face per segment
 assert.deepEqual([...V.segmentFaces(Uint32Array.from([3,5]),null,2)],[3,N, 5,N]);
});
