// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// A sloped extrude side (axis and at null, no shape) in the names panel and the interior hint.
const test=require('node:test');const assert=require('node:assert/strict');
const STATIC='../../packages/simcase/src/simcase/studio/static/';
let M,W;
test.before(async()=>{M=await import(STATIC+'model3d-model.mjs');W=await import(STATIC+'workspace-model3d.mjs');});

const sloped={id:20,axis:null,at:null,area:421.637,exterior:false,tag:null,minus:['Si (top)'],plus:['via'],names:['via.right']};

test('the names panel calls a sloped side "sloped side", not "plane"',()=>{
 const lines=M.faceLines({unit:'um'},sloped);
 assert.equal(lines.title,'Face 20 · sloped side');
 assert.equal(lines.detail,'area 421.637 um² · interior');
 // a curved face keeps its shape's word, an axis-aligned face its plane
 assert.equal(M.faceLines({unit:'m'},{...sloped,shape:'cylinder'}).title,'Face 20 · cylinder');
 assert.equal(M.faceLines({unit:'um'},{...sloped,axis:'z',at:3}).title,'Face 20 · z = 3 um');
});

test('the interior hint names no axis side for a face without an axis',()=>{
 assert.equal(W.interiorHint(sloped),'Interior face: hide via, the region on one side of it, with Regions in the view toolbar to see it.');
 assert.equal(W.interiorHint({...sloped,shape:'cylinder'}),'Interior face: hide via, the region on one side of it, with Regions in the view toolbar to see it.');
 assert.equal(W.interiorHint({...sloped,axis:'x',at:1}),'Interior face: hide via, the region on its +x side, with Regions in the view toolbar to see it.');
 assert.equal(W.interiorHint({...sloped,axis:'z',at:1}),'Interior face: hide via, the region above it, with Regions in the view toolbar to see it.');
});
