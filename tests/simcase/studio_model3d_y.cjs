// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Studio 3D fixes Y1–Y7 (agent round 3D-4), pure helpers.
const test=require('node:test');const assert=require('node:assert/strict');
const fs=require('node:fs');const path=require('node:path');
const STATIC='../../packages/simcase/src/simcase/studio/static/';
const STATIC_DIR=path.join(__dirname,'..','..','packages','simcase','src','simcase','studio','static');
let M;
test.before(async()=>{M=await import(STATIC+'workspace-model3d.mjs');});
const card1=()=>JSON.parse(fs.readFileSync(path.join(STATIC_DIR,'model3d-layer-stack-3d.json'),'utf8'));
const card2=()=>JSON.parse(fs.readFileSync(path.join(STATIC_DIR,'model3d-via-slab-3d.json'),'utf8'));

test('Y5: the whole model\'s Tmax is named only when it differs from the surface maximum (6 significant digits)',()=>{
 const surface=(hi)=>({temperature_min:{value:300,unit:'K'},temperature_max:{value:hi,unit:'K'}});
 const values=(t)=>({temperature_max:{value:t,unit:'K',region:'Si (top)'}});
 assert.equal(M.surfaceSpanText(surface(1127.3312),values(1127.3349)),'Colours span the surface, 300–1127.33 K.');
 assert.equal(M.surfaceSpanText(surface(362.24412),values(362.2991)),'Colours span the surface, 300–362.244 K; the whole model reaches 362.299 K (Tmax).');
 assert.equal(M.SURFACE_END,'(surface)');
});

test('Y2: one mesh-time formatter, worded as an upper bound, for Messages, Mesh 1 and the header',()=>{
 assert.equal(M.meshTimeText(44.9),'up to about 45 s');
 assert.equal(M.meshTimeText(0.4),'up to about 1 s');
 assert.equal(M.meshTimeText(59.4),'up to about 59 s');
 assert.equal(M.meshTimeText(358.5),'up to about 6 min');
 const OFF={ok:false,code:'E-MESH-ESTIMATE',tetrahedra:19215000,limit:600000,suggested_size:6.36,suggested_tetrahedra:597583,suggested_seconds:358.55,
  suggested_minute:12.9,minute_tetrahedra:74830,minute_seconds:44.9};
 assert.equal(M.meshRefusalText(OFF,'um'),'Component 1 needs about 19,215,000 tetrahedra; the limit is 600,000. Element size 6.36 µm: about 597,583 tetrahedra (estimated up to about 6 min). 12.9 µm: under a minute (estimated up to about 45 s).');
 assert.equal(M.studioEstimateText({tetrahedra:74830,seconds:44.9}),'Estimate 75,000 tetrahedra · up to about 45 s');
 assert.equal(M.meshingLabel({expected_s:44.9}),'Meshing (expected up to about 45 s)');
 assert.equal(M.MESH_REFUSED_STATUS,'Mesh is not available: see Messages.');
});
