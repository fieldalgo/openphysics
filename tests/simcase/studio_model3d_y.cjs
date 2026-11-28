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
