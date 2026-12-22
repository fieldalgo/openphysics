// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// A map node without a value (NaN: the potential an insulating body holds in a Joule or electric run's field) is
// drawn in a neutral grey; every finite value keeps its colour.
const test=require('node:test'),assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';

test('a node without a value is grey; the colour map is unchanged elsewhere',async()=>{
 const M=await import(root+'workspace-model3d.mjs');
 for(const t of [NaN,Infinity,-Infinity,undefined])assert.deepEqual(M.temperatureColor(t,0,1),[0.62,0.62,0.62],String(t));
 assert.deepEqual(M.temperatureColor(0,0,1),[0.231,0.298,0.753]);
 assert.deepEqual(M.temperatureColor(1,0,1),[0.706,0.016,0.15]);
 assert.deepEqual(M.temperatureColor(5,5,5),M.temperatureColor(0.5,0,1),'a flat range is mid-scale, as before');
});
