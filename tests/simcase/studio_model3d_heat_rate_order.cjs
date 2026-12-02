// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The 3D run's values table: one "Heat rate through <name>" row per fixed-temperature name, in the order of
// the run's heat_rate_by_selection (the document's key order), each the run's value to 6 significant digits.
// Two names that share an edge (x0 and z0 of a unit cube, Q = 1 W/m³, each face -0.5 W by symmetry): the first
// name carries the shared nodes' reaction (tests/simcase/test_thermal3d_shared_edge_heat_rates.py).
const test=require('node:test');const assert=require('node:assert/strict');
const STATIC='../../packages/simcase/src/simcase/studio/static/';
let M;
test.before(async()=>{M=await import(STATIC+'workspace-model3d.mjs');});
const values=rates=>({heat_rate_by_selection:Object.fromEntries(rates.map(([k,v])=>[k,{value:v,unit:'W'}])),
 total_source:{value:1,unit:'W'},balance_residual:{value:-4.4e-16,unit:'W'},relative_balance_residual:{value:2.2e-16,unit:'1'},
 temperature_min:{value:300,unit:'K',position_m:[0,0,0],region:'background'},
 temperature_max:{value:300.29,unit:'K',position_m:[1,1,1],region:'background'}});
const heatRows=v=>M.valuesRows(v,'m').filter(r=>r[0].startsWith('Heat rate through'));

test('the heat-rate rows follow the values order, so swapping the names swaps the rows',()=>{
 // measured on the meshloom route at h = 0.25 m (studies/thermal3d_shared_edge_heat_rates.py --studio)
 assert.deepEqual(heatRows(values([['x0',-0.505084082619136],['z0',-0.4949159173808637]])),
  [['Heat rate through x0','-0.505084 W'],['Heat rate through z0','-0.494916 W']]);
 assert.deepEqual(heatRows(values([['z0',-0.5067090613592138],['x0',-0.4932909386407859]])),
  [['Heat rate through z0','-0.506709 W'],['Heat rate through x0','-0.493291 W']]);
});
