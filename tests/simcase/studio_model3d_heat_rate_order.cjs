// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The 3D run's values table and Compare for two fixed temperatures that share an edge (x0 and z0 of a unit cube,
// Q = 1 W/m³, each face -0.5 W by symmetry). The run splits the shared edge (heat_rate_rule "boundary-flux"), so
// the rows follow the document's key order and the values do not depend on it
// (tests/simcase/test_thermal3d_shared_edge_heat_rates.py). A run saved before that split has no heat_rate_rule:
// its table says so, and Compare notes the rows against a run saved after.
const test=require('node:test');const assert=require('node:assert/strict');
const STATIC='../../packages/simcase/src/simcase/studio/static/';
let M,C;
test.before(async()=>{M=await import(STATIC+'workspace-model3d.mjs');C=await import(STATIC+'workspace-model3d-compare.mjs');});
const values=(rates,rule='boundary-flux')=>({heat_rate_by_selection:Object.fromEntries(rates.map(([k,v])=>[k,{value:v,unit:'W'}])),
 ...(rule?{heat_rate_rule:rule}:{}),
 total_source:{value:1,unit:'W'},balance_residual:{value:-4.4e-16,unit:'W'},relative_balance_residual:{value:2.2e-16,unit:'1'},
 temperature_min:{value:300,unit:'K',position_m:[0,0,0],region:'background'},
 temperature_max:{value:300.29,unit:'K',position_m:[1,1,1],region:'background'},
 mesh:{nodes:172,tetrahedra:506,route:'meshloom'}});
const heatRows=v=>M.valuesRows(v,'m').filter(r=>r[0].startsWith('Heat rate'));
// measured on the meshloom route at h = 0.25 m (studies/thermal3d_shared_edge_heat_rates.py --studio)
const NOW=[['x0',-0.4983784571347979],['z0',-0.5016215428652018]];
const BEFORE=[['x0',-0.505084082619136],['z0',-0.4949159173808637]];          // the first name took the edge

test('a run: one row per fixed temperature in document order, the same values in either order',()=>{
 assert.deepEqual(heatRows(values(NOW)),[['Heat rate through x0','-0.498378 W'],['Heat rate through z0','-0.501622 W']]);
 assert.deepEqual(heatRows(values([...NOW].reverse())),[['Heat rate through z0','-0.501622 W'],['Heat rate through x0','-0.498378 W']]);
});

test('a run saved before the split says so under its heat rates; one fixed temperature needs no note',()=>{
 assert.deepEqual(heatRows(values(BEFORE,null)),[['Heat rate through x0','-0.505084 W'],['Heat rate through z0','-0.494916 W'],
  ['Heat rates',M.EARLIER_HEAT_RATES]]);
 assert.equal(M.EARLIER_HEAT_RATES,'saved before heat rates split shared edges: a fixed temperature that shares an edge with another took all of it. Run again for the current values.');
 assert.deepEqual(heatRows(values([['z0',-1]],null)),[['Heat rate through z0','-1 W']]);
});

test('Compare: a run saved before the split against one after notes each heat-rate row; two of a kind do not',()=>{
 const doc={physics:{heat:{type:'thermal.steady3d',prescribed_temperature:{x0:'300 K',z0:'300 K'}}}};
 const rec=v=>({document:doc,values:v});
 assert.deepEqual(C.keyNotes(rec(values(BEFORE,null)),rec(values(NOW))),{
  'Heat rate through x0':'run A was saved before heat rates split shared edges; run it again to compare x0',
  'Heat rate through z0':'run A was saved before heat rates split shared edges; run it again to compare z0'});
 assert.equal(C.keyNotes(rec(values(NOW)),rec(values(BEFORE,null)))['Heat rate through x0'],
  'run B was saved before heat rates split shared edges; run it again to compare x0');
 assert.deepEqual(C.keyNotes(rec(values(NOW)),rec(values(NOW))),{});
 assert.deepEqual(C.keyNotes(rec(values(BEFORE,null)),rec(values(BEFORE,null))),{});
});
