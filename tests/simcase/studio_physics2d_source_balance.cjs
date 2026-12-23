// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The 2D page's balance line for a Darcy model whose fluid comes from inside only (review A9): the net against the
// source, in English and Korean, not "no inflow".
const test=require('node:test');
const assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
let P;
test.before(async()=>{P=await import(root+'workspace-physics2d.mjs');});
const record={balance:{what:'flow',sum:6.0000001e-5,largest_inflow:0,ratio:1.6e-9,ratio_of:'source',source:6e-5,net:1e-13,unit:'m^2/s'}};

test('A9: fluid from inside only is measured against its source', ()=>{
 const line=P.balanceText(record);
 assert.ok(!line.includes('no inflow;'),line);
 assert.match(line,/^sum of the outward flow rates .* m²\/s − source .* m²\/s = .* m²\/s; .* of the source \(no inflow through a boundary\)$/);
 assert.equal(Object.keys(P.STRINGS.en).filter(k=>!(k in P.STRINGS.ko)).length,0);
 assert.ok('balance_source_only' in P.STRINGS.ko);
});

test('A9: with an inflow the line is as before', ()=>{
 const line=P.balanceText({balance:{what:'flow',sum:1e-5,largest_inflow:2e-5,ratio:0,source:1e-5,net:0,unit:'m^2/s'}});
 assert.match(line,/of the largest inflow/);
});
