// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Two rules of the 2D comparison (workspace-physics2d-compare.mjs) on small records, without a solve:
// - records in time pair by the same time, not by index: a shared time at another index of b is found there, and a
//   time that b does not have gives the reason and no numbers;
// - a percent is blank where |a| is round-off next to a large value of the same quantity in run a (a boundary's flow
//   rate of 1e-17 beside one of 1), not only where a is exactly zero.
const test=require('node:test');const assert=require('node:assert/strict');
const STATIC='../../packages/simcase/src/simcase/studio/static/';
const load=()=>import(STATIC+'workspace-physics2d-compare.mjs');

const inTime=values=>({adapter:'flow2d',kind:'flow.transient_navier_stokes2d',time:{unit:'s',values}});

test('records in time pair by the same time: another index of b, or no instant with the reason',async()=>{
 const C=await load();
 const a=inTime([0.5,1,1.5,2]),b=inTime([1,2]);
 assert.equal(C.sameInstant(a,1,b),0,'t = 1 s is instant 1 of a and instant 0 of b');
 assert.equal(C.sameInstant(a,3,b),1,'t = 2 s is instant 3 of a and instant 1 of b');
 assert.equal(C.sameInstant(a,0,b),null,'b has no instant at t = 0.5 s');
 assert.equal(C.sameInstant(a,2,b),null,'b has no instant at t = 1.5 s');
 const none=C.compareRuns(a,b,{instant:0,names:['Run 2','Run 1']});
 assert.equal(none.ok,false);
 assert.deepEqual(none.instant,[0,null]);
 assert.match(none.reason,/Run 1 has no instant at the shown time/);
 assert.equal(none.values,undefined,'no numbers where b has no such instant');
 assert.equal(none.boundaries,undefined);
});

test('a percent is blank where a is round-off next to a large value of the same quantity',async()=>{
 const C=await load();
 const columns=[{key:'flow_rate',title:'Flow rate',unit:'m^2/s'}];
 const rec=rows=>({adapter:'flow2d',kind:'flow.stokes2d',boundary:{columns,rows}});
 const a=rec([{name:'inlet',flow_rate:1},{name:'wall',flow_rate:1e-17}]);
 const b=rec([{name:'inlet',flow_rate:1.5},{name:'wall',flow_rate:-2e-17}]);
 const t=C.compareBoundaries(a,b),cell=name=>t.rows.find(r=>r.name===name).cells.flow_rate;
 assert.equal(cell('inlet').percent,50);
 assert.equal(cell('wall').a,1e-17);
 assert.equal(cell('wall').diff,-3e-17);
 assert.equal(cell('wall').percent,null,'|a| = 1e-17 is below 1e-12 of 1: no "-300 %"');
 assert.equal(C.differenceCells(cell('wall'))[3],'');
 // the same small value with no large one beside it is a quantity of its own size: its percent is kept
 const small=C.compareBoundaries(rec([{name:'wall',flow_rate:1e-17}]),rec([{name:'wall',flow_rate:-2e-17}]));
 assert.equal(small.rows[0].cells.flow_rate.percent,-300);
});
