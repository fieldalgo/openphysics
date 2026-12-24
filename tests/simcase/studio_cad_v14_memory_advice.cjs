// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Version 14 (cad_document_v14.md section 9): the estimate's advisory memory, memory_advice_mb after
// memory_mb in a run and in each sweep point, shown as advice beside the estimate when it is above memory_mb.
'use strict';
const test=require('node:test'),assert=require('node:assert/strict');
const base='../../packages/simcase/src/simcase/studio/static/';
const limits={tetrahedra:600000,memory_mb:8192,time_s:900};

test('a run whose advisory memory is above its estimate shows it as advice; equal shows nothing',async()=>{
 const R=await import(base+'workspace-cad-run.mjs');
 const a={ok:true,tetrahedra:56089,nodes:12000,memory_mb:627,memory_advice_mb:1155,time_s:120,limits};
 assert.equal(R.estimateText(a).en,'Up to about 56,089 tetrahedra, 12,000 nodes, 627 MB and 120 s (limits 600,000 tetrahedra, 8,192 MB, 900 s). These are upper figures, set so that a run is not refused late; a run usually needs less. While solving it may use up to about 1,155 MB (advice only; the run is refused on the 627 MB above).');
 assert.match(R.estimateText(a).ko,/풀이 중에는 약 1,155 MB까지 쓸 수 있습니다\(참고용이며, 거부는 위의 627 MB로 합니다\)\.$/);
 assert.doesNotMatch(R.estimateText({...a,memory_advice_mb:627}).en,/advice/);
 const {memory_advice_mb,...old}=a;
 assert.doesNotMatch(R.estimateText(old).en,/advice/,'an answer without the key, as before');
});

test('a coupled run: the advice comes before the iteration words',async()=>{
 const R=await import(base+'workspace-cad-run.mjs');
 const a={ok:true,tetrahedra:1457,nodes:510,memory_mb:150,memory_advice_mb:181,time_s:11,limits,coupling:{iterations:9,iterations_worst:50,time_worst_s:50}};
 assert.match(R.estimateText(a,{transient:true}).en,/900 s\)\. These are upper figures, set so that a run is not refused late; a run usually needs less\. While solving it may use up to about 181 MB \(advice only; the run is refused on the 150 MB above\)\. The time is for a typical 9 iterations per time step;/);
});

test('a sweep: the largest advisory memory of its points above their estimate; refused points left out',async()=>{
 const R=await import(base+'workspace-cad-run.mjs');
 const a={ok:true,limits,time_s:40,points:[{ok:true,tetrahedra:1000,memory_mb:150,memory_advice_mb:150,time_s:10},
  {ok:true,tetrahedra:4000,memory_mb:170,memory_advice_mb:240,time_s:30},{ok:false,code:'CAD_MESH_LIMIT',memory_advice_mb:99999}]};
 assert.match(R.estimateText(a).en,/While solving, a point may use up to about 240 MB \(advice only; each point is refused on the figure above\)\.$/);
 assert.doesNotMatch(R.estimateText({...a,points:[a.points[0]]}).en,/advice/);
});

test('an order 2 run with both solver paths: the iteration\'s use, and the factorization\'s cap at the limit or its estimate below it',async()=>{
 const R=await import(base+'workspace-cad-run.mjs');
 // the factorization's figure equals the memory limit: a cap, not an expected use; memory_advice_mb is not shown
 const a={ok:true,tetrahedra:120000,nodes:24000,memory_mb:900,memory_advice_mb:8192,memory_iterative_mb:2400,memory_factor_mb:8192,time_s:300,limits,
  element_order:2,quadratic_nodes:160000,unknowns:552000};
 const t=R.estimateText(a);
 assert.match(t.en,/ While solving it should use about 2,400 MB when its iteration is accepted; if it is factored instead, up to 8,192 MB if it factors within the limit, and often much less \(advice only; the run is refused on the 900 MB above\)\.$/);
 assert.doesNotMatch(t.en,/up to about 8,192/);
 assert.match(t.ko,/풀이 중에는 반복이 받아들여지면 약 2,400 MB를 쓸 것입니다\. 대신 인수분해하면 한도 안에서 인수분해될 때 8,192 MB까지이며, 흔히 그보다 훨씬 적습니다\(참고용이며, 거부는 위의 900 MB로 합니다\)\.$/);
 // below the limit the factorization's figure is an estimate
 const b={...a,memory_advice_mb:3100,memory_factor_mb:3100};
 assert.match(R.estimateText(b).en,/when its iteration is accepted; if it is factored instead, about 3,100 MB \(advice only;/);
 assert.match(R.estimateText(b).ko,/대신 인수분해하면 약 3,100 MB입니다\(참고용이며/);
 // without the path keys, as before
 const {memory_iterative_mb,memory_factor_mb,...old}=a;
 assert.match(R.estimateText(old).en,/While solving it may use up to about 8,192 MB \(advice only; the run is refused on the 900 MB above\)\.$/);
});
