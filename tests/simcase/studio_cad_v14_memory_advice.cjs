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
 assert.equal(R.estimateText(a).en,'About 56,089 tetrahedra, 12,000 nodes, 627 MB and 120 s (limits 600,000 tetrahedra, 8,192 MB, 900 s). While solving it may use up to about 1,155 MB (advice only; the run is refused on the 627 MB above).');
 assert.match(R.estimateText(a).ko,/풀이 중에는 약 1,155 MB까지 쓸 수 있습니다\(참고용이며, 거부는 위의 627 MB로 합니다\)\.$/);
 assert.doesNotMatch(R.estimateText({...a,memory_advice_mb:627}).en,/advice/);
 const {memory_advice_mb,...old}=a;
 assert.doesNotMatch(R.estimateText(old).en,/advice/,'an answer without the key, as before');
});

test('a coupled run: the advice comes before the iteration words',async()=>{
 const R=await import(base+'workspace-cad-run.mjs');
 const a={ok:true,tetrahedra:1457,nodes:510,memory_mb:150,memory_advice_mb:181,time_s:11,limits,coupling:{iterations:9,iterations_worst:50,time_worst_s:50}};
 assert.match(R.estimateText(a,{transient:true}).en,/900 s\)\. While solving it may use up to about 181 MB \(advice only; the run is refused on the 150 MB above\)\. The time is for a typical 9 iterations per time step;/);
});

test('a sweep: the largest advisory memory of its points above their estimate; refused points left out',async()=>{
 const R=await import(base+'workspace-cad-run.mjs');
 const a={ok:true,limits,time_s:40,points:[{ok:true,tetrahedra:1000,memory_mb:150,memory_advice_mb:150,time_s:10},
  {ok:true,tetrahedra:4000,memory_mb:170,memory_advice_mb:240,time_s:30},{ok:false,code:'CAD_MESH_LIMIT',memory_advice_mb:99999}]};
 assert.match(R.estimateText(a).en,/While solving, a point may use up to about 240 MB \(advice only; each point is refused on the figure above\)\.$/);
 assert.doesNotMatch(R.estimateText({...a,points:[a.points[0]]}).en,/advice/);
});
