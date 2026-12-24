// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD stage 7d Studio (cad_document_v15.md section 8): the estimate of a study on several meshes, its
// `meshes` (from the server), worded after the size of the largest mesh; a study on one mesh reads as version 14.
'use strict';
const test=require('node:test'),assert=require('node:assert/strict');
const base='../../packages/simcase/src/simcase/studio/static/';
const limits={tetrahedra:600000,memory_mb:8192,time_s:900};

test('a study on two meshes: the size of the largest, then each mesh with its parts',async()=>{
 const R=await import(base+'workspace-cad-run.mjs');
 const a={ok:true,tetrahedra:9200,nodes:2100,memory_mb:230,memory_advice_mb:230,time_s:14,
  meshes:[{parts:['heat'],h_mm:2,tetrahedra:1457,nodes:510},{parts:['structure'],h_mm:1.3,curve_tolerance_mm:0.05,tetrahedra:9200,nodes:2100}],limits};
 const w=R.estimateText(a);
 assert.equal(w.en,'Up to about 9,200 tetrahedra, 2,100 nodes, 230 MB and 14 s (limits 600,000 tetrahedra, 8,192 MB, 900 s). These are upper figures, set so that a run is not refused late; a run usually needs less. The size is the largest of 2 meshes: heat h 2 mm: about 1,457 tetrahedra and 510 nodes; structure h 1.3 mm, curve tolerance 0.05 mm: about 9,200 tetrahedra and 2,100 nodes.');
 assert.match(w.ko,/크기는 메시 2개 가운데 가장 큰 것입니다: 열 h 2 mm: 사면체 약 1,457개, 절점 510개; 구조 h 1\.3 mm, 곡선 허용 오차 0\.05 mm: 사면체 약 9,200개, 절점 2,100개\.$/);
});

test('parts sharing a mesh are named together; the coupled words and the advice still follow',async()=>{
 const R=await import(base+'workspace-cad-run.mjs');
 const a={ok:true,tetrahedra:8000,nodes:1800,memory_mb:200,memory_advice_mb:260,time_s:40,coupling:{iterations:9,iterations_worst:50,time_worst_s:220},
  meshes:[{parts:['electric'],h_mm:0.5,tetrahedra:8000,nodes:1800},{parts:['heat','structure'],h_mm:1,tetrahedra:1100,nodes:300}],limits};
 const en=R.estimateText(a,{transient:true}).en;
 assert.match(en,/The size is the largest of 2 meshes: electric h 0\.5 mm: about 8,000 tetrahedra and 1,800 nodes; heat and structure h 1 mm: about 1,100 tetrahedra and 300 nodes\. While solving it may use up to about 260 MB/);
 assert.match(en,/The time is for a typical 9 iterations per time step; at the limit of 50 iterations, about 220 s\.$/);
});

test('one mesh, or none listed: the words of version 14',async()=>{
 const R=await import(base+'workspace-cad-run.mjs');
 const a={ok:true,tetrahedra:1457,nodes:510,memory_mb:150,time_s:8,limits};
 const v14=R.estimateText(a).en;
 assert.equal(R.estimateText({...a,meshes:[{parts:['heat'],h_mm:2,tetrahedra:1457,nodes:510}]}).en,v14);
 assert.doesNotMatch(v14,/meshes/);
});
