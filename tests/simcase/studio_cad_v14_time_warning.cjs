// Version 14 (cad_document_v14.md section 9, "Time warning"): Studio warns, beside the estimate, when the
// typical time is over the study time limit, and never refuses for it.
'use strict';
const test=require('node:test'),assert=require('node:assert/strict');
const base='../../packages/simcase/src/simcase/studio/static/';
const limits={tetrahedra:600000,memory_mb:8192,time_s:900};

test('a run whose typical time is over the limit is warned, with its time, the limit and a coarser mesh',async()=>{
 const R=await import(base+'workspace-cad-run.mjs');
 const w=R.estimateWarning({tetrahedra:200000,nodes:40000,memory_mb:900,time_s:1234,limits});
 assert.equal(w.key,'time_over_limit');
 assert.deepEqual(w.params,{time_s:1234,limit_s:900});
 assert.equal(w.en,'The time, up to about 1,234 s, is over the study time limit of 900 s. A coarser mesh shortens it. The run can still be started; it stops at the limit.');
 assert.equal(w.ko,'시간은 많아야 약 1,234초로, 연구 시간 한도 900초를 넘습니다. 메시를 더 성기게 하면 줄어듭니다. 실행은 그대로 시작할 수 있으며, 한도에 이르면 멈춥니다.');
});

test('a coupled run names its typical iteration count; a worst time over the limit alone gives no warning',async()=>{
 const R=await import(base+'workspace-cad-run.mjs');
 const a={tetrahedra:50000,nodes:9000,memory_mb:500,time_s:950,limits,coupling:{iterations:9,iterations_worst:50,time_worst_s:5200}};
 const w=R.estimateWarning(a);
 assert.deepEqual(w.params,{time_s:950,limit_s:900,iterations:9});
 assert.match(w.en,/^The typical time, about 950 s \(9 iterations\), is over the study time limit of 900 s\./);
 assert.match(w.ko,/^보통 시간 약 950초\(반복 9회 기준\)가 연구 시간 한도 900초를 넘습니다\./);
 // a transient coupled run: the count is per time step
 const t=R.estimateWarning(a,{transient:true});
 assert.match(t.en,/^The typical time, about 950 s \(9 iterations per time step\), is over/);
 assert.match(t.ko,/^보통 시간 약 950초\(시간 단계마다 반복 9회 기준\)가/);
 assert.equal(R.estimateWarning({...a,time_s:120}),null,'time_worst_s over the limit: shown in the words, no warning');
 assert.equal(R.estimateWarning({...a,time_s:900}),null,'at the limit is not over it');
});

test('a sweep is warned for the points whose time is over the limit, named by their values',async()=>{
 const R=await import(base+'workspace-cad-run.mjs');
 const a={ok:true,limits,time_s:2600,points:[
  {ok:true,tetrahedra:1000,memory_mb:100,time_s:300},
  {ok:true,tetrahedra:9000,memory_mb:300,time_s:1000},
  {ok:false,code:'CAD_MESH_LIMIT'},
  {ok:true,tetrahedra:12000,memory_mb:400,time_s:1300,coupling:{iterations:6,iterations_worst:50,time_worst_s:9000}}]};
 const w=R.estimateWarning(a,{values:[0.5,1,2,4]});
 assert.deepEqual(w.params,{time_s:1300,limit_s:900,iterations:6,points:[1,4]});
 assert.equal(w.en,'At points 1, 4, the typical time, about 1,300 s at most (6 iterations), is over the study time limit of 900 s. A coarser mesh shortens it. The run can still be started; it stops at the limit.');
 assert.match(w.ko,/^점 1, 4에서 보통 시간 약 1,300초\(가장 긴 점, 반복 6회 기준\)가/);
 // the sum over the points is over the limit but no point is: a sweep as a whole has no time limit
 assert.equal(R.estimateWarning({...a,points:[a.points[0],a.points[0],a.points[0],a.points[0]],time_s:1200},{values:[1,2,3,4]}),null);
 // without the study's values the points are numbered from 1
 assert.deepEqual(R.estimateWarning(a).params.points,[2,4]);
});

test('estimateCadRun returns the warning beside the words and is not a refusal',async()=>{
 const R=await import(base+'workspace-cad-run.mjs');
 const answer={ok:true,tetrahedra:200000,nodes:40000,memory_mb:900,time_s:1234,limits};
 const doc={version:14,studies:[{id:'study3',kind:'steady_heat'}]};
 const r=await R.estimateCadRun({post:async()=>answer,doc,study:'study3',settings:{h_mm:0.2}});
 assert.equal(r.refusal,undefined);
 assert.equal(r.warning.key,'time_over_limit');
 assert.match(r.words.en,/^Up to about 200,000 tetrahedra/);
 const ok=await R.estimateCadRun({post:async()=>({...answer,time_s:12}),doc,study:'study3',settings:{h_mm:2}});
 assert.equal(ok.warning,undefined,'no warning under the limit');
 // a sweep's values come from the study
 const sweepDoc={version:14,studies:[{id:'study3',kind:'steady_heat'},{id:'study4',kind:'sweep',study:'study3',values:[10,20]}]};
 const s=await R.estimateCadRun({post:async()=>({ok:true,limits,time_s:1900,points:[{ok:true,tetrahedra:1,memory_mb:1,time_s:950},{ok:true,tetrahedra:1,memory_mb:1,time_s:950}]}),doc:sweepDoc,study:'study4',settings:{}});
 assert.deepEqual(s.warning.params.points,[10,20]);
 // a transient coupled study: the warning's count is per time step, as the estimate's words
 const tdoc={version:14,studies:[{id:'study9',kind:'joule',time:{end_s:4,steps:4}}]};
 const tr=await R.estimateCadRun({post:async()=>({...answer,coupling:{iterations:9,iterations_worst:50,time_worst_s:6000}}),doc:tdoc,study:'study9',settings:{}});
 assert.match(tr.warning.en,/\(9 iterations per time step\)/);
});

test('the route\'s own warning is worded as given, and an answer with no warning key falls back to the numbers',async()=>{
 const R=await import(base+'workspace-cad-run.mjs');
 // the server decides: its params are used even where the numbers alone would say otherwise
 const a={ok:true,tetrahedra:1,nodes:1,memory_mb:1,time_s:950,limits,coupling:{iterations:9,iterations_worst:50,time_worst_s:5000},
  warning:{key:'time_over_limit',params:{time_s:950,limit_s:900,iterations:9}}};
 const w=R.estimateWarning(a,{transient:true});
 assert.deepEqual(w.params,{time_s:950,limit_s:900,iterations:9});
 assert.equal(w.en,'The typical time, about 950 s (9 iterations per time step), is over the study time limit of 900 s. A coarser mesh shortens it. The run can still be started; it stops at the limit.');
 const sweep={ok:true,limits,time_s:1900,points:[{ok:true,time_s:950},{ok:true,time_s:950}],warning:{key:'time_over_limit',params:{time_s:950,limit_s:900,points:[0.5,1]}}};
 assert.match(R.estimateWarning(sweep).en,/^At points 0\.5, 1, the time, up to about 950 s at the longest point,/);
 // an unknown warning key is not worded as a time warning
 assert.equal(R.estimateWarning({...a,warning:{key:'something_else',params:{}}}),null);
 // no warning key: the rule from the numbers, as for a server before the route's warning
 const {warning,...old}=a;
 assert.deepEqual(R.estimateWarning(old).params,{time_s:950,limit_s:900,iterations:9});
});
