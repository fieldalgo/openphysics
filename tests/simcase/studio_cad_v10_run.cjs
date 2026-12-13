// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD stage 6a runs as jobs in Studio (cad_document_v10.md section 10): start, follow the phase and
// the completed intervals, finish with a record or a refusal, and cancel; a cancelled or timed-out run
// and a busy server are notices. A scripted server stands in for the routes.
const test=require('node:test'),assert=require('node:assert/strict');
const base='../../packages/simcase/src/simcase/studio/static/';
let J;
test.before(async()=>{J=await import(base+'workspace-cad-run.mjs');});

const doc={format:'openphysics-cad',version:10,name:'Busbar',unit:'mm',next_id:13,files:[],workplanes:[],commands:[],materials:[],bodies:[],interfaces:[],conditions:[],
 studies:[{id:'study9',name:'Warm-up',kind:'joule',initial_kelvin:293.15,time:{end_s:600,steps:120,save_every:10}}]};
const study=doc.studies[0];
// a server that answers the start, then each status in turn
function server(start,statuses){
 const log=[];let i=0;
 return {log,post:async(route,body)=>{log.push(['POST',route,body]);return route.endsWith('/cancel')?{ok:true}:start;},
  get:async route=>{log.push(['GET',route]);return statuses[Math.min(i++,statuses.length-1)];}};
}
const fast={every:0,wait:async()=>{}};

test('the progress line names the phase, the step and the time left',()=>{
 assert.deepEqual(J.progressText({phase:'mesh',estimate_s:12.4}),{en:'Meshing · about 12 s left',ko:'메시 만드는 중 · 약 12초 남음'});
 assert.deepEqual(J.progressText({phase:'heat',interval:42,intervals:120,estimate_s:65}),{en:'Solving the heat · step 42 of 120 · about 1 min 5 s left',ko:'열 푸는 중 · 120단계 중 42단계 · 약 1분 5초 남음'});
 assert.equal(J.progressText({phase:'electric',elapsed_s:3,estimate_s:null}).en,'Solving the electric field · 3 s so far');
 assert.equal(J.progressText({}).en,'Starting');
});

test('a run starts with the study and the mesh settings, follows its progress and ends with its record',async()=>{
 const record={result:'cad-joule-v1',study:'study9'};
 const s=server({run:'r1'},[{status:'running',phase:'mesh',interval:0,intervals:120,elapsed_s:1,estimate_s:4},{status:'running',phase:'heat',interval:60,intervals:120,elapsed_s:10,estimate_s:10},{status:'done',record}]);
 const seen=[];
 const job=J.startCadRun({post:s.post,get:s.get,doc,study,settings:{h_mm:2,curve_tolerance_mm:0.05},onUpdate:st=>seen.push(st.status==='running'?st.progress.en:st.status),...fast});
 const last=await job.done;
 assert.deepEqual(s.log[0],['POST','/api/model3d/cad/runs',{document:doc,study:'study9',h_mm:2,curve_tolerance_mm:0.05}]);
 assert.equal(s.log[1][1],'/api/model3d/cad/runs/r1');
 assert.deepEqual(seen,['starting','Meshing · about 4 s left','Solving the heat · step 60 of 120 · about 10 s left','done']);
 assert.equal(last.record,record);
 assert.equal(J.isStudyRecord(record,study),true);assert.equal(J.isStudyRecord({result:'cad-electric-v1'},study),false);
});

test('a refused start or run is worded from its code and params; a timeout is a notice',async()=>{
 const refused=await J.startCadRun({...server({ok:false,code:'CAD_MATERIAL_PROPERTY',params:{body:'body3',material:'mat4',property:'density'}},[]),doc,study,settings:{h_mm:2},...fast}).done;
 assert.equal(refused.status,'refused');assert.match(refused.words.en,/needs the density of body3/);
 const later=await J.startCadRun({...server({run:'r2'},[{status:'refused',code:'CAD_HEAT',params:{reason:'balance',error_rel:2e-6,interval:3}}]),doc,study,settings:{h_mm:2},...fast}).done;
 assert.equal(later.status,'refused');assert.match(later.words.en,/time step 3/);
 const timeout=await J.startCadRun({...server({run:'r3'},[{status:'refused',code:'CAD_RUN_TIMEOUT'}]),doc,study,settings:{h_mm:2},...fast}).done;
 assert.equal(timeout.status,'notice');assert.match(timeout.words.en,/longer than the server allows/);
 const busy=await J.startCadRun({...server({ok:false,code:'CAD_HEAT_BUSY'},[]),doc,study,settings:{h_mm:2},...fast}).done;
 assert.equal(busy.status,'notice');
 const steady=server({run:'r4'},[{status:'done',record:{result:'cad-steady-heat-v3'}}]);
 await J.startCadRun({post:steady.post,get:steady.get,doc,settings:{h_mm:2},...fast}).done;
 assert.deepEqual(steady.log[0][2],{document:doc,h_mm:2},'a steady run names no study');
});

test('cancel asks the server to end the run and ends as a notice that saves nothing',async()=>{
 let release;const gate=new Promise(r=>{release=r;});
 const s=server({run:'r5'},[{status:'running',phase:'heat',interval:1,intervals:120}]);
 const job=J.startCadRun({post:s.post,get:s.get,doc,study,settings:{h_mm:2},every:0,wait:()=>gate});
 while(!job.id)await new Promise(r=>setImmediate(r));
 await new Promise(r=>setImmediate(r));
 job.cancel();release();
 const last=await job.done;
 assert.equal(last.status,'notice');assert.equal(last.refusal.code,'CAD_RUN_CANCELLED');
 assert.equal(last.words.en,'The run was cancelled. Nothing was saved; the model is unchanged.');
 assert.ok(s.log.some(([m,r])=>m==='POST'&&r==='/api/model3d/cad/runs/r5/cancel'));
 const gone=await J.startCadRun({...server({run:'r6'},[{status:'cancelled'}]),doc,study,settings:{h_mm:2},...fast}).done;
 assert.equal(gone.refusal.code,'CAD_RUN_CANCELLED','a run the server reports cancelled');
});
