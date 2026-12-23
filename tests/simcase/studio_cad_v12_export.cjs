// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD stage 6c exports in Studio (cad_document_v12.md section 10), on the server's records: the choices a
// record offers, the tables written in the browser with Studio's functions under the contract's file
// name, the server routes and bodies, the file name from Content-Disposition, and a refusal worded.
const test=require('node:test'),assert=require('node:assert/strict');
const fs=require('node:fs'),path=require('node:path');
const base='../../packages/simcase/src/simcase/studio/static/';
let X,M;
test.before(async()=>{X=await import(base+'workspace-cad-export.mjs');M=await import(base+'workspace-cad-summary.mjs');});
const load=name=>JSON.parse(fs.readFileSync(path.join(__dirname,name),'utf8')).records;

test('the exports a record offers',()=>{
 const s=load('cad_study_records.json');
 assert.deepEqual(X.exportChoices(s.electric).map(c=>c.key),['summary','msh','vtu','bundle']);
 assert.deepEqual(X.exportChoices(s.transient_heat).map(c=>c.key),['summary','time_series','msh','vtu','bundle']);
 assert.match(X.exportChoices(s.transient_heat).find(c=>c.key==='vtu').en,/ZIP/);
 // a record whose values keep a heat part's times but whose field keeps one map exports one VTU
 const oneMap={...s.electric,result:'cad-structural-v2',values:{...s.electric.values,heat:{times_s:[0,1,2]}}};
 assert.equal(X.hasTimeSeries(oneMap),true);
 assert.equal(X.exportChoices(oneMap).find(c=>c.key==='vtu').en,'Results (VTU)');
 assert.deepEqual(X.exportRequest('vtu',oneMap),['/api/model3d/cad/export/vtu',{record:oneMap,time_index:-1}]);
 assert.deepEqual(X.exportChoices({...s.electric,maps:'not kept'}).map(c=>c.key),['summary','bundle']);
});

test('the tables are written in the browser with the same bytes as the document operations write them',async()=>{
 const s=load('cad_study_records.json');
 const sum=await X.exportRecord('summary',s.electric);
 assert.equal(sum.text,M.cadSummaryCsv(s.electric));
 assert.equal(sum.name,`${s.electric.document.name}-${s.electric.study}.csv`.replace(/[^A-Za-z0-9._-]/g,'_'));
 const ts=await X.exportRecord('time_series',s.transient_heat);
 assert.equal(ts.text,M.cadTimeSeriesCsv(s.transient_heat));
 assert.match(ts.text,/^time_s,/);
});

test('server exports: route, body, file name, refusal',async()=>{
 const s=load('cad_study_records.json'),calls=[];
 const ok=async(route,init)=>{calls.push([route,JSON.parse(init.body)]);return {ok:true,status:200,headers:{get:h=>h==='content-disposition'?'attachment; filename="Busbar-study8.msh"':null},blob:async()=>new Blob(['$MeshFormat'])};};
 const m=await X.exportRecord('msh',s.electric,{fetchImpl:ok});
 assert.equal(m.name,'Busbar-study8.msh');
 assert.deepEqual(calls[0],['/api/model3d/cad/export/msh',{record:s.electric}]);
 // a record with saved maps leaves time_index out (its ZIP; -1 is refused there); one without keeps -1
 await X.exportRecord('vtu',s.transient_heat,{fetchImpl:ok});
 assert.deepEqual(calls[1],['/api/model3d/cad/export/vtu',{record:s.transient_heat}]);
 await X.exportRecord('vtu',s.joule,{fetchImpl:ok});
 assert.deepEqual(calls[2],['/api/model3d/cad/export/vtu',{record:s.joule}]);
 await X.exportRecord('vtu',s.electric,{fetchImpl:ok});
 assert.deepEqual(calls[3],['/api/model3d/cad/export/vtu',{record:s.electric,time_index:-1}]);
 const noName=async()=>({ok:true,status:200,headers:{get:()=>null},blob:async()=>new Blob([])});
 assert.match((await X.exportRecord('vtu',s.transient_heat,{fetchImpl:noName})).name,/\.zip$/,'a time series comes as a ZIP');
 assert.match((await X.exportRecord('bundle',s.electric,{fetchImpl:noName})).name,/\.zip$/);
 const refused=async()=>({ok:false,status:400,json:async()=>({code:'CAD_EXPORT',params:{reason:'meshio'}})});
 const r=await X.exportRecord('vtu',s.electric,{fetchImpl:refused});
 assert.equal(r.refusal.code,'CAD_EXPORT');
 assert.match(r.words.en,/simcase\[export\] \(meshio\)/);
 assert.equal(X.dispositionName("attachment; filename*=UTF-8''Bar%20x.vtu"),'Bar x.vtu');
 // the server answers a refusal with HTTP 200 and JSON: worded, not saved as the file
 const refused200=async()=>({ok:true,status:200,headers:{get:h=>h==='content-type'?'application/json':null},
  json:async()=>({ok:false,code:'CAD_SCHEMA',refused:'time_index: an integer from 0 to 2 for this record, got -1',path:'/time_index'}),blob:async()=>new Blob(['{}'])});
 const r200=await X.exportRecord('vtu',s.transient_heat,{fetchImpl:refused200});
 assert.equal(r200.refusal.code,'CAD_SCHEMA');assert.equal(r200.refusal.path,'/time_index');
 assert.equal(r200.blob,undefined);assert.ok(r200.words.en&&r200.words.ko);
});

test('a run\'s measured cost is shown in words, and its absence is fine',async()=>{
 const R=await import(base+'workspace-cad-run.mjs');
 assert.deepEqual(R.measuredText({measured:{elapsed_s:4.2345,phases:{mesh:1},max_rss_mb:310.4}}),{en:'Took 4.23 s, at most 310 MB',ko:'4.23초 걸림, 최대 310 MB'});
 assert.deepEqual(R.measuredText({measured:{elapsed_s:12,phases:{},max_rss_mb:null}}),{en:'Took 12 s',ko:'12초 걸림'});
 assert.equal(R.measuredText({}),null);
});
