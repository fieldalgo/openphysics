// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD stage 6c session files: a model3d session keeps sweep run records (cad-sweep-v1) beside the other
// runs, and writing then reading it gives back the document and every record exactly. The sweep record
// is built as track A's summary test builds it: the contract's example document and track C's electric
// record as each finished point (tests/simcase/cad_study_records.json), read by isCadSweepRecord.
const test=require('node:test'),assert=require('node:assert/strict');
const fs=require('node:fs'),path=require('node:path');
const base='../../packages/simcase/src/simcase/studio/static/';
let S,C,M;
test.before(async()=>{S=await import(base+'workspace-model3d-session.mjs');C=await import(base+'workspace-cad-schema.mjs');M=await import(base+'workspace-cad-summary.mjs');});
const load=name=>JSON.parse(fs.readFileSync(path.join(__dirname,name),'utf8')).records;
function sweepRecord(){
 const page=fs.readFileSync(path.join(__dirname,'../../docs/packages/simcase/cad_document_v12.md'),'utf8');
 const doc=JSON.parse(/```json\n([\s\S]*?)\n```/.exec(page)[1]),e=load('cad_study_records.json').electric;
 const summary=M.cadRecordSummary(e);
 return {result:'cad-sweep-v1',run:'r1',document:doc,study:'study8',settings:{h_mm:10},versions:structuredClone(e.versions),
  values:{parameter:structuredClone(doc.studies[1].parameter),points:[
   {value:10,status:'done',mesh_key:e.mesh_key,mesh:{nodes:e.mesh.nodes,tetrahedra:e.mesh.tetrahedra},summary},
   {value:20,status:'refused',code:'CAD_MESH_LIMIT',path:null,params:{reason:'elements',estimate:7e5,limit:6e5}},
   {value:40,status:'done',mesh_key:e.mesh_key,mesh:{nodes:e.mesh.nodes,tetrahedra:e.mesh.tetrahedra},summary},
   {value:80,status:'cancelled'}]}};
}

test('a session with a sweep run is written and read back exactly',()=>{
 const r=sweepRecord(),runs=[r,load('cad_study_records.json').electric];
 assert.equal(M.isCadSweepRecord(r),true);
 const doc=C.readCadDocument(r.document);
 const text=S.writeModel3dSession(doc,null,runs),parsed=JSON.parse(text);
 assert.deepEqual(parsed.runs.map(x=>x.result),['cad-sweep-v1','cad-electric-v1']);
 const back=S.readModel3dSession(parsed);
 assert.deepEqual(back.document,doc);
 assert.deepEqual(back.runs,runs,'every record comes back exactly');
 assert.equal(S.writeModel3dSession(back.document,null,back.runs),text,'and writes the same text again');
});

test('a broken sweep record is refused on writing and on reading, in the existing words',()=>{
 const r=sweepRecord(),doc=C.readCadDocument(r.document);
 const bad={...r,values:{...r.values,points:[...r.values.points,{value:160,status:'lost'}]}};
 assert.throws(()=>S.writeModel3dSession(doc,null,[bad]),/CAD sessions cannot contain incompatible solver runs\./);
 const parsed=JSON.parse(S.writeModel3dSession(doc,null,[r]));
 parsed.runs[0]={...parsed.runs[0],field:{}};
 assert.throws(()=>S.readModel3dSession(parsed),/Invalid CAD heat record in Run 1\./);
});
