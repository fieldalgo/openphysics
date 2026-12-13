// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD stage 6a session files (cad_document_v10.md section 10: "this version does not change a file or
// session format that holds them"): a model3d session keeps study run records beside steady ones, and
// writing then reading it gives back the document and every record exactly. The records are track C's
// (tests/simcase/cad_study_records.json, read by track A's isCadStudyRecord).
const test=require('node:test'),assert=require('node:assert/strict');
const {readFileSync}=require('node:fs'),{join}=require('node:path');
const base='../../packages/simcase/src/simcase/studio/static/';
let S,H,C;
test.before(async()=>{S=await import(base+'workspace-model3d-session.mjs');H=await import(base+'workspace-cad-heat-record.mjs');C=await import(base+'workspace-cad-schema.mjs');});
// the model as Studio holds it: read, so upgraded to the current version; the records keep their own
const current=doc=>C.readCadDocument(doc);
const records=JSON.parse(readFileSync(join(__dirname,'cad_study_records.json'),'utf8')).records;

test('a session with study runs is written and read back exactly',()=>{
 const runs=[records.transient_heat,records.electric,records.joule];
 for(const r of runs)assert.equal(H.isCadStudyRecord(r),true,r.result);
 const doc=current(records.joule.document);
 const text=S.writeModel3dSession(doc,null,runs),parsed=JSON.parse(text);
 assert.equal(parsed.version,2,'a CAD session with runs is version 2, as before');
 assert.deepEqual(parsed.runs.map(r=>r.result),['cad-transient-heat-v1','cad-electric-v1','cad-joule-v1']);
 const back=S.readModel3dSession(parsed);
 assert.deepEqual(back.document,doc);
 assert.deepEqual(back.runs,runs,'every record comes back exactly');
 assert.equal(S.writeModel3dSession(back.document,null,back.runs),text,'and writes the same text again');
});

test('a broken study record is refused on writing and on reading, in the existing words',()=>{
 const doc=current(records.joule.document),bad={...records.electric,values:{...records.electric.values,power_w:'x'}};
 assert.throws(()=>S.writeModel3dSession(doc,null,[bad]),/CAD sessions cannot contain incompatible solver runs\./);
 const parsed=JSON.parse(S.writeModel3dSession(doc,null,[records.electric]));
 parsed.runs[0]={...parsed.runs[0],result:'cad-plasma-v1'};
 assert.throws(()=>S.readModel3dSession(parsed),/Invalid CAD heat record in Run 1\./);
});
