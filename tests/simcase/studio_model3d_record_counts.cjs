// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Security review S3: a 3D run record's mesh counts are numbers. The run view wrote mesh.nodes and
// mesh.tetrahedra into markup as given, and the reader took a string there, so a session or project
// file could add elements to the page. The reader now refuses a count that is not a finite
// non-negative integer, in its own words; the view's escaping is checked in the browser
// (tools/studio_browser/model3d_record_markup_browser.mjs).
const test=require('node:test');const assert=require('node:assert/strict');
const fs=require('node:fs');const path=require('node:path');
const STATIC='../../packages/simcase/src/simcase/studio/static/';
const STATIC_DIR=path.join(__dirname,'..','..','packages','simcase','src','simcase','studio','static');
const RECORD=path.join(__dirname,'studio_session_fixtures','model3d-run-record.json');
let S,N;
test.before(async()=>{S=await import(STATIC+'workspace-model3d-session.mjs');N=await import(STATIC+'workspace-notebook.mjs');});
const card1=()=>JSON.parse(fs.readFileSync(path.join(STATIC_DIR,'model3d-layer-stack-3d.json'),'utf8'));
const record=()=>JSON.parse(fs.readFileSync(RECORD,'utf8'));
// the session text as the page writes it, then one run's count replaced (as a hand-edited file would)
const sessionWith=(field,value)=>{const doc=JSON.parse(S.writeModel3dSession(card1(),null,[record()]));doc.runs[0].mesh[field]=value;return doc;};
const MARKUP=['<img src="/api/quantities?from-injected-markup=1">','<style>#tree{outline:7px solid rgb(1,2,3)}</style>',
 '<meta http-equiv="refresh" content="0;url=/geometry-lab">'];
const WORDS='Run 1 of the model3d session is not a thermal-steady3d-run-v1 record.';

test('S3: a mesh count that is markup is refused by the reader, in its words, through a session and a project entry',()=>{
 for(const field of ['nodes','tetrahedra'])for(const value of MARKUP){
  assert.throws(()=>S.readModel3dSession(sessionWith(field,value)),{message:WORDS},`${field}: ${value}`);
  // a project file's 3D entry is read by parseSession (workspace-project-file.mjs), which reads it the same way
  assert.throws(()=>N.parseSession(JSON.stringify(sessionWith(field,value))),{message:WORDS},`${field} through parseSession`);
 }
});
test('S3: counts must be finite non-negative integers; the fixture and integral counts are read as before',()=>{
 for(const field of ['nodes','tetrahedra'])for(const value of ['1551',-1,1.5,null,true,[],{},1e400,Number.NaN])
  assert.throws(()=>S.readModel3dSession(JSON.parse(JSON.stringify(sessionWith(field,value)))),{message:WORDS},`${field}: ${JSON.stringify(value)}`);
 assert.equal(S.readModel3dSession(sessionWith('nodes',0)).runs.length,1);
 assert.equal(S.readModel3dSession(JSON.parse(S.writeModel3dSession(card1(),null,[record()]))).runs[0].mesh.nodes,record().mesh.nodes);
});
