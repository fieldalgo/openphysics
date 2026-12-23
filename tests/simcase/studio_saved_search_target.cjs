// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The closed window's Search near n_eff (Modes to return: Nearest to n_eff) in inputs files, version 10.
// inputs-v8-optical.json and inputs-v9-optical.json were written by the Studio before version 10.
const test=require('node:test');const assert=require('node:assert/strict');
const fs=require('node:fs');const path=require('node:path');
const STATIC='../../packages/simcase/src/simcase/studio/static/',FIXTURES=path.join(__dirname,'studio_session_fixtures');
let P,N;
test.before(async()=>{P=await import(STATIC+'workspace-project.mjs');N=await import(STATIC+'workspace-notebook.mjs');});
const stored=version=>fs.readFileSync(path.join(FIXTURES,`inputs-v${version}-optical.json`),'utf8').trim();
const near=(more={})=>P.withStudy(P.parseProject(stored(7)),{searchTarget:2.6,...more});
const edited=change=>{const doc=JSON.parse(JSON.stringify(near()));change(doc);return JSON.stringify(doc);};
const view={mode:0,component:'magnitude',window:'Core region'};

test('files of versions 7, 8 and 9 read as before and are written byte for byte as they were',()=>{
 for(const version of [7,8,9]){
  const doc=P.parseProject(stored(version));assert.equal(doc.version,version);
  assert.deepEqual(doc,JSON.parse(stored(version)));assert.equal(P.projectSearchTarget(doc),null);
  assert.equal(JSON.stringify(P.withStudy(doc,{...P.projectStudy(doc),openBoundary:P.projectBoundary(doc),searchTarget:P.projectSearchTarget(doc)})),JSON.stringify(JSON.parse(stored(version))));
 }
 const nine=P.parseProject(stored(9));assert.deepEqual(P.projectStudy(nine),{modeCount:3,groupIndex:true});
 assert.deepEqual(P.projectBoundary(nine),{edges:{left:'open',right:'closed',bottom:'open',top:'open'},target:2.345});
});

test('the choice is saved as version 10 and read back, with the study settings; without it the version is as before',()=>{
 const doc=near();assert.equal(doc.version,10);assert.equal(doc.model.searchTarget,2.6);
 assert.deepEqual(P.parseProject(JSON.stringify(doc)),doc);assert.equal(P.projectSearchTarget(doc),2.6);
 const both=near({modeCount:4,groupIndex:true});assert.deepEqual([both.version,P.projectStudy(both),P.projectSearchTarget(both)],[10,{modeCount:4,groupIndex:true},2.6]);
 assert.equal(near({searchTarget:null}).version,7);assert.equal(near({searchTarget:null,modeCount:4}).version,8);
 // an open boundary has its own target: the closed window's is not written with it
 const open=near({openBoundary:{edges:{left:'open',right:'open',bottom:'open',top:'open'}}});assert.equal(open.version,9);assert.equal('searchTarget' in open.model,false);
 // the inputs a run keeps hold no study settings
 assert.equal(JSON.stringify(P.withoutStudy(both)),JSON.stringify(P.parseProject(stored(7))));
});

test('a version 10 file with a wrong or missing index, or with an open boundary, is refused',()=>{
 const nmax=/between 1\.45 and [\d.]+\)/;
 for(const bad of ['2.6',null,true,2.6001,1.45,1,9,[2.6]])assert.throws(()=>P.parseProject(edited(d=>{d.model.searchTarget=bad;})),nmax,String(bad));
 assert.throws(()=>P.parseProject(edited(d=>{delete d.model.searchTarget;})),/model\.searchTarget/);
 assert.throws(()=>P.parseProject(edited(d=>{d.model.openBoundary=P.projectBoundary(P.parseProject(stored(9)));})),/openBoundary belongs to version 9/);
 assert.throws(()=>P.parseProject(edited(d=>{d.version=11;})),{message:'Unsupported model file format or version.'});
});

test('a session holds the choice from version 11 on; earlier versions refuse it',()=>{
 const text=N.sessionText(near(),[],null,[null,null],view),doc=JSON.parse(text);assert.equal(doc.version,11);
 const read=N.parseSession(text);assert.deepEqual(read.input,near());
 assert.deepEqual(N.sessionStudyInput(read.input,null),near());
 for(const [version,most] of [[7,null],[9,8],[10,9]])
  assert.throws(()=>N.parseSession(JSON.stringify({...doc,version})),{message:most?`A version ${version} session holds an input file of version 6 to ${most}.`:'A version 7 session holds an input file of version 6 or 7.'});
 // sessions without the choice keep their version
 assert.deepEqual([7,8,9].map(v=>JSON.parse(N.sessionText(P.parseProject(stored(v)),[],null,[null,null],view)).version),[7,9,10]);
 assert.match(N.recoveryStudyNote(near()),/without Modes to return nearest to n_eff 2\.6: /);
});
