// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Project file version 3 (workspace-project-file.mjs; slice S3 of several 3D components,
// pre-registered): up to 4 model3d entries, component N the N-th model3d entry; no new keys.
// MC1 the version 2 projects read and written again are byte-identical and still version 2; MC2 the
// committed version 1 fixture likewise as version 1; MC3 the writing rule for 0, 1, 2 and 4 3D
// components gives versions 1, 2, 3, 3 (5 refused); MC4 the reader's refusals (version 3 with 5
// model3d entries, version 2 with 2) in their words; MC6 (file part) each version 3 entry's session
// is byte for byte the component's own session file (Export > Model with runs) and reads as one.
const test=require('node:test');const assert=require('node:assert/strict');
const fs=require('node:fs');const path=require('node:path');
const STATIC='../../packages/simcase/src/simcase/studio/static/';
const STATIC_DIR=path.join(__dirname,'..','..','packages','simcase','src','simcase','studio','static');
const FIXTURES=path.join(__dirname,'studio_session_fixtures');
const fixture=name=>fs.readFileSync(path.join(FIXTURES,name),'utf8');
let PF,N,M,S;
test.before(async()=>{
 PF=await import(STATIC+'workspace-project-file.mjs');N=await import(STATIC+'workspace-notebook.mjs');
 M=await import(STATIC+'workspace-model3d-session.mjs');S=await import(STATIC+'workspace-multiphysics-session.mjs');
});
const asset=name=>JSON.parse(fs.readFileSync(path.join(STATIC_DIR,name),'utf8'));
const card1=(tOx='10 um')=>{const d=asset('model3d-layer-stack-3d.json');d.geometry.parameters.t_ox={value:tOx};return d;};
const record=()=>JSON.parse(fixture('model3d-run-record.json'));
const v1=()=>fixture('project-v1.json');
const v1Entries=()=>PF.readProject(v1()).models.map(m=>PF.projectEntry({id:m.id,kind:m.kind,title:m.title,card:m.card,text:m.text}));
const solid=(id,title,doc,runs=[])=>PF.projectEntry({id,kind:'model3d',title,card:'layer-stack-3d',text:M.writeModel3dSession(doc,null,runs)});
const project=(entries,active)=>({name:'Components',savedAt:'2026-11-29T09:00:00.000Z',studio:'0.0.2',active:active??entries[0].id,entries});
const again=text=>{const r=PF.readProject(text);return PF.writeProject({name:r.name,savedAt:r.savedAt,studio:r.studio,active:r.active,
 entries:r.models.map(m=>PF.projectEntry({id:m.id,kind:m.kind,title:m.title,card:m.card,text:m.text}))});};
const components=n=>Array.from({length:n},(_,i)=>solid(`m${10+i}`,i?`Via in a layer stack (3D heat) ${i+1}`:'Via in a layer stack (3D heat)',card1(`${10-i} um`)));
const version=text=>JSON.parse(text).version;

test('MC1: version 2 projects read and written again are byte-identical and stay version 2',()=>{
 for(const entries of [[solid('m1','Via in a layer stack (3D heat)',card1())],[...v1Entries(),solid('m3','Via in a layer stack (3D heat)',card1(),[record()])]]){
  const first=PF.writeProject(project(entries));assert.equal(first.ok,true);assert.equal(version(first.text),2);
  const second=again(first.text);assert.equal(second.text,first.text);assert.equal(version(second.text),2);
 }
});

test('MC2: the committed version 1 fixture is written again as version 1, byte for byte',()=>{
 const out=again(v1());assert.equal(out.text,v1());assert.equal(version(out.text),1);
});

test('MC3: no 3D component gives version 1, one version 2, two to four version 3; a fifth is refused',()=>{
 const base=v1Entries();
 assert.deepEqual([0,1,2,4].map(n=>version(PF.writeProject(project([...base,...components(n)])).text)),[1,2,3,3]);
 assert.throws(()=>PF.writeProject(project(components(5))),{message:'A project holds at most 4 3D components; remove one first.'});
 assert.equal(PF.MAX_MODEL3D,4);assert.equal(PF.PROJECT_FILE_VERSION_COMPONENTS,3);
});

test('MC4: the reader refuses five model3d entries in version 3 and two in version 2, in their words',()=>{
 const four=PF.writeProject(project(components(4))).text;
 const mutate=(text,f)=>{const doc=JSON.parse(text);f(doc);return S.sessionJson(doc);};
 const fifth=mutate(four,d=>{d.models.push({...d.models[0],id:'m20'});});
 assert.throws(()=>PF.readProject(fifth),{message:'A project file holds at most 4 model3d models.'});
 const twoInV2=mutate(PF.writeProject(project(components(2))).text,d=>{d.version=2;});
 assert.throws(()=>PF.readProject(twoInV2),{message:'A project file holds at most one model3d model.'});
 assert.throws(()=>PF.readProject(mutate(four,d=>{d.version=4;})),
  {message:'This project file is version 4, newer than this Studio reads (version 3). Open it in a newer Studio.'});
});

test('version 3 round trip: 2 and 4 components keep their order, ids, titles and the active one',()=>{
 for(const n of [2,4]){
  const entries=[...v1Entries(),...components(n)],active=entries.at(-1).id;
  const first=PF.writeProject(project(entries,active)),read=PF.readProject(first.text);
  assert.deepEqual(read.models.filter(m=>m.kind==='model3d').map(m=>[m.id,m.title]),entries.slice(2).map(e=>[e.id,e.title]));
  assert.equal(read.active,active);assert.equal(again(first.text).text,first.text);
 }
});

test('MC6 (file part): each version 3 entry is its component\'s own session file, byte for byte',()=>{
 const runs=[record()],entries=[solid('m1','Via in a layer stack (3D heat)',card1('10 um'),runs),solid('m2','Via in a layer stack (3D heat) 2',card1('5 um'))];
 const text=PF.writeProject(project(entries)).text,read=PF.readProject(text);
 read.models.forEach((m,i)=>{
  const own=M.writeModel3dSession(m.session.document,m.session.view,m.session.runs);
  assert.equal(m.text,own);assert.equal(m.text,entries[i].text);
  const alone=N.parseSession(own);assert.equal(alone.application,'model3d');assert.equal(alone.runs.length,i?0:1);
 });
});

test('S3 interim: a project of 2 to 4 3D components is refused by the app before the tab changes; one opens as today',()=>{
 for(const n of [2,4]){
  const read=PF.readProject(PF.writeProject(project(components(n))).text);
  assert.equal(PF.componentsRefusal(read),`This project holds ${n} 3D components; this Studio shows one 3D component per tab.`);
 }
 // a hand-written version 3 file with one model3d entry (the writer makes version 2 of it) is read and opened as today
 const mutate=(text,f)=>{const doc=JSON.parse(text);f(doc);return S.sessionJson(doc);};
 const one=mutate(PF.writeProject(project([...v1Entries(),...components(1)])).text,d=>{d.version=3;});
 const read=PF.readProject(one);
 assert.equal(read.models.filter(m=>m.kind==='model3d').length,1);
 assert.equal(PF.componentsRefusal(read),null);
 assert.equal(PF.componentsRefusal(PF.readProject(v1())),null);
});
