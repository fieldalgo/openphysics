// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The warnings of a run on Studio's pages (workspace-warnings.mjs): the lines in English and Korean, text that stays
// text, the sessions that keep them, and every page that shows a run using the one part.
const {test,before}=require('node:test');const assert=require('node:assert/strict');
const fs=require('node:fs');const path=require('node:path');const {pathToFileURL}=require('node:url');
const DIR=path.join(__dirname,'..','..','packages','simcase','src','simcase','studio','static');
const load=name=>import(pathToFileURL(path.join(DIR,name)).href);
const fixture=name=>JSON.parse(fs.readFileSync(path.join(__dirname,'studio_session_fixtures',name),'utf8'));
let V;
before(async()=>{V=await load('workspace-warnings.mjs');});
const LIST=[{code:'W-MAGNITUDE',path:'materials.copper.electrical_conductivity',message:'1e12 S/m is large.',acknowledged:null},
 {code:'W-DEPTH-RATIO',path:'',message:'Thin.',acknowledged:'known'}];

test('a line has the code, the place, the sentence and the reason, in both languages',()=>{
 assert.deepEqual(V.warningLines(LIST,'en'),['W-MAGNITUDE at materials.copper.electrical_conductivity: 1e12 S/m is large.',
  'W-DEPTH-RATIO: Thin. (accepted in the document: known)']);
 assert.deepEqual(V.warningLines(LIST,'ko'),['W-MAGNITUDE 위치 materials.copper.electrical_conductivity: 값이 물리량의 타당 범위를 벗어남. 1e12 S/m is large.',
  'W-DEPTH-RATIO: 깊이와 면내 크기의 비가 흔한 범위를 벗어남. Thin. (문서에서 받아들임: known)']);
 assert.deepEqual(V.warningLines([{code:'W-NEW',path:'',message:'New.',acknowledged:null}],'ko'),['W-NEW: New.']);
 assert.deepEqual(Object.keys(V.STRINGS.en).sort(),Object.keys(V.STRINGS.ko).sort());
});

test('an accepted warning is without the sentence on how to accept it',()=>{
 const how=' If the value is right, acknowledge it on the value with a reason: {"value": ..., "accept": {"W-MAGNITUDE": "<reason>"}}.';
 const w={code:'W-MAGNITUDE',path:'p',message:'Large.'+how,acknowledged:null};
 assert.deepEqual(V.warningLines([w,{...w,acknowledged:'a test'}],'en'),['W-MAGNITUDE at p: Large.'+how,'W-MAGNITUDE at p: Large. (accepted in the document: a test)']);
});

test('the section: nothing without a warning, every text escaped',()=>{
 for(const none of [undefined,null,[]])assert.equal(V.warningsHtml(none),'');
 const bad='<img src=x onerror=alert(1)>';
 const html=V.warningsHtml([{code:bad,path:bad,message:bad,acknowledged:bad}],'en');
 assert.ok(html.includes('data-run-warnings')&&html.includes('&lt;img')&&!html.includes('<img'));
 assert.ok(V.warningsHtml(LIST,'ko').includes('이 실행의 경고'));
});

test('the language: the address first, then the stored choice, else English',()=>{
 const saved=['location','localStorage'].map(k=>[k,Object.getOwnPropertyDescriptor(globalThis,k)]);
 const set=(href,choice)=>{for(const [k,value] of [['location',{href}],['localStorage',{getItem:()=>choice}]])Object.defineProperty(globalThis,k,{value,configurable:true});};
 try{
  set('http://x/workspace',null);assert.equal(V.chosenLanguage(),'en');
  set('http://x/workspace','ko');assert.equal(V.chosenLanguage(),'ko');
  set('http://x/workspace?lang=en','ko');assert.equal(V.chosenLanguage(),'en');
  set('http://x/workspace?lang=ko',null);assert.equal(V.chosenLanguage(),'ko');
 }finally{for(const [k,d] of saved)if(d)Object.defineProperty(globalThis,k,d);else delete globalThis[k];}
 assert.equal(typeof V.chosenLanguage(),'string');
});

test('a result that stays after a failed run says which run it is',()=>{
 assert.match(V.earlierRunHtml(2,'en'),/did not finish\. This is the result of Run 2, from before it\./);
 assert.match(V.earlierRunHtml(2,'ko'),/Run 2/);
 for(const name of ['workspace-shell-view.mjs','workspace-magnetics2d-view.mjs']){
  const text=fs.readFileSync(path.join(DIR,name),'utf8');
  assert.equal(text.split('if(failed)html+=earlierRunHtml(numbers[viewed]);').length,2,name);
  assert.equal((text.match(/catch\(e\)\{(?:if\(mine\.opened===opened\)\{)?failed=true;/g)??[]).length,1,name);          // the run's own catch
  assert.equal(text.split('failed=false').length,4,name);                   // at the start, a new document and a finished run
 }
});

test('the warnings among a summary\'s diagnostics',()=>{
 const all=[{severity:'info',code:'I-A',path:'a',message:'a',acknowledged:null},{severity:'warning',...LIST[0]}];
 assert.deepEqual(V.warningsAmong(all),[LIST[0]]);
 for(const none of [undefined,null,{},[]])assert.deepEqual(V.warningsAmong(none),[]);
});

const BAD=['W',[],{},[{code:'W'}],[{code:'W',path:'',message:1,acknowledged:null}],[{code:'W',path:'',message:'m'}]];
const find=(prefix)=>fs.readdirSync(path.join(__dirname,'studio_session_fixtures')).find(f=>f.startsWith(prefix)&&f.endsWith('run-record.json'));
test('sessions keep the warnings and refuse a malformed list',async()=>{
 const S=await load('workspace-shell-session.mjs'),M=await load('workspace-magnetics2d-session.mjs'),F=await load('workspace-frame-session.mjs'),P=await load('workspace-physics2d.mjs');
 for(const [prefix,write,read] of [['shell',S.writeShellSession,S.readShellSession],['magnetics2d-busbar',M.writeMagnetics2dSession,M.readMagnetics2dSession],
  ['frame-portal',F.writeFrameSession,F.readFrameSession]]){
  const r=fixture(find(prefix)),with_={...r,warnings:LIST};
  assert.deepEqual(read(JSON.parse(write(r.document,[with_]))).runs[0].warnings,LIST);
  assert.equal('warnings' in read(JSON.parse(write(r.document,[r]))).runs[0],false);
  for(const bad of BAD)assert.throws(()=>write(r.document,[{...r,warnings:bad}]),{message:'Run 1 has warnings that are not a list of them.'});
 }
 for(const bad of BAD)assert.equal(V.isWarnings(bad),false);
 const zero={result:P.RECORD,adapter:'flow2d',mesh:{node_count:0,nodes:'',triangles:'',triangle_count:0},fields:[],values:[['Warning','w',null],['Steps',3,null]]};
 assert.equal(P.checkRecord({...zero,warnings:LIST}).warnings,LIST);
 assert.throws(()=>P.checkRecord({...zero,warnings:'W'}),{message:"The record's warnings are a list."});
 // flow's own warning is a value row of older records; a record that lists its warnings shows it once
 assert.deepEqual(P.valueRows(zero).map(r=>r[0]),['Warning','Steps']);
 assert.deepEqual(P.valueRows({...zero,warnings:LIST}).map(r=>r[0]),['Steps']);
 assert.deepEqual(P.warningsOf({...zero,warnings:LIST}).map(w=>[w.path,w.acknowledged]),[[LIST[0].path,null],[null,'known']]);
 assert.throws(()=>P.checkRecord({...zero,warnings:[{...LIST[1],acknowledged:1}]}),/warnings each give/);
});

test('a 3D run record keeps its warnings or is refused',async()=>{
 const D=await load('workspace-model3d-session.mjs');
 const r={result:'thermal-steady3d-run-v1',run:'h3d-1',document_sha256:'0'.repeat(64),document:{openphysics:'0.3'},values:{},mesh:{nodes:1,tetrahedra:1},maps:'not kept',counts:{}};
 assert.equal(D.isRecord(r),true);assert.equal(D.isRecord({...r,warnings:LIST}),true);
 for(const bad of BAD)assert.equal(D.isRecord({...r,warnings:bad}),false);
});

test('every page that shows a run draws the warnings with the one part',()=>{
 const text=name=>fs.readFileSync(path.join(DIR,name),'utf8');
 for(const [name,call] of [['workspace-shell-view.mjs','warningsHtml(record.warnings)'],['workspace-physics2d-view.mjs','warningSentence(w)'],   // its own list: each warning links its tree row
  ['workspace-frame-view.mjs','warningsHtml(record?.warnings)'],
  ['workspace-magnetics2d-view.mjs','warningsHtml(record.warnings)'],['workspace-model3d-view.mjs','warningsHtml(r.warnings)'],
  ['workspace-app.mjs','warningsHtml(warningsAmong(s.diagnostics))'],['workspace-joule-view.mjs','warningsHtml(warningsAmong(summary.diagnostics))']])
  assert.equal(text(name).split(call).length,2,name);
 const pages=[...text('workspace-model3d-view.mjs').matchAll(/return (noted\+)?\w+RunPage\(i,r\)/g)];
 assert.ok(pages.length>=7&&pages.every(m=>m[1]));                        // each kind's run page
});
