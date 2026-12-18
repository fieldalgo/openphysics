// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// A CAD document refused when a session, a project or a browser recovery is opened: replayCad hands the refusal
// with its error, and Studio words it with cadRefusal in English and Korean inside the notice's own sentence,
// instead of the server's English message; the notice of a session opened reads in Korean too.
'use strict';
const test=require('node:test'),assert=require('node:assert/strict');
const fs=require('node:fs'),path=require('node:path');
const base='../../packages/simcase/src/simcase/studio/static/';
let K,D;
test.before(async()=>{K=await import(base+'workspace-cad-ko.mjs');D=await import(base+'workspace-cad-document.mjs');});
const FACE='body3/revolve2/sketch1/side/ring';
const horn={format:'openphysics-cad',version:9,name:'Horn torus',unit:'mm',next_id:4,files:[],workplanes:[],commands:[],materials:[],bodies:[],interfaces:[],conditions:[]};
// the notice of app's cadFailureNotice: the refusal's English in the sentence, its Korean in korean()'s sentence
const notice=(error,english)=>{const w=error.reply?K.cadRefusal(error.reply,error.doc??null,{kept:false}):null;if(!w)return {en:english(error.message)};
 const mark='\u0001';return {en:english(w.en),ko:K.korean(english(mark)).replace(mark,()=>w.ko),words:w};};

test('replayCad throws the refusal with its reply and the document',async()=>{
 const reply={ok:false,code:'CAD_WORKER',params:{reason:'display',face:FACE},path:null,refused:"The kernel's display mesh has no triangle on face "+FACE+'.'};
 const e=await D.replayCad(horn,async()=>reply).then(()=>null,x=>x);
 assert.ok(e instanceof Error);assert.equal(e.message,reply.refused);
 assert.equal(e.reply,reply);assert.equal(e.doc,horn);
 const ok=await D.replayCad(horn,async()=>({ok:true,bodies:[]}));assert.equal(ok.ok,true);
});

test('a session, a project and a recovery refused by CAD_WORKER display read in Studio\'s words, in both languages',async()=>{
 const e=await D.replayCad(horn,async()=>({ok:false,code:'CAD_WORKER',params:{reason:'display',face:FACE},path:null,refused:'raw server words'})).then(()=>null,x=>x);
 for(const [english,koHead] of [[r=>'Session open failed: '+r+' Current inputs and results kept.','세션을 열지 못했습니다: '],
   [r=>'Project not opened: '+r+' The current project is unchanged.','프로젝트를 열지 않았습니다: '],
   [r=>'Browser recovery could not be opened: '+r,'브라우저 복구본을 열 수 없습니다: ']]){
  const n=notice(e,english);
  assert.ok(!n.en.includes('raw server words'),n.en);
  assert.ok(n.en.includes(n.words.en)&&n.ko.includes(n.words.ko),n);
  assert.ok(n.ko.startsWith(koHead),n.ko);
  assert.doesNotMatch(n.ko,/Session open failed|Project not opened|Browser recovery|Current inputs/,n.ko);
 }
});

test('a session refused by CAD_MESH_UNSUPPORTED surface names the face in both languages',async()=>{
 const e=await D.replayCad(horn,async()=>({ok:false,code:'CAD_MESH_UNSUPPORTED',params:{reason:'surface',face:FACE},path:null,refused:'raw'})).then(()=>null,x=>x);
 const n=notice(e,r=>'Session open failed: '+r+' Current inputs and results kept.');
 assert.ok(n.en.startsWith('Session open failed: This model cannot be meshed: face '+FACE),n.en);
 assert.ok(n.ko.startsWith('세션을 열지 못했습니다: 이 모델의 메시를 만들 수 없습니다: 면 '+FACE),n.ko);
 assert.ok(n.ko.endsWith('현재 입력값과 결과를 유지합니다.'),n.ko);
});

test('an error without a refusal keeps its message',()=>{
 assert.deepEqual(notice(new Error('The file is not JSON.'),r=>'Session open failed: '+r),{en:'Session open failed: The file is not JSON.'});
});

test('the notice of a 3D session opened reads in Korean',()=>{
 assert.equal(K.korean('Opened torus.json: the 3D model, checked again by the server; nothing was run.'),
  'torus.json을(를) 열었습니다: 3D 모델을 서버에서 다시 확인했고, 아무것도 실행하지 않았습니다.');
});

test('the app words session, project and recovery failures through cadFailureNotice',()=>{
 const app=fs.readFileSync(path.join(__dirname,base,'workspace-app.mjs'),'utf8');
 for(const head of ['Session open failed: ','Project not opened: ','Browser recovery could not be opened: '])
  assert.match(app,new RegExp(`cadFailureNotice\\(e,r=>'${head}'\\+r`),head);
 assert.match(app,/cadRefusal\(error\.reply,error\.doc\?\?null,\{kept:false\}\)/);
 assert.doesNotMatch(app,/notice\('Session open failed: '\+e\.message\+' Current inputs and results kept\.'\)/);
 // a later notice drops the Korean of an earlier refusal
 assert.match(app,/host\.removeAttribute\('data-cad-ko'\);host\.textContent = text;/);
});

test('CAD_MESH_UNSUPPORTED surface with cause display: no size advice, the shape named unsupported; without a cause, as before',()=>{
 const R=params=>K.cadRefusal({code:'CAD_MESH_UNSUPPORTED',params,path:null},null);
 const plain=R({reason:'surface',face:FACE}),display=R({reason:'surface',face:FACE,cause:'display'});
 assert.match(plain.en,/within the element limit\. Try a larger size or curve tolerance/);
 assert.match(plain.ko,/크기나 곡선 허용오차를 키워 보세요/);
 for(const [lang,size] of [['en',/larger size|element limit/],['ko',/키워 보세요|요소 한도/]])assert.doesNotMatch(display[lang],size,lang);
 assert.ok(display.en.includes('face '+FACE)&&display.ko.includes('면 '+FACE),display);
 assert.match(display.en,/draws no part of it\. This surface shape is not supported/);
 assert.match(display.ko,/전혀 그리지 못합니다\. 이 곡면 모양은 지원하지 않습니다/);
 const inst=R({reason:'surface',face:'inst4:'+FACE,cause:'display'});
 assert.ok(inst.en.includes('inst4:'+FACE)&&inst.ko.includes('inst4:'+FACE));
 // an unknown cause reads as no cause
 assert.deepEqual(R({reason:'surface',face:FACE,cause:'other'}),plain);
});

test('the notice of an open that failed says once what is kept: the refusal\'s "last valid model" sentence is left out',async()=>{
 const reply={ok:false,code:'CAD_WORKER',params:{reason:'display',face:FACE},path:null,refused:'raw'};
 const full=K.cadRefusal(reply,horn),bare=K.cadRefusal(reply,horn,{kept:false});
 assert.ok(full.en.endsWith('The last valid model is kept.')&&full.ko.endsWith('마지막으로 유효한 모델을 유지합니다.'),full);
 assert.equal(bare.en,full.en.replace(/ The last valid model is kept\.$/,''));
 assert.equal(bare.ko,full.ko.replace(/ 마지막으로 유효한 모델을 유지합니다\.$/,''));
 const e=await D.replayCad(horn,async()=>reply).then(()=>null,x=>x);
 for(const english of [r=>'Session open failed: '+r+' Current inputs and results kept.',r=>'Project not opened: '+r+' The current project is unchanged.',r=>'Browser recovery could not be opened: '+r]){
  const n=notice(e,english);
  assert.doesNotMatch(n.en,/last valid model/,n.en);assert.doesNotMatch(n.ko,/마지막으로 유효한 모델/,n.ko);
 }
 // a refusal that never carried the sentence is the same either way
 const mesh={code:'CAD_MESH_UNSUPPORTED',params:{reason:'surface',face:FACE,cause:'display'},path:null};
 assert.deepEqual(K.cadRefusal(mesh,horn,{kept:false}),K.cadRefusal(mesh,horn));
});
