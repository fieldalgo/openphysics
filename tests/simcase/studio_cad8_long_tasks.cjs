// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Long CAD requests (stage 8, workspace-cad-task.mjs): which requests are shown, their limits, the stop error, and
// the words of a stopped wait, a busy worker and a timeout with its limit.
const test=require('node:test'),assert=require('node:assert/strict');
const {pathToFileURL}=require('node:url');
const path=require('node:path');
const base=pathToFileURL(path.join(__dirname,'../../packages/simcase/src/simcase/studio/static/')).href;
let T,K;
test.before(async()=>{T=await import(base+'workspace-cad-task.mjs');K=await import(base+'workspace-cad-ko.mjs');});

test('the four CAD requests that wait on the worker are known by route; others are not',()=>{
 assert.deepEqual(['/api/model3d/cad/replay','/api/model3d/cad/step-list','/api/model3d/cad/step-export','/api/model3d/cad/mesh','/api/model3d/cad/heat','/api/model3d/check']
  .map(T.cadTaskKind),['replay','list','export','mesh',null,null]);
});

test('the limit is the server\'s: 20 s plus 3 s per MiB, and for a mesh 30 s plus 3 s per MiB then 180 s of meshing',()=>{
 const mib='x'.repeat(1024*1024);
 assert.equal(T.cadTaskBytes({name:'a.step',text:mib}),1024*1024);
 assert.equal(T.cadTaskBytes({doc:{files:[{text:mib},{text:'é'}]}}),1024*1024+2);
 assert.equal(T.cadTaskBytes({doc:{commands:[]}}),0);
 assert.equal(T.cadTaskLimit('list',0),20);
 assert.equal(T.cadTaskLimit('list',3*1024*1024),29);
 assert.equal(T.cadTaskLimit('replay',1024*1024+1),23);
 assert.equal(T.cadTaskLimit('mesh',2*1024*1024),216);
});

test('the status line says what runs, its seconds and its limit, in English and Korean',()=>{
 assert.deepEqual(T.cadTaskLine('list',{name:'pump.step'},12.7,38),{en:'Reading pump.step… 12 s (the CAD worker may take up to 38 s for this file).',
  ko:'pump.step 읽는 중… 12 s (CAD 작업기는 이 파일에 38 s까지 걸릴 수 있습니다).'});
 assert.equal(T.cadTaskLine('mesh',{},3,216).en,'Preparing the faces and meshing… 3 s (the CAD worker may take up to 216 s for this model).');
 assert.equal(T.cadTaskLine('replay',{},0,20).ko,'모델을 다시 만드는 중… 0 s (CAD 작업기는 이 모델에 20 s까지 걸릴 수 있습니다).');
});

test('a request that answers in time is passed through; a worker timeout gains the limit it reached',async()=>{
 const sent=[];
 const tasks=T.createCadTasks({word:(en)=>en,later:()=>0,cancelLater:()=>{},
  send:async(method,url,body,opts)=>{sent.push([method,url,!!opts?.signal]);return url.endsWith('replay')?{ok:true,bodies:[]}:{ok:false,code:'CAD_WORKER',params:{reason:'timeout'}};}});
 assert.deepEqual(await tasks.request('/api/model3d/cad/replay',{doc:{files:[]}}),{ok:true,bodies:[]});
 assert.deepEqual(await tasks.request('/api/model3d/cad/step-list',{name:'a.step',text:'abc'}),{ok:false,code:'CAD_WORKER',params:{reason:'timeout',limit_s:20,kind:'list'}});
 await tasks.request('/api/model3d/check',{doc:{}});
 assert.deepEqual(sent,[['POST','/api/model3d/cad/replay',true],['POST','/api/model3d/cad/step-list',true],['POST','/api/model3d/check',false]]);
 assert.deepEqual(tasks.running(),[]);
});

test('a stopped wait words what did not happen and that the worker may still be busy',()=>{
 const e=T.cancelledError('list',38,12.6);
 assert.equal(e.code,'CAD_CANCELLED');assert.deepEqual(e.params,{kind:'list',limit_s:38,elapsed_s:12,stopped:false});
 const t=K.cadRefusal({code:e.code,params:e.params});
 assert.equal(t.en,'Stopped waiting for the CAD worker after 12 s. Nothing was imported. The CAD worker may still finish this work in the background, for at most 38 s from when it started; until then a new CAD request may be refused as busy.');
 assert.equal(t.ko,'CAD 작업기 기다리기를 멈췄습니다(12 s 뒤). 아무것도 가져오지 않았습니다. CAD 작업기는 이 일을 뒤에서 마저 할 수 있으며, 시작부터 최대 38 s까지입니다. 그동안 새 CAD 요청은 작업기가 사용 중이라며 거부될 수 있습니다.');
 assert.match(K.cadRefusal({code:'CAD_CANCELLED',params:{kind:'replay',limit_s:20,elapsed_s:3}}).en,/after 3 s\. The model is unchanged\./);
 assert.match(K.cadRefusal({code:'CAD_CANCELLED',params:{kind:'export',limit_s:20,elapsed_s:3}}).en,/No file was written; the model is unchanged\./);
 assert.match(K.cadRefusal({code:'CAD_BUSY',params:{}}).en,/^The CAD worker is busy with other requests; a request stopped on this page may still be finishing/);
});

test('a timeout with its limit says what to try: a simpler part, or the solids from separate files',()=>{
 const list=K.cadRefusal({code:'CAD_WORKER',params:{reason:'timeout',limit_s:38,kind:'list'}});
 assert.match(list.en,/^Reading the file took longer than the CAD worker's limit for it \(38 s: 20 s plus 3 s per MiB of file text\), so it was stopped\. Export a simpler version of the part .*export its solids to separate files and import them one at a time\. Nothing was imported\.$/);
 assert.match(list.ko,/솔리드를 파일 여러 개로 나눠 내보낸 뒤 하나씩 가져오세요/);
 assert.match(K.cadRefusal({code:'CAD_WORKER',params:{reason:'timeout',limit_s:24,kind:'replay'}}).en,/within its limit for this model \(24 s: .*or its solids from separate files\. The model is unchanged\.$/);
 assert.match(K.cadRefusal({code:'CAD_WORKER',params:{reason:'timeout',limit_s:24,kind:'export'}}).en,/^Writing the STEP file took longer .* No file was written; the model is unchanged\.$/);
 // without the page's limit (an older caller), and while meshing, the words stay as they were
 assert.match(K.cadRefusal({code:'CAD_WORKER',params:{reason:'timeout'}}).en,/^The CAD worker did not answer in time \(it may take 20 s plus 3 s per MiB/);
 assert.match(K.cadRefusal({code:'CAD_WORKER',params:{reason:'timeout',limit_s:216,kind:'mesh'}},null,{during:'mesh'}).en,/while preparing the faces for meshing/);
});

test('a request stopped on the server ends the worker, and the words say so without the busy sentence',async()=>{
 const sent=[];let release;
 const tasks=T.createCadTasks({word:(en)=>en,later:f=>{f();return 0;},cancelLater:()=>{},every:()=>0,clear:()=>{},
  send:(method,url,body,opts)=>{sent.push([url,opts?.headers?.['X-CAD-Task']??null]);
   if(url.endsWith('/cancel')){release?.({ok:false,code:'CAD_WORKER',params:{reason:'cancelled'}});return Promise.resolve({ok:true,stopped:true});}
   return new Promise((resolve,reject)=>{release=resolve;opts.signal.addEventListener('abort',()=>reject(Object.assign(new Error('aborted'),{name:'AbortError'})));});}});
 const shownDoc=globalThis.document;
 // no DOM in node: a minimal one for the bar
 const el=()=>({append(){},querySelector:()=>({set textContent(v){}}),setAttribute(){},isConnected:true,hidden:true,set onclick(v){}});
 globalThis.document={createElement:el,body:{append(){}}};
 try{
  const pending=tasks.request('/api/model3d/cad/replay',{doc:{files:[]}});
  assert.equal(tasks.running().length,1);
  await tasks.stop();
  await assert.rejects(pending,e=>e.code==='CAD_CANCELLED'&&e.params.stopped===true&&e.params.kind==='replay');
  const id=sent[0][1];
  assert.match(id,/^[A-Za-z0-9-]{1,64}$/);
  assert.deepEqual(sent,[['/api/model3d/cad/replay',id],[`/api/model3d/cad/tasks/${id}/cancel`,null]]);
  assert.deepEqual(tasks.running(),[]);
 }finally{globalThis.document=shownDoc;}
 const t=K.cadRefusal({code:'CAD_CANCELLED',params:{kind:'list',limit_s:38,elapsed_s:4,stopped:true}});
 assert.deepEqual(t,{en:'Stopped the CAD worker after 4 s. Nothing was imported.',ko:'CAD 작업기를 멈췄습니다(4 s 뒤). 아무것도 가져오지 않았습니다.'});
});

test('an edit whose transfer request is stopped is a refusal that keeps its code, not a thrown error',async()=>{
 const C=await import(base+'workspace-cad-changes.mjs');
 const e=T.cancelledError('replay',20,2);
 const out=await C.transferThroughEdit({},null,{commands:[]},async()=>{throw e;});
 assert.deepEqual(out,{ok:false,refused:'Stopped waiting for the CAD worker.',code:'CAD_CANCELLED',path:null,params:{kind:'replay',limit_s:20,elapsed_s:2,stopped:false}});
 const H=await import(base+'workspace-cad-history.mjs');
 const at=await H.replayAt(async()=>{throw e;},{},7);
 assert.deepEqual(at,{revision:7,ok:false,refused:'Stopped waiting for the CAD worker.',code:'CAD_CANCELLED',path:null,params:{kind:'replay',limit_s:20,elapsed_s:2,stopped:false}});
});

test('a cancelled reply from the server is worded too',()=>{
 assert.deepEqual(K.cadRefusal({code:'CAD_WORKER',params:{reason:'cancelled'}}),{en:'The CAD request was stopped, and the CAD worker serving it was ended. The model is unchanged.',
  ko:'CAD 요청을 멈추고 그 요청의 CAD 작업기를 끝냈습니다. 모델은 바뀌지 않았습니다.'});
});
