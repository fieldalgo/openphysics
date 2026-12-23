// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Which CAD worker Studio would run (GET /api/model3d/cad/worker): the reply read strictly, where the worker comes
// from (or where Studio looked) beside a missing or mismatched worker's refusal, the line under Installed physics,
// and the one warning: a worker wheel of another release than simcase's.
const test=require('node:test'),assert=require('node:assert/strict');
const base='../../packages/simcase/src/simcase/studio/static/';
let W,K,T;
test.before(async()=>{W=await import(base+'workspace-cad-worker-info.mjs');K=await import(base+'workspace-cad-ko.mjs');T=await import(base+'workspace-cad-task.mjs');});

const kernel='021f71592a29056834e713a49926b41980b15825';
const info=(over={})=>({ok:true,found:true,source:'variable',wheel_version:null,simcase_version:'0.0.2',protocol:10,step_protocol:8,kernel_commit:kernel,...over});

test('the reply is read strictly; found and source agree',()=>{
 assert.deepEqual(W.readWorkerInfo(info()),{found:true,source:'variable',wheel_version:null,simcase_version:'0.0.2',protocol:10,step_protocol:8,kernel_commit:kernel});
 assert.equal(W.readWorkerInfo(info({found:false})),null,'found without a source');
 assert.equal(W.readWorkerInfo(info({source:'disk'})),null);
 assert.equal(W.readWorkerInfo(info({protocol:'10'})),null);
 assert.equal(W.readWorkerInfo({...info(),ok:false}),null);
 assert.deepEqual(W.readWorkerInfo(info({found:false,source:null})).found,false);
});

test('where the worker comes from, in each of the three places, or where Studio looked',()=>{
 assert.equal(W.workerWhere(info()).en,'The worker Studio runs is the one OPENPHYSICS_CAD_WORKER names.');
 assert.equal(W.workerWhere(info({source:'wheel',wheel_version:'0.0.2'})).en,"The worker Studio runs is the installed openphysics-cad-worker wheel's, version 0.0.2.");
 assert.equal(W.workerWhere(info({source:'path'})).ko,'Studio가 실행하는 작업기는 PATH에 있는 openphysics-cad-worker입니다.');
 assert.deepEqual(W.workerWhere(info({found:false,source:null})),{
  en:'Studio looked for OPENPHYSICS_CAD_WORKER, then the openphysics-cad-worker wheel, then openphysics-cad-worker on PATH, and found none.',
  ko:'Studio는 OPENPHYSICS_CAD_WORKER, openphysics-cad-worker 휠, PATH의 openphysics-cad-worker 순서로 찾았고 아무것도 찾지 못했습니다.'});
});

test('the warning is given only for a worker wheel of another release in use',()=>{
 assert.deepEqual(W.workerMismatch(info({source:'wheel',wheel_version:'0.0.1'})),{
  en:'The CAD worker wheel is version 0.0.1 and Studio (simcase) is version 0.0.2; install the wheel built from the same commit (tools/studio_cad/build_wheel.py).',
  ko:'CAD 작업기 휠은 버전 0.0.1이고 Studio(simcase)는 버전 0.0.2입니다. 같은 커밋으로 지은 휠을 설치하세요(tools/studio_cad/build_wheel.py).'});
 assert.equal(W.workerMismatch(info({source:'wheel',wheel_version:'0.0.2'})),null,'same release');
 assert.equal(W.workerMismatch(info({source:'variable',wheel_version:'0.0.1'})),null,'the wheel is not the worker run');
 assert.equal(W.workerMismatch(info({source:'path',wheel_version:'0.0.1'})),null);
});

test('the line under Installed physics',()=>{
 assert.deepEqual(W.workerInfoLine(W.readWorkerInfo(info())),{
  en:'CAD worker: The worker Studio runs is the one OPENPHYSICS_CAD_WORKER names. Its replies must carry protocol 10, STEP protocol 8 and kernel 021f71592a29; simcase 0.0.2, no worker wheel installed.',
  ko:'CAD 작업기: Studio가 실행하는 작업기는 OPENPHYSICS_CAD_WORKER가 가리키는 것입니다. 답에는 프로토콜 10, STEP 프로토콜 8, 커널 021f71592a29이(가) 있어야 합니다. simcase 0.0.2, 작업기 휠 없음.'});
});

test('a missing or mismatched worker\'s refusal says where Studio found the worker, or looked',()=>{
 const missing=K.cadRefusal({code:'CAD_WORKER',params:{reason:'missing',worker:W.readWorkerInfo(info({found:false,source:null}))}});
 assert.match(missing.en,/^The CAD worker is not installed on this Studio server\. Studio looked for OPENPHYSICS_CAD_WORKER, then the openphysics-cad-worker wheel, then openphysics-cad-worker on PATH, and found none\. Install /);
 assert.match(missing.ko,/^이 Studio 서버에 CAD 작업기가 설치되어 있지 않습니다\. Studio는 OPENPHYSICS_CAD_WORKER, /);
 const other=K.cadRefusal({code:'CAD_VERSION',params:{reason:'worker',protocol:9,kernel:'abc',expected_protocol:10,expected_kernel:kernel,worker:W.readWorkerInfo(info({source:'wheel',wheel_version:'0.0.1'}))}});
 assert.match(other.en,/needs protocol 10 and kernel 021f71592a29\. The worker Studio runs is the installed openphysics-cad-worker wheel's, version 0\.0\.1\. Install /);
 const lacks=K.cadRefusal({code:'CAD_VERSION',params:{reason:'worker_feature',feature:'plc',worker:W.readWorkerInfo(info({source:'path'}))}});
 assert.match(lacks.en,/^The installed CAD worker lacks the planar boundary adapter\. The worker Studio runs is openphysics-cad-worker on PATH\. Install /);
 // without the route's answer the words are as before
 assert.equal(K.cadRefusal({code:'CAD_WORKER',params:{reason:'missing'}}).en.startsWith('The CAD worker is not installed on this Studio server. Install '),true);
});

test('the request path adds the route\'s answer to a worker refusal only, and keeps the refusal when the route fails',async()=>{
 const asked=[];
 const send=async(method,url)=>{asked.push(method+' '+url);
  if(url===W.WORKER_INFO_ROUTE)return info({found:false,source:null});
  if(url==='/api/model3d/cad/heat')return {ok:false,code:'CAD_WORKER',params:{reason:'missing'},refused:'x'};
  return {ok:false,code:'CAD_SCHEMA',params:{}};};
 const tasks=T.createCadTasks({send,word:en=>en,later:()=>0,cancelLater:()=>{}});
 const heat=await tasks.request('/api/model3d/cad/heat',{doc:{}});
 assert.deepEqual(heat.params.worker,{found:false,source:null,wheel_version:null,simcase_version:'0.0.2',protocol:10,step_protocol:8,kernel_commit:kernel});
 const replay=await tasks.request('/api/model3d/cad/replay',{doc:{files:[]}});
 assert.equal(replay.params.worker,undefined,'not a worker refusal');
 assert.deepEqual(asked,['POST /api/model3d/cad/heat','GET /api/model3d/cad/worker','POST /api/model3d/cad/replay']);
 const failing=T.createCadTasks({send:async(m,u)=>{if(u===W.WORKER_INFO_ROUTE)throw new Error('HTTP 404');return {ok:false,code:'CAD_WORKER',params:{reason:'missing'}};},word:en=>en,later:()=>0,cancelLater:()=>{}});
 assert.deepEqual(await failing.request('/api/model3d/cad/mesh',{doc:{files:[]}}),{ok:false,code:'CAD_WORKER',params:{reason:'missing'}});
});
