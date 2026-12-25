// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The CAD worker's memory limit (cad_document_v16.md section 30): CAD_WORKER {reason: "memory", limit_mb, peak_mb} on any
// request of the worker. A listing reads a file, every other request works on the model; the page marks a refused
// listing with kind 'list'. The words give the limit, keep the model, never blame the part, name the server's setting
// and do not offer to try again.
const test=require('node:test'),assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
let K,I;
test.before(async()=>{K=await import(root+'workspace-cad-ko.mjs');I=await import(root+'workspace-cad-import.mjs');});
const P={reason:'memory',limit_mb:4096,peak_mb:4109.3};
const say=params=>K.cadRefusal({code:'CAD_WORKER',params,path:null},null);

test('a request on the model: the limit, the model unchanged, fewer instances or a simpler part, the setting',()=>{
 const t=say(P);
 assert.equal(t.en,'The CAD worker needed more than the 4,096 MB memory limit and was stopped. The model is unchanged. Use fewer instances or a simpler part. By default the limit is half of the computer\'s memory; the Studio server\'s setting OPENPHYSICS_CAD_WORKER_MEMORY_LIMIT_MB raises it.');
 assert.equal(t.ko,'CAD 작업기에 메모리 한도 4,096 MB보다 많은 메모리가 필요해 멈췄습니다. 모델은 그대로입니다. 인스턴스 수를 줄이거나 더 단순한 부품을 쓰세요. 한도는 기본으로 컴퓨터 메모리의 절반이며, Studio 서버의 설정 OPENPHYSICS_CAD_WORKER_MEMORY_LIMIT_MB로 높일 수 있습니다.');
});

test('a refused listing is marked by the page and worded as reading the file',()=>{
 const params=I.listParams({ok:false,code:'CAD_WORKER',params:P});
 assert.deepEqual(params,{...P,kind:'list'});
 const t=say(params);
 assert.match(t.en,/^The CAD worker needed more than the 4,096 MB memory limit to read this file and was stopped\. The model is unchanged\. Use a file with fewer or simpler solids\. By default/);
 assert.match(t.ko,/^이 파일을 읽는 데 CAD 작업기에 메모리 한도 4,096 MB보다 많은 메모리가 필요해 멈췄습니다\. 모델은 그대로입니다\. 솔리드가 더 적거나 단순한 파일을 쓰세요\./);
 // any other listing refusal keeps its params as they came
 const other={reason:'timeout'};
 assert.equal(I.listParams({ok:false,code:'CAD_WORKER',params:other}),other);
 assert.equal(I.listParams({ok:false,code:'CAD_IMPORT',params:{reason:'unmeasured'}}).kind,undefined);
});

test('never the part\'s fault, never "try again"; without a limit the words still read',()=>{
 for(const p of [P,{...P,kind:'list'},{reason:'memory'}]){
  const t=say(p);
  assert.doesNotMatch(t.en,/\b(try again|again|invalid|defect|fault|broken)\b/i,JSON.stringify(p));
  assert.doesNotMatch(t.ko,/다시 시도|다시 해|잘못|결함/,JSON.stringify(p));
 }
 assert.match(say({reason:'memory'}).en,/^The CAD worker needed more than the memory limit and was stopped\./);
});
