// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// A refused edit is named (the walk of batch 13): a heat source typed into the body settings whose edit ran out of the
// CAD worker's time was lost without a word, so the refusal now begins with the edit it refused. With an enclosure,
// the time-limit refusals of a rebuild and of meshing name the block around the parts as what takes the time, not the
// file, and say that the model rebuilt before it was added.
const test=require('node:test'),assert=require('node:assert/strict');
const fs=require('node:fs'),path=require('node:path');
const root='../../packages/simcase/src/simcase/studio/static/';
let K,M;
test.before(async()=>{K=await import(root+'workspace-cad-ko.mjs');M=await import(root+'workspace-cad-materials.mjs');});
const doc=(...extra)=>({version:16,commands:[{op:'import',id:'import2',body:'body3'},...extra]});
const block={op:'enclosure',id:'enclosure4',body:'body6'};
const replay={code:'CAD_WORKER',params:{reason:'timeout',limit_s:66,kind:'replay'}};

test('a refused edit begins with the edit it refused, in both languages',()=>{
 const label=M.PHYSICS_LABELS.bodies(1,{en:'heat source',ko:'열원'});
 const t=K.refusedEditText(label,K.cadRefusal(replay,doc(block)));
 assert.ok(t.en.startsWith('Not done: Set heat source of 1 body. The CAD worker did not finish rebuilding the model'));
 assert.ok(t.ko.startsWith('하지 않음: 바디 1개의 열원 설정. CAD 작업기가'));
 // no label (a check, not an edit): the refusal's own words
 const own=K.cadRefusal(replay,doc());
 assert.deepEqual(K.refusedEditText(null,own),own);
 assert.equal(K.refusedEditText(label,null),null);
});

test('with an enclosure, the time-limit refusals name the block, not the file',()=>{
 const r=K.cadRefusal(replay,doc(block));
 assert.equal(r.en,'The CAD worker did not finish rebuilding the model within its limit for this model (66 s: 60 s plus 3 s per MiB of file text), so the request was stopped. The model rebuilt in time before enclosure4 (the block around the parts, body6) was added: cutting the parts out of that block at every rebuild is what takes the time, not the file. For now, delete enclosure4 to go on without the block, or use a simpler part (fewer faces). The model is unchanged.');
 assert.ok(r.ko.includes('enclosure4(부품을 둘러싼 블록, body6)을(를) 더하기 전에는 모델이 제때 다시 만들어졌습니다.')&&r.ko.includes('파일 탓이 아닙니다'));
 const m=K.cadRefusal({code:'CAD_WORKER',params:{reason:'timeout'}},doc(block),{during:'mesh'});
 assert.ok(m.en.startsWith('The CAD worker did not answer in time while preparing the faces for meshing')&&m.en.includes('before enclosure4 (the block around the parts, body6) was added'));
 assert.doesNotMatch(r.en+m.en,/Export a simpler version|import a simpler version|separate files/);
 // without an enclosure the words are as before
 assert.match(K.cadRefusal(replay,doc()).en,/import a simpler version of the part/);
 assert.match(K.cadRefusal({code:'CAD_WORKER',params:{reason:'timeout'}},doc(),{during:'mesh'}).en,/Export a simpler version of the part/);
});

test('the page keeps the refused edit\'s label with the refusal and shows it',()=>{
 const view=fs.readFileSync(path.join(__dirname,root,'workspace-model3d-view.mjs'),'utf8');
 assert.match(view,/cadRefused=\{code:answer\.code,params:answer\.params\?\?\{\},path:answer\.path\?\?null,doc:edit\?candidate:null,[\s\S]{0,200}label:edit&&typeof label\?\.en==='string'\?label:null\}/);
 const panel=fs.readFileSync(path.join(__dirname,root,'workspace-cad-panel.mjs'),'utf8');
 assert.equal(panel.split('refusedEditText(refusal.label,cadRefusal(refusal,refusal.doc??doc))').length-1,2);
});
