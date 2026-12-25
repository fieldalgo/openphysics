// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// A history label given as a plain {en, ko} (as the studies panel, Solve at first or second order and the file
// replacement give it) gets its Korean Undo and Redo titles as a label made by cadLabel does.
const test=require('node:test'),assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
let H,K;
test.before(async()=>{H=await import(root+'workspace-cad-history.mjs');K=await import(root+'workspace-cad-ko.mjs');});

test('a plain label is registered with its Korean; one that is not a pair of one-line texts is left as given',()=>{
 const plain={en:'Add study structural',ko:'구조 스터디 추가'};
 assert.equal(H.koreanLabel(plain.en),null);
 const said=H.registered(plain);
 assert.deepEqual({...said},plain);
 assert.equal(H.koreanLabel('Add study structural'),'구조 스터디 추가');
 assert.equal(K.korean('Undo: Add study structural'),'실행 취소: 구조 스터디 추가','the Undo button\'s title in Korean');
 for(const odd of [null,{en:'x'},{en:'a',ko:''},{en:'a\nb',ko:'가'}])assert.equal(H.registered(odd),odd);
 const made=H.cadLabel('Delete study S','스터디 S 삭제');
 assert.equal(H.registered(made),made,'already registered: the same object');
});
