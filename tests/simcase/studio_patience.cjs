// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Questions to a slow or silent server (workspace-patience.mjs): a late answer is taken, and only the silence is counted.
const {test,before,beforeEach,afterEach,mock}=require('node:test');const assert=require('node:assert/strict');
let P;before(async()=>{P=await import('../../packages/simcase/src/simcase/studio/static/workspace-patience.mjs');});
beforeEach(()=>mock.timers.enable({apis:['setInterval','setTimeout']}));afterEach(()=>mock.timers.reset());
const settle=()=>new Promise(r=>setImmediate(r)),later=(ms,value)=>()=>new Promise(r=>setTimeout(r,ms,value));
const pass=async ms=>{for(let t=0;t<ms;t+=500){mock.timers.tick(500);await settle();}};
function asked(question,options){const holder={unanswered:0},log=[],got={};
 P.ask(question,holder,{silent:()=>log.push('silent'),heard:()=>log.push('heard'),...options}).then(v=>{got.answer=v;},e=>{got.refused=e.message;});return {holder,log,got};}

test('an answer that takes longer than the count is taken, each time',async()=>{
 const a=asked(later(6500,'done'),{again:true});await pass(6000);assert.equal(a.holder.unanswered,1);assert.equal(a.got.answer,undefined);
 await pass(1000);assert.equal(a.got.answer,'done');assert.deepEqual([a.holder.unanswered,a.log],[0,[]]);
});
test('after three counts the silence is told, and the answer after it still counts',async()=>{
 const a=asked(later(20000,'done'));await pass(16000);assert.deepEqual([a.holder.unanswered,a.log],[P.SILENT,['silent']]);
 await pass(5000);assert.deepEqual([a.got.answer,a.holder.unanswered,a.log],['done',0,['silent','heard']]);
});
test('a lost question is asked once more, and no oftener',async()=>{
 let n=0;const a=asked(()=>++n===2?Promise.resolve('second'):new Promise(()=>{}),{again:true});await pass(5500);assert.equal(a.got.answer,'second');
 n=5;asked(()=>{n++;return new Promise(()=>{});},{again:true});await pass(40000);assert.equal(n,7);
});
test('a refusal is an answer; one that is no longer wanted counts nothing',async()=>{
 const a=asked(()=>Promise.reject(new Error('404')));await settle();assert.equal(a.got.refused,'404');
 let here=true;const b=asked(later(20000,'late'),{here:()=>here});here=false;await pass(21000);assert.deepEqual([b.got.answer,b.holder.unanswered,b.log],['late',0,[]]);
});
