// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The page keeps the replies of its last replays by their exact request: an edit with no condition to carry across
// asked the worker the same replay twice (once without conditions for the transfer, once to record it), and a
// previewed edit had asked it once already. An identical request is answered from the kept reply; each caller gets
// its own copy; a refused replay and other routes are always sent.
const test=require('node:test'),assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
let T;
test.before(async()=>{T=await import(root+'workspace-cad-task.mjs');});
const make=answer=>{const sent=[];
 const tasks=T.createCadTasks({word:(en)=>en,later:()=>0,cancelLater:()=>{},
  send:async(method,url,body)=>{sent.push([url,JSON.stringify(body)]);return answer(url,body);}});
 return {tasks,sent};};
const doc=n=>({doc:{version:16,name:`part ${n}`,files:[{text:'x'.repeat(10)}]},face_geometry:true});

test('the same replay is sent once; each answer is a copy of its own',async()=>{
 const {tasks,sent}=make(()=>({ok:true,bodies:[{id:'body3'}]}));
 const a=await tasks.request('/api/model3d/cad/replay',doc(1));
 a.bodies[0].id='changed';
 const b=await tasks.request('/api/model3d/cad/replay',doc(1));
 assert.equal(sent.length,1);
 assert.deepEqual(b,{ok:true,bodies:[{id:'body3'}]});
 const c=await tasks.request('/api/model3d/cad/replay',doc(1));
 assert.notEqual(b,c);assert.deepEqual(b,c);assert.equal(sent.length,1);
 // another request is sent
 await tasks.request('/api/model3d/cad/replay',{...doc(1),defeature_survey:{fillets:2}});
 assert.equal(sent.length,2);
});

test('a refused replay is not kept, and neither are other routes',async()=>{
 let ok=false;
 const {tasks,sent}=make(url=>url.endsWith('replay')?(ok?{ok:true,bodies:[]}:{ok:false,code:'CAD_WORKER',params:{reason:'crashed'}}):{ok:true,stats:{}});
 assert.equal((await tasks.request('/api/model3d/cad/replay',doc(1))).ok,false);
 ok=true;
 assert.equal((await tasks.request('/api/model3d/cad/replay',doc(1))).ok,true);
 assert.equal(sent.length,2);
 await tasks.request('/api/model3d/cad/mesh',{...doc(1),h_mm:2});await tasks.request('/api/model3d/cad/mesh',{...doc(1),h_mm:2});
 await tasks.request('/api/model3d/cad/count',{...doc(1),h_mm:2});await tasks.request('/api/model3d/cad/count',{...doc(1),h_mm:2});
 assert.equal(sent.length,6);
});

test('the last REPLAY_MEMO replays are kept, the least recently asked goes first',async()=>{
 assert.equal(T.REPLAY_MEMO,3);
 const {tasks,sent}=make(()=>({ok:true,bodies:[]}));
 for(const n of [1,2,3])await tasks.request('/api/model3d/cad/replay',doc(n));
 await tasks.request('/api/model3d/cad/replay',doc(1));    // asked again: kept, now the latest
 await tasks.request('/api/model3d/cad/replay',doc(4));    // 2 goes
 assert.equal(sent.length,4);
 await tasks.request('/api/model3d/cad/replay',doc(1));await tasks.request('/api/model3d/cad/replay',doc(3));
 assert.equal(sent.length,4);
 await tasks.request('/api/model3d/cad/replay',doc(2));
 assert.equal(sent.length,5);
});
