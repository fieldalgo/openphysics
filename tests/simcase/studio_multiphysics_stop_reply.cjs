// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Multiphysics Stop said "Stopping…; no result will be kept." whatever the server answered, and
// cancelled the without-heater solves still to come, while Jobs.stop answers stopping: false for a
// job that had already finished (multiphysics_api.py), whose result is then kept. This runs the
// view's own stop() (workspace-multiphysics-view.mjs) with a stubbed request. Plain text extraction.
const test=require('node:test');const assert=require('node:assert/strict');
const fs=require('node:fs');const path=require('node:path');
const STATIC='../../packages/simcase/src/simcase/studio/static/';
const view=fs.readFileSync(path.join(__dirname,STATIC,'workspace-multiphysics-view.mjs'),'utf8');

async function stopWith(reply,alone=null){
 const at=view.indexOf(' async function stop(){');assert.ok(at>0);
 const src=view.slice(at,view.indexOf('\n',at));
 const M=await import(STATIC+'workspace-multiphysics-view.mjs');
 const notices=[],requests=[];
 const make=new Function('job','ctx','notice','physicsLabel','stopReplyText',`let baselineQueue=['electric'],stopAsked=false;${src}\nreturn {stop,state:()=>({baselineQueue,stopAsked})};`);
 const v=make({id:'abc',alone},{request:async(method,url)=>{requests.push([method,url]);return reply;}},t=>notices.push(t),n=>n==='heat'?'Heat transfer':n,M.stopReplyText);
 await v.stop();return {...v.state(),notices,requests};
}

test('a job being stopped: the stop words, and the without-heater solves are cancelled',async()=>{
 const r=await stopWith({job:'abc',status:'running',stopping:true});
 assert.deepEqual(r.requests,[['POST','/api/multiphysics/jobs/abc/stop']]);
 assert.deepEqual([r.stopAsked,r.baselineQueue,r.notices],[true,[],['Stopping after the physics being solved finishes; no result will be kept.']]);
 const alone=await stopWith({job:'abc',status:'running',stopping:true},'heat');
 assert.deepEqual(alone.notices,['Stopping Heat transfer without heater; the coupled run stays under Results.']);
});

test('a job that had already finished: its result is kept and nothing is cancelled',async()=>{
 const r=await stopWith({job:'abc',status:'done',stopping:false});
 assert.deepEqual([r.stopAsked,r.baselineQueue,r.notices],[false,['electric'],['The run had already finished; its result is kept.']]);
 const alone=await stopWith({job:'abc',status:'done',stopping:false},'heat');
 assert.deepEqual([alone.stopAsked,alone.baselineQueue,alone.notices],[false,['electric'],['Heat transfer without heater had already finished; it is kept.']]);
});

test('the words of a stop belong to the run that was stopped, not to the without-heater solve after it',async()=>{
 const at=view.indexOf(' async function stop(){'),src=view.slice(at,view.indexOf('\n',at)),M=await import(STATIC+'workspace-multiphysics-view.mjs');
 // the job as the page's run() makes it: a new one for every run
 const made=/job=(\{id:reply\.job,.*?started:Date\.now\(\)\});/.exec(view)[1];
 const start=alone=>new Function('reply','sent','order','alone','key','recompute',`return ${made};`)({job:'x'},{},[],alone,null,null);
 const stopOf=new Function('job','ctx','notice','physicsLabel','stopReplyText',`let baselineQueue=[],stopAsked=false;${src}\nreturn stop;`);
 const coupled=start(null),row={group:['heat','modes1'],state:'solving'};
 assert.equal(M.endingWords(row,coupled),'');
 await stopOf(coupled,{request:async()=>({stopping:true})},()=>{},n=>n,M.stopReplyText)();
 assert.equal(M.endingWords(row,coupled),' · stopping after this iteration');
 assert.equal(M.endingWords({group:['modes1'],state:'solving'},start('modes1')),'');
});
