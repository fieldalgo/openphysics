// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// "Also solve without heater" queues one solve per optical physics a temperature coupling sets, run
// one after another once the coupled run completes. Each queued solve took the model of whichever
// run was shown when it started (lastRun): showing another run in the run list while the first
// solve ran made the next one solve that run's model. The queue now keeps the run it belongs to.
// This runs the view's own nextBaseline and runAlone (workspace-multiphysics-view.mjs) with stubs.
// Plain text extraction only.
const test=require('node:test');const assert=require('node:assert/strict');
const fs=require('node:fs');const path=require('node:path');
const view=fs.readFileSync(path.join(__dirname,'../../packages/simcase/src/simcase/studio/static/workspace-multiphysics-view.mjs'),'utf8');
const line=start=>{const at=view.indexOf(start);assert.ok(at>0,start);return view.slice(at,view.indexOf('\n',at));};

test('a queued without-heater solve uses the run it was queued for, not the run shown',()=>{
 const src=line(' function nextBaseline(){')+'\n'+line(' function runAlone(');
 const A={number:1,doc:{name:'A'}},B={number:2,doc:{name:'B'}},sent=[];
 const make=new Function('A','B','run','uncoupledDocument','baselineKey',
  `let lastRun=A,baselineRun=A,baselineQueue=['modes1','modes2'];${src}\nreturn {nextBaseline,runAlone,show:r=>{lastRun=r;}};`);
 const v=make(A,B,(doc,options)=>sent.push([doc,options]),(doc,name)=>({from:doc.name,name}),(doc,name)=>doc.name+':'+name);
 assert.equal(v.nextBaseline(),true);
 v.show(B);                                 // the run list shows Run 2 while the first solve runs
 assert.equal(v.nextBaseline(),true);assert.equal(v.nextBaseline(),false);
 assert.deepEqual(sent,[[{from:'A',name:'modes1'},{alone:'modes1',key:'A:modes1'}],[{from:'A',name:'modes2'},{alone:'modes2',key:'A:modes2'}]]);
 // the shown run's own Solve without heater button solves the run shown
 v.runAlone('modes1');assert.deepEqual(sent.at(-1),[{from:'B',name:'modes1'},{alone:'modes1',key:'B:modes1'}]);
 // the queue is made for the run that has just completed
 assert.ok(view.includes('  baselineRun=lastRun;\n  baselineQueue=baselineOption&&!stopAsked?baselinePhysics(lastRun.doc)'));
});
