// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The 2D physics page's late answers (S0, pre-registered 2026-12-23): a run or a check whose answer comes after
// another document was opened never lands on that document. The view runs here on a stubbed server.
//  T1  a run's record that arrives after another document is opened is not kept, and the status line says so;
//  T2  the same for a refusal with a path: the new document's selection and refusal do not change;
//  T3  a late check answer of an earlier document is dropped, and the current document's check stands;
//  T4  an edit of the same document during a run keeps the record (labelled out of date by the page).
// Added with the review fix (A3), after the review found these cases:
//  T5  a refusal that arrives after an edit marks no row of the edited document, and Run then runs the edited one;
//  T6  after another document is opened during a run, Run runs the new document at once and the old run is cancelled;
//      the old run's late answer leaves the new run alone;
//  T7  a run whose start is answered after another document was opened is cancelled at once;
//  T8  opening another document clears the old failure text and the time index (the electrochemistry review).
const test=require('node:test');
const assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
let V,P;
test.before(async()=>{V=await import(root+'workspace-physics2d-view.mjs');P=await import(root+'workspace-physics2d.mjs');});
const deferred=()=>{let resolve;const promise=new Promise(r=>{resolve=r;});return {promise,resolve};};
const tick=()=>new Promise(r=>setTimeout(r,0));
const docA=()=>({openphysics:'0.3',name:'A',physics:{d:{type:'semiconductor.steady2d',temperature:'300 K'}}});
const docB=()=>({openphysics:'0.3',name:'B',physics:{d:{type:'semiconductor.steady2d',temperature:'310 K'}}});
/** A view on a stubbed server: each route answers through a function the test sets. */
function harness(){
 const calls=[],routes={check:()=>({ok:true,adapter:'semiconductor2d'}),start:()=>({run:'p2d-1',status:'running'}),
  status:()=>({run:'p2d-1',status:'done',seconds:1}),record:()=>({result:P.RECORD,adapter:'semiconductor2d'})};
 const ctx={ui:{page:''},render(){},notice(){},$:()=>null,
  async request(url,body){calls.push(url);if(url==='/api/physics2d/check')return routes.check(body);if(url==='/api/physics2d/run')return routes.start(body);return {};},
  async get(url){return url.endsWith('/record')?routes.record(url):routes.status(url);}};
 return {view:V.createPhysics2dView(ctx),routes,calls};
}

test('T1: a record that arrives after another document was opened is not kept',async()=>{
 const {view,routes}=harness(),late=deferred();
 view.open(docA());await tick();
 routes.record=()=>late.promise;
 const running=view.run();await tick();await tick();
 view.open(docB());await tick();
 late.resolve({result:P.RECORD,adapter:'semiconductor2d',document:docA()});await running;
 assert.equal(view.document().name,'B');
 assert.deepEqual(view.records(),[]);
 assert.equal(view.status(),P.W.run_elsewhere);
});

test('T2: a refusal that arrives after another document was opened moves nothing',async()=>{
 const {view,routes}=harness(),late=deferred();
 view.open(docA());await tick();
 routes.status=()=>late.promise;
 const running=view.run();await tick();await tick();
 view.open(docB());await tick();
 const before=view.selection();
 late.resolve({run:'p2d-1',status:'failed',error:{detail:'refused for A',code:'E-DOMAIN',path:'physics.d.contacts'}});await running;
 assert.equal(view.selection(),before);
 assert.equal(view.refusal(),null);
 assert.equal(view.status(),P.W.run_elsewhere);
});

test("T3: a late check answer of an earlier document is dropped; the current document's stands",async()=>{
 const {view,routes}=harness(),late=deferred();
 routes.check=body=>body.doc.name==='A'?late.promise:{ok:true,adapter:'semiconductor2d'};
 view.open(docA());await tick();
 view.open(docB());await tick();
 late.resolve({ok:false,detail:'A is refused',code:'E-DOMAIN',path:'physics.d.temperature'});await tick();await tick();
 assert.equal(view.refusal(),null);
 assert.equal(view.checked().ok,true);
});

test('T4: an edit of the same document during a run keeps the record',async()=>{
 const {view,routes}=harness(),late=deferred();
 view.open(docA());await tick();
 routes.record=()=>late.promise;
 const running=view.run();await tick();await tick();
 view.edit(d=>({...d,name:'A edited'}));await tick();
 late.resolve({result:P.RECORD,adapter:'semiconductor2d',document:docA()});await running;
 assert.equal(view.records().length,1);
 assert.equal(view.document().name,'A edited');
 assert.equal(P.matches(view.records()[0],view.document()),false);   // the page labels it out of date
});

test('T5: a refusal after an edit marks nothing, and Run then runs the edited document',async()=>{
 const {view,routes}=harness(),late=deferred(),ran=[];
 view.open(docA());await tick();
 routes.start=body=>{ran.push(body.doc.name);return {run:`p2d-${ran.length}`,status:'running'};};
 routes.status=()=>late.promise;
 const running=view.run();await tick();await tick();
 view.edit(d=>({...d,name:'A edited'}));await tick();
 const before=view.selection();
 late.resolve({run:'p2d-1',status:'failed',error:{detail:'refused for A.',code:'E-DOMAIN',path:'physics.d.contacts'}});await running;
 assert.equal(view.refusal(),null);
 assert.equal(view.selection(),before);
 assert.equal(view.status(),P.words('run_refused_edited',{detail:'refused for A.'}));
 routes.status=()=>({run:'p2d-2',status:'done',seconds:1});
 await view.run();
 assert.deepEqual(ran,['A','A edited']);
 assert.equal(view.records().length,1);
});

test('T6: after another document is opened during a run, Run runs the new one and the old run is cancelled',async()=>{
 const {view,routes,calls}=harness(),lateA=deferred(),ran=[];
 view.open(docA());await tick();
 routes.start=body=>{ran.push(body.doc.name);return {run:`p2d-${body.doc.name}`,status:'running'};};
 routes.status=url=>url.endsWith('p2d-A')?lateA.promise:{run:'p2d-B',status:'done',seconds:1};
 routes.record=()=>({result:P.RECORD,adapter:'semiconductor2d',document:docB()});
 const runA=view.run();await tick();await tick();
 view.open(docB());await tick();
 assert.ok(calls.includes('/api/physics2d/runs/p2d-A/cancel'));
 const lateB=deferred();routes.status=url=>url.endsWith('p2d-A')?lateA.promise:lateB.promise;
 const runB=view.run();await tick();await tick();
 assert.deepEqual(ran,['A','B']);
 assert.notEqual(view.status(),P.W.running);
 lateA.resolve({run:'p2d-A',status:'cancelled'});await runA;
 assert.notEqual(view.status(),P.W.run_elsewhere);   // B's run is going: the old one says nothing over it
 lateB.resolve({run:'p2d-B',status:'done',seconds:1});await runB;
 assert.equal(view.records().length,1);
 assert.equal(view.document().name,'B');
});

test('T7: a run whose start is answered after another document was opened is cancelled at once',async()=>{
 const {view,routes,calls}=harness(),start=deferred();
 view.open(docA());await tick();
 routes.start=()=>start.promise;
 const runA=view.run();await tick();
 view.open(docB());await tick();
 start.resolve({run:'p2d-A',status:'running'});await runA;
 assert.ok(calls.includes('/api/physics2d/runs/p2d-A/cancel'));
 assert.deepEqual(view.records(),[]);
 assert.equal(view.status(),P.W.run_elsewhere);
});

test('T8: opening another document clears the old failure text and the time index',async()=>{
 const {view,routes}=harness();
 view.open(docA());await tick();
 routes.status=()=>({run:'p2d-1',status:'failed',error:{detail:'The run failed for A.',code:'E-SOLVE-STOPPED',path:null}});
 await view.run();
 assert.equal(view.status(),'The run failed for A.');
 view.showInstant(2);assert.equal(view.instant(),2);
 view.open(docB());await tick();
 assert.equal(view.status(),'');
 assert.equal(view.instant(),null);
 view.showInstant(1);view.open(docB());await tick();   // the same text again (a session saved and opened): kept
 assert.equal(view.instant(),1);
});

test('T7: a running run shows its progress beside Cancel; a run dropped by opening another document shows none',async()=>{
 const {view,routes}=harness(),gate=deferred();
 const progress={time:40,end_time:120,accepted_steps:233,rejected_steps:2};
 let polls=0;
 routes.status=()=>{polls++;return polls===1?{run:'p2d-1',status:'running',progress,elapsed_seconds:12.3}:gate.promise;};
 view.open(docA());await tick();
 const running=view.run();
 for(let i=0;i<40&&!view.progress();i++)await new Promise(r=>setTimeout(r,20));
 assert.equal(view.progress(),'t = 40 s of 120 s · 233 steps accepted (2 rejected) · 12 s');
 view.open(docB());await tick();
 assert.equal(view.progress(),'');
 gate.resolve({run:'p2d-1',status:'running',progress:{...progress,time:80},elapsed_seconds:20});
 await new Promise(r=>setTimeout(r,300));
 assert.equal(view.progress(),'');
 gate.resolve();routes.status=()=>({run:'p2d-1',status:'done',seconds:1});await running.catch(()=>null);
});

test('progressText: the words with and without an end time, and none without progress', ()=>{
 assert.equal(P.progressText({progress:{time:0.5,end_time:null,accepted_steps:3,rejected_steps:0},elapsed_seconds:1.04}),
  't = 0.5 s · 3 steps accepted (0 rejected) · 1 s');
 assert.equal(P.progressText({status:'running'}),'');assert.equal(P.progressText(null),'');
 for(const k of ['progress','progress_open'])assert.ok(/[\uac00-\ud7a3]/.test(P.STRINGS.ko[k]),k);
});
