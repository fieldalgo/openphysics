// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The 2D physics page's late answers (S0, pre-registered 2026-12-23): a run or a check whose answer comes after
// another document was opened never lands on that document. The view runs here on a stubbed server.
//  T1  a run's record that arrives after another document is opened is not kept, and the status line says so;
//  T2  the same for a refusal with a path: the new document's selection and refusal do not change;
//  T3  a late check answer of an earlier document is dropped, and the current document's check stands;
//  T4  an edit of the same document during a run keeps the record (labelled out of date by the page).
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
 const routes={check:()=>({ok:true,adapter:'semiconductor2d'}),start:()=>({run:'p2d-1',status:'running'}),
  status:()=>({run:'p2d-1',status:'done',seconds:1}),record:()=>({result:P.RECORD,adapter:'semiconductor2d'})};
 const ctx={ui:{page:''},render(){},notice(){},$:()=>null,
  async request(url,body){if(url==='/api/physics2d/check')return routes.check(body);if(url==='/api/physics2d/run')return routes.start(body);return {};},
  async get(url){return url.endsWith('/record')?routes.record(url):routes.status(url);}};
 return {view:V.createPhysics2dView(ctx),routes};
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
