// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The 2D physics page's late answers for the contact adapter (pre-registered 2026-12-23, T5 and T6 of the contact
// page): a sliding run whose record arrives after another document is opened is not kept; a late check of an earlier
// document is dropped. The view runs here on a stubbed server, with contact documents.
const test=require('node:test');
const assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
let V,P;
test.before(async()=>{V=await import(root+'workspace-physics2d-view.mjs');P=await import(root+'workspace-physics2d.mjs');});
const deferred=()=>{let resolve;const promise=new Promise(r=>{resolve=r;});return {promise,resolve};};
const tick=()=>new Promise(r=>setTimeout(r,0));
const doc=(name,mu)=>({openphysics:'0.3',name,materials:{block:{youngs_modulus:'1 GPa',poisson_ratio:0.3}},mesh:{element_size:'0.5 mm'},
 physics:{slide:{type:'mechanics.contact2d',plane:'strain',sliding:'large',friction_coefficient:mu,prescribed_displacement:{bottom:{x:'0 mm',y:'0 mm'}},
  load_path:{translation:{top:[['0 mm','-0.01 mm'],['1 mm','-0.01 mm']]}},contact:{top:{slave:'top',rigid_cylinder:{center:['0 mm','100 mm'],radius:'100 mm'}}}}}});
function harness(){
 const routes={check:()=>({ok:true,adapter:'contact2d'}),start:()=>({run:'p2d-1',status:'running'}),
  status:()=>({run:'p2d-1',status:'done',seconds:1}),record:()=>({result:P.RECORD,adapter:'contact2d'})};
 const ctx={ui:{page:''},render(){},notice(){},$:()=>null,
  async request(url,body){if(url==='/api/physics2d/check')return routes.check(body);if(url==='/api/physics2d/run')return routes.start(body);return {};},
  async get(url){return url.endsWith('/record')?routes.record(url):routes.status(url);}};
 return {view:V.createPhysics2dView(ctx),routes};
}

test('T5 (contact): a sliding run whose record arrives after another document is opened is not kept',async()=>{
 const {view,routes}=harness(),late=deferred();
 view.open(doc('A',0.3));await tick();
 routes.record=()=>late.promise;
 const running=view.run();await tick();await tick();
 view.open(doc('B',0.5));await tick();
 late.resolve({result:P.RECORD,adapter:'contact2d',document:doc('A',0.3)});await running;
 assert.equal(view.document().name,'B');
 assert.deepEqual(view.records(),[]);
 assert.equal(view.status(),P.W.run_elsewhere);
});

test('T6 (contact): a late check of an earlier document is dropped; the current document\'s stands',async()=>{
 const {view,routes}=harness(),late=deferred();
 routes.check=body=>body.doc.name==='A'?late.promise:{ok:true,adapter:'contact2d'};
 view.open(doc('A',0.3));await tick();
 view.open(doc('B',0.5));await tick();
 late.resolve({ok:false,detail:'A is refused',code:'E-DOMAIN',path:'physics.slide.contact.top'});await tick();await tick();
 assert.equal(view.refusal(),null);
 assert.equal(view.checked().ok,true);
});

test('a refusal that does not settle keeps its step words for the page',async()=>{
 const {view,routes}=harness();
 routes.status=()=>({run:'p2d-1',status:'failed',error:{detail:'does not settle at step 2',code:'E-DOMAIN',path:'physics.slide.contact',
  unsettled:{step:2,last:1,of:2,sliding:'large'}}});
 view.open(doc('A',0.3));await tick();
 await view.run();
 assert.deepEqual(view.refusal().unsettled,{step:2,last:1,of:2,sliding:'large'});
 assert.equal(view.selection(),'contact.top');
});
