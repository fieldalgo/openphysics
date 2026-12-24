// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Run numbers on the 2D physics, Plates and shells and Transient magnetics pages (review): each keeps the last four
// records, and the fifth run and later are numbered 5, 6, ... (they read "Run 4" every time). The pages run here over a
// fake context whose server answers every run at once with a shipped record.
const test=require('node:test');
const assert=require('node:assert/strict');
const fs=require('node:fs');
const path=require('node:path');
const root='../../packages/simcase/src/simcase/studio/static/';
const EXAMPLES=path.join(__dirname,'../../examples/simcase');
const FIXTURES=path.join(__dirname,'studio_session_fixtures');
const json=(dir,name)=>JSON.parse(fs.readFileSync(path.join(dir,name),'utf8'));
// the shell view imports three.js from the server's /vendor/ path: here, the vendored file of the package
const {pathToFileURL}=require('node:url');
const VENDOR=pathToFileURL(path.join(__dirname,root,'vendor')).href;
require('node:module').register('data:text/javascript,'+encodeURIComponent(
 "let vendor;export async function initialize(d){vendor=d.vendor;}"+
 "export async function resolve(s,c,next){return s.startsWith('/vendor/')?{url:vendor+s.slice(7),shortCircuit:true}:next(s,c);}"),
 {data:{vendor:VENDOR}});

function context(api,record){
 const notices=[];
 return {notices,ctx:{$:()=>null,ui:{page:'Model'},render(){},notice:t=>notices.push(t),
  request:async p=>p.endsWith('/run')?{run:'r'}:{ok:true},
  get:async p=>p.endsWith('/record')?record:{status:'done',seconds:0.5}}};
}
async function fiveRuns(view,notices){
 for(let i=0;i<6;i++)await view.run();
 assert.deepEqual(view.runNumbers(),[3,4,5,6]);
 assert.equal(view.records().length,4);
 return notices.filter(t=>/^(Run|실행) \d/.test(t));
}

test('2D physics: runs 5 and 6 are numbered 5 and 6', async()=>{
 const V=await import(root+'workspace-physics2d-view.mjs');
 const doc=json(EXAMPLES,'flow_channel_post.json'),{ctx,notices}=context('physics2d',{result:'studio-physics2d-run-v1',document:doc,default_field:'speed'});
 const view=V.createPhysics2dView(ctx);view.open(doc,{asTitle:'post'});
 const said=await fiveRuns(view,notices);
 assert.deepEqual(said.map(t=>t.split(' complete')[0]),['Run 1','Run 2','Run 3','Run 4','Run 5','Run 6']);
});

test('Plates and shells: runs 5 and 6 are numbered 5 and 6', async()=>{
 const V=await import(root+'workspace-shell-view.mjs');
 const record=json(FIXTURES,'shell-plate-angle-ply-16-run-record.json'),{ctx,notices}=context('shell',record);
 const view=V.createShellView(ctx);view.open(record.document,{asTitle:'plate'});
 const said=await fiveRuns(view,notices);
 assert.deepEqual(said.map(t=>t.split(' complete')[0]),['Run 1','Run 2','Run 3','Run 4','Run 5','Run 6']);
});

test('Transient magnetics: runs 5 and 6 are numbered 5 and 6', async()=>{
 const V=await import(root+'workspace-magnetics2d-view.mjs');
 const record=json(FIXTURES,'magnetics2d-busbar-run-record.json'),{ctx,notices}=context('magnetics2d',record);
 const view=V.createMagnetics2dView(ctx);view.open(record.document,{asTitle:'busbar'});
 const said=await fiveRuns(view,notices);
 assert.deepEqual(said.map(t=>t.split(' complete')[0]),['Run 1','Run 2','Run 3','Run 4','Run 5','Run 6']);
});

test('Transient magnetics: the label of a result that no longer matches the model names its own run', async()=>{
 const V=await import(root+'workspace-magnetics2d-view.mjs');
 const record=json(FIXTURES,'magnetics2d-busbar-run-record.json'),{ctx}=context('magnetics2d',record),page={};
 // the page's elements: the text it writes is kept; the canvas finds nothing, so the drawing after the text is left out
 ctx.$=id=>page[id]??={innerHTML:'',textContent:'',style:{},dataset:{},classList:{add(){},remove(){},toggle(){}},setAttribute(){},querySelector:()=>null,querySelectorAll:()=>[]};
 const view=V.createMagnetics2dView(ctx);view.open({...record.document,name:'edited since'},{asTitle:'busbar'});
 for(let i=0;i<6;i++)await view.run();
 globalThis.document={querySelector:q=>q==='main'?ctx.$(q):null,querySelectorAll:()=>[],getElementById:()=>null};
 try{view.renderPage();}catch(e){assert.ok(e instanceof TypeError,e);}finally{delete globalThis.document;}
 assert.match(page.canvas.innerHTML,/data-mag-stale>[^<]*\b6\b/);
});
