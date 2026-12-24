// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// A view card of the Model library (review A4): choosing "2D physics", "3D frames", "Transient magnetics" or
// "Plates and shells" again shows its page as it was left when the page holds a document; only a page without a
// document opens its first shipped example. The decision is viewCardAction; the app routes every view card through it.
const test=require('node:test');
const assert=require('node:assert/strict');
const fs=require('node:fs');
const path=require('node:path');
const root='../../packages/simcase/src/simcase/studio/static/';
let A,P,V;
test.before(async()=>{A=await import(root+'workspace-applications.mjs');P=await import(root+'workspace-physics2d.mjs');V=await import(root+'workspace-physics2d-view.mjs');});

test('A4: a page holding a document is shown again; an empty page opens its example', async()=>{
 const ctx={$:()=>null,ui:{page:'Model'},render(){},request:async()=>({ok:true}),get:async()=>({})};
 const view=V.createPhysics2dView(ctx);
 assert.equal(A.viewCardAction(view),'example');
 const [type]=P.typesOf();
 view.open({openphysics:'0.3',name:'held',physics:{flow:{type}}},{asTitle:'held'});
 assert.equal(A.viewCardAction(view),'show');
 assert.equal(A.viewCardAction(null),'example');
});

test('A4: every view card of the library goes through viewCardAction before its first example', ()=>{
 const source=fs.readFileSync(path.join(__dirname,root,'workspace-app.mjs'),'utf8');
 const body=source.slice(source.indexOf('function openTemplateCard('),source.indexOf('\n}\n',source.indexOf('function openTemplateCard(')));
 for(const {id} of A.VIEW_TEMPLATES)assert.match(body,new RegExp(`'?${id}'?:\\w+View`),`${id} is one of the routed views`);
 assert.ok(body.indexOf("viewCardAction(view)==='show'")>=0&&body.indexOf("viewCardAction(view)==='show'")<body.indexOf('view.openExample(0)'),body);
 assert.doesNotMatch(body,/\b(magView|shellView|p2dView|frameView|traceView)\.openExample\(0\)/,'no view card opens its example unasked');
});
