// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// File › Open of a bare document, for every shipped example: the page workspace-document-route.mjs names takes it.
// Before this, all of them went to the multiphysics page, which could not draw 47 of the 89: a shape or background
// without a material ended in "Cannot read properties of undefined". studio_document_route.cjs checks the choice of
// the page; tools/studio_browser/open_documents_browser.mjs opens the same files in a browser.
const test=require('node:test');const assert=require('node:assert/strict');
const fs=require('node:fs');const path=require('node:path');
const EXAMPLES=path.join(__dirname,'../../examples/simcase');
const STATIC='../../packages/simcase/src/simcase/studio/static/';
const names=fs.readdirSync(EXAMPLES).filter(n=>n.endsWith('.json')).sort();

test('the page of every shipped example takes it',async()=>{
 const {documentRoute}=await import(STATIC+'workspace-document-route.mjs');
 const {materialUses,materialLabel,geometryOf}=await import(STATIC+'workspace-multiphysics.mjs');
 const {writeModel3dSession,readModel3dSession}=await import(STATIC+'workspace-model3d-session.mjs');
 const shell=await import(STATIC+'workspace-shell.mjs'),magnetics=await import(STATIC+'workspace-magnetics2d.mjs'),tracing=await import(STATIC+'workspace-tracing.mjs'),frames=await import(STATIC+'workspace-frame.mjs');
 const flow=await import(STATIC+'workspace-physics2d.mjs');
 flow.registerAdapter((await import(STATIC+'workspace-physics2d-flow.mjs')).FLOW_ADAPTER);     // as the page does
 const entries={'plates-shells':shell.entryOf,'transient-magnetics':magnetics.entryOf,frames:frames.entryOf,physics2d:flow.entryOf,tracing:tracing.entryOf},count={};
 assert.ok(names.length>=89);
 for(const name of names){
  const doc=JSON.parse(fs.readFileSync(path.join(EXAMPLES,name),'utf8')),route=documentRoute(doc)??'multiphysics';
  count[route]=(count[route]??0)+1;
  if(route==='model3d')assert.deepEqual(readModel3dSession(JSON.parse(writeModel3dSession(doc))).document,doc,name);
  else if(route==='multiphysics'){
   const block=geometryOf(doc);
   for(const use of materialUses(doc))assert.ok(use.label,name);
   for(const ref of [block?.background?.material,...(block?.features??[]).map(f=>f.material)])assert.ok(materialLabel(ref),name);
  }else assert.ok(entries[route](doc),name);
 }
 for(const page of ['model3d','plates-shells','transient-magnetics','frames','physics2d','tracing','multiphysics'])assert.ok(count[page]>0,page);
});
